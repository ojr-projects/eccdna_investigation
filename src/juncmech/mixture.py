"""5-Component Per-Junction DNA Repair-Pathway Mixture Model (juncmech).

Latent generating mechanisms (SCIENTIFIC_BLUEPRINT.md §3.2):
  0: cNHEJ    — blunt/1-bp MH, no interrupted MH excess, no local TINS (or 1-2 bp N-add)
  1: TMEJ     — Pol-theta: 2-8 bp MH and/or 1-bp-interrupted MH and/or local +-100 bp TINS
  2: SSA      — long homology (>= 12-15 bp) or homologous dispersed repeats (Alu-Alu / LINE-LINE)
  3: MMBIR    — long non-locally-templated insertions (>= 8 bp distant switch) / fork stalling
  4: Artifact — low-mappability (Umap M50 < 1.0), simple/low-complexity repeat, slippage/chimera

All emission log-likelihoods are mechanistically parameterized, transparent, and calibrated
against locus-specific dinucleotide nulls (no opaque black-box classifiers).
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy.special import logsumexp
from scipy.stats import beta as beta_dist

PATHWAYS = ("cNHEJ", "TMEJ", "SSA", "MMBIR", "Artifact")
K_PATHWAYS = len(PATHWAYS)
IDX_CNHEJ = 0
IDX_TMEJ = 1
IDX_SSA = 2
IDX_MMBIR = 3
IDX_ARTIFACT = 4

LN10 = math.log(10.0)
MAX_M_EXACT = 80
MAX_INS_LEN = 100


def _build_normalized_log_pm_table() -> np.ndarray:
    """Precompute exact normalized log P(m_exact | no_ins, k) over m = 0..MAX_M_EXACT (sums to 1.0 per k)."""
    raw = np.zeros((K_PATHWAYS, MAX_M_EXACT + 1), dtype=np.float64)
    tmej_mh_weights = (0.08, 0.14, 0.26, 0.23, 0.15, 0.08, 0.035, 0.015, 0.006, 0.002)
    for m in range(MAX_M_EXACT + 1):
        # cNHEJ: blunt/1-bp dominated, geometric decay ~0.27^m
        raw[IDX_CNHEJ, m] = (1.0 - 0.27) * (0.27 ** min(m, 30))
        # TMEJ: sharpest peak across 2..5 bp Pol-theta MH; tapers cleanly above 6 bp
        raw[IDX_TMEJ, m] = tmej_mh_weights[m] if m < len(tmej_mh_weights) else 0.001 * (0.50 ** min(m - 9, 25))
        # SSA/NAHR: long homology (>= 7-8 bp, peaking >= 10-15 bp)
        if m >= 12:
            raw[IDX_SSA, m] = 0.09 * (0.95 ** min(m - 12, 50))
        elif m >= 7:
            raw[IDX_SSA, m] = 0.025 * (1.28 ** (m - 7))
        else:
            raw[IDX_SSA, m] = 0.0015 * (1.25 ** m)
        # MMBIR without insertion: low-to-moderate MH (1..6 bp), broad
        raw[IDX_MMBIR, m] = 0.14 * (0.72 ** abs(m - 2)) if m <= 12 else 1e-4
        # Artifact: broad MH distribution (repeats / misalignment)
        raw[IDX_ARTIFACT, m] = (1.0 - 0.55) * (0.55 ** min(m, 30))
    raw = np.maximum(raw, 1e-12)
    probs = raw / raw.sum(axis=1, keepdims=True)
    return np.log(probs)


def _build_normalized_log_pl_table() -> np.ndarray:
    """Precompute exact normalized log P(ins_len | has_ins, k) over L = 1..MAX_INS_LEN (sums to 1.0 per k)."""
    raw = np.zeros((K_PATHWAYS, MAX_INS_LEN + 1), dtype=np.float64)
    for L in range(1, MAX_INS_LEN + 1):
        # cNHEJ: short 1-2 bp N-nucleotide additions; rare >= 4 bp
        raw[IDX_CNHEJ, L] = 0.60 if L == 1 else (0.25 if L == 2 else 0.08 * (0.40 ** min(L - 3, 25)))
        # TMEJ: generates both 1-2 bp micro-insertions and 3..20 bp templated insertions
        if L <= 2:
            raw[IDX_TMEJ, L] = 0.14
        elif L <= 15:
            raw[IDX_TMEJ, L] = 0.052
        else:
            raw[IDX_TMEJ, L] = 0.052 * (0.90 ** min(L - 15, 60))
        # SSA: insertions rare
        raw[IDX_SSA, L] = 0.30 * (0.70 ** min(L - 1, 20))
        # MMBIR: longer insertions (>= 6 bp distant template switches / abortive synthesis)
        if L <= 3:
            raw[IDX_MMBIR, L] = 0.012
        elif L <= 7:
            raw[IDX_MMBIR, L] = 0.045
        else:
            raw[IDX_MMBIR, L] = 0.040 * (0.96 ** min(L - 8, 80))
        # Artifact: broad
        raw[IDX_ARTIFACT, L] = 0.15 * (0.85 ** min(L - 1, 30))
    probs = np.zeros_like(raw)
    probs[:, 1:] = np.maximum(raw[:, 1:], 1e-12)
    probs[:, 1:] /= probs[:, 1:].sum(axis=1, keepdims=True)
    out = np.full_like(raw, -math.inf)
    out[:, 1:] = np.log(probs[:, 1:])
    return out


_LOG_PM_NO_INS = _build_normalized_log_pm_table()
_LOG_PL_HAS_INS = _build_normalized_log_pl_table()


@dataclass(frozen=True)
class JunctionEvidence:
    m_exact: int
    ext_1mm_best: int
    interrupted_llr_gain_dinuc: float
    ins_len: int
    is_tandem_ins: bool
    tins_neg_log10_p_dinuc: float
    tins_strand: str  # "direct", "snapback", "palindrome", "none"
    m50_clean: bool
    in_rmsk_lc: bool
    in_rmsk_homologous_pair: bool = False
    flank_3mer_div: float = 0.65
    is_repeat_unit_del: bool = False


@dataclass(frozen=True)
class MixtureFit:
    n_junctions: int
    n_eff_bio: float
    pi_5: dict[str, float]
    pi_bio: dict[str, float]
    eff_counts: dict[str, float]
    tmej_bio_ci95: tuple[float, float]
    cnhej_bio_ci95: tuple[float, float]
    posteriors: np.ndarray  # shape (N, 5)
    log_likelihood: float
    n_iter: int


def _log_exp_density(x: float, rate: float) -> float:
    """Log density of Exponential(rate) for x >= 0."""
    val = max(0.0, x)
    return math.log(rate) - rate * val


def junction_log_emissions(ev: JunctionEvidence) -> np.ndarray:
    """Compute 5-vector log P(x_J | Z_J = k) for one junction."""
    ll = np.zeros(K_PATHWAYS, dtype=np.float64)

    # --- 1. Technical / mappability / low-complexity context factor ---
    # Biological pathways strongly prefer unique mappability (M50 == 1.0) and non-low-complexity DNA;
    # Artifact absorbs low-mappability, simple repeats, low flank diversity, and repeat-unit slippage.
    p_m50 = (0.96, 0.96, 0.85, 0.94, 0.25)
    p_lc = (0.02, 0.02, 0.04, 0.03, 0.75)
    p_lowdiv = (0.02, 0.02, 0.04, 0.03, 0.65)
    p_repunit = (0.01, 0.02, 0.05, 0.02, 0.85)
    low_div = ev.flank_3mer_div < 0.35

    for k in range(K_PATHWAYS):
        ll[k] += math.log(p_m50[k] if ev.m50_clean else (1.0 - p_m50[k]))
        ll[k] += math.log(p_lc[k] if ev.in_rmsk_lc else (1.0 - p_lc[k]))
        ll[k] += math.log(p_lowdiv[k] if low_div else (1.0 - p_lowdiv[k]))
        ll[k] += math.log(p_repunit[k] if ev.is_repeat_unit_del else (1.0 - p_repunit[k]))

    # Homologous dispersed repeat pair (Alu-Alu / LINE-LINE) strongly favors SSA/NAHR
    p_homrep = (0.03, 0.04, 0.45, 0.05, 0.15)
    for k in range(K_PATHWAYS):
        ll[k] += math.log(p_homrep[k] if ev.in_rmsk_homologous_pair else (1.0 - p_homrep[k]))

    # --- 2. Junction ligation mode: non-insertion (ins_len == 0) vs insertion (ins_len >= 1) ---
    # Mode prior P(has_ins | k)
    p_has_ins = (0.08, 0.30, 0.02, 0.72, 0.22)
    has_ins = ev.ins_len > 0
    for k in range(K_PATHWAYS):
        ll[k] += math.log(p_has_ins[k] if has_ins else (1.0 - p_has_ins[k]))

    if not has_ins:
        # 2A. Exact contiguous microhomology distribution P(m_exact | no_ins, k) (exact normalized PMF)
        m = max(0, ev.m_exact)
        m_clamped = min(m, MAX_M_EXACT)
        ll += _LOG_PM_NO_INS[:, m_clamped]

        # 2B. 1-bp-interrupted MH factor P(is_long_hom, s_int | m_exact, no_ins, k)
        # Stage 2B-i: Bernoulli indicator for long homeologous alignment (1 mismatch inside >= 10 bp homology) -> SSA/NAHR
        s_int = min(max(0.0, ev.interrupted_llr_gain_dinuc), 6.0)
        m_int_tot = m + max(0, ev.ext_1mm_best)
        is_long_hom = (m_int_tot >= 10) and (ev.ext_1mm_best >= 3)
        p_long_hom = (0.0005, 0.001, 0.25, 0.001, 0.03)
        for k in range(K_PATHWAYS):
            ll[k] += math.log(p_long_hom[k] if is_long_hom else (1.0 - p_long_hom[k]))

        # Stage 2B-ii: Proper normalized Hurdle-Exponential at tau = 1.4 when not is_long_hom and m <= 6:
        #   P(s_int < 1.4 | k) = 1 - p_hi[k]
        #   p(s_int | k) = p_hi[k] * Exp(s_int - 1.4; rate[k])  for s_int >= 1.4
        # Integrates to 1.0 for every k and ensures positive, monotonic TMEJ vs cNHEJ LLR across s_int >= 1.4.
        if (not is_long_hom) and m <= 6:
            p_hi = (0.04, 0.16, 0.06, 0.04, 0.08)
            rates = (LN10, 0.90, 1.40, LN10, 1.50)
            if s_int < 1.4:
                for k in range(K_PATHWAYS):
                    ll[k] += math.log(1.0 - p_hi[k])
            else:
                for k in range(K_PATHWAYS):
                    ll[k] += math.log(p_hi[k]) + _log_exp_density(s_int - 1.4, rates[k])
    else:
        # 2C. Insertion length distribution P(ins_len | has_ins, k) (exact normalized PMF)
        L = max(1, ev.ins_len)
        L_clamped = min(L, MAX_INS_LEN)
        ll += _LOG_PL_HAS_INS[:, L_clamped]

        # 2D. Tandem duplication slippage vs local +-100 bp TINS factor (for L >= 3)
        if L >= 3:
            # Proper normalized Bernoulli partition: immediate tandem dup (non-snapback) vs non-tandem
            p_tandem = (0.05, 0.08, 0.05, 0.22, 0.60)
            is_tandem_slip = ev.is_tandem_ins and (ev.tins_strand != "snapback")
            for k in range(K_PATHWAYS):
                ll[k] += math.log(p_tandem[k] if is_tandem_slip else (1.0 - p_tandem[k]))

            if not is_tandem_slip:
                # Non-tandem insertion: calibrated local +-100 bp TINS surprise S_tins = -log10(p_tins_dinuc)
                # Under non-TMEJ (cNHEJ, MMBIR, SSA), S_tins follows calibrated null Exp(ln(10));
                # Under TMEJ, local templating produces heavy tail Exp(0.45).
                s_tins = min(max(0.0, ev.tins_neg_log10_p_dinuc), 10.0)
                ll[IDX_CNHEJ] += _log_exp_density(s_tins, LN10)
                ll[IDX_TMEJ] += _log_exp_density(s_tins, 0.45)
                ll[IDX_SSA] += _log_exp_density(s_tins, LN10)
                ll[IDX_MMBIR] += _log_exp_density(s_tins, LN10)
                ll[IDX_ARTIFACT] += _log_exp_density(s_tins, 1.40)

                if s_tins >= 1.0:
                    # Normalized conditional Bernoulli for snap-back fold-back orientation given strong TINS hit
                    p_snap = (0.45, 0.65, 0.45, 0.45, 0.45)
                    is_snap = ev.tins_strand == "snapback"
                    for k in range(K_PATHWAYS):
                        ll[k] += math.log(p_snap[k] if is_snap else (1.0 - p_snap[k]))

    return ll


def score_junction_posteriors_fixed_prior(
    evidences: list[JunctionEvidence],
    pi: np.ndarray | None = None,
) -> np.ndarray:
    """Compute per-junction posteriors P(Z_J = k | J, pi) under a fixed prior pi (for per-junction AUROC)."""
    if pi is None:
        pi = np.full(K_PATHWAYS, 1.0 / K_PATHWAYS, dtype=np.float64)
    log_pi = np.log(np.clip(pi, 1e-12, 1.0))
    n = len(evidences)
    if n == 0:
        return np.zeros((0, K_PATHWAYS), dtype=np.float64)
    log_em = np.vstack([junction_log_emissions(ev) for ev in evidences])
    log_joint = log_em + log_pi[None, :]
    log_norm = logsumexp(log_joint, axis=1, keepdims=True)
    return np.exp(log_joint - log_norm)


def fit_sample_mixture(
    evidences: list[JunctionEvidence],
    alpha: float = 0.5,
    max_iter: int = 100,
    tol: float = 1e-7,
) -> MixtureFit:
    """Fit per-sample 5-component MAP mixture weights via EM with Dirichlet(alpha) prior.

    Returns exact finite-sample 95% credible intervals on normalized biological TMEJ and cNHEJ
    fractions via Beta marginals of the Dirichlet posterior over biological components (0..3).
    """
    n = len(evidences)
    alpha_vec = np.full(K_PATHWAYS, float(alpha), dtype=np.float64)
    if n == 0:
        pi_5 = {p: 1.0 / K_PATHWAYS for p in PATHWAYS}
        pi_bio = {p: 0.25 for p in PATHWAYS[:4]}
        eff = {p: 0.0 for p in PATHWAYS}
        ci = (float(beta_dist.ppf(0.025, alpha, 3 * alpha)), float(beta_dist.ppf(0.975, alpha, 3 * alpha)))
        return MixtureFit(
            n_junctions=0,
            n_eff_bio=0.0,
            pi_5=pi_5,
            pi_bio=pi_bio,
            eff_counts=eff,
            tmej_bio_ci95=ci,
            cnhej_bio_ci95=ci,
            posteriors=np.zeros((0, K_PATHWAYS), dtype=np.float64),
            log_likelihood=0.0,
            n_iter=0,
        )

    log_em = np.vstack([junction_log_emissions(ev) for ev in evidences])
    pi = np.full(K_PATHWAYS, 1.0 / K_PATHWAYS, dtype=np.float64)
    prev_ll = -math.inf
    n_iter = 0
    q = np.zeros_like(log_em)

    for it in range(1, max_iter + 1):
        n_iter = it
        log_joint = log_em + np.log(np.clip(pi, 1e-12, 1.0))[None, :]
        log_norm = logsumexp(log_joint, axis=1, keepdims=True)
        q = np.exp(log_joint - log_norm)
        ll_val = float(np.sum(log_norm))

        eff_counts = np.sum(q, axis=0)
        # MAP M-step under Dirichlet(alpha + 1) mode vs posterior mean (alpha + eff_counts):
        # Posterior mean keeps weights strictly interior & smooth even at very small N!
        pi_new = (eff_counts + alpha_vec) / (n + np.sum(alpha_vec))
        if abs(ll_val - prev_ll) < tol and float(np.max(np.abs(pi_new - pi))) < tol:
            pi = pi_new
            prev_ll = ll_val
            break
        pi = pi_new
        prev_ll = ll_val

    # Final E-step at converged `pi` so `q`, `eff_counts`, and `log_likelihood` match `pi` identically
    log_joint = log_em + np.log(np.clip(pi, 1e-12, 1.0))[None, :]
    log_norm = logsumexp(log_joint, axis=1, keepdims=True)
    q = np.exp(log_joint - log_norm)
    prev_ll = float(np.sum(log_norm))
    eff_counts = np.sum(q, axis=0)
    bio_counts = eff_counts[:4]
    bio_alpha = alpha_vec[:4]
    n_eff_bio = float(np.sum(bio_counts))
    post_bio_params = bio_counts + bio_alpha
    post_bio_sum = float(np.sum(post_bio_params))
    pi_bio_arr = post_bio_params / post_bio_sum

    tmej_a = float(post_bio_params[IDX_TMEJ])
    tmej_b = post_bio_sum - tmej_a
    tmej_ci = (float(beta_dist.ppf(0.025, tmej_a, tmej_b)), float(beta_dist.ppf(0.975, tmej_a, tmej_b)))

    cnhej_a = float(post_bio_params[IDX_CNHEJ])
    cnhej_b = post_bio_sum - cnhej_a
    cnhej_ci = (float(beta_dist.ppf(0.025, cnhej_a, cnhej_b)), float(beta_dist.ppf(0.975, cnhej_a, cnhej_b)))

    return MixtureFit(
        n_junctions=n,
        n_eff_bio=n_eff_bio,
        pi_5={p: float(pi[i]) for i, p in enumerate(PATHWAYS)},
        pi_bio={p: float(pi_bio_arr[i]) for i, p in enumerate(PATHWAYS[:4])},
        eff_counts={p: float(eff_counts[i]) for i, p in enumerate(PATHWAYS)},
        tmej_bio_ci95=tmej_ci,
        cnhej_bio_ci95=cnhej_ci,
        posteriors=q,
        log_likelihood=prev_ll,
        n_iter=n_iter,
    )


def compute_delta_tmej(
    clonal_fit: MixtureFit,
    subclonal_fit: MixtureFit,
    alpha: float = 0.5,
    n_draws: int = 10_000,
    seed: int = 20261204,
) -> dict[str, float]:
    """Compute Delta_TMEJ = pi_TMEJ^subclonal - pi_TMEJ^clonal with exact Beta-difference CI."""
    rng = np.random.default_rng(seed)

    def _beta_params(fit: MixtureFit) -> tuple[float, float]:
        a = fit.eff_counts["TMEJ"] + alpha
        b = (fit.n_eff_bio - fit.eff_counts["TMEJ"]) + 3.0 * alpha
        return max(a, 1e-6), max(b, 1e-6)

    a_c, b_c = _beta_params(clonal_fit)
    a_s, b_s = _beta_params(subclonal_fit)
    draws_c = rng.beta(a_c, b_c, size=n_draws)
    draws_s = rng.beta(a_s, b_s, size=n_draws)
    diff = draws_s - draws_c
    return {
        "pi_tmej_clonal": float(clonal_fit.pi_bio["TMEJ"]),
        "pi_tmej_subclonal": float(subclonal_fit.pi_bio["TMEJ"]),
        "delta_tmej": float(subclonal_fit.pi_bio["TMEJ"] - clonal_fit.pi_bio["TMEJ"]),
        "delta_ci95_lo": float(np.quantile(diff, 0.025)),
        "delta_ci95_hi": float(np.quantile(diff, 0.975)),
        "prob_reversion_lt0": float(np.mean(diff < 0.0)),
        "prob_rising_gt0": float(np.mean(diff > 0.0)),
    }
