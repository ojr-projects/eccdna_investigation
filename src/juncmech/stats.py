"""Shared statistical inference utilities for juncmech (paired bootstrap AUROC, Wilson CI, BH-FDR, patient-clustered inference).

All helpers are deterministic (fixed RNG seeds) and unit-tested in tests/test_core_invariants.py.
"""

from __future__ import annotations

import math
from collections import defaultdict
from typing import Sequence

import numpy as np
from scipy.stats import mannwhitneyu
from sklearn.metrics import roc_auc_score


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float]:
    """Exact Wilson score interval for a binomial proportion k / n."""
    if n <= 0:
        return (0.0, 1.0)
    p = k / n
    z2 = z * z
    denom = 1.0 + z2 / n
    center = (p + z2 / (2.0 * n)) / denom
    half = (z / denom) * math.sqrt((p * (1.0 - p) + z2 / (4.0 * n)) / n)
    return (max(0.0, center - half), min(1.0, center + half))


def bh_fdr(pvals: Sequence[float]) -> list[float]:
    """Benjamini-Hochberg FDR adjusted q-values preserving input order (NaNs preserved)."""
    arr = np.asarray(pvals, dtype=np.float64)
    out = np.full_like(arr, np.nan)
    valid = np.isfinite(arr)
    m = int(valid.sum())
    if m == 0:
        return [float(x) for x in out]
    pv = arr[valid]
    order = np.argsort(pv)
    ranked = pv[order]
    q = np.empty(m, dtype=np.float64)
    prev = 1.0
    for i in range(m - 1, -1, -1):
        val = min(prev, ranked[i] * m / (i + 1))
        q[i] = min(1.0, max(0.0, val))
        prev = q[i]
    inv = np.empty(m, dtype=np.float64)
    inv[order] = q
    out[valid] = inv
    return [float(x) for x in out]


def paired_bootstrap_delta_auroc(
    y_true: np.ndarray,
    score_a: np.ndarray,
    score_b: np.ndarray,
    n_boot: int = 2000,
    seed: int = 42,
) -> dict[str, float | list[float] | None]:
    """Stratified paired bootstrap for AUROC(score_a) - AUROC(score_b) with 95% CI."""
    y = np.asarray(y_true, dtype=int)
    a = np.asarray(score_a, dtype=np.float64)
    b = np.asarray(score_b, dtype=np.float64)
    mask = np.isfinite(a) & np.isfinite(b)
    y, a, b = y[mask], a[mask], b[mask]
    pos_idx = np.flatnonzero(y == 1)
    neg_idx = np.flatnonzero(y == 0)
    if len(pos_idx) < 2 or len(neg_idx) < 2:
        return {"auroc_a": None, "auroc_b": None, "delta": None, "ci95": [None, None], "n_pos": int(len(pos_idx)), "n_neg": int(len(neg_idx))}

    auc_a = float(roc_auc_score(y, a))
    auc_b = float(roc_auc_score(y, b))
    delta = auc_a - auc_b

    rng = np.random.default_rng(seed)
    n_pos, n_neg = len(pos_idx), len(neg_idx)
    deltas = np.empty(n_boot, dtype=np.float64)
    y_boot = np.concatenate([np.ones(n_pos, dtype=int), np.zeros(n_neg, dtype=int)])
    for i in range(n_boot):
        ip = pos_idx[rng.integers(0, n_pos, size=n_pos)]
        in_ = neg_idx[rng.integers(0, n_neg, size=n_neg)]
        idx = np.concatenate([ip, in_])
        deltas[i] = roc_auc_score(y_boot, a[idx]) - roc_auc_score(y_boot, b[idx])

    lo, hi = np.percentile(deltas, [2.5, 97.5])
    return {
        "auroc_a": round(auc_a, 4),
        "auroc_b": round(auc_b, 4),
        "delta": round(delta, 4),
        "ci95": [round(float(lo), 4), round(float(hi), 4)],
        "n_pos": int(n_pos),
        "n_neg": int(n_neg),
    }


def patient_cluster_bootstrap_pi(
    patient_ids: Sequence[str],
    posteriors_5: np.ndarray,
    n_boot: int = 1000,
    seed: int = 42,
) -> dict[str, list[float]]:
    """Patient-clustered bootstrap 95% CIs for pooled 4-pathway biological proportions (resampling patients)."""
    by_pt: dict[str, np.ndarray] = {}
    acc: dict[str, list[np.ndarray]] = defaultdict(list)
    for pid, row in zip(patient_ids, posteriors_5):
        acc[pid].append(row)
    pt_sums = np.array([np.sum(v, axis=0) for v in acc.values()], dtype=np.float64)
    n_pts = len(pt_sums)
    if n_pts == 0:
        return {k: [0.0, 0.0] for k in ("cNHEJ", "TMEJ", "SSA", "MMBIR", "Artifact")}

    rng = np.random.default_rng(seed)
    boot_bio = np.empty((n_boot, 4), dtype=np.float64)
    boot_art = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        idx = rng.integers(0, n_pts, size=n_pts)
        s = pt_sums[idx].sum(axis=0)
        tot = max(1e-12, float(s.sum()))
        bio_tot = max(1e-12, float(s[:4].sum()))
        boot_bio[b] = s[:4] / bio_tot
        boot_art[b] = s[4] / tot

    out: dict[str, list[float]] = {}
    for j, name in enumerate(("cNHEJ", "TMEJ", "SSA", "MMBIR")):
        lo, hi = np.percentile(boot_bio[:, j], [2.5, 97.5])
        out[name] = [round(float(lo), 4), round(float(hi), 4)]
    lo_a, hi_a = np.percentile(boot_art, [2.5, 97.5])
    out["Artifact"] = [round(float(lo_a), 4), round(float(hi_a), 4)]
    return out


def patient_clustered_pathway_contrast(
    pids_a: Sequence[str],
    w_num_a: np.ndarray,
    w_den_a: np.ndarray,
    pids_b: Sequence[str],
    w_num_b: np.ndarray,
    w_den_b: np.ndarray,
    n_boot: int = 2000,
    seed: int = 42,
) -> dict[str, float | list[float] | int | None]:
    """Zero-shrinkage patient-clustered count-level contrast between disjoint patient sets A and B.

    Each patient i contributes (sum_j r_{i,j,k}, sum_j r_{i,j,bio}) with ZERO Dirichlet prior alpha.
    Computes:
      1. Junction-weighted ratio estimate & patient-cluster bootstrap 95% CI + two-sided p-value;
      2. Unweighted patient-level mean proportion (equal weight per patient) + MWU p-value.
    """
    def _agg(pids: Sequence[str], num: np.ndarray, den: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        na: dict[str, float] = defaultdict(float)
        da: dict[str, float] = defaultdict(float)
        for p, x, y in zip(pids, num, den):
            na[p] += float(x)
            da[p] += float(y)
        keys = sorted(na.keys())
        return np.array([na[k] for k in keys], dtype=np.float64), np.array([da[k] for k in keys], dtype=np.float64)

    num_a, den_a = _agg(pids_a, w_num_a, w_den_a)
    num_b, den_b = _agg(pids_b, w_num_b, w_den_b)
    # Keep patients with positive biological denominator
    ma = den_a > 1e-6
    mb = den_b > 1e-6
    num_a, den_a = num_a[ma], den_a[ma]
    num_b, den_b = num_b[mb], den_b[mb]
    na_pts, nb_pts = len(num_a), len(num_b)
    if na_pts < 5 or nb_pts < 5:
        return {"n_pts_a": int(na_pts), "n_pts_b": int(nb_pts), "cluster_diff": None}

    rate_a = float(num_a.sum() / den_a.sum())
    rate_b = float(num_b.sum() / den_b.sum())
    diff = rate_a - rate_b

    rng = np.random.default_rng(seed)
    diffs = np.empty(n_boot, dtype=np.float64)
    for i in range(n_boot):
        ia = rng.integers(0, na_pts, size=na_pts)
        ib = rng.integers(0, nb_pts, size=nb_pts)
        ra = num_a[ia].sum() / max(1e-12, den_a[ia].sum())
        rb = num_b[ib].sum() / max(1e-12, den_b[ib].sum())
        diffs[i] = ra - rb
    lo, hi = np.percentile(diffs, [2.5, 97.5])
    # Two-sided bootstrap p-value (null = 0)
    p_boot = float(2.0 * min((diffs <= 0.0).mean(), (diffs >= 0.0).mean()))
    p_boot = max(p_boot, 1.0 / (n_boot + 1))

    # Equal-weight per-patient unshrunk proportions (no alpha!)
    pt_a = num_a / den_a
    pt_b = num_b / den_b
    _, p_mwu = mannwhitneyu(pt_a, pt_b, alternative="two-sided")

    return {
        "n_pts_a": int(na_pts),
        "n_pts_b": int(nb_pts),
        "cluster_rate_a": round(rate_a, 4),
        "cluster_rate_b": round(rate_b, 4),
        "cluster_diff": round(diff, 4),
        "cluster_diff_ci95": [round(float(lo), 4), round(float(hi), 4)],
        "cluster_boot_p": float(f"{p_boot:.3e}"),
        "patient_unshrunk_mean_a": round(float(pt_a.mean()), 4),
        "patient_unshrunk_mean_b": round(float(pt_b.mean()), 4),
        "patient_unshrunk_med_a": round(float(np.median(pt_a)), 4),
        "patient_unshrunk_med_b": round(float(np.median(pt_b)), 4),
        "patient_unshrunk_mwu_p": float(f"{p_mwu:.3e}"),
    }
