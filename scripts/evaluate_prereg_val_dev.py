"""Executable Pre-Registration Evaluator for juncmech (AUDIT 1 Steers 15-20).

Reads ONLY the persisted summary JSON and per-sample/per-tumor TSV outputs of a named split
(DEV default; VAL_DEV / VAULT_FINAL only after AUDIT 1 / AUDIT 2 clear) and evaluates every
pre-registered primary endpoint in docs/PREREG_VAL_DEV.md using the EXACT multiplicity and
decision rules. Zero manual post-unseal calculation required.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import chi2 as chi2_dist, mannwhitneyu
from sklearn.metrics import roc_auc_score

from juncmech.stats import bh_fdr

REPO_ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = REPO_ROOT / "results"


def holm_adjust(pvals: list[float]) -> list[float]:
    """Exact Holm-Bonferroni step-down adjusted p-values preserving input order."""
    m = len(pvals)
    order = np.argsort(pvals)
    adj = np.empty(m, dtype=np.float64)
    prev = 0.0
    for rank, idx in enumerate(order):
        val = min(1.0, max(prev, float(pvals[idx]) * (m - rank)))
        adj[idx] = val
        prev = val
    return [float(x) for x in adj]


def paired_bootstrap_one_sided_margin(
    y_true: np.ndarray,
    score_a: np.ndarray,
    score_b: np.ndarray,
    margin: float = 0.0,
    n_boot: int = 2000,
    seed: int = 42,
) -> dict[str, float | list[float]]:
    """Stratified paired bootstrap testing H0: AUROC(A) - AUROC(B) <= margin vs H1: > margin."""
    y = np.asarray(y_true, dtype=int)
    a = np.asarray(score_a, dtype=np.float64)
    b = np.asarray(score_b, dtype=np.float64)
    mask = np.isfinite(a) & np.isfinite(b)
    y, a, b = y[mask], a[mask], b[mask]
    pos_idx = np.flatnonzero(y == 1)
    neg_idx = np.flatnonzero(y == 0)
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
    # Exact one-sided bootstrap p-value against H0: delta <= margin (finite-sample +1/(B+1) floor)
    p_one = float((1 + int((deltas <= margin).sum())) / (n_boot + 1))
    return {
        "auroc_a": round(auc_a, 4),
        "auroc_b": round(auc_b, 4),
        "delta": round(delta, 4),
        "ci95": [round(float(lo), 4), round(float(hi), 4)],
        "margin": margin,
        "p_one_sided": float(f"{p_one:.4e}"),
        "n_pos": int(n_pos),
        "n_neg": int(n_neg),
    }


def unpenalized_logistic_lrt(X_base: np.ndarray, x_add: np.ndarray, y: np.ndarray) -> dict[str, float]:
    """Unpenalized MLE logistic regression LRT adding x_add on top of X_base (incl. intercept)."""
    y_f = np.asarray(y, dtype=np.float64)

    def _fit_mle(X: np.ndarray) -> tuple[np.ndarray, float]:
        # Standardize non-constant columns internally for numerical stability, then unscale beta
        X_in = np.asarray(X, dtype=np.float64)
        means = X_in.mean(axis=0)
        stds = X_in.std(axis=0)
        stds[stds < 1e-12] = 1.0
        Z = (X_in - means) / stds
        Z = np.column_stack([np.ones(len(y_f)), Z])

        def _nll_grad(w: np.ndarray) -> tuple[float, np.ndarray]:
            eta = np.clip(Z @ w, -30.0, 30.0)
            p = 1.0 / (1.0 + np.exp(-eta))
            nll = float(np.sum(np.logaddexp(0.0, eta) - y_f * eta))
            grad = Z.T @ (p - y_f)
            return nll, grad

        res = minimize(_nll_grad, np.zeros(Z.shape[1]), jac=True, method="BFGS", options={"gtol": 1e-8, "maxiter": 500})
        w = res.x
        beta_unscaled = w[1:] / stds
        return beta_unscaled, -float(res.fun)

    _, ll_base = _fit_mle(X_base)
    X_full = np.column_stack([X_base, x_add])
    beta_full, ll_full = _fit_mle(X_full)
    chi2_stat = max(0.0, 2.0 * (ll_full - ll_base))
    p_val = float(chi2_dist.sf(chi2_stat, df=1))
    return {
        "beta_added": round(float(beta_full[-1]), 4),
        "lrt_chi2_df1": round(chi2_stat, 3),
        "lrt_p": float(f"{p_val:.3e}"),
        "n": int(len(y_f)),
        "n_pos": int(y_f.sum()),
    }


def evaluate_family1_gate1(split_tag: str) -> dict[str, object]:
    tsv = OUT_DIR / "gate1" / f"gate1_per_sample_{split_tag}.tsv"
    sdf = pd.read_csv(tsv, sep="\t")
    s_eval = sdf[
        (sdf["aph_status"] == "LOW_APH")
        & (sdf["n_junctions"] >= 20)
        & (sdf["pathway_arm"].isin(["WT", "LIG4_KO", "NHEJi_NU7441", "POLQ_KO", "POLQi_ART558", "POLQi_NVB"]))
    ].copy()
    y = s_eval["pathway_arm"].isin(["WT", "LIG4_KO", "NHEJi_NU7441"]).astype(int).to_numpy()

    # G1-P1: paired bootstrap superiority pi_bio_TMEJ > baseline_exact_mh2_frac + point AUROC >= 0.80
    p1 = paired_bootstrap_one_sided_margin(
        y, s_eval["pi_bio_TMEJ"].to_numpy(), s_eval["baseline_exact_mh2_frac"].to_numpy(), margin=0.0, n_boot=2000, seed=42
    )
    # G1-P2: one-sided MWU on tins_ge15_frac across ALL LOW_APH cell lines + POLQ_KO median <= 0.01
    t_act = s_eval.loc[y == 1, "tins_ge15_frac"].dropna().to_numpy()
    t_blk = s_eval.loc[y == 0, "tins_ge15_frac"].dropna().to_numpy()
    _, p_mwu = mannwhitneyu(t_act, t_blk, alternative="greater")
    polq_ko = s_eval[s_eval["pathway_arm"] == "POLQ_KO"]["tins_ge15_frac"].dropna()
    polq_ko_med = round(float(polq_ko.median()), 4) if len(polq_ko) else math.nan

    holm_ps = holm_adjust([float(p1["p_one_sided"]), float(p_mwu)])
    p1_pass = (holm_ps[0] < 0.05) and (float(p1["auroc_a"]) >= 0.80)
    p2_pass = (holm_ps[1] < 0.05) and (not math.isnan(polq_ko_med)) and (polq_ko_med <= 0.01)
    fam_pass = p1_pass and p2_pass

    return {
        "family": "Family 1 — Gate 1 (svCapture Within-Batch Technical Replication)",
        "multiplicity": "Holm-Bonferroni across m = 2 (FWER alpha = 0.05)",
        "decision_rule": "PASS iff BOTH G1-P1 and G1-P2 pass Holm p < 0.05 plus point constraints (AUROC >= 0.80, POLQ_KO TINS med <= 0.01)",
        "n_active": int(y.sum()),
        "n_blocked": int((y == 0).sum()),
        "endpoints": {
            "G1-P1": {
                **p1,
                "holm_p": float(f"{holm_ps[0]:.4e}"),
                "point_auroc_ge_080": float(p1["auroc_a"]) >= 0.80,
                "pass": p1_pass,
            },
            "G1-P2": {
                "active_tins_med": round(float(np.median(t_act)), 4),
                "blocked_tins_med": round(float(np.median(t_blk)), 4),
                "polq_ko_n": int(len(polq_ko)),
                "polq_ko_tins_med": polq_ko_med,
                "p_one_sided_mwu": float(f"{float(p_mwu):.4e}"),
                "holm_p": float(f"{holm_ps[1]:.4e}"),
                "polq_ko_med_le_001": (not math.isnan(polq_ko_med)) and (polq_ko_med <= 0.01),
                "pass": p2_pass,
            },
        },
        "family_pass": fam_pass,
    }


def evaluate_family2_gate2a(split_tag: str) -> dict[str, object]:
    tsv = OUT_DIR / "gate2a" / f"gate2a_per_tumor_{split_tag}.tsv"
    df = pd.read_csv(tsv, sep="\t")
    eval_df = df[df["brca_biallelic"] | (~df["hrr_driver"])].copy()
    y = eval_df["brca_biallelic"].astype(int).to_numpy()

    act = eval_df["tmej_activity_score"].to_numpy(dtype=np.float64)
    pi_v = eval_df["pi_bio_TMEJ"].to_numpy(dtype=np.float64)
    id6_c = eval_df["id6_count"].fillna(0.0).to_numpy(dtype=np.float64)
    id6_f = eval_df["id6_frac"].fillna(0.0).to_numpy(dtype=np.float64)
    mh2_f = eval_df["baseline_del_mh2_frac_zero"].to_numpy(dtype=np.float64)
    n_jxn = eval_df["n_jxn_all"].to_numpy(dtype=np.float64)

    # G2A-P1: Non-inferiority of tmej_activity_score vs id6_count at tightened margin -0.01 (Steer 20)
    p1 = paired_bootstrap_one_sided_margin(y, act, id6_c, margin=-0.01, n_boot=2000, seed=42)
    # G2A-P2: Superiority of pi_bio_TMEJ vs 1-line exact-MH fraction baseline_del_mh2_frac_zero (Steer 16: explicitly vs exact-MH only)
    p2 = paired_bootstrap_one_sided_margin(y, pi_v, mh2_f, margin=0.0, n_boot=2000, seed=42)

    holm_ps = holm_adjust([float(p1["p_one_sided"]), float(p2["p_one_sided"])])
    p1_pass = holm_ps[0] < 0.05
    p2_pass = holm_ps[1] < 0.05
    fam_pass = p1_pass and p2_pass

    # Secondary / diagnostic unpenalized logistic LRTs & id6_frac non-inferiority (Steer 16)
    lrt_burden = unpenalized_logistic_lrt(np.log1p(n_jxn).reshape(-1, 1), pi_v, y)
    lrt_burden_id6 = unpenalized_logistic_lrt(np.column_stack([np.log1p(n_jxn), np.log1p(id6_c)]), pi_v, y)

    # Histology-stratified among histologies with >= 1 BRCA_biallelic case
    case_hists = set(eval_df.loc[eval_df["brca_biallelic"], "histology"].unique())
    sub_h = eval_df[eval_df["histology"].isin(case_hists)].copy()
    yh = sub_h["brca_biallelic"].astype(int).to_numpy()
    hdum = pd.get_dummies(sub_h["histology"], drop_first=True, dtype=float).to_numpy()
    X_hist_id6 = np.column_stack([hdum, np.log1p(sub_h["id6_count"].fillna(0.0).to_numpy(dtype=np.float64))])
    lrt_hist_id6 = unpenalized_logistic_lrt(X_hist_id6, sub_h["pi_bio_TMEJ"].to_numpy(dtype=np.float64), yh)
    ni_id6_frac = paired_bootstrap_one_sided_margin(y, pi_v, id6_f, margin=-0.01, n_boot=2000, seed=42)

    return {
        "family": "Family 2 — Gate 2A (PCAWG Short-Read MAF Non-Inferiority to ID6 & Superiority vs Exact-MH)",
        "multiplicity": "Holm-Bonferroni across m = 2 (FWER alpha = 0.05)",
        "decision_rule": "PASS iff BOTH G2A-P1 (non-inferiority vs id6_count within 0.01) and G2A-P2 (superiority vs exact-MH fraction) pass Holm p < 0.05",
        "pivot_note": "Value beyond ID6 within histology is NOT established on DEV short-read MAFs (Steer 16); Family 2 tests non-inferiority to ID6 + superiority over 1-line exact-MH.",
        "endpoints": {
            "G2A-P1": {**p1, "holm_p": float(f"{holm_ps[0]:.4e}"), "pass": p1_pass},
            "G2A-P2": {**p2, "holm_p": float(f"{holm_ps[1]:.4e}"), "pass": p2_pass},
        },
        "secondary_diagnostics_unpenalized": {
            "pi_bio_TMEJ_noninferiority_vs_id6_frac_margin_001": ni_id6_frac,
            "lrt_over_log1p_n_jxn_all": lrt_burden,
            "lrt_over_log1p_n_jxn_plus_log1p_id6_count": lrt_burden_id6,
            "lrt_over_histology_plus_log1p_id6_count": lrt_hist_id6,
        },
        "family_pass": fam_pass,
    }


def evaluate_family3_gate2b(split_tag: str) -> dict[str, object]:
    jpath = OUT_DIR / "gate2b" / ("gate2b_summary.json" if split_tag == "dev" else f"gate2b_summary_{split_tag}.json")
    data = json.loads(jpath.read_text(encoding="utf-8"))
    svt = data["svtype_patient_clustered_tests"]

    # Pre-registered m = 3 topology-controlled MMBIR-like contrasts (Steers 15a, 17, 19)
    specs = [
        ("G2B-P1", "ecDNA_vs_BFB__deletion-like", "MMBIR_like", +1),
        ("G2B-P2", "ecDNA_vs_BFB__inversion", "MMBIR_like", +1),
        ("G2B-P3", "ecDNA_vs_Linear__deletion-like", "MMBIR_like", +1),
    ]
    raw_ps = []
    rows = {}
    for eid, key, pw, exp_sign in specs:
        d = svt[key][pw]
        diff = float(d["cluster_diff"])
        p_boot = float(d["cluster_boot_p"])
        # Convert two-sided bootstrap p to directional consistency check (wrong direction -> p = 1.0)
        p_dir = p_boot if (diff * exp_sign > 0) else 1.0
        raw_ps.append(p_dir)
        pt_diff = float(d["patient_unshrunk_mean_a"]) - float(d["patient_unshrunk_mean_b"])
        pt_mwu_p = float(d["patient_unshrunk_mwu_p"])
        pt_concordant = (pt_diff * exp_sign > 0) and (pt_mwu_p < 0.05)
        rows[eid] = {
            "contrast_key": f"{key}::{pw}",
            "n_pts_a": d["n_pts_a"],
            "n_pts_b": d["n_pts_b"],
            "cluster_diff": diff,
            "cluster_diff_ci95": d["cluster_diff_ci95"],
            "cluster_boot_p_two_sided": p_boot,
            "patient_weighted_mean_diff": round(pt_diff, 4),
            "patient_weighted_mwu_p": pt_mwu_p,
            "patient_weighted_concordant": pt_concordant,
        }

    bh_qs = bh_fdr(raw_ps)
    n_pass = 0
    for (eid, _, _, _), qv in zip(specs, bh_qs):
        ep = rows[eid]
        passed = qv < 0.05
        ep["bh_q_m3"] = float(f"{qv:.4e}")
        ep["pass"] = passed
        if passed and ep["patient_weighted_concordant"]:
            ep["status_label"] = "PASS (concordant junction- & patient-weighted)"
        elif passed:
            ep["status_label"] = "PASS (junction-weighted only; patient-weighted discordant)"
        else:
            ep["status_label"] = "FAIL"
        if passed:
            n_pass += 1

    fam_pass = bool(rows["G2B-P1"]["pass"] and n_pass >= 2)
    return {
        "family": "Family 3 — Gate 2B (HMF AmpliconRepository Topology-Controlled MMBIR-like Contrasts)",
        "estimand": "Fixed-uniform-prior (1/5) junction-weighted posterior mean (no per-patient Dirichlet shrinkage), with unweighted patient-level MWU as mandatory sensitivity",
        "multiplicity": "BH-FDR across ONLY the m = 3 pre-registered Family 3 primaries (q < 0.05)",
        "decision_rule": "PASS iff G2B-P1 passes BH q < 0.05 AND >= 2/3 primaries pass BH q < 0.05 in the pre-registered direction",
        "endpoints": rows,
        "n_primary_passed": n_pass,
        "family_pass": fam_pass,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Evaluate pre-registered endpoints on a named split.")
    parser.add_argument("--split", default="DEV", choices=["DEV", "VAL_DEV", "VAULT_FINAL"])
    parser.add_argument(
        "--families",
        default="1,2,3",
        help="Comma-separated family indices to evaluate (e.g. '1,2' for VAULT_FINAL per AUDIT 2 Steer 23).",
    )
    args = parser.parse_args()
    split_name = args.split
    split_tag = split_name.lower()
    fams = {int(x.strip()) for x in args.families.split(",") if x.strip()}

    report: dict[str, object] = {
        "split": f"{split_name}_ONLY",
        "families_evaluated": sorted(fams),
        "overall_decision_rule": (
            "Overall PASS iff all evaluated families pass; non-passing families are labelled "
            "'contradicted' if primary point estimate <= 0 or 95% CI excludes DEV effect, else 'not replicated (inconclusive)'."
        ),
    }

    md = [f"# Pre-Registered Endpoint Evaluation — `{split_name}` Split (Families `{','.join(str(x) for x in sorted(fams))}`)", ""]
    fam_passes: list[bool] = []

    if 1 in fams:
        f1 = evaluate_family1_gate1(split_tag)
        report["family_1_gate1"] = f1
        fam_passes.append(bool(f1["family_pass"]))
    if 2 in fams:
        f2 = evaluate_family2_gate2a(split_tag)
        report["family_2_gate2a"] = f2
        fam_passes.append(bool(f2["family_pass"]))
    if 3 in fams:
        f3 = evaluate_family3_gate2b(split_tag)
        report["family_3_gate2b"] = f3
        fam_passes.append(bool(f3["family_pass"]))

    overall_pass = bool(fam_passes and all(fam_passes))
    report["overall_pass"] = overall_pass

    md.append(f"- **Overall Verdict:** `{'PASS (ALL EVALUATED FAMILIES)' if overall_pass else 'PARTIAL / FAIL'}`")
    md.append("")

    if 1 in fams:
        f1 = report["family_1_gate1"]
        p1_d = f1["endpoints"]["G1-P1"]
        f1_lbl = "PASS" if f1["family_pass"] else ("CONTRADICTED" if float(p1_d["delta"]) <= 0 or float(p1_d["ci95"][1]) < 0.3661 else "NOT REPLICATED (INCONCLUSIVE)")
        f1["interpretation_label"] = f1_lbl
        md.extend([
            f"## 1. {f1['family']} — `{f1_lbl}`",
            f"- Multiplicity: {f1['multiplicity']}",
            f"- Realised counts: `{f1['n_active']}` active vs `{f1['n_blocked']}` blocked",
            f"- `G1-P1`: `AUROC = {p1_d['auroc_a']}` vs `exact-MH {p1_d['auroc_b']}` (`Δ = {p1_d['delta']}`, 95% CI `{p1_d['ci95']}`, `Holm p = {p1_d['holm_p']}`) -> `{'PASS' if p1_d['pass'] else 'FAIL'}`",
            f"- `G1-P2`: `TINS` med active `{f1['endpoints']['G1-P2']['active_tins_med']}` vs blocked `{f1['endpoints']['G1-P2']['blocked_tins_med']}`, `POLQ_KO` med `{f1['endpoints']['G1-P2']['polq_ko_tins_med']}`, `Holm p = {f1['endpoints']['G1-P2']['holm_p']}` -> `{'PASS' if f1['endpoints']['G1-P2']['pass'] else 'FAIL'}`",
            "",
        ])

    if 2 in fams:
        f2 = report["family_2_gate2a"]
        p1_d, p2_d = f2["endpoints"]["G2A-P1"], f2["endpoints"]["G2A-P2"]
        f2_lbl = "PASS" if f2["family_pass"] else ("CONTRADICTED" if float(p2_d["delta"]) <= 0 or float(p1_d["delta"]) <= -0.01 else "NOT REPLICATED (INCONCLUSIVE)")
        f2["interpretation_label"] = f2_lbl
        sec = f2["secondary_diagnostics_unpenalized"]
        md.extend([
            f"## 2. {f2['family']} — `{f2_lbl}`",
            f"- Multiplicity: {f2['multiplicity']}",
            f"- `G2A-P1`: `tmej_activity` (`{p1_d['auroc_a']}`) vs `id6_count` (`{p1_d['auroc_b']}`), `Δ = {p1_d['delta']}`, 95% CI `{p1_d['ci95']}`, NI margin `-0.01`, `Holm p = {p1_d['holm_p']}` -> `{'PASS' if p1_d['pass'] else 'FAIL'}`",
            f"- `G2A-P2`: `pi_bio_TMEJ` (`{p2_d['auroc_a']}`) vs `exact_mh2_frac_all` (`{p2_d['auroc_b']}`), `Δ = {p2_d['delta']}`, 95% CI `{p2_d['ci95']}`, `Holm p = {p2_d['holm_p']}` -> `{'PASS' if p2_d['pass'] else 'FAIL'}`",
            f"- *Secondary unpenalized LRTs & `id6_frac` NI:* over `log1p(n_jxn_all)`: `chi2={sec['lrt_over_log1p_n_jxn_all']['lrt_chi2_df1']}, p={sec['lrt_over_log1p_n_jxn_all']['lrt_p']}`; over `log1p(n_jxn)+log1p(id6)`: `chi2={sec['lrt_over_log1p_n_jxn_plus_log1p_id6_count']['lrt_chi2_df1']}, p={sec['lrt_over_log1p_n_jxn_plus_log1p_id6_count']['lrt_p']}`; over `histology + log1p(id6)`: `chi2={sec['lrt_over_histology_plus_log1p_id6_count']['lrt_chi2_df1']}, p={sec['lrt_over_histology_plus_log1p_id6_count']['lrt_p']}`; `pi_bio_TMEJ` NI vs `id6_frac` (`-0.01`): `Δ={sec['pi_bio_TMEJ_noninferiority_vs_id6_frac_margin_001']['delta']}, p={sec['pi_bio_TMEJ_noninferiority_vs_id6_frac_margin_001']['p_one_sided']}`.",
            "",
        ])

    if 3 in fams:
        f3 = report["family_3_gate2b"]
        dev_ref = {"G2B-P1": 0.0957, "G2B-P2": 0.0711, "G2B-P3": 0.0607}
        for eid, ep in f3["endpoints"].items():
            if not ep["pass"]:
                if float(ep["cluster_diff"]) <= 0.0 or float(ep["cluster_diff_ci95"][1]) < dev_ref[eid]:
                    ep["status_label"] = "CONTRADICTED"
                else:
                    ep["status_label"] = "NOT REPLICATED (INCONCLUSIVE)"
        f3_lbl = "PASS" if f3["family_pass"] else ("CONTRADICTED" if f3["endpoints"]["G2B-P1"]["status_label"] == "CONTRADICTED" else "NOT REPLICATED (INCONCLUSIVE)")
        f3["interpretation_label"] = f3_lbl
        md.append(f"## 3. {f3['family']} — `{f3_lbl}`")
        md.append(f"- Multiplicity: {f3['multiplicity']}")
        for eid, ep in f3["endpoints"].items():
            md.append(
                f"- `{eid}` (`{ep['contrast_key']}`, `{ep['n_pts_a']}` vs `{ep['n_pts_b']}` disj pts): "
                f"junction-weighted diff = `{ep['cluster_diff']:+.4f}` (95% CI `{ep['cluster_diff_ci95']}`, `BH q = {ep['bh_q_m3']}`); "
                f"patient-weighted diff = `{ep['patient_weighted_mean_diff']:+.4f}` (`MWU p = {ep['patient_weighted_mwu_p']:.2e}`) -> `{ep['status_label']}`"
            )
        md.append("")

    out_json = OUT_DIR / f"prereg_eval_{split_tag}.json"
    out_json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    out_md = OUT_DIR / f"PREREG_EVAL_{split_name}.md"
    out_md.write_text("\n".join(md), encoding="utf-8", newline="\n")
    print(f"Done! Wrote {out_json} and {out_md}")
    print(out_md.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
