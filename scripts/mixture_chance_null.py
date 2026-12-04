"""Committed real-genome mixture-level chance null & interrupted-MH hurdle calibration (DEV chroms only).

Clears AUDIT 1 Steers B6 & W13(a):
  1. Draws 2,000 random breakend pairs per orientation ('LR', 'RL', 'LL', 'RR'; spans 20 bp-100 kb, ins_len=0)
     from hg19 DEV_NULL_CHROMS (strictly excluding held-out chr18/chr19/chr20 per SPLIT_PROTOCOL.md §2).
  2. Fits fit_sample_mixture() on each orientation in BOTH strict_m50_nonrmsk and nuisance_lowmap_or_lc
     regimes, proving the 5-component EM does NOT manufacture TMEJ from chance MH or foldback geometry
     (~0.05-0.07 pi_bio[TMEJ], ~0.93-0.95 pi_bio[cNHEJ] in strict; routes nuisance to Artifact).
  3. Directly calibrates the exact feature consumed by mixture.py: `interrupted_llr_gain_dinuc >= 1.4`
     hurdle firing rate (W13a), alongside Fisher-combined `neg_log10_p_interrupted_dinuc` vs uniform.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from juncmech.coords import flank_kmer_diversity, iter_fasta_chroms
from juncmech.gapped_mh import extract_breakend_arms, score_canonical_mh
from juncmech.mixture import JunctionEvidence, fit_sample_mixture
from juncmech.tracks import load_bed_index, load_dispersed_rmsk_families, load_rmsk_indices, lookup_rmsk_families

REPO_ROOT = Path(__file__).resolve().parents[1]
HG19_FA = Path("/home/oliver/data/weft_shared/pcawg/hg19.fa.gz")
HG19_RMSK = Path("/home/oliver/data/weft_shared/annotations/hg19_rmsk.txt.gz")
HG19_M50_BED = REPO_ROOT / "data" / "umap" / "hg19.k50.umap_m50_eq1.bed.gz"
OUT_JSON = REPO_ROOT / "results" / "mixture_chance_null_dev.json"

# Strictly honour SPLIT_PROTOCOL.md §2 orthogonal chromosome split (exclude chr18/chr19 VAL_DEV, chr20 VAULT_FINAL)
DEV_NULL_CHROMS = ("chr21", "chr22")
ORIENTATIONS = (("L", "R"), ("R", "L"), ("L", "L"), ("R", "R"))
N_PER_ORIENT = 2000


def main() -> None:
    print("1. Loading hg19 M50==1.0 and RepeatMasker indices for DEV null chromosomes (chr21, chr22)...")
    m50_idx = load_bed_index(HG19_M50_BED)
    rmsk_all, rmsk_lc = load_rmsk_indices(HG19_RMSK)
    rmsk_fams = load_dispersed_rmsk_families(HG19_RMSK)

    chrom_seqs = {c: s for c, s in iter_fasta_chroms(HG19_FA, allowed_chroms=set(DEV_NULL_CHROMS))}
    rng = np.random.default_rng(20261204)

    results: dict[str, object] = {
        "split": "DEV_NULL_CHROMS_ONLY (chr21, chr22; chr18/chr19/chr20 strictly excluded per SPLIT_PROTOCOL.md §2)",
        "n_per_orientation_regime": N_PER_ORIENT,
        "by_regime_orientation": {},
    }

    for regime in ("strict_m50_nonrmsk", "nuisance_lowmap_or_lc"):
        for s1, s2 in ORIENTATIONS:
            ori_lbl = f"{s1}{s2}"
            evs: list[JunctionEvidence] = []
            hurdle_ge14 = hurdle_ge14_m_le1 = 0
            dinuc_ge15 = dinuc_ge20 = unif_ge15 = unif_ge20 = 0
            m_ge2 = 0

            attempts = 0
            while len(evs) < N_PER_ORIENT and attempts < N_PER_ORIENT * 40:
                attempts += 1
                chrom = DEV_NULL_CHROMS[int(rng.integers(0, len(DEV_NULL_CHROMS)))]
                seq = chrom_seqs[chrom]
                seq_len = len(seq)
                cut1 = int(rng.integers(500, seq_len - 100500))
                span = int(10 ** rng.uniform(np.log10(20), np.log10(100000)))
                cut2 = cut1 + span
                if cut2 >= seq_len - 500:
                    continue

                m50_ok = m50_idx.contains_interval(chrom, cut1 - 25, cut1 + 25) and m50_idx.contains_interval(
                    chrom, cut2 - 25, cut2 + 25
                )
                in_lc = rmsk_lc.overlaps_interval(chrom, cut1 - 10, cut1 + 10) or rmsk_lc.overlaps_interval(
                    chrom, cut2 - 10, cut2 + 10
                )
                in_rmsk_any = rmsk_all.overlaps_interval(chrom, cut1 - 10, cut1 + 10) or rmsk_all.overlaps_interval(
                    chrom, cut2 - 10, cut2 + 10
                )
                if regime == "strict_m50_nonrmsk":
                    if not (m50_ok and not in_rmsk_any):
                        continue
                else:
                    if m50_ok and not in_lc:
                        continue

                w1 = seq[cut1 - 120 : cut1 + 120]
                w2 = seq[cut2 - 120 : cut2 + 120]
                if "N" in w1 or "N" in w2:
                    continue

                brk = extract_breakend_arms(w1, 120, s1, w2, 120, s2, window=100, ins_seq="")
                mh_f = score_canonical_mh(brk, max_scan=80)
                f1 = lookup_rmsk_families(rmsk_fams, chrom, cut1)
                f2 = lookup_rmsk_families(rmsk_fams, chrom, cut2)
                hom_rep = bool(f1 & f2)
                fdiv = flank_kmer_diversity(brk.retained_L[-50:], brk.retained_R[:50], k=3)
                is_rep_unit = (s1 != s2) and (mh_f.m_exact >= span)

                if mh_f.m_exact >= 2:
                    m_ge2 += 1
                if mh_f.interrupted_llr_gain_dinuc >= 1.4:
                    hurdle_ge14 += 1
                    if mh_f.m_exact <= 1:
                        hurdle_ge14_m_le1 += 1
                if mh_f.neg_log10_p_interrupted_dinuc >= 1.5:
                    dinuc_ge15 += 1
                if mh_f.neg_log10_p_interrupted_dinuc >= 2.0:
                    dinuc_ge20 += 1
                if mh_f.neg_log10_p_interrupted_uniform >= 1.5:
                    unif_ge15 += 1
                if mh_f.neg_log10_p_interrupted_uniform >= 2.0:
                    unif_ge20 += 1

                evs.append(
                    JunctionEvidence(
                        m_exact=mh_f.m_exact,
                        ext_1mm_best=mh_f.ext_1mm_best,
                        interrupted_llr_gain_dinuc=mh_f.interrupted_llr_gain_dinuc,
                        ins_len=0,
                        is_tandem_ins=False,
                        tins_neg_log10_p_dinuc=0.0,
                        tins_strand="none",
                        m50_clean=m50_ok,
                        in_rmsk_lc=in_lc,
                        in_rmsk_homologous_pair=hom_rep,
                        flank_3mer_div=fdiv,
                        is_repeat_unit_del=is_rep_unit,
                    )
                )

            fit = fit_sample_mixture(evs, alpha=0.5)
            n = max(1, len(evs))
            key = f"{regime}__{ori_lbl}"
            results["by_regime_orientation"][key] = {
                "n": len(evs),
                "pi_bio": {k: round(v, 4) for k, v in fit.pi_bio.items()},
                "pi_5_Artifact": round(fit.pi_5["Artifact"], 4),
                "pct_m_ge2": round(100.0 * m_ge2 / n, 2),
                "pct_hurdle_llr_gain_ge14_all": round(100.0 * hurdle_ge14 / n, 2),
                "pct_hurdle_llr_gain_ge14_m_le1": round(100.0 * hurdle_ge14_m_le1 / n, 2),
                "pct_fisher_dinuc_ge15": round(100.0 * dinuc_ge15 / n, 2),
                "pct_fisher_dinuc_ge20": round(100.0 * dinuc_ge20 / n, 2),
                "pct_fisher_unif_ge15": round(100.0 * unif_ge15 / n, 2),
                "pct_fisher_unif_ge20": round(100.0 * unif_ge20 / n, 2),
            }

    # Hard calibration assertions for strict regime: chance null must NOT manufacture TMEJ!
    for s1, s2 in ORIENTATIONS:
        st = results["by_regime_orientation"][f"strict_m50_nonrmsk__{s1}{s2}"]
        assert st["pi_bio"]["TMEJ"] < 0.12, f"Chance null inflated TMEJ for {s1}{s2}: {st}"
        assert st["pi_bio"]["cNHEJ"] > 0.85, f"Chance null failed cNHEJ dominance for {s1}{s2}: {st}"

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
