"""Option B (Experiment 1): Direct Intra-Amplicon Distant-Template MMBIR Discovery (HMF DEV Only).

Tests whether non-local (tins_local < 1.5), non-tandem insertions >= 10 bp in HMF focal amplicons
carry genuine distant templates (> 100 bp away) elsewhere on the SAME amplicon's genomic graph
intervals (*_graph.txt), calibrated against exact size-matched shifted-amplicon real-genome nulls.

Strict Safeguards:
  - load_hmf_amplicon_split_guard(("DEV",)) as VERY FIRST statement (HMF VAULT_FINAL sealed!).
  - Exact canonical ins_seq orientation (amplicon_ins_to_canonical).
  - Excludes +-100 bp around both breakends so local Pol-theta TINS cannot contaminate distant MMBIR.
  - Size-matched shifted-amplicon real-genome null (+5 Mb / -5 Mb on same chroms) using the EXACT
    same ins_seq, plus Umap M50==1.0 & RepeatMasker strict vs nuisance oracle-fail check!
"""

from __future__ import annotations

import csv
import json
import math
import tarfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

from juncmech.coords import (
    amplicon_ins_to_canonical,
    amplicon_to_canonical_cuts,
    iter_fasta_chroms,
    normalize_chrom,
    revcomp,
)
from juncmech.gapped_mh import extract_breakend_arms
from juncmech.splits import load_hmf_amplicon_split_guard
from juncmech.stats import wilson_ci
from juncmech.tins import scan_breakend_tins
from juncmech.tracks import load_bed_index, load_rmsk_indices

REPO_ROOT = Path(__file__).resolve().parents[1]
HG19_FA = Path("/home/oliver/data/weft_shared/pcawg/hg19.fa.gz")
HG19_RMSK = Path("/home/oliver/data/weft_shared/annotations/hg19_rmsk.txt.gz")
HG19_M50_BED = REPO_ROOT / "data" / "umap" / "hg19.k50.umap_m50_eq1.bed.gz"
HMF_TAR = REPO_ROOT / "data" / "amplicon" / "hmf_graphs_only.tar.gz"
OUT_DIR = REPO_ROOT / "results" / "optionb_mmbir"

VALID_CHROMS = frozenset({f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"})
PRIMARY_CLASSES = ("ecDNA", "BFB", "Complex-non-cyclic", "Linear", "FAN")
MIN_INS_LEN = 12
MIN_SEED_K = 12
MAX_AMP_BP = 5_000_000  # cap giant amplicon graphs at 5 Mb total span for fast bounded search


def _merge_intervals(ivs: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if not ivs:
        return []
    ivs_s = sorted(ivs)
    out = [ivs_s[0]]
    for s, e in ivs_s[1:]:
        if s <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def _dinuc_seq_prob(seq: str, bg_mono: dict[str, float], bg_trans: dict[str, dict[str, float]]) -> float:
    if not seq:
        return 1.0
    p = bg_mono.get(seq[0], 0.25)
    for i in range(1, len(seq)):
        p *= bg_trans.get(seq[i - 1], {}).get(seq[i], 0.25)
    return max(1e-30, p)


def _bg_dinuc_model(seq: str) -> tuple[dict[str, float], dict[str, dict[str, float]]]:
    s = seq.upper()
    mono = Counter(b for b in s if b in "ACGT")
    tot = sum(mono.values()) + 4.0
    bg_mono = {b: (mono[b] + 1.0) / tot for b in "ACGT"}
    trans: dict[str, Counter[str]] = {b: Counter() for b in "ACGT"}
    for i in range(len(s) - 1):
        a, b = s[i], s[i + 1]
        if a in "ACGT" and b in "ACGT":
            trans[a][b] += 1
    bg_trans = {
        a: {b: (trans[a][b] + 0.5) / (sum(trans[a].values()) + 2.0) for b in "ACGT"}
        for a in "ACGT"
    }
    return bg_mono, bg_trans


def search_distant_template(
    ins_seq: str,
    amp_seqs: list[tuple[str, int, str]],
    c1: str,
    cut1: int,
    c2: str,
    cut2: int,
    bg_mono: dict[str, float],
    bg_trans: dict[str, dict[str, float]],
) -> dict[str, object]:
    """Find longest exact match (>= MIN_SEED_K) of ins_seq (fwd or rc) inside amp_seqs excluding +-100 bp of breakends."""
    L = len(ins_seq)
    total_bp = sum(len(s) for _, _, s in amp_seqs)
    if L < MIN_SEED_K or total_bp == 0:
        return {"best_len": 0, "score_dinuc": 0.0, "score_unif": 0.0, "strand": "none", "min_dist": -1, "hit_chrom": "", "hit_pos": -1}

    ins_rc = revcomp(ins_seq)
    # Build candidate k-mer seeds (from largest to smallest, or find all MIN_SEED_K hits and extend!)
    # Fast exact algorithm: extract all MIN_SEED_K substrings of ins_seq & ins_rc, search each segment via str.find,
    # and extend left/right! Since we only run on ~1,000 insertions >= 10 bp, str.find in C is blazing fast (<0.5 ms/jxn).
    best_len = 0
    best_sub = ""
    best_strand = "none"
    best_dist = -1
    best_chrom = ""
    best_pos = -1

    # Check if full ins_seq hits first (fast path), else scan unique MIN_SEED_K seeds across ins_seq
    for strand_lbl, query in (("direct", ins_seq), ("inverted", ins_rc)):
        # Use non-overlapping-enough stride-3 12-mer seeds (any match >= 14 bp is guaranteed to contain >= 1 seed!)
        seen_seeds: dict[str, list[int]] = defaultdict(list)
        q_cap = min(L, 120)
        for qpos in range(0, q_cap - MIN_SEED_K + 1, 3):
            sd = query[qpos : qpos + MIN_SEED_K]
            if "N" not in sd:
                seen_seeds[sd].append(qpos)
        if q_cap - MIN_SEED_K >= 0:
            sd_last = query[q_cap - MIN_SEED_K : q_cap]
            if "N" not in sd_last and (q_cap - MIN_SEED_K) not in seen_seeds[sd_last]:
                seen_seeds[sd_last].append(q_cap - MIN_SEED_K)

        for seg_chrom, seg_start, seg_seq in amp_seqs:
            seg_len = len(seg_seq)
            for sd, qpositions in seen_seeds.items():
                pos = seg_seq.find(sd, 0)
                while pos != -1:
                    for qpos in qpositions:
                        # Extend left and right
                        ql, sl = qpos, pos
                        while ql > 0 and sl > 0 and query[ql - 1] == seg_seq[sl - 1]:
                            ql -= 1
                            sl -= 1
                        qr, sr = qpos + MIN_SEED_K, pos + MIN_SEED_K
                        while qr < L and sr < seg_len and query[qr] == seg_seq[sr]:
                            qr += 1
                            sr += 1
                        mlen = qr - ql
                        if mlen > best_len:
                            g_start = seg_start + sl
                            g_end = seg_start + sr
                            # Strictly exclude +-100 bp around both breakends (local Pol-theta TINS zone!)
                            d1 = min(abs(g_start - cut1), abs(g_end - cut1)) if seg_chrom == c1 else 10**9
                            d2 = min(abs(g_start - cut2), abs(g_end - cut2)) if seg_chrom == c2 else 10**9
                            if seg_chrom == c1 and g_start <= cut1 <= g_end:
                                d1 = 0
                            if seg_chrom == c2 and g_start <= cut2 <= g_end:
                                d2 = 0
                            mdist = min(d1, d2)
                            if mdist > 100:
                                best_len = mlen
                                best_sub = query[ql:qr]
                                best_strand = strand_lbl
                                best_dist = int(mdist) if mdist < 10**9 else -1
                                best_chrom = seg_chrom
                                best_pos = g_start
                    pos = seg_seq.find(sd, pos + 1)

    if best_len < MIN_SEED_K:
        return {"best_len": 0, "score_dinuc": 0.0, "score_unif": 0.0, "strand": "none", "min_dist": -1, "hit_chrom": "", "hit_pos": -1}

    # Exact amplicon-size-adjusted Poisson surprise:
    # Trials = 2 strands * total_bp * (L - best_len + 1) query offsets
    n_trials = 2.0 * float(total_bp) * float(L - best_len + 1)
    p_dinuc = _dinuc_seq_prob(best_sub, bg_mono, bg_trans)
    p_unif = 0.25 ** best_len
    lam_d = n_trials * p_dinuc
    lam_u = n_trials * p_unif
    # -log10(1 - exp(-lam)) with numerically stable small-lam handling
    p_hit_d = lam_d if lam_d < 1e-6 else -math.expm1(-lam_d)
    p_hit_u = lam_u if lam_u < 1e-6 else -math.expm1(-lam_u)
    s_dinuc = -math.log10(max(1e-30, min(1.0, p_hit_d)))
    s_unif = -math.log10(max(1e-30, min(1.0, p_hit_u)))
    return {
        "best_len": best_len,
        "score_dinuc": round(s_dinuc, 4),
        "score_unif": round(s_unif, 4),
        "strand": best_strand,
        "min_dist": best_dist,
        "hit_chrom": best_chrom,
        "hit_pos": best_pos,
    }


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    guard = load_hmf_amplicon_split_guard(("DEV",))

    print("1. Reading HMF DEV exact insertions (L >= 10 bp) and their amplicon *_graph.txt intervals...")
    amp_graphs: dict[tuple[str, str], dict[str, list[tuple[int, int]]]] = defaultdict(lambda: defaultdict(list))
    ins_records: list[tuple] = []
    needed_chroms: set[str] = set()
    n_dev_sv_files = n_skip_files = 0

    with tarfile.open(HMF_TAR, "r:gz") as tf:
        members = tf.getmembers()
        # First pass: collect DEV SV_summary insertions with hom_len <= -MIN_INS_LEN
        for m in members:
            if not m.isfile() or not m.name.endswith("_SV_summary.tsv"):
                continue
            fname = Path(m.name).name
            sn = fname.split("_amplicon")[0]
            # FIRST STATEMENT: strict DEV vault exclusion guard
            if not guard.allow_sample(sn):
                n_skip_files += 1
                continue
            n_dev_sv_files += 1
            amp_tok = "amplicon" + fname.split("_amplicon")[1].split("_SV_summary")[0]
            fh = tf.extractfile(m)
            assert fh is not None
            for r in csv.DictReader((ln.decode("utf-8") for ln in fh), delimiter="\t"):
                hl = r["homology_length"]
                if hl in ("None", "", "NA"):
                    continue
                hl_i = int(hl)
                if hl_i > -MIN_INS_LEN:
                    continue
                c1 = normalize_chrom(r["chrom1"])
                c2 = normalize_chrom(r["chrom2"])
                if c1 not in VALID_CHROMS or c2 not in VALID_CHROMS:
                    continue
                ori = r["orientation"]
                ins_seq = amplicon_ins_to_canonical(r["homology_sequence"].upper(), c1, c2, ori)
                if len(ins_seq) < MIN_INS_LEN or not all(b in "ACGT" for b in ins_seq):
                    continue
                p1, f1 = int(r["pos1"]), int(r["pos1_flanking_coordinate"])
                p2, f2 = int(r["pos2"]), int(r["pos2_flanking_coordinate"])
                cut1, s1, cut2, s2 = amplicon_to_canonical_cuts(p1, f1, p2, f2, hl_i)
                feat = r["features"].strip()
                fcls = feat if feat in PRIMARY_CLASSES else ("Multi_overlap" if "|" in feat else "Other_or_None")
                ins_records.append((sn, amp_tok, fcls, r["sv_type"], ori, c1, cut1, s1, c2, cut2, s2, ins_seq))
                needed_chroms.add(c1)
                needed_chroms.add(c2)

        needed_amps = {(r[0], r[1]) for r in ins_records}
        # Second pass: parse *_graph.txt ONLY for DEV amplicons that have >=1 insertion >= 10 bp
        for m in members:
            if not m.isfile() or not m.name.endswith("_graph.txt"):
                continue
            fname = Path(m.name).name
            sn = fname.split("_amplicon")[0]
            if not guard.allow_sample(sn):
                continue
            amp_tok = "amplicon" + fname.split("_amplicon")[1].split("_graph")[0]
            if (sn, amp_tok) not in needed_amps:
                continue
            fh = tf.extractfile(m)
            assert fh is not None
            for raw in fh:
                ln = raw.decode("utf-8").strip()
                if not ln.startswith("sequence\t"):
                    continue
                parts = ln.split("\t")
                c_s = parts[1].rstrip("+-")
                c_e = parts[2].rstrip("+-")
                ch, st_s = c_s.split(":")
                _, en_s = c_e.split(":")
                ch_n = normalize_chrom(ch)
                if ch_n in VALID_CHROMS:
                    s0, e0 = int(st_s), int(en_s)
                    if e0 > s0:
                        amp_graphs[(sn, amp_tok)][ch_n].append((s0, e0))
                        needed_chroms.add(ch_n)

    # Merge intervals per amplicon
    merged_graphs: dict[tuple[str, str], list[tuple[str, int, int]]] = {}
    for key, by_c in amp_graphs.items():
        ivs = []
        tot = 0
        for ch, lst in sorted(by_c.items()):
            for s0, e0 in _merge_intervals(lst):
                if tot >= MAX_AMP_BP:
                    break
                e_cap = min(e0, s0 + (MAX_AMP_BP - tot))
                ivs.append((ch, s0, e_cap))
                tot += e_cap - s0
        merged_graphs[key] = ivs

    print(
        f"   Collected {len(ins_records):,} HMF DEV insertions >= {MIN_INS_LEN} bp across "
        f"{len(needed_amps)} amplicons ({len(merged_graphs)} with *_graph.txt)"
    )

    print("2. Loading hg19 sequences, Umap M50==1.0, and RepeatMasker...")
    chrom_seqs = {c: s for c, s in iter_fasta_chroms(HG19_FA, allowed_chroms=needed_chroms)}
    m50_idx = load_bed_index(HG19_M50_BED, allowed_chroms=needed_chroms)
    rmsk_all, rmsk_lc = load_rmsk_indices(HG19_RMSK, allowed_chroms=needed_chroms)

    print("3. Filtering out local TINS (<=100 bp) & tandem dups, then searching OWN vs SHIFTED-DECOY amplicon graphs...")
    rows = []
    stats_by_group: dict[str, Counter[str]] = defaultdict(Counter)

    for sn, amp_tok, fcls, sv_type, ori, c1, cut1, s1, c2, cut2, s2, ins_seq in ins_records:
        ivs = merged_graphs.get((sn, amp_tok))
        if not ivs:
            continue
        seq1, seq2 = chrom_seqs.get(c1), chrom_seqs.get(c2)
        if seq1 is None or seq2 is None:
            continue
        if not (150 <= cut1 <= len(seq1) - 150 and 150 <= cut2 <= len(seq2) - 150):
            continue

        # First check local +-100 bp TINS & tandem dup
        brk = extract_breakend_arms(seq1, cut1, s1, seq2, cut2, s2, window=100, ins_seq=ins_seq)
        tf_loc = scan_breakend_tins(brk, window=100)
        if tf_loc.is_tandem_dup or tf_loc.neg_log10_p_tins_dinuc >= 1.5:
            continue

        # Extract own amplicon sequences & compute amplicon-specific dinucleotide background
        own_seqs = []
        decoy_seqs = []
        for ch, s0, e0 in ivs:
            cseq = chrom_seqs.get(ch)
            if cseq is None:
                continue
            clen = len(cseq)
            s_cl = max(0, min(s0, clen))
            e_cl = max(s_cl, min(e0, clen))
            seg = cseq[s_cl:e_cl]
            if seg:
                own_seqs.append((ch, s_cl, seg))
            # Size-matched shifted decoy (+5 Mb or -5 Mb on same chromosome, avoiding N-only centromeres)
            seg_len = e_cl - s_cl
            for shift in (5_000_000, -5_000_000, 10_000_000, -10_000_000):
                ds = s_cl + shift
                de = ds + seg_len
                if 10_000 <= ds and de <= clen - 10_000:
                    dseg = cseq[ds:de]
                    if dseg.count("N") < 0.2 * seg_len:
                        decoy_seqs.append((ch, ds, dseg))
                        break

        if not own_seqs or not decoy_seqs:
            continue

        # Dinucleotide background from sample of own amplicon (up to 50 kb for speed)
        bg_sample = "".join(s[:25000] for _, _, s in own_seqs[:2])
        bg_mono, bg_trans = _bg_dinuc_model(bg_sample)

        own_hit = search_distant_template(ins_seq, own_seqs, c1, cut1, c2, cut2, bg_mono, bg_trans)
        dec_hit = search_distant_template(ins_seq, decoy_seqs, c1, -999999, c2, -999999, bg_mono, bg_trans)

        # Check M50 & RepeatMasker at the hit locus (and at the breakends)
        brk_strict = (
            m50_idx.contains_interval(c1, cut1 - 25, cut1 + 25)
            and m50_idx.contains_interval(c2, cut2 - 25, cut2 + 25)
            and (not rmsk_all.overlaps_interval(c1, cut1 - 10, cut1 + 10))
            and (not rmsk_all.overlaps_interval(c2, cut2 - 10, cut2 + 10))
        )
        own_hit_strict = (
            own_hit["hit_pos"] >= 0
            and m50_idx.contains_interval(str(own_hit["hit_chrom"]), int(own_hit["hit_pos"]), int(own_hit["hit_pos"]) + int(own_hit["best_len"]))
            and (not rmsk_all.overlaps_interval(str(own_hit["hit_chrom"]), int(own_hit["hit_pos"]), int(own_hit["hit_pos"]) + int(own_hit["best_len"])))
        )
        dec_hit_strict = (
            dec_hit["hit_pos"] >= 0
            and m50_idx.contains_interval(str(dec_hit["hit_chrom"]), int(dec_hit["hit_pos"]), int(dec_hit["hit_pos"]) + int(dec_hit["best_len"]))
            and (not rmsk_all.overlaps_interval(str(dec_hit["hit_chrom"]), int(dec_hit["hit_pos"]), int(dec_hit["hit_pos"]) + int(dec_hit["best_len"])))
        )

        reg = "strict_brk" if brk_strict else "nuisance_brk"
        amp_bp = sum(len(s) for _, _, s in own_seqs)
        for key in (f"ALL__{reg}", "ALL__any", f"{fcls}__any", f"{fcls}__{reg}"):
            st = stats_by_group[key]
            st["n"] += 1
            if own_hit["score_dinuc"] >= 1.5:
                st["own_dinuc_ge15"] += 1
                if own_hit_strict:
                    st["own_strict_hit_ge15"] += 1
            if own_hit["score_dinuc"] >= 2.0:
                st["own_dinuc_ge20"] += 1
                if own_hit_strict:
                    st["own_strict_hit_ge20"] += 1
            if own_hit["score_unif"] >= 1.5:
                st["own_unif_ge15"] += 1
            if dec_hit["score_dinuc"] >= 1.5:
                st["dec_dinuc_ge15"] += 1
                if dec_hit_strict:
                    st["dec_strict_hit_ge15"] += 1
            if dec_hit["score_dinuc"] >= 2.0:
                st["dec_dinuc_ge20"] += 1
                if dec_hit_strict:
                    st["dec_strict_hit_ge20"] += 1
            if dec_hit["score_unif"] >= 1.5:
                st["dec_unif_ge15"] += 1

        rows.append(
            {
                "sample": sn,
                "amp_tok": amp_tok,
                "feature_class": fcls,
                "sv_type": sv_type,
                "ins_len": len(ins_seq),
                "amp_bp": amp_bp,
                "brk_strict": brk_strict,
                "own_best_len": own_hit["best_len"],
                "own_score_dinuc": own_hit["score_dinuc"],
                "own_hit_strict": own_hit_strict,
                "own_min_dist": own_hit["min_dist"],
                "own_strand": own_hit["strand"],
                "dec_best_len": dec_hit["best_len"],
                "dec_score_dinuc": dec_hit["score_dinuc"],
                "dec_hit_strict": dec_hit_strict,
            }
        )

    df = pd.DataFrame(rows)
    df.to_csv(OUT_DIR / "optionb_amplicon_mmbir_dev.tsv", sep="\t", index=False, lineterminator="\n")

    summary: dict[str, object] = {"split": "DEV_ONLY", "min_ins_len": MIN_INS_LEN, "n_nonlocal_ins_tested": len(df), "groups": {}}
    for k, st in sorted(stats_by_group.items()):
        n = max(1, st["n"])
        p_o15, p_d15 = st["own_dinuc_ge15"] / n, st["dec_dinuc_ge15"] / n
        p_o20, p_d20 = st["own_dinuc_ge20"] / n, st["dec_dinuc_ge20"] / n
        p_os20, p_ds20 = st["own_strict_hit_ge20"] / n, st["dec_strict_hit_ge20"] / n
        summary["groups"][k] = {
            "n": st["n"],
            "own_dinuc_ge15_pct": round(100.0 * p_o15, 2),
            "dec_dinuc_ge15_pct": round(100.0 * p_d15, 2),
            "ratio_ge15": round(p_o15 / p_d15, 2) if p_d15 > 0 else None,
            "own_dinuc_ge20_pct": round(100.0 * p_o20, 2),
            "own_dinuc_ge20_wilson95": [round(100.0 * x, 2) for x in wilson_ci(st["own_dinuc_ge20"], st["n"])],
            "dec_dinuc_ge20_pct": round(100.0 * p_d20, 2),
            "dec_dinuc_ge20_wilson95": [round(100.0 * x, 2) for x in wilson_ci(st["dec_dinuc_ge20"], st["n"])],
            "ratio_ge20": round(p_o20 / p_d20, 2) if p_d20 > 0 else None,
            "own_strict_hit_ge20_pct": round(100.0 * p_os20, 2),
            "dec_strict_hit_ge20_pct": round(100.0 * p_ds20, 2),
            "ratio_strict_hit_ge20": round(p_os20 / p_ds20, 2) if p_ds20 > 0 else None,
        }

    # Distance distribution of verified hits (own_score_dinuc >= 2.0 & own_hit_strict)
    hits = df[(df["own_score_dinuc"] >= 2.0) & (df["own_hit_strict"])]
    dist_bins = Counter()
    for d in hits["own_min_dist"]:
        if d < 0:
            dist_bins["inter_chrom_on_amplicon"] += 1
        elif d <= 1_000:
            dist_bins["101bp_to_1kb"] += 1
        elif d <= 10_000:
            dist_bins["1kb_to_10kb"] += 1
        elif d <= 100_000:
            dist_bins["10kb_to_100kb"] += 1
        else:
            dist_bins["gt_100kb_same_chrom"] += 1
    summary["verified_strict_hit_ge20_n"] = int(len(hits))
    summary["verified_strict_hit_ge20_distance_bins"] = dict(dist_bins)
    summary["verified_strict_hit_ge20_strands"] = hits["own_strand"].value_counts().to_dict() if len(hits) else {}

    (OUT_DIR / "optionb_mmbir_summary_dev.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    # Emit concise report
    md = [
        "# Option B (Experiment 1) — Direct Intra-Amplicon Distant-Template MMBIR Discovery (`HMF DEV` Only)",
        "",
        f"- **Tested junctions:** `{len(df):,}` non-tandem, non-local (`tins_local < 1.5`) insertions `>= {MIN_INS_LEN} bp` across `HMF DEV` (`HMF VAULT_FINAL` strictly sealed).",
        f"- **Verified strict-template (`M50==1.0` & non-RepeatMasker) distant hits (`S_dinuc >= 2.0`, `dist > 100 bp`):** `{len(hits)}` | Distance bins: `{dict(dist_bins)}` | Strands: `{summary['verified_strict_hit_ge20_strands']}`",
        "",
        "| Group | N | Own `>=1.5` / Decoy `>=1.5` (Ratio) | Own `>=2.0` / Decoy `>=2.0` (Ratio) | Strict-Hit `>=2.0` Own / Decoy (Ratio) |",
        "|---|---:|---:|---:|---:|",
    ]
    for k in [
        "ALL__any",
        "ALL__strict_brk",
        "ALL__nuisance_brk",
        "ecDNA__any",
        "BFB__any",
        "Complex-non-cyclic__any",
        "Linear__any",
        "FAN__any",
    ]:
        if k not in summary["groups"]:
            continue
        v = summary["groups"][k]
        r15 = f"{v['ratio_ge15']}x" if v["ratio_ge15"] is not None else "inf"
        r20 = f"{v['ratio_ge20']}x" if v["ratio_ge20"] is not None else "inf"
        rs20 = f"{v['ratio_strict_hit_ge20']}x" if v["ratio_strict_hit_ge20"] is not None else "inf"
        md.append(
            f"| `{k}` | {v['n']:,} | {v['own_dinuc_ge15_pct']}% / {v['dec_dinuc_ge15_pct']}% ({r15}) | "
            f"**{v['own_dinuc_ge20_pct']}%** / {v['dec_dinuc_ge20_pct']}% ({r20}) | "
            f"**{v['own_strict_hit_ge20_pct']}%** / {v['dec_strict_hit_ge20_pct']}% ({rs20}) |"
        )
    md.append("")
    (OUT_DIR / "OPTIONB_MMBIR_REPORT_DEV.md").write_text("\n".join(md), encoding="utf-8", newline="\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
