"""Option B (Experiment 1): Direct Intra-Amplicon Distant-Template MMBIR Discovery & Confirmatory Test.

Tests whether non-local (tins_local < 1.5), non-tandem insertions >= 12 bp in HMF focal amplicons
carry sequence-verified distant templates (> 100 bp away, and specifically > 10 kb or inter-chromosomal)
elsewhere on the SAME amplicon's genomic graph (*_graph.txt), compared against exact equal-length,
non-overlapping shifted-amplicon real-genome decoys on the same chromosomes.

Strict Safeguards:
  - load_hmf_amplicon_split_guard((split,)) as VERY FIRST statement (HMF VAULT_FINAL sealed by default).
  - Exact canonical ins_seq orientation (amplicon_ins_to_canonical).
  - Strictly equal search length (total_bp_own == total_bp_decoy) and zero overlap between decoy and own intervals.
  - Excludes +-100 bp around both breakends so local Pol-theta TINS cannot contaminate distant MMBIR.
  - Patient-clustered paired bootstrap (B = 2,000, seed = 42) + unweighted patient-level paired Wilcoxon
    sensitivity + exact Holm-Bonferroni across m = 2 primaries (OB-P1 & OB-P2).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import tarfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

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
QUERY_CAP_BP = 120
MAX_AMP_BP = 5_000_000
DECOY_SHIFTS = (
    5_000_000,
    -5_000_000,
    10_000_000,
    -10_000_000,
    15_000_000,
    -15_000_000,
    20_000_000,
    -20_000_000,
    30_000_000,
    -30_000_000,
    40_000_000,
    -40_000_000,
)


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


def _overlaps_any(s: int, e: int, ivs: list[tuple[int, int]]) -> bool:
    for a, b in ivs:
        if s < b and e > a:
            return True
    return False


def _strict_bp_in_interval(
    chrom: str,
    s: int,
    e: int,
    m50_idx,
    rmsk_all,
) -> tuple[int, int]:
    """Return (m50_bp, strict_m50_non_rmsk_bp) within 0-based half-open [s, e)."""
    if e <= s:
        return 0, 0
    m_st = m50_idx.starts.get(chrom)
    if m_st is None or len(m_st) == 0:
        return 0, 0
    m_en = m50_idx.ends[chrom]
    i0 = max(0, int(np.searchsorted(m_st, s, side="right")) - 1)
    i1 = int(np.searchsorted(m_st, e, side="left"))
    r_st = rmsk_all.starts.get(chrom)
    r_en = rmsk_all.ends.get(chrom) if r_st is not None else None
    has_r = r_st is not None and len(r_st) > 0
    if has_r:
        j = max(0, int(np.searchsorted(r_st, s, side="right")) - 1)
        r_lim = int(np.searchsorted(r_st, e, side="left"))
    else:
        j = 0
        r_lim = 0

    m50_bp = 0
    ov_bp = 0
    for i in range(i0, i1):
        ms = int(m_st[i])
        me = int(m_en[i])
        if me <= s:
            continue
        if ms >= e:
            break
        cs = s if ms < s else ms
        ce = e if me > e else me
        m50_bp += ce - cs
        if has_r:
            while j < r_lim and int(r_en[j]) <= cs:
                j += 1
            k = j
            while k < r_lim and int(r_st[k]) < ce:
                rs = int(r_st[k])
                re_ = int(r_en[k])
                os_ = cs if rs < cs else rs
                oe_ = ce if re_ > ce else re_
                if oe_ > os_:
                    ov_bp += oe_ - os_
                if re_ <= ce:
                    j = k + 1
                k += 1
    return m50_bp, m50_bp - ov_bp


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


def holm_adjust(pvals: list[float]) -> list[float]:
    m = len(pvals)
    order = np.argsort(pvals)
    adj = np.empty(m, dtype=np.float64)
    prev = 0.0
    for rank, idx in enumerate(order):
        val = min(1.0, max(prev, float(pvals[idx]) * (m - rank)))
        adj[idx] = val
        prev = val
    return [float(x) for x in adj]


def patient_clustered_paired_rate_test(
    pids: np.ndarray,
    y_own: np.ndarray,
    y_dec: np.ndarray,
    n_boot: int = 2000,
    seed: int = 42,
) -> dict[str, object]:
    """Paired patient-clustered bootstrap (H0: rate_own - rate_dec <= 0) + patient-level paired Wilcoxon."""
    own_by_pt: dict[str, list[int]] = defaultdict(list)
    dec_by_pt: dict[str, list[int]] = defaultdict(list)
    for p, o, d in zip(pids, y_own, y_dec):
        own_by_pt[str(p)].append(int(o))
        dec_by_pt[str(p)].append(int(d))
    pt_keys = sorted(own_by_pt.keys())
    n_pts = len(pt_keys)
    n_jxn = len(y_own)
    if n_pts == 0 or n_jxn == 0:
        return {
            "n_junctions": int(n_jxn),
            "n_patients": int(n_pts),
            "n_own_hits": 0,
            "n_dec_hits": 0,
            "rate_own_pct": 0.0,
            "rate_dec_pct": 0.0,
            "ratio": None,
            "diff_pct": 0.0,
            "diff_ci95_pct": [0.0, 0.0],
            "p_one_sided_boot": 1.0,
            "patient_weighted_mean_diff_pct": 0.0,
            "patient_weighted_wilcoxon_p": 1.0,
        }
    pt_own_sum = np.array([sum(own_by_pt[k]) for k in pt_keys], dtype=np.float64)
    pt_dec_sum = np.array([sum(dec_by_pt[k]) for k in pt_keys], dtype=np.float64)
    pt_cnt = np.array([len(own_by_pt[k]) for k in pt_keys], dtype=np.float64)

    rate_own = float(pt_own_sum.sum() / max(1.0, pt_cnt.sum()))
    rate_dec = float(pt_dec_sum.sum() / max(1.0, pt_cnt.sum()))
    diff = rate_own - rate_dec
    ratio = round(rate_own / rate_dec, 2) if rate_dec > 0 else None

    rng = np.random.default_rng(seed)
    diffs = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        idx = rng.integers(0, n_pts, size=n_pts)
        tot = max(1.0, float(pt_cnt[idx].sum()))
        diffs[b] = (float(pt_own_sum[idx].sum()) - float(pt_dec_sum[idx].sum())) / tot
    lo, hi = np.percentile(diffs, [2.5, 97.5])
    p_one = float((1 + int((diffs <= 0.0).sum())) / (n_boot + 1))

    # Mandatory unweighted patient-level paired Wilcoxon sensitivity
    pt_diff = (pt_own_sum / pt_cnt) - (pt_dec_sum / pt_cnt)
    if np.any(pt_diff != 0):
        _, p_wilc = wilcoxon(pt_diff, alternative="greater")
    else:
        p_wilc = 1.0

    return {
        "n_junctions": int(n_jxn),
        "n_patients": int(n_pts),
        "n_own_hits": int(pt_own_sum.sum()),
        "n_dec_hits": int(pt_dec_sum.sum()),
        "rate_own_pct": round(100.0 * rate_own, 2),
        "rate_dec_pct": round(100.0 * rate_dec, 2),
        "ratio": ratio,
        "diff_pct": round(100.0 * diff, 2),
        "diff_ci95_pct": [round(100.0 * float(lo), 2), round(100.0 * float(hi), 2)],
        "p_one_sided_boot": float(f"{p_one:.4e}"),
        "patient_weighted_mean_diff_pct": round(100.0 * float(pt_diff.mean()), 2),
        "patient_weighted_wilcoxon_p": float(f"{float(p_wilc):.4e}"),
    }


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
    best_len = 0
    best_sub = ""
    best_strand = "none"
    best_dist = -1
    best_chrom = ""
    best_pos = -1

    for strand_lbl, query in (("direct", ins_seq), ("inverted", ins_rc)):
        seen_seeds: dict[str, list[int]] = defaultdict(list)
        q_cap = min(L, QUERY_CAP_BP)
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

    q_cap = min(L, QUERY_CAP_BP)
    n_q = max(1, min(L - best_len, q_cap - MIN_SEED_K) + 1)
    n_trials = 2.0 * float(total_bp) * float(n_q)
    p_dinuc = _dinuc_seq_prob(best_sub, bg_mono, bg_trans)
    p_unif = 0.25 ** best_len
    lam_d = n_trials * p_dinuc
    lam_u = n_trials * p_unif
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
    parser = argparse.ArgumentParser(description="Option B intra-amplicon distant-template MMBIR test.")
    parser.add_argument("--split", default="DEV", choices=["DEV", "VAL_DEV", "VAULT_FINAL"])
    args = parser.parse_args()
    split_name = args.split
    split_tag = split_name.lower()

    guard = load_hmf_amplicon_split_guard((split_name,))
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    print(f"1. Reading HMF {split_name} exact insertions (L >= {MIN_INS_LEN} bp) and *_graph.txt intervals...")
    amp_graphs: dict[tuple[str, str], dict[str, list[tuple[int, int]]]] = defaultdict(lambda: defaultdict(list))
    ins_records: list[tuple] = []
    needed_chroms: set[str] = set()
    n_dev_sv_files = n_skip_files = 0

    with tarfile.open(HMF_TAR, "r:gz") as tf:
        members = tf.getmembers()
        for m in members:
            if not m.isfile() or not m.name.endswith("_SV_summary.tsv"):
                continue
            fname = Path(m.name).name
            sn = fname.split("_amplicon")[0]
            # FIRST STATEMENT: strict split vault exclusion guard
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

    merged_graphs: dict[tuple[str, str], dict[str, list[tuple[int, int]]]] = {}
    for key, by_c in amp_graphs.items():
        m_by_c: dict[str, list[tuple[int, int]]] = defaultdict(list)
        tot = 0
        for ch, lst in sorted(by_c.items()):
            for s0, e0 in _merge_intervals(lst):
                if tot >= MAX_AMP_BP:
                    break
                e_cap = min(e0, s0 + (MAX_AMP_BP - tot))
                m_by_c[ch].append((s0, e_cap))
                tot += e_cap - s0
        merged_graphs[key] = m_by_c

    print(f"   Collected {len(ins_records):,} HMF {split_name} insertions >= {MIN_INS_LEN} bp across {len(needed_amps)} amplicons")
    print("2. Loading hg19 sequences, Umap M50==1.0, and RepeatMasker...")
    chrom_seqs = {c: s for c, s in iter_fasta_chroms(HG19_FA, allowed_chroms=needed_chroms)}
    m50_idx = load_bed_index(HG19_M50_BED, allowed_chroms=needed_chroms)
    rmsk_all, _ = load_rmsk_indices(HG19_RMSK, allowed_chroms=needed_chroms)

    print("3. Filtering local TINS & tandem dups, then running paired equal-length OWN vs NON-OVERLAPPING DECOY search...")
    rows = []
    stats_by_group: dict[str, Counter[str]] = defaultdict(Counter)
    amp_pair_cache: dict[tuple[str, str], tuple | None] = {}
    parity_totals = Counter()
    seen_amp_parity: set[tuple[str, str]] = set()
    parity_unique_amps = Counter()

    for sn, amp_tok, fcls, sv_type, ori, c1, cut1, s1, c2, cut2, s2, ins_seq in ins_records:
        m_by_c = merged_graphs.get((sn, amp_tok))
        if not m_by_c:
            continue
        seq1, seq2 = chrom_seqs.get(c1), chrom_seqs.get(c2)
        if seq1 is None or seq2 is None:
            continue
        if not (150 <= cut1 <= len(seq1) - 150 and 150 <= cut2 <= len(seq2) - 150):
            continue

        brk = extract_breakend_arms(seq1, cut1, s1, seq2, cut2, s2, window=100, ins_seq=ins_seq)
        tf_loc = scan_breakend_tins(brk, window=100)
        if tf_loc.is_tandem_dup or tf_loc.neg_log10_p_tins_dinuc >= 1.5:
            continue

        amp_key = (sn, amp_tok)
        if amp_key not in amp_pair_cache:
            # Pair EVERY own segment 1-to-1 with an exact equal-length, mutually non-overlapping
            # decoy segment on the same chrom, rejecting N-rich centromeric/gap windows.
            own_seqs = []
            decoy_seqs = []
            amp_par = Counter()
            for ch, iv_list in sorted(m_by_c.items()):
                cseq = chrom_seqs.get(ch)
                if cseq is None:
                    continue
                clen = len(cseq)
                used_decoy_ivs: list[tuple[int, int]] = []
                for s0, e0 in iv_list:
                    s_cl = max(0, min(s0, clen))
                    e_cl = max(s_cl, min(e0, clen))
                    seg_len = e_cl - s_cl
                    if seg_len < MIN_SEED_K:
                        continue
                    seg = cseq[s_cl:e_cl]
                    own_n = seg.count("N")
                    max_dec_n = int(min(0.20, (own_n / seg_len) + 0.05) * seg_len)
                    matched_d = None
                    for shift in DECOY_SHIFTS:
                        ds = s_cl + shift
                        de = ds + seg_len
                        if (
                            10_000 <= ds
                            and de <= clen - 10_000
                            and (not _overlaps_any(ds, de, iv_list))
                            and (not _overlaps_any(ds, de, used_decoy_ivs))
                        ):
                            dseg = cseq[ds:de]
                            dec_n = dseg.count("N")
                            if dec_n <= max_dec_n:
                                matched_d = (ch, ds, dseg, dec_n)
                                used_decoy_ivs.append((ds, de))
                                break
                    if matched_d is not None:
                        d_ch, d_s, d_seg, d_n = matched_d
                        own_seqs.append((ch, s_cl, seg))
                        decoy_seqs.append((d_ch, d_s, d_seg))
                        o_m50, o_strict = _strict_bp_in_interval(ch, s_cl, e_cl, m50_idx, rmsk_all)
                        d_m50, d_strict = _strict_bp_in_interval(d_ch, d_s, d_s + seg_len, m50_idx, rmsk_all)
                        amp_par["own_total_bp"] += seg_len
                        amp_par["dec_total_bp"] += seg_len
                        amp_par["own_nonN_bp"] += seg_len - own_n
                        amp_par["dec_nonN_bp"] += seg_len - d_n
                        amp_par["own_gc_bp"] += seg.count("G") + seg.count("C")
                        amp_par["dec_gc_bp"] += d_seg.count("G") + d_seg.count("C")
                        amp_par["own_m50_bp"] += o_m50
                        amp_par["dec_m50_bp"] += d_m50
                        amp_par["own_strict_bp"] += o_strict
                        amp_par["dec_strict_bp"] += d_strict
            if not own_seqs:
                amp_pair_cache[amp_key] = None
            else:
                assert sum(len(s) for _, _, s in own_seqs) == sum(len(s) for _, _, s in decoy_seqs)
                bg_sample = "".join(s[:25000] for _, _, s in own_seqs[:2])
                bg_mono, bg_trans = _bg_dinuc_model(bg_sample)
                amp_pair_cache[amp_key] = (own_seqs, decoy_seqs, bg_mono, bg_trans, amp_par)

        cached = amp_pair_cache[amp_key]
        if cached is None:
            continue
        own_seqs, decoy_seqs, bg_mono, bg_trans, amp_par = cached
        parity_totals.update(amp_par)
        if amp_key not in seen_amp_parity:
            seen_amp_parity.add(amp_key)
            parity_unique_amps.update(amp_par)

        own_hit = search_distant_template(ins_seq, own_seqs, c1, cut1, c2, cut2, bg_mono, bg_trans)
        dec_hit = search_distant_template(ins_seq, decoy_seqs, c1, -999999, c2, -999999, bg_mono, bg_trans)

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

        is_own_p1 = (own_hit["score_dinuc"] >= 2.0) and own_hit_strict
        is_dec_p1 = (dec_hit["score_dinuc"] >= 2.0) and dec_hit_strict
        is_own_long = is_own_p1 and (int(own_hit["min_dist"]) < 0 or int(own_hit["min_dist"]) > 10_000)

        reg = "strict_brk" if brk_strict else "nuisance_brk"
        amp_bp = sum(len(s) for _, _, s in own_seqs)
        for key in (f"ALL__{reg}", "ALL__any", f"{fcls}__any"):
            st = stats_by_group[key]
            st["n"] += 1
            if own_hit["score_dinuc"] >= 2.0:
                st["own_unmasked_ge20"] += 1
            if dec_hit["score_dinuc"] >= 2.0:
                st["dec_unmasked_ge20"] += 1
            if is_own_p1:
                st["own_strict_ge20"] += 1
            if is_dec_p1:
                st["dec_strict_ge20"] += 1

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
                "is_own_p1": int(is_own_p1),
                "is_dec_p1": int(is_dec_p1),
                "is_own_longrange_gt10kb": int(is_own_long),
            }
        )

    df = pd.DataFrame(rows)
    df.to_csv(OUT_DIR / f"optionb_amplicon_mmbir_{split_tag}.tsv", sep="\t", index=False, lineterminator="\n")

    # Pre-registered patient-clustered Holm m = 2 evaluation (OB-P1 & OB-P2)
    pids = df["sample"].to_numpy()
    p1_res = patient_clustered_paired_rate_test(pids, df["is_own_p1"].to_numpy(), df["is_dec_p1"].to_numpy(), n_boot=2000, seed=42)
    p2_res = patient_clustered_paired_rate_test(pids, df["is_own_longrange_gt10kb"].to_numpy(), df["is_dec_p1"].to_numpy(), n_boot=2000, seed=42)
    holm_ps = holm_adjust([float(p1_res["p_one_sided_boot"]), float(p2_res["p_one_sided_boot"])])

    p1_pass = (holm_ps[0] < 0.05) and (int(p1_res["n_own_hits"]) > 0) and (p1_res["ratio"] is None or float(p1_res["ratio"]) >= 2.0)
    p2_pass = (holm_ps[1] < 0.05) and (int(p2_res["n_own_hits"]) > 0) and (p2_res["ratio"] is None or float(p2_res["ratio"]) >= 2.0)
    p1_res["holm_p"] = float(f"{holm_ps[0]:.4e}")
    p1_res["pass"] = p1_pass
    p1_res["patient_weighted_concordant"] = (float(p1_res["patient_weighted_mean_diff_pct"]) > 0) and (float(p1_res["patient_weighted_wilcoxon_p"]) < 0.05)
    p2_res["holm_p"] = float(f"{holm_ps[1]:.4e}")
    p2_res["pass"] = p2_pass
    p2_res["patient_weighted_concordant"] = (float(p2_res["patient_weighted_mean_diff_pct"]) > 0) and (float(p2_res["patient_weighted_wilcoxon_p"]) < 0.05)

    hits = df[df["is_own_p1"] == 1]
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

    groups_out = {}
    for k, st in sorted(stats_by_group.items()):
        n = max(1, st["n"])
        p_os, p_ds = st["own_strict_ge20"] / n, st["dec_strict_ge20"] / n
        p_ou, p_du = st["own_unmasked_ge20"] / n, st["dec_unmasked_ge20"] / n
        groups_out[k] = {
            "n": st["n"],
            "own_unmasked_ge20_pct": round(100.0 * p_ou, 2),
            "dec_unmasked_ge20_pct": round(100.0 * p_du, 2),
            "own_strict_ge20_pct": round(100.0 * p_os, 2),
            "own_strict_ge20_wilson95": [round(100.0 * x, 2) for x in wilson_ci(st["own_strict_ge20"], st["n"])],
            "dec_strict_ge20_pct": round(100.0 * p_ds, 2),
            "dec_strict_ge20_wilson95": [round(100.0 * x, 2) for x in wilson_ci(st["dec_strict_ge20"], st["n"])],
            "ratio_strict_ge20": round(p_os / p_ds, 2) if p_ds > 0 else None,
        }

    def _fmt_parity(cnt: Counter[str]) -> dict[str, object]:
        o_tot = max(1, int(cnt["own_total_bp"]))
        d_tot = max(1, int(cnt["dec_total_bp"]))
        o_nonN = max(1, int(cnt["own_nonN_bp"]))
        d_nonN = max(1, int(cnt["dec_nonN_bp"]))
        d_strict = int(cnt["dec_strict_bp"])
        o_strict = int(cnt["own_strict_bp"])
        return {
            "own_total_bp": int(cnt["own_total_bp"]),
            "dec_total_bp": int(cnt["dec_total_bp"]),
            "own_nonN_frac": round(int(cnt["own_nonN_bp"]) / o_tot, 5),
            "dec_nonN_frac": round(int(cnt["dec_nonN_bp"]) / d_tot, 5),
            "own_gc_frac": round(int(cnt["own_gc_bp"]) / o_nonN, 5),
            "dec_gc_frac": round(int(cnt["dec_gc_bp"]) / d_nonN, 5),
            "own_m50_frac": round(int(cnt["own_m50_bp"]) / o_tot, 5),
            "dec_m50_frac": round(int(cnt["dec_m50_bp"]) / d_tot, 5),
            "own_strict_m50_non_rmsk_frac": round(o_strict / o_tot, 5),
            "dec_strict_m50_non_rmsk_frac": round(d_strict / d_tot, 5),
            "strict_bp_ratio_own_over_decoy": round(o_strict / d_strict, 4) if d_strict > 0 else None,
        }

    parity_summary = {
        "junction_weighted": _fmt_parity(parity_totals),
        "unique_amplicons": _fmt_parity(parity_unique_amps),
        "n_unique_amplicons": len(seen_amp_parity),
    }

    summary = {
        "split": f"{split_name}_ONLY",
        "min_ins_len": MIN_INS_LEN,
        "n_nonlocal_ins_tested": int(len(df)),
        "n_patients_tested": int(df["sample"].nunique()),
        "own_vs_decoy_parity": parity_summary,
        "prereg_primary_endpoints": {
            "multiplicity": "Holm-Bonferroni across m = 2 (FWER alpha = 0.05)",
            "OB-P1_all_distant_gt100bp": p1_res,
            "OB-P2_longrange_gt10kb_or_interchrom": p2_res,
            "overall_pass": bool(p1_pass and p2_pass),
        },
        "verified_strict_hit_ge20_distance_bins": dict(dist_bins),
        "verified_strict_hit_ge20_strands": hits["own_strand"].value_counts().to_dict() if len(hits) else {},
        "groups": groups_out,
    }
    (OUT_DIR / f"optionb_mmbir_summary_{split_tag}.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    pw = parity_summary["junction_weighted"]
    md = [
        f"# Option B (Exp 1) — Direct Intra-Amplicon Distant-Template MMBIR (`HMF {split_name}` Only)",
        "",
        f"- **Tested:** `{len(df):,}` non-tandem, non-local (`tins_local < 1.5`) insertions `>= {MIN_INS_LEN} bp` across `{df['sample'].nunique()}` `{split_name}` patients (`total_bp_own == total_bp_decoy` exact equal-length non-overlapping shifted decoys).",
        f"- **OWN vs DECOY Searchable-Space Parity (junction-weighted across `{parity_summary['n_unique_amplicons']}` amplicons):** non-N `{pw['own_nonN_frac']*100:.2f}%` vs `{pw['dec_nonN_frac']*100:.2f}%` | GC `{pw['own_gc_frac']*100:.2f}%` vs `{pw['dec_gc_frac']*100:.2f}%` | `M50==1.0` `{pw['own_m50_frac']*100:.2f}%` vs `{pw['dec_m50_frac']*100:.2f}%` | **Strict `M50==1.0 & non-RM` `{pw['own_strict_m50_non_rmsk_frac']*100:.2f}%` vs `{pw['dec_strict_m50_non_rmsk_frac']*100:.2f}%` (ratio `{pw['strict_bp_ratio_own_over_decoy']}x`)**",
        f"- **Overall Pre-Registered Verdict (`Holm m = 2`):** `{'PASS' if (p1_pass and p2_pass) else 'FAIL'}`",
        f"  - **`OB-P1` (All `dist > 100 bp`, strict `M50==1.0` non-RepeatMasker hit `S_dinuc >= 2.0`):** Own **`{p1_res['rate_own_pct']}%`** (`{p1_res['n_own_hits']}`) vs Decoy **`{p1_res['rate_dec_pct']}%`** (`{p1_res['n_dec_hits']}`), ratio **`{p1_res['ratio']}x`**, `Δ = {p1_res['diff_pct']:+.2f}%` (Pt Boot 95% CI `{p1_res['diff_ci95_pct']}%`, **`Holm p = {p1_res['holm_p']}`**; patient-weighted paired Wilcoxon `p = {p1_res['patient_weighted_wilcoxon_p']}`) -> `{'PASS' if p1_pass else 'FAIL'}`",
        f"  - **`OB-P2` (Long-range `dist > 10 kb` or inter-chromosomal on same amplicon vs decoy):** Own **`{p2_res['rate_own_pct']}%`** (`{p2_res['n_own_hits']}`) vs Decoy **`{p2_res['rate_dec_pct']}%`** (`{p2_res['n_dec_hits']}`), ratio **`{p2_res['ratio']}x`**, `Δ = {p2_res['diff_pct']:+.2f}%` (Pt Boot 95% CI `{p2_res['diff_ci95_pct']}%`, **`Holm p = {p2_res['holm_p']}`**; patient-weighted paired Wilcoxon `p = {p2_res['patient_weighted_wilcoxon_p']}`) -> `{'PASS' if p2_pass else 'FAIL'}`",
        f"- **Distance bins (`OB-P1` strict hits):** `{dict(dist_bins)}` | **Strands:** `{summary['verified_strict_hit_ge20_strands']}`",
        "",
        "| Group | N | Unmasked `>=2.0` Own / Decoy (Oracle-Fail) | Strict-Hit `>=2.0` Own (95% CI) / Decoy (95% CI) | Strict Ratio |",
        "|---|---:|---:|---:|---:|",
    ]
    for k in ("ALL__any", "ALL__strict_brk", "ALL__nuisance_brk", "ecDNA__any", "BFB__any", "Complex-non-cyclic__any", "Linear__any", "FAN__any"):
        if k not in groups_out:
            continue
        v = groups_out[k]
        rs = f"{v['ratio_strict_ge20']}x" if v["ratio_strict_ge20"] is not None else "inf"
        md.append(
            f"| `{k}` | {v['n']:,} | {v['own_unmasked_ge20_pct']}% / {v['dec_unmasked_ge20_pct']}% | "
            f"**{v['own_strict_ge20_pct']}%** {v['own_strict_ge20_wilson95']} / {v['dec_strict_ge20_pct']}% {v['dec_strict_ge20_wilson95']} | **{rs}** |"
        )
    md.append("")
    rep_path = OUT_DIR / f"OPTIONB_MMBIR_REPORT_{split_name}.md"
    rep_path.write_text("\n".join(md), encoding="utf-8", newline="\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
