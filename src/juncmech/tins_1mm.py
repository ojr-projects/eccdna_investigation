"""1-bp-Mismatch-Tolerant Local TINS Scanner (Option B, standalone from frozen v0.5.4 tins.py).

Pol-theta is an error-prone polymerase (~1-3% per-base error rate), so 10-30 bp templated
insertions can carry 1 internal mismatch that splits an exact-substring match. This module
scans +-window bp breakend arms for BOTH exact and 1-bp-mismatch templated matches (direct &
snap-back), extends exact flanking primer MH on both sides, and calibrates against a locus-
specific dinucleotide 1-mismatch Poisson null.
"""

from __future__ import annotations

import math
from collections import Counter
from dataclasses import dataclass

from juncmech.coords import revcomp
from juncmech.gapped_mh import CanonicalBreakend
from juncmech.tins import scan_breakend_tins


def _local_dinuc_model(seq: str) -> tuple[dict[str, float], dict[str, dict[str, float]]]:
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


def _seq_prob_dinuc(seq: str, mono: dict[str, float], trans: dict[str, dict[str, float]]) -> float:
    if not seq:
        return 1.0
    p = mono.get(seq[0], 0.25)
    for i in range(1, len(seq)):
        p *= trans.get(seq[i - 1], {}).get(seq[i], 0.25)
    return max(1e-30, p)


@dataclass(frozen=True)
class TINS1MMFeatures:
    ins_len: int
    is_tandem_dup: bool
    exact_score_dinuc: float
    best_1mm_len: int
    best_1mm_mismatches: int
    best_1mm_flank_mh: int
    best_1mm_extended_len: int
    best_1mm_strand: str  # 'none' | 'direct' | 'snapback'
    score_1mm_dinuc: float
    score_1mm_uniform: float
    best_combined_dinuc: float
    rescued_by_1mm: bool  # True iff exact_score_dinuc < 1.5 and score_1mm_dinuc >= 1.5


def _seq_prob_1mm_dinuc(seq: str, mono: dict[str, float], trans: dict[str, dict[str, float]]) -> float:
    """Exact probability that a random draw from the locus dinucleotide Markov chain matches `seq` with <= 1 internal mismatch.

    An interior mismatch at position i (1 <= i <= k-2) replaces seq[i] with any of the 3 other bases,
    so P(match with 1mm at i) = P_exact * sum_{b != seq[i]} [P(b|seq[i-1])*P(seq[i+1]|b)] / [P(seq[i]|seq[i-1])*P(seq[i+1]|seq[i])].
    """
    k = len(seq)
    p_ex = _seq_prob_dinuc(seq, mono, trans)
    if k < 3:
        return p_ex
    total = p_ex
    for i in range(1, k - 1):
        prev_b, cur_b, next_b = seq[i - 1], seq[i], seq[i + 1]
        denom = max(1e-12, trans.get(prev_b, {}).get(cur_b, 0.25) * trans.get(cur_b, {}).get(next_b, 0.25))
        alt_sum = 0.0
        for b in "ACGT":
            if b != cur_b:
                alt_sum += trans.get(prev_b, {}).get(b, 0.25) * trans.get(b, {}).get(next_b, 0.25)
        total += p_ex * (alt_sum / denom)
    return min(1.0, max(1e-30, total))


def _seq_prob_1mm_uniform(k: int) -> float:
    """Uniform p=0.25 probability of matching length k with <= 1 interior mismatch (positions 1..k-2)."""
    if k < 3:
        return 0.25 ** k
    return min(1.0, (1.0 + 3.0 * (k - 2)) * (0.25 ** k))


def scan_breakend_tins_1mm(
    brk: CanonicalBreakend,
    window: int = 100,
    min_len_1mm: int = 7,
    max_flank_mh: int = 8,
) -> TINS1MMFeatures:
    """Scan dual breakend +-window bp for exact + 1-bp-mismatch-tolerant TINS."""
    # Always compute frozen exact TINS first so we preserve exact tandem-dup guard & exact score
    ex = scan_breakend_tins(brk, window=window)
    ins = brk.ins_seq.upper()
    L = len(ins)
    if ex.is_tandem_dup or L < min_len_1mm or not all(b in "ACGT" for b in ins):
        return TINS1MMFeatures(
            ins_len=L,
            is_tandem_dup=ex.is_tandem_dup,
            exact_score_dinuc=ex.neg_log10_p_tins_dinuc,
            best_1mm_len=0,
            best_1mm_mismatches=0,
            best_1mm_flank_mh=0,
            best_1mm_extended_len=0,
            best_1mm_strand="none",
            score_1mm_dinuc=0.0,
            score_1mm_uniform=0.0,
            best_combined_dinuc=ex.neg_log10_p_tins_dinuc,
            rescued_by_1mm=False,
        )

    w = min(window, len(brk.retained_L), len(brk.deleted_L), len(brk.deleted_R), len(brk.retained_R))
    arm1 = (brk.retained_L[-w:] + brk.deleted_L[:w]).upper()
    arm2 = (brk.deleted_R[-w:] + brk.retained_R[:w]).upper()
    ret_l = brk.retained_L[-max_flank_mh:].upper()
    ret_r = brk.retained_R[:max_flank_mh].upper()
    mono, trans = _local_dinuc_model(arm1 + arm2)

    # Search full ins_seq (or longest >= min_len_1mm substring if L > 20) with <= 1 interior mismatch
    # Fast exact scan over both arms (each ~200 bp -> 400 positions total, <0.2 ms in Python!)
    ins_rc = revcomp(ins)
    is_pal = ins == ins_rc
    queries = [("direct", ins)] if is_pal else [("direct", ins), ("snapback", ins_rc)]

    best_ext = 0
    best_mlen = 0
    best_mm = 0
    best_fmh = 0
    best_strand = "none"
    best_ext_seq = ""
    n_arm_pos = 0

    for arm in (arm1, arm2):
        alen = len(arm)
        n_arm_pos += max(0, alen - L + 1)
        for slbl, q in queries:
            # 1) Full-insertion scan with <= 1 interior mismatch (positions 1..L-2) + exact flanking primer MH
            for pos in range(0, alen - L + 1):
                # Endpoints of ins must match (interior mismatch only so we don't just shrink by 1 bp!)
                if arm[pos] != q[0] or arm[pos + L - 1] != q[L - 1]:
                    continue
                mm = 0
                ok = True
                for i in range(1, L - 1):
                    ab = arm[pos + i]
                    if ab != q[i]:
                        if ab not in "ACGT":
                            ok = False
                            break
                        mm += 1
                        if mm > 1:
                            ok = False
                            break
                if not ok:
                    continue
                # Extend exact flanking primer MH on both sides
                fl = 0
                fr = 0
                if slbl == "direct":
                    while fl < len(ret_l) and pos - 1 - fl >= 0 and arm[pos - 1 - fl] == ret_l[-1 - fl] and arm[pos - 1 - fl] in "ACGT":
                        fl += 1
                    while fr < len(ret_r) and pos + L + fr < alen and arm[pos + L + fr] == ret_r[fr] and arm[pos + L + fr] in "ACGT":
                        fr += 1
                    ext_seq = ret_l[-fl:] + q + ret_r[:fr] if fl else q + ret_r[:fr]
                else:
                    # snapback: revcomp(ret_l[-fl:] + ins + ret_r[:fr]) = revcomp(ret_r[:fr]) + ins_rc + revcomp(ret_l[-fl:])
                    rc_r = revcomp(ret_r)
                    rc_l = revcomp(ret_l)
                    while fr < len(rc_r) and pos - 1 - fr >= 0 and arm[pos - 1 - fr] == rc_r[-1 - fr] and arm[pos - 1 - fr] in "ACGT":
                        fr += 1
                    while fl < len(rc_l) and pos + L + fl < alen and arm[pos + L + fl] == rc_l[fl] and arm[pos + L + fl] in "ACGT":
                        fl += 1
                    ext_seq = (rc_r[-fr:] if fr else "") + q + rc_l[:fl]
                ext_len = L + fl + fr
                if (ext_len > best_ext) or (ext_len == best_ext and mm < best_mm):
                    best_ext = ext_len
                    best_mlen = L
                    best_mm = mm
                    best_fmh = fl + fr
                    best_strand = slbl
                    best_ext_seq = ext_seq

    if best_ext < min_len_1mm:
        return TINS1MMFeatures(
            ins_len=L,
            is_tandem_dup=False,
            exact_score_dinuc=ex.neg_log10_p_tins_dinuc,
            best_1mm_len=0,
            best_1mm_mismatches=0,
            best_1mm_flank_mh=0,
            best_1mm_extended_len=0,
            best_1mm_strand="none",
            score_1mm_dinuc=0.0,
            score_1mm_uniform=0.0,
            best_combined_dinuc=ex.neg_log10_p_tins_dinuc,
            rescued_by_1mm=False,
        )

    # Calibrate via Poisson hit probability with exact trial multiplicity:
    # strands * positions * (best_fmh + 1) flank-split ways
    n_strands = 1.0 if (is_pal and best_fmh == 0) else 2.0
    n_trials = n_strands * float(max(1, n_arm_pos)) * float(best_fmh + 1)
    if best_mm == 0:
        p_d = _seq_prob_dinuc(best_ext_seq, mono, trans)
        p_u = 0.25 ** best_ext
    else:
        p_d = _seq_prob_1mm_dinuc(best_ext_seq, mono, trans)
        p_u = _seq_prob_1mm_uniform(best_ext)
    lam_d = n_trials * p_d
    lam_u = n_trials * p_u
    ph_d = lam_d if lam_d < 1e-6 else -math.expm1(-lam_d)
    ph_u = lam_u if lam_u < 1e-6 else -math.expm1(-lam_u)
    s_d = round(-math.log10(max(1e-30, min(1.0, ph_d))), 4)
    s_u = round(-math.log10(max(1e-30, min(1.0, ph_u))), 4)
    comb = max(ex.neg_log10_p_tins_dinuc, s_d)
    rescued = (ex.neg_log10_p_tins_dinuc < 1.5) and (s_d >= 1.5)
    return TINS1MMFeatures(
        ins_len=L,
        is_tandem_dup=False,
        exact_score_dinuc=ex.neg_log10_p_tins_dinuc,
        best_1mm_len=best_mlen,
        best_1mm_mismatches=best_mm,
        best_1mm_flank_mh=best_fmh,
        best_1mm_extended_len=best_ext,
        best_1mm_strand=best_strand,
        score_1mm_dinuc=s_d,
        score_1mm_uniform=s_u,
        best_combined_dinuc=round(comb, 4),
        rescued_by_1mm=rescued,
    )
