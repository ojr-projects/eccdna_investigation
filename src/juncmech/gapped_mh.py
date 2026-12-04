"""Universal canonical breakend alignment, exact + 1-bp-interrupted MH, and dinucleotide null scoring.

Canonical oriented breakend representation (valid for DEL, DUP, h2hINV, t2tINV, TRA, and circles):
  - retained_L : W bases immediately upstream of breakend 1, oriented 5'->3' TOWARD the junction.
  - deleted_L  : W bases immediately downstream of breakend 1 (excised arm), oriented 5'->3' AWAY from the junction.
  - deleted_R  : W bases immediately upstream of breakend 2 (excised arm), oriented 5'->3' TOWARD the junction.
  - retained_R : W bases immediately downstream of breakend 2, oriented 5'->3' AWAY from the junction.
  Junction product = retained_L + INSSEQ + retained_R.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from scipy.stats import chi2

from juncmech.coords import revcomp

BASES = "ACGT"
BASE_IDX = {"A": 0, "C": 1, "G": 2, "T": 3}


@dataclass(frozen=True)
class CanonicalBreakend:
    retained_L: str
    deleted_L: str
    deleted_R: str
    retained_R: str
    ins_seq: str = ""


@dataclass(frozen=True)
class MHFeatures:
    m_exact: int
    p_right: int
    q_left: int
    ext_1mm_right: int
    ext_1mm_left: int
    ext_1mm_best: int
    ext_1bulge_best: int
    m_interrupted_total: int  # m_exact + ext_1mm_best (only if ext_1mm_best >= 1)
    p_match_locus: float      # locus-specific sum_b f_L(b) * f_R(b)
    neg_log10_p_exact_uniform: float
    neg_log10_p_exact_dinuc: float
    neg_log10_p_interrupted_uniform: float
    neg_log10_p_interrupted_dinuc: float
    interrupted_llr_gain_dinuc: float  # extra surprise bits from 1-mm extension beyond m_exact


def extract_breakend_arms(
    seq1: str,
    pos1_0: int,
    side1: str,
    seq2: str,
    pos2_0: int,
    side2: str,
    window: int = 100,
    ins_seq: str = "",
) -> CanonicalBreakend:
    """Build canonical (retained_L, deleted_L, deleted_R, retained_R) for arbitrary breakend sides.

    Convention (0-based cut positions):
      - side1 == 'L': retained arm 1 lies to the LEFT of cut pos1_0 on '+' strand:
            retained_L = seq1[pos1_0 - W : pos1_0]
            deleted_L  = seq1[pos1_0 : pos1_0 + W]
      - side1 == 'R': retained arm 1 lies to the RIGHT of cut pos1_0 on '+' strand, so reading
            5'->3' TOWARD the junction traverses the '-' strand (reverse complement):
            retained_L = revcomp(seq1[pos1_0 : pos1_0 + W])
            deleted_L  = revcomp(seq1[pos1_0 - W : pos1_0])
      - side2 == 'R': retained arm 2 lies to the RIGHT of cut pos2_0 on '+' strand:
            deleted_R  = seq2[pos2_0 - W : pos2_0]
            retained_R = seq2[pos2_0 : pos2_0 + W]
      - side2 == 'L': retained arm 2 lies to the LEFT of cut pos2_0 on '+' strand, so reading
            5'->3' AWAY from the junction traverses the '-' strand (reverse complement):
            deleted_R  = revcomp(seq2[pos2_0 : pos2_0 + W])
            retained_R = revcomp(seq2[pos2_0 - W : pos2_0])
    """
    w = window
    if pos1_0 < w or pos1_0 + w > len(seq1):
        raise ValueError(f"Breakend 1 pos {pos1_0} out of bounds for window {w} (len {len(seq1)})")
    if pos2_0 < w or pos2_0 + w > len(seq2):
        raise ValueError(f"Breakend 2 pos {pos2_0} out of bounds for window {w} (len {len(seq2)})")

    if side1 == "L":
        retained_L = seq1[pos1_0 - w : pos1_0]
        deleted_L = seq1[pos1_0 : pos1_0 + w]
    elif side1 == "R":
        retained_L = revcomp(seq1[pos1_0 : pos1_0 + w])
        deleted_L = revcomp(seq1[pos1_0 - w : pos1_0])
    else:
        raise ValueError(f"Invalid side1: {side1!r} (expected 'L' or 'R')")

    if side2 == "R":
        deleted_R = seq2[pos2_0 - w : pos2_0]
        retained_R = seq2[pos2_0 : pos2_0 + w]
    elif side2 == "L":
        deleted_R = revcomp(seq2[pos2_0 : pos2_0 + w])
        retained_R = revcomp(seq2[pos2_0 - w : pos2_0])
    else:
        raise ValueError(f"Invalid side2: {side2!r} (expected 'L' or 'R')")

    return CanonicalBreakend(
        retained_L=retained_L.upper(),
        deleted_L=deleted_L.upper(),
        deleted_R=deleted_R.upper(),
        retained_R=retained_R.upper(),
        ins_seq=ins_seq.upper(),
    )


def _composition_and_transitions(seq: str, pseudocount: float = 0.5) -> tuple[list[float], list[list[float]]]:
    """Empirical mononucleotide frequencies and 1st-order Markov transition matrix with Laplace smoothing."""
    mono = [pseudocount] * 4
    trans = [[pseudocount] * 4 for _ in range(4)]
    prev = -1
    for ch in seq:
        idx = BASE_IDX.get(ch, -1)
        if idx >= 0:
            mono[idx] += 1.0
            if prev >= 0:
                trans[prev][idx] += 1.0
        prev = idx
    msum = sum(mono)
    mono_f = [x / msum for x in mono]
    trans_p = []
    for row in trans:
        rsum = sum(row)
        trans_p.append([x / rsum for x in row])
    return mono_f, trans_p


def _dinuc_run_log10_prob(
    matched_seq: str,
    mono_L: list[float],
    mono_R: list[float],
    trans_L: list[list[float]],
    trans_R: list[list[float]],
) -> float:
    """Log10 probability of matching a contiguous run of length len(matched_seq) under local dinuc null.

    Uses the exact locus-specific match probability at position 0:
        P(match at 0) = sum_b f_L(b) * f_R(b)
    and at each subsequent position k >= 1 conditioned on the previous matched base b_{k-1}:
        P(match at k | b_{k-1}) = sum_b P_L(b | b_{k-1}) * P_R(b | b_{k-1})
    """
    L = len(matched_seq)
    if L == 0:
        return 0.0
    p0 = sum(mono_L[b] * mono_R[b] for b in range(4))
    log10_p = math.log10(max(p0, 1e-12))
    for k in range(1, L):
        prev_idx = BASE_IDX.get(matched_seq[k - 1], -1)
        if prev_idx >= 0:
            pk = sum(trans_L[prev_idx][b] * trans_R[prev_idx][b] for b in range(4))
        else:
            pk = p0
        log10_p += math.log10(max(pk, 1e-12))
    return log10_p


def score_canonical_mh(brk: CanonicalBreakend, max_scan: int = 80) -> MHFeatures:
    """Compute exact MH, 1-bp-interrupted MH, 1-bp-bulge MH, and locus-specific dinuc null log10-p."""
    ret_L = brk.retained_L.upper()
    del_L = brk.deleted_L.upper()
    del_R = brk.deleted_R.upper()
    ret_R = brk.retained_R.upper()

    # Locus-specific composition from full +-W flanks around each breakend
    ctx_L = ret_L + del_L
    ctx_R = del_R + ret_R
    mono_L, trans_L = _composition_and_transitions(ctx_L)
    mono_R, trans_R = _composition_and_transitions(ctx_R)
    p1_locus = sum(mono_L[b] * mono_R[b] for b in range(4))

    # If INSSEQ is non-empty, exact contiguous MH across the cut is 0 by definition
    if brk.ins_seq:
        return MHFeatures(
            m_exact=0,
            p_right=0,
            q_left=0,
            ext_1mm_right=0,
            ext_1mm_left=0,
            ext_1mm_best=0,
            ext_1bulge_best=0,
            m_interrupted_total=0,
            p_match_locus=p1_locus,
            neg_log10_p_exact_uniform=0.0,
            neg_log10_p_exact_dinuc=0.0,
            neg_log10_p_interrupted_uniform=0.0,
            neg_log10_p_interrupted_dinuc=0.0,
            interrupted_llr_gain_dinuc=0.0,
        )

    lim_r = min(max_scan, len(del_L), len(ret_R))
    lim_l = min(max_scan, len(ret_L), len(del_R))

    # 1. Exact shift-invariant contiguous MH: p (right) + q (left)
    p = 0
    while p < lim_r and del_L[p] in BASES and del_L[p] == ret_R[p]:
        p += 1

    q = 0
    while q < lim_l and ret_L[-1 - q] in BASES and ret_L[-1 - q] == del_R[-1 - q]:
        q += 1

    m_exact = min(p + q, max_scan)
    exact_seq = (ret_L[len(ret_L) - q :] if q > 0 else "") + del_L[:p]
    exact_seq = exact_seq[:m_exact]

    # 2. 1-bp-interrupted ungapped MH (Li, Dang, ..., & Wood, Nat Commun 2025)
    # Right extension: skip 1 mismatch at index p, count contiguous matches starting at p + 1
    ext_r = 0
    if p + 1 < lim_r:
        while p + 1 + ext_r < lim_r and del_L[p + 1 + ext_r] in BASES and del_L[p + 1 + ext_r] == ret_R[p + 1 + ext_r]:
            ext_r += 1

    # Left extension: skip 1 mismatch at -1 - q, count contiguous matches starting at -2 - q
    ext_l = 0
    if q + 1 < lim_l:
        while q + 1 + ext_l < lim_l and ret_L[-2 - q - ext_l] in BASES and ret_L[-2 - q - ext_l] == del_R[-2 - q - ext_l]:
            ext_l += 1

    ext_1mm_best = max(ext_r, ext_l)
    if ext_r >= ext_l and ext_r > 0:
        ext_seq = del_L[p + 1 : p + 1 + ext_r]
    elif ext_l > 0:
        ext_seq = ret_L[len(ret_L) - q - 1 - ext_l : len(ret_L) - q - 1]
    else:
        ext_seq = ""

    # 3. 1-bp bulge extension (insertion/deletion of 1 bp in either arm immediately past exact boundary)
    bulge_best = 0
    # Right bulges: (del_L shifted +1 vs ret_R) or (del_L vs ret_R shifted +1)
    for d_off, r_off in ((1, 0), (0, 1)):
        k = 0
        while (
            p + d_off + k < lim_r
            and p + r_off + k < lim_r
            and del_L[p + d_off + k] in BASES
            and del_L[p + d_off + k] == ret_R[p + r_off + k]
        ):
            k += 1
        if k > bulge_best:
            bulge_best = k
    # Left bulges
    for l_off, d_off in ((1, 0), (0, 1)):
        k = 0
        while (
            q + l_off + k < lim_l
            and q + d_off + k < lim_l
            and ret_L[-1 - q - l_off - k] in BASES
            and ret_L[-1 - q - l_off - k] == del_R[-1 - q - d_off - k]
        ):
            k += 1
        if k > bulge_best:
            bulge_best = k

    # 4. Calibrated surprise scores: uniform (naive oracle-fail baseline) vs locus dinucleotide null
    # For exact MH, there are (m_exact + 1) ways to split p + q = m_exact under two-sided geometric sum:
    # P(P + Q >= m) = (1 + m*(1-p)) * p^m  (exact negative-binomial tail for sum of 2 iid Geometric(1-p))
    p_unif = 0.25
    if m_exact == 0:
        neg_log10_exact_unif = 0.0
        neg_log10_exact_dinuc = 0.0
    else:
        prob_exact_unif = (1.0 + m_exact * (1.0 - p_unif)) * (p_unif ** m_exact)
        neg_log10_exact_unif = -math.log10(max(prob_exact_unif, 1e-300))

        # Locus dinucleotide tail approximation: multiplicity (1 + m*(1 - p1)) * prod P_dinuc(match_k)
        log10_run = _dinuc_run_log10_prob(exact_seq, mono_L, mono_R, trans_L, trans_R)
        mult = 1.0 + m_exact * (1.0 - p1_locus)
        neg_log10_exact_dinuc = max(0.0, -(math.log10(mult) + log10_run))

    # Extra surprise from max(ext_r, ext_l) after 1 mismatch (2-sided max -> exact 1 - (1 - p)^2)
    if ext_1mm_best > 0:
        p_one_unif = p_unif ** ext_1mm_best
        p_ext_unif = 1.0 - (1.0 - p_one_unif) ** 2
        gain_unif = max(0.0, -math.log10(max(p_ext_unif, 1e-300)))

        log10_ext_dinuc = _dinuc_run_log10_prob(ext_seq, mono_L, mono_R, trans_L, trans_R)
        p_one_dinuc = min(1.0, 10.0 ** log10_ext_dinuc)
        p_ext_dinuc = 1.0 - (1.0 - p_one_dinuc) ** 2
        gain_dinuc = max(0.0, -math.log10(max(p_ext_dinuc, 1e-300)))
    else:
        gain_unif = 0.0
        gain_dinuc = 0.0

    # Combine exact MH and 1-bp-interrupted extension via Fisher's chi2(df=4) method
    # Applied consistently whenever ext_1mm_best > 0 (including m_exact == 0) so that
    # neg_log10_p_interrupted is strictly monotonic in both m_exact and ext_1mm_best
    # and strictly super-uniform under the null.
    ln10 = math.log(10.0)
    if ext_1mm_best > 0:
        p_comb_unif = float(chi2.sf(2.0 * ln10 * (neg_log10_exact_unif + gain_unif), df=4))
        p_comb_dinuc = float(chi2.sf(2.0 * ln10 * (neg_log10_exact_dinuc + gain_dinuc), df=4))
        neg_log10_int_unif = max(neg_log10_exact_unif, -math.log10(max(p_comb_unif, 1e-300)))
        neg_log10_int_dinuc = max(neg_log10_exact_dinuc, -math.log10(max(p_comb_dinuc, 1e-300)))
    else:
        neg_log10_int_unif = neg_log10_exact_unif
        neg_log10_int_dinuc = neg_log10_exact_dinuc

    m_int_total = m_exact + ext_1mm_best if ext_1mm_best >= 1 else m_exact

    return MHFeatures(
        m_exact=m_exact,
        p_right=p,
        q_left=q,
        ext_1mm_right=ext_r,
        ext_1mm_left=ext_l,
        ext_1mm_best=ext_1mm_best,
        ext_1bulge_best=bulge_best,
        m_interrupted_total=m_int_total,
        p_match_locus=p1_locus,
        neg_log10_p_exact_uniform=neg_log10_exact_unif,
        neg_log10_p_exact_dinuc=neg_log10_exact_dinuc,
        neg_log10_p_interrupted_uniform=neg_log10_int_unif,
        neg_log10_p_interrupted_dinuc=neg_log10_int_dinuc,
        interrupted_llr_gain_dinuc=gain_dinuc,
    )
