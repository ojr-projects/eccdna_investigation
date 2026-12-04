"""Local +-100 bp templated insertion (TINS) scanner with shifted-window empirical null."""

from __future__ import annotations

import math
from dataclasses import dataclass

from juncmech.coords import revcomp
from juncmech.gapped_mh import BASE_IDX, CanonicalBreakend, _composition_and_transitions


@dataclass(frozen=True)
class TINSMatch:
    ins_len: int
    is_tandem_dup: bool
    has_direct_non_tandem: bool
    has_snapback_inv: bool
    direct_offset: int | None
    snapback_offset: int | None
    is_palindrome: bool = False

    @property
    def is_non_tandem_tins(self) -> bool:
        return self.has_direct_non_tandem or self.has_snapback_inv


def scan_exact_tins(
    chrom_seq: str,
    break_pos0: int,
    ins_seq: str,
    window: int = 100,
) -> TINSMatch:
    """Search chrom_seq[break_pos0 - window : break_pos0 + window] for exact full-length ins_seq.

    Convention for a simple insertion between chrom_seq[break_pos0 - 1] and chrom_seq[break_pos0]:
      - Tandem duplication (slippage / immediate repeat):
          chrom_seq[break_pos0 - L : break_pos0] == ins_seq   (immediate left copy)
          OR chrom_seq[break_pos0 : break_pos0 + L] == ins_seq (immediate right copy)
      - Direct non-tandem local template (TINS):
          ins_seq occurs in [break_pos0 - window, break_pos0 + window) at any start position
          excluding the two immediate tandem-duplication positions (break_pos0 - L and break_pos0).
      - Snap-back / inverted local template (TINS):
          For non-palindromic ins_seq (revcomp(ins_seq) != ins_seq), revcomp(ins_seq) occurs
          anywhere in [break_pos0 - window, break_pos0 + window). Palindromic insertions are
          strand-ambiguous and are NOT assigned as snap-back inverted matches (any non-adjacent
          local copy is still captured by has_direct_non_tandem and is_non_tandem_tins).
    """
    ins = ins_seq.upper()
    L = len(ins)
    n = len(chrom_seq)
    if L == 0:
        raise ValueError("ins_seq must be non-empty")
    if break_pos0 < 0 or break_pos0 > n:
        raise ValueError(f"break_pos0={break_pos0} out of bounds for chrom length {n}")
    w_start = max(0, break_pos0 - window)
    w_end = min(n, break_pos0 + window)
    win = chrom_seq[w_start:w_end]

    left_adj = (break_pos0 - L >= 0) and (chrom_seq[break_pos0 - L : break_pos0] == ins)
    right_adj = (break_pos0 + L <= n) and (chrom_seq[break_pos0 : break_pos0 + L] == ins)
    is_tandem = left_adj or right_adj

    # Find closest non-adjacent direct match in window
    best_direct: int | None = None
    pos = win.find(ins, 0)
    while pos != -1:
        gpos = w_start + pos
        if gpos != break_pos0 - L and gpos != break_pos0:
            off = gpos - break_pos0
            if best_direct is None or abs(off) < abs(best_direct):
                best_direct = off
        pos = win.find(ins, pos + 1)

    # Find closest unambiguous inverted / snap-back match in window (exclude palindromes)
    rc = revcomp(ins)
    is_palindrome = rc == ins
    best_inv: int | None = None
    if not is_palindrome:
        pos = win.find(rc, 0)
        while pos != -1:
            gpos = w_start + pos
            off = gpos - break_pos0
            if best_inv is None or abs(off) < abs(best_inv):
                best_inv = off
            pos = win.find(rc, pos + 1)

    return TINSMatch(
        ins_len=L,
        is_tandem_dup=is_tandem,
        has_direct_non_tandem=best_direct is not None,
        has_snapback_inv=best_inv is not None,
        direct_offset=best_direct,
        snapback_offset=best_inv,
        is_palindrome=is_palindrome,
    )


@dataclass(frozen=True)
class BreakendTINSFeatures:
    ins_len: int
    is_tandem_dup: bool
    best_match_len: int         # longest exact match of ins_seq (or substring) inside L_win/R_win
    extended_match_len: int     # longest match including flanking primer MH on retained_L / retained_R
    flanking_mh_len: int        # extended_match_len - best_match_len (when full ins_seq matched)
    match_strand: str           # "direct", "snapback", "palindrome", or "none"
    match_arm: str              # "L", "R", or "none"
    match_offset: int | None    # signed offset relative to cut inside matched arm
    is_full_ins_match: bool
    neg_log10_p_tins_uniform: float
    neg_log10_p_tins_dinuc: float


def _dinuc_seq_log10_prob(
    seq: str,
    mono: list[float],
    trans: list[list[float]],
) -> float:
    """Exact log10 probability of observing exact string `seq` at a single locus under 1st-order Markov null."""
    if not seq:
        return 0.0
    idx0 = BASE_IDX.get(seq[0], -1)
    log10_p = math.log10(max(mono[idx0] if idx0 >= 0 else 0.25, 1e-12))
    prev = idx0
    for ch in seq[1:]:
        cur = BASE_IDX.get(ch, -1)
        if prev >= 0 and cur >= 0:
            pk = trans[prev][cur]
        elif cur >= 0:
            pk = mono[cur]
        else:
            pk = 0.25
        log10_p += math.log10(max(pk, 1e-12))
        prev = cur
    return log10_p


def _poisson_hit_neg_log10_p(n_trials: int, single_trial_log10_p: float) -> float:
    """-log10(1 - exp(-n_trials * 10^single_trial_log10_p)), numerically stable in extreme tail."""
    if n_trials <= 0:
        return 0.0
    log10_lam = math.log10(n_trials) + single_trial_log10_p
    if log10_lam < -6.0:
        # 1 - exp(-lam) ~ lam
        return max(0.0, -log10_lam)
    lam = 10.0 ** min(log10_lam, 300.0)
    p = -math.expm1(-lam)
    return max(0.0, -math.log10(max(p, 1e-300)))


def _longest_common_substring_in_windows(
    query: str,
    windows: list[tuple[str, str, int, tuple[int, ...], tuple[tuple[int, int], ...]]],
) -> tuple[int, str, str, str, int | None]:
    """Find longest exact substring of `query` in list of (arm_label, win_seq, cut_idx, excluded_starts, tandem_spans).

    Returns (best_len, best_substr, arm_label, strand_label, best_offset).
    """
    qlen = len(query)
    best_len = 0
    best_sub = ""
    best_arm = "none"
    best_strand = "none"
    best_off: int | None = None

    # Search descending length from qlen down to 3 (early exit on first match of maximum length)
    for sub_len in range(qlen, 2, -1):
        if sub_len < best_len:
            break
        seen_subs: set[str] = set()
        for q_start in range(0, qlen - sub_len + 1):
            sub = query[q_start : q_start + sub_len]
            if sub in seen_subs:
                continue
            seen_subs.add(sub)
            rc_sub = revcomp(sub)
            is_pal = rc_sub == sub

            for arm_label, win_seq, cut_idx, excl_direct, tandem_spans in windows:
                # Direct search
                pos = win_seq.find(sub, 0)
                while pos != -1:
                    in_tandem_span = any(ts <= pos and (pos + sub_len) <= te for ts, te in tandem_spans)
                    if not (sub_len == qlen and pos in excl_direct) and not in_tandem_span:
                        off = pos - cut_idx
                        if sub_len > best_len or (
                            sub_len == best_len and (best_off is None or abs(off) < abs(best_off))
                        ):
                            best_len = sub_len
                            best_sub = sub
                            best_arm = arm_label
                            best_strand = "palindrome" if is_pal else "direct"
                            best_off = off
                    pos = win_seq.find(sub, pos + 1)

                # Inverted / snap-back search (only if not palindromic)
                if not is_pal:
                    pos = win_seq.find(rc_sub, 0)
                    while pos != -1:
                        off = pos - cut_idx
                        if sub_len > best_len or (
                            sub_len == best_len and (best_off is None or abs(off) < abs(best_off))
                        ):
                            best_len = sub_len
                            best_sub = rc_sub
                            best_arm = arm_label
                            best_strand = "snapback"
                            best_off = off
                        pos = win_seq.find(rc_sub, pos + 1)
        if best_len == sub_len:
            break

    return best_len, best_sub, best_arm, best_strand, best_off


def scan_breakend_tins(
    brk: CanonicalBreakend,
    window: int = 100,
    max_flank_ext: int = 15,
) -> BreakendTINSFeatures:
    """Score local +-window bp direct & snap-back TINS across BOTH canonical breakend arms.

    Key biochemical features captured:
      1. Separates immediate tandem duplications (insert == retained_L[-L:] or retained_R[:L])
         from true non-tandem direct and inverted/snap-back local templates.
      2. For full-length insert matches, extends match left into retained_L and right into retained_R
         to capture Pol-theta flanking primer microhomology (turning short 3-5 bp TINS into crisp
         7-12 bp extended local template matches!).
      3. For longer composite insertions (e.g. 10-50 bp), finds the longest local template substring
         and corrects the null for the exact number of substring trials (L_ins - L_sub + 1).
      4. Emits BOTH naive uniform-0.25 and exact locus-specific dinucleotide-calibrated -log10(p)
         so real-genome oracle-fail calibration checks can compare them directly.
    """
    ins = brk.ins_seq.upper()
    L = len(ins)
    if L < 3 or any(b not in "ACGT" for b in ins):
        return BreakendTINSFeatures(
            ins_len=L,
            is_tandem_dup=False,
            best_match_len=0,
            extended_match_len=0,
            flanking_mh_len=0,
            match_strand="none",
            match_arm="none",
            match_offset=None,
            is_full_ins_match=False,
            neg_log10_p_tins_uniform=0.0,
            neg_log10_p_tins_dinuc=0.0,
        )

    ret_L = brk.retained_L[-window:].upper()
    del_L = brk.deleted_L[:window].upper()
    del_R = brk.deleted_R[-window:].upper()
    ret_R = brk.retained_R[:window].upper()

    L_win = ret_L + del_L
    R_win = del_R + ret_R
    cut_L = len(ret_L)
    cut_R = len(del_R)

    # Immediate tandem duplication on retained arms (or excised edges immediately at cut)
    tandem_L_ret = len(ret_L) >= L and ret_L[-L:] == ins
    tandem_L_del = len(del_L) >= L and del_L[:L] == ins
    tandem_R_del = len(del_R) >= L and del_R[-L:] == ins
    tandem_R_ret = len(ret_R) >= L and ret_R[:L] == ins
    is_tandem = tandem_L_ret or tandem_R_ret or tandem_L_del or tandem_R_del

    excl_L = (cut_L - L, cut_L)
    excl_R = (cut_R - L, cut_R)
    tandem_spans_L: tuple[tuple[int, int], ...] = tuple(
        sp
        for cond, sp in ((tandem_L_ret, (cut_L - L, cut_L)), (tandem_L_del, (cut_L, cut_L + L)))
        if cond
    )
    tandem_spans_R: tuple[tuple[int, int], ...] = tuple(
        sp
        for cond, sp in ((tandem_R_del, (cut_R - L, cut_R)), (tandem_R_ret, (cut_R, cut_R + L)))
        if cond
    )
    windows = [
        ("L", L_win, cut_L, excl_L, tandem_spans_L),
        ("R", R_win, cut_R, excl_R, tandem_spans_R),
    ]

    # Step 1: Check full-length match + flanking primer microhomology extension (left into ret_L, right into ret_R)
    best_ext_len = 0
    best_ext_seq = ""
    best_ext_arm = "none"
    best_ext_strand = "none"
    best_ext_off: int | None = None

    rc_ins = revcomp(ins)
    is_pal = rc_ins == ins

    for arm_label, win_seq, cut_idx, excl_direct, _tandem_spans in windows:
        wlen = len(win_seq)
        # Direct full-length matches (excluding immediate tandem dup positions)
        pos = win_seq.find(ins, 0)
        while pos != -1:
            if pos not in excl_direct:
                # Extend left into ret_L and right into ret_R (valid ACGT bases only; never match 'N')
                kl = 0
                while kl < max_flank_ext and kl < len(ret_L) and pos - 1 - kl >= 0:
                    b_ref = ret_L[-1 - kl]
                    if b_ref in "ACGT" and win_seq[pos - 1 - kl] == b_ref:
                        kl += 1
                    else:
                        break
                kr = 0
                while kr < max_flank_ext and kr < len(ret_R) and pos + L + kr < wlen:
                    b_ref = ret_R[kr]
                    if b_ref in "ACGT" and win_seq[pos + L + kr] == b_ref:
                        kr += 1
                    else:
                        break
                ext_len = L + kl + kr
                off = pos - cut_idx
                if ext_len > best_ext_len or (
                    ext_len == best_ext_len and (best_ext_off is None or abs(off) < abs(best_ext_off))
                ):
                    best_ext_len = ext_len
                    best_ext_seq = win_seq[pos - kl : pos + L + kr]
                    best_ext_arm = arm_label
                    best_ext_strand = "palindrome" if (revcomp(best_ext_seq) == best_ext_seq) else "direct"
                    best_ext_off = off
            pos = win_seq.find(ins, pos + 1)

        # Snap-back / inverted full-length matches (search rc_ins in win_seq, extend in reverse-complement frame!)
        # Even if short `ins` is palindromic (e.g. GATC), flanking primer MH can break symmetry (e.g. TTGATCCG).
        pos = win_seq.find(rc_ins, 0)
        while pos != -1:
            if is_pal and pos in excl_direct:
                pos = win_seq.find(rc_ins, pos + 1)
                continue
            # In junction orientation, revcomp(win_seq[pos : pos+L]) == ins.
            # Left flank (ret_L[-1 - kl]) matches revcomp(win_seq[pos + L + kl])!
            # Right flank (ret_R[kr]) matches revcomp(win_seq[pos - 1 - kr])!
            kl = 0
            while kl < max_flank_ext and kl < len(ret_L) and pos + L + kl < wlen:
                b_ref = ret_L[-1 - kl]
                if b_ref in "ACGT" and revcomp(win_seq[pos + L + kl]) == b_ref:
                    kl += 1
                else:
                    break
            kr = 0
            while kr < max_flank_ext and kr < len(ret_R) and pos - 1 - kr >= 0:
                b_ref = ret_R[kr]
                if b_ref in "ACGT" and revcomp(win_seq[pos - 1 - kr]) == b_ref:
                    kr += 1
                else:
                    break
            ext_len = L + kl + kr
            ext_seq_cand = win_seq[pos - kr : pos + L + kl]
            ext_is_pal = revcomp(ext_seq_cand) == ext_seq_cand
            # Skip redundant palindrome match if it did not break palindrome symmetry
            if is_pal and ext_is_pal:
                pos = win_seq.find(rc_ins, pos + 1)
                continue
            off = pos - cut_idx
            if ext_len > best_ext_len or (
                ext_len == best_ext_len and (best_ext_off is None or abs(off) < abs(best_ext_off))
            ):
                best_ext_len = ext_len
                best_ext_seq = ext_seq_cand
                best_ext_arm = arm_label
                best_ext_strand = "palindrome" if ext_is_pal else "snapback"
                best_ext_off = off
            pos = win_seq.find(rc_ins, pos + 1)

    # Local dinucleotide background pooled across both breakend windows (symmetric w.r.t. strand)
    mono_ctx, trans_ctx = _composition_and_transitions(L_win + "N" + R_win + "N" + revcomp(L_win) + "N" + revcomp(R_win))

    if best_ext_len >= L:
        # Full-length match found!
        # Effective trials for an extended match of length best_ext_len containing ins at any valid flank split:
        # Use symmetry of the EXTENDED match (best_ext_seq): if flanking extension broke palindrome symmetry
        # of a palindromic insert, both forward and inverted orientations were searched (2x trials).
        ext_is_pal_final = revcomp(best_ext_seq) == best_ext_seq
        strand_mult = 1 if ext_is_pal_final else 2
        n_pos = max(0, len(L_win) - L + 1) + max(0, len(R_win) - L + 1)
        n_pos_trials = max(1, n_pos * strand_mult)
        flank_mh = best_ext_len - L
        mult_flank = 1 + flank_mh
        n_eff = n_pos_trials * mult_flank

        log10_p_unif_single = best_ext_len * math.log10(0.25)
        log10_p_dinuc_single = _dinuc_seq_log10_prob(best_ext_seq, mono_ctx, trans_ctx)

        return BreakendTINSFeatures(
            ins_len=L,
            is_tandem_dup=is_tandem,
            best_match_len=L,
            extended_match_len=best_ext_len,
            flanking_mh_len=flank_mh,
            match_strand=best_ext_strand,
            match_arm=best_ext_arm,
            match_offset=best_ext_off,
            is_full_ins_match=True,
            neg_log10_p_tins_uniform=_poisson_hit_neg_log10_p(n_eff, log10_p_unif_single),
            neg_log10_p_tins_dinuc=_poisson_hit_neg_log10_p(n_eff, log10_p_dinuc_single),
        )

    # Step 2: No full-length match -> check longest contiguous local substring inside ins_seq (for L >= 5)
    if L >= 5:
        sub_len, sub_seq, arm, strand, off = _longest_common_substring_in_windows(ins, windows)
        if sub_len >= 4:
            n_sub_starts = L - sub_len + 1
            strand_mult = 1 if strand == "palindrome" else 2
            n_pos = max(0, len(L_win) - sub_len + 1) + max(0, len(R_win) - sub_len + 1)
            n_pos_trials = max(1, n_pos * strand_mult)
            n_eff = n_pos_trials * n_sub_starts
            log10_p_unif_single = sub_len * math.log10(0.25)
            log10_p_dinuc_single = _dinuc_seq_log10_prob(sub_seq, mono_ctx, trans_ctx)
            return BreakendTINSFeatures(
                ins_len=L,
                is_tandem_dup=is_tandem,
                best_match_len=sub_len,
                extended_match_len=sub_len,
                flanking_mh_len=0,
                match_strand=strand,
                match_arm=arm,
                match_offset=off,
                is_full_ins_match=False,
                neg_log10_p_tins_uniform=_poisson_hit_neg_log10_p(n_eff, log10_p_unif_single),
                neg_log10_p_tins_dinuc=_poisson_hit_neg_log10_p(n_eff, log10_p_dinuc_single),
            )

    return BreakendTINSFeatures(
        ins_len=L,
        is_tandem_dup=is_tandem,
        best_match_len=0,
        extended_match_len=0,
        flanking_mh_len=0,
        match_strand="none",
        match_arm="none",
        match_offset=None,
        is_full_ins_match=False,
        neg_log10_p_tins_uniform=0.0,
        neg_log10_p_tins_dinuc=0.0,
    )
