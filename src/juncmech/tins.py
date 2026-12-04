"""Local +-100 bp templated insertion (TINS) scanner with shifted-window empirical null."""

from __future__ import annotations

from dataclasses import dataclass

from juncmech.coords import revcomp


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
