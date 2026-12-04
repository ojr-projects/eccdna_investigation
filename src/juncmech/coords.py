"""Reference genome loading, coordinate normalization, and exact shift-invariant MH helpers.

All internal coordinates use 0-based half-open [start, end) intervals on UCSC-style
chromosome names ('chr1'..'chr22', 'chrX', 'chrY').
"""

from __future__ import annotations

import gzip
import math
from collections import Counter
from pathlib import Path

COMP_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(COMP_TABLE)[::-1]


def normalize_chrom(chrom: str) -> str:
    c = chrom.strip()
    if c.startswith("chr"):
        return c
    if c == "MT":
        return "chrM"
    return f"chr{c}"


def load_fasta_chrom(fasta_gz: Path, target_chrom: str) -> str:
    """Stream a single chromosome from a gzipped FASTA into an uppercase string."""
    target = normalize_chrom(target_chrom)
    chunks: list[str] = []
    in_target = False
    with gzip.open(fasta_gz, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if in_target:
                    break
                header_chrom = normalize_chrom(line[1:].split()[0])
                in_target = header_chrom == target
            elif in_target:
                chunks.append(line.strip().upper())
    if not chunks:
        raise KeyError(f"Chromosome {target} not found in {fasta_gz}")
    return "".join(chunks)


def iter_fasta_chroms(fasta_gz: Path, allowed_chroms: set[str] | None = None):
    """Yield (chrom_name, uppercase_seq) one chromosome at a time to keep peak RSS low."""
    cur_chrom: str | None = None
    chunks: list[str] = []
    with gzip.open(fasta_gz, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur_chrom is not None and (allowed_chroms is None or cur_chrom in allowed_chroms):
                    yield cur_chrom, "".join(chunks)
                cur_chrom = normalize_chrom(line[1:].split()[0])
                chunks = []
            else:
                if cur_chrom is not None and (allowed_chroms is None or cur_chrom in allowed_chroms):
                    chunks.append(line.strip().upper())
    if cur_chrom is not None and (allowed_chroms is None or cur_chrom in allowed_chroms):
        yield cur_chrom, "".join(chunks)


def exact_deletion_mh(chrom_seq: str, start0: int, end0: int, max_scan: int = 100) -> tuple[int, int, int, bool]:
    """Compute shift-invariant exact microhomology for a 0-based half-open deletion [start0, end0).

    Never modifies or greedily shifts blunt coordinates.
    Let P = LCP(ref[start0:], ref[end0:]) (rightward equivalence shift, ACGT only)
        Q = LCS(ref[:start0], ref[:end0]) (leftward equivalence shift, ACGT only)
    With scan_lim = max(max_scan, del_len), p = min(P, scan_lim), q = min(Q, scan_lim),
    m_shift = min(p + q, scan_lim) == min(P + Q, scan_lim) is strictly invariant across
    all equivalent representations of the deleted interval (left-aligned, right-aligned,
    or interior), even when del_len > max_scan or P + Q > scan_lim.

    Returns:
        (m_shift, m_capped, del_len, is_tandem_repeat_unit)
        where m_capped = min(m_shift, del_len) and is_tandem_repeat_unit = (m_shift >= del_len).
    """
    n = len(chrom_seq)
    del_len = end0 - start0
    if del_len <= 0 or start0 < 0 or end0 > n:
        raise ValueError(f"Invalid deletion interval [{start0}, {end0}) for chrom length {n}")

    scan_lim = max(max_scan, del_len)

    # Rightward LCP: compare ref[start0 + k] with ref[end0 + k] (exclude ambiguous N)
    p = 0
    lim_r = min(scan_lim, n - end0)
    while p < lim_r:
        b = chrom_seq[start0 + p]
        if b != chrom_seq[end0 + p] or b not in "ACGTacgt":
            break
        p += 1

    # Leftward LCS: compare ref[start0 - 1 - k] with ref[end0 - 1 - k] (exclude ambiguous N)
    q = 0
    lim_l = min(scan_lim, start0)
    while q < lim_l:
        b = chrom_seq[start0 - 1 - q]
        if b != chrom_seq[end0 - 1 - q] or b not in "ACGTacgt":
            break
        q += 1

    m_shift = min(p + q, scan_lim)
    m_capped = min(m_shift, del_len)
    is_repeat_unit = m_shift >= del_len
    return m_shift, m_capped, del_len, is_repeat_unit


def kmer_entropy(seq: str, k: int = 3) -> float:
    """Shannon entropy (bits, max 2*k = 6.0 for k=3) of valid ACGT k-mers in seq."""
    s = seq.upper()
    counts: Counter[str] = Counter()
    total = 0
    for i in range(0, len(s) - k + 1):
        km = s[i : i + k]
        if all(b in "ACGT" for b in km):
            counts[km] += 1
            total += 1
    if total == 0:
        return 0.0
    ent = 0.0
    for c in counts.values():
        p = c / total
        ent -= p * math.log2(p)
    return ent


def kmer_diversity(seq: str, k: int = 3) -> float:
    """Fraction of unique k-mers among all valid k-mers in seq (1-line trivial complexity baseline)."""
    s = seq.upper()
    kmers = [s[i : i + k] for i in range(0, len(s) - k + 1) if all(b in "ACGT" for b in s[i : i + k])]
    if not kmers:
        return 0.0
    return len(set(kmers)) / len(kmers)


def flank_kmer_diversity(left_seq: str, right_seq: str, k: int = 3) -> float:
    """Mean k-mer diversity across left and right reference flanks without artificial cross-junction k-mers."""
    vals: list[float] = []
    for flank in (left_seq, right_seq):
        s = flank.upper()
        kmers = [s[i : i + k] for i in range(0, len(s) - k + 1) if all(b in "ACGT" for b in s[i : i + k])]
        if kmers:
            vals.append(len(set(kmers)) / len(kmers))
    if not vals:
        return 0.0
    return sum(vals) / len(vals)
