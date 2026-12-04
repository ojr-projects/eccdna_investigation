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


def amplicon_to_canonical_cuts(
    pos1: int, flank1: int, pos2: int, flank2: int, hom_len: int
) -> tuple[int, str, int, str]:
    """Convert AmpliconRepository 0-based inclusive (pos1, pos2) + flanking coords to canonical (cut1, s1, cut2, s2).

    Verified in results/coordinate_verification_amplicon_hmf.json across all 4 orientations ('++', '+-', '-+', '--'):
      - flank < pos -> side == 'L' (retained arm left of pos, inclusive of 0-based pos -> blunt cut = pos + 1)
      - flank > pos -> side == 'R' (retained arm right of pos, inclusive of 0-based pos -> blunt cut = pos)
      - When hom_len > 0, both arms include the hom_len-bp MH overlap, so arm 1 is shifted back by hom_len
        to yield the canonical non-overlapping cut pair matching extract_breakend_arms.
      - When hom_len <= 0 (blunt or insertion), zero shift is applied.
    """
    s1 = "L" if flank1 < pos1 else "R"
    s2 = "L" if flank2 < pos2 else "R"
    mh = max(0, hom_len)
    cut1 = (pos1 + 1 - mh) if s1 == "L" else (pos1 + mh)
    cut2 = (pos2 + 1) if s2 == "L" else pos2
    return cut1, s1, cut2, s2


def amplicon_ins_to_canonical(ins_seq: str, chrom1: str, chrom2: str, orientation: str) -> str:
    """Orient AmpliconRepository SV_summary homology_sequence onto the canonical junction strand.

    Empirically verified 100.0% across all 2,028 non-palindromic HMF DEV exact MH>=4 junctions
    and confirmed by 6-7x flanking-primer-MH recovery on DEV insertions (hom_len <= -3):
      - Intrachromosomal '+-' (deletion-like, L->R): SV_summary reports reverse complement -> revcomp().
      - Intrachromosomal '-+' (duplication-like, R->L): SV_summary reports junction strand -> as-is.
      - Interchromosomal '+-': SV_summary reports junction strand -> as-is.
      - Interchromosomal '-+': SV_summary reports reverse complement -> revcomp().
      - '++' and '--' (foldback / inversion / interchromosomal): SV_summary does not preserve the
        1-bit contig strand (~50/50 forward vs revcomp), so ins_seq is returned uppercase as-is.
    """
    seq = ins_seq.strip().upper()
    if not seq:
        return ""
    same_chrom = normalize_chrom(chrom1) == normalize_chrom(chrom2)
    ori = orientation.strip()
    if (same_chrom and ori == "+-") or ((not same_chrom) and ori == "-+"):
        return revcomp(seq)
    return seq
