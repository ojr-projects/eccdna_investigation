"""Fast chromosome-indexed RepeatMasker and Umap k50 mappability interval tracks."""

from __future__ import annotations

import gzip
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from juncmech.coords import normalize_chrom

LOW_COMPLEXITY_CLASSES = frozenset({"Simple_repeat", "Low_complexity", "Satellite"})


@dataclass
class IntervalIndex:
    """Sorted, non-overlapping 0-based half-open [start, end) intervals per chromosome."""

    starts: dict[str, np.ndarray]
    ends: dict[str, np.ndarray]

    def contains_interval(self, chrom: str, s: int, e: int) -> bool:
        """True iff the non-empty [s, e) interval is contained inside a single merged interval."""
        if e <= s:
            return False
        c = normalize_chrom(chrom)
        st = self.starts.get(c)
        if st is None or len(st) == 0:
            return False
        idx = int(np.searchsorted(st, s, side="right")) - 1
        if idx < 0:
            return False
        return int(self.ends[c][idx]) >= e

    def overlaps_interval(self, chrom: str, s: int, e: int) -> bool:
        """True iff the non-empty [s, e) interval overlaps any interval in the index."""
        if e <= s:
            return False
        c = normalize_chrom(chrom)
        st = self.starts.get(c)
        if st is None or len(st) == 0:
            return False
        en = self.ends[c]
        # Candidate interval starting strictly before e
        idx = int(np.searchsorted(st, e, side="left")) - 1
        if idx < 0:
            return False
        return int(en[idx]) > s

    def contains_intervals_vec(self, chrom: str, s_arr: np.ndarray, e_arr: np.ndarray) -> np.ndarray:
        """Vectorized contains_interval for sorted/unsorted arrays on one chromosome."""
        c = normalize_chrom(chrom)
        st = self.starts.get(c)
        if st is None or len(st) == 0:
            return np.zeros(len(s_arr), dtype=bool)
        en = self.ends[c]
        idx = np.searchsorted(st, s_arr, side="right") - 1
        valid = (idx >= 0) & (e_arr > s_arr)
        out = np.zeros(len(s_arr), dtype=bool)
        if np.any(valid):
            out[valid] = en[idx[valid]] >= e_arr[valid]
        return out

    def overlaps_intervals_vec(self, chrom: str, s_arr: np.ndarray, e_arr: np.ndarray) -> np.ndarray:
        """Vectorized overlaps_interval on one chromosome."""
        c = normalize_chrom(chrom)
        st = self.starts.get(c)
        if st is None or len(st) == 0:
            return np.zeros(len(s_arr), dtype=bool)
        en = self.ends[c]
        idx = np.searchsorted(st, e_arr, side="left") - 1
        valid = (idx >= 0) & (e_arr > s_arr)
        out = np.zeros(len(s_arr), dtype=bool)
        if np.any(valid):
            out[valid] = en[idx[valid]] > s_arr[valid]
        return out


def _merge_intervals(raw: dict[str, list[tuple[int, int]]]) -> IntervalIndex:
    starts: dict[str, np.ndarray] = {}
    ends: dict[str, np.ndarray] = {}
    for chrom, ivs in raw.items():
        non_empty = [(s, e) for s, e in ivs if e > s]
        if not non_empty:
            continue
        non_empty.sort()
        ms: list[int] = []
        me: list[int] = []
        cs, ce = non_empty[0]
        for s, e in non_empty[1:]:
            if s <= ce:
                if e > ce:
                    ce = e
            else:
                ms.append(cs)
                me.append(ce)
                cs, ce = s, e
        ms.append(cs)
        me.append(ce)
        starts[chrom] = np.asarray(ms, dtype=np.int32)
        ends[chrom] = np.asarray(me, dtype=np.int32)
    return IntervalIndex(starts=starts, ends=ends)


def load_bed_index(bed_gz: Path, allowed_chroms: set[str] | None = None) -> IntervalIndex:
    """Load a 0-based half-open BED(.gz) file into a merged IntervalIndex."""
    raw: dict[str, list[tuple[int, int]]] = defaultdict(list)
    opener = gzip.open if bed_gz.suffix == ".gz" else open
    with opener(bed_gz, "rt") as fh:
        for line in fh:
            if not line or line.startswith(("track", "browser", "#")):
                continue
            parts = line.split("\t")
            c = normalize_chrom(parts[0])
            if allowed_chroms is not None and c not in allowed_chroms:
                continue
            raw[c].append((int(parts[1]), int(parts[2])))
    return _merge_intervals(raw)


def load_rmsk_indices(
    rmsk_txt_gz: Path, allowed_chroms: set[str] | None = None
) -> tuple[IntervalIndex, IntervalIndex]:
    """Load UCSC RepeatMasker .txt.gz into (all_repeat_index, simple_low_complexity_index)."""
    raw_all: dict[str, list[tuple[int, int]]] = defaultdict(list)
    raw_lc: dict[str, list[tuple[int, int]]] = defaultdict(list)
    with gzip.open(rmsk_txt_gz, "rt") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            c = normalize_chrom(parts[5])
            if allowed_chroms is not None and c not in allowed_chroms:
                continue
            s = int(parts[6])
            e = int(parts[7])
            rep_class = parts[11]
            raw_all[c].append((s, e))
            if rep_class in LOW_COMPLEXITY_CLASSES:
                raw_lc[c].append((s, e))
    return _merge_intervals(raw_all), _merge_intervals(raw_lc)


def load_dispersed_rmsk_families(
    rmsk_txt_gz: Path, allowed_chroms: set[str] | None = None
) -> dict[str, tuple[np.ndarray, np.ndarray, np.ndarray, list[str]]]:
    """Load non-simple-repeat RepeatMasker (start, end, prefix_max_end, repFamily) arrays."""
    raw: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    with gzip.open(rmsk_txt_gz, "rt") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            c = normalize_chrom(parts[5])
            if allowed_chroms is not None and c not in allowed_chroms:
                continue
            if parts[11] in LOW_COMPLEXITY_CLASSES:
                continue
            s, e = int(parts[6]), int(parts[7])
            if e > s:
                raw[c].append((s, e, parts[12]))
    out: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray, list[str]]] = {}
    for c, rows in raw.items():
        rows.sort()
        starts = np.asarray([r[0] for r in rows], dtype=np.int32)
        ends = np.asarray([r[1] for r in rows], dtype=np.int32)
        max_ends = np.maximum.accumulate(ends)
        out[c] = (starts, ends, max_ends, [r[2] for r in rows])
    return out


def lookup_rmsk_families(
    fam_idx: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray, list[str]]],
    chrom: str,
    pos0: int,
    pad: int = 10,
) -> frozenset[str]:
    """Return all dispersed RepeatMasker families overlapping [pos0 - pad, pos0 + pad).

    Uses prefix-max `max_ends` so nested/overlapping elements (e.g. an Alu inside a longer L1)
    never shadow an enclosing interval.
    """
    tup = fam_idx.get(normalize_chrom(chrom))
    if tup is None:
        return frozenset()
    starts, ends, max_ends, fams = tup
    q_start = pos0 - pad
    q_end = pos0 + pad
    idx = int(np.searchsorted(starts, q_end, side="left")) - 1
    found: set[str] = set()
    i = idx
    while i >= 0 and int(max_ends[i]) > q_start:
        if int(ends[i]) > q_start:
            found.add(fams[i])
        i -= 1
    return frozenset(found)
