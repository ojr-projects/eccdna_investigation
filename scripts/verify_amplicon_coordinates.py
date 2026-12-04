"""Programmatic coordinate-convention verification for HMF AmpliconRepository SV_summary.tsv (DEV only).

Mandatory safeguard (AGENTS.md §2.5 / SCIENTIFIC_BLUEPRINT.md §4.3 / AUDIT 1 B8a):
  - Enforces load_hmf_amplicon_split_guard(("DEV",)) as VERY FIRST statement in parser loop.
  - Verifies exact 0-based inclusive (pos1, pos2) + flanking-coordinate side inference and
    canonical homology_sequence strand orientation against hg19.fa.gz across ALL 4 orientations
    ('++', '+-', '-+', '--') for BOTH intrachromosomal AND interchromosomal DEV junctions.
"""

from __future__ import annotations

import csv
import json
import tarfile
from collections import Counter, defaultdict
from pathlib import Path

from juncmech.coords import (
    amplicon_ins_to_canonical,
    amplicon_to_canonical_cuts,
    iter_fasta_chroms,
    normalize_chrom,
    revcomp,
)
from juncmech.gapped_mh import extract_breakend_arms, score_canonical_mh
from juncmech.splits import load_hmf_amplicon_split_guard

REPO_ROOT = Path(__file__).resolve().parents[1]
HG19_FA = Path("/home/oliver/data/weft_shared/pcawg/hg19.fa.gz")
HMF_TAR = REPO_ROOT / "data" / "amplicon" / "hmf_graphs_only.tar.gz"
OUT_JSON = REPO_ROOT / "results" / "coordinate_verification_amplicon_hmf.json"
VALID_CHROMS = frozenset({f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"})
W_HALF = 120


def amplicon_to_cut0(
    pos1: int, flank1: int, pos2: int, flank2: int, hom_len: int
) -> tuple[int, str, int, str]:
    """Unshifted cut pair (blunt / insertion reference before MH shift check)."""
    s1 = "L" if flank1 < pos1 else "R"
    s2 = "L" if flank2 < pos2 else "R"
    cut1 = pos1 + 1 if s1 == "L" else pos1
    cut2 = pos2 + 1 if s2 == "L" else pos2
    return cut1, s1, cut2, s2


def main() -> None:
    guard = load_hmf_amplicon_split_guard(("DEV",))

    records = []
    needed_loci: dict[str, set[int]] = defaultdict(set)
    n_files_dev = n_files_skip = n_imprecise = 0
    with tarfile.open(HMF_TAR, "r:gz") as tf:
        for m in tf.getmembers():
            if not m.isfile() or not m.name.endswith("_SV_summary.tsv"):
                continue
            sn = Path(m.name).name.split("_amplicon")[0]
            # FIRST STATEMENT: strict DEV vault exclusion guard
            if not guard.allow_sample(sn):
                n_files_skip += 1
                continue
            n_files_dev += 1
            fh = tf.extractfile(m)
            assert fh is not None
            for r in csv.DictReader((ln.decode("utf-8") for ln in fh), delimiter="\t"):
                hl = r["homology_length"]
                if hl in ("None", "", "NA"):
                    n_imprecise += 1
                    continue
                c1 = normalize_chrom(r["chrom1"])
                c2 = normalize_chrom(r["chrom2"])
                if c1 not in VALID_CHROMS or c2 not in VALID_CHROMS:
                    continue
                p1, f1 = int(r["pos1"]), int(r["pos1_flanking_coordinate"])
                p2, f2 = int(r["pos2"]), int(r["pos2_flanking_coordinate"])
                hl_i = int(hl)
                cut1_ns, s1, cut2_ns, s2 = amplicon_to_cut0(p1, f1, p2, f2, hl_i)
                cut1_sh, _, cut2_sh, _ = amplicon_to_canonical_cuts(p1, f1, p2, f2, hl_i)
                needed_loci[c1].add(cut1_ns)
                needed_loci[c1].add(cut1_sh)
                needed_loci[c2].add(cut2_ns)
                needed_loci[c2].add(cut2_sh)
                records.append((r["orientation"], c1, p1, f1, c2, p2, f2, hl_i, r["homology_sequence"].upper()))

    print(
        f"Loaded {len(records):,} HMF DEV exact amplicon junctions "
        f"({n_files_dev} files, skipped {n_files_skip} non-DEV, {n_imprecise:,} imprecise)"
    )

    # Stream hg19 once to cache +-W_HALF bp windows for all intrachromosomal AND interchromosomal breakends
    win_map: dict[tuple[str, int], str] = {}
    for chrom, seq in iter_fasta_chroms(HG19_FA, allowed_chroms=set(needed_loci.keys())):
        seq_len = len(seq)
        for cut in needed_loci[chrom]:
            if W_HALF <= cut <= seq_len - W_HALF:
                win_map[(chrom, cut)] = seq[cut - W_HALF : cut + W_HALF]

    by_orient_intra: dict[str, Counter[str]] = defaultdict(Counter)
    by_orient_inter: dict[str, Counter[str]] = defaultdict(Counter)
    ins_checks: Counter[str] = Counter()

    for ori, c1, p1, f1, c2, p2, f2, hl, hs in records:
        is_intra = c1 == c2
        bucket = by_orient_intra[ori] if is_intra else by_orient_inter[ori]
        cut1, s1, cut2, s2 = amplicon_to_cut0(p1, f1, p2, f2, hl)
        c1_sh, s1_sh, c2_sh, s2_sh = amplicon_to_canonical_cuts(p1, f1, p2, f2, hl)

        w1_ns = win_map.get((c1, cut1))
        w2_ns = win_map.get((c2, cut2))
        if w1_ns is None or w2_ns is None:
            continue
        bucket["checked"] += 1
        if hl < 0:
            ins_checks["total_ins"] += 1
            ins_checks["intra_ins" if is_intra else "inter_ins"] += 1
            if len(hs) == -hl and all(b in "ACGTN" for b in hs):
                ins_checks["len_eq_abs_hl"] += 1
            continue
        if hl == 0:
            bucket["blunt_reported"] += 1
            brk = extract_breakend_arms(w1_ns, W_HALF, s1, w2_ns, W_HALF, s2, window=80)
            if score_canonical_mh(brk, 60).m_exact == 0:
                bucket["blunt_exact_0"] += 1
        else:
            bucket["mh_reported"] += 1
            brk_ns = extract_breakend_arms(w1_ns, W_HALF, s1, w2_ns, W_HALF, s2, window=80)
            m_ns = score_canonical_mh(brk_ns, 60).m_exact
            w1_sh = win_map.get((c1, c1_sh))
            w2_sh = win_map.get((c2, c2_sh))
            m_sh = -1
            if w1_sh is not None and w2_sh is not None:
                brk_sh = extract_breakend_arms(w1_sh, W_HALF, s1_sh, w2_sh, W_HALF, s2_sh, window=80)
                m_sh = score_canonical_mh(brk_sh, 60).m_exact
                if hl >= 4 and len(hs) == hl and hs != revcomp(hs) and m_sh >= hl:
                    hs_can = amplicon_ins_to_canonical(hs, c1, c2, ori)
                    sub_jxn = brk_sh.deleted_L[:hl]
                    bucket["mh_strand_checked"] += 1
                    if hs_can == sub_jxn:
                        bucket["mh_strand_canonical_exact"] += 1
                    elif revcomp(hs_can) == sub_jxn:
                        bucket["mh_strand_rc_exact"] += 1
            if m_ns == hl:
                bucket["mh_exact_noshift"] += 1
            if m_ns >= hl:
                bucket["mh_ge_noshift"] += 1
            if m_sh == hl:
                bucket["mh_exact_shift_hl"] += 1
            if m_sh >= hl:
                bucket["mh_ge_shift_hl"] += 1

    # Hard assertions on BOTH intrachromosomal AND interchromosomal junctions across all 4 orientations
    for label, table in (("intrachromosomal", by_orient_intra), ("interchromosomal", by_orient_inter)):
        for ori in ("++", "+-", "-+", "--"):
            st = table[ori]
            assert st["blunt_reported"] > 0 and (st["blunt_exact_0"] / st["blunt_reported"]) >= 0.99, (
                f"{label} {ori} blunt failed: {st}"
            )
            assert st["mh_reported"] > 0 and (st["mh_ge_shift_hl"] / st["mh_reported"]) >= 0.90, (
                f"{label} {ori} shift_hl MH failed: {st}"
            )
        for ori in ("+-", "-+"):
            st = table[ori]
            assert (
                st["mh_strand_checked"] > 0
                and st["mh_strand_rc_exact"] == 0
                and (st["mh_strand_canonical_exact"] / st["mh_strand_checked"]) >= 0.97
            ), f"{label} {ori} canonical strand mismatch: {st}"
    assert ins_checks["len_eq_abs_hl"] == ins_checks["total_ins"]

    report = {
        "split": "DEV_ONLY",
        "dev_amplicon_files": n_files_dev,
        "non_dev_files_skipped": n_files_skip,
        "imprecise_skipped": n_imprecise,
        "intrachrom_checked": sum(v["checked"] for v in by_orient_intra.values()),
        "interchrom_checked": sum(v["checked"] for v in by_orient_inter.values()),
        "total_checked": sum(v["checked"] for v in by_orient_intra.values())
        + sum(v["checked"] for v in by_orient_inter.values()),
        "by_orientation": {k: dict(v) for k, v in sorted(by_orient_intra.items())},
        "by_orientation_interchrom": {k: dict(v) for k, v in sorted(by_orient_inter.items())},
        "ins_checks": dict(ins_checks),
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
