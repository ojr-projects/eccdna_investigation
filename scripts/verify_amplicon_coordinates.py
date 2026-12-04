"""Programmatic coordinate-convention verification for HMF AmpliconRepository SV_summary.tsv (DEV only).

Mandatory safeguard (AGENTS.md §2.5 / SCIENTIFIC_BLUEPRINT.md §4.3):
  - Enforces load_hmf_amplicon_split_guard(("DEV",)) as VERY FIRST statement in parser loop.
  - Verifies exact 0-based inclusive (pos1, pos2) + flanking-coordinate side inference against hg19.fa.gz
    across all 4 orientations ('++', '+-', '-+', '--') and all homology_length regimes (==0, >0, <0).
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


def amplicon_to_cut0(
    pos1: int, flank1: int, pos2: int, flank2: int, hom_len: int
) -> tuple[int, str, int, str]:
    """Unshifted 0-based cut pair (used below only to contrast no-shift vs shift-by-hl)."""
    return amplicon_to_canonical_cuts(pos1, flank1, pos2, flank2, 0)


def main() -> None:
    guard = load_hmf_amplicon_split_guard(("DEV",))

    # Collect DEV exact-assembly SV rows (homology_length != None)
    records = []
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
                records.append(
                    (
                        r["orientation"],
                        c1,
                        int(r["pos1"]),
                        int(r["pos1_flanking_coordinate"]),
                        c2,
                        int(r["pos2"]),
                        int(r["pos2_flanking_coordinate"]),
                        int(hl),
                        r["homology_sequence"].upper(),
                    )
                )

    print(f"Loaded {len(records):,} HMF DEV exact amplicon junctions ({n_files_dev} files, skipped {n_files_skip} non-DEV, {n_imprecise:,} imprecise)")

    # Group intrachromosomal by chrom for low-RAM streaming verification (plus sample interchromosomal via full load? hg19 is 3.1 GB; check intrachromosomal first + load only needed chroms cleanly!)
    # Actually 3.1 GB fits easily, OR stream chromosome-by-chromosome for intrachromosomal (~15k of 23k junctions -> < 300 MB RSS!)
    by_chrom = defaultdict(list)
    n_inter = 0
    for rec in records:
        if rec[1] == rec[4]:
            by_chrom[rec[1]].append(rec)
        else:
            n_inter += 1

    by_orient: dict[str, Counter[str]] = defaultdict(Counter)
    ins_checks: Counter[str] = Counter()

    for chrom, seq in iter_fasta_chroms(HG19_FA, allowed_chroms=set(by_chrom.keys())):
        seq_len = len(seq)
        for ori, c1, p1, f1, c2, p2, f2, hl, hs in by_chrom[chrom]:
            cut1, s1, cut2, s2 = amplicon_to_cut0(p1, f1, p2, f2, hl)
            if not (120 <= cut1 <= seq_len - 120 and 120 <= cut2 <= seq_len - 120):
                continue
            by_orient[ori]["checked"] += 1
            if hl < 0:
                ins_checks["total_ins"] += 1
                if len(hs) == -hl and all(b in "ACGTN" for b in hs):
                    ins_checks["len_eq_abs_hl"] += 1
                continue
            if hl == 0:
                by_orient[ori]["blunt_reported"] += 1
                brk = extract_breakend_arms(seq, cut1, s1, seq, cut2, s2, window=80)
                if score_canonical_mh(brk, 60).m_exact == 0:
                    by_orient[ori]["blunt_exact_0"] += 1
            else:
                by_orient[ori]["mh_reported"] += 1
                # Compare no-shift (non-overlapping cuts) vs shift-by-hl (overlapping cuts)
                brk_noshift = extract_breakend_arms(seq, cut1, s1, seq, cut2, s2, window=80)
                m_ns = score_canonical_mh(brk_noshift, 60).m_exact
                c1_sh, s1_sh, c2_sh, s2_sh = amplicon_to_canonical_cuts(p1, f1, p2, f2, hl)
                m_sh = -1
                if 100 <= c1_sh <= seq_len - 100 and 100 <= c2_sh <= seq_len - 100:
                    brk_sh = extract_breakend_arms(seq, c1_sh, s1_sh, seq, c2_sh, s2_sh, window=80)
                    m_sh = score_canonical_mh(brk_sh, 60).m_exact
                    # Verify homology_sequence canonical strand orientation on exact non-palindromic MH >= 4
                    if hl >= 4 and len(hs) == hl and hs != revcomp(hs) and m_sh >= hl:
                        hs_can = amplicon_ins_to_canonical(hs, c1, c2, ori)
                        sub_jxn = brk_sh.deleted_L[:hl]
                        by_orient[ori]["mh_strand_checked"] += 1
                        if hs_can == sub_jxn:
                            by_orient[ori]["mh_strand_canonical_exact"] += 1
                        elif revcomp(hs_can) == sub_jxn:
                            by_orient[ori]["mh_strand_rc_exact"] += 1
                if m_ns == hl:
                    by_orient[ori]["mh_exact_noshift"] += 1
                if m_ns >= hl:
                    by_orient[ori]["mh_ge_noshift"] += 1
                if m_sh == hl:
                    by_orient[ori]["mh_exact_shift_hl"] += 1
                if m_sh >= hl:
                    by_orient[ori]["mh_ge_shift_hl"] += 1

    # Hard assertions on blunt exactness >= 99% across all 4 orientations and 100% canonical strand on +- / -+
    for ori in ("++", "+-", "-+", "--"):
        st = by_orient[ori]
        assert st["blunt_reported"] > 0 and (st["blunt_exact_0"] / st["blunt_reported"]) >= 0.99, f"{ori} blunt failed: {st}"
    for ori in ("+-", "-+"):
        st = by_orient[ori]
        assert (
            st["mh_strand_checked"] > 0
            and st["mh_strand_rc_exact"] == 0
            and (st["mh_strand_canonical_exact"] / st["mh_strand_checked"]) >= 0.98
        ), f"{ori} canonical strand mismatch: {st}"
    assert ins_checks["len_eq_abs_hl"] == ins_checks["total_ins"]

    report = {
        "split": "DEV_ONLY",
        "dev_amplicon_files": n_files_dev,
        "non_dev_files_skipped": n_files_skip,
        "imprecise_skipped": n_imprecise,
        "intrachrom_checked": sum(v["checked"] for v in by_orient.values()),
        "interchrom_not_in_stream": n_inter,
        "by_orientation": {k: dict(v) for k, v in sorted(by_orient.items())},
        "ins_checks": dict(ins_checks),
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
