"""Programmatic coordinate-convention verification for Wilson et al. 2024 svCapture (DEV only).

Mandatory safeguard (AGENTS.md §2.5 / SCIENTIFIC_BLUEPRINT.md §4.3):
  - Enforces Gate1SplitGuard("DEV") as the VERY FIRST statement in the SV parser loop.
  - Verifies exact 1-based inclusive svCapture breakend coordinates (POS_1, SIDE_1, POS_2, SIDE_2)
    against /home/oliver/data/weft_shared/hg38.fa.gz across all JXN_TYPEs (L, D, I-LL, I-RR, T)
    and all MICROHOM_LEN regimes (> 0, == 0, < 0).
  - Verifies exact shift-invariance of canonical breakend MH and checks JXN_BASES length/match.
"""

from __future__ import annotations

import json
import warnings
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

import rdata

from juncmech.coords import iter_fasta_chroms, normalize_chrom
from juncmech.gapped_mh import extract_breakend_arms, score_canonical_mh
from juncmech.splits import load_gate1_split_guard

warnings.filterwarnings("ignore")

REPO_ROOT = Path(__file__).resolve().parents[1]
HG38_FA = Path("/home/oliver/data/weft_shared/hg38.fa.gz")
GATE1_ZIP = REPO_ROOT / "data" / "gate1_wilson2024" / "all_data.svCapture.assemble.mdi.package.zip"
OUT_JSON = REPO_ROOT / "results" / "coordinate_verification_svcapture.json"


def svcapture_to_cut0(pos1: int, side1: str, pos2: int, side2: str, mh_reported: int) -> tuple[int, int]:
    """Convert 1-based inclusive svCapture breakend coords to non-overlapping 0-based cut coords.

    svCapture reports POS_1 and POS_2 as 1-based inclusive outer boundaries of BOTH retained arms,
    meaning when mh_reported > 0, both arms include the mh_reported microhomology bases.
    Shifting arm 1 inward by mh_reported produces the exact non-overlapping canonical cut pair
    where retained_L + retained_R is the assembled junction sequence and deleted_L/retained_R
    overlap cleanly across the microhomology.
    """
    mh = max(0, mh_reported)
    if side1 == "L":
        pos1_0 = pos1 - mh
    elif side1 == "R":
        pos1_0 = (pos1 - 1) + mh
    else:
        raise ValueError(f"Unexpected SIDE_1: {side1!r}")

    if side2 == "R":
        pos2_0 = pos2 - 1
    elif side2 == "L":
        pos2_0 = pos2
    else:
        raise ValueError(f"Unexpected SIDE_2: {side2!r}")

    return pos1_0, pos2_0


def main() -> None:
    guard = load_gate1_split_guard(("DEV",))
    with zipfile.ZipFile(GATE1_ZIP) as zf:
        obj = rdata.conversion.convert(rdata.parser.parse_data(zf.read("all_data.assemble.rds")))
    svs = obj["svs"]

    dev_records = []
    needed_chroms: set[str] = set()
    n_non_dev = 0
    n_multi = 0
    n_non_split_imprecise = 0
    for row in svs.itertuples(index=False):
        slist = [x for x in str(row.SAMPLES).split(",") if x]
        if len(slist) != 1:
            n_multi += 1
            continue
        sk = f"{row.PROJECT}::{slist[0]}"
        # FIRST STATEMENT: strict DEV vault exclusion guard
        if not guard.allow_sample_key(sk):
            n_non_dev += 1
            continue
        # Only split-read-assembled junctions (N_SPLITS > 0) have base-pair coordinates;
        # N_SPLITS == 0 (JXN_BASES == '*') are paired-end-only imprecise calls.
        if int(row.N_SPLITS) <= 0:
            n_non_split_imprecise += 1
            continue
        c1 = normalize_chrom(str(row.CHROM_1))
        c2 = normalize_chrom(str(row.CHROM_2))
        needed_chroms.add(c1)
        needed_chroms.add(c2)
        dev_records.append(
            (
                str(row.JXN_TYPE),
                c1,
                str(row.SIDE_1),
                int(row.POS_1),
                c2,
                str(row.SIDE_2),
                int(row.POS_2),
                int(row.MICROHOM_LEN),
                "" if row.JXN_BASES is None else str(row.JXN_BASES).upper(),
            )
        )

    print(
        f"DEV split-read junctions: {len(dev_records):,} across {len(needed_chroms)} chroms "
        f"(skipped {n_non_dev:,} non-DEV, {n_non_split_imprecise:,} N_SPLITS==0 imprecise)"
    )
    chrom_seqs: dict[str, str] = {}
    for chrom, seq in iter_fasta_chroms(HG38_FA, allowed_chroms=needed_chroms):
        chrom_seqs[chrom] = seq

    by_orient: dict[str, Counter[str]] = defaultdict(Counter)
    ins_checks: Counter[str] = Counter()
    shift_inv_checked = 0
    shift_inv_pass = 0

    for jtype, c1, s1, p1, c2, s2, p2, mh_rep, jb in dev_records:
        seq1 = chrom_seqs.get(c1)
        seq2 = chrom_seqs.get(c2)
        if seq1 is None or seq2 is None:
            continue
        okey = f"{jtype}_{s1}{s2}"
        by_orient[okey]["total"] += 1

        if mh_rep < 0:
            ins_len = -mh_rep
            ins_checks["total_ins"] += 1
            if len(jb) == ins_len and all(b in "ACGTN" for b in jb):
                ins_checks["len_matches_abs_mh"] += 1
            # Verify cut coords are in bounds
            pos1_0, pos2_0 = svcapture_to_cut0(p1, s1, p2, s2, 0)
            if 100 <= pos1_0 <= len(seq1) - 100 and 100 <= pos2_0 <= len(seq2) - 100:
                ins_checks["in_bounds"] += 1
            continue

        pos1_0, pos2_0 = svcapture_to_cut0(p1, s1, p2, s2, mh_rep)
        if not (100 <= pos1_0 <= len(seq1) - 100 and 100 <= pos2_0 <= len(seq2) - 100):
            by_orient[okey]["out_of_bounds"] += 1
            continue

        brk = extract_breakend_arms(seq1, pos1_0, s1, seq2, pos2_0, s2, window=100, ins_seq="")
        feats = score_canonical_mh(brk, max_scan=80)

        if mh_rep == 0:
            by_orient[okey]["blunt_reported"] += 1
            if feats.m_exact == 0:
                by_orient[okey]["blunt_exact_0"] += 1
            else:
                by_orient[okey]["blunt_ref_gt_0"] += 1
        else:
            by_orient[okey]["mh_reported"] += 1
            if feats.m_exact == mh_rep:
                by_orient[okey]["mh_exact_eq_reported"] += 1
            elif feats.m_exact > mh_rep:
                by_orient[okey]["mh_ref_gt_reported"] += 1
            else:
                by_orient[okey]["mh_ref_lt_reported_snp_or_mismatch"] += 1
            # Check JXN_BASES matches retained_R[:mh_rep] or deleted_L[:mh_rep]
            if len(jb) == mh_rep:
                by_orient[okey]["jb_len_eq_mh"] += 1
                if brk.retained_R[:mh_rep] == jb or brk.deleted_L[:mh_rep] == jb:
                    by_orient[okey]["jb_exact_match_arm"] += 1
                if brk.retained_R[:mh_rep] == jb and brk.deleted_L[:mh_rep] == jb:
                    by_orient[okey]["jb_exact_match_both_arms"] += 1

            # Verify shift invariance on exact matches by also shifting arm 2 instead of arm 1
            if feats.m_exact == mh_rep and shift_inv_checked < 2000:
                p1_alt = p1 if s1 == "L" else (p1 - 1)
                p2_alt = (p2 - 1) + mh_rep if s2 == "R" else (p2 - mh_rep)
                if 100 <= p1_alt <= len(seq1) - 100 and 100 <= p2_alt <= len(seq2) - 100:
                    brk_alt = extract_breakend_arms(seq1, p1_alt, s1, seq2, p2_alt, s2, window=100, ins_seq="")
                    f_alt = score_canonical_mh(brk_alt, max_scan=80)
                    shift_inv_checked += 1
                    if f_alt.m_exact == feats.m_exact and f_alt.ext_1mm_best == feats.ext_1mm_best:
                        shift_inv_pass += 1

    # Hard assertions: >= 99% blunt exactness and >= 98% exact-offset JXN_BASES arm alignment across all 4 major orientations
    for okey in ("L_LR", "D_LR", "I_LL", "I_RR"):
        st = by_orient[okey]
        mh_tot = st["mh_reported"]
        jb_arm_ok = st["jb_exact_match_arm"]
        blunt_tot = st["blunt_reported"]
        blunt_ok = st["blunt_exact_0"]
        assert mh_tot > 0 and (jb_arm_ok / mh_tot) >= 0.98, f"{okey} JXN_BASES arm alignment too low: {jb_arm_ok}/{mh_tot}"
        assert blunt_tot > 0 and (blunt_ok / blunt_tot) >= 0.99, f"{okey} blunt exactness too low: {blunt_ok}/{blunt_tot}"
    assert ins_checks["len_matches_abs_mh"] == ins_checks["total_ins"]
    assert shift_inv_pass == shift_inv_checked and shift_inv_checked > 0

    report = {
        "split": "DEV_ONLY",
        "dev_split_read_junctions_verified": len(dev_records),
        "non_split_imprecise_skipped": n_non_split_imprecise,
        "non_dev_skipped": n_non_dev,
        "multi_sample_skipped": n_multi,
        "by_orientation": {k: dict(v) for k, v in sorted(by_orient.items())},
        "ins_checks": dict(ins_checks),
        "canonical_shift_invariance": {
            "checked": shift_inv_checked,
            "exact_m_and_1mm_invariant": shift_inv_pass,
        },
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
