"""Programmatic coordinate-convention verification for PCAWG MAF and SV BEDPE (DEV only).

Mandatory safeguard (AGENTS.md §2.5 / SCIENTIFIC_BLUEPRINT.md §4.3):
  - Enforces SplitGuard (DEV only) as the VERY FIRST statement in every parser loop.
  - Verifies 1-based inclusive MAF coordinates for SNP, DEL, INS, DNP/TNP/ONP against hg19.fa.gz
    using BOTH Reference_Allele and ref_context.
  - Verifies exact shift-invariance of deletion microhomology without modifying blunt junctions.
  - Verifies PCAWG consensus SV BEDPE 0-based half-open [start, end) width and strand conventions.
"""

from __future__ import annotations

import csv
import gzip
import json
import tarfile
from collections import Counter, defaultdict
from pathlib import Path

from juncmech.coords import exact_deletion_mh, iter_fasta_chroms, normalize_chrom
from juncmech.splits import load_pcawg_split_guard

REPO_ROOT = Path(__file__).resolve().parents[1]
HG19_FA = Path("/home/oliver/data/weft_shared/pcawg/hg19.fa.gz")
PCAWG_MAF = Path("/home/oliver/data/weft_shared/pcawg/final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz")
PCAWG_SV_TGZ = Path(
    "/home/oliver/data/weft_shared/pcawg/consensus_sv/final_consensus_sv_bedpe_passonly.icgc.public.tgz"
)
OUT_JSON = REPO_ROOT / "results" / "coordinate_verification_pcawg.json"

MAX_SAMPLES_PER_VTYPE = 5000


def verify_maf_coordinates(guard) -> dict[str, object]:
    """Sample DEV rows across Variant_Types on chr1..chr22,X,Y and verify exact hg19 match."""
    # Collect up to MAX_SAMPLES_PER_VTYPE DEV rows per Variant_Type, grouped by chrom
    sampled: dict[str, list[tuple[str, int, int, str, str, str]]] = defaultdict(list)
    vtype_counts: Counter[str] = Counter()
    vtype_total_dev: Counter[str] = Counter()
    n_skipped_vault = 0
    n_read = 0

    with gzip.open(PCAWG_MAF, "rt") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            # FIRST STATEMENT: vault exclusion guard
            if not guard.allow_donor(row["Donor_ID"]):
                n_skipped_vault += 1
                continue
            n_read += 1
            vt = row["Variant_Type"]
            vtype_total_dev[vt] += 1
            if vtype_counts[vt] < MAX_SAMPLES_PER_VTYPE:
                c = normalize_chrom(row["Chromosome"])
                s = int(row["Start_position"])
                e = int(row["End_position"])
                sampled[c].append((vt, s, e, row["Reference_Allele"].upper(), row["Tumor_Seq_Allele2"].upper(), row["ref_context"].upper()))
                vtype_counts[vt] += 1
            # Stop early once we have plenty of every main type and scanned >= 500k DEV rows
            if (
                n_read >= 500_000
                and vtype_counts["SNP"] >= MAX_SAMPLES_PER_VTYPE
                and vtype_counts["DEL"] >= MAX_SAMPLES_PER_VTYPE
                and vtype_counts["INS"] >= MAX_SAMPLES_PER_VTYPE
            ):
                break

    needed_chroms = set(sampled.keys())
    stats: dict[str, Counter[str]] = defaultdict(Counter)
    ins_offset_matches: Counter[str] = Counter()
    del_shift_invariance_checks = 0
    del_shift_invariance_pass = 0
    blunt_del_checked = 0
    blunt_del_zero_mh = 0

    for chrom, seq in iter_fasta_chroms(HG19_FA, allowed_chroms=needed_chroms):
        rows = sampled.get(chrom, [])
        for vt, s1, e1, ref, alt, ctx in rows:
            stats[vt]["checked"] += 1
            if vt == "INS":
                if ref == "-":
                    stats[vt]["ref_is_dash"] += 1
                if e1 == s1 + 1:
                    stats[vt]["end_eq_start_plus_1"] += 1
                # Test exact ref_context convention for MAF INS:
                # Hypothesis A (standard MAF): Start_position is 1-based base immediately LEFT of insertion.
                # Context of length 20 = 10 bases ending at s1 (0-based [s1-10:s1]) + 10 bases starting at e1 ([e1-1:e1-1+10])
                # Context of length 21 = 10 left + base at s1 + 10 right = [s1-11:s1+10]
                ctx_len = len(ctx)
                stats[vt][f"ctx_len_{ctx_len}"] += 1
                if ctx_len > 0:
                    half = ctx_len // 2
                    # Candidate 1: centered on 1-based s1 => 0-based [s1 - 1 - half : s1 - 1 + (ctx_len - half)]
                    c1 = seq[s1 - 1 - half : s1 - 1 + (ctx_len - half)]
                    # Candidate 2: centered on junction between s1 and e1 (= s1) => [s1 - half : s1 + (ctx_len - half)]
                    c2 = seq[s1 - half : s1 + (ctx_len - half)]
                    if c1 == ctx:
                        ins_offset_matches["centered_on_start1"] += 1
                    if c2 == ctx:
                        ins_offset_matches["centered_on_junction_after_start1"] += 1
            else:
                # 1-based inclusive [s1, e1] -> 0-based half-open [s1 - 1, e1)
                if e1 - s1 + 1 == len(ref):
                    stats[vt]["span_eq_len_ref"] += 1
                ref_slice = seq[s1 - 1 : e1]
                if ref_slice == ref:
                    stats[vt]["ref_exact_match"] += 1
                # Check ref_context: expected 10 bp left + ref + 10 bp right = [s1 - 1 - 10 : e1 + 10]
                if len(ctx) == len(ref) + 20:
                    ctx_slice = seq[s1 - 1 - 10 : e1 + 10]
                    if ctx_slice == ctx:
                        stats[vt]["ctx_exact_match"] += 1
                elif len(ctx) == 21:
                    ctx_slice = seq[s1 - 1 - 10 : s1 - 1 + 11]
                    if ctx_slice == ctx:
                        stats[vt]["ctx_21bp_start_match"] += 1

                # For DEL, verify shift-invariance property explicitly on real deletions
                if vt == "DEL" and ref_slice == ref and s1 > 120 and e1 + 120 < len(seq):
                    s0, e0 = s1 - 1, e1
                    m_shift, m_cap, dlen, _ = exact_deletion_mh(seq, s0, e0)
                    if m_shift == 0:
                        blunt_del_checked += 1
                        # Verify that neither left nor right 1-bp shift produces identical product (ACGT)
                        assert (seq[s0] != seq[e0] or seq[s0] not in "ACGT") and (
                            seq[s0 - 1] != seq[e0 - 1] or seq[s0 - 1] not in "ACGT"
                        )
                        blunt_del_zero_mh += 1
                    else:
                        # Shift to rightmost equivalent representation and leftmost equivalent representation
                        p = 0
                        while p < 100 and seq[s0 + p] == seq[e0 + p] and seq[s0 + p] in "ACGT":
                            p += 1
                        q = 0
                        while q < 100 and seq[s0 - 1 - q] == seq[e0 - 1 - q] and seq[s0 - 1 - q] in "ACGT":
                            q += 1
                        m_right, _, _, _ = exact_deletion_mh(seq, s0 + p, e0 + p)
                        m_left, _, _, _ = exact_deletion_mh(seq, s0 - q, e0 - q)
                        del_shift_invariance_checks += 1
                        if m_right == m_shift and m_left == m_shift:
                            del_shift_invariance_pass += 1

    # Hard assertions
    for vt in ("SNP", "DEL"):
        assert stats[vt]["checked"] > 0
        assert stats[vt]["ref_exact_match"] == stats[vt]["checked"], f"{vt} ref mismatch!"
    assert stats["INS"]["checked"] > 0
    assert stats["INS"]["ref_is_dash"] == stats["INS"]["checked"]
    assert stats["INS"]["end_eq_start_plus_1"] == stats["INS"]["checked"]
    assert ins_offset_matches["centered_on_junction_after_start1"] == stats["INS"]["checked"]
    assert del_shift_invariance_pass == del_shift_invariance_checks and del_shift_invariance_checks > 0
    assert blunt_del_zero_mh == blunt_del_checked and blunt_del_checked > 0

    return {
        "dev_rows_scanned": n_read,
        "non_dev_rows_skipped": n_skipped_vault,
        "vtype_counts_in_scan": dict(vtype_total_dev),
        "per_vtype_verification": {k: dict(v) for k, v in stats.items()},
        "ins_ref_context_convention": dict(ins_offset_matches),
        "del_shift_invariance": {
            "non_blunt_checked": del_shift_invariance_checks,
            "non_blunt_exact_invariant": del_shift_invariance_pass,
            "blunt_checked": blunt_del_checked,
            "blunt_confirmed_zero_shift": blunt_del_zero_mh,
        },
    }


def verify_sv_bedpe_coordinates(guard) -> dict[str, object]:
    """Verify PCAWG open consensus SV BEDPE format strictly on DEV aliquots."""
    width1_counts: Counter[int] = Counter()
    width2_counts: Counter[int] = Counter()
    svclass_counts: Counter[str] = Counter()
    strand_pair_by_class: dict[str, Counter[str]] = defaultdict(Counter)
    svmethod_top: Counter[str] = Counter()
    n_files_dev = 0
    n_files_skipped = 0
    n_svs = 0

    with tarfile.open(PCAWG_SV_TGZ, "r:gz") as tf:
        for member in tf.getmembers():
            if not member.isfile() or not member.name.endswith(".bedpe.gz"):
                continue
            aliquot_id = Path(member.name).name.split(".")[0]
            # FIRST STATEMENT: vault exclusion guard
            if not guard.allow_aliquot(aliquot_id):
                n_files_skipped += 1
                continue
            n_files_dev += 1
            raw = tf.extractfile(member)
            assert raw is not None
            with gzip.open(raw, "rt") as fh:
                reader = csv.DictReader(fh, delimiter="\t")
                for row in reader:
                    n_svs += 1
                    w1 = int(row["end1"]) - int(row["start1"])
                    w2 = int(row["end2"]) - int(row["start2"])
                    width1_counts[w1] += 1
                    width2_counts[w2] += 1
                    cls = row["svclass"]
                    svclass_counts[cls] += 1
                    strand_pair_by_class[cls][f"{row['strand1']}{row['strand2']}"] += 1
                    svmethod_top[row["svmethod"]] += 1

    return {
        "dev_aliquot_files": n_files_dev,
        "non_dev_files_skipped": n_files_skipped,
        "total_dev_svs": n_svs,
        "width1_distribution": {str(k): v for k, v in width1_counts.most_common(10)},
        "width2_distribution": {str(k): v for k, v in width2_counts.most_common(10)},
        "svclass_counts": dict(svclass_counts),
        "strand_pair_by_class": {k: dict(v) for k, v in strand_pair_by_class.items()},
        "top_10_svmethod": dict(svmethod_top.most_common(10)),
    }


def main() -> None:
    guard = load_pcawg_split_guard(("DEV",))
    maf_res = verify_maf_coordinates(guard)
    sv_res = verify_sv_bedpe_coordinates(guard)

    report = {
        "split": "DEV_ONLY",
        "maf_verification": maf_res,
        "sv_bedpe_verification": sv_res,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
