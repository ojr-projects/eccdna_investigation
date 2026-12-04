"""Unit tests for core juncmech invariants (splits, shift-invariant MH, TINS, tracks)."""

from __future__ import annotations

import unittest

import numpy as np

from juncmech.coords import (
    amplicon_ins_to_canonical,
    amplicon_to_canonical_cuts,
    exact_deletion_mh,
    flank_kmer_diversity,
    kmer_diversity,
    kmer_entropy,
    revcomp,
)
from juncmech.gapped_mh import CanonicalBreakend, extract_breakend_arms, score_canonical_mh
from juncmech.mixture import (
    IDX_CNHEJ,
    IDX_MMBIR,
    IDX_SSA,
    IDX_TMEJ,
    JunctionEvidence,
    _LOG_PL_HAS_INS,
    _LOG_PM_NO_INS,
    compute_delta_tmej,
    fit_sample_mixture,
    junction_log_emissions,
)
from juncmech.splits import (
    load_gate1_split_guard,
    load_hmf_amplicon_split_guard,
    load_pcawg_split_guard,
)
from juncmech.stats import (
    bh_fdr,
    paired_bootstrap_delta_auroc,
    patient_cluster_bootstrap_pi,
    patient_clustered_pathway_contrast,
    wilson_ci,
)
from juncmech.tins import scan_breakend_tins, scan_exact_tins
from juncmech.tins_1mm import scan_breakend_tins_1mm
from juncmech.tracks import IntervalIndex, _merge_intervals, lookup_rmsk_families


class TestSplitGuard(unittest.TestCase):
    def test_dev_guard_and_vault_seal(self) -> None:
        g = load_pcawg_split_guard(("DEV",))
        g_val = load_pcawg_split_guard(("VAL_DEV",))
        g_vf = load_pcawg_split_guard(("VAULT_FINAL",))
        self.assertGreater(len(g.allowed_donors), 1000)
        self.assertGreater(len(g_val.allowed_donors), 400)
        self.assertGreater(len(g_vf.allowed_donors), 400)
        self.assertEqual(len(g.allowed_donors & g_val.allowed_donors), 0)
        self.assertEqual(len(g.allowed_donors & g_vf.allowed_donors), 0)
        self.assertEqual(len(g_val.allowed_donors & g_vf.allowed_donors), 0)
        # Ensure no VAL_DEV or VAULT_FINAL donor is allowed
        for did, sp in g.donor_to_split.items():
            if sp != "DEV":
                self.assertFalse(g.allow_donor(did))


class TestExactDeletionMH(unittest.TestCase):
    def test_blunt_deletion(self) -> None:
        seq = "AAAAA" + "CGTACGT" + "TTTTT"
        # Delete CGTACGT at [5, 12): left is A, right is T -> blunt
        m_shift, m_cap, dlen, is_rep = exact_deletion_mh(seq, 5, 12)
        self.assertEqual((m_shift, m_cap, dlen, is_rep), (0, 0, 7, False))

    def test_shift_invariance(self) -> None:
        # Reference with 4-bp MH "TAGC" around a 10-bp deletion
        # Leftmost equivalent: delete "TAGCGGGGAA" at [6, 16), right flank starts with "TAGCTTTT"
        seq = "ACACAC" + "TAGCGGGGAA" + "TAGCTTTT"
        m0 = exact_deletion_mh(seq, 6, 16)
        self.assertEqual(m0, (4, 4, 10, False))
        # All 5 equivalent shifted representations (shift 0..4) must yield identical result
        prod0 = seq[:6] + seq[16:]
        for shift in range(5):
            self.assertEqual(seq[: 6 + shift] + seq[16 + shift :], prod0)
            self.assertEqual(exact_deletion_mh(seq, 6 + shift, 16 + shift), m0)

    def test_tandem_repeat_contraction(self) -> None:
        seq = "GGGG" + "AT" * 5 + "CCCC"
        # Delete one "AT" unit at [4, 6)
        m_shift, m_cap, dlen, is_rep = exact_deletion_mh(seq, 4, 6)
        self.assertEqual(dlen, 2)
        self.assertEqual(m_cap, 2)
        self.assertGreaterEqual(m_shift, 2)
        self.assertTrue(is_rep)

    def test_long_deletion_and_scan_cap_shift_invariance(self) -> None:
        # 1. del_len > max_scan: 120-bp tandem repeat contraction with max_scan=50
        unit = ("ACGT" * 30)  # 120 bp
        seq = "GGGG" + unit + unit + "TTTT"
        m_left = exact_deletion_mh(seq, 4, 124, max_scan=50)
        m_mid = exact_deletion_mh(seq, 64, 184, max_scan=50)
        m_right = exact_deletion_mh(seq, 124, 244, max_scan=50)
        self.assertEqual(m_left, (120, 120, 120, True))
        self.assertEqual(m_mid, m_left)
        self.assertEqual(m_right, m_left)

        # 2. P + Q > max_scan (short deletion in a 150-bp homopolymer) must remain shift-invariant
        poly = "G" + ("A" * 150) + "T"
        m_a = exact_deletion_mh(poly, 1, 6, max_scan=50)
        m_b = exact_deletion_mh(poly, 75, 80, max_scan=50)
        m_c = exact_deletion_mh(poly, 146, 151, max_scan=50)
        self.assertEqual(m_a, (50, 5, 5, True))
        self.assertEqual(m_b, m_a)
        self.assertEqual(m_c, m_a)

    def test_ambiguous_N_and_chrom_boundaries(self) -> None:
        # 'N' bases must never count as exact microhomology
        seq_n = "NNNNN" + "ACGT" + "NNNNN"
        self.assertEqual(exact_deletion_mh(seq_n, 5, 9), (0, 0, 4, False))
        # Chrom start and chrom end deletions
        seq_b = "ACGT" + "ACGT" + "CCCC"
        self.assertEqual(exact_deletion_mh(seq_b, 0, 4), (4, 4, 4, True))
        self.assertEqual(exact_deletion_mh(seq_b, 8, 12), (0, 0, 4, False))

    def test_flank_kmer_diversity_no_cross_boundary(self) -> None:
        # Left flank = 50 A's (1 unique 3-mer / 48), right flank = 50 T's (1 unique 3-mer / 48).
        # Concatenating L+R would create 2 artificial junction 3-mers (AAT, ATT) -> 4/98 != 1/48.
        left = "A" * 50
        right = "T" * 50
        self.assertAlmostEqual(flank_kmer_diversity(left, right, k=3), 1.0 / 48.0, places=12)
        self.assertAlmostEqual(flank_kmer_diversity("N" * 50, right, k=3), 1.0 / 48.0, places=12)
        self.assertEqual(flank_kmer_diversity("N" * 50, "N" * 50, k=3), 0.0)


class TestExactTINS(unittest.TestCase):
    def test_tandem_vs_direct_vs_snapback(self) -> None:
        # Build 300 bp non-repetitive deterministic sequence (avoid accidental repeats)
        rng = np.random.default_rng(42)
        bases = np.array(list("ACGT"))
        seq_list = list("".join(rng.choice(bases, size=300)))
        ins = "ACGTAGTC"  # 8 bp

        # 1. Pure tandem duplication immediately left of break_pos0=150
        s1 = seq_list.copy()
        s1[142:150] = list(ins)
        m1 = scan_exact_tins("".join(s1), 150, ins, window=100)
        self.assertTrue(m1.is_tandem_dup)
        self.assertFalse(m1.has_direct_non_tandem)
        self.assertFalse(m1.has_snapback_inv)
        self.assertFalse(m1.is_palindrome)

        # 2. Direct non-tandem local template at offset +30
        s2 = seq_list.copy()
        s2[180:188] = list(ins)
        m2 = scan_exact_tins("".join(s2), 150, ins, window=100)
        self.assertFalse(m2.is_tandem_dup)
        self.assertTrue(m2.has_direct_non_tandem)
        self.assertEqual(m2.direct_offset, 30)
        self.assertFalse(m2.has_snapback_inv)

        # 3. Snap-back / inverted template at offset -25
        s3 = seq_list.copy()
        rc = revcomp(ins)
        s3[125:133] = list(rc)
        m3 = scan_exact_tins("".join(s3), 150, ins, window=100)
        self.assertFalse(m3.is_tandem_dup)
        self.assertFalse(m3.has_direct_non_tandem)
        self.assertTrue(m3.has_snapback_inv)
        self.assertEqual(m3.snapback_offset, -25)

        # 4. Outside +-100 bp window (at +110 -> pos 260)
        s4 = seq_list.copy()
        s4[260:268] = list(ins)
        m4 = scan_exact_tins("".join(s4), 150, ins, window=100)
        self.assertFalse(m4.is_tandem_dup)
        self.assertFalse(m4.has_direct_non_tandem)
        self.assertFalse(m4.has_snapback_inv)

        # 5. Immediate adjacent non-palindromic hairpin snap-back (genuine PolQ fold-back, NOT tandem dup)
        s5 = seq_list.copy()
        s5[142:150] = list(rc)
        m5 = scan_exact_tins("".join(s5), 150, ins, window=100)
        self.assertFalse(m5.is_tandem_dup)
        self.assertTrue(m5.has_snapback_inv)
        self.assertEqual(m5.snapback_offset, -8)

    def test_palindromic_ins_and_validation(self) -> None:
        # Build deterministic background without GAATTC
        base_seq = "C" * 300
        pal = "GAATTC"  # true DNA palindrome: revcomp("GAATTC") == "GAATTC"

        # Palindromic tandem duplication immediately left of break must NOT trigger snap-back or non-tandem TINS
        s_tand = list(base_seq)
        s_tand[144:150] = list(pal)
        m_tand = scan_exact_tins("".join(s_tand), 150, pal, window=100)
        self.assertTrue(m_tand.is_palindrome)
        self.assertTrue(m_tand.is_tandem_dup)
        self.assertFalse(m_tand.has_direct_non_tandem)
        self.assertFalse(m_tand.has_snapback_inv)
        self.assertFalse(m_tand.is_non_tandem_tins)

        # Palindromic non-tandem template at +30 counts as direct/non-tandem TINS, NOT unambiguous snap-back
        s_nt = list(base_seq)
        s_nt[180:186] = list(pal)
        m_nt = scan_exact_tins("".join(s_nt), 150, pal, window=100)
        self.assertTrue(m_nt.is_palindrome)
        self.assertFalse(m_nt.is_tandem_dup)
        self.assertTrue(m_nt.has_direct_non_tandem)
        self.assertEqual(m_nt.direct_offset, 30)
        self.assertFalse(m_nt.has_snapback_inv)
        self.assertTrue(m_nt.is_non_tandem_tins)

        with self.assertRaises(ValueError):
            scan_exact_tins(base_seq, 150, "", window=100)
        with self.assertRaises(ValueError):
            scan_exact_tins(base_seq, -1, pal, window=100)


class TestIntervalIndex(unittest.TestCase):
    def test_contains_and_overlaps(self) -> None:
        # Include a degenerate 0-length interval (40, 40) to ensure _merge_intervals drops it
        idx: IntervalIndex = _merge_intervals({"chr1": [(10, 20), (20, 30), (40, 40), (50, 60)]})
        # [10, 20) and [20, 30) merged to [10, 30)
        self.assertTrue(idx.contains_interval("chr1", 10, 30))
        self.assertTrue(idx.contains_interval("1", 15, 25))
        self.assertFalse(idx.contains_interval("chr1", 9, 30))
        self.assertFalse(idx.contains_interval("chr1", 10, 31))
        self.assertTrue(idx.overlaps_interval("chr1", 29, 40))
        self.assertFalse(idx.overlaps_interval("chr1", 30, 50))
        self.assertFalse(idx.overlaps_interval("chr1", 35, 45))
        self.assertTrue(idx.overlaps_interval("chr1", 30, 51))
        # Query completely enclosing multiple intervals
        self.assertTrue(idx.overlaps_interval("chr1", 5, 70))
        self.assertFalse(idx.contains_interval("chr1", 5, 70))
        # Empty and inverted queries must always return False
        for s, e in [(15, 15), (30, 30), (18, 15), (50, 50)]:
            self.assertFalse(idx.contains_interval("chr1", s, e))
            self.assertFalse(idx.overlaps_interval("chr1", s, e))
        # Vectorized methods must agree identically with scalar methods
        qs = np.array([10, 15, 9, 29, 30, 35, 5, 15, 18], dtype=np.int32)
        qe = np.array([30, 25, 30, 40, 50, 45, 70, 15, 15], dtype=np.int32)
        np.testing.assert_array_equal(
            idx.contains_intervals_vec("chr1", qs, qe),
            [idx.contains_interval("chr1", int(s), int(e)) for s, e in zip(qs, qe)],
        )
        np.testing.assert_array_equal(
            idx.overlaps_intervals_vec("chr1", qs, qe),
            [idx.overlaps_interval("chr1", int(s), int(e)) for s, e in zip(qs, qe)],
        )
        self.assertGreater(kmer_entropy("ACGTACGTACGT", 3), 0.0)
        self.assertGreater(kmer_diversity("ACGTACGTACGT", 3), 0.0)


class TestGate1AndMixture(unittest.TestCase):
    def test_gate1_split_guard_seal(self) -> None:
        g = load_gate1_split_guard(("DEV",))
        g_val = load_gate1_split_guard(("VAL_DEV",))
        g_vf = load_gate1_split_guard(("VAULT_FINAL",))
        self.assertEqual(len(g.allowed_sample_keys), 91)
        self.assertEqual(len(g_val.allowed_sample_keys), 32)
        self.assertEqual(len(g_vf.allowed_sample_keys), 30)
        self.assertEqual(len(g.allowed_sample_keys & g_val.allowed_sample_keys), 0)
        self.assertEqual(len(g.allowed_sample_keys & g_vf.allowed_sample_keys), 0)
        self.assertEqual(len(g_val.allowed_sample_keys & g_vf.allowed_sample_keys), 0)
        for sk, sp in g.sample_key_to_split.items():
            if sp != "DEV":
                self.assertFalse(g.allow_sample_key(sk))

    def test_extract_breakend_arms_all_4_orientations_and_shift_invariance(self) -> None:
        # Build two sequences with an embedded 4-bp exact MH + 1 mismatch + 4-bp interrupted MH
        rng = np.random.default_rng(77)
        bases = np.array(list("ACGT"))
        mh = "GCTA"
        ext = "TGAC"
        # Canonical right-side match: del_L starts with mh + 'A' + ext + 'C'..., ret_R starts with mh + 'T' + ext + 'G'...
        left_arm_a = "".join(rng.choice(bases, size=119)) + "C"
        left_arm_b = "".join(rng.choice(bases, size=119)) + "G"
        right_arm_a = "C" + "".join(rng.choice(bases, size=119))
        right_arm_b = "G" + "".join(rng.choice(bases, size=119))
        seq_a = left_arm_a + mh + "A" + ext + right_arm_a
        seq_b = left_arm_b + mh + "T" + ext + right_arm_b
        cut = 120  # 0-based cut immediately before `mh`

        # Test all 4 side combinations (LR, LL, RR, RL) by reverse-complementing the appropriate sequence
        cases = [
            ("L", "R", seq_a, cut, seq_b, cut, 1, 1),
            ("L", "L", seq_a, cut, revcomp(seq_b), len(seq_b) - cut, 1, -1),
            ("R", "R", revcomp(seq_a), len(seq_a) - cut, seq_b, cut, -1, 1),
            ("R", "L", revcomp(seq_a), len(seq_a) - cut, revcomp(seq_b), len(seq_b) - cut, -1, -1),
        ]
        ref_brk = extract_breakend_arms(seq_a, cut, "L", seq_b, cut, "R", window=80)
        ref_jxn = ref_brk.retained_L + ref_brk.retained_R
        for s1, s2, sq1, p1, sq2, p2, d1, d2 in cases:
            b0 = extract_breakend_arms(sq1, p1, s1, sq2, p2, s2, window=80)
            self.assertEqual(b0.retained_L + b0.retained_R, ref_jxn, f"Junction mismatch for {s1}{s2}")
            f0 = score_canonical_mh(b0, max_scan=50)
            self.assertEqual(f0.m_exact, 4, f"Exact MH mismatch for {s1}{s2}")
            self.assertEqual(f0.ext_1mm_right, 4, f"1mm ext mismatch for {s1}{s2}")
            # Shift across all 5 equivalent cuts (0..4)
            for sh in range(1, 5):
                b_sh = extract_breakend_arms(sq1, p1 + d1 * sh, s1, sq2, p2 + d2 * sh, s2, window=80)
                f_sh = score_canonical_mh(b_sh, max_scan=50)
                self.assertEqual(f_sh.m_exact, f0.m_exact, f"Shift invariance failed for {s1}{s2} shift={sh}")
                self.assertEqual(f_sh.ext_1mm_best, f0.ext_1mm_best, f"1mm shift invariance failed for {s1}{s2}")

    def test_gapped_mh_interrupted_and_dinuc_calibration(self) -> None:
        # Build canonical breakend with 1 bp exact MH ('G'), 1 mismatch ('A' vs 'T'), then 5 bp exact match ('CGTAC')
        ret_L = "C" * 95 + "TTACG"
        del_L = "G" + "A" + "CGTAC" + "T" * 93
        del_R = "A" * 95 + "CCTTA"
        ret_R = "G" + "T" + "CGTAC" + "G" * 93
        brk = CanonicalBreakend(retained_L=ret_L, deleted_L=del_L, deleted_R=del_R, retained_R=ret_R, ins_seq="")
        f = score_canonical_mh(brk, max_scan=50)
        self.assertEqual(f.m_exact, 1)
        self.assertEqual(f.ext_1mm_right, 5)
        self.assertEqual(f.ext_1mm_best, 5)
        self.assertEqual(f.m_interrupted_total, 6)
        self.assertGreater(f.interrupted_llr_gain_dinuc, 1.5)

        # Regression: neg_log10_p_interrupted must be strictly monotonic in m_exact at fixed ext_1mm_best=5
        # (m_exact=0 must NOT bypass chi2(df=4) and score higher than m_exact=1!)
        brk_m0 = CanonicalBreakend(
            retained_L=ret_L, deleted_L="A" + "CGTAC" + "T" * 94, deleted_R=del_R, retained_R="T" + "CGTAC" + "G" * 94
        )
        brk_m1 = CanonicalBreakend(
            retained_L=ret_L, deleted_L="G" + "A" + "CGTAC" + "T" * 93, deleted_R=del_R, retained_R="G" + "T" + "CGTAC" + "G" * 93
        )
        brk_m2 = CanonicalBreakend(
            retained_L=ret_L, deleted_L="GC" + "A" + "CGTAC" + "T" * 92, deleted_R=del_R, retained_R="GC" + "T" + "CGTAC" + "G" * 92
        )
        f0, f1, f2 = score_canonical_mh(brk_m0), score_canonical_mh(brk_m1), score_canonical_mh(brk_m2)
        self.assertEqual((f0.m_exact, f1.m_exact, f2.m_exact), (0, 1, 2))
        self.assertEqual((f0.ext_1mm_best, f1.ext_1mm_best, f2.ext_1mm_best), (5, 5, 5))
        self.assertLess(f0.neg_log10_p_interrupted_uniform, f1.neg_log10_p_interrupted_uniform)
        self.assertLess(f1.neg_log10_p_interrupted_uniform, f2.neg_log10_p_interrupted_uniform)
        self.assertLess(f0.neg_log10_p_interrupted_dinuc, f1.neg_log10_p_interrupted_dinuc)
        self.assertLess(f1.neg_log10_p_interrupted_dinuc, f2.neg_log10_p_interrupted_dinuc)

    def test_breakend_tins_flanking_primer_extension(self) -> None:
        # 4-bp insertion 'GATC' with 2-bp left primer 'TT' and 2-bp right anchor 'CG' matching snap-back on L arm
        # Extended template = 'TTGATCCG' (8 bp), revcomp = 'CGGATCAA'
        rng = np.random.default_rng(123)
        bases = np.array(list("ACGT"))
        ret_L = "".join(rng.choice(bases, size=98)) + "TT"
        del_L = "".join(rng.choice(bases, size=100))
        # Plant revcomp('TTGATCCG') = 'CGGATCAA' inside del_L at offset +20
        del_L = del_L[:20] + revcomp("TTGATCCG") + del_L[28:]
        del_R = "".join(rng.choice(bases, size=100))
        ret_R = "CG" + "".join(rng.choice(bases, size=98))
        brk = CanonicalBreakend(retained_L=ret_L, deleted_L=del_L, deleted_R=del_R, retained_R=ret_R, ins_seq="GATC")
        tf = scan_breakend_tins(brk, window=100)
        self.assertTrue(tf.is_full_ins_match)
        self.assertEqual(tf.best_match_len, 4)
        self.assertGreaterEqual(tf.extended_match_len, 8)
        self.assertEqual(tf.match_strand, "snapback")
        self.assertGreater(tf.neg_log10_p_tins_dinuc, 1.0)

    def test_tins_regression_N_flanks_tandem_substring_and_palindrome_trials(self) -> None:
        # 1. 'N' bases in flanking arms must NEVER extend flanking_mh_len (either direct or snapback)
        brk_n = CanonicalBreakend(
            retained_L="A" * 80 + "N" * 20,
            deleted_L="C" * 10 + "N" * 10 + "ACGT" + "N" * 10 + "C" * 66,
            deleted_R="G" * 100,
            retained_R="N" * 20 + "T" * 80,
            ins_seq="ACGT",
        )
        tf_n = scan_breakend_tins(brk_n, window=100)
        self.assertTrue(tf_n.is_full_ins_match)
        self.assertEqual(tf_n.flanking_mh_len, 0)
        self.assertEqual(tf_n.extended_match_len, 4)

        # 2. Pure 10-bp tandem duplication must NOT leak into Step-2 substring match as a 9-bp TINS
        ins_tand = "ACGTTAGCCA"
        brk_tand = CanonicalBreakend(
            retained_L="G" * 90 + ins_tand,
            deleted_L="T" * 100,
            deleted_R="C" * 100,
            retained_R="A" * 100,
            ins_seq=ins_tand,
        )
        tf_tand = scan_breakend_tins(brk_tand, window=100)
        self.assertTrue(tf_tand.is_tandem_dup)
        self.assertEqual(tf_tand.best_match_len, 0)
        self.assertEqual(tf_tand.neg_log10_p_tins_dinuc, 0.0)

        # 3. Symmetry-breaking snap-back extension on palindromic ins='GATC' uses 2x strand trials
        #    (must equal uniform score of a non-palindromic 4-bp ins with identical 8-bp extended match!)
        brk_pal = CanonicalBreakend(
            retained_L="A" * 98 + "TT",
            deleted_L="C" * 30 + revcomp("TTGATCCG") + "C" * 62,
            deleted_R="G" * 100,
            retained_R="CG" + "A" * 98,
            ins_seq="GATC",
        )
        brk_nonpal = CanonicalBreakend(
            retained_L="A" * 98 + "TT",
            deleted_L="C" * 30 + revcomp("TTGATTCG") + "C" * 62,
            deleted_R="G" * 100,
            retained_R="CG" + "A" * 98,
            ins_seq="GATT",
        )
        tf_pal = scan_breakend_tins(brk_pal, window=100)
        tf_nonpal = scan_breakend_tins(brk_nonpal, window=100)
        self.assertEqual(tf_pal.extended_match_len, 8)
        self.assertEqual(tf_nonpal.extended_match_len, 8)
        self.assertAlmostEqual(tf_pal.neg_log10_p_tins_uniform, tf_nonpal.neg_log10_p_tins_uniform, places=10)

    def test_mixture_normalization_and_hurdle_monotonicity(self) -> None:
        # 1. Exact PMF normalization across all 5 pathways
        np.testing.assert_allclose(np.exp(_LOG_PM_NO_INS).sum(axis=1), np.ones(5), atol=1e-12)
        np.testing.assert_allclose(np.exp(_LOG_PL_HAS_INS[:, 1:]).sum(axis=1), np.ones(5), atol=1e-12)

        # 2. Regression: Hurdle-Exponential at s_int = 1.4 must jump POSITIVELY (not negatively!) for TMEJ vs cNHEJ
        def _llr_tmej_vs_cnhej(s_int: float) -> float:
            ev = JunctionEvidence(1, 3 if s_int > 0 else 0, s_int, 0, False, 0.0, "none", True, False, False, 0.65, False)
            ll = junction_log_emissions(ev)
            return float(ll[IDX_TMEJ] - ll[IDX_CNHEJ])

        llr_below = _llr_tmej_vs_cnhej(1.399)
        llr_at = _llr_tmej_vs_cnhej(1.401)
        llr_mid = _llr_tmej_vs_cnhej(2.0)
        llr_hi = _llr_tmej_vs_cnhej(3.0)
        self.assertGreater(llr_at, llr_below)
        self.assertGreater(llr_mid, llr_at)
        self.assertGreater(llr_hi, llr_mid)

        # 3. Long homeologous alignment (m=4, ext=6 -> m_int_tot=10) favors SSA over all other pathways including MMBIR
        ev_hom = JunctionEvidence(4, 6, 3.0, 0, False, 0.0, "none", True, False, False, 0.65, False)
        ll_hom = junction_log_emissions(ev_hom)
        self.assertGreater(ll_hom[IDX_SSA], ll_hom[IDX_MMBIR])
        self.assertGreater(ll_hom[IDX_SSA], ll_hom[IDX_TMEJ])
        self.assertGreater(ll_hom[IDX_SSA], ll_hom[IDX_CNHEJ])

    def test_nested_rmsk_family_lookup(self) -> None:
        # Enclosing L1 [1000, 6000) containing nested Alu [2000, 2300) and adjacent MIR [5995, 6200)
        starts = np.asarray([1000, 2000, 5995], dtype=np.int32)
        ends = np.asarray([6000, 2300, 6200], dtype=np.int32)
        max_ends = np.maximum.accumulate(ends)
        fam_idx = {"chr1": (starts, ends, max_ends, ["L1", "Alu", "MIR"])}

        # Inside L1 strictly after the nested Alu -> must still find L1 (previously missed!)
        self.assertEqual(lookup_rmsk_families(fam_idx, "chr1", 3500, pad=10), frozenset({"L1"}))
        # Inside nested Alu -> must return BOTH L1 and Alu
        self.assertEqual(lookup_rmsk_families(fam_idx, "chr1", 2150, pad=10), frozenset({"L1", "Alu"}))
        # At boundary between L1 and MIR -> must return BOTH
        self.assertEqual(lookup_rmsk_families(fam_idx, "1", 5998, pad=10), frozenset({"L1", "MIR"}))
        # Outside all intervals -> empty
        self.assertEqual(lookup_rmsk_families(fam_idx, "chr1", 500, pad=10), frozenset())

    def test_mixture_separates_cnhej_tmej_ssa_artifact(self) -> None:
        ev_cnhej = [
            JunctionEvidence(0, 0, 0.0, 0, False, 0.0, "none", True, False, False, 0.65, False)
            for _ in range(40)
        ]
        ev_tmej = [
            JunctionEvidence(4, 0, 0.0, 0, False, 0.0, "none", True, False, False, 0.65, False)
            for _ in range(25)
        ] + [
            JunctionEvidence(0, 0, 0.0, 8, False, 3.0, "snapback", True, False, False, 0.65, False)
            for _ in range(15)
        ]
        ev_art = [
            JunctionEvidence(2, 0, 0.0, 0, False, 0.0, "none", False, True, False, 0.20, True)
            for _ in range(20)
        ]
        fit_c = fit_sample_mixture(ev_cnhej)
        fit_t = fit_sample_mixture(ev_tmej)
        fit_a = fit_sample_mixture(ev_art)
        self.assertGreater(fit_c.pi_bio["cNHEJ"], 0.80)
        self.assertGreater(fit_t.pi_bio["TMEJ"], 0.85)
        self.assertGreater(fit_a.pi_5["Artifact"], 0.90)
        delta = compute_delta_tmej(fit_t, fit_c)
        self.assertLess(delta["delta_tmej"], -0.70)
        self.assertGreater(delta["prob_reversion_lt0"], 0.999)

    def test_hmf_amplicon_split_guard_and_coords(self) -> None:
        g_dev = load_hmf_amplicon_split_guard(("DEV",))
        g_val = load_hmf_amplicon_split_guard(("VAL_DEV",))
        g_vf = load_hmf_amplicon_split_guard(("VAULT_FINAL",))
        self.assertEqual(len(g_dev.allowed_samples), 1314)
        self.assertEqual(len(g_val.allowed_samples), 439)
        self.assertEqual(len(g_vf.allowed_samples), 439)
        self.assertEqual(len(g_dev.allowed_samples & g_val.allowed_samples), 0)
        self.assertEqual(len(g_dev.allowed_samples & g_vf.allowed_samples), 0)
        self.assertEqual(len(g_val.allowed_samples & g_vf.allowed_samples), 0)
        self.assertFalse(g_dev.allow_sample("NONEXISTENT_SAMPLE_XYZ"))

        # Verify amplicon_to_canonical_cuts across L-R and L-L orientations (blunt + 4-bp MH)
        rng = np.random.default_rng(77)
        bases = np.array(list("ACGT"))
        mh = "GCTA"
        left_a = "".join(rng.choice(bases, size=100)) + "A"
        right_a = "C" + "".join(rng.choice(bases, size=100))
        left_b = "".join(rng.choice(bases, size=100)) + "T"
        right_b = "G" + "".join(rng.choice(bases, size=100))
        seq_a = left_a + mh + right_a
        seq_b = left_b + mh + right_b
        cut_a = len(left_a)
        cut_b = len(left_b)
        c1, s1, c2, s2 = amplicon_to_canonical_cuts(cut_a + 3, cut_a - 10, cut_b, cut_b + 10, 4)
        self.assertEqual((c1, s1, c2, s2), (cut_a, "L", cut_b, "R"))
        brk_lr = extract_breakend_arms(seq_a, c1, s1, seq_b, c2, s2, window=60)
        self.assertEqual(score_canonical_mh(brk_lr, max_scan=40).m_exact, 4)

        seq_b_rc = revcomp(seq_b)
        cut_b_rc_after_mh = len(seq_b) - cut_b
        c1_ll, s1_ll, c2_ll, s2_ll = amplicon_to_canonical_cuts(
            cut_a + 3, cut_a - 10, cut_b_rc_after_mh - 1, cut_b_rc_after_mh - 20, 4
        )
        self.assertEqual((s1_ll, s2_ll), ("L", "L"))
        brk_ll = extract_breakend_arms(seq_a, c1_ll, s1_ll, seq_b_rc, c2_ll, s2_ll, window=60)
        self.assertEqual(score_canonical_mh(brk_ll, max_scan=40).m_exact, 4)

        self.assertEqual(amplicon_to_canonical_cuts(500, 400, 900, 1000, 0), (501, "L", 900, "R"))
        self.assertEqual(amplicon_to_canonical_cuts(500, 600, 900, 800, 0), (500, "R", 901, "L"))
        self.assertEqual(amplicon_to_canonical_cuts(500, 400, 900, 1000, -5), (501, "L", 900, "R"))

        # Verify all 4 orientations for MH > 0 (including RL and RR!)
        seq_a_rc = revcomp(seq_a)
        cut_a_rc_after_mh = len(seq_a) - cut_a
        # R-L (-+): arm1 right of cut_a_rc_after_mh - 4 (includes 4 bp MH going left -> pos1 = cut_a_rc_after_mh - 4)
        c1_rl, s1_rl, c2_rl, s2_rl = amplicon_to_canonical_cuts(
            cut_a_rc_after_mh - 4, cut_a_rc_after_mh + 10, cut_b_rc_after_mh - 1, cut_b_rc_after_mh - 20, 4
        )
        self.assertEqual((s1_rl, s2_rl), ("R", "L"))
        brk_rl = extract_breakend_arms(seq_a_rc, c1_rl, s1_rl, seq_b_rc, c2_rl, s2_rl, window=60)
        self.assertEqual(score_canonical_mh(brk_rl, max_scan=40).m_exact, 4)
        # R-R (--): arm1 right, arm2 right
        c1_rr, s1_rr, c2_rr, s2_rr = amplicon_to_canonical_cuts(
            cut_a_rc_after_mh - 4, cut_a_rc_after_mh + 10, cut_b, cut_b + 10, 4
        )
        self.assertEqual((s1_rr, s2_rr), ("R", "R"))
        brk_rr = extract_breakend_arms(seq_a_rc, c1_rr, s1_rr, seq_b, c2_rr, s2_rr, window=60)
        self.assertEqual(score_canonical_mh(brk_rr, max_scan=40).m_exact, 4)

    def test_amplicon_ins_to_canonical_strand_and_tins_recovery(self) -> None:
        raw = "AGTCGA"
        rc = revcomp(raw)
        # Intrachromosomal '+-' and interchromosomal '-+' MUST revcomp; intra '-+' and inter '+-' stay forward
        self.assertEqual(amplicon_ins_to_canonical(raw, "chr1", "1", "+-"), rc)
        self.assertEqual(amplicon_ins_to_canonical(raw, "chr1", "chr1", "-+"), raw)
        self.assertEqual(amplicon_ins_to_canonical(raw, "chr1", "chr2", "+-"), raw)
        self.assertEqual(amplicon_ins_to_canonical(raw, "chr1", "chr2", "-+"), rc)
        # '++' and '--' pass through uppercase
        self.assertEqual(amplicon_ins_to_canonical("agtcga", "chr1", "chr1", "++"), raw)
        self.assertEqual(amplicon_ins_to_canonical("agtcga", "chr1", "chr2", "--"), raw)
        self.assertEqual(amplicon_ins_to_canonical("", "chr1", "chr1", "+-"), "")

        # End-to-end regression 1: deletion-like (+-) immediate 8-bp hairpin snap-back TINS
        # SV_summary (+-) reports homology_sequence = revcomp(true_ins) (which matches ret_L[-8:] like a tandem dup!)
        rng = np.random.default_rng(99)
        bases = np.array(list("ACGT"))
        true_ins = "GCTATGCG"  # non-palindromic 8 bp; revcomp = "CGCATAGC"
        sv_reported_hs = revcomp(true_ins)
        ret_L = "".join(rng.choice(bases, size=92)) + sv_reported_hs  # immediate left copy == revcomp(true_ins)!
        del_L = "".join(rng.choice(bases, size=100))
        del_R = "".join(rng.choice(bases, size=100))
        ret_R = "".join(rng.choice(bases, size=100))

        # Passing un-oriented sv_reported_hs wrongly flags a genuine immediate snap-back as tandem dup!
        brk_wrong = CanonicalBreakend(retained_L=ret_L, deleted_L=del_L, deleted_R=del_R, retained_R=ret_R, ins_seq=sv_reported_hs)
        tf_wrong = scan_breakend_tins(brk_wrong, window=100)
        self.assertTrue(tf_wrong.is_tandem_dup)

        # Orienting with amplicon_ins_to_canonical recovers the genuine snap-back TINS!
        ins_fixed = amplicon_ins_to_canonical(sv_reported_hs, "chr1", "chr1", "+-")
        brk_ok = CanonicalBreakend(retained_L=ret_L, deleted_L=del_L, deleted_R=del_R, retained_R=ret_R, ins_seq=ins_fixed)
        tf_ok = scan_breakend_tins(brk_ok, window=100)
        self.assertFalse(tf_ok.is_tandem_dup)
        self.assertEqual(tf_ok.match_strand, "snapback")
        self.assertTrue(tf_ok.is_full_ins_match)
        self.assertGreater(tf_ok.neg_log10_p_tins_dinuc, 1.5)

        # End-to-end regression 2: deletion-like (+-) direct TINS with 3-bp left + 3-bp right flanking primer MH
        # Extended template = "TTA" + "GCTAT" + "GGC" (11 bp) planted at +25 in del_L
        ret_L2 = "C" * 97 + "TTA"
        del_L2 = "A" * 25 + "TTAGCTATGGC" + "A" * 64
        del_R2 = "G" * 100
        ret_R2 = "GGC" + "T" * 97
        sv_hs2 = revcomp("GCTAT")  # SV_summary (+-) reports revcomp
        tf_wrong2 = scan_breakend_tins(
            CanonicalBreakend(retained_L=ret_L2, deleted_L=del_L2, deleted_R=del_R2, retained_R=ret_R2, ins_seq=sv_hs2),
            window=100,
        )
        tf_ok2 = scan_breakend_tins(
            CanonicalBreakend(
                retained_L=ret_L2,
                deleted_L=del_L2,
                deleted_R=del_R2,
                retained_R=ret_R2,
                ins_seq=amplicon_ins_to_canonical(sv_hs2, "chr1", "chr1", "+-"),
            ),
            window=100,
        )
        self.assertEqual(tf_wrong2.flanking_mh_len, 0)
        self.assertEqual(tf_wrong2.match_strand, "snapback")
        self.assertGreaterEqual(tf_ok2.flanking_mh_len, 6)
        self.assertEqual(tf_ok2.match_strand, "direct")
        self.assertGreater(tf_ok2.neg_log10_p_tins_dinuc, tf_wrong2.neg_log10_p_tins_dinuc + 2.0)


    def test_stats_utilities(self) -> None:
        lo, hi = wilson_ci(10, 100)
        self.assertGreater(lo, 0.04)
        self.assertLess(hi, 0.18)
        self.assertEqual(wilson_ci(0, 0), (0.0, 1.0))

        qs = bh_fdr([0.001, 0.02, 0.50, 0.80])
        self.assertAlmostEqual(qs[0], 0.004, places=6)
        self.assertAlmostEqual(qs[1], 0.04, places=6)
        self.assertLessEqual(qs[2], qs[3])

        y = np.array([1] * 20 + [0] * 20)
        a = np.concatenate([np.linspace(0.6, 1.0, 20), np.linspace(0.0, 0.4, 20)])
        b = np.concatenate([np.linspace(0.4, 0.7, 20), np.linspace(0.3, 0.6, 20)])
        res = paired_bootstrap_delta_auroc(y, a, b, n_boot=300, seed=7)
        self.assertGreater(res["delta"], 0.1)
        self.assertGreater(res["ci95"][0], 0.0)

        pids_a = [f"A{i}" for i in range(12) for _ in range(5)]
        pids_b = [f"B{i}" for i in range(12) for _ in range(5)]
        q_a = np.tile([0.1, 0.8, 0.05, 0.05, 0.0], (len(pids_a), 1))
        q_b = np.tile([0.7, 0.2, 0.05, 0.05, 0.0], (len(pids_b), 1))
        ci = patient_cluster_bootstrap_pi(pids_a, q_a, n_boot=200, seed=7)
        self.assertAlmostEqual(ci["TMEJ"][0], 0.8, places=4)
        ct = patient_clustered_pathway_contrast(
            pids_a, q_a[:, 1], q_a[:, :4].sum(axis=1), pids_b, q_b[:, 1], q_b[:, :4].sum(axis=1), n_boot=300, seed=7
        )
        self.assertAlmostEqual(ct["cluster_diff"], 0.6, places=4)
        self.assertLess(ct["cluster_boot_p"], 0.01)

    def test_tins_1mm_rescue_and_tandem_guard(self) -> None:
        # 12-bp insertion with 1 internal mismatch at pos 5 against snap-back template at +25 in del_L
        rng = np.random.default_rng(314)
        bases = np.array(list("ACGT"))
        true_tpl = "GCTATCCGATGA"  # 12 bp
        ins_1mm = "GCTATGCGATGA"  # 1 internal mismatch C->G at index 5
        ret_L = "".join(rng.choice(bases, size=100))
        del_L = "".join(rng.choice(bases, size=25)) + revcomp(true_tpl) + "".join(rng.choice(bases, size=63))
        del_R = "".join(rng.choice(bases, size=100))
        ret_R = "".join(rng.choice(bases, size=100))
        brk = CanonicalBreakend(retained_L=ret_L, deleted_L=del_L, deleted_R=del_R, retained_R=ret_R, ins_seq=ins_1mm)
        tf = scan_breakend_tins_1mm(brk, window=100, min_len_1mm=7)
        self.assertFalse(tf.is_tandem_dup)
        self.assertEqual(tf.best_1mm_mismatches, 1)
        self.assertEqual(tf.best_1mm_strand, "snapback")
        self.assertGreater(tf.score_1mm_dinuc, 1.5)
        self.assertTrue(tf.rescued_by_1mm)

    def test_optionb_mmbir_primitives(self) -> None:
        import importlib.util
        from pathlib import Path
        from types import SimpleNamespace

        mod_path = Path(__file__).resolve().parents[1] / "scripts" / "optionb_amplicon_mmbir_dev.py"
        spec = importlib.util.spec_from_file_location("optionb_mmbir_mod", mod_path)
        assert spec is not None and spec.loader is not None
        ob = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(ob)

        # 1. Half-open interval overlap semantics
        self.assertFalse(ob._overlaps_any(10, 20, [(0, 10), (20, 30)]))
        self.assertTrue(ob._overlaps_any(10, 21, [(20, 30)]))
        self.assertTrue(ob._overlaps_any(19, 25, [(10, 20)]))

        # 2. Exact Holm-Bonferroni adjustment
        self.assertEqual(ob.holm_adjust([0.001, 0.02]), [0.002, 0.02])
        self.assertEqual(ob.holm_adjust([0.03, 0.01]), [0.03, 0.02])
        self.assertEqual(ob.holm_adjust([0.6, 0.7]), [1.0, 1.0])

        # 3. _strict_bp_in_interval exact two-pointer subtraction
        m50_mock = SimpleNamespace(
            starts={"chr1": np.array([100, 300], dtype=np.int32)},
            ends={"chr1": np.array([200, 400], dtype=np.int32)},
        )
        rmsk_mock = SimpleNamespace(
            starts={"chr1": np.array([150, 320, 380], dtype=np.int32)},
            ends={"chr1": np.array([250, 340, 450], dtype=np.int32)},
        )
        # Query [120, 390): M50 covers [120,200)=80 + [300,390)=90 -> 170 bp.
        # RMSK overlap inside M50: [150,200)=50 + [320,340)=20 + [380,390)=10 -> 80 bp.
        # Strict = 170 - 80 = 90 bp.
        m50_bp, strict_bp = ob._strict_bp_in_interval("chr1", 120, 390, m50_mock, rmsk_mock)
        self.assertEqual(m50_bp, 170)
        self.assertEqual(strict_bp, 90)

        # 4. search_distant_template: excludes <=100 bp, recovers >100 bp & inter-chromosomal
        rng = np.random.default_rng(2026)
        bases = np.array(list("ACGT"))
        ins16 = "GCTATCCGATGACCTA"  # 16 bp
        bg_mono, bg_trans = ob._bg_dinuc_model("ACGT" * 200)

        # Plant ins16 within 50 bp of cut1=500 -> MUST be excluded!
        seg_near = "".join(rng.choice(bases, size=530)) + ins16 + "".join(rng.choice(bases, size=500))
        res_near = ob.search_distant_template(ins16, [("chr1", 0, seg_near)], "chr1", 500, "chr1", 2000, bg_mono, bg_trans)
        self.assertEqual(res_near["best_len"], 0)

        # Plant ins16 at pos 1200 (dist = 700 bp from cut1=500) -> recovered direct
        seg_far = "".join(rng.choice(bases, size=1200)) + ins16 + "".join(rng.choice(bases, size=500))
        res_far = ob.search_distant_template(ins16, [("chr1", 0, seg_far)], "chr1", 500, "chr1", 5000, bg_mono, bg_trans)
        self.assertEqual(res_far["best_len"], 16)
        self.assertEqual(res_far["strand"], "direct")
        self.assertEqual(res_far["min_dist"], 700)
        self.assertGreater(res_far["score_dinuc"], 2.0)

        # Plant revcomp(ins16) on chr2 -> recovered inverted with min_dist == -1
        seg_chr2 = "".join(rng.choice(bases, size=300)) + revcomp(ins16) + "".join(rng.choice(bases, size=300))
        res_ic = ob.search_distant_template(ins16, [("chr2", 1000, seg_chr2)], "chr1", 500, "chr1", 5000, bg_mono, bg_trans)
        self.assertEqual(res_ic["best_len"], 16)
        self.assertEqual(res_ic["strand"], "inverted")
        self.assertEqual(res_ic["min_dist"], -1)
        self.assertGreater(res_ic["score_dinuc"], 2.0)

        # 5. patient_clustered_paired_rate_test: empty, positive, and null
        r_empty = ob.patient_clustered_paired_rate_test(np.array([]), np.array([]), np.array([]))
        self.assertEqual(r_empty["n_patients"], 0)
        self.assertEqual(r_empty["p_one_sided_boot"], 1.0)

        pids = np.array([f"P{i}" for i in range(25) for _ in range(4)])
        y_own = np.array([1, 1, 0, 0] * 25)
        y_dec = np.array([0, 0, 0, 0] * 25)
        r_pos = ob.patient_clustered_paired_rate_test(pids, y_own, y_dec, n_boot=400, seed=7)
        self.assertAlmostEqual(r_pos["diff_pct"], 50.0, places=2)
        self.assertLess(r_pos["p_one_sided_boot"], 0.01)
        self.assertLess(r_pos["patient_weighted_wilcoxon_p"], 0.001)

        r_null = ob.patient_clustered_paired_rate_test(pids, y_dec, y_dec, n_boot=200, seed=7)
        self.assertEqual(r_null["diff_pct"], 0.0)
        self.assertEqual(r_null["patient_weighted_wilcoxon_p"], 1.0)


if __name__ == "__main__":
    unittest.main()
