"""Unit tests for core juncmech invariants (splits, shift-invariant MH, TINS, tracks)."""

from __future__ import annotations

import unittest

import numpy as np

from juncmech.coords import exact_deletion_mh, flank_kmer_diversity, kmer_diversity, kmer_entropy, revcomp
from juncmech.splits import load_pcawg_split_guard
from juncmech.tins import scan_exact_tins
from juncmech.tracks import IntervalIndex, _merge_intervals


class TestSplitGuard(unittest.TestCase):
    def test_dev_guard_and_vault_seal(self) -> None:
        g = load_pcawg_split_guard(("DEV",))
        self.assertGreater(len(g.allowed_donors), 1000)
        with self.assertRaises(PermissionError):
            load_pcawg_split_guard(("VAL_DEV",))
        with self.assertRaises(PermissionError):
            load_pcawg_split_guard(("VAULT_FINAL",))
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


if __name__ == "__main__":
    unittest.main()
