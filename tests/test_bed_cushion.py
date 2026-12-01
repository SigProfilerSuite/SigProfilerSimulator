"""
Unit tests for the cushion of bed_ranges: it extends the regions, as in SigProfilerMatrixGenerator.

SPMG counts a mutation as inside an exome/BED region when
``start_ref - cushion <= position <= end_ref + cushion`` (MutationMatrixGenerator.py), and its
documentation says the cushion is added to the ranges. The simulator must place mutations under
the same definition, otherwise the matrices and the simulations disagree about what "inside" means.
Dummy data only. Run with: pytest tests/test_bed_cushion.py -v
"""

import os
import random
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from SigProfilerSimulator.mutational_simulator import bed_ranges


def _bed(tmp_path, rows):
    p = tmp_path / "regions.bed"
    p.write_text("".join("%s\t%d\t%d\n" % r for r in rows))
    return str(p)


class TestBedRangesCushion:
    def test_cushion_extends_both_edges(self, tmp_path):
        result = bed_ranges("1", _bed(tmp_path, [("1", 100, 110)]), cushion=2)
        assert sorted(result) == list(range(98, 112))

    def test_cushion_zero_keeps_the_region(self, tmp_path):
        result = bed_ranges("1", _bed(tmp_path, [("1", 100, 110)]), cushion=0)
        assert sorted(result) == list(range(100, 110))

    def test_short_region_is_not_emptied_by_the_cushion(self, tmp_path):
        result = bed_ranges("1", _bed(tmp_path, [("1", 100, 103)]), cushion=2)
        assert sorted(result) == list(range(98, 105))

    def test_default_cushion_on_an_exome_sized_bait_keeps_positions(self, tmp_path):
        """GRCh37 exome intervals are ~119 bp; with cushion=100 they must not vanish."""
        result = bed_ranges("1", _bed(tmp_path, [("1", 200798, 200917)]), cushion=100)
        assert len(result) == (200917 - 200798) + 200

    def test_positions_never_go_below_zero(self, tmp_path):
        result = bed_ranges("1", _bed(tmp_path, [("1", 3, 10)]), cushion=5)
        assert min(result) == 0
        assert all(p >= 0 for p in result)

    def test_overlapping_extended_regions_are_merged_without_duplicates(self, tmp_path):
        result = bed_ranges("1", _bed(tmp_path, [("1", 100, 110), ("1", 115, 125)]), cushion=5)
        assert result == sorted(set(result))
        assert sorted(result) == list(range(95, 130))

    def test_every_position_is_accepted_by_the_spmg_rule(self, tmp_path):
        """A 0-based index i is the 1-based position i + 1; SPMG accepts
        start_ref - cushion <= position <= end_ref + cushion."""
        rng = random.Random(5)
        rows = [("1", s, s + rng.randint(1, 200)) for s in sorted(rng.sample(range(1000, 50000), 30))]
        for cushion in (0, 1, 50, 100):
            result = bed_ranges("1", _bed(tmp_path, rows), cushion=cushion)
            assert result
            for i in result:
                assert any(s - cushion <= i + 1 <= e + cushion for _, s, e in rows), (cushion, i)
