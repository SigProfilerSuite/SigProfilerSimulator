"""
Characterization unit tests for mutation_preparation, mutation_preparation_chromosomes and
mutation_preparation_region: how a mutational catalogue becomes the dictionaries the simulator uses.
Dummy catalogues only; no genome reference required.
Run with: pytest tests/test_mutation_preparation.py -v
"""

import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from SigProfilerSimulator.mutational_simulator import (
    mutation_preparation,
    mutation_preparation_chromosomes,
    mutation_preparation_region,
)

SAMPLES = ["S1", "S2"]
CHROMS = ["1", "2"]


def _write(path, header, rows):
    lines = ["\t".join(["MutationType"] + header)]
    lines += ["\t".join([name] + [str(v) for v in values]) for name, values in rows]
    path.write_text("\n".join(lines) + "\n")


@pytest.fixture
def catalogue(tmp_path):
    """A global ID83-like catalogue plus per-chromosome files for chromosomes 1 and 2."""
    path = tmp_path / "proj.ID83.all"
    _write(path, SAMPLES, [("1:Del:C:0", (4, 1)), ("2:Ins:R:0", (3, 2)), ("complex", (9, 9)),
                           ("non-matching", (8, 8))])
    _write(tmp_path / "proj.ID83.all.chr1", SAMPLES, [("1:Del:C:0", (3, 1)), ("2:Ins:R:0", (1, 2))])
    _write(tmp_path / "proj.ID83.all.chr2", SAMPLES, [("1:Del:C:0", (1, 0)), ("2:Ins:R:0", (2, 0))])
    return {"ID": str(path)}, str(tmp_path / "log.txt")


class TestMutationPreparation:
    def test_samples_hold_the_counts_of_every_sample_and_class(self, catalogue):
        files, log = catalogue
        names, samples = mutation_preparation(files, log)
        assert sorted(names) == SAMPLES
        assert samples["ID"]["S1"] == {"1:Del:C:0": 4, "2:Ins:R:0": 3}
        assert samples["ID"]["S2"] == {"1:Del:C:0": 1, "2:Ins:R:0": 2}

    def test_complex_and_non_matching_rows_are_skipped(self, catalogue):
        files, log = catalogue
        _, samples = mutation_preparation(files, log)
        assert "complex" not in samples["ID"]["S1"]
        assert "non-matching" not in samples["ID"]["S1"]

    def test_a_context_is_kept_per_catalogue_file(self, catalogue, tmp_path):
        files, log = catalogue
        sbs = tmp_path / "proj.SBS96.all"
        _write(sbs, SAMPLES, [("A[C>A]A", (5, 6))])
        _, samples = mutation_preparation({**files, "96": str(sbs)}, log)
        assert set(samples) == {"ID", "96"}
        assert samples["96"]["S2"] == {"A[C>A]A": 6}

    def test_the_log_file_is_written(self, catalogue):
        files, log = catalogue
        mutation_preparation(files, log)
        assert "Files successfully read" in open(log).read()


class TestMutationPreparationChromosomes:
    def test_tracker_splits_the_counts_per_chromosome(self, catalogue):
        files, log = catalogue
        _, samples, tracker = mutation_preparation_chromosomes(files, "", CHROMS, "proj", log)
        assert tracker["ID"]["S1"]["1:Del:C:0"] == {"1": 3, "2": 1}
        assert tracker["ID"]["S2"]["2:Ins:R:0"] == {"1": 2, "2": 0}
        assert samples["ID"]["S1"] == {"1:Del:C:0": 4, "2:Ins:R:0": 3}

    def test_a_chromosome_without_a_file_is_skipped(self, catalogue):
        files, log = catalogue
        _, _, tracker = mutation_preparation_chromosomes(files, "", CHROMS + ["3"], "proj", log)
        assert tracker["ID"]["S1"]["1:Del:C:0"] == {"1": 3, "2": 1, "3": 0}

    def test_sample_names_are_unique_and_keep_the_header_order(self, catalogue):
        files, log = catalogue
        names, _, _ = mutation_preparation_chromosomes(files, "", CHROMS, "proj", log)
        assert names == SAMPLES


class TestMutationPreparationRegion:
    def test_tracker_holds_the_counts_of_the_region_only(self, catalogue, tmp_path):
        """mutation_tracker gets chr1's own observed burden (the per-chromosome
        catalogue, the same file mutation_preparation_chromosomes reads for
        chr1), not the whole-genome total -- samples still reflects the
        whole-genome catalogue, same as mutation_preparation_chromosomes."""
        files, log = catalogue
        names, samples, tracker = mutation_preparation_region(files, "", "proj", log, "1")
        assert names == SAMPLES
        assert tracker["ID"]["S1"]["1:Del:C:0"] == {"1": 3}
        assert tracker["ID"]["S2"]["2:Ins:R:0"] == {"1": 2}
        assert samples["ID"]["S1"] == {"1:Del:C:0": 4, "2:Ins:R:0": 3}

    def test_region_without_a_chromosome_file_gets_no_counts(self, catalogue):
        """A region with no per-chromosome catalogue of its own (no mutations
        observed there) gets none, like mutation_preparation_chromosomes does
        for a chromosome without a file -- it must not fall back to the
        whole-genome total."""
        files, log = catalogue
        _, samples, tracker = mutation_preparation_region(files, "", "proj", log, "3")
        assert tracker["ID"] == {}
        assert samples["ID"]["S1"] == {"1:Del:C:0": 4, "2:Ins:R:0": 3}

    def test_complex_rows_are_skipped(self, tmp_path):
        rows = [("1:Del:C:0", (1, 2)), ("complex", (7, 7))]
        path = tmp_path / "region.ID83"
        _write(path, SAMPLES, rows)
        _write(tmp_path / "region.ID83.chr1", SAMPLES, rows)
        _, samples, tracker = mutation_preparation_region({"ID": str(path)}, "", "proj",
                                                          str(tmp_path / "log.txt"), "1")
        assert "complex" not in tracker["ID"]["S1"]
        assert "complex" not in samples["ID"]["S1"]
