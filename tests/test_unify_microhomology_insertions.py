"""
Insertions by microhomology are counted as insertions with 0 repeats, as SigProfilerMatrixGenerator does.

SPMG runs with ``limited_indel = True`` (SigProfilerMatrixGeneratorFunc.py): every insertion with
microhomology gets the key ``L:Ins:R:0`` (ID83) or ``<bias>:L:Ins:R:0`` (ID415), so its matrices never
hold an ``Ins:M`` class. The simulator has no working placement for ``Ins:M`` (the TSB branch has none
and the default branch drops them), so a catalogue that does carry them is unified on reading.
Dummy data only. Run with: pytest tests/test_unify_microhomology_insertions.py -v
"""

import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from SigProfilerSimulator.mutational_simulator import (
    mutation_preparation,
    mutation_preparation_chromosomes,
    mutation_preparation_region,
    unify_microhomology_insertions,
)


class TestUnifyMicrohomologyInsertions:
    def test_id83_insertion_by_microhomology_becomes_a_zero_repeat_insertion(self):
        assert unify_microhomology_insertions({"3:Ins:M:2": 4}) == {"3:Ins:R:0": 4}

    def test_id415_label_keeps_its_bias_prefix(self):
        counts = {"N:2:Ins:M:1": 2, "B:5:Ins:M:5": 1, "T:4:Ins:M:3": 7, "U:3:Ins:M:1": 1, "Q:2:Ins:M:1": 3}
        assert unify_microhomology_insertions(counts) == {
            "N:2:Ins:R:0": 2, "B:5:Ins:R:0": 1, "T:4:Ins:R:0": 7, "U:3:Ins:R:0": 1, "Q:2:Ins:R:0": 3}

    def test_counts_are_added_to_an_existing_zero_repeat_class(self):
        counts = {"3:Ins:R:0": 5, "3:Ins:M:1": 2, "3:Ins:M:2": 4}
        assert unify_microhomology_insertions(counts) == {"3:Ins:R:0": 11}

    def test_other_classes_are_left_alone(self):
        counts = {"1:Del:C:0": 3, "3:Del:M:1": 2, "2:Ins:R:1": 4, "1:Ins:T:0": 1, "A[C>A]A": 9, "complex": 1}
        assert unify_microhomology_insertions(counts) == counts

    def test_per_chromosome_counts_are_added_chromosome_by_chromosome(self):
        counts = {"2:Ins:R:0": {"1": 1, "2": 0}, "2:Ins:M:1": {"1": 2, "2": 5}, "3:Ins:M:2": {"1": 1}}
        assert unify_microhomology_insertions(counts) == {
            "2:Ins:R:0": {"1": 3, "2": 5}, "3:Ins:R:0": {"1": 1}}

    def test_total_count_is_conserved(self):
        counts = {"2:Ins:R:0": 1, "2:Ins:M:1": 2, "3:Ins:M:1": 3, "4:Ins:M:3": 4, "1:Del:C:0": 5}
        assert sum(unify_microhomology_insertions(counts).values()) == sum(counts.values())

    def test_the_input_is_not_modified(self):
        counts = {"2:Ins:R:0": {"1": 1}, "2:Ins:M:1": {"1": 2}}
        unify_microhomology_insertions(counts)
        assert counts == {"2:Ins:R:0": {"1": 1}, "2:Ins:M:1": {"1": 2}}


SAMPLES = ["S1", "S2"]


def _write(path, rows):
    lines = ["\t".join(["MutationType"] + SAMPLES)]
    lines += ["\t".join([name] + [str(v) for v in values]) for name, values in rows]
    path.write_text("\n".join(lines) + "\n")


@pytest.fixture
def id83(tmp_path):
    rows = [("1:Del:C:0", (4, 1)), ("3:Ins:R:0", (3, 2)), ("3:Ins:M:1", (2, 5)), ("3:Ins:M:2", (1, 1))]
    path = tmp_path / "proj.ID83.all"
    _write(path, rows)
    _write(tmp_path / "proj.ID83.all.chr1", rows)
    return str(path), str(tmp_path / "log.txt")


class TestPreparationUnifiesTheCatalogue:
    def test_mutation_preparation(self, id83):
        path, log = id83
        _, samples = mutation_preparation({"ID": path}, log)
        assert samples["ID"]["S1"] == {"1:Del:C:0": 4, "3:Ins:R:0": 6}
        assert samples["ID"]["S2"] == {"1:Del:C:0": 1, "3:Ins:R:0": 8}

    def test_mutation_preparation_chromosomes(self, id83):
        path, log = id83
        _, samples, tracker = mutation_preparation_chromosomes({"ID": path}, "", ["1"], "proj", log)
        assert samples["ID"]["S1"]["3:Ins:R:0"] == 6
        assert tracker["ID"]["S1"]["3:Ins:R:0"] == {"1": 6}
        assert not any(":Ins:M:" in k for k in tracker["ID"]["S2"])

    def test_mutation_preparation_region(self, id83, tmp_path):
        _, log = id83
        region_file = str(tmp_path / "proj.ID83.all.chr1")
        _, samples, tracker = mutation_preparation_region({"ID": region_file}, "", "proj", log, "1")
        assert samples["ID"]["S2"]["3:Ins:R:0"] == 8
        assert tracker["ID"]["S2"]["3:Ins:R:0"] == {"1": 8}
        assert not any(":Ins:M:" in k for k in tracker["ID"]["S1"])

    def test_the_log_says_that_the_classes_were_unified(self, id83):
        path, log = id83
        mutation_preparation({"ID": path}, log)
        assert "Ins:M" in open(log).read()

    def test_a_catalogue_without_them_is_not_reported(self, tmp_path):
        path = tmp_path / "plain.ID83"
        _write(path, [("1:Del:C:0", (4, 1)), ("3:Ins:R:0", (3, 2))])
        log = str(tmp_path / "log.txt")
        mutation_preparation({"ID": str(path)}, log)
        assert "Ins:M" not in open(log).read()


# ─── end to end: a catalogue with Ins:M classes, simulated in the TSB (ID415) branch ──────────

from test_simulator_tsb_indels import tsb_setup  # noqa: E402,F401  (fixture)
from test_simulator_tsb_indels import TSB_REF, TSB_REF_REV  # noqa: E402

import random  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

from SigProfilerSimulator.mutational_simulator import simulator  # noqa: E402


class TestSimulationOfACatalogueWithMicrohomologyInsertions:
    def test_every_insertion_is_simulated_and_none_is_dropped(self, tmp_path, tsb_setup):
        rows = [("B:1:Del:C:0", (3, 0)), ("B:2:Ins:R:0", (2, 0)), ("B:2:Ins:M:1", (2, 0)),
                ("B:3:Ins:M:2", (1, 0))]
        catalogue = tmp_path / "proj.ID415.all"
        _write(catalogue, rows)
        _write(tmp_path / "proj.ID415.all.chr1", rows)
        _, _, tracker = mutation_preparation_chromosomes(
            {"ID415": str(catalogue)}, "", ["1"], "proj", str(tmp_path / "prep.log"))
        assert tracker["ID415"]["S1"]["B:2:Ins:R:0"] == {"1": 4}
        assert tracker["ID415"]["S1"]["B:3:Ins:R:0"] == {"1": 1}

        out = str(tmp_path / "out") + "/"
        os.makedirs(out)
        random.seed(0)
        np.random.seed(0)
        started = time.time()
        simulator(
            sample_names=["S1"], mutation_tracker={"ID415": {"S1": tracker["ID415"]["S1"]}},
            chromosome_string_path=tsb_setup, tsb_ref=TSB_REF, tsb_ref_rev=TSB_REF_REV,
            simulation_number=1, seed=7, cushion=0, output_path=out, updating=False,
            chromosomes=["1"], project="tsb", genome="GRCh37", bed=False, bed_file=None,
            contexts=["ID415"], overlap=False, project_path=str(tmp_path) + "/", seqInfo=False,
            log_file=str(tmp_path / "log.txt"), spacing=1, noisePoisson=False, noiseUniform=0,
            vcf=False, mask=None)
        with open(out + "1_1.maf") as f:
            written = [line.rstrip("\n").split("\t")[-1] for line in f if line.strip()]
        assert written.count("B:1:Del:C:0") == 3
        # 2 + 2 insertions of 2 bp and 1 of 3 bp, all as zero-repeat insertions
        assert sum(1 for c in written if ":Ins:R:0" in c) == 5, written
        assert time.time() - started < 20, "the run waited for classes that cannot be placed"
