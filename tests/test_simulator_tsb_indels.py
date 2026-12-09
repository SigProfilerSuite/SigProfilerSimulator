"""
Unit tests for two defects of the TSB (ID415) indel branches of simulator().

1. Deletions and insertions by microhomology share one key in ``indel_types``
   (length + repeats + type + bias). When the deletions of a class were exhausted but its
   insertions were not, the deletion branch still matched the key and raised KeyError
   on a counter that no longer existed.
2. The overlap check of zero-repeat insertions used ``i``, a loop variable of other branches,
   instead of the insertion length: UnboundLocalError when no deletion ran first, and a stale
   width otherwise.

Synthetic chromosome and transcription-bias ranges; no genome reference required.
Run with: pytest tests/test_simulator_tsb_indels.py -v
"""

import os
import random
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import SigProfilerSimulator.mutational_simulator as ms
from SigProfilerSimulator.mutational_simulator import simulator

TSB_REF = {0: ['N', 'A'], 1: ['N', 'C'], 2: ['N', 'G'], 3: ['N', 'T'],
           4: ['T', 'A'], 5: ['T', 'C'], 6: ['T', 'G'], 7: ['T', 'T'],
           8: ['U', 'A'], 9: ['U', 'C'], 10: ['U', 'G'], 11: ['U', 'T'],
           12: ['B', 'A'], 13: ['B', 'C'], 14: ['B', 'G'], 15: ['B', 'T'],
           16: ['N', 'N'], 17: ['T', 'N'], 18: ['U', 'N'], 19: ['B', 'N']}
TSB_REF_REV = {'N': {'A': 0, 'C': 1, 'G': 2, 'T': 3, 'N': 16},
               'T': {'A': 4, 'C': 5, 'G': 6, 'T': 7, 'N': 17},
               'U': {'A': 8, 'C': 9, 'G': 10, 'T': 11, 'N': 18},
               'B': {'A': 12, 'C': 13, 'G': 14, 'T': 15, 'N': 19}}

CHROM = "1"
SAMPLE = "S1"
CHROM_LENGTH = 9000
# Bias ranges [start, end, bias code]: N (0), B (3), N (0). The last range does not end where the
# B range ends, so a draw that lands on the end of the first range of a bias is still a valid index.
RANGES = [(0, 4500, 0), (4500, 8500, 3), (8500, CHROM_LENGTH, 0)]


@pytest.fixture
def tsb_setup(tmp_path, monkeypatch):
    rng = random.Random(1)
    chrom_dir = tmp_path / "chroms"
    chrom_dir.mkdir()
    def byte(i):
        bias = next(b for s, e, b in RANGES if s <= i < e)
        return rng.randint(0, 3) if bias == 0 else rng.randint(12, 15)
    seq = bytes(byte(i) for i in range(CHROM_LENGTH))
    (chrom_dir / (CHROM + ".txt")).write_bytes(seq)
    ref_dir = tmp_path / "ref"
    tsb_dir = ref_dir / "references" / "chromosomes" / "tsb_BED" / "GRCh37"
    tsb_dir.mkdir(parents=True)
    (tsb_dir / (CHROM + "_BED_TSB.txt")).write_text(
        "chrom\tstart\tend\tbias\n"
        + "".join("%s\t%d\t%d\t%d\n" % (CHROM, s, e, b) for s, e, b in RANGES))
    path = str(chrom_dir) + "/"
    monkeypatch.setattr(ms.matRef, "reference_paths", lambda genome: (path, str(ref_dir)))
    return path


def _simulate(tmp_path, chrom_dir, classes, count, vcf=False):
    random.seed(0)
    np.random.seed(0)
    out = str(tmp_path / ("out_vcf" if vcf else "out_maf")) + "/"
    os.makedirs(out + (SAMPLE + "/" if vcf else ""), exist_ok=True)
    tracker = {"ID415": {SAMPLE: {k: {CHROM: count} for k in classes}}}
    simulator(
        sample_names=[SAMPLE], mutation_tracker=tracker, chromosome_string_path=chrom_dir,
        tsb_ref=TSB_REF, tsb_ref_rev=TSB_REF_REV, simulation_number=1, seed=7, cushion=0,
        output_path=out, updating=False, chromosomes=[CHROM], project="tsb",
        genome="GRCh37", bed=False, bed_file=None, contexts=["ID415"], overlap=False,
        project_path=str(tmp_path) + "/", seqInfo=False, log_file=str(tmp_path / "log.txt"),
        spacing=1, noisePoisson=False, noiseUniform=0, vcf=vcf, mask=None,
    )
    path = out + (SAMPLE + "/" + SAMPLE + "_1_" + CHROM + ".vcf" if vcf else "1_" + CHROM + ".maf")
    with open(path) as f:
        return [line.rstrip("\n").split("\t") for line in f if line.strip()]


def _classes_written(rows):
    return sorted(r[-1] for r in rows)


class TestMicrohomologyDeletionsAndInsertionsShareAKey:
    """B:2:Del:M:1 and B:2:Ins:M:1 map to the same indel_types key ('21MB')."""

    def test_exhausting_the_deletions_places_them_then_raises_on_the_stuck_insertion(
            self, tmp_path, tsb_setup):
        # The TSB branch has no placement code for microhomology insertions, so the
        # insertion class below can never be written. The deletion classes still get
        # placed in full first (they share the indel_types key with the insertion
        # but are matched and removed from it independently); only once the budget
        # for the now Ins-only key is exhausted (~25 s: this test is slow on purpose)
        # does simulator() raise, naming the insertion as the shortfall.
        classes = ["B:1:Del:C:0", "B:2:Del:M:1", "B:2:Ins:M:1"]
        with pytest.raises(RuntimeError) as excinfo:
            _simulate(tmp_path, tsb_setup, classes, 3)
        message = str(excinfo.value)
        assert "B:2:Ins:M:1: requested=3, placed=0, failed=3" in message, message

        maf_path = str(tmp_path / "out_maf") + "/1_" + CHROM + ".maf"
        with open(maf_path) as f:
            rows = [line.rstrip("\n").split("\t") for line in f if line.strip()]
        written = _classes_written(rows)
        assert written.count("B:2:Del:M:1") == 3, written
        assert written.count("B:1:Del:C:0") == 3, written


class TestRemoveIndelType:
    def test_removes_the_consumed_kind_not_the_first_element(self):
        types = {"21MB": ["Ins", "Del"]}
        ms.remove_indel_type(types, "21MB", "Del")
        assert types == {"21MB": ["Ins"]}

    def test_drops_the_key_when_it_was_the_last_kind(self):
        types = {"21MB": ["Del"], "31MB": ["Del"]}
        ms.remove_indel_type(types, "21MB", "Del")
        assert types == {"31MB": ["Del"]}


class TestZeroRepeatInsertionOverlapCheck:
    def test_insertions_alone_do_not_depend_on_a_loop_variable_of_other_branches(
            self, tmp_path, tsb_setup):
        """Without any deletion class, the overlap check used an unbound 'i'."""
        classes = ["N:1:Ins:C:0", "N:2:Ins:R:0"]
        rows = _simulate(tmp_path, tsb_setup, classes, 2)
        written = _classes_written(rows)
        for cls in classes:
            assert written.count(cls) == 2

    def test_overlap_window_is_the_insertion_length_not_a_stale_variable(
            self, tmp_path, tsb_setup):
        """Insertions of length 4 must keep a clear window of their own length from each other."""
        classes = ["N:4:Ins:R:0"]
        rows = _simulate(tmp_path, tsb_setup, classes, 40)
        positions = sorted(int(r[5]) for r in rows)
        assert len(positions) == 40
        gaps = [b - a for a, b in zip(positions, positions[1:])]
        assert min(gaps) >= 4, gaps


class TestTsbMaskWithoutOverlap:
    """A mask range that lies only in regions of another transcription bias has no
    intersection with the ranges of the class being simulated; the draw must be repeated
    instead of failing."""

    MASK = ("Chrom\tStart\tEnd\tProbability\n"
            "1\t0\t2999\t0.5\n"        # inside the N region only
            "1\t5000\t7999\t0.5\n")    # inside the B region only

    @pytest.mark.parametrize("seed", [7, 8, 9, 10, 11])
    def test_b_class_with_a_mask_that_also_covers_the_n_region(self, tmp_path, tsb_setup, seed):
        mask = tmp_path / "mask.tsv"
        mask.write_text(self.MASK)
        random.seed(0)
        np.random.seed(0)
        out = str(tmp_path / "out") + "/"
        os.makedirs(out)
        simulator(
            sample_names=[SAMPLE],
            mutation_tracker={"ID415": {SAMPLE: {"B:1:Del:T:0": {CHROM: 12}}}},
            chromosome_string_path=tsb_setup, tsb_ref=TSB_REF, tsb_ref_rev=TSB_REF_REV,
            simulation_number=1, seed=seed, cushion=0, output_path=out, updating=False,
            chromosomes=[CHROM], project="tsb", genome="GRCh37", bed=False, bed_file=None,
            contexts=["ID415"], overlap=False, project_path=str(tmp_path) + "/", seqInfo=False,
            log_file=str(tmp_path / "log.txt"), spacing=1, noisePoisson=False, noiseUniform=0,
            vcf=False, mask=str(mask))
        with open(out + "1_1.maf") as f:
            rows = [line.rstrip("\n").split("\t") for line in f if line.strip()]
        assert len(rows) == 12
        for row in rows:
            pos = int(row[5]) - 1
            assert 5000 <= pos <= 7999, "B mutation placed outside the part of the mask that has B bases"
