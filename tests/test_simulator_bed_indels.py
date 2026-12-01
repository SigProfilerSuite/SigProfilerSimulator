"""
Unit tests: with a BED file (or exome), simulated indels must fall inside the regions.

Insertions with 0 repeats and insertions by microhomology drew a position index and used
it as a coordinate instead of looking it up in the BED ranges, so they landed almost
anywhere on the chromosome. Synthetic data only; no genome reference required.
Run with: pytest tests/test_simulator_bed_indels.py -v
"""

import os
import random
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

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
REGIONS = [(2000, 2600), (6000, 6600)]  # BED ranges (0-based start, end) inside a 9000 bp chromosome

CLASSES = {
    "insertions_0_repeats": ["1:Ins:C:0", "1:Ins:T:0", "2:Ins:R:0", "3:Ins:R:0"],
    # a deletion class is included because the microhomology branch reads a variable
    # that the deletion branch defines
    "insertions_microhomology": ["1:Del:C:0", "2:Ins:M:1", "3:Ins:M:1", "3:Ins:M:2", "4:Ins:M:1"],
    "deletions": ["1:Del:C:0", "1:Del:T:0", "2:Del:R:0"],
}


@pytest.fixture
def setup(tmp_path):
    rng = random.Random(1)
    d = tmp_path / "chroms"
    d.mkdir()
    (d / (CHROM + ".txt")).write_bytes(bytes(rng.randint(0, 3) for _ in range(9000)))
    bed = tmp_path / "regions.bed"
    bed.write_text("".join("%s\t%d\t%d\n" % (CHROM, s, e) for s, e in REGIONS))
    return str(d) + "/", str(bed)


@pytest.mark.parametrize("group", sorted(CLASSES))
def test_simulated_indels_fall_inside_the_bed_regions(tmp_path, setup, group):
    chrom_dir, bed_file = setup
    random.seed(0)
    np.random.seed(0)
    out = str(tmp_path / "out") + "/"
    tracker = {"ID": {SAMPLE: {k: {CHROM: 3} for k in CLASSES[group]}}}
    simulator(
        sample_names=[SAMPLE], mutation_tracker=tracker, chromosome_string_path=chrom_dir,
        tsb_ref=TSB_REF, tsb_ref_rev=TSB_REF_REV, simulation_number=1, seed=7, cushion=0,
        output_path=out, updating=False, chromosomes=[CHROM], project="bed",
        genome="GRCh37", bed=True, bed_file=bed_file, contexts=["ID"], overlap=False,
        project_path=str(tmp_path) + "/", seqInfo=False, log_file=str(tmp_path / "log.txt"),
        spacing=1, noisePoisson=False, noiseUniform=0, vcf=False, mask=None,
    )
    with open(out + "1_" + CHROM + ".maf") as f:
        rows = [l.rstrip("\n").split("\t") for l in f if l.strip()]
    assert rows, "the simulator produced no indels"
    for row in rows:
        pos = int(row[5]) - 1  # MAF Start_position is the anchor position + 1
        assert any(s <= pos <= e for s, e in REGIONS), \
            "%s placed at %d, outside %r" % (row[-1], pos, REGIONS)


def _simulate(tmp_path, chrom_dir, bed_file, classes, cushion):
    random.seed(0)
    np.random.seed(0)
    out = str(tmp_path / "out_cushion") + "/"
    tracker = {"ID": {SAMPLE: {k: {CHROM: 3} for k in classes}}}
    simulator(
        sample_names=[SAMPLE], mutation_tracker=tracker, chromosome_string_path=chrom_dir,
        tsb_ref=TSB_REF, tsb_ref_rev=TSB_REF_REV, simulation_number=1, seed=7, cushion=cushion,
        output_path=out, updating=False, chromosomes=[CHROM], project="bed",
        genome="GRCh37", bed=True, bed_file=bed_file, contexts=["ID"], overlap=False,
        project_path=str(tmp_path) + "/", seqInfo=False, log_file=str(tmp_path / "log_c.txt"),
        spacing=1, noisePoisson=False, noiseUniform=0, vcf=False, mask=None,
    )
    with open(out + "1_" + CHROM + ".maf") as f:
        return [l.rstrip("\n").split("\t") for l in f if l.strip()]


class TestCushionInSimulator:
    """The cushion extends the regions (SPMG definition): [start - cushion, end + cushion]."""

    def test_short_region_with_the_default_cushion_still_receives_mutations(self, tmp_path, setup):
        chrom_dir, _ = setup
        bed = tmp_path / "short.bed"
        bed.write_text("%s\t%d\t%d\n" % (CHROM, 3000, 3120))  # exome-sized bait (120 bp)
        rows = _simulate(tmp_path, chrom_dir, str(bed), CLASSES["deletions"], cushion=100)
        assert rows, "a 120 bp region with cushion=100 must not leave the simulator without positions"
        for row in rows:
            pos = int(row[5]) - 1
            assert 3000 - 100 <= pos <= 3120 + 100

    def test_region_next_to_the_chromosome_end_does_not_overflow(self, tmp_path, setup):
        chrom_dir, _ = setup
        bed = tmp_path / "end.bed"
        bed.write_text("%s\t%d\t%d\n" % (CHROM, 8900, 8990))  # the chromosome has 9000 bases
        rows = _simulate(tmp_path, chrom_dir, str(bed), CLASSES["deletions"], cushion=100)
        assert rows
        assert all(int(row[5]) - 1 < 9000 for row in rows)
