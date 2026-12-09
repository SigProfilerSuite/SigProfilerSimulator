"""
Unit tests for the Start/End_position written in the MAF output of simulated indels.

SigProfilerMatrixGenerator reads indels from a MAF as ``start = Start_position - 1``
(convert_input_to_simple_files.py), so a MAF row for an indel anchored at VCF position
POS must have ``Start_position == End_position == POS + 1``. Each test runs
``simulator()`` twice on the same synthetic chromosome and seed, once with vcf=True
(anchor position) and once with vcf=False (MAF), and compares the rows pairwise.

Synthetic data only; no genome reference required.
Run with: pytest tests/test_simulator_indel_maf_coordinates.py -v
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
# Large enough that a rare motif -- a length-4 repeat observed exactly twice,
# among the many indel classes _id83_classes() requests -- actually occurs
# somewhere on this random chromosome instead of only by luck.
CHROM_LENGTH = 40000
N_REGION_END = 20000  # [0, N_REGION_END) untranscribed (N, bytes 0-3); the rest bidirectional (B, bytes 12-15)


def _id83_classes():
    """Non-TSB (context 'ID') classes: single-base, repeat and microhomology indels."""
    classes = []
    for n in range(0, 4):
        for base in "CT":
            classes += ["1:Del:%s:%d" % (base, n), "1:Ins:%s:%d" % (base, n)]
    for length in (2, 3, 4):
        for n in range(0, 3):
            classes += ["%d:Del:R:%d" % (length, n), "%d:Ins:R:%d" % (length, n)]
    classes += ["2:Ins:M:1", "3:Ins:M:1", "3:Ins:M:2", "4:Ins:M:1", "4:Ins:M:2",
                "4:Ins:M:3", "5:Ins:M:1", "5:Ins:M:2"]
    classes += ["2:Del:M:1", "3:Del:M:1", "3:Del:M:2", "4:Del:M:1", "4:Del:M:2", "5:Del:M:1"]
    return classes


# Each TSB group exercises a different output branch of simulator(); the group
# with single-base deletions also makes the loop variable of the insertion branch exist.
TSB_GROUPS = {
    "single_base": ["N:1:Del:C:0", "N:1:Ins:C:0", "N:1:Ins:T:0",
                    "B:1:Del:T:0", "B:1:Ins:C:0", "N:2:Ins:R:0"],
    "repeats": ["B:1:Del:C:0", "N:2:Ins:R:1", "B:2:Ins:R:1", "N:3:Ins:R:1",
                "N:2:Del:R:1", "B:2:Del:R:1"],
    "microhomology": ["N:1:Del:C:0", "N:2:Del:M:1", "N:3:Del:M:1", "N:3:Del:M:2",
                      "N:4:Del:M:1", "N:4:Del:M:2", "N:4:Del:M:3", "B:3:Del:M:1",
                      "B:3:Del:M:2"],
}


@pytest.fixture
def chrom_dir(tmp_path):
    """Random synthetic chromosome '1'; the first part carries N bytes, the rest B bytes."""
    rng = random.Random(1)
    seq = bytes(rng.randint(0, 3) if i < N_REGION_END else rng.randint(12, 15)
                for i in range(CHROM_LENGTH))
    d = tmp_path / "chroms"
    d.mkdir()
    (d / (CHROM + ".txt")).write_bytes(seq)
    return str(d) + "/"


@pytest.fixture
def tsb_reference(tmp_path, chrom_dir, monkeypatch):
    """Synthetic transcription-bias ranges, served in place of SPMG's reference files."""
    ref_dir = tmp_path / "ref"
    tsb_dir = ref_dir / "references" / "chromosomes" / "tsb_BED" / "GRCh37"
    tsb_dir.mkdir(parents=True)
    (tsb_dir / (CHROM + "_BED_TSB.txt")).write_text(
        "chrom\tstart\tend\tbias\n"
        "%s\t0\t%d\t0\n" % (CHROM, N_REGION_END)
        + "%s\t%d\t%d\t3\n" % (CHROM, N_REGION_END, CHROM_LENGTH)
    )
    monkeypatch.setattr(ms.matRef, "reference_paths",
                        lambda genome: (chrom_dir, str(ref_dir)))


def _run(tmp_path, chrom_dir, context, classes, vcf):
    # The simulator still draws some values from the global generators; fixing them
    # makes both runs place the same events so that rows can be compared pairwise.
    random.seed(0)
    np.random.seed(0)
    label = "vcf" if vcf else "maf"
    out = str(tmp_path / ("out_" + label)) + "/"
    os.makedirs(out + (SAMPLE + "/" if vcf else ""), exist_ok=True)
    tracker = {context: {SAMPLE: {k: {CHROM: 2} for k in classes}}}
    simulator(
        sample_names=[SAMPLE], mutation_tracker=tracker, chromosome_string_path=chrom_dir,
        tsb_ref=TSB_REF, tsb_ref_rev=TSB_REF_REV, simulation_number=1, seed=7, cushion=0,
        output_path=out, updating=False, chromosomes=[CHROM], project="coord",
        genome="GRCh37", bed=False, bed_file=None, contexts=[context], overlap=False,
        project_path=str(tmp_path) + "/", seqInfo=False,
        log_file=str(tmp_path / ("log_" + label + ".txt")), spacing=1,
        noisePoisson=False, noiseUniform=0, vcf=vcf, mask=None,
    )
    path = out + (SAMPLE + "/" + SAMPLE + "_1_" + CHROM + ".vcf" if vcf else "1_" + CHROM + ".maf")
    with open(path) as f:
        return [line.rstrip("\n").split("\t") for line in f if line.strip()]


def _assert_maf_is_vcf_plus_one(tmp_path, chrom_dir, context, classes):
    vcf_rows = _run(tmp_path, chrom_dir, context, classes, vcf=True)
    maf_rows = _run(tmp_path, chrom_dir, context, classes, vcf=False)
    assert vcf_rows, "the simulator produced no indels"
    assert len(maf_rows) == len(vcf_rows)
    for maf, vcf in zip(maf_rows, vcf_rows):
        start, end, pos = int(maf[5]), int(maf[6]), int(vcf[1])
        assert start == pos + 1, "MAF Start_position %d, VCF POS %d (%s)" % (start, pos, maf[-1])
        assert end == start


class TestIndelMafCoordinatesDefaultContext:
    def test_maf_start_and_end_are_vcf_position_plus_one(self, tmp_path, chrom_dir):
        _assert_maf_is_vcf_plus_one(tmp_path, chrom_dir, "ID", _id83_classes())


class TestIndelMafCoordinatesTSBContext:
    @pytest.mark.parametrize("group", sorted(TSB_GROUPS))
    def test_maf_start_and_end_are_vcf_position_plus_one(
            self, tmp_path, chrom_dir, tsb_reference, group):
        _assert_maf_is_vcf_plus_one(tmp_path, chrom_dir, "ID415", TSB_GROUPS[group])
