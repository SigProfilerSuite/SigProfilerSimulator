"""
Integration tests for simulated indels (ID83): round trip simulator -> SigProfilerMatrixGenerator.

The input indels are synthetic and built from the installed GRCh37 reference, so every
REF/ALT is consistent with the genome (no real data). The simulated MAF is passed back
through SigProfilerMatrixGenerator, which discards a mutation whose reference base does
not match the chromosome position. Require the GRCh37 genome; skipped otherwise.
"""

import glob
import os
import random
import re
import shutil
import tempfile

import pytest

from SigProfilerMatrixGenerator.scripts import MutationMatrixGenerator as matRef
from SigProfilerMatrixGenerator.scripts import SigProfilerMatrixGeneratorFunc as matGen
from SigProfilerSimulator.SigProfilerSimulator import SigProfilerSimulator

from test_integration import BED_PATH, GENOME, PROJECT, grch37

N_INDELS = 30
SIMULATIONS = 1
BED_RANGES = [("1", 15800000, 15900000), ("1", 20400000, 20550000)]


def _base(chrom_bytes, pos):
    """Reference base at 1-based position pos (tsb bytes encode the base in value % 4)."""
    value = chrom_bytes[pos - 1]
    return "ACGT"[value % 4] if value < 16 else "N"


def _write_indel_vcf(path, ranges, n, seed):
    chrom_path, _ = matRef.reference_paths(GENOME)
    data = {}
    for chrom, _, _ in ranges:
        if chrom not in data:
            with open(os.path.join(chrom_path, chrom + ".txt"), "rb") as f:
                data[chrom] = f.read()
    rng = random.Random(seed)
    rows = []
    while len(rows) < n:
        chrom, start, end = rng.choice(ranges)
        pos = rng.randint(start, end - 10)
        window = [_base(data[chrom], pos + i) for i in range(6)]
        if "N" in window:
            continue
        size = rng.randint(1, 4)
        if rng.random() < 0.5:
            ref = "".join(window[: size + 1])
            alt = window[0]
        else:
            ref = window[0]
            alt = window[0] + "".join(rng.choice("ACGT") for _ in range(size))
        rows.append((chrom, pos, ref, alt))
    rows.sort(key=lambda r: (r[0], r[1]))
    with open(path, "w") as f:
        f.write("##fileformat=VCFv4.1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for chrom, pos, ref, alt in rows:
            f.write("%s\t%d\t.\t%s\t%s\t.\tPASS\t.\n" % (chrom, pos, ref, alt))


def _skipped_by_matgen(project_dir):
    """Number of mutations SPMG dropped because REF did not match the reference."""
    skipped = 0
    for log in glob.glob(project_dir + "output/logs/*.out"):
        with open(log, errors="ignore") as f:
            skipped += len(re.findall("does not match", f.read()))
    return skipped


def _new_project(ranges, seed=3):
    project_path = tempfile.mkdtemp() + "/"
    os.makedirs(project_path + "input/")
    _write_indel_vcf(project_path + "input/indels.vcf", ranges, N_INDELS, seed)
    return project_path


def _matgen_roundtrip(maf):
    """Pass one simulated MAF through SPMG; return the number of dropped mutations."""
    sim_dir = tempfile.mkdtemp() + "/"
    try:
        shutil.copy(maf, sim_dir)
        matGen.SigProfilerMatrixGeneratorFunc(PROJECT, GENOME, sim_dir, plot=False)
        return _skipped_by_matgen(sim_dir)
    finally:
        shutil.rmtree(sim_dir, ignore_errors=True)


def _maf_rows(maf):
    with open(maf) as f:
        return [line for line in f.read().splitlines()[1:] if line.strip()]


@grch37
class TestIndelRoundTripGenome:
    def test_simulated_indels_are_accepted_by_matrix_generator(self):
        ranges = [("1", 10000000, 60000000), ("2", 10000000, 60000000)]
        project_path = _new_project(ranges)
        try:
            matGen.SigProfilerMatrixGeneratorFunc(PROJECT, GENOME, project_path, plot=False)
            SigProfilerSimulator(PROJECT, project_path, GENOME, ["ID"],
                                 simulations=SIMULATIONS, chrom_based=True)
            maf = (f"{project_path}output/simulations/"
                   f"{PROJECT}_simulations_{GENOME}_ID/1.maf")
            assert len(_maf_rows(maf)) == N_INDELS
            assert _matgen_roundtrip(maf) == 0
        finally:
            shutil.rmtree(project_path, ignore_errors=True)


@grch37
class TestIndelBedMode:
    def test_bed_file_with_id_context_simulates_and_round_trips(self):
        project_path = _new_project(BED_RANGES)
        try:
            matGen.SigProfilerMatrixGeneratorFunc(PROJECT, GENOME, project_path,
                                                  plot=False, bed_file=BED_PATH)
            SigProfilerSimulator(PROJECT, project_path, GENOME, ["ID"],
                                 simulations=SIMULATIONS, bed_file=BED_PATH,
                                 chrom_based=True)
            maf = (f"{project_path}output/simulations/"
                   f"{PROJECT}_simulations_{GENOME}_ID_BED/1.maf")
            rows = _maf_rows(maf)
            assert len(rows) == N_INDELS
            assert _matgen_roundtrip(maf) == 0
        finally:
            shutil.rmtree(project_path, ignore_errors=True)
