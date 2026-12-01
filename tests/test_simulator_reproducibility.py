"""
Reproducibility of simulator(): the same seed must give the same output whatever the global
random/numpy state, the PYTHONHASHSEED and the order of earlier work in the process.

Every scenario runs simulator() on a synthetic chromosome (and synthetic transcription-bias
ranges and mask), so no genome reference is needed. The simulator draws from fastrand (seeded
from `seed`) and from local numpy/random generators derived from the same seed; any draw
from the global random or numpy.random state breaks these tests.
Run with: pytest tests/test_simulator_reproducibility.py -v
"""

import hashlib
import os
import random
import subprocess
import sys

import numpy as np
import pytest

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(TESTS_DIR, ".."))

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
CHROM_LENGTH = 9000
# Transcription-bias ranges [start, end, bias code]: N (0), B (3), N (0)
RANGES = [(0, 4500, 0), (4500, 8500, 3), (8500, CHROM_LENGTH, 0)]
MASK = ("Chrom\tStart\tEnd\tProbability\n"
        "1\t0\t2999\t0.2\n"
        "1\t3000\t5999\t0.5\n"
        "1\t6000\t8999\t0.3\n")

# name -> (context, tracker for chromosome 1, uses the mask, needs the TSB reference)
SCENARIOS = {
    "sbs_default": ("6", {"C>A": 6, "T>G": 6}, False, False),
    "sbs_mask": ("6", {"C>A": 6, "T>G": 6}, True, False),
    "id_default": ("ID", {"1:Del:C:0": 4, "1:Ins:T:0": 4, "2:Ins:R:0": 3, "2:Del:R:1": 2}, False, False),
    "id_mask": ("ID", {"1:Del:C:0": 4, "1:Ins:T:0": 4, "2:Ins:R:0": 3}, True, False),
    "id415_default": ("ID415", {"N:1:Del:C:0": 3, "B:1:Del:T:0": 3, "N:1:Ins:C:0": 3, "N:1:Ins:T:0": 3,
                                "B:1:Ins:C:0": 3, "N:2:Ins:R:0": 3}, False, True),
    "id415_mask": ("ID415", {"N:1:Del:C:0": 3, "B:1:Del:T:0": 3, "N:1:Ins:C:0": 3, "N:1:Ins:T:0": 3,
                             "B:1:Ins:C:0": 3, "N:2:Ins:R:0": 3}, True, True),
}


def make_workspace(root):
    """Writes the synthetic chromosome, bias ranges and mask under root; returns the paths."""
    rng = random.Random(1)

    def byte(i):
        bias = next(b for s, e, b in RANGES if s <= i < e)
        return rng.randint(0, 3) if bias == 0 else rng.randint(12, 15)

    chrom_dir = os.path.join(root, "chroms")
    os.makedirs(chrom_dir)
    with open(os.path.join(chrom_dir, CHROM + ".txt"), "wb") as f:
        f.write(bytes(byte(i) for i in range(CHROM_LENGTH)))
    ref_dir = os.path.join(root, "ref")
    tsb_dir = os.path.join(ref_dir, "references", "chromosomes", "tsb_BED", "GRCh37")
    os.makedirs(tsb_dir)
    with open(os.path.join(tsb_dir, CHROM + "_BED_TSB.txt"), "w") as f:
        f.write("chrom\tstart\tend\tbias\n")
        for s, e, b in RANGES:
            f.write("%s\t%d\t%d\t%d\n" % (CHROM, s, e, b))
    mask_file = os.path.join(root, "mask.tsv")
    with open(mask_file, "w") as f:
        f.write(MASK)
    return chrom_dir + "/", ref_dir, mask_file


def run_scenario(root, name, seed):
    """Runs one scenario (two simulations) in a fresh output folder; returns the text of its MAF files."""
    context, counts, use_mask, _ = SCENARIOS[name]
    chrom_dir, _, mask_file = make_workspace_paths(root)
    out = os.path.join(root, "out_%s_%d_%d" % (name, seed, len(os.listdir(root)))) + "/"
    os.makedirs(out)
    tracker = {context: {"S1": {k: {CHROM: n} for k, n in counts.items()}}}
    simulator(
        sample_names=["S1"], mutation_tracker=tracker, chromosome_string_path=chrom_dir,
        tsb_ref=TSB_REF, tsb_ref_rev=TSB_REF_REV, simulation_number=2, seed=seed, cushion=0,
        output_path=out, updating=False, chromosomes=[CHROM], project="repro",
        genome="GRCh37", bed=False, bed_file=None, contexts=[context], overlap=False,
        project_path=root + "/", seqInfo=False, log_file=os.path.join(root, "log_%s.txt" % name),
        spacing=1, noisePoisson=False, noiseUniform=0, vcf=False,
        mask=mask_file if use_mask else None,
    )
    texts = []
    for fname in sorted(os.listdir(out)):
        with open(os.path.join(out, fname)) as f:
            texts.append(fname.split("_")[0] + "\n" + f.read())
    return "".join(texts)


def make_workspace_paths(root):
    return (os.path.join(root, "chroms") + "/", os.path.join(root, "ref"), os.path.join(root, "mask.tsv"))


def disturb_global_state(state):
    """Gives random and numpy.random a state that depends on `state` and consumes some numbers."""
    random.seed(state)
    np.random.seed(state)
    for _ in range(state % 7 + 3):
        random.random()
        np.random.random()


@pytest.fixture
def workspace(tmp_path, monkeypatch):
    root = str(tmp_path)
    _, ref_dir, _ = make_workspace(root)
    monkeypatch.setattr(ms.matRef, "reference_paths",
                        lambda genome: (os.path.join(root, "chroms") + "/", ref_dir))
    return root


@pytest.mark.parametrize("name", sorted(SCENARIOS))
class TestSameSeedSameOutput:
    def test_the_output_does_not_depend_on_the_global_random_state(self, workspace, name):
        outputs = []
        for state in (1, 2, 3):
            disturb_global_state(state)
            outputs.append(run_scenario(workspace, name, seed=7))
        assert outputs[0].count("\n") > 3, "the scenario produced no mutations"
        assert outputs[0] == outputs[1] == outputs[2]

    def test_a_different_seed_gives_a_different_output(self, workspace, name):
        disturb_global_state(1)
        first = run_scenario(workspace, name, seed=7)
        disturb_global_state(1)
        second = run_scenario(workspace, name, seed=8)
        assert first != second

    def test_the_global_random_state_is_left_untouched(self, workspace, name):
        random.seed(5)
        np.random.seed(5)
        python_state, numpy_state = random.getstate(), np.random.get_state()
        run_scenario(workspace, name, seed=7)
        assert random.getstate() == python_state
        after = np.random.get_state()
        assert after[0] == numpy_state[0] and after[2:] == numpy_state[2:]
        assert np.array_equal(after[1], numpy_state[1])


SUBPROCESS_CODE = """
import hashlib, os, sys, tempfile
sys.path.insert(0, {tests!r})
import test_simulator_reproducibility as T
root = tempfile.mkdtemp()
_, ref_dir, _ = T.make_workspace(root)
T.ms.matRef.reference_paths = lambda genome: (os.path.join(root, "chroms") + "/", ref_dir)
T.disturb_global_state({state})
print(hashlib.sha256(T.run_scenario(root, {name!r}, seed=7).encode()).hexdigest())
"""


@pytest.mark.parametrize("name", sorted(SCENARIOS))
def test_the_output_is_the_same_across_processes_and_hash_seeds(name, tmp_path):
    digests = set()
    for hash_seed, state in (("0", 1), ("1", 2), ("2", 3), ("random", 4)):
        # PYTHONHASHSEED must reach the child, so no -I; running from an empty folder keeps the
        # current directory out of its import path (python -P exists only from Python 3.11).
        env = dict(os.environ, PYTHONHASHSEED=hash_seed)
        run = subprocess.run(
            [sys.executable, "-c", SUBPROCESS_CODE.format(tests=TESTS_DIR, state=state, name=name)],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True, env=env,
            cwd=str(tmp_path))
        assert run.returncode == 0, run.stderr[-800:]
        digests.add(run.stdout.strip().splitlines()[-1])
    assert len(digests) == 1, "the output changes with PYTHONHASHSEED or with the process state"
