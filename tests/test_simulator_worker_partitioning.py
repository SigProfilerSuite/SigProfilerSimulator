"""
Unit tests for the worker/seed partitioning done by the top-level SigProfilerSimulator()
(SigProfilerSimulator.py, the "Set-up parallelization" and vcf sample-name cleanup
sections): binning chromosomes round-robin into cpu-count-sized worker groups, and
dropping a malformed empty sample name before per-sample vcf output directories are
created. Fully synthetic ("custom" genome), no real genome reference required: the
reference-genome lookup and the CPU count are monkeypatched, so this calls the real
multiprocessing Pool with tiny synthetic chromosomes instead of mocking simulator()
itself.
Run with: pytest tests/test_simulator_worker_partitioning.py -v
"""

import os

import pytest

import SigProfilerSimulator.SigProfilerSimulator as spsmod
from SigProfilerSimulator.SigProfilerSimulator import SigProfilerSimulator
from SigProfilerSimulator.mutational_simulator import simulator

GENOME = "synthtest"
CHROMOSOMES = ["1", "2", "3"]
CHROM_BYTES = bytes([1, 3] * 100)  # alternating no-bias C/T, long enough with cushion=0

# Mirrors the tsb_ref / tsb_ref_rev encoding built in SigProfilerSimulator.py:
# byte value -> [transcriptional bias, nucleotide]. simulator() takes these as plain
# arguments rather than importing them, so tests must supply the same mapping.
TSB_REF = {0: ['N', 'A'], 1: ['N', 'C'], 2: ['N', 'G'], 3: ['N', 'T'],
           4: ['T', 'A'], 5: ['T', 'C'], 6: ['T', 'G'], 7: ['T', 'T'],
           8: ['U', 'A'], 9: ['U', 'C'], 10: ['U', 'G'], 11: ['U', 'T'],
           12: ['B', 'A'], 13: ['B', 'C'], 14: ['B', 'G'], 15: ['B', 'T'],
           16: ['N', 'N'], 17: ['T', 'N'], 18: ['U', 'N'], 19: ['B', 'N']}
TSB_REF_REV = {'N': {'A': 0, 'C': 1, 'G': 2, 'T': 3, 'N': 16},
               'T': {'A': 4, 'C': 5, 'G': 6, 'T': 7, 'N': 17},
               'U': {'A': 8, 'C': 9, 'G': 10, 'T': 11, 'N': 18},
               'B': {'A': 12, 'C': 13, 'G': 14, 'T': 15, 'N': 19}}


def _make_reference(tmp_path):
    """A synthetic 'custom' genome: chromosome byte files plus a context-distribution
    CSV with EQUAL per-chromosome probabilities, so os.listdir()'s unspecified
    ordering of the synthetic chromosomes cannot skew the expected allocation."""
    ref_dir = tmp_path / "ref"
    chrom_dir = ref_dir / "references" / "chromosomes" / "tsb" / GENOME
    chrom_dir.mkdir(parents=True)
    for chrom in CHROMOSOMES:
        (chrom_dir / (chrom + ".txt")).write_bytes(CHROM_BYTES)

    dist_dir = ref_dir / "references" / "chromosomes" / "context_distributions"
    dist_dir.mkdir(parents=True)
    prob = 1.0 / len(CHROMOSOMES)
    row = ",".join([repr(prob)] * len(CHROMOSOMES))
    header = "," + ",".join(CHROMOSOMES) + "\n"
    (dist_dir / ("context_distribution_%s_6_female.csv" % GENOME)).write_text(
        header + "C," + row + "\n" + "T," + row + "\n"
    )
    return str(chrom_dir) + "/", str(ref_dir)


def _make_catalogue(project_path, project, samples):
    """Writes a minimal SBS6 catalogue. `samples` is an ordered list of
    (name, {"C>A": n, "T>G": n}) pairs; a name of "" reproduces a malformed header
    with a blank column, as a stray tab in a real input file would."""
    sbs_dir = os.path.join(project_path, "output", "SBS")
    os.makedirs(sbs_dir, exist_ok=True)
    header = "MutationType\t" + "\t".join(name for name, _ in samples) + "\n"
    rows = [
        mut + "\t" + "\t".join(str(counts[mut]) for _, counts in samples) + "\n"
        for mut in ("C>A", "T>G")
    ]
    with open(os.path.join(sbs_dir, project + ".SBS6.all"), "w") as f:
        f.write(header)
        f.writelines(rows)


@pytest.fixture
def synthetic_genome(tmp_path, monkeypatch):
    chrom_dir, ref_dir = _make_reference(tmp_path)
    monkeypatch.setattr(spsmod.matRef, "reference_paths", lambda genome: (chrom_dir, ref_dir))
    # Forces max_seed = min(cpu_count(), len(chromosomes)) = 2 for 3 chromosomes,
    # so the round-robin binning loop wraps chrom_bin back to 0 on the 3rd one.
    monkeypatch.setattr(spsmod.mp, "cpu_count", lambda: 2)
    return str(tmp_path)


class TestWorkerWraparoundKeepsEveryChromosome:
    def test_all_chromosomes_are_simulated_despite_worker_wraparound(self, synthetic_genome):
        """3 chromosomes binned round-robin into 2 (mocked cpu_count) worker groups put
        '1' and '3' in the same worker/seed. None of the three should be silently
        dropped by that collision."""
        project_path = os.path.join(synthetic_genome, "project") + "/"
        os.makedirs(project_path)
        _make_catalogue(project_path, "demo", [("S1", {"C>A": 6, "T>G": 6})])

        SigProfilerSimulator("demo", project_path, GENOME, ["6"], simulations=1, cushion=0)

        out_dir = project_path + "output/simulations/demo_simulations_%s_6/" % GENOME
        with open(out_dir + "1.maf") as f:
            lines = [l for l in f.readlines()[1:] if l.strip()]
        chroms_seen = {l.split("\t")[4] for l in lines}
        assert chroms_seen == set(CHROMOSOMES), (
            "expected mutations on every chromosome, got %r" % chroms_seen
        )


class TestEmptySampleNameDroppedBeforeVcfOutput:
    def test_blank_catalogue_column_does_not_leak_into_vcf_output(self, synthetic_genome):
        """A catalogue header with a blank column (e.g. a stray tab) produces an "" entry
        in sample_names. With vcf=True, SigProfilerSimulator() must drop it before
        building per-sample output directories/files, leaving only the real sample."""
        project_path = os.path.join(synthetic_genome, "project") + "/"
        os.makedirs(project_path)
        _make_catalogue(
            project_path, "demo",
            [("", {"C>A": 0, "T>G": 0}), ("S1", {"C>A": 6, "T>G": 6})],
        )

        SigProfilerSimulator(
            "demo", project_path, GENOME, ["6"], simulations=1, cushion=0, vcf=True,
        )

        out_dir = project_path + "output/simulations/demo_simulations_%s_6/" % GENOME
        assert os.listdir(out_dir) == ["S1"], (
            "expected only the real sample's output directory, got %r" % os.listdir(out_dir)
        )
        assert os.path.exists(out_dir + "S1/S1_1.vcf")


class TestOutputIndependentOfCpuCount:
    def test_same_master_seed_gives_identical_output_at_any_cpu_count(self, tmp_path, monkeypatch):
        """A chromosome's simulated mutations must depend only on the seed file and the
        input, never on how many worker processes happened to run the simulation."""
        chrom_dir, ref_dir = _make_reference(tmp_path)
        seed_file = str(tmp_path / "seeds.txt")
        with open(seed_file, "w") as f:
            f.write("12345\n67890\n13579\n24680\n11111\n")

        def run(cpu_count, label):
            monkeypatch.setattr(spsmod.matRef, "reference_paths", lambda genome: (chrom_dir, ref_dir))
            monkeypatch.setattr(spsmod.mp, "cpu_count", lambda: cpu_count)
            project_path = str(tmp_path / ("proj_" + label)) + "/"
            os.makedirs(project_path)
            _make_catalogue(project_path, "demo", [("S1", {"C>A": 6, "T>G": 6})])
            SigProfilerSimulator(
                "demo", project_path, GENOME, ["6"], simulations=1, cushion=0,
                seed_file=seed_file,
            )
            out_dir = project_path + "output/simulations/demo_simulations_%s_6/" % GENOME
            with open(out_dir + "1.maf") as f:
                return [l for l in f.readlines()[1:] if l.strip()]

        one_worker = run(1, "one")
        one_worker_per_chromosome = run(len(CHROMOSOMES) + 5, "many")
        assert one_worker == one_worker_per_chromosome


class TestChromSeedsReseedsPerChromosome:
    def test_processing_two_chromosomes_together_matches_each_seeded_alone(self, tmp_path):
        """chrom_seeds reseeds fastrand/rng/prng at the top of every chromosome's own
        iteration (mutational_simulator.simulator()), so simulating two chromosomes
        together with chrom_seeds must give each chromosome exactly the same result it
        gets when simulated alone with that chromosome's seed as the plain `seed`
        argument (the pre-existing, single-seed behavior)."""
        chrom_dir = tmp_path / "chroms"
        chrom_dir.mkdir()
        (chrom_dir / "1.txt").write_bytes(CHROM_BYTES)
        (chrom_dir / "2.txt").write_bytes(CHROM_BYTES)
        chrom_dir_str = str(chrom_dir) + "/"
        tracker = {"6": {"S1": {"C>A": {"1": 3, "2": 3}, "T>G": {"1": 3, "2": 3}}}}
        seed_for = {"1": 111, "2": 222}

        def run(chromosomes, label, seed, chrom_seeds=None):
            out = str(tmp_path / ("out_" + label)) + "/"
            simulator(
                sample_names=["S1"], mutation_tracker=tracker,
                chromosome_string_path=chrom_dir_str, tsb_ref=TSB_REF, tsb_ref_rev=TSB_REF_REV,
                simulation_number=1, seed=seed, cushion=0, output_path=out,
                updating=False, chromosomes=chromosomes, project="demo", genome="GRCh37",
                bed=False, bed_file=None, contexts=["6"], overlap=False,
                project_path=str(tmp_path) + "/", seqInfo=False,
                log_file=str(tmp_path / ("log_" + label + ".txt")),
                spacing=1, noisePoisson=False, noiseUniform=0, vcf=False, mask=None,
                chrom_seeds=chrom_seeds,
            )
            return out

        # The plain `seed` passed alongside chrom_seeds below is never used (chrom_seeds
        # takes over reseeding per chromosome); it is an unrelated value on purpose.
        together = run(["1", "2"], "together", seed=999, chrom_seeds=seed_for)
        alone_1 = run(["1"], "alone1", seed=seed_for["1"])
        alone_2 = run(["2"], "alone2", seed=seed_for["2"])

        with open(together + "1_1.maf") as f:
            together_1 = f.read()
        with open(together + "1_2.maf") as f:
            together_2 = f.read()
        with open(alone_1 + "1_1.maf") as f:
            alone_1_content = f.read()
        with open(alone_2 + "1_2.maf") as f:
            alone_2_content = f.read()

        assert together_1 == alone_1_content
        assert together_2 == alone_2_content
