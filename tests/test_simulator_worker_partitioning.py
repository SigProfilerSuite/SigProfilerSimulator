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

GENOME = "synthtest"
CHROMOSOMES = ["1", "2", "3"]
CHROM_BYTES = bytes([1, 3] * 100)  # alternating no-bias C/T, long enough with cushion=0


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
    @pytest.mark.xfail(
        strict=True,
        reason=(
            "the per-chromosome random stream is keyed by worker/process index, which "
            "depends on cpu_count(), not by chromosome identity -- so the same seed_file "
            "gives different placements depending on how many CPUs happen to be visible"
        ),
    )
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
