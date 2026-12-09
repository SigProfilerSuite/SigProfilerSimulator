"""
Characterization tests for simulator() codepaths that had no unit-test coverage:
the insertion-counter bookkeeping for the non-TSB and ID415 TSB INDEL branches
(sim == 6 and sim == 9), the 0-repeat insertion loop's budget giveup, and the
BED coordinate remap for substitution/DBS contexts (sim in 1, 2, 3, 5).

These tests pin down TODAY's actual behavior, including the bugs: a couple of
them expect an uncaught KeyError, and one expects a requested mutation to be
silently dropped. They do not fix anything.

Synthetic chromosomes only; no genome reference required. The ID415 branch
loads a transcription-bias BED file through SigProfilerMatrixGenerator's
reference_paths(), which is monkeypatched to a tests-local fixture instead of
an installed genome (same pattern as tests/test_simulator_tsb_indels.py).

Run with: pytest tests/test_simulator_placement_failures.py -v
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


# ─── sim == 6: the Ins counter decrement can look up a key that was never
#     registered ────────────────────────────────────────────────────────────

class TestInsertionCounterKeyMismatch:
    def test_double_digit_repeat_count_raises_keyerror(self, tmp_path):
        """complete_indel is rebuilt from mainType_ins by slicing out single
        characters. A homopolymer run long enough to saturate the repeat
        count at 10 (5 forward + 5 reverse) makes that count two digits, so
        the rebuilt key ("1:Ins:C:1") does not match what was actually
        registered ("1:Ins:C:11"). The decrement KeyErrors, and the very
        next line re-indexes the same missing key again, so the exception
        propagates out of simulator() uncaught."""
        chrom_dir = tmp_path / "chroms"
        chrom_dir.mkdir()
        (chrom_dir / "1.txt").write_bytes(bytes([1]) * 100)  # all 'C'
        mutation_tracker = {"ID": {"S1": {"1:Ins:C:11": {"1": 1}}}}

        with pytest.raises(KeyError):
            simulator(
                sample_names=["S1"], mutation_tracker=mutation_tracker,
                chromosome_string_path=str(chrom_dir) + "/", tsb_ref=TSB_REF, tsb_ref_rev=TSB_REF_REV,
                simulation_number=1, seed=7, cushion=0, output_path=str(tmp_path / "out") + "/",
                updating=False, chromosomes=["1"], project="keymismatch", genome="GRCh37",
                bed=False, bed_file=None, contexts=["ID"], overlap=False,
                project_path=str(tmp_path) + "/", seqInfo=False, log_file=str(tmp_path / "log.txt"),
                spacing=1, noisePoisson=False, noiseUniform=0, vcf=False, mask=None,
            )

    def test_two_classes_sharing_a_key_removes_only_the_consumed_one(self, tmp_path):
        """An Ins class and a Del class that land on the identical
        (length, repeat, subtype) indel_types key share one list of pending
        kinds at that key. Consuming the Ins must drop only its own entry
        from the list ('del ...[0]'), not the whole key -- otherwise the
        Del class would silently lose its own chance to be placed too."""
        chrom_dir = tmp_path / "chroms2"
        chrom_dir.mkdir()
        (chrom_dir / "1.txt").write_bytes(bytes([1, 1, 3]) * 100)  # "CCT" repeated
        mutation_tracker = {"ID": {"S1": {"1:Ins:C:2": {"1": 1}, "1:Del:C:2": {"1": 1}}}}
        out = str(tmp_path / "out2") + "/"

        simulator(
            sample_names=["S1"], mutation_tracker=mutation_tracker,
            chromosome_string_path=str(chrom_dir) + "/", tsb_ref=TSB_REF, tsb_ref_rev=TSB_REF_REV,
            simulation_number=1, seed=7, cushion=0, output_path=out,
            updating=False, chromosomes=["1"], project="sharedkey", genome="GRCh37",
            bed=False, bed_file=None, contexts=["ID"], overlap=False,
            project_path=str(tmp_path) + "/", seqInfo=False, log_file=str(tmp_path / "log2.txt"),
            spacing=1, noisePoisson=False, noiseUniform=0, vcf=False, mask=None,
        )

        with open(out + "1_1.maf") as f:
            rows = [l.rstrip("\n").split("\t") for l in f if l.strip()]
        classes = [r[-1] for r in rows]
        assert classes.count("1:Ins:C:2") == 1, classes


# ─── sim == 6, 0-repeat insertion loop: a budget giveup drops the request
#     silently, with no error and no output ─────────────────────────────────

class TestZeroRepeatInsertionGiveup:
    def test_unresolvable_subtype_exhausts_the_budget_with_no_output(self, tmp_path):
        """A chromosome made entirely of a tsb_ref code whose nucleotide is
        'N' can never resolve the T/C subtype this loop needs, so every draw
        breaks out immediately. After the whole 1,000,000-draw budget is
        spent this way, the loop clears both indel_types_O and
        mutationsCount, and simulator() returns normally having placed
        nothing: the requested insertion is dropped without any error or
        shortfall being reported."""
        chrom_dir = tmp_path / "chroms3"
        chrom_dir.mkdir()
        (chrom_dir / "1.txt").write_bytes(bytes([16]) * 50)  # tsb_ref[16] -> ['N', 'N']
        mutation_tracker = {"ID": {"S1": {"1:Ins:T:0": {"1": 1}}}}
        out = str(tmp_path / "out3") + "/"

        simulator(
            sample_names=["S1"], mutation_tracker=mutation_tracker,
            chromosome_string_path=str(chrom_dir) + "/", tsb_ref=TSB_REF, tsb_ref_rev=TSB_REF_REV,
            simulation_number=1, seed=7, cushion=0, output_path=out,
            updating=False, chromosomes=["1"], project="giveup", genome="GRCh37",
            bed=False, bed_file=None, contexts=["ID"], overlap=False,
            project_path=str(tmp_path) + "/", seqInfo=False, log_file=str(tmp_path / "log3.txt"),
            spacing=1, noisePoisson=False, noiseUniform=0, vcf=False, mask=None,
        )

        out_file = out + "1_1.maf"
        rows = []
        if os.path.exists(out_file):
            with open(out_file) as f:
                rows = [l for l in f if l.strip()]
        assert rows == [], (
            "expected the requested 0-repeat insertion to be silently dropped "
            "(today's behavior), got rows: %r" % rows
        )


# ─── sim == 9 (ID415 TSB branch): the same Ins-counter key mismatch, reached
#     through transcription-bias bookkeeping instead ───────────────────────

@pytest.fixture
def tsb_homopolymer(tmp_path, monkeypatch):
    """A tests-local tsb_BED fixture (no installed genome reference): a
    single 'N'-bias region spanning a homopolymer-C chromosome, so any
    drawn position gives a saturated (>= 10) repeat count."""
    chrom_dir = tmp_path / "chroms4"
    chrom_dir.mkdir()
    (chrom_dir / "1.txt").write_bytes(bytes([1]) * 100)  # all 'C', bias 'N'
    ref_dir = tmp_path / "ref4"
    tsb_dir = ref_dir / "references" / "chromosomes" / "tsb_BED" / "GRCh37"
    tsb_dir.mkdir(parents=True)
    (tsb_dir / "1_BED_TSB.txt").write_text("chrom\tstart\tend\tbias\n1\t0\t100\t0\n")
    path = str(chrom_dir) + "/"
    monkeypatch.setattr(ms.matRef, "reference_paths", lambda genome: (path, str(ref_dir)))
    return path


class TestTsbInsertionCounterKeyMismatch:
    def test_double_digit_repeat_count_raises_keyerror(self, tmp_path, tsb_homopolymer):
        """Same defect as the non-TSB Ins branch (sim == 6), reached through
        the ID415 TSB branch (sim == 9): a repeat count >= 10 truncates to a
        single character when complete_indel is rebuilt, the decrement
        KeyErrors, and the next line re-indexes the same missing key again,
        so the exception is never actually caught."""
        mutation_tracker = {"ID415": {"S1": {"N:1:Ins:C:11": {"1": 1}}}}

        with pytest.raises(KeyError):
            simulator(
                sample_names=["S1"], mutation_tracker=mutation_tracker,
                chromosome_string_path=tsb_homopolymer, tsb_ref=TSB_REF, tsb_ref_rev=TSB_REF_REV,
                simulation_number=1, seed=7, cushion=0, output_path=str(tmp_path / "out4") + "/",
                updating=False, chromosomes=["1"], project="tsbkeymismatch", genome="GRCh37",
                bed=False, bed_file=None, contexts=["ID415"], overlap=False,
                project_path=str(tmp_path) + "/", seqInfo=False, log_file=str(tmp_path / "log4.txt"),
                spacing=1, noisePoisson=False, noiseUniform=0, vcf=False, mask=None,
            )


# ─── sim in (1, 2, 3, 5): bed=True must remap the drawn index through
#     chrom_range to get the real chromosome coordinate ────────────────────

class TestSnvBedCoordinateRemap:
    def test_snv_positions_land_inside_the_bed_region(self, tmp_path):
        """With bed=True, the index fastrand draws is an index into
        chrom_range, not a chromosome coordinate by itself; without the
        remap a mutation could land anywhere on the chromosome instead of
        inside the requested BED region."""
        chrom_dir = tmp_path / "chroms5"
        chrom_dir.mkdir()
        rng = random.Random(1)
        (chrom_dir / "1.txt").write_bytes(bytes(rng.randint(0, 3) for _ in range(5000)))
        bed_file = tmp_path / "regions5.bed"
        bed_file.write_text("1\t2000\t2600\n")
        out = str(tmp_path / "out5") + "/"

        random.seed(0)
        np.random.seed(0)
        simulator(
            sample_names=["S1"], mutation_tracker={"6": {"S1": {"C>A": {"1": 5}}}},
            chromosome_string_path=str(chrom_dir) + "/", tsb_ref=TSB_REF, tsb_ref_rev=TSB_REF_REV,
            simulation_number=1, seed=7, cushion=0, output_path=out,
            updating=False, chromosomes=["1"], project="bedsnv", genome="GRCh37",
            bed=True, bed_file=str(bed_file), contexts=["6"], overlap=False,
            project_path=str(tmp_path) + "/", seqInfo=False, log_file=str(tmp_path / "log5.txt"),
            spacing=1, noisePoisson=False, noiseUniform=0, vcf=False, mask=None,
        )

        with open(out + "1_1.maf") as f:
            rows = [l.rstrip("\n").split("\t") for l in f if l.strip()]
        assert rows, "expected at least one simulated SNV"
        for row in rows:
            pos = int(row[5]) - 1  # MAF Start_position is the anchor position + 1
            assert 2000 <= pos <= 2600, "SNV at %d landed outside the BED region" % pos
