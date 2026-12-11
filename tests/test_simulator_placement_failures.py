"""
Tests for simulator() codepaths around the insertion-counter bookkeeping for
the non-TSB and ID415 TSB INDEL branches (sim == 6 and sim == 9), the
0-repeat insertion loop's budget giveup, and the BED coordinate remap for
substitution/DBS contexts (sim in 1, 2, 3, 5).

simulator() now tracks, per sample/chromosome/simulation/context, how many of
the requested mutations were actually placed; if any give-up path abandons a
mutation instead of placing it, simulator() raises a RuntimeError naming the
shortfall instead of silently finishing with fewer mutations than requested.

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


# ─── sim == 6: the Ins counter decrement must find the key it registered ───

class TestInsertionCounterKeyMismatch:
    def test_double_digit_repeat_count_is_placed_correctly(self, tmp_path):
        """complete_indel is rebuilt from the same (i, repeat count, subtype)
        values used to register the mutation, not by slicing characters out
        of a concatenated string. A homopolymer run long enough to saturate
        the repeat count at 10 (5 forward + 5 reverse) makes that count two
        digits ("1:Ins:C:11"); the rebuilt key must still match exactly, so
        the decrement finds it and the mutation is placed with no error."""
        chrom_dir = tmp_path / "chroms"
        chrom_dir.mkdir()
        (chrom_dir / "1.txt").write_bytes(bytes([1]) * 100)  # all 'C'
        mutation_tracker = {"ID": {"S1": {"1:Ins:C:11": {"1": 1}}}}
        out = str(tmp_path / "out") + "/"

        simulator(
            sample_names=["S1"], mutation_tracker=mutation_tracker,
            chromosome_string_path=str(chrom_dir) + "/", tsb_ref=TSB_REF, tsb_ref_rev=TSB_REF_REV,
            simulation_number=1, seed=7, cushion=0, output_path=out,
            updating=False, chromosomes=["1"], project="keymismatch", genome="GRCh37",
            bed=False, bed_file=None, contexts=["ID"], overlap=False,
            project_path=str(tmp_path) + "/", seqInfo=False, log_file=str(tmp_path / "log.txt"),
            spacing=1, noisePoisson=False, noiseUniform=0, vcf=False, mask=None,
        )

        with open(out + "1_1.maf") as f:
            rows = [l.rstrip("\n").split("\t") for l in f if l.strip()]
        classes = [r[-1] for r in rows]
        assert classes == ["1:Ins:C:11"], classes

    def test_two_classes_sharing_a_key_removes_only_the_consumed_one(self, tmp_path):
        """An Ins class and a Del class that land on the identical
        (length, repeat, subtype) indel_types key share one list of pending
        kinds at that key. Consuming the Ins must drop only its own entry
        from the list ('del ...[0]'), not the whole key -- otherwise the
        Del class would silently lose its own chance to be placed too.

        A repeat count of 2 means two different things depending on kind: an
        insertion needs an *observed* repeat of 1 (it reports one more than
        what it found), a deletion needs an observed repeat of 2 exactly. A
        "CCT"-repeated background gives every C an observed repeat of 1 (good
        for the Ins), so a short 3-C homopolymer island (flanked by T, so it
        can't extend further) is added to also give some C an observed
        repeat of 2 (for the Del)."""
        chrom_dir = tmp_path / "chroms2"
        chrom_dir.mkdir()
        background = bytes([1, 1, 3]) * 100  # "CCT" repeated: every C has observed repeat 1
        # An explicit 'T' on each side keeps this a genuine 3-C run (observed
        # repeat 2); splicing "CCC" directly onto the background would merge
        # it with the background's own C's into a longer run instead.
        homopolymer_island = bytes([3, 1, 1, 1, 3])
        (chrom_dir / "1.txt").write_bytes(background + homopolymer_island + background)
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
        assert classes.count("1:Del:C:2") == 1, classes


# ─── sim == 6, 0-repeat insertion loop: an exhausted budget is reported, not
#     dropped silently ───────────────────────────────────────────────────────

class TestZeroRepeatInsertionGiveup:
    def test_unresolvable_subtype_raises_with_the_shortfall(self, tmp_path):
        """A chromosome made entirely of a tsb_ref code whose nucleotide is
        'N' can never resolve the T/C subtype this loop prefers, so no
        position can ever satisfy a length-1 insertion. After the whole
        1,000,000-draw budget is spent retrying, simulator() raises instead
        of finishing having silently placed nothing."""
        chrom_dir = tmp_path / "chroms3"
        chrom_dir.mkdir()
        (chrom_dir / "1.txt").write_bytes(bytes([16]) * 50)  # tsb_ref[16] -> ['N', 'N']
        mutation_tracker = {"ID": {"S1": {"1:Ins:T:0": {"1": 1}}}}
        out = str(tmp_path / "out3") + "/"

        with pytest.raises(RuntimeError) as excinfo:
            simulator(
                sample_names=["S1"], mutation_tracker=mutation_tracker,
                chromosome_string_path=str(chrom_dir) + "/", tsb_ref=TSB_REF, tsb_ref_rev=TSB_REF_REV,
                simulation_number=1, seed=7, cushion=0, output_path=out,
                updating=False, chromosomes=["1"], project="giveup", genome="GRCh37",
                bed=False, bed_file=None, contexts=["ID"], overlap=False,
                project_path=str(tmp_path) + "/", seqInfo=False, log_file=str(tmp_path / "log3.txt"),
                spacing=1, noisePoisson=False, noiseUniform=0, vcf=False, mask=None,
            )

        message = str(excinfo.value)
        assert "sample=S1" in message and "chrom=1" in message and "context=ID" in message
        assert "1:Ins:T:0: requested=1, placed=0, failed=1" in message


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
    def test_double_digit_repeat_count_is_placed_correctly(self, tmp_path, tsb_homopolymer):
        """Same fix as the non-TSB Ins branch (sim == 6), reached through the
        ID415 TSB branch (sim == 9): a repeat count >= 10 ("N:1:Ins:C:11")
        must still round-trip through complete_indel exactly, so the
        decrement finds its key and the mutation is placed with no error."""
        mutation_tracker = {"ID415": {"S1": {"N:1:Ins:C:11": {"1": 1}}}}
        out = str(tmp_path / "out4") + "/"

        simulator(
            sample_names=["S1"], mutation_tracker=mutation_tracker,
            chromosome_string_path=tsb_homopolymer, tsb_ref=TSB_REF, tsb_ref_rev=TSB_REF_REV,
            simulation_number=1, seed=7, cushion=0, output_path=out,
            updating=False, chromosomes=["1"], project="tsbkeymismatch", genome="GRCh37",
            bed=False, bed_file=None, contexts=["ID415"], overlap=False,
            project_path=str(tmp_path) + "/", seqInfo=False, log_file=str(tmp_path / "log4.txt"),
            spacing=1, noisePoisson=False, noiseUniform=0, vcf=False, mask=None,
        )

        with open(out + "1_1.maf") as f:
            rows = [l.rstrip("\n").split("\t") for l in f if l.strip()]
        classes = [r[-1] for r in rows]
        assert classes == ["N:1:Ins:C:11"], classes


# ─── a genuinely unplaceable request is reported, not finished silently ────

class TestPlacementShortfallIsReported:
    def test_impossible_repeat_count_raises_with_requested_placed_failed(self, tmp_path):
        """A homopolymer run can saturate its observed repeat count at 10 (5
        forward + 5 reverse), so a repeat count of 11 is the highest an
        insertion can ever actually reach on it. Asking for one more makes
        the request impossible to satisfy on this chromosome; simulator()
        must raise instead of finishing having placed fewer mutations than
        requested, and the message must say what was requested, placed and
        failed."""
        chrom_dir = tmp_path / "chroms6"
        chrom_dir.mkdir()
        (chrom_dir / "1.txt").write_bytes(bytes([1]) * 100)  # all 'C'
        mutation_tracker = {"ID": {"S1": {"1:Ins:C:12": {"1": 1}}}}
        out = str(tmp_path / "out6") + "/"

        with pytest.raises(RuntimeError) as excinfo:
            simulator(
                sample_names=["S1"], mutation_tracker=mutation_tracker,
                chromosome_string_path=str(chrom_dir) + "/", tsb_ref=TSB_REF, tsb_ref_rev=TSB_REF_REV,
                simulation_number=1, seed=7, cushion=0, output_path=out,
                updating=False, chromosomes=["1"], project="impossible", genome="GRCh37",
                bed=False, bed_file=None, contexts=["ID"], overlap=False,
                project_path=str(tmp_path) + "/", seqInfo=False, log_file=str(tmp_path / "log6.txt"),
                spacing=1, noisePoisson=False, noiseUniform=0, vcf=False, mask=None,
            )

        message = str(excinfo.value)
        assert "sample=S1" in message and "chrom=1" in message and "context=ID" in message
        assert "1:Ins:C:12: requested=1, placed=0, failed=1" in message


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


# ─── sim == 8 (DBS186 TSB branch): the 'Q' bucket (dinucleotide types with
#     no defined transcriptional strand, e.g. AC) must be matched like any
#     other TSB bucket ──────────────────────────────────────────────────────

class TestDbs186QBiasBucket:
    def test_q_biased_dbs_request_is_placed(self, tmp_path):
        """A Q-biased catalogue entry is looked up by the constant key 'Q',
        not by the candidate position's own real T/U/B/N annotation -- the
        two only coincide by accident, so using the real annotation instead
        of 'Q' means a Q-biased request can never find a match. On a
        two-base 'AC' chromosome the only possible candidate dinucleotide is
        'AC' itself, so the single requested mutation must be placed."""
        chrom_dir = tmp_path / "chroms_q"
        chrom_dir.mkdir()
        (chrom_dir / "1.txt").write_bytes(bytes([0, 1]))  # "AC": tsb_ref[0]=['N','A'], tsb_ref[1]=['N','C']
        mutation_tracker = {"DBS186": {"S1": {"Q:AC>GT>AC": {"1": 1}}}}
        out = str(tmp_path / "out_q") + "/"

        simulator(
            sample_names=["S1"], mutation_tracker=mutation_tracker,
            chromosome_string_path=str(chrom_dir) + "/", tsb_ref=TSB_REF, tsb_ref_rev=TSB_REF_REV,
            simulation_number=1, seed=7, cushion=0, output_path=out,
            updating=False, chromosomes=["1"], project="qbias", genome="GRCh37",
            bed=False, bed_file=None, contexts=["DBS186"], overlap=False,
            project_path=str(tmp_path) + "/", seqInfo=False, log_file=str(tmp_path / "logq.txt"),
            spacing=1, noisePoisson=False, noiseUniform=0, vcf=False, mask=None,
        )

        with open(out + "1_1.maf") as f:
            rows = [l.rstrip("\n").split("\t") for l in f if l.strip()]
        assert len(rows) == 1, rows
        assert rows[0][-1] == "QAC", rows[0]
