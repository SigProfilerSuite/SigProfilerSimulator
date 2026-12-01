"""
Unit tests for build_id83_chrom_catalogues and check_chrom_catalogues.

SigProfilerMatrixGenerator does not write the per-chromosome ID83 matrices
(<catalogue>.chr<N>) in exome and BED modes, but it does write the seqinfo files
(output/vcf_files/ID/<chr>_seqinfo.txt) with the ID415 class of every indel.
Dummy data only; no genome reference required.
Run with: pytest tests/test_id83_chrom_catalogues.py -v
"""

import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from SigProfilerSimulator.mutational_simulator import (
    build_id83_chrom_catalogues,
    check_chrom_catalogues,
    mutation_preparation_chromosomes,
)

HEADER = ["MutationType", "S1", "S2"]
ROWS = ["1:Del:C:0", "1:Ins:T:1", "2:Del:R:0"]
# seqinfo line: sample, chrom, position, ID415 class, ref, alt, strand
SEQINFO = {
    "1": [("S1", "1", "100", "T:1:Del:C:0"), ("S1", "1", "200", "N:1:Del:C:0"),
          ("S2", "1", "300", "B:1:Ins:T:1"), ("S2", "1", "400", "U:2:Del:R:0"),
          ("S1", "1", "500", "Q:1:Del:C:0")],
    "2": [("S1", "2", "100", "N:1:Ins:T:1"), ("S2", "2", "200", "T:2:Del:R:0")],
}
GLOBAL_COUNTS = {"1:Del:C:0": (3, 0), "1:Ins:T:1": (1, 1), "2:Del:R:0": (0, 2)}


@pytest.fixture
def project(tmp_path):
    """A project folder with a global ID83 matrix and seqinfo for chromosomes 1 and 2."""
    seqinfo_dir = tmp_path / "output" / "vcf_files" / "ID"
    seqinfo_dir.mkdir(parents=True)
    for chrom, lines in SEQINFO.items():
        text = "".join("\t".join(list(l) + ["C", "CA", "1"]) + "\n" for l in lines)
        (seqinfo_dir / (chrom + "_seqinfo.txt")).write_text(text)
    (seqinfo_dir / "3_seqinfo.txt").write_text("")  # chromosome without indels
    catalogue = tmp_path / "output" / "ID" / "proj.ID83.exome"
    catalogue.parent.mkdir(parents=True)
    lines = ["\t".join(HEADER)] + ["\t".join([r, *map(str, GLOBAL_COUNTS[r])]) for r in ROWS]
    catalogue.write_text("\n".join(lines) + "\n")
    return str(tmp_path) + "/", str(catalogue)


def _read(path):
    with open(path) as f:
        return [l.rstrip("\n").split("\t") for l in f]


class TestBuildId83ChromCatalogues:
    def test_creates_one_file_per_chromosome_with_indels(self, project):
        path, catalogue = project
        created = build_id83_chrom_catalogues(catalogue, path, ["1", "2", "3", "4"])
        assert created == 2
        assert os.path.exists(catalogue + ".chr1")
        assert os.path.exists(catalogue + ".chr2")
        assert not os.path.exists(catalogue + ".chr3")  # empty seqinfo
        assert not os.path.exists(catalogue + ".chr4")  # no seqinfo

    def test_counts_strip_strand_prefix_and_keep_row_and_sample_order(self, project):
        path, catalogue = project
        build_id83_chrom_catalogues(catalogue, path, ["1"])
        rows = _read(catalogue + ".chr1")
        assert rows[0] == HEADER
        assert [r[0] for r in rows[1:]] == ROWS
        got = {r[0]: r[1:] for r in rows[1:]}
        # prefixes T:, N:, Q: all collapse into the same ID83 class
        assert got["1:Del:C:0"] == ["3", "0"]
        assert got["1:Ins:T:1"] == ["0", "1"]
        assert got["2:Del:R:0"] == ["0", "1"]

    def test_chromosome_counts_add_up_to_the_global_matrix(self, project):
        path, catalogue = project
        build_id83_chrom_catalogues(catalogue, path, ["1", "2"])
        totals = {r: [0, 0] for r in ROWS}
        for chrom in ("1", "2"):
            for row in _read(catalogue + ".chr" + chrom)[1:]:
                for i in (0, 1):
                    totals[row[0]][i] += int(row[1 + i])
        assert {r: tuple(c) for r, c in totals.items()} == GLOBAL_COUNTS

    def test_existing_chromosome_file_is_not_overwritten(self, project):
        path, catalogue = project
        with open(catalogue + ".chr1", "w") as f:
            f.write("keep me\n")
        created = build_id83_chrom_catalogues(catalogue, path, ["1", "2"])
        assert created == 1
        assert open(catalogue + ".chr1").read() == "keep me\n"

    def test_output_is_readable_by_mutation_preparation_chromosomes(self, project, tmp_path):
        path, catalogue = project
        build_id83_chrom_catalogues(catalogue, path, ["1", "2"])
        log = str(tmp_path / "log.txt")
        _, _, tracker = mutation_preparation_chromosomes(
            {"ID": catalogue}, "", ["1", "2"], "proj", log)
        assert tracker["ID"]["S1"]["1:Del:C:0"]["1"] == 3
        assert tracker["ID"]["S2"]["2:Del:R:0"]["2"] == 1


class TestCheckChromCatalogues:
    def test_raises_clear_error_when_a_context_has_no_chromosome_matrix(self):
        with pytest.raises(ValueError) as exc:
            check_chrom_catalogues({"ID": {}}, {"ID": "/x/proj.ID83.exome"})
        assert "'ID'" in str(exc.value)
        assert "/x/proj.ID83.exome.chr<N>" in str(exc.value)

    def test_passes_when_every_context_has_data(self):
        check_chrom_catalogues({"ID": {"S1": {"1:Del:C:0": {"1": 1}}}},
                               {"ID": "/x/proj.ID83.exome"})

    def test_reports_the_context_that_is_empty(self):
        tracker = {"96": {"S1": {"A[C>A]A": {"1": 1}}}, "ID": {}}
        with pytest.raises(ValueError) as exc:
            check_chrom_catalogues(tracker, {"96": "/x/a", "ID": "/x/b"})
        assert "'ID'" in str(exc.value)
