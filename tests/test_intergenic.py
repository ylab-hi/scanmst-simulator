"""Tests for the pure-Python intergenic region computation (former bedtools pipeline)."""

import gzip
import os
import random
import shutil
import subprocess

import pytest

from scanmst_simulator.GTFReader import GTFReader
from scanmst_simulator.intergenicGTF import GeneRecord
from scanmst_simulator.intergenicGTF import chrom_sizes_from_fasta
from scanmst_simulator.intergenicGTF import complement_intervals
from scanmst_simulator.intergenicGTF import gene_to_intergenic_regions
from scanmst_simulator.intergenicGTF import merge_intervals
from scanmst_simulator.intergenicGTF import read_bed_intervals

from . import FakeLogger


def as_tuples(result):
    return {
        name: (
            (v["upstream"].start, v["upstream"].end),
            (v["downstream"].start, v["downstream"].end),
        )
        for name, v in result.items()
    }


def test_merge_and_complement():
    merged = merge_intervals([(50, 60), (10, 20), (15, 30), (30, 40)])
    assert merged == [(10, 40), (50, 60)]  # overlapping and book-ended merged
    assert complement_intervals(merged, 100) == [(0, 10), (40, 50), (60, 100)]
    assert complement_intervals([(0, 10), (90, 100)], 100) == [(10, 90)]


def test_gene_to_intergenic_regions_edge_cases():
    genes = [
        GeneRecord("chr1", 100, 200, "+", "A"),
        GeneRecord(
            "chr1", 150, 300, "-", "B"
        ),  # overlaps A -> shares A's flanking gaps
        GeneRecord("chr1", 400, 500, "-", "C"),
        GeneRecord("chr1", 0, 50, "+", "D"),  # touches chromosome start
        GeneRecord("chr2", 900, 1000, "+", "E"),  # touches chromosome end
        GeneRecord("chrUn", 10, 20, "+", "F"),  # not in the reference
    ]
    sizes = {"chr1": 1000, "chr2": 1000}
    warnings = []

    class Logger(FakeLogger):
        def warning(self, msg):
            warnings.append(msg)

    got = as_tuples(gene_to_intergenic_regions(genes, sizes, Logger()))
    assert got["A"] == ((50, 100), (300, 400))
    assert got["B"] == ((300, 400), (50, 100))  # '-' strand: upstream at higher coords
    assert got["C"] == ((500, 1000), (300, 400))
    assert got["D"] == ((0, 0), (50, 100))  # no upstream gap -> zero-length
    assert got["E"] == ((0, 900), (1000, 1000))  # no downstream gap -> zero-length
    assert got["F"] == ((10, 10), (20, 20))
    assert warnings and "chrUn" in warnings[0]


def write_annotation(tmp_path, seed=3, n_genes=60):
    """Synthetic GTF (with overlapping genes on both strands) and FASTA."""
    rng = random.Random(seed)
    sizes = {"chr1": 60000, "chr2": 45000}
    fasta = tmp_path / "ref.fa"
    with open(fasta, "w") as fa:
        for chrom, size in sizes.items():
            seq = "".join(rng.choice("ACGT") for _ in range(size))
            fa.write(f">{chrom}\n")
            for i in range(0, size, 60):
                fa.write(seq[i : i + 60] + "\n")
    gtf = tmp_path / "anno.gtf"
    with open(gtf, "w") as out:
        out.write("##description: synthetic\n")
        for g in range(n_genes):
            chrom = rng.choice(list(sizes))
            start = rng.randrange(1, sizes[chrom] - 3000)  # 1-based
            end = start + rng.randrange(500, 2500)
            if g == 0:
                start = 1  # gene touching the chromosome start
            strand = rng.choice("+-")
            name = f"G{g}"
            attr = f'gene_id "{name}"; gene_name "{name}";'
            out.write(f"{chrom}\tsim\tgene\t{start}\t{end}\t.\t{strand}\t.\t{attr}\n")
            tattr = attr + f' transcript_id "{name}.1";'
            out.write(
                f"{chrom}\tsim\ttranscript\t{start}\t{end}\t.\t{strand}\t.\t{tattr}\n"
            )
            mid = (start + end) // 2
            for s, e in [(start, start + 99), (mid, mid + 99), (end - 99, end)]:
                out.write(f"{chrom}\tsim\texon\t{s}\t{e}\t.\t{strand}\t.\t{tattr}\n")
    return gtf, fasta, sizes


def test_gtfreader_without_bedtools(tmp_path, monkeypatch):
    gtf, fasta, sizes = write_annotation(tmp_path)
    workdir = tmp_path / "cwd"
    workdir.mkdir()
    monkeypatch.chdir(workdir)
    monkeypatch.setenv("PATH", "")  # bedtools cannot be found
    reader = GTFReader(str(gtf), str(fasta), FakeLogger())
    reader.parser()
    assert chrom_sizes_from_fasta(str(fasta)) == sizes
    assert len(reader.gene_to_intergenic) == 60
    for regions in reader.gene_to_intergenic.values():
        for side in ("upstream", "downstream"):
            iv = regions[side]
            assert 0 <= iv.start <= iv.end <= sizes[iv.chrom]
    assert os.listdir(workdir) == []  # no intermediate files written to the CWD


BEDTOOLS = shutil.which("bedtools")


@pytest.mark.skipif(BEDTOOLS is None, reason="bedtools not installed")
def test_matches_former_bedtools_pipeline(tmp_path):
    """Regression: identical to the bedtools commands the simulator used to run."""
    gtf, fasta, sizes = write_annotation(tmp_path, seed=11, n_genes=120)
    genome = tmp_path / "genome.txt"
    genome.write_text("".join(f"{c}\t{n}\n" for c, n in sizes.items()))
    d = tmp_path
    cmds = [
        f"""awk 'BEGIN{{OFS="\\t";}} $3=="gene"{{print $1,$4-1,$5}}' {gtf} """
        f"""| bedtools sort | bedtools merge -i - | bedtools complement -i stdin -g {genome} > {d}/ig.bed""",
        f"""awk 'BEGIN{{OFS="\\t";}} $3=="gene"{{print $0}}' {gtf} | bedtools sort > {d}/genic.gtf""",
        f"bedtools closest -D a -id -a {d}/genic.gtf -b {d}/ig.bed > {d}/up.bed",
        f"bedtools closest -D a -iu -a {d}/genic.gtf -b {d}/ig.bed > {d}/down.bed",
    ]
    for cmd in cmds:
        subprocess.check_call(cmd, shell=True)  # noqa: S602

    def parse(path):
        out = {}
        with open(path) as handle:
            for line in handle:
                f = line.rstrip("\n").split("\t")
                name = f[8].split('gene_name "')[1].split('"')[0]
                out[name] = (int(f[-3]), int(f[-2]))
        return out

    up, down = parse(d / "up.bed"), parse(d / "down.bed")
    expected = {
        name: (
            up[name] if up[name][0] >= 0 else None,
            down[name] if down[name][0] >= 0 else None,
        )
        for name in up
    }

    reader = GTFReader(str(gtf), str(fasta), FakeLogger(), intergenic_buffer=0)
    reader.parser()
    got = as_tuples(reader.gene_to_intergenic)
    assert set(got) == set(expected)
    for name, (exp_up, exp_down) in expected.items():
        got_up, got_down = got[name]
        # bedtools reports no hit as -1; we return a zero-length interval instead
        assert got_up == exp_up or (exp_up is None and got_up[0] == got_up[1])
        assert got_down == exp_down or (exp_down is None and got_down[0] == got_down[1])


def test_extra_intervals_and_buffer():
    genes = [
        GeneRecord("chr1", 100, 200, "+", "A"),
        GeneRecord("chr1", 1000, 1100, "-", "B"),
        GeneRecord("chr1", 1200, 1300, "+", "C"),
    ]
    sizes = {"chr1": 2000}
    infos = []

    class Logger(FakeLogger):
        def info(self, msg):
            infos.append(msg)

    # no extra intervals, no buffer: identical to the plain gaps, nothing logged
    plain = as_tuples(gene_to_intergenic_regions(genes, sizes, Logger()))
    assert plain == as_tuples(
        gene_to_intergenic_regions(genes, sizes, Logger(), extra_intervals={}, buffer=0)
    )
    assert plain["A"] == ((0, 100), (200, 1000))
    assert not infos

    # an extra interval splits A's downstream gap: A gets the adjacent part,
    # B ('-', so downstream = lower coords) gets the part next to it
    extra = {"chr1": [(400, 500)], "chrX": [(0, 10)]}
    got = as_tuples(gene_to_intergenic_regions(genes, sizes, Logger(), extra))
    assert got["A"] == ((0, 100), (200, 400))
    assert got["B"] == ((1100, 1200), (500, 1000))

    # buffer trims both ends; gaps of <= 2 * buffer become zero-length
    got = as_tuples(
        gene_to_intergenic_regions(genes, sizes, Logger(), extra, buffer=60)
    )
    assert got["A"] == ((100, 100), (260, 340))  # (0, 100) is <= 120 bp
    assert got["B"] == ((1100, 1100), (560, 940))
    assert got["C"] == ((1200, 1200), (1360, 1940))
    assert infos and "buffer 60" in infos[-1]


def test_buffer_zero_length_and_validation():
    genes = [
        GeneRecord("chr1", 100, 200, "+", "A"),
        GeneRecord("chr1", 300, 400, "-", "B"),
    ]
    sizes = {"chr1": 1000}
    got = as_tuples(gene_to_intergenic_regions(genes, sizes, FakeLogger(), buffer=50))
    # gap (200, 300) is exactly 2 * buffer -> zero-length at the gene boundary
    assert got["A"] == ((100, 100), (200, 200))
    assert got["B"] == ((450, 950), (300, 300))
    with pytest.raises(ValueError, match="buffer"):
        gene_to_intergenic_regions(genes, sizes, FakeLogger(), buffer=-1)


def test_read_bed_intervals(tmp_path):
    plain = tmp_path / "a.bed"
    plain.write_text("track name=x\n# comment\n\nchr1\t10\t20\tfoo\nchr2 5 8\n")
    gz = tmp_path / "b.bed.gz"
    with gzip.open(gz, "wt") as f:
        f.write("browser position chr1\nchr1\t30\t40\n")
    assert read_bed_intervals(None) == {}
    assert read_bed_intervals([str(plain), str(gz)]) == {
        "chr1": [(10, 20), (30, 40)],
        "chr2": [(5, 8)],
    }
