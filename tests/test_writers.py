"""Tests for SimVCFWriter, GTFWriter, FASTA output, and BED/path helpers."""

import gzip
import os
from pathlib import Path

import HTSeq  # type: ignore
import pytest
from pyfaidx import FastaNotFoundError

from scanmst_simulator import BreakpointNotFoundError
from scanmst_simulator.helper import bed_to_interval_tree
from scanmst_simulator.helper import blacklist_bed_to_interval_tree
from scanmst_simulator.helper import pairwise
from scanmst_simulator.helper import real_path
from scanmst_simulator.helper import to_wt_and_mt_fasta
from scanmst_simulator.oneHop import Segment
from scanmst_simulator.utils import reverse_complement
from scanmst_simulator.writer import GTFWriter
from scanmst_simulator.writer import SimVCFWriter

from . import FakeLogger


class RecordingLogger(FakeLogger):
    """FakeLogger that records warning messages."""

    def __init__(self) -> None:
        """Initialize warning list."""
        super().__init__()
        self.warnings: list[str] = []

    def warning(self, msg: str) -> None:
        """Record warning message."""
        self.warnings.append(msg)


def _make_ref(tmp_path: Path) -> str:
    ref = tmp_path / "ref.fa"
    ref.write_text(
        ">chr1\n" + ("ACGT" * 300) + "\n" + ">chr2\n" + ("TGCA" * 300) + "\n"
    )
    return str(ref)


def test_to_wt_and_mt_fasta_formatting(tmp_path):
    prefix = str(tmp_path / "sim_out")
    mst_dict = {
        "1": [
            Segment(mt_seq="AAAA", insertion="CG", wt_seq="AAAATTTT"),
            # intergenic segment: empty wt_seq must be omitted from .WT.fa
            Segment(mt_seq="GGG", insertion=None, wt_seq=""),
        ],
        "2": [
            Segment(mt_seq="CC", insertion=None, wt_seq="CCCC"),
            Segment(mt_seq="TT", insertion=None, wt_seq="TTTT"),
        ],
        "empty": [
            Segment(mt_seq="", insertion=None, wt_seq=""),
        ],
    }
    to_wt_and_mt_fasta(mst_dict, prefix)

    mt_text = Path(f"{prefix}.MT.fa").read_text()
    wt_text = Path(f"{prefix}.WT.fa").read_text()

    assert mt_text == ">1 6|3\nAAAACGGGG\n>2 2|2\nCCTT\n"
    assert wt_text == ">1_1\nAAAATTTT\n>2_1\nCCCC\n>2_2\nTTTT\n"
    assert ">1_2" not in wt_text
    assert ">empty" not in mt_text


def test_helper_bed_path_and_pairwise(tmp_path):
    assert bed_to_interval_tree(None) is None
    assert blacklist_bed_to_interval_tree is bed_to_interval_tree

    gz_bed = tmp_path / "regions.bed.gz"
    content = (
        "# comment header\n"
        "track name=test\n"
        "browser position chr1:1-100\n"
        "\n"
        "chr1\t10\t20\tfirst\n"
        "chr1 50 60 second\n"
        "chr2\t100\t200\n"
    )
    with gzip.open(gz_bed, "wt") as gz:
        gz.write(content)

    forest = bed_to_interval_tree(str(gz_bed))
    assert set(forest) == {"chr1", "chr2"}
    assert len(forest["chr1"].find(15, 16)) == 1
    assert len(forest["chr1"].find(55, 56)) == 1
    assert len(forest["chr1"].find(25, 45)) == 0
    assert len(forest["chr2"].find(150, 160)) == 1

    home = os.path.expanduser("~")
    assert real_path("~/sim/out_prefix") == os.path.join(home, "sim/out_prefix")
    assert real_path("relative/prefix") == os.path.abspath("relative/prefix")

    assert list(pairwise([])) == []
    assert list(pairwise([1])) == []
    assert list(pairwise([10, 20, 30, 40])) == [(10, 20), (20, 30), (30, 40)]

    assert reverse_complement("") == ""
    assert reverse_complement("AACG") == "CGTT"


def test_vcf_writer_deduplicates_shared_junctions_and_separates_insseq(tmp_path):
    ref = _make_ref(tmp_path)
    vcf_path = tmp_path / "dedup.vcf"

    def make_pair(ins: str):
        return [
            Segment(
                chrom="chr1",
                strand="+",
                p5_pos=50,
                p3_pos=199,
                mst_type="ICRL",
                insertion=ins,
            ),
            Segment(
                chrom="chr1",
                strand="+",
                p5_pos=499,
                p3_pos=700,
            ),
        ]

    # Transcripts 1 and 2 share identical coordinates, type, and INSSEQ -> merged TRANSCRIPT_ID=1,2
    # Transcript 3 has identical coordinates and type, but different INSSEQ -> distinct VCF row
    data = {
        "1": make_pair("ATG"),
        "2": make_pair("ATG"),
        "3": make_pair("CCC"),
    }
    writer = SimVCFWriter(str(vcf_path), ref, FakeLogger())
    writer.open()
    writer.write_data(data)
    writer.close()

    body = [
        line for line in vcf_path.read_text().splitlines() if not line.startswith("#")
    ]
    assert len(body) == 2

    row1 = body[0].split("\t")
    row2 = body[1].split("\t")
    assert row1[:5] == ["chr1", "200", "1", ".", "<ICRL>"]
    assert row1[8:] == ["GT", "0/1"]
    info1 = dict(kv.split("=", 1) for kv in row1[7].split(";"))
    assert info1 == {
        "LINKTYPE": "ICRL",
        "CHR2": "chr1",
        "END": "500",
        "SVLEN": "300",
        "STRAND1": "+",
        "STRAND2": "+",
        "INSSEQ": "ATG",
        "TRANSCRIPT_ID": "1,2",
        "SVMETHOD": "scanmst-simulator",
    }

    info2 = dict(kv.split("=", 1) for kv in row2[7].split(";"))
    assert row2[2] == "2"
    assert info2["INSSEQ"] == "CCC"
    assert info2["TRANSCRIPT_ID"] == "3"


def test_vcf_writer_list_dispatch_and_lifecycle_guards(tmp_path):
    ref = _make_ref(tmp_path)
    with pytest.raises(FastaNotFoundError):
        SimVCFWriter(
            str(tmp_path / "x.vcf"), str(tmp_path / "missing.fa"), FakeLogger()
        )

    vcf_path = tmp_path / "list_mode.vcf"
    vcf_path.write_text("existing")
    log = RecordingLogger()
    writer = SimVCFWriter(str(vcf_path), ref, log)
    assert any("exists, will be overwritten" in w for w in log.warnings)

    # Writing before open() warns and does not crash
    log.warnings.clear()
    writer.write_line("ignored\n")
    assert any("File is not opened" in w for w in log.warnings)

    writer.open()
    # Second open() warns that file is already opened
    log.warnings.clear()
    writer.open()
    assert any("File is already opened" in w for w in log.warnings)

    # Malformed field count warns
    log.warnings.clear()
    writer.formatter(["too_few"])
    assert any("Number of fields is not equal to 10" in w for w in log.warnings)

    # Empty list warns
    log.warnings.clear()
    writer.write_data([])
    assert any("No nodes to write to VCF file" in w for w in log.warnings)

    # List of 3 segments -> HOP_1 (ICTL, '-' strand insertion reverse-complemented) and HOP_2 (ITTL, SVLEN=0)
    chain = [
        Segment(
            chrom="chr1",
            strand="-",
            p5_pos=800,
            p3_pos=500,
            mst_type="ICTL",
            insertion="AACG",
        ),
        Segment(
            chrom="chr1",
            strand="+",
            p5_pos=100,
            p3_pos=300,
            mst_type="ITTL",
            insertion=None,
        ),
        Segment(
            chrom="chr2",
            strand="-",
            p5_pos=900,
            p3_pos=600,
        ),
    ]
    writer.write_data(chain)
    writer.write_data(chain[:2])
    writer.close()
    assert not writer.is_opened
    writer.close()  # closing again is a safe no-op

    body = [
        line for line in vcf_path.read_text().splitlines() if not line.startswith("#")
    ]
    assert len(body) == 3
    f1 = body[0].split("\t")
    f2 = body[1].split("\t")
    f3 = body[2].split("\t")
    assert (f1[0], f1[1], f1[2], f1[4]) == ("chr1", "501", "HOP_1", "<ICTL>")
    assert "SVLEN=400;STRAND1=-;STRAND2=+;INSSEQ=CGTT;TRANSCRIPT_ID=2;" in f1[7]
    assert (f2[0], f2[1], f2[2], f2[4]) == ("chr1", "301", "HOP_2", "<ITTL>")
    assert (
        "CHR2=chr2;END=901;SVLEN=0;STRAND1=+;STRAND2=-;INSSEQ=.;TRANSCRIPT_ID=2;"
        in f2[7]
    )
    assert f3[2] == "HOP_1" and "TRANSCRIPT_ID=3;" in f3[7]

    # Missing breakpoint raises BreakpointNotFoundError
    writer.open()
    with pytest.raises(BreakpointNotFoundError):
        writer.write_data(
            [
                Segment(chrom="chr1", strand="+", p3_pos=None, mst_type="ICRL"),
                Segment(chrom="chr1", strand="+", p5_pos=100),
            ]
        )
    writer.close()


def test_gtf_writer_strand_exon_ordering_insertion_and_guards(tmp_path):
    gtf_path = tmp_path / "out.gtf"
    gtf_path.write_text("existing")
    log = RecordingLogger()
    writer = GTFWriter(str(gtf_path), log)
    assert any("exists, will be overwritten" in w for w in log.warnings)

    log.warnings.clear()
    writer.write_line("ignored\n")
    assert any("File is not opened" in w for w in log.warnings)

    writer.open()
    log.warnings.clear()
    writer.open()
    assert any("File is already opened" in w for w in log.warnings)

    log.warnings.clear()
    writer.formatter(["only_one"])
    assert any("Number of fields is not equal to 9" in w for w in log.warnings)

    log.warnings.clear()
    writer.write_data([], 1)
    assert any("No nodes to write to file" in w for w in log.warnings)

    segments = [
        # '-' strand: exons stored ascending [100..200, 400..550) must be emitted 5'->3' (401..550 first)
        Segment(
            chrom="chr1",
            strand="-",
            exons=[
                HTSeq.GenomicInterval("chr1", 100, 200, "-"),
                HTSeq.GenomicInterval("chr1", 400, 550, "-"),
            ],
            p5_pos=550,
            p3_pos=100,
            mst_type="ITTL",
            insertion="AGTC",
        ),
        # '+' strand: exons emitted ascending, no microinsertion
        Segment(
            chrom="chr2",
            strand="+",
            exons=[
                HTSeq.GenomicInterval("chr2", 0, 80, "+"),
                HTSeq.GenomicInterval("chr2", 200, 300, "+"),
            ],
            p5_pos=0,
            p3_pos=300,
        ),
    ]
    writer.write_data(segments, 7)
    writer.close()
    assert not writer.is_opened
    writer.close()

    rows = [line.split("\t") for line in gtf_path.read_text().splitlines()]
    assert len(rows) == 5
    # Segment 1 ('-' strand): exon 1 is 401..550, exon 2 is 101..200, insertion at 101 with rc("AGTC") == "GACT"
    assert rows[0] == [
        "chr1",
        "scanmst-simulator",
        "exon",
        "401",
        "550",
        ".",
        "-",
        ".",
        'transcript_id "000007"; segment_id "001"; exon_id "001";',
    ]
    assert rows[1] == [
        "chr1",
        "scanmst-simulator",
        "exon",
        "101",
        "200",
        ".",
        "-",
        ".",
        'transcript_id "000007"; segment_id "001"; exon_id "002";',
    ]
    assert rows[2] == [
        "chr1",
        "scanmst-simulator",
        "insertion",
        "101",
        "101",
        ".",
        "-",
        ".",
        'transcript_id "000007"; segment_id "001"; sequence "GACT";',
    ]
    # Segment 2 ('+' strand): exon 1 is 1..80, exon 2 is 201..300
    assert rows[3][2:5] == ["exon", "1", "80"]
    assert 'segment_id "002"; exon_id "001";' in rows[3][8]
    assert rows[4][2:5] == ["exon", "201", "300"]
    assert 'segment_id "002"; exon_id "002";' in rows[4][8]

    # Insertion without p3_pos raises BreakpointNotFoundError
    writer.open()
    with pytest.raises(BreakpointNotFoundError):
        writer.write_data(
            [
                Segment(
                    chrom="chr1",
                    strand="+",
                    exons=[HTSeq.GenomicInterval("chr1", 10, 20, "+")],
                    p3_pos=None,
                    insertion="AT",
                )
            ],
            1,
        )
    writer.close()
