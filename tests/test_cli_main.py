"""End-to-end cross-file consistency and CLI/__main__ tests."""

import random
import sys
from collections import defaultdict
from pathlib import Path

import pytest
from pyfaidx import Fasta

import scanmst_simulator.__main__ as dunder_main
from scanmst_simulator import __version__
from scanmst_simulator.cli import cli
from scanmst_simulator.cli import parse_args
from scanmst_simulator.main import multi_hop_generator
from scanmst_simulator.main import single_hop_generator
from scanmst_simulator.oneHop import HOP_TYPES
from scanmst_simulator.utils import reverse_complement

from . import FakeLogger


@pytest.fixture()
def sim_inputs(tmp_path):
    """Synthetic 3-chromosome FASTA, GTF, VNTR BED, and blacklist BED."""
    rng = random.Random(19)
    chroms = ("chr1", "chr2", "chr3")
    exon_len, intron_len, n_exons, gap = 120, 200, 4, 600
    genes_per_chrom = 20
    gene_len = n_exons * exon_len + (n_exons - 1) * intron_len
    chrom_len = gap + genes_per_chrom * (gene_len + gap)

    fasta = tmp_path / "ref.fa"
    with open(fasta, "w") as fa:
        for chrom in chroms:
            seq = "".join(rng.choice("ACGT") for _ in range(chrom_len))
            fa.write(f">{chrom}\n")
            for i in range(0, chrom_len, 60):
                fa.write(seq[i : i + 60] + "\n")

    gtf = tmp_path / "anno.gtf"
    vntr_intervals = []
    bl_intervals = []
    with open(gtf, "w") as out:
        for chrom in chroms:
            pos = gap
            for g in range(genes_per_chrom):
                strand = "+" if g % 2 == 0 else "-"
                name = f"{chrom}_G{g}"
                attr = f'gene_id "{name}"; gene_name "{name}";'
                tattr = attr + f' transcript_id "{name}.1";'
                gene_end = pos + gene_len
                out.write(
                    f"{chrom}\tsim\tgene\t{pos + 1}\t{gene_end}\t.\t{strand}\t.\t{attr}\n"
                )
                cur = pos
                for _ in range(n_exons):
                    out.write(
                        f"{chrom}\tsim\texon\t{cur + 1}\t{cur + exon_len}\t.\t{strand}\t.\t{tattr}\n"
                    )
                    cur += exon_len + intron_len
                if g == 2:
                    vntr_intervals.append((chrom, pos + 10, pos + 40))
                elif g == 5:
                    bl_intervals.append((chrom, pos + 10, pos + 40))
                pos = gene_end + gap

    vntr_bed = tmp_path / "vntr.bed"
    vntr_bed.write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in vntr_intervals))
    bl_bed = tmp_path / "blacklist.bed"
    bl_bed.write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in bl_intervals))
    return {
        "fasta": str(fasta),
        "gtf": str(gtf),
        "vntr": str(vntr_bed),
        "blacklist": str(bl_bed),
        "masked": vntr_intervals + bl_intervals,
    }


def _parse_fasta(path: Path) -> list[tuple[str, str]]:
    records = []
    header = None
    chunks: list[str] = []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(chunks)))
            header = line[1:]
            chunks = []
        else:
            chunks.append(line.strip())
    if header is not None:
        records.append((header, "".join(chunks)))
    return records


def _parse_gtf_attr(attr_str: str) -> dict[str, str]:
    out = {}
    for part in attr_str.strip().rstrip(";").split(";"):
        key, val = part.strip().split(" ", 1)
        out[key] = val.strip('"')
    return out


def _assert_cross_file_consistency(
    prefix: Path,
    ref_path: str,
    expected_ids: list[str],
    expected_segments: int,
    with_microinsertion: bool,
    masked_intervals: list[tuple[str, int, int]],
) -> None:
    """Verify MT.fa, WT.fa, GTF, and VCF agree with one another and the reference."""
    mt_records = _parse_fasta(Path(f"{prefix}.MT.fa"))
    wt_records = _parse_fasta(Path(f"{prefix}.WT.fa"))
    assert [hdr.split()[0] for hdr, _ in mt_records] == expected_ids

    wt_ids = {hdr.split("_")[0] for hdr, _ in wt_records}
    assert wt_ids == set(expected_ids)
    for tid in expected_ids:
        assert any(hdr == f"{tid}_1" and seq for hdr, seq in wt_records)

    mt_by_id = {}
    for hdr, seq in mt_records:
        tid, len_info = hdr.split()
        lengths = [int(x) for x in len_info.split("|")]
        assert len(lengths) == expected_segments
        assert sum(lengths) == len(seq)
        mt_by_id[tid] = (lengths, seq)

    # Group GTF rows by (transcript_id_str, segment_index)
    gtf_exons: dict[tuple[str, int], list[tuple[str, int, int, str]]] = defaultdict(
        list
    )
    gtf_insertions: dict[tuple[str, int], tuple[str, int, str, str]] = {}
    for line in Path(f"{prefix}.gtf").read_text().splitlines():
        fields = line.split("\t")
        assert len(fields) == 9
        chrom, _src, feature, s_1, e_1, _score, strand, _frame, attr_raw = fields
        attrs = _parse_gtf_attr(attr_raw)
        tid = str(int(attrs["transcript_id"]))
        seg_idx = int(attrs["segment_id"])
        if feature == "exon":
            start_0, end_0 = int(s_1) - 1, int(e_1)
            for m_chrom, m_start, m_end in masked_intervals:
                if m_chrom == chrom:
                    assert end_0 <= m_start or start_0 >= m_end
            gtf_exons[(tid, seg_idx)].append((chrom, start_0, end_0, strand))
        elif feature == "insertion":
            assert int(s_1) == int(e_1)
            gtf_insertions[(tid, seg_idx)] = (
                chrom,
                int(s_1),
                strand,
                attrs["sequence"],
            )

    # Index VCF records by (LINKTYPE, CHROM, POS, CHR2, END, STRAND1, STRAND2, INSSEQ)
    vcf_lookup: dict[tuple[str, ...], set[str]] = {}
    for line in Path(f"{prefix}.vcf").read_text().splitlines():
        if line.startswith("#"):
            continue
        fields = line.split("\t")
        assert len(fields) == 10
        info = dict(kv.split("=", 1) for kv in fields[7].split(";"))
        key = (
            info["LINKTYPE"],
            fields[0],
            fields[1],
            info["CHR2"],
            info["END"],
            info["STRAND1"],
            info["STRAND2"],
            info["INSSEQ"],
        )
        vcf_lookup[key] = set(info["TRANSCRIPT_ID"].split(","))
        if info["LINKTYPE"] in ("ITPL", "ITTL"):
            assert info["SVLEN"] == "0"
        else:
            assert int(info["SVLEN"]) == abs(int(fields[1]) - int(info["END"]))

    ref = Fasta(ref_path, sequence_always_upper=True)
    try:
        for tid in expected_ids:
            expected_lengths, expected_mt_seq = mt_by_id[tid]
            reconstructed_segments = []
            seg_meta = []
            for seg_idx in range(1, expected_segments + 1):
                exons = gtf_exons[(tid, seg_idx)]
                assert exons
                chrom = exons[0][0]
                strand = exons[0][3]
                seg_seq = ""
                for e_chrom, s0, e0, _e_strand in exons:
                    piece = ref[e_chrom][s0:e0].seq
                    seg_seq += piece if strand == "+" else reverse_complement(piece)

                if seg_idx < expected_segments and with_microinsertion:
                    ins_chrom, ins_pos_1, ins_strand, ins_in_read = gtf_insertions[
                        (tid, seg_idx)
                    ]
                    assert (ins_chrom, ins_strand) == (chrom, strand)
                    ins_tx = (
                        ins_in_read
                        if strand == "+"
                        else reverse_complement(ins_in_read)
                    )
                    seg_seq += ins_tx
                else:
                    assert (tid, seg_idx) not in gtf_insertions
                    ins_in_read = "."

                assert len(seg_seq) == expected_lengths[seg_idx - 1]
                reconstructed_segments.append(seg_seq)

                # 1-based VCF breakpoint coordinates from GTF exons (breakpoint_shift == 0)
                first_exon = exons[0]
                last_exon = exons[-1]
                p5_1 = (first_exon[1] + 1) if strand == "+" else (first_exon[2] + 1)
                p3_1 = (last_exon[2] + 1) if strand == "+" else (last_exon[1] + 1)
                if seg_idx < expected_segments and with_microinsertion:
                    assert gtf_insertions[(tid, seg_idx)][1] == p3_1
                seg_meta.append((chrom, strand, p5_1, p3_1, ins_in_read))

            assert "".join(reconstructed_segments) == expected_mt_seq

            # Check every junction of this transcript exists in the VCF with matching metadata
            for hop_idx in range(expected_segments - 1):
                c1, st1, _p5_1, p3_1, ins_vcf = seg_meta[hop_idx]
                c2, st2, p5_2, _p3_2, _ = seg_meta[hop_idx + 1]
                if c1 == c2 and st1 == st2:
                    expected_link = "ICRL"
                elif c1 == c2:
                    expected_link = "ICTL"
                elif st1 == st2:
                    expected_link = "ITPL"
                else:
                    expected_link = "ITTL"
                vcf_key = (
                    expected_link,
                    c1,
                    str(p3_1),
                    c2,
                    str(p5_2),
                    st1,
                    st2,
                    ins_vcf,
                )
                assert vcf_key in vcf_lookup
                assert tid in vcf_lookup[vcf_key]
    finally:
        ref.close()


@pytest.mark.parametrize("hop_type", HOP_TYPES)
def test_single_hop_generator_end_to_end_consistency(sim_inputs, tmp_path, hop_type):
    prefix = tmp_path / f"single_{hop_type}"
    single_hop_generator(
        annotation_gtf=sim_inputs["gtf"],
        reference=sim_inputs["fasta"],
        sv_type=hop_type,
        locus_type="exonic",
        num_of_transcripts=6,
        transcripts_start_id=10,
        output_prefix=str(prefix),
        blacklist=sim_inputs["blacklist"],
        vntr=sim_inputs["vntr"],
        shift=4,
        breakpoint_shift=0,
        max_len=250,
        min_len=100,
        minimum_length=200,
        max_microinsertion_length=15,
        with_microinsertion=True,
        seed=5,
        logger=FakeLogger(),
    )
    _assert_cross_file_consistency(
        prefix=prefix,
        ref_path=sim_inputs["fasta"],
        expected_ids=[str(i) for i in range(10, 16)],
        expected_segments=2,
        with_microinsertion=True,
        masked_intervals=sim_inputs["masked"],
    )


def test_multi_hop_generator_end_to_end_consistency(sim_inputs, tmp_path):
    prefix = tmp_path / "multi_3hops"
    multi_hop_generator(
        annotation_gtf=sim_inputs["gtf"],
        reference=sim_inputs["fasta"],
        num_of_hops=3,
        num_of_transcripts=8,
        transcripts_start_id=100,
        output_prefix=str(prefix),
        blacklist=sim_inputs["blacklist"],
        vntr=sim_inputs["vntr"],
        shift=4,
        breakpoint_shift=0,
        max_len=180,
        min_len=100,
        minimum_length=300,
        max_microinsertion_length=12,
        with_microinsertion=True,
        seed=11,
        logger=FakeLogger(),
        locus_type="random",
    )
    _assert_cross_file_consistency(
        prefix=prefix,
        ref_path=sim_inputs["fasta"],
        expected_ids=[str(i) for i in range(100, 108)],
        expected_segments=4,
        with_microinsertion=True,
        masked_intervals=sim_inputs["masked"],
    )


def test_cli_dispatch_single_and_multiple(sim_inputs, tmp_path):
    parser = parse_args()
    single_prefix = tmp_path / "cli_single"
    single_opts = parser.parse_args(
        [
            "-g",
            sim_inputs["gtf"],
            "-r",
            sim_inputs["fasta"],
            "-o",
            str(single_prefix),
            "--vntr",
            sim_inputs["vntr"],
            "-b",
            sim_inputs["blacklist"],
            "-c",
            "single",
            "--event-type",
            "ITPL",
            "--locus-type",
            "intronic",
            "-n",
            "3",
            "--min-len",
            "100",
            "--minimum-length",
            "200",
            "--seed",
            "3",
            "--log-level",
            "warning",
        ]
    )
    cli(single_opts)
    for ext in ("WT.fa", "MT.fa", "vcf", "gtf"):
        assert Path(f"{single_prefix}.{ext}").stat().st_size > 0

    multi_prefix = tmp_path / "cli_multi"
    multi_opts = parser.parse_args(
        [
            "-g",
            sim_inputs["gtf"],
            "-r",
            sim_inputs["fasta"],
            "-o",
            str(multi_prefix),
            "--vntr",
            sim_inputs["vntr"],
            "-c",
            "multiple",
            "--hops",
            "2",
            "--multi-locus-types",
            "exonic",
            "-n",
            "3",
            "--min-len",
            "100",
            "--minimum-length",
            "200",
            "--log-level",
            "error",
        ]
    )
    cli(multi_opts)
    for ext in ("WT.fa", "MT.fa", "vcf", "gtf"):
        assert Path(f"{multi_prefix}.{ext}").stat().st_size > 0


def test_parse_args_all_flags_and_version(capsys):
    parser = parse_args()
    with pytest.raises(SystemExit) as exc:
        parser.parse_args(["--version"])
    assert exc.value.code == 0
    assert __version__ in capsys.readouterr().out

    opts = parser.parse_args(
        [
            "-g",
            "anno.gtf",
            "-r",
            "ref.fa",
            "-o",
            "out/prefix",
            "-c",
            "multiple",
            "-n",
            "25",
            "--hops",
            "4",
            "--start-id",
            "50",
            "-s",
            "5",
            "--breakpoint-shift",
            "-15",
            "--max-len",
            "450",
            "--min-len",
            "120",
            "--minimum-length",
            "350",
            "--max-microinsertion-length",
            "18",
            "--with-microinsertion",
            "--locus-type",
            "intergenic",
            "--multi-locus-types",
            "intronic",
            "--log-level",
            "debug",
            "--seed",
            "99",
        ]
    )
    assert opts.output == "out/prefix"
    assert opts.choice == "multiple"
    assert opts.num == 25
    assert opts.hops == 4
    assert opts.start_id == 50
    assert opts.shift == 5
    assert opts.breakpoint_shift == -15
    assert opts.max_len == 450
    assert opts.min_len == 120
    assert opts.minimum_length == 350
    assert opts.maximum_microinsertion_length == 18
    assert opts.with_microinsertion is True
    assert opts.locus_type == "intergenic"
    assert opts.multi_locus_types == "intronic"
    assert opts.log == "debug"
    assert opts.seed == 99


def test_parse_args_intergenic_options():
    parser = parse_args()
    base = ["-g", "a.gtf", "-r", "ref.fa", "-o", "out"]
    opts = parser.parse_args(base)
    assert opts.intergenic_exclude is None
    assert opts.intergenic_buffer == 2000
    opts = parser.parse_args(
        [
            *base,
            "--intergenic-exclude",
            "x.bed",
            "--intergenic-exclude",
            "y.bed.gz",
            "--intergenic-buffer",
            "0",
        ]
    )
    assert opts.intergenic_exclude == ["x.bed", "y.bed.gz"]
    assert opts.intergenic_buffer == 0


@pytest.mark.parametrize("hop_type", HOP_TYPES)
def test_intergenic_segments_respect_buffer_and_exclusion(
    sim_inputs, tmp_path, hop_type
):
    """Every intergenic segment is >= buffer bp from all genes and excluded regions."""
    buffer = 100
    genes = defaultdict(list)
    for line in Path(sim_inputs["gtf"]).read_text().splitlines():
        f = line.split("\t")
        if f[2] == "gene":
            genes[f[0]].append((int(f[3]) - 1, int(f[4])))
    # split the gap after every third gene; its 250 bp halves are too short
    # (after the buffer) for a 100 bp segment
    excluded = [
        (chrom, spans[i][1] + 250, spans[i][1] + 350)
        for chrom, spans in genes.items()
        for i in range(0, len(spans), 3)
    ]
    bed = tmp_path / "exclude.bed"
    bed.write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in excluded))

    prefix = tmp_path / f"intergenic_{hop_type}"
    single_hop_generator(
        annotation_gtf=sim_inputs["gtf"],
        reference=sim_inputs["fasta"],
        sv_type=hop_type,
        locus_type="intergenic",
        num_of_transcripts=10,
        transcripts_start_id=1,
        output_prefix=str(prefix),
        blacklist=None,
        vntr=sim_inputs["vntr"],
        shift=4,
        breakpoint_shift=0,
        max_len=250,
        min_len=100,
        minimum_length=200,
        max_microinsertion_length=0,
        with_microinsertion=False,
        seed=3,
        logger=FakeLogger(),
        intergenic_exclude=[str(bed)],
        intergenic_buffer=buffer,
    )

    segments = defaultdict(dict)
    for line in Path(f"{prefix}.gtf").read_text().splitlines():
        f = line.split("\t")
        if f[2] != "exon":
            continue
        attrs = _parse_gtf_attr(f[8])
        segments[attrs["transcript_id"]][int(attrs["segment_id"])] = (
            f[0],
            int(f[3]) - 1,
            int(f[4]),
        )
    assert len(segments) == 10
    for segs in segments.values():
        chrom, start, end = segs[max(segs)]  # segment 2 is the intergenic one
        assert end - start >= 100
        avoid = genes[chrom] + [(s, e) for c, s, e in excluded if c == chrom]
        for a_start, a_end in avoid:
            assert start >= a_end + buffer or end <= a_start - buffer


def test_dunder_main_entry_point(sim_inputs, tmp_path, monkeypatch, capsys):
    # No arguments -> prints usage help and exits
    monkeypatch.setattr(sys, "argv", ["scanmst-simulator"])
    with pytest.raises(SystemExit):
        dunder_main.main()
    assert "usage:" in capsys.readouterr().out

    # Valid arguments -> runs end-to-end
    out_prefix = tmp_path / "main_run"
    argv = [
        "scanmst-simulator",
        "-g",
        sim_inputs["gtf"],
        "-r",
        sim_inputs["fasta"],
        "-o",
        str(out_prefix),
        "--vntr",
        sim_inputs["vntr"],
        "-n",
        "2",
        "--min-len",
        "100",
        "--minimum-length",
        "200",
        "--seed",
        "1",
        "--log-level",
        "error",
    ]
    monkeypatch.setattr(sys, "argv", argv)
    dunder_main.main()
    assert Path(f"{out_prefix}.vcf").exists()

    # KeyboardInterrupt inside cli -> friendly message on stderr and exit code 1
    def _interrupt(_options):
        raise KeyboardInterrupt

    monkeypatch.setattr(dunder_main, "cli", _interrupt)
    with pytest.raises(SystemExit) as exc:
        dunder_main.main()
    assert exc.value.code == 1
    assert "User interrupt me" in capsys.readouterr().err
