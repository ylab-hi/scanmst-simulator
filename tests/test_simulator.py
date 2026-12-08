"""Tests for scanmst-simulator hop types, VNTR/blacklist filtering and writers."""

import gzip
import random
import re
from collections import Counter

import HTSeq  # type: ignore
import pytest
from bx.intervals.intersection import IntervalTree

from scanmst_simulator.cli import parse_args
from scanmst_simulator.helper import bed_to_interval_tree
from scanmst_simulator.helper import default_vntr_bed
from scanmst_simulator.oneHop import HOP_TYPES
from scanmst_simulator.oneHop import LOCUS_TYPES
from scanmst_simulator.oneHop import OneHop
from scanmst_simulator.oneHop import Segment
from scanmst_simulator.utils import reverse_complement
from scanmst_simulator.writer import GTFWriter
from scanmst_simulator.writer import SimVCFWriter

from . import FakeLogger

CHROMS = ("chr1", "chr2", "chr3")
GENES_PER_CHROM = 30
EXON_LEN, INTRON_LEN, N_EXONS = 120, 200, 4
INTERGENIC_LEN, GENE_GAP = 250, 600
OLD_TYPES = ("TDUP", "INV", "TRA", "EDUP", "SINV", "IGES", "BGES", "IDUP")


@pytest.fixture()
def genome(tmp_path):
    """Synthetic genome: FASTA plus OneHop annotation dictionaries."""
    rng = random.Random(7)
    chrom_to_genes = {}
    gene_to_trx = {}
    trx_to_exons = {}
    trx_to_introns = {}
    gene_to_intergenic = {}
    gene_spans = {}
    gene_len = N_EXONS * EXON_LEN + (N_EXONS - 1) * INTRON_LEN
    chrom_len = GENE_GAP + GENES_PER_CHROM * (gene_len + GENE_GAP)

    fasta = tmp_path / "ref.fa"
    with open(fasta, "w") as fa:
        for chrom in CHROMS:
            seq = "".join(rng.choice("ACGT") for _ in range(chrom_len))
            fa.write(f">{chrom}\n")
            for i in range(0, len(seq), 60):
                fa.write(seq[i : i + 60] + "\n")

    for chrom in CHROMS:
        genes = []
        pos = GENE_GAP
        for g in range(GENES_PER_CHROM):
            strand = "+" if rng.random() < 0.5 else "-"
            name = f"{chrom}_G{g}"
            trx = f"{name}_T1"
            exons, introns = [], []
            start = pos
            for e in range(N_EXONS):
                exons.append(
                    HTSeq.GenomicInterval(chrom, start, start + EXON_LEN, strand)
                )
                if e < N_EXONS - 1:
                    introns.append(
                        HTSeq.GenomicInterval(
                            chrom,
                            start + EXON_LEN,
                            start + EXON_LEN + INTRON_LEN,
                            strand,
                        )
                    )
                start += EXON_LEN + INTRON_LEN
            gene_end = exons[-1].end
            genes.append((name, strand))
            gene_to_trx[name] = {trx}
            trx_to_exons[trx] = exons
            trx_to_introns[trx] = introns
            gene_spans[name] = (chrom, pos, gene_end)
            gene_to_intergenic[name] = {
                "upstream": HTSeq.GenomicInterval(
                    chrom, pos - INTERGENIC_LEN, pos, "."
                ),
                "downstream": HTSeq.GenomicInterval(
                    chrom, gene_end, gene_end + INTERGENIC_LEN, "."
                ),
            }
            pos = gene_end + GENE_GAP
        chrom_to_genes[chrom] = genes

    return {
        "reference": str(fasta),
        "chrom_to_genes": chrom_to_genes,
        "gene_to_trx": gene_to_trx,
        "trx_to_exons": trx_to_exons,
        "trx_to_introns": trx_to_introns,
        "gene_to_intergenic": gene_to_intergenic,
        "gene_spans": gene_spans,
    }


def make_onehop(genome, **kwargs):
    """Build a OneHop on the synthetic genome."""
    params = {
        "chrom_to_genes": genome["chrom_to_genes"],
        "gene_to_trx": genome["gene_to_trx"],
        "trx_to_exons": genome["trx_to_exons"],
        "trx_to_introns": genome["trx_to_introns"],
        "gene_to_intergenic": genome["gene_to_intergenic"],
        "reference": genome["reference"],
        "logger": FakeLogger(),
        "min_length": 100,
        "minimum_length": 200,
        "seed": 1,
    }
    params.update(kwargs)
    return OneHop(**params)


def forest_from(intervals):
    """Build {chrom: IntervalTree} from (chrom, start, end) tuples."""
    forest = {}
    for chrom, start, end in intervals:
        forest.setdefault(chrom, IntervalTree()).add(start, end, 1)
    return forest


def span_overlaps(forest, segment):
    """Independent overlap check of a segment's genomic span."""
    start, end = sorted([segment.p5_pos, segment.p3_pos])
    tree = forest.get(segment.chrom)
    return tree is not None and len(tree.find(start, end)) > 0


def assert_junction_rule(hop_type, seg1, seg2):
    """Check chromosome/strand relationship of one junction."""
    same_chrom = seg1.chrom == seg2.chrom
    same_strand = seg1.strand == seg2.strand
    expected = {
        "ICRL": (True, True),
        "ICTL": (True, False),
        "ITPL": (False, True),
        "ITTL": (False, False),
    }[hop_type]
    assert (same_chrom, same_strand) == expected, (hop_type, seg1, seg2)


def test_hop_types_constant():
    assert HOP_TYPES == ("ICRL", "ICTL", "ITPL", "ITTL")


@pytest.mark.parametrize("hop_type", HOP_TYPES)
@pytest.mark.parametrize("locus_type", ["exonic", "intronic", "intergenic"])
def test_single_hop_types(genome, hop_type, locus_type):
    one_hop = make_onehop(genome)
    trx = one_hop.transcripts_generator(
        num_of_hops=1,
        num_of_transcripts=15,
        hop_type=hop_type,
        locus_type=locus_type,
    )
    assert len(trx) == 15
    for segments in trx.values():
        assert len(segments) == 2
        assert segments[0].mst_type == hop_type
        assert_junction_rule(hop_type, segments[0], segments[1])


@pytest.mark.parametrize("old_type", OLD_TYPES)
def test_old_types_rejected(genome, old_type):
    one_hop = make_onehop(genome)
    assert set(one_hop.function_dict) == set(HOP_TYPES)
    with pytest.raises(ValueError):
        one_hop.one_hop_generator(old_type, "exonic")


def test_multi_hop_only_new_types(genome):
    one_hop = make_onehop(genome)
    trx = one_hop.transcripts_generator(num_of_hops=3, num_of_transcripts=20)
    seen = Counter()
    for segments in trx.values():
        assert len(segments) == 4
        for seg1, seg2 in zip(segments[:-1], segments[1:], strict=True):
            assert seg1.mst_type in HOP_TYPES
            seen[seg1.mst_type] += 1
            assert_junction_rule(seg1.mst_type, seg1, seg2)
    assert set(seen) == set(HOP_TYPES)


def test_multi_hop_type_probability_is_uniform(genome):
    """Each hop type is drawn with 25% probability."""
    one_hop = make_onehop(genome)
    calls = Counter()

    def stub(name):
        def _hop(current, locus_type, breakpoint_shift, with_microinsertion=False):
            calls[name] += 1
            new = [Segment(mt_len=1000, wt_len=1000, mst_type=name)]
            if not current:
                new.append(Segment(mt_len=1000, wt_len=1000))
            current.extend(new)

        return _hop

    one_hop.function_dict = {name: stub(name) for name in HOP_TYPES}
    random.seed(123)
    n = 8000
    for _ in range(n):
        one_hop.multi_hop_generator(num_of_hops=1)
    assert sum(calls.values()) == n
    for name in HOP_TYPES:
        assert abs(calls[name] / n - 0.25) < 0.02, calls


def test_region_check_unit(genome):
    one_hop = make_onehop(
        genome,
        blacklist=forest_from([("chr1", 1000, 2000)]),
        vntr=forest_from([("chr2", 5000, 5010)]),
    )
    inside_bl = Segment(chrom="chr1", p5_pos=2500, p3_pos=1500)
    inside_vntr = Segment(chrom="chr2", p5_pos=4000, p3_pos=5005)
    outside = Segment(chrom="chr2", p5_pos=5020, p3_pos=6000)
    other_chrom = Segment(chrom="chr3", p5_pos=1000, p3_pos=6000)
    assert not one_hop.is_allowed_region(inside_bl)
    assert not one_hop.is_allowed_region(inside_vntr)
    assert one_hop.is_allowed_region(outside)
    assert one_hop.is_allowed_region(other_chrom)
    # VNTR check extends the span end by 1 bp (the VCF junction base at the span
    # end lies just outside the half-open span); blacklist check is exact.
    assert not one_hop.is_allowed_region(
        Segment(chrom="chr2", p5_pos=4000, p3_pos=5000)
    )
    assert one_hop.is_allowed_region(Segment(chrom="chr2", p5_pos=3000, p3_pos=4999))
    assert one_hop.is_allowed_region(Segment(chrom="chr2", p5_pos=5010, p3_pos=6000))
    assert one_hop.is_allowed_region(Segment(chrom="chr1", p5_pos=2000, p3_pos=2500))
    assert one_hop.is_allowed_region(Segment(chrom="chr1", p5_pos=500, p3_pos=1000))


@pytest.mark.parametrize("which", ["vntr", "blacklist"])
@pytest.mark.parametrize("hop_type", HOP_TYPES)
def test_events_avoid_filtered_regions(genome, which, hop_type):
    # mask a small window inside every third gene
    masked = []
    for i, (_name, (chrom, start, _end)) in enumerate(
        sorted(genome["gene_spans"].items())
    ):
        if i % 3 == 0:
            masked.append((chrom, start + 300, start + 310))
    forest = forest_from(masked)
    one_hop = make_onehop(genome, **{which: forest})
    trx = one_hop.transcripts_generator(
        num_of_hops=1, num_of_transcripts=20, hop_type=hop_type, locus_type="exonic"
    )
    multi = make_onehop(genome, **{which: forest}).transcripts_generator(
        num_of_hops=3, num_of_transcripts=10
    )
    for segments in list(trx.values()) + list(multi.values()):
        for segment in segments:
            assert not span_overlaps(forest, segment), segment


def test_unfiltered_events_do_hit_masked_regions(genome):
    """Sanity check: without filtering, masked windows are actually reachable."""
    masked = [
        (chrom, start + 300, start + 310)
        for i, (name, (chrom, start, end)) in enumerate(
            sorted(genome["gene_spans"].items())
        )
        if i % 3 == 0
    ]
    forest = forest_from(masked)
    trx = make_onehop(genome).transcripts_generator(
        num_of_hops=1, num_of_transcripts=40, hop_type="ICRL", locus_type="exonic"
    )
    assert any(span_overlaps(forest, s) for segs in trx.values() for s in segs)


def test_bundled_vntr_bed(tmp_path):
    path = default_vntr_bed()
    with gzip.open(path, "rt") as f:
        assert sum(1 for _ in f) == 318457
    forest = bed_to_interval_tree(path)
    assert "chr1" in forest
    assert len(forest["chr1"].find(10000, 10468)) > 0
    # plain BED with extra columns / header lines is also accepted
    plain = tmp_path / "x.bed"
    plain.write_text("track name=x\n#c\nchr1\t5\t10\tfoo\n\n")
    assert len(bed_to_interval_tree(str(plain))["chr1"].find(0, 6)) == 1


@pytest.mark.parametrize("hop_type", HOP_TYPES)
def test_vcf_and_gtf_use_new_types(genome, tmp_path, hop_type):
    one_hop = make_onehop(genome)
    trx = one_hop.transcripts_generator(
        num_of_hops=1,
        num_of_transcripts=5,
        hop_type=hop_type,
        locus_type="intronic",
        with_microinsertion=True,
    )
    vcf = tmp_path / f"{hop_type}.vcf"
    writer = SimVCFWriter(str(vcf), genome["reference"], FakeLogger())
    writer.open()
    writer.write_data(trx)
    writer.close()
    text = vcf.read_text()
    for t in HOP_TYPES:
        assert f"##ALT=<ID={t}," in text
    body = [line for line in text.splitlines() if not line.startswith("#")]
    linktypes = {
        field.split("=")[1]
        for line in body
        for field in line.split("\t")[7].split(";")
        if field.startswith("LINKTYPE=")
    }
    assert linktypes == {hop_type}
    assert "##INFO=<ID=LINKTYPE," in text and "SVTYPE" not in text
    assert f"\t<{hop_type}>\t" in text
    # microinsertion is reported ScanMST-style as INSSEQ on the junction record,
    # not as a separate INS record
    assert (
        '##INFO=<ID=INSSEQ,Number=1,Type=String,Description="MicroInsertion sequence">'
        in text
    )
    assert "<INS>" not in text and "LINKTYPE=INS" not in text
    assert len(body) == len(trx)
    expected = {}
    for segments in trx.values():
        seg = segments[0]
        ins = seg.insertion if seg.strand == "+" else reverse_complement(seg.insertion)
        expected[(seg.chrom, str(seg.p3_pos + 1))] = ins
    for line in body:
        fields = line.split("\t")
        info = dict(kv.split("=", 1) for kv in fields[7].split(";"))
        assert re.fullmatch("[ACGT]+", info["INSSEQ"])
        assert info["INSSEQ"] == expected[(fields[0], fields[1])]
    for old in OLD_TYPES:
        assert f"LINKTYPE={old};" not in text and f"<{old}>" not in text
    if hop_type in ("ITPL", "ITTL"):
        assert all("SVLEN=0;" in line for line in body if f"<{hop_type}>" in line)

    gtf = tmp_path / f"{hop_type}.gtf"
    gtf_writer = GTFWriter(str(gtf), FakeLogger())
    gtf_writer.open()
    for trx_id in trx:
        gtf_writer.write_data(trx[trx_id], trx_id)
    gtf_writer.close()
    gtf_text = gtf.read_text()
    assert 'segment_id "001"' in gtf_text
    assert "mega_exon_id" not in gtf_text
    assert "\tinsertion\t" in gtf_text


def test_cli_options():
    parser = parse_args()
    base = ["-g", "a.gtf", "-r", "ref.fa"]
    for t in HOP_TYPES:
        assert parser.parse_args(base + ["--event-type", t]).event_type == t
    assert parser.parse_args(base).event_type == "ICRL"
    for old in OLD_TYPES:
        with pytest.raises(SystemExit):
            parser.parse_args(base + ["--event-type", old])
    opts = parser.parse_args(base + ["-b", "bl.bed", "--vntr", "v.bed"])
    assert opts.blacklist == "bl.bed" and opts.vntr == "v.bed"
    assert parser.parse_args(base).vntr is None
    with pytest.raises(SystemExit):
        parser.parse_args(base + ["--strand-constraint", "same"])


def test_load_region_filters_defaults_to_bundled_vntr(tmp_path):
    from scanmst_simulator.main import load_region_filters

    bl_forest, vntr_forest = load_region_filters(None, None, FakeLogger())
    assert bl_forest is None
    assert len(vntr_forest["chr1"].find(10000, 10468)) > 0
    custom = tmp_path / "v.bed"
    custom.write_text("chrZ 1 5\n")
    _, vntr_forest = load_region_filters(None, str(custom), FakeLogger())
    assert set(vntr_forest) == {"chrZ"}


def test_vntr_chrom_mismatch_warns():
    from scanmst_simulator.main import check_vntr_chroms

    warnings = []

    class Logger(FakeLogger):
        def warning(self, msg):
            warnings.append(msg)

    check_vntr_chroms({"1": []}, forest_from([("chr1", 0, 10)]), Logger())
    assert warnings
    warnings.clear()
    check_vntr_chroms({"chr1": []}, forest_from([("chr1", 0, 10)]), Logger())
    assert not warnings


def test_removed_cli_options():
    parser = parse_args()
    base = ["-g", "a.gtf", "-r", "ref.fa"]
    with pytest.raises(SystemExit):
        parser.parse_args(base + ["--min-dup-exons-length", "200"])


@pytest.mark.parametrize("hop_type", ["ICRL", "ICTL"])
def test_intra_chromosomal_svlen_nonzero(genome, tmp_path, hop_type):
    trx = make_onehop(genome).transcripts_generator(
        num_of_hops=1, num_of_transcripts=5, hop_type=hop_type, locus_type="exonic"
    )
    vcf = tmp_path / "x.vcf"
    writer = SimVCFWriter(str(vcf), genome["reference"], FakeLogger())
    writer.open()
    writer.write_data(trx)
    writer.close()
    body = [line for line in vcf.read_text().splitlines() if not line.startswith("#")]
    assert body and all("SVLEN=0;" not in line for line in body)
    # no microinsertion requested -> INSSEQ=.
    assert all(";INSSEQ=.;" in line for line in body)


def test_multi_hop_vcf(genome, tmp_path):
    trx = make_onehop(genome).transcripts_generator(
        num_of_hops=3, num_of_transcripts=20
    )
    vcf = tmp_path / "multi.vcf"
    writer = SimVCFWriter(str(vcf), genome["reference"], FakeLogger())
    writer.open()
    writer.write_data(trx)
    writer.close()
    body = [line for line in vcf.read_text().splitlines() if not line.startswith("#")]
    svtypes = {line.split("\t")[4].strip("<>") for line in body}
    assert svtypes <= set(HOP_TYPES) and len(svtypes) >= 3


def locus_type_of(genome, segment):
    """Classify a segment as exonic/intronic/intergenic from its intervals."""
    (trx,) = genome["gene_to_trx"][segment.locus]
    exons = genome["trx_to_exons"][trx]
    introns = genome["trx_to_introns"][trx]

    def inside(iv, pool):
        return any(iv.start >= p.start and iv.end <= p.end for p in pool)

    if all(inside(iv, exons) for iv in segment.exons):
        return "exonic"
    if len(segment.exons) == 1 and inside(segment.exons[0], introns):
        return "intronic"
    chrom, start, end = genome["gene_spans"][segment.locus]
    (iv,) = segment.exons
    assert iv.chrom == chrom and (iv.end <= start or iv.start >= end), segment
    return "intergenic"


@pytest.mark.parametrize("locus_type", ["random", *LOCUS_TYPES])
def test_multi_hop_locus_type_draw(genome, locus_type):
    """'random' draws each locus type with 1/3 chance; a fixed type is always used."""
    one_hop = make_onehop(genome)
    calls = Counter()

    def _hop(current, locus_type, breakpoint_shift, with_microinsertion=False):
        calls[locus_type] += 1
        new = [Segment(mt_len=1000, wt_len=1000, mst_type="ICRL")]
        if not current:
            new.append(Segment(mt_len=1000, wt_len=1000))
        current.extend(new)

    one_hop.function_dict = {name: _hop for name in HOP_TYPES}
    random.seed(123)
    n = 6000
    for _ in range(n):
        one_hop.multi_hop_generator(num_of_hops=1, locus_type=locus_type)
    assert sum(calls.values()) == n
    if locus_type == "random":
        assert set(calls) == set(LOCUS_TYPES)
        for name in LOCUS_TYPES:
            assert abs(calls[name] / n - 1 / 3) < 0.02, calls
    else:
        assert set(calls) == {locus_type}


def test_multi_hop_locus_type_invalid(genome):
    with pytest.raises(ValueError):
        make_onehop(genome).multi_hop_generator(num_of_hops=2, locus_type="utr")


@pytest.mark.parametrize("locus_type", ["random", *LOCUS_TYPES])
def test_multi_hop_segment_locus_types(genome, locus_type):
    """Segment 1 is exonic; segments 2+ follow the requested locus type."""
    one_hop = make_onehop(genome)
    trx = one_hop.transcripts_generator(
        num_of_hops=3, num_of_transcripts=15, locus_type=locus_type
    )
    seen = Counter()
    for segments in trx.values():
        assert len(segments) == 4
        assert locus_type_of(genome, segments[0]) == "exonic"
        for seg in segments[1:]:
            seen[locus_type_of(genome, seg)] += 1
    if locus_type == "random":
        assert set(seen) == set(LOCUS_TYPES), seen
    else:
        assert set(seen) == {locus_type}, seen


def test_cli_multi_locus_types():
    parser = parse_args()
    base = ["-g", "a.gtf", "-r", "ref.fa"]
    assert parser.parse_args(base).multi_locus_types == "random"
    for t in ("random", *LOCUS_TYPES):
        assert (
            parser.parse_args(base + ["--multi-locus-types", t]).multi_locus_types == t
        )
    with pytest.raises(SystemExit):
        parser.parse_args(base + ["--multi-locus-types", "utr"])


def _interval_snapshot(genome):
    introns = {
        trx: [(iv.start, iv.end) for iv in ivs]
        for trx, ivs in genome["trx_to_introns"].items()
    }
    intergenic = {
        gene: {side: (iv.start, iv.end) for side, iv in sides.items()}
        for gene, sides in genome["gene_to_intergenic"].items()
    }
    return introns, intergenic


def _shifted_exonic_ref_seq(one_hop, segment):
    """Reference of an exonic segment's rows, stretched to p5_pos / p3_pos.

    Rows are the unshifted exons in genomic order; p5_pos / p3_pos include the
    breakpoint_shift ('+': p5 = genomic left end, p3 = right end; '-': swapped).
    """
    rows = [(iv.chrom, iv.start, iv.end) for iv in segment.exons]
    if segment.strand == "+":
        left, right = segment.p5_pos, segment.p3_pos
    else:
        left, right = segment.p3_pos, segment.p5_pos
    rows[0] = (rows[0][0], left, rows[0][2])
    rows[-1] = (rows[-1][0], rows[-1][1], right)
    seq = "".join(one_hop.reference_io[c][s:e].seq for c, s, e in rows)
    return seq if segment.strand == "+" else reverse_complement(seq)


def test_intronic_intergenic_draws_do_not_modify_annotation(genome):
    """Intronic/intergenic draws leave the annotation intervals untouched.

    Truncating a segment to max_length must not shorten the shared interval:
    later exonic segments next to such an intron would take their
    breakpoint_shift extension from the wrong bases.
    """
    before = _interval_snapshot(genome)
    one_hop = make_onehop(genome, max_length=INTRON_LEN // 2, breakpoint_shift=50)
    trx = one_hop.transcripts_generator(
        num_of_hops=2, num_of_transcripts=60, locus_type="random"
    )
    assert _interval_snapshot(genome) == before
    n_exonic = 0
    for segments in trx.values():
        for seg in segments:
            if locus_type_of(genome, seg) == "exonic":
                n_exonic += 1
                assert seg.mt_seq == _shifted_exonic_ref_seq(one_hop, seg), seg
    assert n_exonic >= 60
