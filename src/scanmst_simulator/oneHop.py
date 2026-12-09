#!/usr/bin/env python
"""Core simulation of multi-segment transcripts (MSTs).

An MST is a chain of genomic segments joined end to end. Each junction ("hop")
connects the 3' end of one segment to the 5' end of the next, and has one of the
four types in ``HOP_TYPES``:

==== ======================== =====================================
Type Chromosomes              Strands of the two joined segments
==== ======================== =====================================
ICRL same chromosome          same strand
ICTL same chromosome          opposite strands
ITPL different chromosomes    same strand
ITTL different chromosomes    opposite strands
==== ======================== =====================================

"""

import random
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from bx.intervals.intersection import IntervalTree
from pyfaidx import Fasta  # type: ignore
from pyfaidx import FastaNotFoundError

from scanmst_simulator import LoggerType

from .exception import NumberOfHopIsNotValidError

# Supported hop types:
#   ICRL: intra-chromosomal, same strand
#   ICTL: intra-chromosomal, opposite strand
#   ITPL: inter-chromosomal, two connected segments on the same strand
#   ITTL: inter-chromosomal, two connected segments on different (opposite) strands
HOP_TYPES: tuple[str, ...] = ("ICRL", "ICTL", "ITPL", "ITTL")

# locus types a segment can be drawn from
LOCUS_TYPES: tuple[str, ...] = ("exonic", "intronic", "intergenic")


def obtain_microinsertion(max_length) -> str:
    """Obtain random microinsertion sequence."""
    # choose from all bases, i.e., A,T,C,G
    random_length = random.randint(1, max_length)
    letters = "ATCG"
    result_str = "".join(random.choice(letters) for i in range(random_length))
    return result_str


@dataclass
class Segment:
    """One genomic segment of an MST.

    Coordinates are 0-based genomic positions. ``p5_pos`` / ``p3_pos`` are the
    segment's 5' and 3' ends *in transcript orientation*: on the '+' strand
    ``p5_pos < p3_pos``, on the '-' strand ``p5_pos > p3_pos``. A junction joins
    ``p3_pos`` of one segment to ``p5_pos`` of the next.

    Attributes:
        chrom: chromosome of the segment.
        locus: gene the segment was taken from.
        locus_strand: strand of that gene.
        strand: strand the segment is read on (same as ``locus_strand`` here).
        exons: genomic intervals making up the segment (exons, or a single
            intron / intergenic interval).
        p5_pos: 5' end, including any ``breakpoint_shift``.
        p3_pos: 3' end, including any ``breakpoint_shift``.
        p5_pos_wo_shift: 5' end at the exon boundary, before ``breakpoint_shift``.
        p3_pos_wo_shift: 3' end at the exon boundary, before ``breakpoint_shift``.
        wt_seq: wild-type (annotated) transcript sequence of the source gene.
        mt_seq: sequence of this segment, in transcript orientation.
        mt_len: length of ``mt_seq``.
        wt_len: length of ``wt_seq``.
        mst_type: hop type of the junction leaving this segment's 3' end
            (None for the last segment of an MST).
        insertion: microinsertion inserted at that junction, 5' to 3'.
    """

    chrom: str | None = None
    locus: str | None = None
    locus_strand: str | None = None
    strand: str | None = None
    exons: list[Any] | None = None
    p5_pos: int | None = None
    p3_pos: int | None = None
    p5_pos_wo_shift: int | None = None
    p3_pos_wo_shift: int | None = None
    wt_seq: str | None = None
    mt_seq: str | None = None
    mt_len: int = 0
    wt_len: int = 0
    mst_type: str | None = None
    insertion: str | None = None

    def __hash__(self) -> int:
        """Hash a segment (used to detect duplicate multi-hop MSTs by their first segment)."""
        return (
            hash(self.chrom)
            ^ hash(self.p5_pos_wo_shift)
            ^ hash(self.p3_pos_wo_shift)
            ^ hash(self.mst_type)
            ^ hash(self.strand)
            ^ hash(self.locus)
        )

    def __repr__(self) -> str:
        """Get a string representation of a Segment."""
        exons_repr = (
            "|".join([f"{i.start}-{i.end}" for i in self.exons])
            if self.exons
            else "None"
        )  # type: ignore
        return (
            (
                f"Segment({self.chrom}:{self.exons[0].start}-{self.exons[-1].end}:{self.strand}, "
                f"{exons_repr}, {self.mst_type}, 5p:{self.p5_pos}, "
                f"3p:{self.p3_pos}, "
                f"locus={self.locus}:{self.locus_strand}) "
            )
            if self.exons
            else "None"
        )


class OneHop:
    """Generate single-hop and multi-hop MSTs from a parsed annotation.

    The annotation dictionaries come from ``GTFReader``. Genes in
    ``chrom_to_genes`` are ordered by genomic position, which the intra-
    chromosomal hoppers rely on to pick a nearby partner gene.
    """

    def __init__(
        self,
        chrom_to_genes: dict,
        gene_to_trx: dict,
        trx_to_exons: dict,
        trx_to_introns: dict,
        gene_to_intergenic: dict,
        reference: str,
        logger: LoggerType,
        blacklist: dict[str, IntervalTree] | None = None,
        vntr: dict[str, IntervalTree] | None = None,
        shift: int = 7,
        breakpoint_shift: int = 0,
        max_length: int = 300,
        min_length: int = 200,
        minimum_length: int = 400,
        max_microinsertion_length: int = 20,
        seed: int | None = None,
    ) -> None:
        """Initialize OneHop.

        :param chrom_to_genes: chrom => list((gene_name, strand))
        :param gene_to_trx: gene => set(transcript_id))
        :param trx_to_exons: transcript_id => [exon:HTSeq.GenomicInterval]
        :param trx_to_introns: transcript_id => [intron:HTSeq.GenomicInterval]
        :param gene_to_intergenic: gene => {"upstream": (start, end), "downstream": (start, end)}
        :param reference: reference fasta file
        :param logger: logger
        :param blacklist: a dictionary of IntervalTree for blacklist regions
        :param vntr: a dictionary of IntervalTree for VNTR regions
        :param max_length: max_length of MT seq for intergenic and intronic
        :param min_length: min_length of MT seq of segment
        :param minimum_length: minimum_length of transcript (including MT and WT)
        :param breakpoint_shift: the maximum shift for breakpoints, (0) no shift, using exon-intron boundaries
                                 (+) shift to intronic region, (-) shift to exonic region.
        """
        if seed is not None:
            self.set_random_seed(seed)

        self.chrom_to_genes = chrom_to_genes
        self.available_chroms = list(chrom_to_genes)
        self.gene_to_trx = gene_to_trx
        self.gene_to_intergenic = gene_to_intergenic
        self.trx_to_exons = trx_to_exons
        self.trx_to_introns = trx_to_introns
        self.reference = Path(reference)
        if not self.reference.exists():
            raise FastaNotFoundError
        self.reference_io = Fasta(reference, sequence_always_upper=True)
        self.blacklist = blacklist
        self.vntr = vntr
        self.logger = logger
        self.shift = shift
        self.breakpoint_shift = breakpoint_shift
        self.max_length = max_length
        self.min_length = min_length
        self.minimum_length = minimum_length
        self.max_microinsertion_length = max_microinsertion_length
        self.function_dict = {
            # intra-chromosomal, same strand (formerly TDUP)
            "ICRL": self._icrl_hopper,
            # intra-chromosomal, opposite strand (formerly INV)
            "ICTL": self._ictl_hopper,
            # inter-chromosomal, same strand (formerly TRA)
            "ITPL": self._itpl_hopper,
            # inter-chromosomal, opposite strand (formerly TRA)
            "ITTL": self._ittl_hopper,
        }

    def set_random_seed(self, seed) -> None:
        """Set the random seed."""
        random.seed(seed)

    @staticmethod
    def _overlaps(
        forest: dict[str, IntervalTree] | None, segment: Segment, end_pad: int = 0
    ) -> bool:
        """Check if a segment overlaps any interval in the forest.

        Uses the half-open genomic span of the segment, with its end extended by
        `end_pad` bp.
        """
        # no BED file provided, no need to check
        if forest is None:
            return False
        chrom = segment.chrom
        if chrom not in forest:
            return False
        if segment.p5_pos is None or segment.p3_pos is None:
            raise ValueError(f"Segment without breakpoint positions: {segment!r}")
        start, end = sorted([segment.p5_pos, segment.p3_pos])
        return len(forest[chrom].find(start, end + end_pad)) > 0

    def is_not_in_blacklist_region(self, segment: Segment) -> bool:
        """Check if the input segment is outside the defined blacklist regions."""
        return not self._overlaps(self.blacklist, segment)

    def is_not_in_vntr_region(self, segment: Segment) -> bool:
        """Check if the input segment is outside the VNTR regions.

        The span end is extended by 1 bp: the VCF reports junctions at
        p3_pos+1 / p5_pos+1 (1-based), which for the span's end coordinate is
        the base right after the half-open span, so it must avoid VNTRs too.
        """
        return not self._overlaps(self.vntr, segment, end_pad=1)

    def is_allowed_region(self, segment: Segment) -> bool:
        """Check if the segment (and its junction ends) avoids blacklist and VNTR regions."""
        return self.is_not_in_blacklist_region(segment) and self.is_not_in_vntr_region(
            segment
        )

    def gen_segment(
        self,
        locus: str,
        strand: str,
        locus_type: str,
        direction: str,
        breakpoint_shift: int,
        mst_type: str | None = None,
    ) -> Segment:
        """Generate one segment of a random transcript of ``locus``.

        ``direction`` says which side of the junction the segment is on:

        * ``"upstream"``: the segment *ends* at the junction. For exonic segments
          this is the 5' part of the transcript (first exon up to an exon in the
          first half of the transcript).
        * ``"downstream"``: the segment *starts* at the junction. For exonic
          segments this is the 3' part (an exon in the second half up to the
          last exon).

        For ``locus_type`` "intronic" one random intron is used, and for
        "intergenic" the gene's upstream/downstream intergenic gap; both are
        truncated to ``max_length`` bp.

        ``breakpoint_shift`` moves the junction breakpoint of exonic segments:
        0 keeps it at the exon-intron boundary, > 0 moves it up to that many bp
        into the adjacent intron, < 0 up to that many bp into the exon.

        Transcripts with fewer than 3 exons cannot be used; an empty
        ``Segment()`` (``chrom`` None) is returned and the caller retries.
        """
        # sorted: set iteration order depends on PYTHONHASHSEED, which would make
        # runs with the same --seed irreproducible
        _trxs = sorted(self.gene_to_trx[locus])
        # some genes in refseq annotation may not have corresponding transcripts: e.g., LOC105376670
        if len(_trxs) == 0:
            return Segment()
        _tgt_trx = random.choice(_trxs)
        _chrom = self.trx_to_exons[_tgt_trx][0].chrom
        _num_exon = len(self.trx_to_exons[_tgt_trx])
        # We only consider transcript with >= 3 exons
        if _num_exon <= 2:
            return Segment()

        # WT sequence: the whole annotated transcript in transcript orientation
        # (written to <prefix>.WT.fa); empty for intergenic segments
        wt_seq = ""
        if locus_type == "exonic" or locus_type == "intronic":
            if strand == "+":
                for exon in self.trx_to_exons[_tgt_trx]:
                    wt_seq += self.reference_io[exon.chrom][exon.start : exon.end].seq
            else:
                for exon in self.trx_to_exons[_tgt_trx][::-1]:
                    wt_seq += self.reference_io[exon.chrom][
                        exon.start : exon.end
                    ].reverse.complement.seq

        r_segment = []
        mt_seq = ""
        if locus_type == "exonic":
            # The junction exon is drawn from the first half of the transcript for
            # upstream segments and from the second half for downstream ones, so
            # both kinds keep a reasonable number of exons. Exons are stored in
            # genomic order, so on the '-' strand the halves are swapped.
            _upstream_choice_exon_num = round(_num_exon / 2)
            _downstream_choice_exon_num = _num_exon - _upstream_choice_exon_num
            if direction == "upstream":
                if strand == "+":
                    # '+' upstream: exons[0..k], junction after exon k
                    tgt_exon_index = random.choice(range(_upstream_choice_exon_num))
                    # list of GenomicInterval
                    _segment = self.trx_to_exons[_tgt_trx][: tgt_exon_index + 1]
                    for exon in _segment:
                        mt_seq += self.reference_io[exon.chrom][
                            exon.start : exon.end
                        ].seq

                    adjacent_intron = self.trx_to_introns[_tgt_trx][tgt_exon_index]
                    last_exon = self.trx_to_exons[_tgt_trx][tgt_exon_index]
                    # breakpoint_shift > 0: extend the segment up to that many bp
                    # into the adjacent intron; < 0: trim up to that many bp off
                    # the junction exon (same pattern in the three branches below)
                    if breakpoint_shift > 0:
                        maximum_breakpoint_pos = min(
                            adjacent_intron.end,
                            breakpoint_shift + adjacent_intron.start,
                        )
                        breakpoint_position = random.randrange(
                            adjacent_intron.start, maximum_breakpoint_pos
                        )
                        mt_seq += self.reference_io[exon.chrom][
                            adjacent_intron.start : breakpoint_position
                        ].seq
                        p5_pos, p3_pos = _segment[0].start, breakpoint_position
                    elif breakpoint_shift < 0:
                        maximum_breakpoint_pos = max(
                            last_exon.start,
                            last_exon.end + breakpoint_shift,
                        )
                        breakpoint_position = random.randrange(
                            maximum_breakpoint_pos, last_exon.end
                        )
                        mt_seq = mt_seq[: -(last_exon.end - breakpoint_position)]
                        p5_pos, p3_pos = _segment[0].start, breakpoint_position
                    else:
                        p5_pos, p3_pos = _segment[0].start, _segment[-1].end
                    p5_pos_wo_shift, p3_pos_wo_shift = (
                        _segment[0].start,
                        _segment[-1].end,
                    )
                # strand (-)
                else:
                    # '-' upstream: exons[k..], read high -> low; junction at the
                    # genomic start of exon k
                    tgt_exon_index = random.choice(
                        range(_downstream_choice_exon_num, _num_exon)
                    )
                    _segment = self.trx_to_exons[_tgt_trx][tgt_exon_index:]
                    for exon in _segment[::-1]:
                        mt_seq += self.reference_io[exon.chrom][
                            exon.start : exon.end
                        ].reverse.complement.seq

                    adjacent_intron = self.trx_to_introns[_tgt_trx][tgt_exon_index - 1]
                    last_exon = self.trx_to_exons[_tgt_trx][tgt_exon_index]
                    if breakpoint_shift > 0:
                        maximum_breakpoint_pos = max(
                            adjacent_intron.start,
                            adjacent_intron.end - breakpoint_shift,
                        )
                        breakpoint_position = random.randrange(
                            maximum_breakpoint_pos, adjacent_intron.end
                        )
                        mt_seq += self.reference_io[exon.chrom][
                            breakpoint_position : adjacent_intron.end
                        ].reverse.complement.seq

                        p5_pos, p3_pos = _segment[-1].end, breakpoint_position
                    elif breakpoint_shift < 0:
                        maximum_breakpoint_pos = min(
                            last_exon.end,
                            last_exon.start - breakpoint_shift,
                        )
                        breakpoint_position = random.randrange(
                            last_exon.start, maximum_breakpoint_pos
                        )
                        trim = breakpoint_position - last_exon.start
                        if trim > 0:
                            mt_seq = mt_seq[:-trim]
                        p5_pos, p3_pos = _segment[-1].end, breakpoint_position
                    else:
                        p5_pos, p3_pos = _segment[-1].end, _segment[0].start
                    p5_pos_wo_shift, p3_pos_wo_shift = (
                        _segment[-1].end,
                        _segment[0].start,
                    )
            # downstream direction
            else:
                if strand == "+":
                    # '+' downstream: exons[k..], junction before exon k
                    tgt_exon_index = random.choice(
                        range(_upstream_choice_exon_num, _num_exon)
                    )
                    _segment = self.trx_to_exons[_tgt_trx][tgt_exon_index:]
                    for exon in _segment:
                        mt_seq += self.reference_io[exon.chrom][
                            exon.start : exon.end
                        ].seq

                    adjacent_intron = self.trx_to_introns[_tgt_trx][tgt_exon_index - 1]
                    first_exon = self.trx_to_exons[_tgt_trx][tgt_exon_index]
                    if breakpoint_shift > 0:
                        maximum_breakpoint_pos = max(
                            adjacent_intron.start,
                            adjacent_intron.end - breakpoint_shift,
                        )
                        breakpoint_position = random.randrange(
                            maximum_breakpoint_pos, adjacent_intron.end
                        )
                        mt_seq = (
                            self.reference_io[exon.chrom][
                                breakpoint_position : adjacent_intron.end
                            ].seq
                            + mt_seq
                        )
                        p5_pos, p3_pos = breakpoint_position, _segment[-1].end

                    elif breakpoint_shift < 0:
                        maximum_breakpoint_pos = min(
                            first_exon.end,
                            first_exon.start - breakpoint_shift,
                        )
                        breakpoint_position = random.randrange(
                            first_exon.start, maximum_breakpoint_pos
                        )
                        mt_seq = mt_seq[(breakpoint_position - first_exon.start) :]
                        p5_pos, p3_pos = breakpoint_position, _segment[-1].end
                    else:
                        p5_pos, p3_pos = _segment[0].start, _segment[-1].end
                    p5_pos_wo_shift, p3_pos_wo_shift = (
                        _segment[0].start,
                        _segment[-1].end,
                    )
                # strand (-)
                else:
                    # '-' downstream: exons[0..k], read high -> low; junction at the
                    # genomic end of exon k
                    tgt_exon_index = random.choice(range(_downstream_choice_exon_num))
                    _segment = self.trx_to_exons[_tgt_trx][: tgt_exon_index + 1]
                    for exon in _segment[::-1]:
                        mt_seq += self.reference_io[exon.chrom][
                            exon.start : exon.end
                        ].reverse.complement.seq

                    adjacent_intron = self.trx_to_introns[_tgt_trx][tgt_exon_index]
                    first_exon = self.trx_to_exons[_tgt_trx][tgt_exon_index]
                    if breakpoint_shift > 0:
                        maximum_breakpoint_pos = min(
                            adjacent_intron.end,
                            adjacent_intron.start + breakpoint_shift,
                        )
                        breakpoint_position = random.randrange(
                            adjacent_intron.start, maximum_breakpoint_pos
                        )
                        mt_seq = (
                            self.reference_io[exon.chrom][
                                adjacent_intron.start : breakpoint_position
                            ].reverse.complement.seq
                            + mt_seq
                        )
                        p5_pos, p3_pos = breakpoint_position, _segment[0].start
                    elif breakpoint_shift < 0:
                        maximum_breakpoint_pos = max(
                            first_exon.start,
                            first_exon.end + breakpoint_shift,
                        )
                        breakpoint_position = random.randrange(
                            maximum_breakpoint_pos, first_exon.end
                        )
                        mt_seq = mt_seq[(first_exon.end - breakpoint_position) :]
                        p5_pos, p3_pos = breakpoint_position, _segment[0].start
                    else:
                        p5_pos, p3_pos = _segment[-1].end, _segment[0].start
                    p5_pos_wo_shift, p3_pos_wo_shift = (
                        _segment[-1].end,
                        _segment[0].start,
                    )
            r_segment = _segment
        elif locus_type == "intronic":
            # one random intron of the transcript, regardless of direction
            _num_intron = len(self.trx_to_introns[_tgt_trx])
            tgt_intron_index = random.choice(range(_num_intron))
            # GenomicInterval
            # copy: truncating the shared annotation interval in place would
            # shorten this intron for every later draw, and exonic segments next
            # to it would then take their breakpoint_shift extension from the
            # wrong bases (same for intergenic below)
            _segment = self.trx_to_introns[_tgt_trx][tgt_intron_index].copy()
            if _segment.end - _segment.start > self.max_length:
                _segment.end = _segment.start + self.max_length
            if strand == "+":
                mt_seq += self.reference_io[_segment.chrom][
                    _segment.start : _segment.end
                ].seq
                p5_pos, p3_pos = _segment.start, _segment.end
            else:
                mt_seq += self.reference_io[_segment.chrom][
                    _segment.start : _segment.end
                ].reverse.complement.seq
                p5_pos, p3_pos = _segment.end, _segment.start
            r_segment = [_segment]
            p5_pos_wo_shift, p3_pos_wo_shift = p5_pos, p3_pos

        elif locus_type == "intergenic":
            # the gene's intergenic gap on the requested side (hoppers only ask
            # for "downstream"); see intergenicGTF.gene_to_intergenic_regions
            _segment = self.gene_to_intergenic[locus][direction].copy()
            if _segment.end - _segment.start > self.max_length:
                _segment.end = _segment.start + self.max_length
            if strand == "+":
                mt_seq = self.reference_io[_segment.chrom][
                    _segment.start : _segment.end
                ].seq
                p5_pos, p3_pos = _segment.start, _segment.end
            else:
                mt_seq = self.reference_io[_segment.chrom][
                    _segment.start : _segment.end
                ].reverse.complement.seq
                p5_pos, p3_pos = _segment.end, _segment.start
            r_segment = [_segment]
            p5_pos_wo_shift, p3_pos_wo_shift = p5_pos, p3_pos

        return Segment(
            chrom=_chrom,
            locus=locus,
            locus_strand=strand,
            strand=strand,
            exons=r_segment,
            p5_pos=p5_pos,
            p3_pos=p3_pos,
            p5_pos_wo_shift=p5_pos_wo_shift,
            p3_pos_wo_shift=p3_pos_wo_shift,
            wt_seq=wt_seq,
            mt_seq=mt_seq,
            wt_len=len(wt_seq),
            mt_len=len(mt_seq),
            mst_type=mst_type,
        )

    def _icrl_hopper(
        self, current_segments, locus_type, breakpoint_shift, with_microinsertion=False
    ) -> None:
        """ICRL hopper (formerly TDUP): intra-chromosomal, same strand.

        The partner gene is 2 to ``shift`` + 1 genes away on the same chromosome
        and strand, on the 5' side of the current gene in transcription
        direction. The 3' end of the current segment therefore joins a gene
        that lies upstream of it, the back-splice-like order of a tandem
        duplication.

        Hoppers share one contract:

        * ``current_segments`` empty: start a new MST by appending two segments,
          an exonic "upstream" segment of a random gene and a "downstream"
          segment (of ``locus_type``) of the partner gene.
        * otherwise: extend the MST by one "downstream" segment, joined to the
          last segment; that segment's ``mst_type`` (and microinsertion) is set
          to this hop.

        Each call makes a single attempt (the ``while flag`` loops run once) and
        silently appends nothing if the attempt fails, e.g. no suitable partner,
        a transcript with < 3 exons, or a blacklist/VNTR overlap; the callers
        retry until the MST has the expected number of segments.
        """
        flag = True
        if not current_segments:
            _select_chrom = random.choice(self.available_chroms)
            gene_num_on_select_chrom = len(self.chrom_to_genes[_select_chrom])
            while flag:
                _select_gene1, _select_strand1 = random.choice(
                    self.chrom_to_genes[_select_chrom]
                )
                _index1 = self.chrom_to_genes[_select_chrom].index(
                    (_select_gene1, _select_strand1)
                )
                _segment1 = self.gen_segment(
                    locus=_select_gene1,
                    strand=_select_strand1,
                    locus_type="exonic",
                    direction="upstream",
                    breakpoint_shift=breakpoint_shift,
                    mst_type="ICRL",
                )

                # partner on the 5' side in transcription direction: lower
                # index (genes are sorted by position) for '+', higher for '-'
                _shift = random.choice(range(2, 2 + self.shift))
                _locus_type = locus_type
                if _select_strand1 == "+":
                    _index2 = _index1 - _shift
                else:
                    _index2 = _index1 + _shift
                if 0 <= _index2 < gene_num_on_select_chrom:
                    _select_gene2, _select_strand2 = self.chrom_to_genes[_select_chrom][
                        _index2
                    ]
                    if _segment1.chrom and _select_strand1 == _select_strand2:
                        _segment2 = self.gen_segment(
                            locus=_select_gene2,
                            strand=_select_strand2,
                            locus_type=_locus_type,
                            direction="downstream",
                            breakpoint_shift=breakpoint_shift,
                        )
                        if (
                            _segment2.chrom
                            and self.is_allowed_region(_segment1)
                            and self.is_allowed_region(_segment2)
                        ):
                            # microinsertion at the junction segment1 -> segment2
                            if with_microinsertion:
                                _segment1.insertion = obtain_microinsertion(
                                    self.max_microinsertion_length
                                )
                            current_segments.append(_segment1)
                            current_segments.append(_segment2)
                            flag = False
                flag = False
        else:
            # Extend an existing MST. The last segment's microinsertion and
            # mst_type are set before knowing whether this attempt succeeds; a
            # failed attempt is followed by another hop call that overwrites them.
            if with_microinsertion:
                current_segments[-1].insertion = obtain_microinsertion(
                    self.max_microinsertion_length
                )

            current_segments[-1].mst_type = "ICRL"
            last_segment = current_segments[-1]
            _select_chrom = last_segment.chrom
            _select_gene1, _select_strand1 = (
                last_segment.locus,
                last_segment.locus_strand,
            )
            _index1 = self.chrom_to_genes[_select_chrom].index(
                (_select_gene1, _select_strand1)
            )
            gene_num_on_select_chrom = len(self.chrom_to_genes[_select_chrom])
            flag = True
            while flag:
                # partner on the 5' side in transcription direction: lower
                # index (genes are sorted by position) for '+', higher for '-'
                _shift = random.choice(range(2, 2 + self.shift))
                _locus_type = locus_type
                if _select_strand1 == "+":
                    _index2 = _index1 - _shift
                else:
                    _index2 = _index1 + _shift

                if 0 <= _index2 < gene_num_on_select_chrom:
                    _select_gene2, _select_strand2 = self.chrom_to_genes[_select_chrom][
                        _index2
                    ]
                    if _select_strand1 == _select_strand2:
                        _segment2 = self.gen_segment(
                            locus=_select_gene2,
                            strand=_select_strand2,
                            locus_type=_locus_type,
                            direction="downstream",
                            breakpoint_shift=breakpoint_shift,
                        )
                        if _segment2.chrom and self.is_allowed_region(_segment2):
                            current_segments.append(_segment2)
                            flag = False
                flag = False
            return None

    def _ictl_hopper(
        self, current_segments, locus_type, breakpoint_shift, with_microinsertion=False
    ) -> None:
        """ICTL hopper (formerly INV): intra-chromosomal, opposite strand.

        The partner gene is 2 to ``shift`` + 1 genes away on either side on the
        same chromosome and must be on the opposite strand, as with an
        inversion. See ``_icrl_hopper`` for the contract shared by all hoppers.
        """
        flag = True
        if not current_segments:
            _select_chrom = random.choice(self.available_chroms)
            gene_num_on_select_chrom = len(self.chrom_to_genes[_select_chrom])
            while flag:
                _select_gene1, _select_strand1 = random.choice(
                    self.chrom_to_genes[_select_chrom]
                )
                _index1 = self.chrom_to_genes[_select_chrom].index(
                    (_select_gene1, _select_strand1)
                )
                _segment1 = self.gen_segment(
                    locus=_select_gene1,
                    strand=_select_strand1,
                    locus_type="exonic",
                    direction="upstream",
                    breakpoint_shift=breakpoint_shift,
                    mst_type="ICTL",
                )

                # partner 2..shift+1 genes away on either side
                _shift = random.choice(
                    [-x for x in range(2, 2 + self.shift)]
                    + list(range(2, 2 + self.shift))
                )
                _locus_type = locus_type
                _index2 = _index1 + _shift
                if 0 <= _index2 < gene_num_on_select_chrom:
                    _select_gene2, _select_strand2 = self.chrom_to_genes[_select_chrom][
                        _index2
                    ]
                    if _segment1.chrom and _select_strand1 != _select_strand2:
                        _segment2 = self.gen_segment(
                            locus=_select_gene2,
                            strand=_select_strand2,
                            locus_type=_locus_type,
                            direction="downstream",
                            breakpoint_shift=breakpoint_shift,
                        )

                        if (
                            _segment2.chrom
                            and self.is_allowed_region(_segment1)
                            and self.is_allowed_region(_segment2)
                        ):
                            # microinsertion at the junction segment1 -> segment2
                            if with_microinsertion:
                                _segment1.insertion = obtain_microinsertion(
                                    self.max_microinsertion_length
                                )
                            current_segments.append(_segment1)
                            current_segments.append(_segment2)
                            flag = False
                flag = False
        else:
            # Extend an existing MST. The last segment's microinsertion and
            # mst_type are set before knowing whether this attempt succeeds; a
            # failed attempt is followed by another hop call that overwrites them.
            if with_microinsertion:
                current_segments[-1].insertion = obtain_microinsertion(
                    self.max_microinsertion_length
                )
            current_segments[-1].mst_type = "ICTL"
            last_segment = current_segments[-1]
            _select_chrom = last_segment.chrom
            gene_num_on_select_chrom = len(self.chrom_to_genes[_select_chrom])
            _select_gene1, _select_strand1 = (
                last_segment.locus,
                last_segment.locus_strand,
            )
            _index1 = self.chrom_to_genes[_select_chrom].index(
                (_select_gene1, _select_strand1)
            )

            flag = True
            while flag:
                # partner 2..shift+1 genes away on either side
                _shift = random.choice(
                    [-x for x in range(2, 2 + self.shift)]
                    + list(range(2, 2 + self.shift))
                )
                _locus_type = locus_type
                _index2 = _index1 + _shift
                if 0 <= _index2 < gene_num_on_select_chrom:
                    _select_gene2, _select_strand2 = self.chrom_to_genes[_select_chrom][
                        _index2
                    ]
                    if _select_strand1 != _select_strand2:
                        _segment2 = self.gen_segment(
                            locus=_select_gene2,
                            strand=_select_strand2,
                            locus_type=_locus_type,
                            direction="downstream",
                            breakpoint_shift=breakpoint_shift,
                        )
                        if _segment2.chrom and self.is_allowed_region(_segment2):
                            current_segments.append(_segment2)
                            flag = False
                flag = False
            return None

    def _inter_chrom_hopper(
        self,
        current_segments,
        locus_type,
        breakpoint_shift,
        with_microinsertion=False,
        *,
        same_strand: bool,
        mst_type: str,
    ) -> None:
        """Inter-chromosomal hopper (formerly TRA), shared by ITPL and ITTL.

        The partner gene is a random gene on a different chromosome. See
        ``_icrl_hopper`` for the contract shared by all hoppers.

        :param same_strand: True (ITPL) requires the two connected segments on the
                            same strand; False (ITTL) requires different strands.
        :param mst_type: "ITPL" or "ITTL"
        """

        def _strand_ok(strand1, strand2) -> bool:
            """Apply the ITPL/ITTL strand rule to the two joined segments."""
            return (strand1 == strand2) if same_strand else (strand1 != strand2)

        flag = True
        if not current_segments:
            # two distinct chromosomes, one random gene on each
            _select_chrom1, _select_chrom2 = random.sample(self.available_chroms, k=2)
            while flag:
                _select_gene1, _select_strand1 = random.choice(
                    self.chrom_to_genes[_select_chrom1]
                )
                _select_gene2, _select_strand2 = random.choice(
                    self.chrom_to_genes[_select_chrom2]
                )
                _segment1 = self.gen_segment(
                    locus=_select_gene1,
                    strand=_select_strand1,
                    locus_type="exonic",
                    direction="upstream",
                    breakpoint_shift=breakpoint_shift,
                    mst_type=mst_type,
                )

                _locus_type = locus_type
                _segment2 = self.gen_segment(
                    locus=_select_gene2,
                    strand=_select_strand2,
                    locus_type=_locus_type,
                    direction="downstream",
                    breakpoint_shift=breakpoint_shift,
                )
                if (
                    _segment1.chrom
                    and _segment2.chrom
                    and _strand_ok(_select_strand1, _select_strand2)
                    and self.is_allowed_region(_segment1)
                    and self.is_allowed_region(_segment2)
                ):
                    # microinsertion at the junction segment1 -> segment2
                    if with_microinsertion:
                        _segment1.insertion = obtain_microinsertion(
                            self.max_microinsertion_length
                        )
                    current_segments.append(_segment1)
                    current_segments.append(_segment2)
                    flag = False
                flag = False
        else:
            # Extend an existing MST. The last segment's microinsertion and
            # mst_type are set before knowing whether this attempt succeeds; a
            # failed attempt is followed by another hop call that overwrites them.
            if with_microinsertion:
                current_segments[-1].insertion = obtain_microinsertion(
                    self.max_microinsertion_length
                )
            current_segments[-1].mst_type = mst_type
            last_segment = current_segments[-1]
            _select_chrom1 = last_segment.chrom
            _select_strand1 = last_segment.strand
            _locus_type = locus_type
            flag = True
            while flag:
                _select_chrom2 = random.choice(self.available_chroms)
                if _select_chrom1 != _select_chrom2:
                    _select_gene2, _select_strand2 = random.choice(
                        self.chrom_to_genes[_select_chrom2]
                    )
                    _segment2 = self.gen_segment(
                        locus=_select_gene2,
                        strand=_select_strand2,
                        locus_type=_locus_type,
                        direction="downstream",
                        breakpoint_shift=breakpoint_shift,
                    )
                    if (
                        _segment2.chrom
                        and _strand_ok(_select_strand1, _select_strand2)
                        and self.is_allowed_region(_segment2)
                    ):
                        current_segments.append(_segment2)
                        flag = False
                flag = False
            return None

    def _itpl_hopper(
        self, current_segments, locus_type, breakpoint_shift, with_microinsertion=False
    ) -> None:
        """ITPL hopper (formerly TRA): inter-chromosomal, same strand."""
        return self._inter_chrom_hopper(
            current_segments,
            locus_type,
            breakpoint_shift,
            with_microinsertion,
            same_strand=True,
            mst_type="ITPL",
        )

    def _ittl_hopper(
        self, current_segments, locus_type, breakpoint_shift, with_microinsertion=False
    ) -> None:
        """ITTL hopper (formerly TRA): inter-chromosomal, opposite strand."""
        return self._inter_chrom_hopper(
            current_segments,
            locus_type,
            breakpoint_shift,
            with_microinsertion,
            same_strand=False,
            mst_type="ITTL",
        )

    def one_hop_generator(
        self,
        hop_type: str,
        locus_type: str,
        with_microinsertion: bool = False,
    ) -> list[Segment]:
        """Generate one single-hop MST (two segments) of the given hop type.

        Retries until the hopper produced two segments that pass the length
        filters: every segment's MT sequence >= ``min_length`` and both the total
        MT and the total WT length > ``minimum_length``.

        .. note:: hop types: ICRL, ICTL, ITPL, ITTL (see HOP_TYPES)
                  locus_type_choices = ["exonic", "intronic", "intergenic"]
        """
        if hop_type not in self.function_dict:
            raise ValueError(
                f"Unsupported hop type: {hop_type}; choose from {', '.join(HOP_TYPES)}"
            )
        flag = True
        while flag:
            total_segments: list[Segment] = []
            self.function_dict[hop_type](
                total_segments,
                locus_type,
                self.breakpoint_shift,
                with_microinsertion,
            )

            total_mt_len = sum(_segment.mt_len for _segment in total_segments)
            total_wt_len = sum(_segment.wt_len for _segment in total_segments)
            mt_len_checker = all(
                _segment.mt_len >= self.min_length for _segment in total_segments
            )
            if (
                mt_len_checker
                and total_wt_len > self.minimum_length
                and total_mt_len > self.minimum_length
                and len(total_segments) == 2
            ):
                flag = False

        repr_segments = [repr(i) for i in total_segments]
        self.logger.trace(f"{'; '.join(repr_segments)}")
        return total_segments

    def multi_hop_generator(
        self,
        num_of_hops: int,
        with_microinsertion: bool = False,
        locus_type: str = "random",
    ) -> list:
        """Generate one MST with ``num_of_hops`` junctions (``num_of_hops`` + 1 segments).

        Each hop calls a hopper with a type drawn uniformly from HOP_TYPES (25%
        each). Segment 1 is always exonic; the locus type of every later
        segment is ``locus_type`` ("exonic", "intronic" or "intergenic"), or,
        with ``locus_type="random"``, drawn per hop from LOCUS_TYPES (1/3
        each). The first call
        appends two segments and every later successful call one more, so the
        MST is complete at ``1 + num_of_hops`` segments. Failed hops append
        nothing; the partial chain is kept and extended on the next pass. A
        complete chain failing the length filters (see ``one_hop_generator``)
        is discarded and rebuilt from scratch.
        """
        candidate_hop_types = HOP_TYPES
        if locus_type == "random":
            candidate_locus_types: tuple[str, ...] = LOCUS_TYPES
        elif locus_type in LOCUS_TYPES:
            candidate_locus_types = (locus_type,)
        else:
            raise ValueError(
                f"locus_type must be 'random' or one of {LOCUS_TYPES}, got {locus_type!r}"
            )

        total_segments: list[Segment] = []
        flag = True
        while flag:
            for _hop_idx in range(num_of_hops):
                _select_type = random.choice(candidate_hop_types)
                _locus_type = random.choice(candidate_locus_types)
                self.function_dict[_select_type](
                    total_segments,
                    _locus_type,
                    self.breakpoint_shift,
                    with_microinsertion,
                )
                total_mt_len = sum(_segment.mt_len for _segment in total_segments)
                total_wt_len = sum(_segment.wt_len for _segment in total_segments)
                if len(total_segments) == 1 + num_of_hops:
                    if (
                        all(
                            _segment.mt_len >= self.min_length
                            for _segment in total_segments
                        )
                        and total_wt_len > self.minimum_length
                        and total_mt_len > self.minimum_length
                    ):
                        flag = False
                        break
                    else:
                        total_segments.clear()
            self.logger.debug(f"num_of_hops:{len(total_segments) - 1}")
        repr_segments = [repr(i) for i in total_segments]
        self.logger.trace(f"{';'.join(repr_segments)}")
        return total_segments

    @staticmethod
    def breakpoints_two_segments(two_segments: list[Segment]) -> str:
        """Key identifying the junction between two adjacent segments.

        Uses the exon-boundary positions (before ``breakpoint_shift``), so two
        single-hop MSTs at the same exon junction count as duplicates.
        """
        segment1, segment2 = two_segments[:2]
        return f"{segment1.chrom},{segment1.p3_pos_wo_shift},{segment2.chrom},{segment2.p5_pos_wo_shift}"

    def transcripts_generator(
        self,
        num_of_hops: int,
        num_of_transcripts: int,
        transcripts_start_id: int = 1,
        hop_type: str | None = None,
        locus_type: str | None = None,
        with_microinsertion: bool = False,
    ) -> dict:
        """Generate ``num_of_transcripts`` distinct MSTs.

        Returns ``{transcript_id: [Segment, ...]}`` with string IDs counting up
        from ``transcripts_start_id``. ``num_of_hops == 1`` generates single-hop
        MSTs of ``hop_type`` / ``locus_type`` (both required); larger values
        generate multi-hop MSTs with random hop types, where ``locus_type``
        (default "random") sets the locus type of segments 2 onwards. Duplicates are skipped:
        single-hop MSTs by their junction position, multi-hop MSTs by their
        first segment.
        """
        transcripts_dict = {}
        # single-hop: breakpoint strings; multi-hop: hash of the first segment
        hash_table: set[str | int] = set()
        if num_of_hops < 1:
            raise NumberOfHopIsNotValidError
        elif num_of_hops == 1:  # user must provide hop_type and locus_type
            trx_idx = transcripts_start_id
            flag = True
            count = 1
            while flag:
                segment_list = self.one_hop_generator(hop_type, locus_type, with_microinsertion)  # type: ignore
                breakpoints = OneHop.breakpoints_two_segments(segment_list)
                if breakpoints not in hash_table:
                    transcripts_dict[f"{trx_idx}"] = segment_list
                    self.logger.trace(f"{segment_list=}; {count=}")
                    hash_table.add(breakpoints)
                    trx_idx += 1
                    count += 1
                if count > num_of_transcripts:
                    flag = False
                    break
        else:  # hop number > 1
            trx_idx = transcripts_start_id
            flag = True
            count = 1
            while flag:
                segment_list = self.multi_hop_generator(
                    num_of_hops, with_microinsertion, locus_type or "random"
                )
                first_segment_hash_value = hash(segment_list[0])
                if first_segment_hash_value not in hash_table:
                    transcripts_dict[f"{trx_idx}"] = segment_list
                    hash_table.add(first_segment_hash_value)
                    trx_idx += 1
                    count += 1
                if count > num_of_transcripts:
                    flag = False
                    break
        return transcripts_dict
