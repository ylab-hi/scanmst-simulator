#!/usr/bin/env python
"""Generate MSTs."""

import random

from scanmst_simulator import LoggerType

from .GTFReader import DEFAULT_INTERGENIC_BUFFER
from .GTFReader import GTFReader
from .helper import bed_to_interval_tree
from .helper import default_vntr_bed
from .helper import to_wt_and_mt_fasta
from .oneHop import OneHop
from .writer import GTFWriter
from .writer import SimVCFWriter


def load_region_filters(blacklist, vntr, logger: LoggerType):
    """Load blacklist and VNTR BED files into interval trees.

    VNTR filtering is always applied; the bundled hg38 VNTR BED is used when
    no VNTR file is given.
    """
    blacklist_forest = bed_to_interval_tree(blacklist)
    vntr_file = vntr if vntr is not None else default_vntr_bed()
    logger.info(f"Loading VNTR regions from {vntr_file}")
    vntr_forest = bed_to_interval_tree(vntr_file)
    return blacklist_forest, vntr_forest


def check_vntr_chroms(chrom_to_genes, vntr_forest, logger: LoggerType) -> None:
    """Warn when the VNTR file shares no chromosome names with the annotation.

    In that case VNTR filtering would silently have no effect (e.g. a GTF using
    '1' instead of 'chr1', or a non-hg38 assembly with the bundled hg38 BED).
    """
    if vntr_forest is not None and not set(chrom_to_genes) & set(vntr_forest):
        logger.warning(
            "No annotation chromosome is present in the VNTR BED; VNTR filtering "
            "has no effect. Check chromosome naming or provide --vntr."
        )


def single_hop_generator(
    annotation_gtf: str,
    reference: str,
    sv_type: str,
    locus_type: str,
    num_of_transcripts: int,
    transcripts_start_id: int,
    output_prefix: str,
    blacklist: str,
    vntr: str | None,
    shift: int,
    breakpoint_shift: int,
    max_len: int,
    min_len: int,
    minimum_length: int,
    max_microinsertion_length: int,
    with_microinsertion: bool,
    seed: int | None,
    logger: LoggerType,
    intergenic_exclude: list[str] | tuple[str, ...] | None = None,
    intergenic_buffer: int = DEFAULT_INTERGENIC_BUFFER,
):
    """Generate one-hop MST events."""
    gtf = GTFReader(
        input_gtf=annotation_gtf,
        reference=reference,
        logger=logger,
        intergenic_exclude=intergenic_exclude,
        intergenic_buffer=intergenic_buffer,
    )
    gtf.parser()
    if seed is not None:
        random.seed(seed)

    # blacklist_forest is None when no blacklist is given; vntr_forest is always loaded
    blacklist_forest, vntr_forest = load_region_filters(blacklist, vntr, logger)

    if gtf.chrom_to_genes is None:
        raise ValueError("chrom_to_genes is None")
    check_vntr_chroms(gtf.chrom_to_genes, vntr_forest, logger)
    # initialize OneHop class using GTF information
    one_hop = OneHop(
        chrom_to_genes=gtf.chrom_to_genes,
        gene_to_trx=gtf.gene_to_trx,
        trx_to_exons=gtf.trx_to_exons,
        trx_to_introns=gtf.trx_to_introns,
        gene_to_intergenic=gtf.gene_to_intergenic,
        reference=reference,
        blacklist=blacklist_forest,
        vntr=vntr_forest,
        shift=shift,
        breakpoint_shift=breakpoint_shift,
        max_length=max_len,
        min_length=min_len,
        minimum_length=minimum_length,
        max_microinsertion_length=max_microinsertion_length,
        seed=seed,
        logger=logger,
    )

    mst_dict = one_hop.transcripts_generator(
        num_of_hops=1,
        num_of_transcripts=num_of_transcripts,
        hop_type=sv_type,
        locus_type=locus_type,
        transcripts_start_id=transcripts_start_id,
        with_microinsertion=with_microinsertion,
    )
    to_wt_and_mt_fasta(input_dict=mst_dict, output_prefix=output_prefix)

    vcf_writer = SimVCFWriter(f"{output_prefix}.vcf", reference, logger)

    vcf_writer.open()
    vcf_writer.write_data(mst_dict)
    vcf_writer.close()

    gtf_writer = GTFWriter(f"{output_prefix}.gtf", logger)
    gtf_writer.open()
    for trx_idx in mst_dict:
        gtf_writer.write_data(mst_dict[trx_idx], trx_idx)
    gtf_writer.close()


def multi_hop_generator(
    annotation_gtf: str,
    reference: str,
    num_of_hops: int,
    num_of_transcripts: int,
    transcripts_start_id: int,
    output_prefix: str,
    blacklist: str,
    vntr: str | None,
    shift: int,
    breakpoint_shift: int,
    max_len: int,
    min_len: int,
    minimum_length: int,
    max_microinsertion_length: int,
    with_microinsertion: bool,
    seed: int | None,
    logger: LoggerType,
    locus_type: str = "random",
    intergenic_exclude: list[str] | tuple[str, ...] | None = None,
    intergenic_buffer: int = DEFAULT_INTERGENIC_BUFFER,
):
    """Generate multi-hop MST events."""
    gtf = GTFReader(
        input_gtf=annotation_gtf,
        reference=reference,
        logger=logger,
        intergenic_exclude=intergenic_exclude,
        intergenic_buffer=intergenic_buffer,
    )
    gtf.parser()
    if seed is not None:
        random.seed(seed)

    # blacklist_forest is None when no blacklist is given; vntr_forest is always loaded
    blacklist_forest, vntr_forest = load_region_filters(blacklist, vntr, logger)

    if gtf.chrom_to_genes is None:
        raise ValueError("chrom_to_genes is None")
    check_vntr_chroms(gtf.chrom_to_genes, vntr_forest, logger)
    # initialize OneHop class using GTF information
    one_hop = OneHop(
        chrom_to_genes=gtf.chrom_to_genes,
        gene_to_trx=gtf.gene_to_trx,
        trx_to_exons=gtf.trx_to_exons,
        trx_to_introns=gtf.trx_to_introns,
        gene_to_intergenic=gtf.gene_to_intergenic,
        reference=reference,
        blacklist=blacklist_forest,
        vntr=vntr_forest,
        shift=shift,
        breakpoint_shift=breakpoint_shift,
        max_length=max_len,
        min_length=min_len,
        minimum_length=minimum_length,
        max_microinsertion_length=max_microinsertion_length,
        seed=seed,
        logger=logger,
    )

    mst_dict = one_hop.transcripts_generator(
        num_of_hops=num_of_hops,
        num_of_transcripts=num_of_transcripts,
        transcripts_start_id=transcripts_start_id,
        with_microinsertion=with_microinsertion,
        locus_type=locus_type,
    )

    to_wt_and_mt_fasta(input_dict=mst_dict, output_prefix=output_prefix)

    gtf_writer = GTFWriter(f"{output_prefix}.gtf", logger)
    gtf_writer.open()
    for trx_idx in mst_dict:
        gtf_writer.write_data(mst_dict[trx_idx], trx_idx)
    gtf_writer.close()

    vcf_writer = SimVCFWriter(f"{output_prefix}.vcf", reference, logger)
    vcf_writer.open()
    vcf_writer.write_data(mst_dict)
    vcf_writer.close()
