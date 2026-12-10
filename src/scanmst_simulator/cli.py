# !/usr/bin/env python
"""CLi for scanmst_simulator."""

import argparse
import random
import sys
import textwrap
import time
from dataclasses import dataclass

from loguru import logger

from . import __version__
from .GTFReader import DEFAULT_INTERGENIC_BUFFER
from .main import multi_hop_generator
from .main import single_hop_generator
from .oneHop import HOP_TYPES
from .oneHop import LOCUS_TYPES


@dataclass
class SimulatorOptions:
    """Cli options for testing."""

    input: str
    ref: str
    gtf: str
    output: str
    num: int
    blacklist: str
    vntr: str | None = None
    hops: int = 2
    start_id: int = 1
    choice: str = "single"
    log_choices: tuple[str, ...] = (
        "info",
        "debug",
        "trace",
        "warning",
        "error",
        "critical",
    )
    log: str = "info"
    shift: int = 7
    breakpoint_shift: int = 0
    max_len: int = 300
    min_len: int = 200
    minimum_length: int = 400
    maximum_microinsertion_length: int = 20
    with_microinsertion: bool = False
    event_type_choices: tuple[str, ...] = HOP_TYPES
    event_type: str = "ICRL"
    locus_type_choices: tuple[str, ...] = LOCUS_TYPES
    locus_type: str = "exonic"
    multi_locus_type_choices: tuple[str, ...] = ("random", *LOCUS_TYPES)
    multi_locus_types: str = "random"
    seed: int | None = None
    intergenic_exclude: tuple[str, ...] | None = None
    intergenic_buffer: int = DEFAULT_INTERGENIC_BUFFER


def parse_args() -> argparse.ArgumentParser:
    """Parse command line arguments."""
    parser = argparse.ArgumentParser(
        description="scanmst-simulator: simulate multi-segment transcripts (MSTs)",
        epilog=textwrap.dedent("""Authors: Ting-You Wang,
            Northwestern University, 2026"""),
    )
    parser.add_argument(
        "-v", "--version", action="version", version=f"%(prog)s {__version__}"
    )
    parser.add_argument(
        "-g",
        "--gtf",
        action="store",
        dest="gtf",
        help="gene annotations in GTF format",
        required=True,
    )
    parser.add_argument(
        "-r",
        "--ref",
        action="store",
        dest="ref",
        help="reference genome in FASTA format (with fai index)",
        required=True,
    )
    parser.add_argument(
        "-o",
        "--output",
        action="store",
        dest="output",
        help="output prefix",
    )
    parser.add_argument(
        "-b",
        "--blacklist",
        action="store",
        dest="blacklist",
        help="Problematic Regions (blacklist) in BED format",
    )
    parser.add_argument(
        "--vntr",
        action="store",
        dest="vntr",
        help="VNTR regions in BED format (plain or .gz); events with any segment "
        "overlapping a VNTR are removed (default: bundled hg38 VNTR BED from Severus)",
        default=SimulatorOptions.vntr,
    )
    parser.add_argument(
        "-c",
        "--choice",
        action="store",
        dest="choice",
        choices=["single", "multiple"],
        help="Choose single-hop MST (single) or multi-hop MST (multiple) (default: %(default)s)",
        default=SimulatorOptions.choice,
    )
    parser.add_argument(
        "-n",
        "--num",
        action="store",
        dest="num",
        type=int,
        help="The number of MSTs to generate",
    )
    parser.add_argument(
        "--hops",
        action="store",
        dest="hops",
        type=int,
        help="The number of hops in multi-hop MST generation (default: %(default)s)",
        default=SimulatorOptions.hops,
    )
    parser.add_argument(
        "--start-id",
        action="store",
        dest="start_id",
        type=int,
        help="The start ID for the transcripts (default: %(default)s)",
        default=SimulatorOptions.start_id,
    )

    parser.add_argument(
        "-s",
        "--shift",
        action="store",
        dest="shift",
        type=int,
        help="The shift size (default: %(default)s)",
        default=SimulatorOptions.shift,
    )
    parser.add_argument(
        "--breakpoint-shift",
        action="store",
        dest="breakpoint_shift",
        type=int,
        help="The breakpoint shift size [0: exon-intron boundary, >0: within intronic region, "
        "<0: within exonic region] (default: %(default)s)",
        default=SimulatorOptions.breakpoint_shift,
    )

    parser.add_argument(
        "--max-len",
        action="store",
        dest="max_len",
        type=int,
        help="maximum sequence length of MT (intergenic and intronic) (default: %(default)s)",
        default=SimulatorOptions.max_len,
    )
    parser.add_argument(
        "--min-len",
        action="store",
        dest="min_len",
        type=int,
        help="minimum sequence length of MT segment (default: %(default)s)",
        default=SimulatorOptions.min_len,
    )
    parser.add_argument(
        "--minimum-length",
        action="store",
        dest="minimum_length",
        type=int,
        help="minimum sequence length of transcripts (default: %(default)s)",
        default=SimulatorOptions.minimum_length,
    )
    parser.add_argument(
        "--max-microinsertion-length",
        action="store",
        dest="maximum_microinsertion_length",
        type=int,
        help="maximum microinsertion length in between genomic loci events (default: %(default)s)",
        default=SimulatorOptions.maximum_microinsertion_length,
    )
    parser.add_argument(
        "--with-microinsertion",
        action="store_true",
        dest="with_microinsertion",
        help="add microinsertion to between genomic loci events (default: %(default)s)",
        default=SimulatorOptions.with_microinsertion,
    )
    parser.add_argument(
        "--event-type",
        action="store",
        dest="event_type",
        choices=SimulatorOptions.event_type_choices,
        default=SimulatorOptions.event_type,
        help="The hop type in one-hop generation: ICRL (intra-chromosomal, same strand), "
        "ICTL (intra-chromosomal, opposite strand), ITPL (inter-chromosomal, same strand), "
        "ITTL (inter-chromosomal, opposite strand) (default: %(default)s)",
    )
    parser.add_argument(
        "--locus-type",
        action="store",
        dest="locus_type",
        choices=SimulatorOptions.locus_type_choices,
        default=SimulatorOptions.locus_type,
        help="The locus type of segment 2 in single-hop MST generation (-c single) "
        "(default: %(default)s)",
    )
    parser.add_argument(
        "--multi-locus-types",
        action="store",
        dest="multi_locus_types",
        choices=SimulatorOptions.multi_locus_type_choices,
        default=SimulatorOptions.multi_locus_types,
        help="The locus type of segments 2 onwards in multi-hop MST generation "
        "(-c multiple); segment 1 is always exonic. 'random' draws exonic, intronic "
        "or intergenic (1/3 each) for every segment (default: %(default)s)",
    )
    parser.add_argument(
        "--intergenic-exclude",
        action="append",
        dest="intergenic_exclude",
        metavar="BED",
        default=SimulatorOptions.intergenic_exclude,
        help="extra regions in BED format (plain or .gz) that intergenic segments "
        "must avoid, in addition to the GTF genes; repeatable (default: none)",
    )
    parser.add_argument(
        "--intergenic-buffer",
        action="store",
        dest="intergenic_buffer",
        type=int,
        metavar="INT",
        default=SimulatorOptions.intergenic_buffer,
        help="minimum distance (bp) between an intergenic segment and any GTF gene "
        "or --intergenic-exclude region; 0 takes segments right next to genes "
        "(default: %(default)s)",
    )

    parser.add_argument(
        "--log-level",
        action="store",
        dest="log",
        choices=SimulatorOptions.log_choices,
        default=SimulatorOptions.log,
        help="set log level (default: %(default)s)",
    )
    parser.add_argument(
        "--seed",
        action="store",
        dest="seed",
        type=int,
        help="set random seed",
    )

    return parser


def cli(options: argparse.Namespace | SimulatorOptions) -> None:
    """Cli function."""
    # add logger
    logger.remove()
    logger.add(
        sys.stdout,
        level=options.log.upper(),
        enqueue=True,
        colorize=True,
        backtrace=True,
        diagnose=True,
    )

    if options.seed is not None:
        random.seed(options.seed)

    logger.info(f"{options.gtf=}")
    start = time.time()
    if options.choice == "single":
        single_hop_generator(
            annotation_gtf=options.gtf,
            reference=options.ref,
            num_of_transcripts=options.num,
            transcripts_start_id=options.start_id,
            sv_type=options.event_type,
            locus_type=options.locus_type,
            output_prefix=options.output,
            blacklist=options.blacklist,
            vntr=options.vntr,
            shift=options.shift,
            breakpoint_shift=options.breakpoint_shift,
            max_len=options.max_len,
            min_len=options.min_len,
            minimum_length=options.minimum_length,
            max_microinsertion_length=options.maximum_microinsertion_length,
            with_microinsertion=options.with_microinsertion,
            seed=options.seed,
            logger=logger,
            intergenic_exclude=options.intergenic_exclude,
            intergenic_buffer=options.intergenic_buffer,
        )
    else:
        multi_hop_generator(
            annotation_gtf=options.gtf,
            reference=options.ref,
            num_of_transcripts=options.num,
            transcripts_start_id=options.start_id,
            num_of_hops=options.hops,
            output_prefix=options.output,
            blacklist=options.blacklist,
            vntr=options.vntr,
            shift=options.shift,
            breakpoint_shift=options.breakpoint_shift,
            max_len=options.max_len,
            min_len=options.min_len,
            minimum_length=options.minimum_length,
            max_microinsertion_length=options.maximum_microinsertion_length,
            with_microinsertion=options.with_microinsertion,
            seed=options.seed,
            logger=logger,
            intergenic_exclude=options.intergenic_exclude,
            intergenic_buffer=options.intergenic_buffer,
            locus_type=options.multi_locus_types,
        )

    logger.info("scanmst-simulator running done")
    end = time.time()
    logger.info(f"scanmst-simulator takes {end - start} seconds.")
