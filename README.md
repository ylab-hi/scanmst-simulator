# scanmst-simulator

A command-line simulator of transcripts built from joined genomic segments.
It writes the simulated sequences plus the true junctions in VCF and GTF format.

## Features

Hop (junction) types:

| Type | Meaning                                             | Formerly (scannls-simulator) |
| ---- | --------------------------------------------------- | ---------------------------- |
| ICRL | intra-chromosomal, both segments on the same strand | TDUP                         |
| ICTL | intra-chromosomal, segments on opposite strands     | INV                          |
| ITPL | inter-chromosomal, both segments on the same strand | TRA (same strand)            |
| ITTL | inter-chromosomal, segments on different strands    | TRA (opposite strand)        |

- Single-hop mode (`-c single --event-type {ICRL,ICTL,ITPL,ITTL}`) generates one junction type.
- Multi-hop mode (`-c multiple --hops N`) draws each hop from the four types with 25% probability each.
- Events with any segment overlapping a VNTR region are removed. The hg38 VNTR BED from
  [Severus](https://github.com/KolmogorovLab/Severus/tree/main/vntrs) is bundled and used by default;
  use `--vntr FILE` (BED or BED.gz) for another file.
- `-b/--blacklist FILE` additionally removes events overlapping user-defined problematic regions.
- Output: `<prefix>.vcf` (SVTYPE/ALT use the hop type names above; with `--with-microinsertion`
  the inserted sequence is in the junction's `INSSEQ` INFO field, `INSSEQ=.` otherwise, as in ScanMST), `<prefix>.gtf`
  (with `segment_id` attributes), `<prefix>.WT.fa`, `<prefix>.MT.fa`.

## Installation

Requirements: Python 3.10+ (no external command-line tools are needed).
Dependencies are managed with [uv](https://docs.astral.sh/uv/).

Install the command-line tool from a local checkout:

```console
$ uv tool install /gpfs/projects/b1171/twp7981/dev/scanmst-simulator
$ scanmst-simulator --help
```

Or set up a development environment inside the checkout:

```console
$ uv sync
$ uv run scanmst-simulator --help
```

## Usage

Single-hop events (one junction per transcript):

```console
$ scanmst-simulator -g annotation.gtf -r hg38.fa -o out/sim_ITTL \
    -c single --event-type ITTL --locus-type exonic -n 100 --seed 1
```

Multi-hop events (here 3 junctions per transcript, hop types drawn at 25% each):

```console
$ scanmst-simulator -g annotation.gtf -r hg38.fa -o out/sim_multi \
    -c multiple --hops 3 -n 100 --seed 1 -b blacklist.bed
```

Run `scanmst-simulator --help` for all options.

## Contributing

See the [Contributor Guide](CONTRIBUTING.md).

## License

Distributed under the terms of the MIT license (see [LICENSE](LICENSE)).
