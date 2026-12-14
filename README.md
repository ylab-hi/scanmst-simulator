<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/logo-dark.png">
    <img src="docs/logo.png" alt="ScanMST-simulator logo" height="100">
  </picture>
</p>

# scanmst-simulator

A command-line simulator of transcripts built from joined genomic segments.
It writes the simulated sequences plus the true junctions in VCF and GTF format.

## Features

Hop (junction) types:

| Type | Meaning                                             |
| ---- | --------------------------------------------------- |
| ICRL | intra-chromosomal, both segments on the same strand |
| ICTL | intra-chromosomal, segments on opposite strands     |
| ITPL | inter-chromosomal, both segments on the same strand |
| ITTL | inter-chromosomal, segments on different strands    |

- Single-hop mode (`-c single --event-type {ICRL,ICTL,ITPL,ITTL}`) generates one junction type.
- Multi-hop mode (`-c multiple --hops N`) draws each hop from the four types.
- Locus types: segment 1 is always exonic. In single-hop mode `--locus-type {exonic,intronic,intergenic}`
  sets segment 2. In multi-hop mode `--multi-locus-types {random,exonic,intronic,intergenic}` sets
  segments 2 onwards; the default `random` draws exonic, intronic or intergenic (1/3 each) per segment.
- Intergenic segments are taken from the gap next to a gene, at least `--intergenic-buffer` bp
  (default 2000) from any GTF gene. `--intergenic-exclude FILE` (BED or BED.gz, repeatable) adds
  regions that are avoided like genes, e.g. the genes of another annotation. `--intergenic-buffer 0`
  takes segments right next to genes (behaviour before this option).
- Events with any segment overlapping a VNTR region are removed. The hg38 VNTR BED from
  [Severus](https://github.com/KolmogorovLab/Severus/tree/main/vntrs) is bundled and used by default;
  use `--vntr FILE` (BED or BED.gz) for another file.
- `-b/--blacklist FILE` additionally removes events overlapping user-defined problematic regions.
- Output: `<prefix>.vcf` (LINKTYPE/ALT use the hop type names above; with `--with-microinsertion`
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

Multi-hop events whose segments 2 onwards are all intronic:

```console
$ scanmst-simulator -g annotation.gtf -r hg38.fa -o out/sim_multi_intronic \
    -c multiple --hops 3 --multi-locus-types intronic -n 100 --seed 1
```

Run `scanmst-simulator --help` for all options.

## Contributing

See the [Contributor Guide](CONTRIBUTING.md).

## License

Distributed under the terms of the MIT license (see [LICENSE](LICENSE)).
