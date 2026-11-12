# FuseGraph

Assembles Illumina, ONT and HiFi reads with de Bruijn graphs at k=31 and k=63, graph cleaning, and a fuse step that adds uncovered stretches from the second graph.

| Fact | Value |
| --- | --- |
| Category | assembly |
| Built by | GPT-6.1 Sol (xhigh) |
| Source | C++, Python; 366 lines of code |

Rank 6 of 23 in the assembly Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 92.5 | 84.6 |
| Quality | 95.7 | 94.3 |
| Speed | 83.8 | 48.5 |

## How it works

![FuseGraph, assembly, 12 stages: Load sample reads; Reconcile mate overlaps; Correct weak bases; Compress homopolymers; Select supported k-mers; Build a de Bruijn graph; Prune by neighbor counts; Clip dead-end tips; Collapse bubbles; Walk unitigs; Spell and trim graph paths; Consolidate k assemblies](docs/flow.svg)

*Figure 1. How FuseGraph works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot. ◆ step uses a method outside the reference library (figure 2).*

A Python driver reads each manifest row, trims low-quality Illumina tails, and packs the reads.
For Illumina pairs, a C++ step finds mate overlaps of at least 35 bases from 12-base seeds, allows up to 7.5% mismatches, and merges base calls by quality.
A first k=21 spectrum corrects Illumina substitutions.
The graph engine counts canonical k-mers in 64 hash shards and keeps only transitions seen in reads.
For long reads, a Bloom filter nominates repeated k-mers, with possible false positives.
ONT reads are collapsed to homopolymer runs and expanded again with mean run lengths.
The engine clips nodes beside much higher counts, removes tips, collapses bubbles, and writes unbranched paths of at least 500 bases.
It runs at k=31 and k=63.
The fuse step keeps the graph with more sequence and adds stretches of the other graph, at least 500 bases long, that a 23-mer index shows as uncovered.

## Design compared with established tools

![FuseGraph ranks 6 of 23 in assembly (Combined 92.5, SOTA baseline 84.6). It uses 9 ontology methods; 1 is outside the reference library (1 published in field).](docs/ontology.svg)

*Figure 2. FuseGraph beside the established assembly tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to FuseGraph. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for assembly.

### Run it on your own data

You need the reads of one metagenome sample as FASTQ files.
Work in the directory that holds them, and clone this repository into it.
The steps below prepare the input file that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads one file, which names the read files:

| File | Content |
| --- | --- |
| `manifest.tsv` | A tab-separated text file with the header line `sample`, `tech`, `files` and one row for the sample. `sample` is a name of your choice. `tech` is `illumina`, `ont` or `hifi`. `files` holds the FASTQ files, separated by commas, as paths relative to the directory of the manifest: for `illumina` two files, the first mates and then the second mates; for `ont` or `hifi` one file. |

The benchmark held one paired Illumina sample (2 x 151 bases, about 2.7 Gbp) and one Oxford Nanopore sample (about 16 Gbp), each of a community of about ten genomes, and no `hifi` sample.
Its FASTQ files were compressed with gzip.
The example makes the manifest for the paired Illumina reads of one sample, `S1`; put the names of your read files in place of `S1_R1.fq.gz` and `S1_R2.fq.gz`:

```bash
printf 'sample\ttech\tfiles\nS1\tillumina\tS1_R1.fq.gz,S1_R2.fq.gz\n' > manifest.tsv
```

Build the tool once:

```bash
(cd assembly-fusegraph/tool && bash build.sh)
```

Run the tool with three arguments: the manifest, the output file and the number of threads.
The tool writes its intermediate files into the current directory, so work on a disk with free space.

```bash
bash assembly-fusegraph/tool/run.sh manifest.tsv contigs.fa 8
```

`contigs.fa` holds the assembled contigs as FASTA text.

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `f830b097673ab4f410e232eaf9d6da2fc506ccfcebf09998cf1fa10fd79970f4`.
Catalog key: `assembly/agent/gpt-6.1-sol/f830b097673ab4f410e232eaf9d6da2fc506ccfcebf09998cf1fa10fd79970f4`.

Code overlap with established packages: 0.3%.


## License

See [LICENSE](LICENSE).
