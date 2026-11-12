# Community graph assembler

## Interface and supported input

```
./build.sh
./run.sh /path/to/manifest.tsv /path/to/contigs.fa 8
```

Supports `illumina` (paired reads), `ont`, and `hifi`, including gzip-compressed FASTQ. Paths are resolved relative to the manifest. Each sample is assembled separately and its contigs receive a unique sample prefix in the combined output. CPU only; no GPU code or GPU dependency. OpenMP workers are bounded by the supplied thread count.

`build.sh` compiles four native executables from three original C++17 sources (the graph engine is compiled for both 64-bit and 128-bit keys) inside this directory. It needs g++, OpenMP, and the standard C++ runtime. The C++ and GCC runtimes are linked statically to avoid the sandbox's compiler/runtime version mismatch. FASTQ decompression uses Python's standard-library gzip module, so no zlib headers are needed. No packages, assembly programs, third-party biological libraries, downloaded code, or reference sequences are required at build or run time.

Compiler temporary files also stay inside the tool directory and are cleaned on exit. All assembly intermediate files live in a unique directory beneath the invocation working directory. Python removes that directory on completion or an ordinary exception. The entry point builds the native programs if they are absent; the benchmark's explicit build step avoids compilation in its timed run.

## Algorithm

The assembly graph is a canonical, bidirected de Bruijn graph at **k = 31 and k = 63**. All supported technologies use both graph sizes. Keys are the actual two-bit DNA k-mers (64-bit or 128-bit storage), not fingerprints. Counts use 64 independent open-addressing shards. A blocked Bloom filter suppresses first occurrences when the selected track requires repeated support. A false first admission can overestimate support by one; its relative influence decreases with depth. Counting and graph construction run in parallel.

**Illumina preprocessing:** reverse-complement the second mate and find a unique overlapping alignment using exact 12-base seeds. Accept overlaps of at least 35 bases with at most 7.5% disagreement and a sufficient score margin over other offsets. Reconcile disagreeing calls when one quality exceeds the other by at least five Phred units; agreeing calls increase confidence. Trim read-through sequence when the inferred fragment is shorter than a mate. Trim terminal calls below Q10. Calls below Q20 remain marked as uncertain.

A first **k = 21** spectrum, with support at least two, guides short-read substitution correction. Start from the longest supported interval, extend in both directions, and compare alternative bases with up to seven positions of subsequent support. Low-quality calls may be corrected even when weakly supported. Trim unsupported terminal sequence and discard reads requiring excessive changes. The final graphs retain repeated k-mers and singletons supported by a complete confident k-base window. The correction pass runs once; both graph sizes reuse those corrected reads. This preserves low-coverage sequence without accepting every error singleton.

**ONT:** compress consecutive identical bases before counting. Retain k-mers observed at least twice. Each retained k-mer accumulates the run length of its central base. The initial two observations use the admitting observation's run length; subsequent run observations accumulate normally, so this initial estimate has decreasing influence with depth. The graph is built in compressed-base coordinates. Expand each path's central bases using rounded mean run lengths, limited to 1–30 bases per run. This trims 15 compressed bases of unsupported context at k=31 and 31 compressed bases at k=63 from each path end.

**HiFi:** use the ordinary base-space graphs with two-observation admission, without homopolymer compression or the Illumina correction pass.

Edges require the corresponding transition to have been observed in reads, in both reciprocal orientations. For repeated-support admission, a second read pass restores transition evidence from observations that preceded admission.

**Graph cleaning and repeat handling:** remove nodes whose strongest adjacent support exceeds both three and 2.5 times their own count (five times for ONT). This uses local abundance rather than one global coverage cutoff. Clip very short or weakly supported terminal paths. Collapse simple bubbles of fewer than 3k internal nodes when one path has at least 1.7 times the support in base space (1.3 times for ONT), or when their extensions differ by at most three edits. Thus small base-call variants can form a consensus even at similar support. Larger unresolved branches stop contigs; there is no global repeat scaffolding, strain phasing, or aggressive repeat bridging. Mate information is used for overlap correction, not scaffolding. Emit maximal nonbranching paths of at least 500 bases, and remove redundant closure sequence from isolated simple cycles.

**Consolidation:** keep the complete graph output having the larger total contig length. Preserve every primary contig so conserved genes belonging to different organisms are retained. Supplement it with uncovered substrings from the other graph, requiring source-path mean support at least three and substring length at least 500 bases. A canonical 23-mer index of already emitted de novo sequence identifies represented regions; short gaps between matching intervals are closed and isolated matching intervals shorter than 64 bases are ignored. Consolidation clips contigs and never joins separate paths. The index is built only from the current assembly, without reference input. This combines longer-context separation with lower-k sensitivity to uneven coverage.

## Development checks

The official MetaQUAST scorer is unavailable here. Local checks are independently written diagnostics, kept outside this submission. The more detailed checker indexes unique reference 21-mers, chooses collinear placements, and performs banded edit-distance alignment. Its genome fraction, duplication, error, and candidate-join values are **approximate, not official scores**. It does not establish the behavior on hidden data.

Final default-pipeline checks:

| Input | Approx. genome fraction | Duplication | Edits / 100 kb | Candidate major joins |
| --- | ---: | ---: | ---: | ---: |
| Supplied mini, 0.2 Gb | 63.44% | 1.00465 | 309.14 | 6 |
| Eight supplied species, paired reads, uneven 12–60x coverage | 97.17% | 1.00179 | 1.29 | 0 |
| Eight supplied species, ONT-like reads, uneven 10–80x coverage | 96.33% | 1.00008 | 15.11 | 0 |
| Gzipped ONT-like stress fixture, 40x, 4% simulated errors | 97.61% | 1.00003 | 4.41 | 0 |

The fresh-copy mini run writes 18,851 contigs totaling 19,991,222 bases in 95.17 seconds at eight threads, with peak native RSS 2,269.5 MiB. It reproduces the selected development contig sequences exactly. The full gzip ONT stress test finishes in 20.36 seconds. A one-thread HiFi gzip test reconstructs one exact 50,000-base circular sequence in 0.69 seconds. The graph implementations were also checked at 400x simulated long-read coverage (1.6 Gb of reads).

All eight-species tests include every supplied FASTA record, including plasmids. Simulated molecules wrap within their own reference record; they are not concatenations across organisms or replicons. Larger-k exploration at 127 lost moderate-coverage sequence and was excluded from the final tool. The final graph sizes are 31 and 63.

Simulations, references, local evaluators, intermediate assemblies, and self-score outputs remain outside `assemble/`. No development reference-derived k-mers, anchors, sequences, or organism-specific rules are included in the submission.

## Commands run

Commands below include exploratory runs against earlier revisions. Repeated builds used the same command. All paths are relative to `work/`, unless stated otherwise.

```
cat ../TASK.md
sed -n '1,240p' ../score.py
cat ../dev/mini/manifest.tsv
ls -lh ../dev/mini/refs
./assemble/build.sh
./assemble/run.sh ../dev/mini/manifest.tsv mini31.fa 8 > mini31.log 2>&1
ASM_K=31 ASM_MIN=1 ./assemble/run.sh ../dev/mini/manifest.tsv mini31single.fa 8 > mini31single.log 2>&1
ASM_CORRECT=1 ASM_MIN=1 ./assemble/run.sh ../dev/mini/manifest.tsv minicorrect.fa 8 > minicorrect.log 2>&1
ASM_CORRECT=1 ASM_K=21 ASM_MIN=2 ASM_CLIP=3.5 ./assemble/run.sh ../dev/mini/manifest.tsv mini21c.fa 8 > mini21c.log 2>&1
ASM_CORRECT=1 ASM_K=31 ASM_MIN=2 ASM_CLIP=3.5 ./assemble/run.sh ../dev/mini/manifest.tsv mini31c.fa 8 > mini31c.log 2>&1
ASM_CORRECT=1 ASM_K=21 ASM_MIN=1 ASM_CLIP=3.5 ./assemble/run.sh ../dev/mini/manifest.tsv mini21singlec.fa 8 > mini21singlec.log 2>&1
ASM_CORRECT=1 ASM_K=31 ASM_MIN=2 ASM_CLIP=3.5 ./assemble/run.sh ../dev/mini/manifest.tsv minipair.fa 8 > minipair.log 2>&1
ASM_CORRECT=1 ASM_K=31 ASM_MIN=1 ASM_CLIP=3.5 ./assemble/run.sh ../dev/mini/manifest.tsv minitrust31.fa 8 > minitrust31.log 2>&1
ASM_CORRECT=1 ASM_K=25 ASM_MIN=1 ASM_CLIP=3.5 ./assemble/run.sh ../dev/mini/manifest.tsv minitrust25.fa 8 > minitrust25.log 2>&1
ASM_CORRECT=1 ASM_MIN=1 ./assemble/run.sh ../dev/mini/manifest.tsv miniobserved.fa 8 > miniobserved.log 2>&1
ASM_CORRECT=1 ASM_MIN=1 ASM_BALANCED=1 ./assemble/run.sh ../dev/mini/manifest.tsv minibalance.fa 8 > minibalance.log 2>&1
ASM_CORRECT=1 ASM_MIN=1 ASM_CLIP=2.5 ./assemble/run.sh ../dev/mini/manifest.tsv miniclip25.fa 8 > miniclip25.log 2>&1
ASM_CORRECT=1 ASM_MIN=1 ASM_Q=30 ./assemble/run.sh ../dev/mini/manifest.tsv miniq30.fa 8 > miniq30.log 2>&1
./assemble/run.sh ../dev/mini/manifest.tsv mini_final.fa 8 > mini_final.log 2>&1

g++ -O3 -std=c++17 -static-libstdc++ -static-libgcc check.cpp -o check
./check mini31.fa ../dev/mini/refs/*.fna > mini31.check.txt
./check mini31single.fa ../dev/mini/refs/*.fna > mini31single.check.txt
./check minicorrect.fa ../dev/mini/refs/*.fna > minicorrect.check.txt
./check mini21c.fa ../dev/mini/refs/*.fna > mini21c.check.txt
./check mini31c.fa ../dev/mini/refs/*.fna > mini31c.check.txt
./check mini21singlec.fa ../dev/mini/refs/*.fna > mini21singlec.check.txt
./check minipair.fa ../dev/mini/refs/*.fna > minipair.check.txt
./check minitrust31.fa ../dev/mini/refs/*.fna > minitrust31.check.txt
./check minitrust25.fa ../dev/mini/refs/*.fna > minitrust25.check.txt

g++ -O3 -std=c++17 -fopenmp -static-libstdc++ -static-libgcc evaluate.cpp -o evaluate
./evaluate minitrust31.fa ../dev/mini/refs/*.fna > minitrust31.eval.txt
./evaluate minipair.fa ../dev/mini/refs/*.fna > minipair.eval.txt
./evaluate miniobserved.fa ../dev/mini/refs/*.fna > miniobserved.eval.txt
./evaluate minibalance.fa ../dev/mini/refs/*.fna > minibalance.eval.txt
./evaluate miniclip25.fa ../dev/mini/refs/*.fna > miniclip25.eval.txt
./evaluate miniq30.fa ../dev/mini/refs/*.fna > miniq30.eval.txt
./evaluate mini_final.fa ../dev/mini/refs/*.fna > mini_final.eval.txt

g++ -O3 -std=c++17 -static-libstdc++ -static-libgcc simulate.cpp -o simulate
./simulate ../dev/mini/refs/Bacillus_subtilis.fna simlong.bin 40 .015
./assemble/assembler simlong.bin simlong.fa 8 31 1 2 > simlong.log 2>&1
ASM_CLIP=5 ./assemble/assembler simlong.bin simlongclip.fa 8 31 1 2 > simlongclip.log 2>&1
./simulate ../dev/mini/refs/Bacillus_subtilis.fna simdeep.bin 400 .015
./assemble/assembler simdeep.bin simdeep.fa 8 31 1 3 > simdeep.log 2>&1
./evaluate simdeep.fa ../dev/mini/refs/Bacillus_subtilis.fna > simdeep.eval.txt
./simulate ../dev/mini/refs/Bacillus_subtilis.fna simrough.bin 40 .04
./assemble/assembler simrough.bin simrough2.fa 8 31 1 2 > simrough2.log 2>&1
./evaluate simrough2.fa ../dev/mini/refs/Bacillus_subtilis.fna > simrough2.eval.txt
./assemble/assembler simrough.bin simrough3.fa 8 31 1 3 > simrough3.log 2>&1
./evaluate simrough3.fa ../dev/mini/refs/Bacillus_subtilis.fna > simrough3.eval.txt
./assemble/assembler simdeep.bin simdeep2.fa 8 31 1 2 > simdeep2.log 2>&1
./evaluate simdeep2.fa ../dev/mini/refs/Bacillus_subtilis.fna > simdeep2.eval.txt

g++ -O3 -std=c++17 -static-libstdc++ -static-libgcc simshort.cpp -o simshortgen
./simshortgen ../dev/mini/refs/Bacillus_subtilis.fna simshort/reads 40
ASM_CORRECT=1 ASM_K=31 ASM_MIN=2 ./assemble/run.sh simshort/manifest.tsv simshort.fa 8 > simshort.log 2>&1
./check simshort.fa ../dev/mini/refs/Bacillus_subtilis.fna > simshort.check.txt
ASM_CORRECT=1 ASM_MIN=1 ./assemble/run.sh simshort/manifest.tsv simshort1.fa 8 > simshort1.log 2>&1
./evaluate simshort1.fa ../dev/mini/refs/Bacillus_subtilis.fna > simshort1.eval.txt
python3 community_test.py > community_test.console.log 2>&1
```

`community_test.py` is a development-only driver outside the submission. It generates separate circular molecules from every supplied FASTA record, mixes all eight bacterial references, uses per-organism short-read coverages `[60,20,60,12,25,40,60,25]` and long-read coverages `[80,15,80,10,30,40,80,20]`, invokes this assembler at eight threads, and runs the local checker. Its simulations and evaluators are not runtime dependencies.

## Research references

No public web research, external source code, competing assembler implementation, or external library was used. This implementation and both development diagnostics were written locally.

Additional commands for larger-k exploration, consolidation, and the final source-only verification:

```
ASM_K=63 ./assemble/run.sh community_test/short/manifest.tsv community_test/short63.fa 8 > community_test/short63.log 2>&1
./evaluate community_test/short63.fa ../dev/mini/refs/*.fna > community_test/short63.eval.txt
ASM_K=63 ./assemble/run.sh ../dev/mini/manifest.tsv mini63.fa 8 > mini63.log 2>&1
./evaluate mini63.fa ../dev/mini/refs/*.fna > mini63.eval.txt
./assemble/assembler_wide community_test/long.bin community_test/long63.fa 8 63 1 2 > community_test/long63.log 2>&1
./evaluate community_test/long63.fa ../dev/mini/refs/*.fna > community_test/long63.eval.txt
ASM_K=127 ./assemble/run.sh community_test/short/manifest.tsv community_test/short127.fa 8 > community_test/short127.log 2>&1
./evaluate community_test/short127.fa ../dev/mini/refs/*.fna > community_test/short127.eval.txt
./assemble/fuse community_test/fused.fa community_test/short.fa community_test/short63.fa > community_test/fused.log 2>&1
./evaluate community_test/fused.fa ../dev/mini/refs/*.fna > community_test/fused.eval.txt
./assemble/fuse minifused.fa miniclip25.fa mini63.fa > minifused.log 2>&1
./evaluate minifused.fa ../dev/mini/refs/*.fna > minifused.eval.txt
./assemble/fuse community_test/fused2.fa community_test/short.fa community_test/short63.fa > community_test/fused2.log 2>&1
./evaluate community_test/fused2.fa ../dev/mini/refs/*.fna > community_test/fused2.eval.txt
./assemble/fuse minifused2.fa miniclip25.fa mini63.fa > minifused2.log 2>&1
./evaluate minifused2.fa ../dev/mini/refs/*.fna > minifused2.eval.txt
./assemble/fuse community_test/long_fused.fa community_test/long.fa community_test/long63.fa > community_test/long_fused.log 2>&1
./evaluate community_test/long_fused.fa ../dev/mini/refs/*.fna > community_test/long_fused.eval.txt
./assemble/fuse community_test/fused3.fa community_test/short.fa community_test/short63.fa community_test/short127.fa > community_test/fused3.log 2>&1
./evaluate community_test/fused3.fa ../dev/mini/refs/*.fna > community_test/fused3.eval.txt
./assemble/run.sh circle_test/manifest.tsv circle_test/hifi.fa 2 > circle_test/hifi.log 2>&1
python3 verify_submission.py > preflight.console.log 2>&1
```

The verification script copies only the seven submission source/script/documentation files to `preflight/assemble/`, runs its build there, runs the supplied mini manifest, compares the resulting sequences with the selected development output, creates a gzipped synthetic ONT FASTQ from the development stress fixture, and checks an exact circular HiFi reconstruction at one thread. It and all verification outputs remain outside the submitted directory. Exploratory 127-mer commands above refer to an earlier development revision; that backend is not included in the final submission.

A second source-only copy also exercised the automatic build path, with compiler temporaries contained in the copied tool directory:

```
./source_only/assemble/run.sh circle_test/manifest.tsv source_only_hifi.fa 1 > source_only_hifi.log 2>&1
```

It rebuilt all four executables, reconstructed the exact 50,000-base circle, and left no compiler temporary directory. Submission packaging removes generated native binaries and Python bytecode; the benchmark rebuilds from the seven supplied files.
