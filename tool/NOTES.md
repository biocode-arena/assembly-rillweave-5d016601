# RillWeave 0.1.0

RillWeave is a CPU metagenome assembler for paired Illumina DNA, ONT DNA and HiFi DNA. Each technology has a separate profile. The implementation is C++17 with OpenMP. No stage uses a GPU.

## Algorithm

### Paired short reads

I use a sparse bidirected de Bruijn graph. The keys are canonical 29-mers whose leftmost or rightmost 13-mer has the minimum strand-independent hash among the 17 positions. Both ends count on a tie. These closed syncmers need no flanking sequence to select them.

* I try gapless inward-facing mate overlaps with 8-base seeds. A match needs at least 24 bases of overlap and must pass tests on total mismatches and high-quality disagreements. The higher-quality call wins disagreements. For a library with less than 1% success after the initial batch, I stop trying to merge. Unmerged reads receive quality-based 3-prime trimming.
* I spool two-bit reads, a quality summary, and delta-coded anchor locations. I partition full canonical keys by a reversible multiplicative permutation, radix-sort and count them. The low six bits of the stored word hold the count, saturated at 63. A prefix directory indexes keys observed at least twice.
* A second scan links successive retained anchors up to 29 bases apart. Each edge has a reverse-complement twin. One link per side fits inline. Contested sides use overflow lists. I prune weak alternatives relative to the best edge at that side. For example, a singleton loses to six observations. The cutoff rises for very deep branches.
* A further scan finds reads that span longer gaps between open sides. Both ends must accept the same connection. Competing overhangs can veto it. Mean read quality and then sequence break ties for the same endpoints. Other terminal extensions are clipped where the reads disagree. The gap bases come from a read.
* I spell maximal nonbranching paths, translate branch incidences through a ranked bit vector, and repeatedly trim short weak tips, links and simple low-support bubble arms. Dead ends can join by reciprocal suffix-prefix overlap, with a longer minimum for large graphs.
* I remap reads to sampled unique anchors near unitig ends. Concordant mappings on long unitigs estimate the insert distribution. Single reads give direct gap measurements and pairs give constraints on candidate distances. A bounded traversal tries decreasing flank lengths, scoring paths by spanning reads, plausible inserts and links to interior nodes. It can visit a directed node up to three times to compare short tandem copy counts. Repeats with multiple substantial branches at both ends may only be interior nodes. I require reciprocal path agreement and separation from the runner-up. For previously disconnected ends, concordant pairs can support shorter suffix-prefix overlaps. I do not fill positive gaps with arbitrary bases or runs of Ns.

### Long reads

I use a read overlap graph followed by consensus on the selected layout.

* Reads are packed at two bits per base. For HiFi, I select minimizers of canonical 23-mers in windows of 69 positions. For ONT, I collapse homopolymer runs for seeding and keep original base coordinates. I use k = 17 and a 17-position window below mean Phred 16, otherwise k = 19 and a 25-position window. For libraries above 12 Gbp the window can increase to spread out the index, up to 240 positions.
* Depth probes on a deterministic subset of fingerprints omit reads with many already deep seeds. I partition minimizers by a 32-bit fingerprint, sort within bins and discard singletons and very frequent groups. For each query, I group strand-aware seed hits by target. I pick a dense band of diagonals, extract monotone matches and require sufficient extent, terminal agreement and match density. An overlap retains the coordinate pair of an interior shared seed.
* I compare overlap support to the typical support of the two reads, remove contained reads from the layout and flag some discontinuous reads. I remove direct arcs explained by two-edge paths to the same oriented read at a compatible position. The remaining extensions must dominate alternatives and be reciprocal. I spell paths by cutting at shared seed coordinates. For a closed path I try to emit one traversal.
* Contained reads can still vote on consensus. I align neighboring raw read intervals to each layout piece, extending both ways from a matching word. A bounded unit-cost edit wavefront advances in blocks and traces back substitutions and indels. I normalize run indels, tally bases and deletions per column, and group insertion strings at each boundary. HiFi indels need a majority. ONT also admits an indel with at least two votes and 40% support. Competing insertion alleles need a unique winner. Polished slices are concatenated in path order.

## Workflow

`build.sh` compiles `main.cpp` into `rill` in its own directory. It links the system gzip runtime via `libz.so.1`. The small C declarations in `common.hpp` avoid a dependency on zlib development headers. `run.sh` sets the worker count and invokes the executable. It also builds on first use if needed.

```sh
assemble/build.sh
assemble/run.sh ../dev/mini/manifest.tsv out.fa 8
```

The arguments are a TSV manifest, output FASTA path and thread count. `main.cpp` and `common.hpp` resolve files relative to the manifest, read plain or gzipped four-line FASTQ and write wrapped FASTA with unique identifiers for sequences of at least 500 bp. Progress goes to standard error. Within a technology the program pools rows. Illumina rows require R1 and R2 in order. `short.hpp` handles short-read encoding, counting, graph construction and cleaning. `threading.hpp` implements graph path selection and mate-supported overlap closure. `long.hpp` implements long-read storage, minimizer selection and overlap discovery. `layout.hpp` orders and orients reads. `polish.hpp` computes consensus.

Short-read temporary streams switch from memory to unlinked files opened in the working directory. They are closed when consumed. The long-read index, overlap graph and batches of consensus pieces reside in RAM. The files in `checks/` are optional local diagnostics. Neither entry point invokes them or reads reference genomes.

## References

I used the supplied task description, scoring module, mini FASTQ pair and mini development references. I consulted no outside papers, source code or services. I did not run any competing assembler or assembly evaluator.

## Development results

### Measurement method

The actual development sample has 661,773 pairs of 151 bases, totaling 199,855,446 bases. I checked output against all sequences in the eight supplied FASTA files. The independent development program `checks/audit.cpp` indexes unique canonical 21-mers of the references, samples contig seeds at stride seven, groups compatible oriented hits and computes unit-cost edit distances across gaps. It counts covered reference positions once. Duplication is aligned query length divided by covered reference bases. The edit rate counts individual base edits per 100,000 aligned bases. A large split flag means two substantial blocks on different reference sequences or strands, or a change in diagonal above 1,000 bases. The local capped fraction weights blocks of at least 2 kb by their length capped at 50 kb and divides by 50 kb times all emitted bases.

The checker can miss alignments in repeats, misplace similar strains, or split a valid alignment. Its split flags and edit counts differ from the official definitions. I use it for comparisons during development. The official scores, official corrected blocks, read-back mapping, hidden sets and comparisons against other tools were not measured. The official evaluator and mapper are absent, the benchmark inputs are private and the harness performs those comparisons.

### Native mini run

With eight threads the clean build assembled 21,991,450 bp in 18,823 contigs in **2.57 s** with **361,492 KiB** peak RSS. N50 was **1,292 bp** and the longest contig was **16,760 bp**. The local check estimated 70.29% reference coverage, 1.0021 duplication and 149.34 edits per 100,000 aligned bases. It found 168 split flags, including 156 large ones, and 130 contigs without a block of at least 160 bases. Only 0.02023 of the maximum length-weighted block credit was recovered. The library was particularly fragmented. Of the 661,773 pairs, 563,440 merged, so much of the raw base count covers the same positions twice in a fragment.

An early short-read implementation that emitted graph paths before the gap, cleaning and repeat passes took 1.92 s, peaked at 377,108 KiB, and had N50 797 bp and 34.89% estimated coverage when rechecked with the final checker. The extra joins increased coverage and contiguity at the cost of more suspected errors. An intermediate, more permissive configuration reached 71.81% coverage and 1,358 bp N50 with 256 large flags. I retained the more conservative final version.

### Checks derived from the supplied references

No native ONT or HiFi development reads were supplied. I used overlapping windows of the mini references to check graph construction, strand handling, overlap consistency and polishing. These are controlled diagnostics with known limitations. They do not measure real long-read performance.

* `paired` uses 150-base ends of 315–454 bp reference windows, with random strand and roughly 20-fold raw depth. `sparse` keeps two of every five pairs. `combined` pools the original mini pair with the `paired` files in a two-row manifest.
* `hifi` and `ont` use the same clean set of 20,663 windows of 9,500–20,500 bases, shortened for small reference segments. The input contains 309,496,058 bases. Window start and strand vary. The stress checks drop 0.4% of bases in expectation for `thin_hifi`, 4% for `thin_ont` and 8% for `strong_ont`. For `balanced`, each base has a 3.5% chance of being dropped and a separate, mutually exclusive 3.5% chance of being duplicated. Quality characters are constant Q40 except in the strong and balanced checks, where they are Q12. These perturbations do not model instrument-specific error, uneven community composition or native read length distributions.
* All wall times below include FASTQ input through FASTA output. The derived inputs are uncompressed. Only the original mini files are gzip compressed. Wall time and peak RSS are single-run observations from GNU time. RSS is resident process memory, which does not measure temporary disk use. Timings varied with machine load.

| Input | s | Peak KiB | Contigs | N50 bp | Recovery | Duplication | Edits / 100 kb | Large flags | Capped fraction |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `paired` | 3.33 | 982,520 | 1,048 | 74,377 | 97.12% | 1.0000 | 1.72 | 0 | 0.82267 |
| `sparse` | 1.96 | 484,828 | 2,019 | 29,235 | 97.07% | 1.0001 | 3.53 | 7 | 0.59803 |
| `combined` | 4.86 | 1,275,296 | 1,139 | 72,305 | 97.11% | 1.0000 | 2.07 | 7 | 0.81559 |
| `hifi` | 1.89 | 255,868 | 17 | 4,754,363 | 99.87% | 1.0006 | 0.02 | 0 | 0.99957 |
| `ont` | 2.27 | 367,476 | 26 | 2,140,857 | 99.87% | 1.0025 | 0.95 | 0 | 0.99925 |
| `thin_hifi` | 1.77 | 253,908 | 17 | 4,754,172 | 99.86% | 1.0005 | 3.04 | 0 | 0.99946 |
| `thin_ont` | 2.52 | 350,760 | 31 | 2,017,802 | 99.67% | 1.0023 | 306.44 | 0 | 0.99550 |
| `balanced` | 4.12 | 452,424 | 35 | 1,899,260 | 99.66% | 1.0051 | 463.61 | 0 | 0.99548 |
| `strong_ont` | 4.30 | 438,056 | 57 | 1,332,398 | 99.65% | 0.9920 | 2368.64 | 0 | 0.98963 |

In development the two-row check exposed weak error branches. Scaling the pruning cutoff with local support increased N50 from 46,128 to 72,305 bp while large flags increased from five to seven. On `balanced`, changing ONT seeding and indel support together brought the local edit rate from 978.05 to 465.48 per 100 kb before the final insertion tie handling. Lowering the threshold further to one third increased it to 668.31. I retained the 40% rule. In a separate trial on `thin_ont`, two polishing rounds gave only a modest improvement over one with the original thresholds, from 576.99 to 555.64 estimated edits per 100 kb under an earlier version of the gap checker. The submission uses one round.

### Commands

I worked in the writable directory. The following commands reproduce the clean build and the reported checks from the delivered files. `cases` and `verify` were new directories. `checks/derive.py` consolidates the development window generators. I compared every generated FASTQ byte for byte with the earlier working files. The local checker writes its optional per-contig split log beside each tested FASTA.

```bash
cat ../TASK.md
cat ../score.py
cat ../dev/mini/manifest.tsv
python3 assemble/checks/derive.py ../dev/mini cases
mkdir verify
cp -R assemble verify/
verify/assemble/build.sh
g++ -O3 -march=native -std=c++17 -fopenmp assemble/checks/audit.cpp -o localcheck
for name in mini paired sparse combined hifi ont thin_hifi thin_ont balanced strong_ont; do
  manifest=cases/$name.tsv
  if [ "$name" = mini ]; then manifest=../dev/mini/manifest.tsv; fi
  /usr/bin/time -f "$name %e s %M KiB" -a -o final.times verify/assemble/run.sh "$manifest" "final-$name.fa" 8 2>"final-$name.log"
  tail -1 final-$name.log
done
./localcheck ../dev/mini/refs final-*.fa | tee final.scores
```

During tuning I rebuilt between revisions. These are the comparison commands for the earlier outputs mentioned above. The short names such as `v0.fa` refer to local outputs, outside the tool. The early `audit` executable used a shorter maximum gap for detailed edit checking. In the final checker I extended this to handle longer repeated regions in the window diagnostics.

```bash
assemble/build.sh
/usr/bin/time -v assemble/run.sh ../dev/mini/manifest.tsv v0.fa 8
/usr/bin/time -f '%e s %M KiB' assemble/run.sh ../dev/mini/manifest.tsv v7.fa 8
/usr/bin/time -f '%e s %M KiB' assemble/run.sh combined.tsv combined17.fa 8
/usr/bin/time -f '%e s %M KiB' assemble/run.sh thin_ont.tsv to.fa 8
/usr/bin/time -f '%e s %M KiB' assemble/run.sh thin_ont.tsv to3.fa 8
/usr/bin/time -f '%e s %M KiB' assemble/run.sh balanced.tsv bal4.fa 8
/usr/bin/time -f '%e s %M KiB' assemble/run.sh balanced.tsv bal5.fa 8
/usr/bin/time -f '%e s %M KiB' assemble/run.sh balanced.tsv bal6.fa 8
./audit to3.fa o3.fa
g++ -O3 -march=native -std=c++17 assemble/checks/audit.cpp -o assess
./assess ../dev/mini/refs v0.fa v7.fa v12.fa paired12.fa sparse12.fa h2.fa o4.fa th.fa to4.fa
./assess ../dev/mini/refs combined17.fa
./assess ../dev/mini/refs bal4.fa
./assess ../dev/mini/refs strong5.fa bal5.fa to5.fa
./assess ../dev/mini/refs strong6.fa bal6.fa to6.fa
```

I forced disk-backed storage by lowering both spool thresholds to 64 KiB in a disposable build. The resulting mini FASTA, a one-thread run and the eight-thread clean run had identical SHA-256 digests. An address and undefined-behavior sanitizer build also reproduced the final mini FASTA and ran on the first 1,000 deletion-perturbed ONT-mode windows with no sanitizer diagnostic. The subset came from the same working FASTQ as `cases/thin_ont.fq`.

```bash
mkdir final-spill
cp assemble/{*.hpp,main.cpp,*.sh} final-spill/
sed -i 's/8u<<20);/64u<<10);/;s/512u<<20);/64u<<10);/' final-spill/short.hpp
final-spill/build.sh
final-spill/run.sh ../dev/mini/manifest.tsv force.fa 8 2>force.log
cmp final-mini.fa force.fa
verify/assemble/run.sh ../dev/mini/manifest.tsv single.fa 1 2>single.log
cmp final-mini.fa single.fa
sha256sum final-mini.fa force.fa single.fa
head -n 4000 thin_ont.fq > subset.fq
sed 's/thin_ont.fq/subset.fq/g' thin_ont.tsv > subset.tsv
g++ -std=c++17 -O1 -g1 -fopenmp -Wall -Wextra -Wpedantic -fsanitize=undefined,address -fno-omit-frame-pointer assemble/main.cpp -l:libz.so.1 -o san3
ASAN_OPTIONS=detect_leaks=0 ./san3 subset.tsv san3-sub.fa 2 2>san3-sub.log
ASAN_OPTIONS=detect_leaks=0 ./san3 ../dev/mini/manifest.tsv san3-mini.fa 8 2>san3-mini.log
cmp final-mini.fa san3-mini.fa
```

## Limits

* Coverage gaps stop assembly. Very sparse short-read samples can yield few paths over 500 bp. Conflicting strains, chimeric fragments and long or near-identical repeats can cause breaks, copy-number errors and incorrect joins. In particular, the native mini run has many suspected splits. The short-read path estimates one insert distribution over the pooled data.
* The declared profiles cover one technology per invocation. If technologies are mixed the program places separate assemblies in the same FASTA. It does not perform hybrid consensus or cross-technology deduplication.
* Input assumes ordinary four-line FASTQ, Phred+33 and synchronized inward-facing mates. Illumina reads must fit a 16-bit length field. The sequence store has only two bits per base. Ambiguity codes lose their identity, although short-read anchors containing them are skipped. There is no reference-guided correction.
* Sequence fingerprints can collide. Very common seeds and high-depth long reads can be filtered. Noisy reads can miss the minimum seed density or receive too few votes. Uncontained isolated long reads can be emitted with little or no correction. In particular the strong deletion stress check still had over 2,300 edits per 100 kb. Circular layouts can cross the linear origin used in scoring.
* The compact representations require fewer than 2^31 solid short-read anchors and fewer than 2^24 long-read records after splitting very long reads. Reads longer than 125,000 bases are divided into overlapping pieces of up to 115,000 bases. Long-read records below 500 bases are skipped.
* I did not measure full 40 or 80 Gbp performance because those libraries were unavailable. Peak memory depends on the distinct anchors, unconnected ends, repeat multiplicities and overlap density. Temporary disk for large paired runs includes the packed reads and eight bytes per sampled key before counting. Neither the stress checks nor forcing the disk path establishes that the largest runs fit the evaluation limits.
