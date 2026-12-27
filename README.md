# Krinon

Krinon aligns single-end and paired-end RNA reads against a genome. It builds its own suffix array index, accepts STAR-style options and writes SAM, BAM, splice junctions and optional expression counts.

- The [architecture and algorithm guide (Chinese)](../docs/ARCHITECTURE.zh-CN.md) follows a fragment from the command line to output and identifies where to change each algorithm.
- The [Chinese](FILES.zh-CN.md) and [English](FILES.md) file guides describe individual files by directory.
- The [refactoring and validation report (Chinese)](../docs/VALIDATION.zh-CN.md) covers the recent before-and-after tests, timing samples and remaining design constraints.

## Build and test

Use CMake 3.20 or later, C and C++20 compilers, zlib development headers, threads and Python 3 for the tests. OpenMP is optional. Run these commands from the project root.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 8
ctest --test-dir build --parallel 4 --output-on-failure
build/krinon-refactored --help
```

Use the bundled reference and test read to check index creation and SAM output. The last command prints the test read's name and SAM flag 4.

```bash
demo=$(mktemp -d)
build/krinon-refactored --runMode genomeGenerate --genomeDir "$demo/index" \
  --genomeFastaFiles tests/fixtures/star_rank_probe.fa \
  --genomeChrBinNbits 8 --genomeSAindexNbases 4 --runThreadN 2
build/krinon-build-search-extension --genomeDir "$demo/index" --kmer-bases 4
build/krinon-refactored --genomeDir "$demo/index" \
  --readFilesIn tests/fixtures/unmapped_read.fastq --runThreadN 2 \
  --outSAMunmapped Within --outFileNamePrefix "$demo/"
cut -f1,2 "$demo/Aligned.out.sam" | grep '^no-map'
```

Single-end and paired-end runs use Krinon for seed search, window building and stitching by default. Each backend option overrides one stage. With `krinon-search.ext` in place, add `--twopassMode Basic` for two-pass mapping. Krinon rebuilds the search tables in memory when runtime insertions change the index. To use a base index alone, specify `--seed-backend star`.

For paired-end input pass both files together as `--readFilesIn R1.fastq R2.fastq`. Use `--profile-runtime` to see the backend choices and timing.

## Historical full-dataset comparison with STAR

Each program aligned 535,736,296 human single-end reads with 32 mapping threads and wrote complete SAM output including records with flag `0x4` set. Each row reports one run on the same machine. Timing started with loading the existing index and ended when the program finished writing and finalizing its output. Index construction preceded the timed run, and result comparison followed it.

| Program | Total time | Speedup over STAR | Peak memory |
| --- | ---: | ---: | ---: |
| STAR 2.7.11b | 991.83 s | 1.00× | 33.486 GiB |
| Krinon (`8c9aad5`) | 456.08 s | **2.17×** | 57.975 GiB |

Peak memory is the maximum resident set size of the alignment process. The Release build used the standard GCC x86-64 target. A separate build ran during the last nine seconds of the Krinon measurement.

### Correctness report

The full comparison grouped SAM body records by read name and compared each group in its original order, including secondary alignments. The two Krinon builds (`master` at `2b01033` and `all-optimizations` at `bfee8a8`) agreed on every read. Both gave the following results against STAR 2.7.11b.

| Result per read | Reads |
| --- | ---: |
| Identical SAM records | 535,604,104 |
| Same alignments and primary, different hit order or `HI` indices | 90,790 |
| Same alignments, different primary among tied best hits | 41,381 |
| Krinon primary scored one point higher | 14 |
| Krinon found a new alignment tied for the best score | 1 |
| Krinon mapped one additional read | 1 |
| Both set flag `0x4` and reported different `AS` scores | 5 |
| **Total** | **535,736,296** |

The two programs reported the same set of alignment paths for **535,736,280 reads**. A path is defined by chromosome, start, strand and CIGAR. Krinon mapped every read that STAR mapped, with an equal or higher primary score. For each read where the path sets differed, Krinon reported at least one additional path. A different primary can affect counts based on primary alignments alone.

The per-read check of the default build (`8c9aad5`) covered a sample of **1,000,000 reads**, including all 132,192 reads with a SAM difference from STAR. Every sampled read matched the audited Krinon output. The full rerun also matched the earlier Krinon record count (580,274,373), alignment statistics and splice junction table.

### Benchmark setup

| Item | Configuration |
| --- | --- |
| CPU | AMD EPYC 9634, 84 physical cores, 168 logical CPUs |
| Memory | 188.3 GiB |
| Storage | Micron MTFDKCC3T2TGQ 3.2 TB NVMe SSD |
| OS and build | Ubuntu 26.04 LTS x86-64, GCC 15.2.0, CMake 4.2.3 |
| Dataset | SRR21781765, complete plain-text R1 FASTQ (179.3 GB) |
| Reference | GRCh38 primary assembly, GENCODE v50 primary assembly annotation, `sjdbOverhang=150` |

### Build commands

Run the blocks in order from the root of the `master` checkout in one Bash session. Start with a fresh build directory. Set `RNA_ROOT` to the directory containing `data`, `reference` and the extracted STAR 2.7.11b distribution. The STAR binary below is the Linux x86-64 release used for the baseline.

```bash
set -e
RNA_ROOT=$(cd .. && pwd)
BUILD="$RNA_ROOT/build/release"
REF="$RNA_ROOT/reference"
READS="$RNA_ROOT/data/reads/SRR21781765_1.fastq"
KI="$REF/indexes/krinon-gencode-v50"
SI="$REF/indexes/star-gencode-v50"

cmake -S . -B "$BUILD"
cmake --build "$BUILD" --parallel 32
KRINON="$BUILD/krinon-refactored"
STAR="$BUILD/STAR"
install -m 755 "$RNA_ROOT/STAR-2.7.11b/bin/Linux_x86_64/STAR" "$STAR"
```

If both indexes and `$KI/krinon-search.ext` already exist, continue with the benchmark command. Use fresh index directories for a new reference. The default Krinon seed search requires `krinon-search.ext`.

```bash
genome=(--runMode genomeGenerate --runThreadN 32
        --genomeFastaFiles "$REF/GRCh38.primary_assembly.genome.fa"
        --sjdbGTFfile "$REF/gencode.v50.primary_assembly.annotation.gtf"
        --sjdbOverhang 150)
mkdir -p "$KI" "$SI"
if [[ ! -f "$KI/index.sa" ]]; then
  "$KRINON" "${genome[@]}" --genomeDir "$KI"
fi
if [[ ! -f "$KI/krinon-search.ext" ]]; then
  "$BUILD/krinon-build-search-extension" --genomeDir "$KI"
fi
if [[ ! -f "$SI/SA" ]]; then
  "$STAR" "${genome[@]}" --genomeDir "$SI" --outFileNamePrefix "$SI/"
fi
```

### Benchmark command

Allow about 445 GB for both SAM files. Each `.time` file records elapsed seconds followed by peak resident memory in KiB. Divide the second value by 1,048,576 for GiB.

```bash
test -s "$KI/krinon-search.ext"
OUT=$(mktemp -d "$RNA_ROOT/benchmark-master.XXXXXXXX")
echo "$OUT"
env -i PATH=/usr/bin:/bin LC_ALL=C TZ=UTC \
  /usr/bin/time -f '%e %M' -o "$OUT/krinon.time" \
  "$KRINON" --genomeDir "$KI" --readFilesIn "$READS" \
  --runThreadN 32 --outFileNamePrefix "$OUT/krinon." \
  --outSAMunmapped Within >"$OUT/krinon.stdout" 2>"$OUT/krinon.stderr"

env -i PATH=/usr/bin:/bin LC_ALL=C TZ=UTC \
  /usr/bin/time -f '%e %M' -o "$OUT/star.time" \
  "$STAR" --runMode alignReads --runThreadN 32 \
  --genomeDir "$SI" --readFilesIn "$READS" --outFileNamePrefix "$OUT/star." \
  --outSAMtype SAM --outSAMunmapped Within --outSAMorder Paired \
  --outSAMattributes Standard --outSAMmode Full --outSAMmultNmax -1 \
  --outFilterMultimapNmax 10 --outFilterMismatchNmax 10 \
  --outFilterScoreMinOverLread 0.66 --outFilterMatchNminOverLread 0.66 \
  --twopassMode None --peOverlapNbasesMin 0 >"$OUT/star.stdout" 2>"$OUT/star.stderr"
```

The indexed comparator groups records by read name and compares every field, accounting for variations in record order and tag order while preserving duplicate counts. Inspect the differing reads to assign the detailed categories above.

```bash
"$BUILD/compare-sam-fragments" --indexed \
  "$OUT/star.Aligned.out.sam" "$OUT/krinon.Aligned.out.sam" \
  SRR21781765 535736296 "$OUT/summary.json" "$OUT/differences.jsonl"
```
