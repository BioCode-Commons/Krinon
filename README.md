# Krinon

Krinon is an RNA-seq aligner with modular seed search, window clustering and alignment stitching. The `master` branch contains the adopted algorithmic optimizations.

## Current performance

Full human single-end dataset: 535,736,296 reads, 32 threads, including SAM output.

| Program | Total time | Speedup over STAR | Peak memory |
| --- | ---: | ---: | ---: |
| STAR | 987.16 s | 1.00× | 35.98 GB |
| Krinon (`master`) | 580.36 s | **1.70×** | 63.20 GB |

Krinon was measured with the safe window-score certificate enabled (`KRINON_SE_CANDIDATE=anchor-pair`). These are single runs measured at different times.

## Benchmark setup

| Item | Configuration |
| --- | --- |
| CPU | AMD EPYC 9634, 84 physical cores / 168 logical CPUs; 32 mapping threads used |
| Memory | Approximately 188.3 GiB available to the system |
| Storage | NVMe SSD, Micron MTFDKCC3T2TGQ, 3.2 TB |
| OS | Ubuntu 26.04 LTS, x86-64 Linux |
| Dataset | Human RNA-seq, SRR21781765; complete R1 FASTQ treated as single-end, 535,736,296 reads, 179.3 GB uncompressed |
| Reference | GRCh38 primary assembly with GENCODE v50 primary-assembly annotation; index built with `sjdbOverhang=150` |

## Benchmark command

The command below uses the executable measured above and the existing index. Set `RNA_ROOT` to the workspace path and use a fresh output directory for each run. Total time includes initialization, mapping, SAM output and finalization.

```bash
RNA_ROOT=/home/yuxuan/RNAaligner
OUT="$RNA_ROOT/benchmark-results/master"
mkdir -p "$OUT"

env -i PATH=/usr/bin:/bin LC_ALL=C TZ=UTC \
  KRINON_SE_CANDIDATE=anchor-pair \
  /usr/bin/time -v -o "$OUT/time.txt" \
  "$RNA_ROOT/profiles/algorithm_only_20261207/all-sync-cleanup/krinon-refactored.master" \
  --runMode alignReads --runThreadN 32 \
  --genomeDir "$RNA_ROOT/reference/indexes/krinon-gencode-v50" \
  --readFilesIn "$RNA_ROOT/data/reads/SRR21781765_1.fastq" \
  --outFileNamePrefix "$OUT/out." \
  --outSAMtype SAM --outSAMunmapped Within --outSAMorder Paired \
  --io-backend pread \
  --seed-backend krinon --window-backend krinon --stitch-backend krinon \
  --profile-runtime >"$OUT/stdout.log" 2>"$OUT/stderr.log"
```

`time.txt` records total elapsed time and peak RSS; `stderr.log` records mapping time. The original benchmark additionally monitored process memory and terminated at 64 GB; this direct command does not enforce that limit.
