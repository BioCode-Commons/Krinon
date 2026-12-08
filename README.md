# Krinon

Krinon is an RNA-seq aligner with modular seed search, window clustering and alignment stitching. The `master` branch contains the adopted algorithmic optimizations.

## Current performance

Full human single-end dataset: 535,736,296 reads, 32 threads, including SAM output.

| Program | Total time | Speedup over STAR | Peak memory |
| --- | ---: | ---: | ---: |
| STAR | 987.16 s | 1.00× | 35.98 GB |
| Krinon (`master`) | 580.36 s | **1.70×** | 63.20 GB |

Krinon was measured with the safe window-score certificate enabled (`KRINON_SE_CANDIDATE=anchor-pair`). These are single runs measured at different times.
