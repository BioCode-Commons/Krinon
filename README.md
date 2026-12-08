# Krinon

Krinon is an RNA-seq aligner with modular seed search, window clustering and alignment stitching. The `all-optimizations` branch includes the adopted algorithmic, memory and SIMD optimizations, along with alternative implementations.

## Current performance

Full human single-end dataset: 535,736,296 reads, 32 threads, including SAM output.

| Program | Total time | Speedup over STAR | Peak memory |
| --- | ---: | ---: | ---: |
| STAR | 987.16 s | 1.00× | 35.98 GB |
| Krinon (`all-optimizations`) | 453.56 s | **2.18×** | 63.17 GB |

Krinon was measured with huge pages, AVX2 splice scanning and the safe window-score certificate enabled, using scalar scheduling. These are single runs measured at different times.
