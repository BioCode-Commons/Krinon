# Krinon: master

This branch contains only the adopted algorithmic changes A1–A3 plus the conservative replacement for round 21. A1/A2 reject a window only when the original score upper bound cannot compete; A3 sends selected suffix-array occurrences from their owner, without changing hit order. Memory layout, huge pages, SIMD, branchless loop rewrites, finished-path reuse and experimental alternative backends are not imported from the complete branch.

Explicit safe-certificate use selects `KRINON_SE_CANDIDATE=anchor-pair` with the ordinary Krinon seed/window/stitch backends. With no candidate setting, the default remains complete legacy mapping. Alternative experimental names other than compatibility `full-unique` are rejected rather than silently enabled.

## Safe candidate completion

The default `KRINON_SE_CANDIDATE=legacy` runs complete seed finding, window construction and original-order stitching. Explicit `anchor-pair` now means a **window score certificate**, not the historical two-anchor early return. The original `ISeedFinder`, `IWindowBuilder`, `ISingleCandidateMapper` and pipeline contracts remain unchanged.

The certificate first obtains every normal seed and real window. It may try a non-first real window whose prefix and suffix seeds suggest the same continuous placement. It copies the whole window, including seed order and metadata, and runs the ordinary legacy stitcher. It returns those owned results only when every other valid window has a conservative upper score strictly below `S - max(0, scoreRange)`. Equal-score and near-score competitors cannot be skipped. Otherwise it clears the trial and stitches every window in its original order. A speculative Failure or exception also falls back in that order before selection, RNG or output.

This proof covers the existing complete search, not an exhaustive genome search or STAR as biological truth. For true single-end reads all paths belong to one mate: the global mate score cannot expand the window's own retention range. The retained window's ordering, best result and output candidate IDs are therefore independent of preceding windows. Other windows are certified outside the final selection range, so ties, NH/HI/MAPQ and RNG calls are preserved. Internal candidates that never reach output need not be retained.

Eligibility is deliberately narrow: native byte lookup, default legacy window and stitch implementations, default scoring/selection/limits, true SE, at most 32 runtime workers, no stage profiler or graph observation, and default unbounded scratch/hit-page policy. Read/reference geometry must be representable; each competing window has at most two seeds. `N * W < P` proves the old per-read candidate cap cannot stop before the selected window. Unknown bounds, equality, unsupported configurations and insufficient capacity all take complete fallback. The selected real window has at most 50 seeds; its local copy and fixed state are charged at 8 KiB per worker. This controlled-storage bound is not an allocator or RSS guarantee.

The historical whole-read unique shortcut (round 17) is withdrawn because a unique exact continuous match need not be the best scored alignment. The old round-21 two-anchor shortcut is replaced, not retained as another unsafe mode. `full-unique` explicitly logs legacy fallback. See [the certificate implementation](pipeline/single_end/anchor_pair.cpp).

## Build and verification status

Use the ordinary CMake product target. The recorded preparation build uses GCC 15.2, Release `-O3 -DNDEBUG`, `KRINON_ENABLE_RELEASE_IPO=OFF`, global/configuration IPO OFF, no global `-march`/`-mtune` and no LTO, with at most four build jobs. Existing regular tests/tools are retained from the protected pre-optimization baseline; later experiment-specific tests, shadow drivers and observer targets have been removed from the complete branch. Original stage profiling, trace tools, SAM comparators and correctness assertions remain.

This preparation stage does not run human data. New binaries have no measured human accuracy or speed result yet. The next separately reviewed validation uses each final binary once on the fixed 1M sample and the final master binary once on the full dataset; no cancelled full audit is resumed here.

## Historical measurements, not results for this version

The following were single 32-thread runs of 535,736,296 reads, before withdrawing round 17 and replacing round 21. Values come from the saved collectors; they are not repeated-run means or variability estimates. Whole time is GNU elapsed time. Mapping time is the product's runtime interval (STAR timestamps have one-second resolution). Whole minus mapping is a non-mapping residual, not pure loading time.

| Historical version | Whole seconds | Mapping seconds | Whole improvement vs prior Krinon version |
| --- | ---: | ---: | ---: |
| STAR1 | 987.16 | 967.000 | — |
| V0.1 | 619.36 | 600.876 | — |
| V1.1 | 599.27 | 580.798 | 3.244% |
| V2.1 | 595.36 | 576.874 | 0.652% |
| V3.1 | 571.33 | 552.812 | 4.036% |
| V4.1 | 527.96 | 509.390 | 7.591% |
| V5.1 | 513.08 | 494.538 | 2.818% |

V0 is the protected pre-1203 baseline; V1 adds the single-seed score bound, V2 the multi-seed bound, V3 owner-side selected-hit delivery, V4 the now-withdrawn whole-read shortcut, and V5 the now-replaced two-anchor shortcut. Old V5's 513.08 s is 17.160% below V0's 619.36 s and about 1.924× the historical STAR throughput. These numbers cannot be attributed to the new certificate. Full structural SAM audit completed for STAR and V0; V1 audit was cancelled by the user; V2–V5 were not audited. The aggregate PERFORMANCE file was therefore not produced. Measurement completion is not an audit PASS.

The previous fixed-sample difference counts 565/570 belong to the withdrawn shortcuts. The historical 570 = 317 + 248 + 5 is a provenance decomposition, not mutually exclusive current causes (20 of the original 317 also changed in round 17). A difference rate against STAR is implementation disagreement, not a truth-validated error rate. The new binaries must be checked rather than inheriting 317, 565 or 570 as an achieved result. The earlier 404.34 s/2.449× round-21 result likewise remains historical, with a different measurement context.

[Current safety review and preparation evidence](/home/yuxuan/RNAaligner/profiles/algorithm_only_20261207/best-score-preservation/MASTER_XHIGH_REVIEW.md) are kept outside the product source tree. The final version-specific result will be recorded there after validation.
