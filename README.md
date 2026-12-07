# Krinon: all-optimizations

This branch retains the complete implementation work while removing unsafe approximate candidate exits and experiment-only instrumentation. It is not equivalent to enabling every optional optimization at once. Normal alternatives preserve their existing configuration restrictions and fallback rules.

| Area | Retained normal implementation / restriction |
| --- | --- |
| Seed/index | Byte or packed3 text; legacy, tail8 and FMD lookup variants, with their real compatibility guards and offline tail/FMD builders. |
| Window | Legacy, native and native-bitmap builders; unsupported certificate bindings use complete mapping. |
| Stitch | Legacy, demand, compact and compact-direct modules behind the existing interface; PE requests for SE alternatives explicitly use legacy. Only legacy stitch has the new certificate. |
| Memory/vectorization | Original mmap/huge-page options, packed text, SIMD match/splice scans and equivalent loop/storage changes remain optional or as previously selected. |
| Four-lane seeding | `KRINON_SE_INTERLEAVE=4` requires the supported certificate binding and deterministic default configuration. All natural seed queries now finish; no whole-read or P/Q early acceptance. One shared window/stitch workspace finishes lanes, with four active reads, sixteen ordered ready slots, cancellation and earliest-error handling. Default is `off`. |
| Candidate cache | `KRINON_CANDIDATE_REUSE=on` retains the exact-key candidate cache under its explicit packed3/native configuration; no selection/RNG/effects are cached. Default `off`; `shadow` is an error. |
| Resolved cache | `KRINON_RESOLVED_REUSE=on` explicitly falls back to the complete pipeline because its former proof depended on round 17. Cache/codec/table code and the real 32000 ns admission decision remain for recovery; there is no normal binding that enables it. Default `off`; `shadow` is an error. |
| Withdrawn names | `full-unique`, `anchor-unique` and `splice-pair` candidate requests explicitly log `actual=legacy`, with the missing-best-score-proof reason. Old unsafe factory/search sources are retained only in Git history/backups. |

For the safe certificate and interleaving, request the ordinary native byte/legacy window/legacy stitch modes; `KRINON_SE_CANDIDATE=anchor-pair` and optionally `KRINON_SE_INTERLEAVE=4`. The binder logs actual support. Unsupported scoring, reuse, stage profiling, reference metadata, thread counts or budgets take the complete scalar route. Four-lane controlled requested storage, including the certificate copy, remains limited to 2 MiB per worker and 64 MiB for 32 workers plus shared binding; observed process RSS remains a separate validation requirement below 64,000,000,000 bytes.

## Safe candidate completion

The default `KRINON_SE_CANDIDATE=legacy` runs complete seed finding, window construction and original-order stitching. Explicit `anchor-pair` now means a **window score certificate**, not the historical two-anchor early return. The original `ISeedFinder`, `IWindowBuilder`, `ISingleCandidateMapper` and pipeline contracts remain unchanged.

The certificate first obtains every normal seed and real window. It may try a non-first real window whose prefix and suffix seeds suggest the same continuous placement. It copies the whole window, including seed order and metadata, and runs the ordinary legacy stitcher. It returns those owned results only when every other valid window has a conservative upper score strictly below `S - max(0, scoreRange)`. Equal-score and near-score competitors cannot be skipped. Otherwise it clears the trial and stitches every window in its original order. A speculative Failure or exception also falls back in that order before selection, RNG or output.

This proof covers the existing complete search, not an exhaustive genome search or STAR as biological truth. For true single-end reads all paths belong to one mate: the global mate score cannot expand the window's own retention range. The retained window's ordering, best result and output candidate IDs are therefore independent of preceding windows. Other windows are certified outside the final selection range, so ties, NH/HI/MAPQ and RNG calls are preserved. Internal candidates that never reach output need not be retained.

Eligibility is deliberately narrow: native byte lookup, default legacy window and stitch implementations, default scoring/selection/limits, true SE, at most 32 runtime workers, no stage profiler or graph observation, and default unbounded scratch/hit-page policy. Read/reference geometry must be representable; each competing window has at most two seeds. `N * W < P` proves the old per-read candidate cap cannot stop before the selected window. Unknown bounds, equality, unsupported configurations and insufficient capacity all take complete fallback. The selected real window has at most 50 seeds; its local copy and fixed state are charged at 8 KiB per worker. This controlled-storage bound is not an allocator or RSS guarantee.

The historical whole-read unique shortcut (round 17) is withdrawn because a unique exact continuous match need not be the best scored alignment. The old round-21 two-anchor shortcut is replaced, not retained as another unsafe mode. `full-unique` explicitly logs legacy fallback. See [the certificate implementation](pipeline/single_end/anchor_pair.cpp).

## Build and verification status

Use the ordinary CMake product target. The recorded preparation build uses GCC 15.2, Release `-O3 -DNDEBUG`, `KRINON_ENABLE_RELEASE_IPO=OFF`, global/configuration IPO OFF, no global `-march`/`-mtune` and no LTO, with at most four build jobs. Existing regular tests/tools are retained from the protected pre-optimization baseline; later experiment-specific tests, shadow drivers and observer targets have been removed from the complete branch. Original stage profiling, trace tools, SAM comparators and correctness assertions remain.

Both final binaries have now completed one fixed uniform-1M correctness run: complete SAM output equals V3, the exact 317 differences to STAR are unchanged (0.0317%), and SJ/stable statistics agree. Master used the scalar safe certificate; all used the same certificate with AVX2 splice scanning and four-lane seeding. This does not validate every optional all-branch combination.

The previous stage’s single final full run used **master with explicit `KRINON_SE_CANDIDATE=anchor-pair`**, 32 CPU-active mapping workers and 535,736,296 reads: **580.36 s whole, 562.011 s mapping, 63,201,611,776 B maximum observed RSS**. It reported 580,256,853 SAM records in the runtime log; there was no independent full SAM scan or semantic recheck. The user cancelled further full checks. No current default-legacy full run was performed. The user subsequently authorized the single all full run reported below.

This is 6.29682% below the earlier V0 whole time and 1.700944× the earlier STAR throughput. It is 9.03 s (1.58%) slower than the earlier V3 run: the safe certificate showed no speed benefit here. These single, non-contemporaneous results do not prove universal slowdown. The certificate remains an optional correctness-preserving replacement; the default stays legacy+A1–A3. Old 513.08/404.34 s results used withdrawn shortcuts and are not final-version performance.

See the [detailed Chinese final report](/home/yuxuan/RNAaligner/profiles/algorithm_only_20261207/REPORT.zh-CN.md) for the per-round classification, conditional contributions, exact difference explanation, evidence limits and archive cleanup status. Optimization and measurement have stopped.

## Previous all run: huge0/four-lane configuration mismatch

The unchanged final all executable ran once with the already validated safe certificate + AVX2 splice scan + four-lane progress-v2 configuration, huge pages off, byte/legacy lookup and legacy window/stitch, scalar match and both reuse modes off. It completed 535,736,296 reads with 32 CPU-active mapping workers: **507.31 s whole, 488.899 s mapping, 63,201,026,048 B maximum observed RSS**, and 580,256,853 SAM records reported by the runtime log. GNU peak was 63,144,620,032 B; non-mapping residual was 18.411 s, not pure loading. Initialization reference/index/seed_bind/pipeline_setup was 4.25531/2.30731/9.40611/0.000201929 s.

Whole throughput is 1.94587136× the earlier STAR run and 1.143994796× the final master run (73.05 s or 12.587014956% less time). These are single non-contemporaneous configuration comparisons, not isolated AVX2/interleave contributions or validation of every all combination. The 3×/4× target remains unmet. Correctness reuses the completed final all 1M check; no new correctness run, full SAM scan or recheck was performed. See [the all result](/home/yuxuan/RNAaligner/profiles/algorithm_only_20261207/all-full-20261207/RESULT.json).

## Current all result after adopted-optimization configuration correction

The previous 507.31 s run used huge=0 and four-lane seeding. That was our configuration-selection error: it disabled the adopted index, seed-genome and reference huge-page paths while enabling an unadopted interleave experiment. It was not requested by the user. The unchanged all executable has now completed one corrected run with **huge=1, AVX2, safe anchor-pair, interleave=off**, keeping byte/legacy lookup, legacy window/stitch, scalar match and both reuse modes off.

The current result is **453.56 s whole, 439.453 s mapping, 63,172,485,120 B maximum observed RSS**, for 535,736,296 reads and 32 CPU-active mapping workers. Runtime logs report 580,256,853 SAM records; no independent full SAM scan was performed. Initialization reference/index/seed_bind/pipeline_setup was 1.03588/3.69813/8.95301/0.000154079 s; the 14.107 s non-mapping residual is not pure loading.

Both index mappings were anonymous/ready; seed/reference before_init and ready records confirmed advice success for the same child PID and ranges. SA smaps was exact at that observation; extension statistics covered a merged VMA and are not added to SA or presented as exact extension-only coverage. Successful advice does not prove 100% continuous physical huge-page coverage.

The whole ratio to the earlier STAR 987.16 s is **2.176470588×**. This is 53.75 s (10.5951%) below the misconfigured 507.31 s, and 6.18 s (1.34424%) below the 1203 adopted result of 459.74 s. Historical 1203 used huge pages and had no later round-17 shortcut. The STAR reference changed by only about −0.324%; withdrawing that later shortcut cannot explain the earlier cross-version question. Both huge/interleave settings changed together in non-contemporaneous single runs, so the difference cannot be attributed solely to THP or claimed as stable improvement. The 3×/4× target remains unmet.

Quality uses the existing final all fixed-1M evidence (zero vs V3, exact317 vs STAR); this huge1/off combination did not receive another correctness run. See [the adopted-item audit](/home/yuxuan/RNAaligner/profiles/algorithm_only_20261207/all-adopted-full-20261207/ADOPTED_OPTIMIZATIONS_AUDIT.md) and [current result](/home/yuxuan/RNAaligner/profiles/algorithm_only_20261207/all-adopted-full-20261207/RESULT.json). The previous 507.31 s evidence remains unchanged.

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

The previous fixed-sample difference counts 565/570 belong to the withdrawn shortcuts. The historical 570 = 317 + 248 + 5 is a provenance decomposition, not mutually exclusive current causes (20 of the original 317 also changed in round 17). A difference rate against STAR is implementation disagreement, not a truth-validated error rate. The final new binaries were checked once each and reproduced the exact original 317 set; 565/570 are no longer their results. The earlier 404.34 s/2.449× round-21 result likewise remains historical, with a different measurement context.

[Current safety review and preparation evidence](/home/yuxuan/RNAaligner/profiles/algorithm_only_20261207/best-score-preservation/MASTER_XHIGH_REVIEW.md) are kept outside the product source tree. The final version-specific results are now recorded in the report linked above.

## Archive cleanup

The authorized cleanup removed 34 generated large archive files (1,781,689,790,564 bytes), including full and sample SAMs and the generated sample FASTQ. Original reads/reference/indexes, source/Git recovery backups, frozen final executables and all small logs/differences remain. Raw deleted SAM comparisons cannot be immediately recomputed from the retained small reports. See [the exact deletion record](/home/yuxuan/RNAaligner/profiles/algorithm_only_20261207/final-validation/closeout/DELETION_RESULT.json). No product source changed after final validation.

The subsequently authorized all full SAM (221,494,923,290 bytes) was also removed after exact metadata verification; its small results remain in [the all deletion record](/home/yuxuan/RNAaligner/profiles/algorithm_only_20261207/all-full-20261207/DELETION_RESULT.json). No output scan or correctness rerun was performed for cleanup.

The corrected adopted-configuration full SAM (221,494,923,306 bytes) was removed after exact metadata verification; [the deletion record](/home/yuxuan/RNAaligner/profiles/algorithm_only_20261207/all-adopted-full-20261207/DELETION_RESULT.json) and all small evidence remain. Original data/indexes and source/ELF were retained. No SAM scan or additional validation was run during closeout.
