# File responsibilities

320 maintained files. Generated build products, Git metadata and Python caches are excluded.

[Branch behavior / 分支说明](README.md)

## Project files

| File | Responsibility |
| --- | --- |
| [CMakeLists.txt](CMakeLists.txt) | Production library dependencies and command target; includes separate test/tool target definitions. |
| [FILES.md](FILES.md) | Complete English file responsibility inventory. |
| [FILES.zh-CN.md](FILES.zh-CN.md) | Complete Chinese file responsibility inventory. |
| [README.md](README.md) | Current branch scope, safe certificate, supported modes and historical measurement limits. |

## annotation

| File | Responsibility |
| --- | --- |
| [annotation/config.hpp](annotation/config.hpp) | GTF and SJDB annotation settings (declarations and types). |
| [annotation/gtf_loader.cpp](annotation/gtf_loader.cpp) | Parses GTF attributes and exon rows, preserves encounter IDs, and derives ordered junction proposals. |
| [annotation/gtf_loader.hpp](annotation/gtf_loader.hpp) | Declares the GTF catalog loader and exon-to-junction derivation adapter. |
| [annotation/junction_database.cpp](annotation/junction_database.cpp) | Computes splice motifs/repeat shifts, resolves proposal priorities, deduplicates and assigns SJDB entries. |
| [annotation/junction_database.hpp](annotation/junction_database.hpp) | Declares junction normalization/preparation; retains the unimplemented synthetic-sequence compatibility adapter declaration. |
| [annotation/model.hpp](annotation/model.hpp) | Gene, transcript, exon, and splice annotation values (declarations and types). |
| [annotation/service.hpp](annotation/service.hpp) | Annotation loading, annotation table writing and junction preparation contracts only. |
| [annotation/table_writer.cpp](annotation/table_writer.cpp) | Writes annotation tables and sjdbInfo/sjdbList files with legacy coordinate and ordering rules. |
| [annotation/table_writer.hpp](annotation/table_writer.hpp) | Declares STAR-compatible gene/transcript/exon/GTF-junction and prepared SJDB table writers. |

## cli

| File | Responsibility |
| --- | --- |
| [cli/align_paired.cpp](cli/align_paired.cpp) | Paired-end CLI parsing, runtime-only profiling and result reporting. |
| [cli/align_paired.hpp](cli/align_paired.hpp) | Paired-end command-line entry (declarations and types). |
| [cli/align_reads.cpp](cli/align_reads.cpp) | Parse STAR-style alignment arguments and output prefixes; dispatch SE/PE. |
| [cli/align_reads.hpp](cli/align_reads.hpp) | Declare the STAR-style alignment entry point. |
| [cli/align_single.cpp](cli/align_single.cpp) | Single-end CLI parsing, stage/runtime-only profiling options and result reporting. |
| [cli/align_single.hpp](cli/align_single.hpp) | Single-end command-line entry (declarations and types). |
| [cli/genome_generate.cpp](cli/genome_generate.cpp) | GenomeGenerate and non-destructive index upgrade commands, verification and consistent build manifests. |
| [cli/genome_generate.hpp](cli/genome_generate.hpp) | GenomeGenerate command-line entry (declarations and types). |
| [cli/main.cpp](cli/main.cpp) | Top-level command dispatch and help (implementation). |

## common

| File | Responsibility |
| --- | --- |
| [common/backend_options.hpp](common/backend_options.hpp) | Versioned backend option schema and resolved values shared by reference/index adapters. |
| [common/binary.hpp](common/binary.hpp) | Binary serialization helpers (declarations and types). |
| [common/compatibility_limits.hpp](common/compatibility_limits.hpp) | STAR compatibility and capacity limits (declarations and types). |
| [common/file_identity.cpp](common/file_identity.cpp) | File hashing and identity checks (implementation). |
| [common/file_identity.hpp](common/file_identity.hpp) | File hashing and identity checks (declarations and types). |
| [common/owned_page_range.hpp](common/owned_page_range.hpp) | owned page range: module declarations and data contracts. |
| [common/sha256.cpp](common/sha256.cpp) | SHA-256 digest calculation (implementation). |
| [common/sha256.hpp](common/sha256.hpp) | SHA-256 digest calculation (declarations and types). |
| [common/stage.hpp](common/stage.hpp) | Algorithm-stage termination markers and diagnostics, independent of any concrete stage. |
| [common/types.hpp](common/types.hpp) | Coordinates, identifiers, result, and error types (declarations and types). |
| [common/unavailable.hpp](common/unavailable.hpp) | Explicit unavailable-operation errors (declarations and types). |
| [common/workspace.hpp](common/workspace.hpp) | Kernel/workspace identity, lifetime and memory-budget contracts without reference or runtime dependencies. |

## index

| File | Responsibility |
| --- | --- |
| [index/backend.hpp](index/backend.hpp) | Format-independent search index identity, capabilities, leases and build/load/update backend contracts. |
| [index/extension.cpp](index/extension.cpp) | Optional index-extension binding and identity checks (implementation). |
| [index/extension.hpp](index/extension.hpp) | Optional index-extension binding and identity checks (declarations and types). |
| [index/krinon_extension.cpp](index/krinon_extension.cpp) | Build and persist the independent Krinon search extension. |
| [index/krinon_extension.hpp](index/krinon_extension.hpp) | Packed prefix, sampled tail and LCP extension contracts. |
| [index/krinon_fmd_extension.cpp](index/krinon_fmd_extension.cpp) | krinon fmd extension: module implementation. |
| [index/krinon_fmd_extension.hpp](index/krinon_fmd_extension.hpp) | krinon fmd extension: module declarations and data contracts. |
| [index/krinon_fmd_jump_keys.cpp](index/krinon_fmd_jump_keys.cpp) | krinon fmd jump keys: module implementation. |
| [index/krinon_fmd_jump_keys.hpp](index/krinon_fmd_jump_keys.hpp) | krinon fmd jump keys: module declarations and data contracts. |
| [index/krinon_tail_extension.cpp](index/krinon_tail_extension.cpp) | krinon tail extension: module implementation. |
| [index/krinon_tail_extension.hpp](index/krinon_tail_extension.hpp) | krinon tail extension: module declarations and data contracts. |
| [index/mapped_index_file.hpp](index/mapped_index_file.hpp) | Shared ownership of preloaded read-only index mappings; used by core SA and Krinon extension tables. |
| [index/native_index.hpp](index/native_index.hpp) | Reserved STAR native SA/prefix/synthetic-layout contracts; product indexing uses SuffixArrayIndex. |
| [index/packed_suffix_array.cpp](index/packed_suffix_array.cpp) | Packed construction, mapped views with readable tails, shared ownership, and direct STAR-style packed entry access. |
| [index/packed_suffix_array.hpp](index/packed_suffix_array.hpp) | LSB-first packed SA/SAi access, a sequential 33-bit reader and interval-start prefetch; owning or read-only mapped storage. |
| [index/physical_sequence.cpp](index/physical_sequence.cpp) | Physical reference sequence for suffix sorting (implementation). |
| [index/physical_sequence.hpp](index/physical_sequence.hpp) | Physical reference sequence for suffix sorting (declarations and types). |
| [index/sais.cpp](index/sais.cpp) | SA-IS suffix-array construction (implementation). |
| [index/sais.hpp](index/sais.hpp) | SA-IS suffix-array construction (declarations and types). |
| [index/star_prefix.cpp](index/star_prefix.cpp) | STAR multilevel packed SAi construction, direct loading and legacy range diagnostics. |
| [index/star_rank.cpp](index/star_rank.cpp) | STAR-equivalent suffix-rank normalization (implementation). |
| [index/star_rank.hpp](index/star_rank.hpp) | STAR-equivalent suffix-rank normalization (declarations and types). |
| [index/suffix_array.hpp](index/suffix_array.hpp) | Replaceable suffix-array builder interface (declarations and types). |
| [index/suffix_array_index.cpp](index/suffix_array_index.cpp) | Build/load/save v4 indexes, translate v2/v3, preload and retain mapped files; no payload SHA or per-entry SA/SAi validation on load. |
| [index/suffix_array_index.hpp](index/suffix_array_index.hpp) | SA index/backend and multilevel packed STAR prefix interface; legacy range materialization is diagnostic only. |
| [index/suffix_text.hpp](index/suffix_text.hpp) | Borrowed physical suffix traversal over the shared reference. |
| [index/wide_suffix_array.cpp](index/wide_suffix_array.cpp) | Internal 64-bit SA-IS construction and STAR rank helpers, preserving the existing public interfaces. |
| [index/wide_suffix_array.hpp](index/wide_suffix_array.hpp) | Internal 64-bit SA-IS construction and STAR rank helpers, preserving the existing public interfaces. |

## output

| File | Responsibility |
| --- | --- |
| [output/file_sink.cpp](output/file_sink.cpp) | Concurrent SAM range reservation and pwrite; final SJ/statistics output. |
| [output/sink.hpp](output/sink.hpp) | Output sink contract with an optional concurrentWrites capability. |

## pipeline

| File | Responsibility |
| --- | --- |
| [pipeline/effects.hpp](pipeline/effects.hpp) | Per-fragment output, junction, and statistics effects (declarations and types). |
| [pipeline/paired_end/mapping_composition.cpp](pipeline/paired_end/mapping_composition.cpp) | Composition of the paired-read candidate mapper (implementation). |
| [pipeline/paired_end/mapping_interface.hpp](pipeline/paired_end/mapping_interface.hpp) | Paired candidate mapper contract and composition parameters; consumes the stitching-owned kernel interface. |
| [pipeline/paired_end/overlap.hpp](pipeline/paired_end/overlap.hpp) | Optional PE merge/remap/refine contract using only the single candidate mapper; no concrete refiner is installed. |
| [pipeline/paired_end/overlap_config.hpp](pipeline/paired_end/overlap_config.hpp) | Paired-read overlap settings (declarations and types). |
| [pipeline/paired_end/overlap_state.hpp](pipeline/paired_end/overlap_state.hpp) | Overlap-refinement state values (declarations and types). |
| [pipeline/paired_end/pipeline.cpp](pipeline/paired_end/pipeline.cpp) | Paired-read mapping, selection, and projection pipeline (implementation). |
| [pipeline/paired_end/pipeline.hpp](pipeline/paired_end/pipeline.hpp) | Paired-read mapping, selection, and projection pipeline (declarations and types). |
| [pipeline/paired_end/result.hpp](pipeline/paired_end/result.hpp) | Paired-read computation and trace values (declarations and types). |
| [pipeline/single_end/anchor_pair.cpp](pipeline/single_end/anchor_pair.cpp) | Complete find/build followed by a strict real-window score certificate and original-order fallback. |
| [pipeline/single_end/anchor_pair.hpp](pipeline/single_end/anchor_pair.hpp) | Safe candidate mapper factory and binding eligibility declaration. |
| [pipeline/single_end/candidate_reuse.cpp](pipeline/single_end/candidate_reuse.cpp) | Exact-key, bounded, synchronized candidate cache under explicit supported binding. |
| [pipeline/single_end/candidate_reuse.hpp](pipeline/single_end/candidate_reuse.hpp) | candidate reuse: module declarations and data contracts. |
| [pipeline/single_end/candidate_reuse_codec.cpp](pipeline/single_end/candidate_reuse_codec.cpp) | candidate reuse codec: module implementation. |
| [pipeline/single_end/interleaved_mapper.hpp](pipeline/single_end/interleaved_mapper.hpp) | Optional internal lane start/finish capability without changing public stage interfaces. |
| [pipeline/single_end/interleaved_pipeline.cpp](pipeline/single_end/interleaved_pipeline.cpp) | Four active reads and sixteen ordered ready slots; shared finishing, cancellation, earliest failure and controlled-storage guards. |
| [pipeline/single_end/interleaved_pipeline.hpp](pipeline/single_end/interleaved_pipeline.hpp) | interleaved pipeline: module declarations and data contracts. |
| [pipeline/single_end/mapping_composition.cpp](pipeline/single_end/mapping_composition.cpp) | Composition of the single-read candidate mapper (implementation). |
| [pipeline/single_end/mapping_interface.hpp](pipeline/single_end/mapping_interface.hpp) | Single candidate mapper contract and composition parameters; consumes the stitching-owned kernel interface. |
| [pipeline/single_end/pipeline.cpp](pipeline/single_end/pipeline.cpp) | Single-read mapping, selection, and projection pipeline (implementation). |
| [pipeline/single_end/pipeline.hpp](pipeline/single_end/pipeline.hpp) | Single-read mapping, selection, and projection pipeline (declarations and types). |
| [pipeline/single_end/resolved_codec.cpp](pipeline/single_end/resolved_codec.cpp) | resolved codec: module implementation. |
| [pipeline/single_end/resolved_codec.hpp](pipeline/single_end/resolved_codec.hpp) | resolved codec: module declarations and data contracts. |
| [pipeline/single_end/resolved_reuse.cpp](pipeline/single_end/resolved_reuse.cpp) | Retained bounded cache implementation and real admission clock; normal binder always returns the complete pipeline. |
| [pipeline/single_end/resolved_reuse.hpp](pipeline/single_end/resolved_reuse.hpp) | resolved reuse: module declarations and data contracts. |
| [pipeline/single_end/resolved_table.cpp](pipeline/single_end/resolved_table.cpp) | resolved table: module implementation. |
| [pipeline/single_end/resolved_table.hpp](pipeline/single_end/resolved_table.hpp) | resolved table: module declarations and data contracts. |
| [pipeline/single_end/result.hpp](pipeline/single_end/result.hpp) | Single-read computation and trace values (declarations and types). |

## profiling

| File | Responsibility |
| --- | --- |
| [profiling/stage_progress.cpp](profiling/stage_progress.cpp) | Opt-in periodic stage timing reports (implementation). |
| [profiling/stage_progress.hpp](profiling/stage_progress.hpp) | Opt-in periodic stage timing reports (declarations and types). |

## reads

| File | Responsibility |
| --- | --- |
| [reads/dispatch.cpp](reads/dispatch.cpp) | Raw batch conversion into SE or PE typed batches (implementation). |
| [reads/fastq.cpp](reads/fastq.cpp) | NuSTAR-style bounded pread blocks, newline framing, concurrent batch claims and safe buffer recycling. |
| [reads/fastq_prepare.cpp](reads/fastq_prepare.cpp) | Preserves read names, base encodings, reverse complements, PE spacer geometry and mismatch budgets. |
| [reads/fastq_prepare.hpp](reads/fastq_prepare.hpp) | Default single/paired FASTQ preparation entry points, separate from configurable preparer contracts. |
| [reads/input_config.hpp](reads/input_config.hpp) | Input layout, file groups, and read limits (declarations and types). |
| [reads/model.hpp](reads/model.hpp) | Raw and prepared mapping read models (declarations and types). |
| [reads/prepare.hpp](reads/prepare.hpp) | Abstract configurable SE/PE batch preparation contracts; the product currently uses fastq_prepare.cpp. |
| [reads/prepare_config.hpp](reads/prepare_config.hpp) | Read preparation settings (declarations and types). |
| [reads/raw.hpp](reads/raw.hpp) | Raw FASTQ batches and replaceable reader interface (declarations and types). |

## reference

| File | Responsibility |
| --- | --- |
| [reference/genome.cpp](reference/genome.cpp) | Reference sequence loading, persistence and reference identity implementation. |
| [reference/genome.hpp](reference/genome.hpp) | Reference storage ownership and read-only genome interface. |
| [reference/synthetic_junction.cpp](reference/synthetic_junction.cpp) | Builds synthetic junction sequence and padding while preserving the persisted reference layout. |
| [reference/synthetic_junction.hpp](reference/synthetic_junction.hpp) | Declares construction of synthetic donor/acceptor reference bytes from prepared junction entries. |
| [reference/view.hpp](reference/view.hpp) | Reference views, metadata, and leases (declarations and types). |

## runtime

| File | Responsibility |
| --- | --- |
| [runtime/alignment_scheduler.cpp](runtime/alignment_scheduler.cpp) | Dynamic worker scheduling, immediate batch output, ordered SJ reduction and cancellation. |
| [runtime/alignment_scheduler.hpp](runtime/alignment_scheduler.hpp) | Parallel alignment entry and worker-local statistics/junction reductions. |
| [runtime/backend_names.hpp](runtime/backend_names.hpp) | Backend identifiers for run planning (declarations and types). |
| [runtime/commit.hpp](runtime/commit.hpp) | Reserved worker commit/deduplication contract; the implemented product commit path is alignment_scheduler.cpp. |
| [runtime/defaults.cpp](runtime/defaults.cpp) | Centralizes shared stitching, scoring, seed, selection, filtering and SAM defaults plus layout-specific overrides. |
| [runtime/defaults.hpp](runtime/defaults.hpp) | Declares the default STAR compatibility parameter profile used by product runs. |
| [runtime/execution_config.hpp](runtime/execution_config.hpp) | Runtime execution settings (declarations and types). |
| [runtime/mapping_backends.cpp](runtime/mapping_backends.cpp) | Bind selected seed/window implementations; bind independent single-end/paired-end stitching. |
| [runtime/mapping_backends.hpp](runtime/mapping_backends.hpp) | Per-stage mapping backend options and assembly. |
| [runtime/paired_alignment.cpp](runtime/paired_alignment.cpp) | Product PE component composition and parallel execution using paired preparation and a joint mapper. |
| [runtime/paired_alignment.hpp](runtime/paired_alignment.hpp) | Paired FASTQ-to-SAM run options, report and entry function. |
| [runtime/paired_plan.hpp](runtime/paired_plan.hpp) | Paired-read run plan (declarations and types). |
| [runtime/paired_runner.cpp](runtime/paired_runner.cpp) | Reserved generic paired-end runner stub that returns unavailable; the product uses paired_alignment.cpp. |
| [runtime/paired_runner.hpp](runtime/paired_runner.hpp) | Reserved generic paired-end runner contract. |
| [runtime/plan.hpp](runtime/plan.hpp) | Runtime stage plan value types (declarations and types). |
| [runtime/planner.cpp](runtime/planner.cpp) | Generic single-pass planning stub; prepare currently returns unavailable. |
| [runtime/planner.hpp](runtime/planner.hpp) | Generic single-pass planning contract. |
| [runtime/reference_service.cpp](runtime/reference_service.cpp) | Coordinates reference construction/loading, GTF/SJDB preparation, annotation tables and publishing a new reference generation. |
| [runtime/reference_service.hpp](runtime/reference_service.hpp) | Reference build/load/annotation requests and orchestration service, combining reference and annotation modules. |
| [runtime/report.hpp](runtime/report.hpp) | Run report value types (declarations and types). |
| [runtime/resources.hpp](runtime/resources.hpp) | Owns shared reference/index/seed-plan/configuration lifetimes without importing full layout configuration. |
| [runtime/run_config.hpp](runtime/run_config.hpp) | Resolved run options and provenance (declarations and types). |
| [runtime/single_alignment.cpp](runtime/single_alignment.cpp) | Single-end product composition and profiling; stage and normal paths share chunk semantics and precise mapping wall timers. |
| [runtime/single_alignment.hpp](runtime/single_alignment.hpp) | Single FASTQ-to-SAM run options, report and entry function. |
| [runtime/single_plan.hpp](runtime/single_plan.hpp) | Single-read run plan (declarations and types). |
| [runtime/single_runner.cpp](runtime/single_runner.cpp) | Reserved generic single-end runner stub that returns unavailable; the product uses single_alignment.cpp. |
| [runtime/single_runner.hpp](runtime/single_runner.hpp) | Reserved generic single-end runner contract. |

## sam

| File | Responsibility |
| --- | --- |
| [sam/config.hpp](sam/config.hpp) | SAM output settings (declarations and types). |
| [sam/encode.cpp](sam/encode.cpp) | Serializes SAM headers, records, ordered auxiliary fields and unmapped FASTX payloads. |
| [sam/encode.hpp](sam/encode.hpp) | Encoded fragment value type and SAM header/record encoding API without file-writing ownership. |
| [sam/model.hpp](sam/model.hpp) | Projected SAM output value types (declarations and types). |
| [sam/paired_projector.hpp](sam/paired_projector.hpp) | Paired-read SAM projector interface (declarations and types). |
| [sam/single_projector.hpp](sam/single_projector.hpp) | Single-read SAM projector interface (declarations and types). |
| [sam/star_paired.cpp](sam/star_paired.cpp) | STAR-compatible paired-read SAM projection (implementation). |
| [sam/star_paired.hpp](sam/star_paired.hpp) | STAR-compatible paired-read SAM projection (declarations and types). |
| [sam/star_single.cpp](sam/star_single.cpp) | STAR-compatible single-read SAM projection (implementation). |
| [sam/star_single.hpp](sam/star_single.hpp) | STAR-compatible single-read SAM projection (declarations and types). |

## seed_search

| File | Responsibility |
| --- | --- |
| [seed_search/base_compare.hpp](seed_search/base_compare.hpp) | Bounded machine-word comparison for the STAR singleton-extension branch; preserves first mismatch and reverse-genome N ordering. |
| [seed_search/config.hpp](seed_search/config.hpp) | Seed search parameters (declarations and types). |
| [seed_search/delivery.hpp](seed_search/delivery.hpp) | Seed/hit contracts, source leases with lazy sharing, source-scoped handles, owned cursors, and synchronous borrowed hit/block/anchor visitors. |
| [seed_search/interface.hpp](seed_search/interface.hpp) | Seed finder and occurrence-source interfaces (declarations and types). |
| [seed_search/interleaved_delivery.hpp](seed_search/interleaved_delivery.hpp) | interleaved delivery: module declarations and data contracts. |
| [seed_search/interleaved_lookup.cpp](seed_search/interleaved_lookup.cpp) | interleaved lookup: module implementation. |
| [seed_search/interleaved_search.cpp](seed_search/interleaved_search.cpp) | Complete natural seed-query coroutine with fixed frame; no approximate candidate early return. |
| [seed_search/interleaved_search.hpp](seed_search/interleaved_search.hpp) | interleaved search: module declarations and data contracts. |
| [seed_search/junction_projection.hpp](seed_search/junction_projection.hpp) | Reserved STAR synthetic-hit split declaration; shared product hit projection is implemented in sa_delivery.cpp. |
| [seed_search/krinon_fmd_forward.cpp](seed_search/krinon_fmd_forward.cpp) | krinon fmd forward: module implementation. |
| [seed_search/krinon_fmd_forward.hpp](seed_search/krinon_fmd_forward.hpp) | krinon fmd forward: module declarations and data contracts. |
| [seed_search/krinon_fmd_forward_kernel.inc](seed_search/krinon_fmd_forward_kernel.inc) | krinon fmd forward kernel: module configuration or documentation. |
| [seed_search/krinon_fmd_hybrid.cpp](seed_search/krinon_fmd_hybrid.cpp) | krinon fmd hybrid: module implementation. |
| [seed_search/krinon_fmd_hybrid.hpp](seed_search/krinon_fmd_hybrid.hpp) | krinon fmd hybrid: module declarations and data contracts. |
| [seed_search/krinon_fmd_hybrid_kernel.inc](seed_search/krinon_fmd_hybrid_kernel.inc) | krinon fmd hybrid kernel: module configuration or documentation. |
| [seed_search/krinon_fmd_jump.cpp](seed_search/krinon_fmd_jump.cpp) | krinon fmd jump: module implementation. |
| [seed_search/krinon_fmd_jump.hpp](seed_search/krinon_fmd_jump.hpp) | krinon fmd jump: module declarations and data contracts. |
| [seed_search/krinon_fmd_jump_kernel.inc](seed_search/krinon_fmd_jump_kernel.inc) | krinon fmd jump kernel: module configuration or documentation. |
| [seed_search/krinon_fmd_sa.cpp](seed_search/krinon_fmd_sa.cpp) | krinon fmd sa: module implementation. |
| [seed_search/krinon_fmd_sa.hpp](seed_search/krinon_fmd_sa.hpp) | krinon fmd sa: module declarations and data contracts. |
| [seed_search/krinon_fmd_search.cpp](seed_search/krinon_fmd_search.cpp) | krinon fmd search: module implementation. |
| [seed_search/krinon_fmd_search.hpp](seed_search/krinon_fmd_search.hpp) | krinon fmd search: module declarations and data contracts. |
| [seed_search/krinon_fmd_search_kernel.inc](seed_search/krinon_fmd_search_kernel.inc) | krinon fmd search kernel: module configuration or documentation. |
| [seed_search/krinon_packed_search.cpp](seed_search/krinon_packed_search.cpp) | krinon packed search: module implementation. |
| [seed_search/krinon_packed_search.hpp](seed_search/krinon_packed_search.hpp) | krinon packed search: module declarations and data contracts. |
| [seed_search/krinon_search.cpp](seed_search/krinon_search.cpp) | Sampled interval search, exact LCP boundaries and ordered seed scheduling. |
| [seed_search/krinon_search.hpp](seed_search/krinon_search.hpp) | Independent Krinon seed query and finder binding. |
| [seed_search/krinon_tail_search.cpp](seed_search/krinon_tail_search.cpp) | krinon tail search: module implementation. |
| [seed_search/krinon_tail_search.hpp](seed_search/krinon_tail_search.hpp) | krinon tail search: module declarations and data contracts. |
| [seed_search/native_capability.hpp](seed_search/native_capability.hpp) | Read-only native byte finder/reference capability checks; no search or approximation. |
| [seed_search/native_trace.hpp](seed_search/native_trace.hpp) | Optional STAR SA-rank seed trace values, separated from the index and logical hit interfaces. |
| [seed_search/packed_seed_text.cpp](seed_search/packed_seed_text.cpp) | packed seed text: module implementation. |
| [seed_search/packed_seed_text.hpp](seed_search/packed_seed_text.hpp) | packed seed text: module declarations and data contracts. |
| [seed_search/plan.hpp](seed_search/plan.hpp) | Seed-search binding plan (declarations and types). |
| [seed_search/sa_delivery.cpp](seed_search/sa_delivery.cpp) | Shared occurrence projection, exclusive source reuse and cursor snapshot lifetimes; sequential SA reads and next-native-piece prefetch. |
| [seed_search/sa_delivery.hpp](seed_search/sa_delivery.hpp) | Native suffix seed records and shared delivery interface. |
| [seed_search/sa_delivery_native.hpp](seed_search/sa_delivery_native.hpp) | sa delivery native: module declarations and data contracts. |
| [seed_search/star_search.cpp](seed_search/star_search.cpp) | Existing STAR-compatible multilevel SAi/MMP search and backward seed insertion; binds shared suffix delivery. |
| [seed_search/star_search.hpp](seed_search/star_search.hpp) | STAR-equivalent seed search (declarations and types). |

## selection

| File | Responsibility |
| --- | --- |
| [selection/config.hpp](selection/config.hpp) | Candidate selection and read filtering settings (declarations and types). |
| [selection/interface.hpp](selection/interface.hpp) | Shared alignment selection interface (declarations and types). |
| [selection/model.hpp](selection/model.hpp) | Selection/filter results and private RNG state; RNG snapshot/restore functions remain declarations. |
| [selection/star_select.cpp](selection/star_select.cpp) | Candidate ordering, multimapper choice, and filtering (implementation). |
| [selection/star_select.hpp](selection/star_select.hpp) | Candidate ordering, multimapper choice, and filtering (declarations and types). |

## splice_junction

| File | Responsibility |
| --- | --- |
| [splice_junction/config.hpp](splice_junction/config.hpp) | Splice-junction output settings (declarations and types). |
| [splice_junction/interface.hpp](splice_junction/interface.hpp) | Junction observations, accumulation, and reduction interfaces (declarations and types). |
| [splice_junction/star_junction.cpp](splice_junction/star_junction.cpp) | STAR-equivalent junction collection and output filtering (implementation). |
| [splice_junction/star_junction.hpp](splice_junction/star_junction.hpp) | STAR-equivalent junction collection and output filtering (declarations and types). |
| [splice_junction/table_writer.cpp](splice_junction/table_writer.cpp) | Converts accepted junctions to chromosome coordinates and encodes the final SJ table. |
| [splice_junction/table_writer.hpp](splice_junction/table_writer.hpp) | Declares encoding of final junction aggregates into the nine-column SJ.out.tab format. |

## statistics

| File | Responsibility |
| --- | --- |
| [statistics/interface.hpp](statistics/interface.hpp) | Statistics deltas, histograms, and final-log interface (declarations and types). |
| [statistics/star_statistics.cpp](statistics/star_statistics.cpp) | STAR-equivalent statistics reduction and final-log formatting (implementation). |

## stitching

| File | Responsibility |
| --- | --- |
| [stitching/blocks_overlap.cpp](stitching/blocks_overlap.cpp) | Overlap logic for adjacent alignment blocks (implementation). |
| [stitching/candidate.hpp](stitching/candidate.hpp) | Alignment candidate and transcript value types (declarations and types). |
| [stitching/config.hpp](stitching/config.hpp) | Stitching and gap settings (declarations and types). |
| [stitching/extend_alignment.cpp](stitching/extend_alignment.cpp) | STAR-compatible block extension (implementation). |
| [stitching/krinon_bound.cpp](stitching/krinon_bound.cpp) | Conservative window score bounds from relaxed terminal extensions, read spans and SJ rewards, before Krinon DP. |
| [stitching/krinon_compact.cpp](stitching/krinon_compact.cpp) | krinon compact: module implementation. |
| [stitching/krinon_compact.hpp](stitching/krinon_compact.hpp) | krinon compact: module declarations and data contracts. |
| [stitching/krinon_compact_direct.cpp](stitching/krinon_compact_direct.cpp) | krinon compact direct: module implementation. |
| [stitching/krinon_compact_direct.hpp](stitching/krinon_compact_direct.hpp) | krinon compact direct: module declarations and data contracts. |
| [stitching/krinon_compact_direct_transition.cpp](stitching/krinon_compact_direct_transition.cpp) | krinon compact direct transition: module implementation. |
| [stitching/krinon_compact_transition.cpp](stitching/krinon_compact_transition.cpp) | krinon compact transition: module implementation. |
| [stitching/krinon_demand_bound.cpp](stitching/krinon_demand_bound.cpp) | krinon demand bound: module implementation. |
| [stitching/krinon_demand_stitch.cpp](stitching/krinon_demand_stitch.cpp) | krinon demand stitch: module implementation. |
| [stitching/krinon_demand_stitch.hpp](stitching/krinon_demand_stitch.hpp) | krinon demand stitch: module declarations and data contracts. |
| [stitching/krinon_match_run.cpp](stitching/krinon_match_run.cpp) | krinon match run: module implementation. |
| [stitching/krinon_match_run.hpp](stitching/krinon_match_run.hpp) | krinon match run: module declarations and data contracts. |
| [stitching/krinon_splice_scan.cpp](stitching/krinon_splice_scan.cpp) | krinon splice scan: module implementation. |
| [stitching/krinon_splice_scan.hpp](stitching/krinon_splice_scan.hpp) | krinon splice scan: module declarations and data contracts. |
| [stitching/krinon_state.hpp](stitching/krinon_state.hpp) | Private seed-port graph, complete path labels, shared histories and successful-transition caches. |
| [stitching/krinon_stitch.cpp](stitching/krinon_stitch.cpp) | Exact multi-label DAG search, final path checks and score-aware candidate retention. |
| [stitching/krinon_stitch.hpp](stitching/krinon_stitch.hpp) | Independent single-end and paired-end DP factories. |
| [stitching/krinon_transition.cpp](stitching/krinon_transition.cpp) | Context-checked transitions, successful graph edges, junction scoring and end extensions. |
| [stitching/paired_interface.hpp](stitching/paired_interface.hpp) | Joint paired-read stitching kernel contract, independent of pipeline composition. |
| [stitching/paired_stitch.cpp](stitching/paired_stitch.cpp) | Adapts paired-read windows and mate constraints to the shared stitch kernel. |
| [stitching/paired_stitch.hpp](stitching/paired_stitch.hpp) | Factory for the paired-read STAR stitching adapter. |
| [stitching/score.hpp](stitching/score.hpp) | Alignment score parameters (declarations and types). |
| [stitching/single_interface.hpp](stitching/single_interface.hpp) | Single-read stitching kernel contract, independent of pipeline composition. |
| [stitching/single_stitch.cpp](stitching/single_stitch.cpp) | Adapts single-read windows/configuration to the shared stitch kernel and converts transcripts to candidates. |
| [stitching/single_stitch.hpp](stitching/single_stitch.hpp) | Factory for the single-read STAR stitching adapter. |
| [stitching/stitch_detail.hpp](stitching/stitch_detail.hpp) | Private recursive stitching state and constants (declarations and types). |
| [stitching/stitch_segments.cpp](stitching/stitch_segments.cpp) | Connects two seed/alignment segments with gap, splice and mismatch scoring; not a paired-run entry point. |
| [stitching/stitch_window.cpp](stitching/stitch_window.cpp) | Recursive stitching within a window (implementation). |

## tests

| File | Responsibility |
| --- | --- |
| [tests/CMakeLists.txt](tests/CMakeLists.txt) | Core tests and optional STAR differential registrations, included from the project root. |
| [tests/architecture/check_architecture.py](tests/architecture/check_architecture.py) | Checks relative includes, module dependencies, standalone headers and SE/PE/window boundaries. |
| [tests/common/sha256_correctness.cpp](tests/common/sha256_correctness.cpp) | SHA-256 known-answer and streaming tests for accelerated and portable backends. |
| [tests/fixtures/seed_edge_reads.fastq](tests/fixtures/seed_edge_reads.fastq) | FASTQ reads covering seed-search edge cases. |
| [tests/fixtures/star_rank_probe.fa](tests/fixtures/star_rank_probe.fa) | Small FASTA and GTF fixture for rank tests. |
| [tests/fixtures/star_rank_probe.gtf](tests/fixtures/star_rank_probe.gtf) | Small FASTA and GTF fixture for rank tests. |
| [tests/fixtures/unmapped_read.fastq](tests/fixtures/unmapped_read.fastq) | FASTQ fixture expected to remain unmapped. |
| [tests/index/genome_generate_smoke.cpp](tests/index/genome_generate_smoke.cpp) | Check reference and index generation and reload. |
| [tests/index/packed_suffix_array.cpp](tests/index/packed_suffix_array.cpp) | Packed bit-pattern, overwrite, mapped ownership and sequential-reader tests across starts, short tails and nonzero guards. |
| [tests/index/sais_correctness.cpp](tests/index/sais_correctness.cpp) | Check SA-IS output against a reference sorter. |
| [tests/index/star_rank.cpp](tests/index/star_rank.cpp) | Independent terminated-string oracle for long repeats and finite-length rank ties. |
| [tests/integration/check_stage_timing_equivalence.py](tests/integration/check_stage_timing_equivalence.py) | Check that timing does not alter alignment output. |
| [tests/integration/compare_genome_generate.py](tests/integration/compare_genome_generate.py) | Compare genome bytes and generated annotation tables. |
| [tests/integration/compare_index.cpp](tests/integration/compare_index.cpp) | Compare STAR and Krinon SA ranks and prefix intervals. |
| [tests/integration/compare_paired_stitch.py](tests/integration/compare_paired_stitch.py) | Compare paired stitching traces. |
| [tests/integration/compare_sam.py](tests/integration/compare_sam.py) | Compare full SAM records and selected headers. |
| [tests/integration/run_genome_generate_diff.py](tests/integration/run_genome_generate_diff.py) | Build both indexes and perform full differential comparison. |
| [tests/integration/run_pe_window_diff.py](tests/integration/run_pe_window_diff.py) | Compare paired seed-window-stitch chain with STAR. |
| [tests/integration/run_seed_diff.py](tests/integration/run_seed_diff.py) | Compare STAR and Krinon seed search traces. |
| [tests/integration/run_seed_edge_diff.py](tests/integration/run_seed_edge_diff.py) | Run seed comparison on short and unusual reads. |
| [tests/integration/run_stitch_diff.py](tests/integration/run_stitch_diff.py) | Compare single-end stitching on STAR runtime windows. |
| [tests/integration/run_stitch_edge_diff.py](tests/integration/run_stitch_edge_diff.py) | Run stitching comparison on annotated edge cases. |
| [tests/integration/run_window_chain_diff.py](tests/integration/run_window_chain_diff.py) | Compare seed-window-stitch stages. |
| [tests/integration/star_cli.py](tests/integration/star_cli.py) | Build a real index and check SE/PE arguments, defaults, output prefixes and legacy equivalence; optional STAR comparison. |
| [tests/integration/test_fragment_comparison.py](tests/integration/test_fragment_comparison.py) | Fragment comparison, duplicate multiplicity and FASTQ identity regression tests. |
| [tests/integration/test_primary_comparison.py](tests/integration/test_primary_comparison.py) | Primary comparison field contract tests. |
| [tests/integration/test_sam_multiset.py](tests/integration/test_sam_multiset.py) | Exact unordered comparison regression: headers, duplicate multiplicity, changed tags, malformed rows and cleanup. |
| [tests/integration/test_stitch_explanations.py](tests/integration/test_stitch_explanations.py) | Candidate-retention explanations and exact ablation-replay checks. |
| [tests/output/concurrent_sink.cpp](tests/output/concurrent_sink.cpp) | Parallel file-range writes, fragment adjacency and output failures. |
| [tests/pipeline/pe_link_smoke.cpp](tests/pipeline/pe_link_smoke.cpp) | Check independent paired-end library linkage. |
| [tests/pipeline/se_link_smoke.cpp](tests/pipeline/se_link_smoke.cpp) | Check independent single-end library linkage. |
| [tests/profiling/stage_progress_smoke.cpp](tests/profiling/stage_progress_smoke.cpp) | Check stage timing output intervals and final row. |
| [tests/reads/fastq_io_smoke.cpp](tests/reads/fastq_io_smoke.cpp) | Check reader backends, EOF, and mate synchronization. |
| [tests/reads/input_dispatch_smoke.cpp](tests/reads/input_dispatch_smoke.cpp) | Check typed input batch dispatch. |
| [tests/reads/io_faults.cpp](tests/reads/io_faults.cpp) | Injected syscall interruptions, short reads/writes, unexpected EOF, EIO and ENOSPC. |
| [tests/reads/mapping_input_smoke.cpp](tests/reads/mapping_input_smoke.cpp) | Check prepared SE/PE wrapping and preserved inherited budgets. |
| [tests/reads/parallel_fastq.cpp](tests/reads/parallel_fastq.cpp) | Concurrent FASTQ ownership, buffer recycling, limits, groups and malformed records. |
| [tests/runtime/alignment_scheduler.cpp](tests/runtime/alignment_scheduler.cpp) | Concurrent/serial adapter tests, bounded in-flight batches, failures and waking cancelled readers. |
| [tests/sam/single_projection.cpp](tests/sam/single_projection.cpp) | Check owned FASTQ strings, optional splice tags, tag order, and reverse/NoQS/FASTA SAM output. |
| [tests/seed_search/base_compare.cpp](tests/seed_search/base_compare.cpp) | Compare all four directions against STAR-style scalar loops, including every mismatch position, base codes and guarded boundaries. |
| [tests/seed_search/equivalence.hpp](tests/seed_search/equivalence.hpp) | equivalence: module declarations and data contracts. |
| [tests/seed_search/krinon_backends.cpp](tests/seed_search/krinon_backends.cpp) | Exhaustive and randomized seed/window differential tests. |
| [tests/seed_search/seed_binding_smoke.cpp](tests/seed_search/seed_binding_smoke.cpp) | Check seed finder, cursor, and workspace binding. |
| [tests/stitching/krinon_dp.cpp](tests/stitching/krinon_dp.cpp) | Exhaustive graph comparisons, context-dependent merges, mate retention and workspace isolation tests. |
| [tests/stitching/se_workspace.cpp](tests/stitching/se_workspace.cpp) | Checks zero SE internal heap allocations across reused windows and explicit capacity failures. |
| [tests/stitching/transition_oracle.hpp](tests/stitching/transition_oracle.hpp) | Independent STAR transfer and ungapped-scoring oracle; graph topology and score-ledger checks. |
| [tests/support/snapshot.hpp](tests/support/snapshot.hpp) | Diagnostic snapshot/replay value contracts; snapshotSeeds/compareSnapshots remain unimplemented declarations. |
| [tests/window/workspace_reuse.cpp](tests/window/workspace_reuse.cpp) | Window workspace reuse regression: merges, flanks, strands, early stops, capacity and failures. |

## third_party

| File | Responsibility |
| --- | --- |
| [third_party/libsais/libsais.LICENSE](third_party/libsais/libsais.LICENSE) | Upstream libsais license; retained byte for byte. |
| [third_party/libsais/libsais.c](third_party/libsais/libsais.c) | Unmodified upstream libsais implementation or public C interface; 32-bit variant. |
| [third_party/libsais/libsais.h](third_party/libsais/libsais.h) | Unmodified upstream libsais implementation or public C interface; 32-bit variant. |
| [third_party/libsais/libsais64.c](third_party/libsais/libsais64.c) | Unmodified upstream libsais implementation or public C interface; 64-bit variant. |
| [third_party/libsais/libsais64.h](third_party/libsais/libsais64.h) | Unmodified upstream libsais implementation or public C interface; 64-bit variant. |
| [third_party/libsais/libsais_upstream.json](third_party/libsais/libsais_upstream.json) | Vendored libsais version, source URL and integrity hashes. |

## tools

| File | Responsibility |
| --- | --- |
| [tools/CMakeLists.txt](tools/CMakeLists.txt) | Builds index comparison and stage-trace executables, including when BUILD_TESTING is disabled. |
| [tools/benchmark/audit_io_migration.py](tools/benchmark/audit_io_migration.py) | Audit the complete measurement matrix, scaling gates, source identity and cleanup. |
| [tools/benchmark/benchmark_backend_matrix.py](tools/benchmark/benchmark_backend_matrix.py) | Backend, IO and thread differential matrix with timings and RSS. |
| [tools/benchmark/benchmark_genome_generate.py](tools/benchmark/benchmark_genome_generate.py) | STAR and Krinon index-generation benchmark. |
| [tools/benchmark/benchmark_human_backends.py](tools/benchmark/benchmark_human_backends.py) | Sequential alternating human benchmark rounds, medians, RSS and separate correctness reports. |
| [tools/benchmark/benchmark_io_migration.py](tools/benchmark/benchmark_io_migration.py) | Single-round human SE/PE scaling, exact disk-bounded output comparison and owned-artifact cleanup. |
| [tools/benchmark/benchmark_packed_sa.py](tools/benchmark/benchmark_packed_sa.py) | Raw versus packed SA seed-search benchmark. |
| [tools/benchmark/benchmark_se_sam.py](tools/benchmark/benchmark_se_sam.py) | Ordered SAM, SJ, statistics, and wall-time comparison. |
| [tools/benchmark/benchmark_stage_timing.py](tools/benchmark/benchmark_stage_timing.py) | Stage timer overhead benchmark. |
| [tools/benchmark/benchmark_stitch_stage_timing.py](tools/benchmark/benchmark_stitch_stage_timing.py) | Stitch replay timing overhead benchmark. |
| [tools/benchmark/compare_primary.py](tools/benchmark/compare_primary.py) | Streaming primary and multimap SAM comparison. |
| [tools/benchmark/compare_sam_fragments.cpp](tools/benchmark/compare_sam_fragments.cpp) | Exact all-field SAM multiset comparison by fragment; ordinal indexing and FASTQ identity/extraction. |
| [tools/benchmark/explain_stitch_diff.py](tools/benchmark/explain_stitch_diff.py) | Score/coverage witnesses and ungapped-ablation evidence for changed SAM fragments. |
| [tools/benchmark/extract_sam_body.cpp](tools/benchmark/extract_sam_body.cpp) | Streaming SAM header/body separation and record-count verification. |
| [tools/benchmark/report_io_migration.py](tools/benchmark/report_io_migration.py) | Generate the migration report from recorded measurements and comparisons. |
| [tools/benchmark/sam_compare_streams.py](tools/benchmark/sam_compare_streams.py) | GNU external-sort byte streams shared by exact SAM and primary comparison tools. |
| [tools/build_fmd_extension.cpp](tools/build_fmd_extension.cpp) | build fmd extension: module implementation. |
| [tools/build_search_extension.cpp](tools/build_search_extension.cpp) | Search extension build executable. |
| [tools/build_tail_extension.cpp](tools/build_tail_extension.cpp) | build tail extension: module implementation. |
| [tools/oracle/build_star_seed_oracle.py](tools/oracle/build_star_seed_oracle.py) | Build a temporary STAR seed-tracing oracle. |
| [tools/oracle/build_star_stitch_oracle.py](tools/oracle/build_star_stitch_oracle.py) | Build a temporary STAR stitching-tracing oracle. |
| [tools/trace/mapping_stage_profile.cpp](tools/trace/mapping_stage_profile.cpp) | Diagnostic SE/PE stage and initialization timing, per-workspace workload and slowest-fragment stitching records using the existing ordered scheduler. |
| [tools/trace/paired_stitch_trace.cpp](tools/trace/paired_stitch_trace.cpp) | Emit Krinon paired stitching trace. |
| [tools/trace/save_stitch_example.py](tools/trace/save_stitch_example.py) | Save a readable 1000-read STAR/Krinon example. |
| [tools/trace/se_sam_trace.cpp](tools/trace/se_sam_trace.cpp) | Emit Krinon single-end SAM trace. |
| [tools/trace/seed_trace.cpp](tools/trace/seed_trace.cpp) | Emit Krinon seed-search trace. |
| [tools/trace/stitch_trace.cpp](tools/trace/stitch_trace.cpp) | Emit Krinon single-end stitching trace. |
| [tools/trace/window_trace.cpp](tools/trace/window_trace.cpp) | Emit Krinon seed-window trace. |

## window

| File | Responsibility |
| --- | --- |
| [window/config.hpp](window/config.hpp) | Seed clustering and window settings (declarations and types). |
| [window/interface.hpp](window/interface.hpp) | Window builder interface and workspace contract (declarations and types). |
| [window/krinon_native_window.cpp](window/krinon_native_window.cpp) | krinon native window: module implementation. |
| [window/krinon_native_window.hpp](window/krinon_native_window.hpp) | krinon native window: module declarations and data contracts. |
| [window/krinon_window.cpp](window/krinon_window.cpp) | Independent ordered window construction and seed distribution. |
| [window/krinon_window.hpp](window/krinon_window.hpp) | Alternative window factory. |
| [window/model.hpp](window/model.hpp) | Seed-window and anchor value types; WindowJunction stores the STAR absent-junction sentinel. |
| [window/star_window.cpp](window/star_window.cpp) | STAR-ordered anchor windows, flank extension and block assignment; reuses capacity while preserving overlap and capacity decisions. |
| [window/star_window.hpp](window/star_window.hpp) | STAR-equivalent seed clustering and window building (declarations and types). |
