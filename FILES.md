# File responsibilities

[Build and test](README.md) · [Architecture guide in Chinese](../docs/ARCHITECTURE.zh-CN.md) · [Validation report in Chinese](../docs/VALIDATION.zh-CN.md)

The tables list files tracked by Git, grouped by directory.

## Project files

| File | Responsibility |
| --- | --- |
| [CMakeLists.txt](CMakeLists.txt) | Defaults to Release with the compiler's default CPU target and defines the libraries, command, tools and tests. |
| [FILES.md](FILES.md) | Complete English file responsibility inventory. |
| [FILES.zh-CN.md](FILES.zh-CN.md) | Complete Chinese file responsibility inventory. |
| [README.md](README.md) | Build and test commands, project navigation and historical performance measurements. |

## annotation

| File | Responsibility |
| --- | --- |
| [annotation/chain.cpp](annotation/chain.cpp) | GTF coordinate conversion through chain blocks. |
| [annotation/chain.hpp](annotation/chain.hpp) | `liftOverGtf` for GTF coordinate conversion through chain blocks. |
| [annotation/config.hpp](annotation/config.hpp) | GTF and SJDB annotation settings. |
| [annotation/gtf_loader.cpp](annotation/gtf_loader.cpp) | Parses GTF attributes and exon rows, preserves encounter IDs, and derives ordered junction proposals. |
| [annotation/gtf_loader.hpp](annotation/gtf_loader.hpp) | Declares the GTF catalog loader and exon-to-junction derivation adapter. |
| [annotation/junction_database.cpp](annotation/junction_database.cpp) | Computes splice motifs/repeat shifts, resolves proposal priorities, deduplicates and assigns SJDB entries. |
| [annotation/junction_database.hpp](annotation/junction_database.hpp) | Declares junction normalization, database preparation and the reserved adapter for synthetic sequences. |
| [annotation/junction_file.cpp](annotation/junction_file.cpp) | Loading externally supplied splice junction coordinates. |
| [annotation/junction_file.hpp](annotation/junction_file.hpp) | `readJunctions` for loading externally supplied splice junction coordinates. |
| [annotation/model.hpp](annotation/model.hpp) | Gene, transcript, exon, and splice annotation values. |
| [annotation/service.hpp](annotation/service.hpp) | Defines interfaces for loading annotations, writing tables and preparing junctions. |
| [annotation/table_writer.cpp](annotation/table_writer.cpp) | Writes annotation tables and sjdbInfo/sjdbList files with legacy coordinate and ordering rules. |
| [annotation/table_writer.hpp](annotation/table_writer.hpp) | Declares STAR-compatible gene/transcript/exon/GTF-junction and prepared SJDB table writers. |
| [annotation/transform.cpp](annotation/transform.cpp) | Reference transformation with variants and original coordinate blocks. |
| [annotation/transform.hpp](annotation/transform.hpp) | `ReferenceTransform` for reference transformation with variants and original coordinate blocks. |

## bam

| File | Responsibility |
| --- | --- |
| [bam/duplicates.cpp](bam/duplicates.cpp) | Grouped duplicate detection and marking for paired BAM reads. |
| [bam/processing.hpp](bam/processing.hpp) | Signal track and duplicate marking options and entry points. |
| [bam/reader.cpp](bam/reader.cpp) | Streaming BAM record decoding and validation. |
| [bam/reader.hpp](bam/reader.hpp) | `Reader` for streaming BAM record decoding and validation. |
| [bam/signal.cpp](bam/signal.cpp) | Coverage aggregation and bedGraph or wiggle output. |

## chimeric

| File | Responsibility |
| --- | --- |
| [chimeric/config.hpp](chimeric/config.hpp) | Detection thresholds, output modes and paired geometry. |
| [chimeric/detector.cpp](chimeric/detector.cpp) | Evaluates fragments against the chimeric alignment criteria and reports the results. |
| [chimeric/detector.hpp](chimeric/detector.hpp) | `Detector` for chimeric detection, acceptance and reporting for a fragment. |
| [chimeric/junction.cpp](chimeric/junction.cpp) | Scoring and locating the breakpoint between two segments. |
| [chimeric/junction.hpp](chimeric/junction.hpp) | `Segment`, `Arm`, `Junction` for scoring and locating the breakpoint between two segments. |
| [chimeric/records.cpp](chimeric/records.cpp) | SAM and BAM representation of split alignments. |
| [chimeric/records.hpp](chimeric/records.hpp) | `RecordInput`, `Records` for SAM and BAM representation of split alignments. |
| [chimeric/search.cpp](chimeric/search.cpp) | Search for compatible segment pairs under the score cutoff. |
| [chimeric/segments.cpp](chimeric/segments.cpp) | Chimeric segment geometry and candidate preparation. |

## cli

| File | Responsibility |
| --- | --- |
| [cli/align_options.cpp](cli/align_options.cpp) | Parsing seed, window, scoring and filtering settings. |
| [cli/align_options.hpp](cli/align_options.hpp) | `parseAlignOption` for parsing seed, window, scoring and filtering settings. |
| [cli/align_paired.cpp](cli/align_paired.cpp) | Parses paired-end options and reports runtime and alignment results. |
| [cli/align_paired.hpp](cli/align_paired.hpp) | Paired-end command-line entry. |
| [cli/align_reads.cpp](cli/align_reads.cpp) | AlignmentCommand parses and validates options before dispatching by read layout or run mode. |
| [cli/align_reads.hpp](cli/align_reads.hpp) | Declare the STAR-style alignment entry point. |
| [cli/align_single.cpp](cli/align_single.cpp) | Parses the single-end command, applies index-dependent defaults and reports timing and output counts. |
| [cli/align_single.hpp](cli/align_single.hpp) | Single-end command-line entry. |
| [cli/bam_options.cpp](cli/bam_options.cpp) | BAM postprocessing options and dispatch. |
| [cli/bam_options.hpp](cli/bam_options.hpp) | `BamProcessing` for BAM postprocessing options and dispatch. |
| [cli/clip_options.cpp](cli/clip_options.cpp) | Per-mate adapter and end trimming configuration. |
| [cli/clip_options.hpp](cli/clip_options.hpp) | `ClipOptions` for per-mate adapter and end trimming configuration. |
| [cli/genome_generate.cpp](cli/genome_generate.cpp) | Builds and verifies genome indexes, writes build manifests and upgrades indexes into a separate directory. |
| [cli/genome_generate.hpp](cli/genome_generate.hpp) | GenomeGenerate command-line entry. |
| [cli/genome_load.cpp](cli/genome_load.cpp) | Prefetching or releasing shared reference and index pages. |
| [cli/genome_load.hpp](cli/genome_load.hpp) | `GenomeLoad` for prefetching or releasing shared reference and index pages. |
| [cli/input_options.cpp](cli/input_options.cpp) | Resolving manifests, input formats, file prefixes and reader commands. |
| [cli/input_options.hpp](cli/input_options.hpp) | `InputOptions` for resolving manifests, input formats, file prefixes and reader commands. |
| [cli/lift_over.cpp](cli/lift_over.cpp) | Command handling for GTF coordinate conversion. |
| [cli/lift_over.hpp](cli/lift_over.hpp) | `runLiftOver` for command handling for GTF coordinate conversion. |
| [cli/main.cpp](cli/main.cpp) | Dispatches CLI commands and explains how the index and explicit options select mapping backends. |
| [cli/parameters.cpp](cli/parameters.cpp) | Parameter file expansion, precedence and argument lifetime. |
| [cli/parameters.hpp](cli/parameters.hpp) | `Parameters` for parameter file expansion, precedence and argument lifetime. |
| [cli/sam_options.cpp](cli/sam_options.cpp) | SAM attribute, read group and output validation. |
| [cli/sam_options.hpp](cli/sam_options.hpp) | `parseSamOption`, `finishSamOptions` for SAM attribute, read group and output validation. |
| [cli/solo.cpp](cli/solo.cpp) | Single-cell options, barcode inputs and matrix filtering commands. |
| [cli/solo.hpp](cli/solo.hpp) | `prepareSolo` for single-cell options, barcode inputs and matrix filtering commands. |

## common

| File | Responsibility |
| --- | --- |
| [common/backend_options.hpp](common/backend_options.hpp) | Versioned backend option schema and resolved values shared by reference/index adapters. |
| [common/barcode.hpp](common/barcode.hpp) | Barcode payloads indexed by fragment ordinal. |
| [common/binary.hpp](common/binary.hpp) | Binary serialization helpers. |
| [common/compatibility_limits.hpp](common/compatibility_limits.hpp) | STAR compatibility and capacity limits. |
| [common/directories.hpp](common/directories.hpp) | Output directory creation and permissions. |
| [common/fastx.hpp](common/fastx.hpp) | Original reads and tags retained for downstream output. |
| [common/file_identity.cpp](common/file_identity.cpp) | File hashing and identity checks. |
| [common/file_identity.hpp](common/file_identity.hpp) | File hashing and identity checks. |
| [common/novel_junctions.hpp](common/novel_junctions.hpp) | Accepted intron intervals shared by both BySJout passes. |
| [common/sha256.cpp](common/sha256.cpp) | SHA-256 digest calculation. |
| [common/sha256.hpp](common/sha256.hpp) | SHA-256 digest calculation. |
| [common/stage.hpp](common/stage.hpp) | Algorithm-stage termination markers and diagnostics, independent of any concrete stage. |
| [common/temporary_file.hpp](common/temporary_file.hpp) | Ownership and closing of temporary file handles. |
| [common/types.hpp](common/types.hpp) | Coordinates, identifiers, result, and error types. |
| [common/unavailable.hpp](common/unavailable.hpp) | Creates a configuration error for a requested backend. |
| [common/workspace.hpp](common/workspace.hpp) | Defines kernel and workspace identities, lifetimes and memory budgets shared across backends. |

## index

| File | Responsibility |
| --- | --- |
| [index/backend.hpp](index/backend.hpp) | Defines search index identity, capabilities, leases and build, load and update interfaces for all formats. |
| [index/deep.hpp](index/deep.hpp) | Block layout and offsets for deeper prefix trees. |
| [index/extension.cpp](index/extension.cpp) | Optional index-extension binding and identity checks. |
| [index/extension.hpp](index/extension.hpp) | Optional index-extension binding and identity checks. |
| [index/junction_insert.cpp](index/junction_insert.cpp) | Merging added sequence and junction suffixes into existing ranks. |
| [index/junction_insert.hpp](index/junction_insert.hpp) | `insertJunctions` for merging added sequence and junction suffixes into existing ranks. |
| [index/junction_search.cpp](index/junction_search.cpp) | In-memory search tables after reference insertion. |
| [index/junction_search.hpp](index/junction_search.hpp) | `JunctionSearchTables` for in-memory search tables after reference insertion. |
| [index/krinon_extension.cpp](index/krinon_extension.cpp) | Build and persist the independent Krinon search extension. |
| [index/krinon_extension.hpp](index/krinon_extension.hpp) | Packed prefix, sampled tail and LCP extension contracts. |
| [index/lanes.hpp](index/lanes.hpp) | Sampled keys and tree entries in fixed-size extension rows. |
| [index/layer.hpp](index/layer.hpp) | Prefix group offsets including terminal symbols. |
| [index/mapped_index_file.hpp](index/mapped_index_file.hpp) | Shared ownership of preloaded read-only index mappings. Used by core SA and Krinon extension tables. |
| [index/native_index.hpp](index/native_index.hpp) | Reserved STAR native SA/prefix/synthetic-layout contracts. Product indexing uses SuffixArrayIndex. |
| [index/packed_suffix_array.cpp](index/packed_suffix_array.cpp) | Packed construction, mapped views with readable tails, shared ownership, and direct STAR-style packed entry access. |
| [index/packed_suffix_array.hpp](index/packed_suffix_array.hpp) | LSB-first packed SA/SAi access, a sequential 33-bit reader and interval-start prefetch. Owning or read-only mapped storage. |
| [index/physical_sequence.cpp](index/physical_sequence.cpp) | Physical reference sequence for suffix sorting. |
| [index/physical_sequence.hpp](index/physical_sequence.hpp) | Physical reference sequence for suffix sorting. |
| [index/sais.cpp](index/sais.cpp) | SA-IS suffix-array construction. |
| [index/sais.hpp](index/sais.hpp) | SA-IS suffix-array construction. |
| [index/sparse_uniqueness.cpp](index/sparse_uniqueness.cpp) | Sparse uniqueness information for suffix reuse. |
| [index/sparse_uniqueness.hpp](index/sparse_uniqueness.hpp) | `SparseUniqueness` for sparse uniqueness information for suffix reuse. |
| [index/star_prefix.cpp](index/star_prefix.cpp) | STAR multilevel packed SAi construction, direct loading and legacy range diagnostics. |
| [index/star_rank.cpp](index/star_rank.cpp) | STAR-equivalent suffix-rank normalization. |
| [index/star_rank.hpp](index/star_rank.hpp) | STAR-equivalent suffix-rank normalization. |
| [index/suffix_array.hpp](index/suffix_array.hpp) | Replaceable suffix-array builder interface. |
| [index/suffix_array_index.cpp](index/suffix_array_index.cpp) | Builds, loads and saves v4 indexes and converts v2 and v3 indexes. Checks the header, reference identity and storage layout before mapping the data. |
| [index/suffix_array_index.hpp](index/suffix_array_index.hpp) | Defines the suffix array backend, packed multilevel STAR prefixes and a diagnostic interface for expanding legacy ranges. |
| [index/suffix_text.hpp](index/suffix_text.hpp) | Borrowed physical suffix traversal over the shared reference. |
| [index/wide_suffix_array.cpp](index/wide_suffix_array.cpp) | Internal 64-bit SA-IS construction and STAR rank helpers, preserving the existing public interfaces. |
| [index/wide_suffix_array.hpp](index/wide_suffix_array.hpp) | Internal 64-bit SA-IS construction and STAR rank helpers, preserving the existing public interfaces. |

## output

| File | Responsibility |
| --- | --- |
| [output/bam_codec.cpp](output/bam_codec.cpp) | BAM header and alignment encoding. |
| [output/bam_codec.hpp](output/bam_codec.hpp) | `BamCodec` for BAM header and alignment encoding. |
| [output/bam_sink.cpp](output/bam_sink.cpp) | BAM output dispatch and finalization. |
| [output/bam_sink.hpp](output/bam_sink.hpp) | `makeBamSink` for BAM output dispatch and finalization. |
| [output/bam_sort.cpp](output/bam_sort.cpp) | Coordinate partitioning, bounded sorting and ordered emission. |
| [output/bam_sort.hpp](output/bam_sort.hpp) | `BamSort` for coordinate partitioning, bounded sorting and ordered emission. |
| [output/bgzf.cpp](output/bgzf.cpp) | Blocked gzip compression for BAM output. |
| [output/bgzf.hpp](output/bgzf.hpp) | `BgzfEncoder` for blocked gzip compression for BAM output. |
| [output/file_sink.cpp](output/file_sink.cpp) | Concurrent SAM range reservation and pwrite. Final SJ/statistics output. |
| [output/options.hpp](output/options.hpp) | Output streams, ordering, limits and compression choices. |
| [output/sink.hpp](output/sink.hpp) | Output sink contract with an optional concurrentWrites capability. |
| [output/stream_sink.cpp](output/stream_sink.cpp) | Alignment sink selection and standard output handling. |
| [output/target.hpp](output/target.hpp) | File and standard output targets. |

## pipeline

| File | Responsibility |
| --- | --- |
| [pipeline/effects.hpp](pipeline/effects.hpp) | Per-fragment output, junction, and statistics effects. |
| [pipeline/paired_end/chimeric_candidates.hpp](pipeline/paired_end/chimeric_candidates.hpp) | Capturing merged-read candidates before projection to the two mates. |
| [pipeline/paired_end/mapping_composition.cpp](pipeline/paired_end/mapping_composition.cpp) | Composition of the paired-read candidate mapper. |
| [pipeline/paired_end/mapping_interface.hpp](pipeline/paired_end/mapping_interface.hpp) | Paired candidate mapper contract and composition parameters. Consumes the stitching-owned kernel interface. |
| [pipeline/paired_end/overlap.hpp](pipeline/paired_end/overlap.hpp) | Defines the paired-end overlap interface for merging reads, mapping merged candidates with the single-end mapper and refining results. |
| [pipeline/paired_end/overlap_config.hpp](pipeline/paired_end/overlap_config.hpp) | Paired-read overlap settings. |
| [pipeline/paired_end/overlap_state.hpp](pipeline/paired_end/overlap_state.hpp) | Overlap-refinement state values. |
| [pipeline/paired_end/pipeline.cpp](pipeline/paired_end/pipeline.cpp) | Paired-read mapping, selection, and projection pipeline. |
| [pipeline/paired_end/pipeline.hpp](pipeline/paired_end/pipeline.hpp) | Paired-read mapping, selection, and projection pipeline. |
| [pipeline/paired_end/result.hpp](pipeline/paired_end/result.hpp) | Paired-read computation and trace values. |
| [pipeline/paired_end/star_overlap.cpp](pipeline/paired_end/star_overlap.cpp) | Mate overlap, merged mapping and projection back to the pair. |
| [pipeline/single_end/anchor_pair.cpp](pipeline/single_end/anchor_pair.cpp) | Handles eligible unique full-length hits directly. Accepts the preferred window early when every other candidate window has a score bound below the selection threshold. |
| [pipeline/single_end/anchor_pair.hpp](pipeline/single_end/anchor_pair.hpp) | Declares the candidate mapper and the checks for using window score bounds. |
| [pipeline/single_end/mapping_composition.cpp](pipeline/single_end/mapping_composition.cpp) | Composition of the single-read candidate mapper. |
| [pipeline/single_end/mapping_interface.hpp](pipeline/single_end/mapping_interface.hpp) | Single candidate mapper contract and composition parameters. Consumes the stitching-owned kernel interface. |
| [pipeline/single_end/pipeline.cpp](pipeline/single_end/pipeline.cpp) | Maps, selects and filters alignments. Reuses cached results for identical inputs and projects each read's own output. |
| [pipeline/single_end/pipeline.hpp](pipeline/single_end/pipeline.hpp) | Defines the single-end pipeline interface and options for reusing selection results. |
| [pipeline/single_end/resolved_codec.cpp](pipeline/single_end/resolved_codec.cpp) | Encodes and restores selected candidates, alignment details and filtering decisions for repeated reads. |
| [pipeline/single_end/resolved_codec.hpp](pipeline/single_end/resolved_codec.hpp) | Defines the cache value buffer, decoded result storage and size limits for the single-end codec. |
| [pipeline/single_end/result.hpp](pipeline/single_end/result.hpp) | Single-read computation and trace values. |
| [pipeline/single_end/selection_memo.hpp](pipeline/single_end/selection_memo.hpp) | Caches selection results in bounded, independently locked buffers and verifies the sequence and mismatch budget on lookup. |

## profiling

| File | Responsibility |
| --- | --- |
| [profiling/stage_progress.cpp](profiling/stage_progress.cpp) | Opt-in periodic stage timing reports. |
| [profiling/stage_progress.hpp](profiling/stage_progress.hpp) | Opt-in periodic stage timing reports. |

## quantification

| File | Responsibility |
| --- | --- |
| [quantification/gene_counts.cpp](quantification/gene_counts.cpp) | Gene interval lookup and stranded read counts. |
| [quantification/gene_counts.hpp](quantification/gene_counts.hpp) | `GeneIndex`, `GeneCounts` for gene interval lookup and stranded read counts. |
| [quantification/transcript_index.cpp](quantification/transcript_index.cpp) | Mapping genomic alignments to compatible transcripts. |
| [quantification/transcript_index.hpp](quantification/transcript_index.hpp) | `TranscriptIndex` for mapping genomic alignments to compatible transcripts. |
| [quantification/transcript_options.hpp](quantification/transcript_options.hpp) | Transcript output and projection policies. |
| [quantification/transcript_velocity.cpp](quantification/transcript_velocity.cpp) | Classifying transcript evidence for RNA velocity. |

## reads

| File | Responsibility |
| --- | --- |
| [reads/alignment_input.cpp](reads/alignment_input.cpp) | Recovering reads, orientations and auxiliary tags from SAM or BAM. |
| [reads/alignment_input.hpp](reads/alignment_input.hpp) | `openAlignmentInput` for recovering reads, orientations and auxiliary tags from SAM or BAM. |
| [reads/batch_limits.cpp](reads/batch_limits.cpp) | Enforcement of input size and fragment limits. |
| [reads/clip.cpp](reads/clip.cpp) | Adapter matching and fixed or adaptive clipping. |
| [reads/clip.hpp](reads/clip.hpp) | `MateClipping`, `ReadClipping` for adapter matching and fixed or adaptive clipping. |
| [reads/dispatch.cpp](reads/dispatch.cpp) | Raw batch conversion into SE or PE typed batches. |
| [reads/fastq.cpp](reads/fastq.cpp) | Parallel pread, line boundaries, batch tickets and safe recycling of leased blocks. |
| [reads/fastq_prepare.cpp](reads/fastq_prepare.cpp) | Preserves read names, base encodings, reverse complements, PE spacer geometry and mismatch budgets. |
| [reads/fastq_prepare.hpp](reads/fastq_prepare.hpp) | Default single/paired FASTQ preparation entry points, separate from configurable preparer contracts. |
| [reads/input_config.hpp](reads/input_config.hpp) | Input layout, file groups, and read limits. |
| [reads/lines.hpp](reads/lines.hpp) | Line-oriented input interface. |
| [reads/model.hpp](reads/model.hpp) | Raw and prepared mapping read models. |
| [reads/parallel_stream.cpp](reads/parallel_stream.cpp) | Bounded parallel parsing of streamed records. |
| [reads/parallel_stream.hpp](reads/parallel_stream.hpp) | `openParallelStream` for bounded parallel parsing of streamed records. |
| [reads/prepare.hpp](reads/prepare.hpp) | Abstract configurable SE/PE batch preparation contracts. The product currently uses fastq_prepare.cpp. |
| [reads/prepare_config.hpp](reads/prepare_config.hpp) | Read preparation settings. |
| [reads/raw.hpp](reads/raw.hpp) | Raw FASTQ batches and replaceable reader interface. |
| [reads/record.hpp](reads/record.hpp) | Shared header, quality and barcode preparation. |
| [reads/stream.cpp](reads/stream.cpp) | Stream selection and serial parsing. |
| [reads/stream.hpp](reads/stream.hpp) | `requiresStream`, `openStream` for stream selection and serial parsing. |
| [reads/stream_input.cpp](reads/stream_input.cpp) | Line readers for file, gzip and command streams. |
| [reads/stream_input.hpp](reads/stream_input.hpp) | `StreamInput` for line readers for file, gzip and command streams. |

## reference

| File | Responsibility |
| --- | --- |
| [reference/genome.cpp](reference/genome.cpp) | Loads and saves reference sequences and validates their identity. |
| [reference/genome.hpp](reference/genome.hpp) | Owns reference sequence storage and exposes read-only genome views. |
| [reference/synthetic_junction.cpp](reference/synthetic_junction.cpp) | Builds synthetic junction sequence and padding while preserving the persisted reference layout. |
| [reference/synthetic_junction.hpp](reference/synthetic_junction.hpp) | Declares construction of synthetic donor/acceptor reference bytes from prepared junction entries. |
| [reference/view.hpp](reference/view.hpp) | Reference views, metadata, and leases. |

## runtime

| File | Responsibility |
| --- | --- |
| [runtime/align_config.hpp](runtime/align_config.hpp) | Derivation of window geometry and stitching settings from run options. |
| [runtime/alignment_scheduler.cpp](runtime/alignment_scheduler.cpp) | Parallel mapping, BySJout replay, cancellation and ordered junction reduction. |
| [runtime/alignment_scheduler.hpp](runtime/alignment_scheduler.hpp) | Parallel alignment entry and worker-local statistics/junction reductions. |
| [runtime/alignment_setup.hpp](runtime/alignment_setup.hpp) | Shared seed plan, SAM configuration, input and sink assembly and worker ownership. |
| [runtime/backend_names.hpp](runtime/backend_names.hpp) | Backend identifiers for run planning. |
| [runtime/commit.hpp](runtime/commit.hpp) | Reserved worker commit/deduplication contract. The implemented product commit path is alignment_scheduler.cpp. |
| [runtime/defaults.cpp](runtime/defaults.cpp) | Sets scoring, selection, filtering and SAM defaults. Standard single-end runs set `join_collinear_seeds` to `false`. |
| [runtime/defaults.hpp](runtime/defaults.hpp) | Declares the default STAR compatibility parameter profile used by product runs. |
| [runtime/deferred_reads.cpp](runtime/deferred_reads.cpp) | Temporary storage and replay of reads deferred by BySJout. |
| [runtime/deferred_reads.hpp](runtime/deferred_reads.hpp) | `DeferredReads` for temporary storage and replay of reads deferred by BySJout. |
| [runtime/execution_config.hpp](runtime/execution_config.hpp) | Runtime execution settings. |
| [runtime/mapping_backends.cpp](runtime/mapping_backends.cpp) | Checks the Krinon search extension and binds the three mapping stages. |
| [runtime/mapping_backends.hpp](runtime/mapping_backends.hpp) | Declares the Krinon defaults for all three stages, the extension check and the binding interfaces. |
| [runtime/paired_alignment.cpp](runtime/paired_alignment.cpp) | Paired pipeline assembly, optional merged-read mapper and worker launch. |
| [runtime/paired_alignment.hpp](runtime/paired_alignment.hpp) | Paired FASTQ-to-SAM run options, report and entry function. |
| [runtime/paired_plan.hpp](runtime/paired_plan.hpp) | Paired-read run plan. |
| [runtime/paired_runner.cpp](runtime/paired_runner.cpp) | The legacy paired-end entry point returns `ErrorKind::Config`. The CLI uses `runPairedSam` in `paired_alignment.cpp`. |
| [runtime/paired_runner.hpp](runtime/paired_runner.hpp) | Reserved generic paired-end runner contract. |
| [runtime/plan.hpp](runtime/plan.hpp) | Runtime stage plan value types. |
| [runtime/planner.cpp](runtime/planner.cpp) | Preserves the legacy single-pass planner interface. `prepare` returns `ErrorKind::Config`. |
| [runtime/planner.hpp](runtime/planner.hpp) | Generic single-pass planning contract. |
| [runtime/quant_config.hpp](runtime/quant_config.hpp) | Gene, transcript and single-cell quantification settings. |
| [runtime/quant_sink.cpp](runtime/quant_sink.cpp) | Counting and transcript output before SAM record selection. |
| [runtime/quant_sink.hpp](runtime/quant_sink.hpp) | `attachQuantification` for counting and transcript output before SAM record selection. |
| [runtime/reference_service.cpp](runtime/reference_service.cpp) | Coordinates reference construction/loading, GTF/SJDB preparation, annotation tables and publishing a new reference generation. |
| [runtime/reference_service.hpp](runtime/reference_service.hpp) | Reference build/load/annotation requests and orchestration service, combining reference and annotation modules. |
| [runtime/report.hpp](runtime/report.hpp) | Run report value types. |
| [runtime/reporting_reference.hpp](runtime/reporting_reference.hpp) | Choice and lifetime of the reference used for reported coordinates. |
| [runtime/resources.hpp](runtime/resources.hpp) | Manages shared lifetimes for the reference, index, seed plan and configuration across both read layouts. |
| [runtime/run_config.hpp](runtime/run_config.hpp) | Resolved run options and provenance. |
| [runtime/sam_sink.cpp](runtime/sam_sink.cpp) | Applies SAM tags and output filters and writes FASTX files for fragments classified as `count_as_unmapped_all`. |
| [runtime/sam_sink.hpp](runtime/sam_sink.hpp) | Declares `addSamOptions` for SAM tags, output filters and optional FASTX export. |
| [runtime/single_alignment.cpp](runtime/single_alignment.cpp) | Single-end assembly, candidate and memoization policy, and normal or timed execution. |
| [runtime/single_alignment.hpp](runtime/single_alignment.hpp) | Single FASTQ-to-SAM run options, report and entry function. |
| [runtime/single_plan.hpp](runtime/single_plan.hpp) | Single-read run plan. |
| [runtime/single_profile.cpp](runtime/single_profile.cpp) | Per-stage timing and worker reductions for single-end runs. |
| [runtime/single_profile.hpp](runtime/single_profile.hpp) | `SingleStageProfile` for per-stage timing and worker reductions for single-end runs. |
| [runtime/single_runner.cpp](runtime/single_runner.cpp) | The legacy single-end entry point returns `ErrorKind::Config`. The CLI uses `runSingleSam` in `single_alignment.cpp`. |
| [runtime/single_runner.hpp](runtime/single_runner.hpp) | Reserved generic single-end runner contract. |
| [runtime/transcript_writer.cpp](runtime/transcript_writer.cpp) | Transcript alignment selection and BAM output. |
| [runtime/transcript_writer.hpp](runtime/transcript_writer.hpp) | `TranscriptWriter` for transcript alignment selection and BAM output. |
| [runtime/two_pass.cpp](runtime/two_pass.cpp) | Adding reference sequences and junctions to the active index. |
| [runtime/two_pass.hpp](runtime/two_pass.hpp) | Two-pass orchestration and discovery file handoff. |
| [runtime/variant_mapping.cpp](runtime/variant_mapping.cpp) | Variant annotation and WASP remapping. |
| [runtime/variant_mapping.hpp](runtime/variant_mapping.hpp) | `withVariants` for variant annotation and WASP remapping. |

## sam

| File | Responsibility |
| --- | --- |
| [sam/attributes.cpp](sam/attributes.cpp) | SAM header fields, tags and read group handling. |
| [sam/attributes.hpp](sam/attributes.hpp) | `SamAttributes`, `AttributeWriter` for SAM header fields, tags and read group handling. |
| [sam/config.hpp](sam/config.hpp) | SAM output settings. |
| [sam/encode.cpp](sam/encode.cpp) | Encodes SAM headers, records, ordered auxiliary fields and per-mate FASTX data from `projected.unmapped`. |
| [sam/encode.hpp](sam/encode.hpp) | Defines encoded fragments and SAM header and record encoders. The output module writes the resulting bytes. |
| [sam/model.hpp](sam/model.hpp) | Projected SAM output value types. |
| [sam/original_coordinates.cpp](sam/original_coordinates.cpp) | Projection from transformed reference coordinates to the original genome. |
| [sam/original_coordinates.hpp](sam/original_coordinates.hpp) | `OriginalCoordinates` for projection from transformed reference coordinates to the original genome. |
| [sam/paired_projector.hpp](sam/paired_projector.hpp) | Paired-read SAM projector interface. |
| [sam/single_projector.hpp](sam/single_projector.hpp) | Single-read SAM projector interface. |
| [sam/star_paired.cpp](sam/star_paired.cpp) | STAR-compatible paired-read SAM projection. |
| [sam/star_paired.hpp](sam/star_paired.hpp) | STAR-compatible paired-read SAM projection. |
| [sam/star_single.cpp](sam/star_single.cpp) | STAR-compatible single-read SAM projection. |
| [sam/star_single.hpp](sam/star_single.hpp) | STAR-compatible single-read SAM projection. |
| [sam/variants.cpp](sam/variants.cpp) | VCF indexing and allele overlap annotation. |
| [sam/variants.hpp](sam/variants.hpp) | `VariantIndex` for VCF indexing and allele overlap annotation. |

## seed_search

| File | Responsibility |
| --- | --- |
| [seed_search/base_compare.hpp](seed_search/base_compare.hpp) | Compares bounded machine words during STAR singleton extension, preserving the first mismatch and reverse-genome N ordering. |
| [seed_search/byte_seed_suffix.hpp](seed_search/byte_seed_suffix.hpp) | Directional byte access to a suffix. |
| [seed_search/config.hpp](seed_search/config.hpp) | Seed search parameters. |
| [seed_search/delivery.hpp](seed_search/delivery.hpp) | Defines seed batches and interfaces for visiting hits, coordinates and matching blocks within selected regions. |
| [seed_search/interface.hpp](seed_search/interface.hpp) | Declares the seed finder, its factory and a specialized entry point for single-end window construction. |
| [seed_search/junction_projection.hpp](seed_search/junction_projection.hpp) | Reserved STAR synthetic-hit split declaration. Shared product hit projection is implemented in sa_delivery.cpp. |
| [seed_search/krinon_search.cpp](seed_search/krinon_search.cpp) | Finds exact suffix intervals, reuses completed searches and derives reverse coordinates for eligible unique full-length hits. |
| [seed_search/krinon_search.hpp](seed_search/krinon_search.hpp) | Declares Krinon seed queries, search state and the single-end search interface. |
| [seed_search/lane_bounds.hpp](seed_search/lane_bounds.hpp) | Lookup bounds for rows of sorted keys. |
| [seed_search/layer_bounds.hpp](seed_search/layer_bounds.hpp) | Refining suffix ranges with layered prefix rows. |
| [seed_search/native_capability.hpp](seed_search/native_capability.hpp) | Checks the byte-level seed search capabilities of the active finder and reference. |
| [seed_search/native_trace.hpp](seed_search/native_trace.hpp) | Optional STAR SA-rank seed trace values, separated from the index and logical hit interfaces. |
| [seed_search/plan.hpp](seed_search/plan.hpp) | Seed-search binding plan. |
| [seed_search/sa_delivery.cpp](seed_search/sa_delivery.cpp) | Projects suffix array hits onto the genome, splits hits at splice junctions and delivers blocks within selected windows. |
| [seed_search/sa_delivery.hpp](seed_search/sa_delivery.hpp) | Reusable splits, inclusive suffix intervals, mapping markers and finder factories. |
| [seed_search/sampled_bound.hpp](seed_search/sampled_bound.hpp) | Uses precomputed sample ranks and prefix lengths to recover the match bound for a unique suffix hit. |
| [seed_search/shared_seed_compare.hpp](seed_search/shared_seed_compare.hpp) | Strand-aware prefix comparison against shared reference bytes. |
| [seed_search/star_search.cpp](seed_search/star_search.cpp) | Existing STAR-compatible multilevel SAi/MMP search and backward seed insertion. Binds shared suffix delivery. |
| [seed_search/star_search.hpp](seed_search/star_search.hpp) | STAR-equivalent seed search. |

## selection

| File | Responsibility |
| --- | --- |
| [selection/config.hpp](selection/config.hpp) | Candidate selection and read filtering settings. |
| [selection/interface.hpp](selection/interface.hpp) | Shared alignment selection interface. |
| [selection/model.hpp](selection/model.hpp) | Defines selection and filtering results, private RNG state and declarations for saving and restoring that state. |
| [selection/star_select.cpp](selection/star_select.cpp) | Candidate ordering, multimapper choice, and filtering. |
| [selection/star_select.hpp](selection/star_select.hpp) | Candidate ordering, multimapper choice, and filtering. |

## solo

| File | Responsibility |
| --- | --- |
| [solo/barcode.cpp](solo/barcode.cpp) | Cell barcode matching, support and correction. |
| [solo/barcode.hpp](solo/barcode.hpp) | `Barcodes` for cell barcode matching, support and correction. |
| [solo/cell_stats.cpp](solo/cell_stats.cpp) | Per-cell read assignments and quality statistics. |
| [solo/cell_stats.hpp](solo/cell_stats.hpp) | `CellStats` for per-cell read assignments and quality statistics. |
| [solo/cells.cpp](solo/cells.cpp) | Cell filtering on count matrices. |
| [solo/cells.hpp](solo/cells.hpp) | `Selection` for cell filtering on count matrices. |
| [solo/complex.cpp](solo/complex.cpp) | Extraction of complex barcodes and UMIs. |
| [solo/complex.hpp](solo/complex.hpp) | `ComplexBarcodes` for extraction of complex barcodes and UMIs. |
| [solo/config.hpp](solo/config.hpp) | Single-cell processing, feature and output options. |
| [solo/junctions.cpp](solo/junctions.cpp) | Per-cell splice junction counts. |
| [solo/junctions.hpp](solo/junctions.hpp) | `JunctionCounter` for per-cell splice junction counts. |
| [solo/load_matrix.cpp](solo/load_matrix.cpp) | Loading an existing matrix for standalone filtering. |
| [solo/matrix.cpp](solo/matrix.cpp) | Raw and filtered sparse matrices and summaries. |
| [solo/matrix.hpp](solo/matrix.hpp) | `FeatureRows`, `FeatureStats` for raw and filtered sparse matrices and summaries. |
| [solo/matrix_rows.hpp](solo/matrix_rows.hpp) | Feature labels for matrix rows. |
| [solo/multimappers.cpp](solo/multimappers.cpp) | Distribution of ambiguous reads across genes. |
| [solo/multimappers.hpp](solo/multimappers.hpp) | `MultiRead`, `MultiGenes` for distribution of ambiguous reads across genes. |
| [solo/partition.hpp](solo/partition.hpp) | Partition storage and spill files for bounded memory use. |
| [solo/processor.cpp](solo/processor.cpp) | Feature assignment, barcode resolution and parallel counting by cell partition. |
| [solo/processor.hpp](solo/processor.hpp) | `Processor` for feature assignment, barcode resolution and parallel counting by cell partition. |
| [solo/read_tags.cpp](solo/read_tags.cpp) | Corrected barcode and UMI tags by fragment ordinal. |
| [solo/read_tags.hpp](solo/read_tags.hpp) | `ReadTags` for corrected barcode and UMI tags by fragment ordinal. |
| [solo/smartseq.cpp](solo/smartseq.cpp) | SmartSeq read grouping and feature counts. |
| [solo/smartseq.hpp](solo/smartseq.hpp) | `SmartSeq` for SmartSeq read grouping and feature counts. |
| [solo/transcript_3p.cpp](solo/transcript_3p.cpp) | Transcript 3-prime end counts by cell cluster. |
| [solo/transcript_3p.hpp](solo/transcript_3p.hpp) | `Transcript3p` for transcript 3-prime end counts by cell cluster. |
| [solo/umi.cpp](solo/umi.cpp) | Molecule collapse and UMI correction. |
| [solo/umi.hpp](solo/umi.hpp) | `Molecule`, `UmiCorrections` for molecule collapse and UMI correction. |
| [solo/velocity.cpp](solo/velocity.cpp) | Counts molecules by splicing status for the three RNA velocity matrices. |
| [solo/velocity.hpp](solo/velocity.hpp) | `Velocity` collects per-cell observations for the `spliced`, `unspliced` and `ambiguous` output classes. |

## splice_junction

| File | Responsibility |
| --- | --- |
| [splice_junction/config.hpp](splice_junction/config.hpp) | Splice-junction output settings. |
| [splice_junction/interface.hpp](splice_junction/interface.hpp) | Junction observations, accumulation, and reduction interfaces. |
| [splice_junction/star_junction.cpp](splice_junction/star_junction.cpp) | STAR-equivalent junction collection and output filtering. |
| [splice_junction/star_junction.hpp](splice_junction/star_junction.hpp) | STAR-equivalent junction collection and output filtering. |
| [splice_junction/table_writer.cpp](splice_junction/table_writer.cpp) | Converts accepted junctions to chromosome coordinates and encodes the final SJ table. |
| [splice_junction/table_writer.hpp](splice_junction/table_writer.hpp) | Declares encoding of final junction aggregates into the nine-column SJ.out.tab format. |

## statistics

| File | Responsibility |
| --- | --- |
| [statistics/interface.hpp](statistics/interface.hpp) | Statistics deltas, histograms, and final-log interface. |
| [statistics/star_statistics.cpp](statistics/star_statistics.cpp) | STAR-equivalent statistics reduction and final-log formatting. |

## stitching

| File | Responsibility |
| --- | --- |
| [stitching/blocks_overlap.cpp](stitching/blocks_overlap.cpp) | Counting aligned bases shared by two transcripts on matching diagonals. |
| [stitching/candidate.hpp](stitching/candidate.hpp) | Alignment candidate and transcript value types. |
| [stitching/config.hpp](stitching/config.hpp) | Defines gap, splice and end extension settings and the option to join collinear single-end seeds. |
| [stitching/extend_alignment.cpp](stitching/extend_alignment.cpp) | STAR-compatible block extension. |
| [stitching/junction_filter.hpp](stitching/junction_filter.hpp) | Uses bit sets to identify candidate junctions and start regions for exact annotation lookup. |
| [stitching/krinon_bound.cpp](stitching/krinon_bound.cpp) | Bounds attainable window scores using read coverage, possible end extensions and annotated junction bonuses. |
| [stitching/krinon_state.hpp](stitching/krinon_state.hpp) | Stores path histories, graph labels, junction filters and cached transitions for the stitcher. |
| [stitching/krinon_stitch.cpp](stitching/krinon_stitch.cpp) | Window capacity checks, direct enumeration, graph construction, path search and retention. |
| [stitching/krinon_stitch.hpp](stitching/krinon_stitch.hpp) | Independent single-end and paired-end DP factories. |
| [stitching/krinon_transition.cpp](stitching/krinon_transition.cpp) | Tests seed compatibility, scores gaps and splice junctions and extends both ends of each alignment. |
| [stitching/paired_interface.hpp](stitching/paired_interface.hpp) | Joint paired-read stitching kernel contract, independent of pipeline composition. |
| [stitching/paired_stitch.hpp](stitching/paired_stitch.hpp) | Factory for the paired-read STAR stitching adapter. |
| [stitching/score.hpp](stitching/score.hpp) | Alignment score parameters. |
| [stitching/single_interface.hpp](stitching/single_interface.hpp) | Single-read stitching kernel contract, independent of pipeline composition. |
| [stitching/single_stitch.hpp](stitching/single_stitch.hpp) | Factory for the single-read STAR stitching adapter. |
| [stitching/star_stitch.cpp](stitching/star_stitch.cpp) | Shared STAR workspace, typed SE and PE adapters, and conversion to alignment candidates. |
| [stitching/stitch_detail.hpp](stitching/stitch_detail.hpp) | Private recursive stitching state and constants. |
| [stitching/stitch_segments.cpp](stitching/stitch_segments.cpp) | Scoring a transition between seeds, including indels, introns and mate gaps. |
| [stitching/stitch_window.cpp](stitching/stitch_window.cpp) | Explores both branches at each seed, checks leaf candidates and retains qualifying transcript alignments. |

## tests

| File | Responsibility |
| --- | --- |
| [tests/CMakeLists.txt](tests/CMakeLists.txt) | Default unit and integration tests, followed by optional comparisons with STAR. |
| [tests/architecture/check_architecture.py](tests/architecture/check_architecture.py) | Checks relative includes, module dependencies, standalone headers and SE/PE/window boundaries. |
| [tests/common/sha256_correctness.cpp](tests/common/sha256_correctness.cpp) | SHA-256 known-answer and streaming tests for accelerated and portable backends. |
| [tests/fixtures/seed_edge_reads.fastq](tests/fixtures/seed_edge_reads.fastq) | FASTQ reads covering seed-search edge cases. |
| [tests/fixtures/star_rank_probe.fa](tests/fixtures/star_rank_probe.fa) | Small FASTA and GTF fixture for rank tests. |
| [tests/fixtures/star_rank_probe.gtf](tests/fixtures/star_rank_probe.gtf) | Small FASTA and GTF fixture for rank tests. |
| [tests/fixtures/unmapped_read.fastq](tests/fixtures/unmapped_read.fastq) | FASTQ fixture for checking that the output record carries SAM flag `0x4`. |
| [tests/index/genome_generate_smoke.cpp](tests/index/genome_generate_smoke.cpp) | Check reference and index generation and reload. |
| [tests/index/layer.cpp](tests/index/layer.cpp) | Prefix group and row encoding checks. |
| [tests/index/packed_suffix_array.cpp](tests/index/packed_suffix_array.cpp) | Checks packed bit patterns, overwrites, mapping ownership and sequential reads at varied offsets, including short tails and guard bytes filled with `0xa5`. |
| [tests/index/sais_correctness.cpp](tests/index/sais_correctness.cpp) | Check SA-IS output against a reference sorter. |
| [tests/index/seed_index_builder.cpp](tests/index/seed_index_builder.cpp) | Construction and lookup checks for search index layouts. |
| [tests/index/star_rank.cpp](tests/index/star_rank.cpp) | Independent terminated-string oracle for long repeats and finite-length rank ties. |
| [tests/integration/bam_output.py](tests/integration/bam_output.py) | BAM encoding, sorting and output limits. |
| [tests/integration/bam_processing.py](tests/integration/bam_processing.py) | Duplicate marking and signal tracks. |
| [tests/integration/check_stage_timing_equivalence.py](tests/integration/check_stage_timing_equivalence.py) | Compares alignment outputs from standard runs and runs with stage timing enabled. |
| [tests/integration/chimeric.py](tests/integration/chimeric.py) | Chimeric detection and record output. |
| [tests/integration/compare_genome_generate.py](tests/integration/compare_genome_generate.py) | Compare genome bytes and generated annotation tables. |
| [tests/integration/compare_index.cpp](tests/integration/compare_index.cpp) | Compare STAR and Krinon SA ranks and prefix intervals. |
| [tests/integration/compare_paired_stitch.py](tests/integration/compare_paired_stitch.py) | Compare paired stitching traces. |
| [tests/integration/compare_sam.py](tests/integration/compare_sam.py) | Compare full SAM records and selected headers. |
| [tests/integration/parameters.py](tests/integration/parameters.py) | Parameter precedence, streams and coordinate conversion. |
| [tests/integration/quantification.py](tests/integration/quantification.py) | Gene, transcript, barcode, UMI and matrix output checks. |
| [tests/integration/run_genome_generate_diff.py](tests/integration/run_genome_generate_diff.py) | Build both indexes and perform full differential comparison. |
| [tests/integration/run_pe_window_diff.py](tests/integration/run_pe_window_diff.py) | Compare paired seed-window-stitch chain with STAR. |
| [tests/integration/run_seed_diff.py](tests/integration/run_seed_diff.py) | Compare STAR and Krinon seed search traces. |
| [tests/integration/run_seed_edge_diff.py](tests/integration/run_seed_edge_diff.py) | Run seed comparison on short and unusual reads. |
| [tests/integration/run_stitch_diff.py](tests/integration/run_stitch_diff.py) | Compare single-end stitching on STAR runtime windows. |
| [tests/integration/run_stitch_edge_diff.py](tests/integration/run_stitch_edge_diff.py) | Run stitching comparison on annotated edge cases. |
| [tests/integration/run_window_chain_diff.py](tests/integration/run_window_chain_diff.py) | Compare seed-window-stitch stages. |
| [tests/integration/single_defaults.py](tests/integration/single_defaults.py) | Checks both single-end commands, base indexes, corrupt extensions, explicit overrides and paired-end defaults. |
| [tests/integration/star_cli.py](tests/integration/star_cli.py) | Real CLI coverage for SE, PE, alternate inputs, ordering and stage timing. |
| [tests/integration/test_fragment_comparison.py](tests/integration/test_fragment_comparison.py) | Fragment comparison, duplicate multiplicity and FASTQ identity regression tests. |
| [tests/integration/test_primary_comparison.py](tests/integration/test_primary_comparison.py) | Primary comparison field contract tests. |
| [tests/integration/test_sam_multiset.py](tests/integration/test_sam_multiset.py) | Tests SAM multiset comparisons across headers, duplicate counts, tag changes, malformed rows and temporary file cleanup. |
| [tests/integration/test_stitch_explanations.py](tests/integration/test_stitch_explanations.py) | Candidate-retention explanations and exact ablation-replay checks. |
| [tests/integration/twopass.py](tests/integration/twopass.py) | Runtime insertion, BySJout and transformed genome checks. |
| [tests/output/concurrent_sink.cpp](tests/output/concurrent_sink.cpp) | Parallel file-range writes, fragment adjacency and output failures. |
| [tests/pipeline/merged_score.cpp](tests/pipeline/merged_score.cpp) | Overlap refinement and mate rescoring checks. |
| [tests/pipeline/pe_link_smoke.cpp](tests/pipeline/pe_link_smoke.cpp) | Check independent paired-end library linkage. |
| [tests/pipeline/se_link_smoke.cpp](tests/pipeline/se_link_smoke.cpp) | Check independent single-end library linkage. |
| [tests/pipeline/selection_memo.cpp](tests/pipeline/selection_memo.cpp) | Tests cache key collisions, eviction, concurrent access and output reuse across repeated reads. |
| [tests/profiling/stage_progress_smoke.cpp](tests/profiling/stage_progress_smoke.cpp) | Check stage timing output intervals and final row. |
| [tests/reads/fastq_io_smoke.cpp](tests/reads/fastq_io_smoke.cpp) | Check reader backends, EOF, and mate synchronization. |
| [tests/reads/input_dispatch_smoke.cpp](tests/reads/input_dispatch_smoke.cpp) | Check typed input batch dispatch. |
| [tests/reads/io_faults.cpp](tests/reads/io_faults.cpp) | Tests syscall interruptions, short reads and writes, early EOF, EIO and ENOSPC. |
| [tests/reads/mapping_input_smoke.cpp](tests/reads/mapping_input_smoke.cpp) | Checks prepared single-end and paired-end read types and the budgets inherited during preparation. |
| [tests/reads/parallel_fastq.cpp](tests/reads/parallel_fastq.cpp) | Tests concurrent FASTQ ownership, buffer reuse, read limits, input groups and malformed records. |
| [tests/reads/parallel_stream.cpp](tests/reads/parallel_stream.cpp) | Parallel stream framing and failure cases. |
| [tests/runtime/alignment_scheduler.cpp](tests/runtime/alignment_scheduler.cpp) | Concurrent/serial adapter tests, bounded in-flight batches, failures and waking cancelled readers. |
| [tests/sam/single_projection.cpp](tests/sam/single_projection.cpp) | Check owned FASTQ strings, optional splice tags, tag order, and reverse/NoQS/FASTA SAM output. |
| [tests/seed_search/base_compare.cpp](tests/seed_search/base_compare.cpp) | Compare all four directions against STAR-style scalar loops, including every mismatch position, base codes and guarded boundaries. |
| [tests/seed_search/equivalence.hpp](tests/seed_search/equivalence.hpp) | Projects hits from each suffix interval and direction onto the genome and compares their coordinates. |
| [tests/seed_search/index_rows.cpp](tests/seed_search/index_rows.cpp) | Sample row search equivalence. |
| [tests/seed_search/krinon_backends.cpp](tests/seed_search/krinon_backends.cpp) | Compares seed and window results on exhaustive and randomized inputs, including reverse hits and repeated searches. |
| [tests/seed_search/seed_binding_smoke.cpp](tests/seed_search/seed_binding_smoke.cpp) | Check seed finder, cursor, and workspace binding. |
| [tests/seed_search/shared_suffix.cpp](tests/seed_search/shared_suffix.cpp) | Shared suffix comparisons across strands. |
| [tests/selection/primary.cpp](tests/selection/primary.cpp) | Tie order, primary labels, RNG draws and multimap overflow. |
| [tests/solo/partition.cpp](tests/solo/partition.cpp) | Partition boundaries and spill round trips. |
| [tests/stitching/krinon_dp.cpp](tests/stitching/krinon_dp.cpp) | Checks score bounds, pruning, path retention and workspace isolation against exhaustive stitching. |
| [tests/stitching/se_workspace.cpp](tests/stitching/se_workspace.cpp) | Checks that single-end workspace reuse keeps heap allocations at zero and reports capacity limits explicitly. |
| [tests/stitching/transition_oracle.hpp](tests/stitching/transition_oracle.hpp) | Provides independent STAR transition and ungapped scoring checks, including graph topology and score accounting. |
| [tests/support/snapshot.hpp](tests/support/snapshot.hpp) | Defines diagnostic snapshots and replay data and declares `snapshotSeeds` and `compareSnapshots`. |
| [tests/window/workspace_reuse.cpp](tests/window/workspace_reuse.cpp) | Tests reuse of window buffers, merging across gaps, chromosome boundaries, strand handling and capacity limits. |

## third_party

| File | Responsibility |
| --- | --- |
| [third_party/libsais/libsais.LICENSE](third_party/libsais/libsais.LICENSE) | Upstream libsais license. Retained byte for byte. |
| [third_party/libsais/libsais.c](third_party/libsais/libsais.c) | Upstream 32-bit libsais implementation. |
| [third_party/libsais/libsais.h](third_party/libsais/libsais.h) | Upstream 32-bit libsais C API. |
| [third_party/libsais/libsais64.c](third_party/libsais/libsais64.c) | Upstream 64-bit libsais implementation. |
| [third_party/libsais/libsais64.h](third_party/libsais/libsais64.h) | Upstream 64-bit libsais C API. |
| [third_party/libsais/libsais_upstream.json](third_party/libsais/libsais_upstream.json) | Vendored libsais version, source URL and integrity hashes. |

## tools

| File | Responsibility |
| --- | --- |
| [tools/CMakeLists.txt](tools/CMakeLists.txt) | Builds the index extension, comparison and tracing tools independently of the test suite. |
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
| [tools/benchmark/compare_sam_fragments.cpp](tools/benchmark/compare_sam_fragments.cpp) | Compares complete SAM records by read name or accession ordinal, preserving duplicates. Verifies and samples FASTQ by ordinal. |
| [tools/benchmark/explain_stitch_diff.py](tools/benchmark/explain_stitch_diff.py) | Explains SAM differences using score, coverage and ungapped alignment comparisons. |
| [tools/benchmark/extract_sam_body.cpp](tools/benchmark/extract_sam_body.cpp) | Streaming SAM header/body separation and record-count verification. |
| [tools/benchmark/report_io_migration.py](tools/benchmark/report_io_migration.py) | Renders recorded I/O timings, thread scaling, output checks and cleanup results as an English Markdown report. |
| [tools/benchmark/sam_compare_streams.py](tools/benchmark/sam_compare_streams.py) | GNU external-sort byte streams shared by exact SAM and primary comparison tools. |
| [tools/build_search_extension.cpp](tools/build_search_extension.cpp) | Search extension build executable. |
| [tools/build_seed_index.cpp](tools/build_seed_index.cpp) | Command for building a new seed index layout. |
| [tools/layer_row.hpp](tools/layer_row.hpp) | Encoding layered prefix rows. |
| [tools/oracle/build_star_seed_oracle.py](tools/oracle/build_star_seed_oracle.py) | Build a temporary STAR seed-tracing oracle. |
| [tools/oracle/build_star_stitch_oracle.py](tools/oracle/build_star_stitch_oracle.py) | Build a temporary STAR stitching-tracing oracle. |
| [tools/seed_index_builder.cpp](tools/seed_index_builder.cpp) | Offline construction and publication of seed search tables. |
| [tools/seed_index_builder.hpp](tools/seed_index_builder.hpp) | `Layout`, `build` for offline construction and publication of seed search tables. |
| [tools/seed_index_rows.hpp](tools/seed_index_rows.hpp) | Per-worker construction of sampled rows. |
| [tools/trace/mapping_stage_profile.cpp](tools/trace/mapping_stage_profile.cpp) | Diagnostic SE/PE stage and initialization timing, per-workspace workload and slowest-fragment stitching records using the existing ordered scheduler. |
| [tools/trace/paired_stitch_trace.cpp](tools/trace/paired_stitch_trace.cpp) | Emit Krinon paired stitching trace. |
| [tools/trace/save_stitch_example.py](tools/trace/save_stitch_example.py) | Saves shared input windows, STAR and Krinon stitching traces, STAR SAM records and an English guide to the example. |
| [tools/trace/se_sam_trace.cpp](tools/trace/se_sam_trace.cpp) | Emit Krinon single-end SAM trace. |
| [tools/trace/seed_trace.cpp](tools/trace/seed_trace.cpp) | Emit Krinon seed-search trace. |
| [tools/trace/stitch_trace.cpp](tools/trace/stitch_trace.cpp) | Emit Krinon single-end stitching trace. |
| [tools/trace/window_trace.cpp](tools/trace/window_trace.cpp) | Emit Krinon seed-window trace. |

## window

| File | Responsibility |
| --- | --- |
| [window/config.hpp](window/config.hpp) | Seed clustering and window settings. |
| [window/interface.hpp](window/interface.hpp) | Window builder interface and workspace contract. |
| [window/krinon_window.cpp](window/krinon_window.cpp) | Builds windows in seed order, delays allocating the bin ownership map and reuses anchor hits during distribution. |
| [window/krinon_window.hpp](window/krinon_window.hpp) | Alternative window factory. |
| [window/model.hpp](window/model.hpp) | Defines seed windows and anchors. `WindowJunction` uses `UINT64_MAX` as the STAR sentinel. |
| [window/star_window.cpp](window/star_window.cpp) | STAR-ordered anchor windows, flank extension and block assignment. Reuses capacity while preserving overlap and capacity decisions. |
| [window/star_window.hpp](window/star_window.hpp) | STAR-equivalent seed clustering and window building. |
