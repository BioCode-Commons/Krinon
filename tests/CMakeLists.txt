# Included from the project root; paths and binary names remain root-relative.
if(BUILD_TESTING)
    find_package(Python3 COMPONENTS Interpreter REQUIRED)
    add_test(NAME star_parameters COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/integration/parameters.py $<TARGET_FILE:krinon-refactored>)
    add_test(NAME bam_processing COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/integration/bam_processing.py $<TARGET_FILE:krinon-refactored>)
    add_test(NAME star_cli COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/integration/star_cli.py $<TARGET_FILE:krinon-refactored>)
    add_test(NAME single_defaults COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/integration/single_defaults.py
        $<TARGET_FILE:krinon-refactored> $<TARGET_FILE:krinon-build-search-extension> master)
    add_test(NAME sam_multiset_comparison COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/integration/test_sam_multiset.py)
    add_executable(merged_score_test tests/pipeline/merged_score.cpp)
    target_link_libraries(merged_score_test PRIVATE krinon_paired_pipeline krinon_input)
    add_test(NAME merged_score COMMAND merged_score_test)
    add_executable(single_projection_test tests/sam/single_projection.cpp)
    target_link_libraries(single_projection_test PRIVATE krinon_sam krinon_input)
    add_test(NAME single_projection_test COMMAND single_projection_test)
    add_executable(base_compare_test tests/seed_search/base_compare.cpp)
    target_link_libraries(base_compare_test PRIVATE krinon_contracts)
    add_test(NAME base_compare_test COMMAND base_compare_test)
    add_executable(alignment_scheduler_test tests/runtime/alignment_scheduler.cpp)
    target_link_libraries(alignment_scheduler_test PRIVATE krinon_parallel)
    add_test(NAME alignment_scheduler_test COMMAND alignment_scheduler_test)
    set_tests_properties(alignment_scheduler_test PROPERTIES TIMEOUT 15)
    add_executable(parallel_fastq_test tests/reads/parallel_fastq.cpp)
    target_link_libraries(parallel_fastq_test PRIVATE krinon_input Threads::Threads)
    add_test(NAME parallel_fastq_test COMMAND parallel_fastq_test ${CMAKE_CURRENT_BINARY_DIR}/parallel-fastq.data)
    if(NOT KRINON_LEGACY_STREAM_INPUT)
        add_executable(parallel_stream_test tests/reads/parallel_stream.cpp)
        target_link_libraries(parallel_stream_test PRIVATE krinon_input Threads::Threads ZLIB::ZLIB)
        add_test(NAME parallel_stream_test COMMAND parallel_stream_test ${CMAKE_CURRENT_BINARY_DIR}/parallel-stream.data)
        set_tests_properties(parallel_stream_test PROPERTIES TIMEOUT 90)
    endif()
    add_executable(concurrent_sink_test tests/output/concurrent_sink.cpp)
    target_link_libraries(concurrent_sink_test PRIVATE krinon_output Threads::Threads)
    add_test(NAME concurrent_sink_test COMMAND concurrent_sink_test ${CMAKE_CURRENT_BINARY_DIR}/concurrent-sink.data)
    set_tests_properties(parallel_fastq_test concurrent_sink_test PROPERTIES TIMEOUT 120)
    add_executable(io_faults_test tests/reads/io_faults.cpp)
    target_link_libraries(io_faults_test PRIVATE krinon_input krinon_output Threads::Threads)
    target_link_options(io_faults_test PRIVATE "-Wl,--wrap=pread" "-Wl,--wrap=pwrite")
    add_test(NAME io_faults_test COMMAND io_faults_test ${CMAKE_CURRENT_BINARY_DIR}/io-faults.data)
    set_tests_properties(io_faults_test PROPERTIES TIMEOUT 30)
    add_executable(sha256_correctness tests/common/sha256_correctness.cpp)
    target_link_libraries(sha256_correctness PRIVATE krinon_utils)
    add_test(NAME sha256_correctness COMMAND sha256_correctness)
    add_executable(sha256_portable_correctness tests/common/sha256_correctness.cpp common/sha256.cpp)
    target_link_libraries(sha256_portable_correctness PRIVATE krinon_contracts)
    target_compile_definitions(sha256_portable_correctness PRIVATE KRINON_SHA256_PORTABLE=1)
    add_test(NAME sha256_portable_correctness COMMAND sha256_portable_correctness)
    add_executable(window_workspace_reuse tests/window/workspace_reuse.cpp)
    target_link_libraries(window_workspace_reuse PRIVATE krinon_window)
    add_test(NAME window_workspace_reuse COMMAND window_workspace_reuse)
    add_executable(stage_progress_smoke tests/profiling/stage_progress_smoke.cpp)
    target_link_libraries(stage_progress_smoke PRIVATE krinon_timing)
    add_test(NAME stage_progress_smoke COMMAND stage_progress_smoke
        ${CMAKE_CURRENT_BINARY_DIR}/stage_progress_smoke.tsv)
    add_executable(packed_suffix_array tests/index/packed_suffix_array.cpp)
    target_link_libraries(packed_suffix_array PRIVATE krinon_sa_index)
    add_test(NAME packed_suffix_array COMMAND packed_suffix_array)
    add_executable(sais_correctness tests/index/sais_correctness.cpp)
    target_link_libraries(sais_correctness PRIVATE krinon_genomegenerate)
    add_test(NAME sais_correctness COMMAND sais_correctness)
    add_executable(star_rank_correctness tests/index/star_rank.cpp)
    target_link_libraries(star_rank_correctness PRIVATE krinon_genomegenerate)
    add_test(NAME star_rank_correctness COMMAND star_rank_correctness)

    add_executable(genome_generate_smoke tests/index/genome_generate_smoke.cpp)
    target_link_libraries(genome_generate_smoke PRIVATE krinon_sa_index krinon_reference_service)
    add_test(NAME genome_generate_smoke COMMAND genome_generate_smoke)
    add_executable(seed_binding_smoke tests/seed_search/seed_binding_smoke.cpp)
    target_link_libraries(seed_binding_smoke PRIVATE krinon_seed krinon_reference_service Threads::Threads)
    add_test(NAME seed_binding_smoke COMMAND seed_binding_smoke
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/star_rank_probe.fa
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/star_rank_probe.gtf)
    add_executable(input_dispatch_smoke tests/reads/input_dispatch_smoke.cpp)
    target_link_libraries(input_dispatch_smoke PRIVATE krinon_input)
    add_test(NAME input_dispatch_smoke COMMAND input_dispatch_smoke)
    add_executable(fastq_io_smoke tests/reads/fastq_io_smoke.cpp)
    target_link_libraries(fastq_io_smoke PRIVATE krinon_input)
    add_test(NAME fastq_io_smoke COMMAND fastq_io_smoke
        ${CMAKE_CURRENT_BINARY_DIR}/fastq_io_smoke.data)

    add_executable(mapping_input_smoke tests/reads/mapping_input_smoke.cpp)
    target_link_libraries(mapping_input_smoke PRIVATE krinon_contracts)
    add_test(NAME mapping_input_smoke COMMAND mapping_input_smoke)

    add_executable(se_link_smoke tests/pipeline/se_link_smoke.cpp)
    target_link_libraries(se_link_smoke PRIVATE krinon_se)
    add_test(NAME se_link_smoke COMMAND se_link_smoke)
    add_executable(primary_selection_test tests/selection/primary.cpp)
    target_link_libraries(primary_selection_test PRIVATE krinon_selection)
    add_test(NAME primary_selection COMMAND primary_selection_test)

    add_executable(selection_memo_test tests/pipeline/selection_memo.cpp)
    target_link_libraries(selection_memo_test PRIVATE krinon_se)
    add_test(NAME selection_memo COMMAND selection_memo_test)

    add_executable(pe_link_smoke tests/pipeline/pe_link_smoke.cpp)
    target_link_libraries(pe_link_smoke PRIVATE krinon_pe)
    add_test(NAME pe_link_smoke COMMAND pe_link_smoke)

    add_test(NAME module_headers_and_boundaries
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/architecture/check_architecture.py
            ${CMAKE_CXX_COMPILER}
            ${CMAKE_CURRENT_SOURCE_DIR})

    add_test(NAME framework_help COMMAND krinon-refactored --help)

    set(KRINON_STAR_BASELINE "" CACHE FILEPATH
        "STAR 2.7.11b executable for the optional GenomeGenerate differential test")
    set(KRINON_STAR_DIFF_FASTA "${CMAKE_CURRENT_SOURCE_DIR}/../data/test/test.fa" CACHE FILEPATH
        "FASTA fixture for the optional GenomeGenerate differential test")
    set(KRINON_STAR_DIFF_GTF "${CMAKE_CURRENT_SOURCE_DIR}/../data/test/test.gtf" CACHE FILEPATH
        "GTF fixture for the optional GenomeGenerate differential test")
    set(KRINON_STAR_SEED_ORACLE "" CACHE FILEPATH
        "Instrumented STAR executable built by tools/oracle/build_star_seed_oracle.py")
    set(KRINON_STAR_STITCH_ORACLE "" CACHE FILEPATH
        "Instrumented STAR executable built by tools/oracle/build_star_stitch_oracle.py")
    set(KRINON_STAR_SEED_STAR_INDEX "" CACHE PATH
        "STAR index for the optional seed search differential test")
    set(KRINON_STAR_SEED_KRINON_INDEX "" CACHE PATH
        "Krinon index for the optional seed search differential test")
    if(KRINON_STAR_SEED_ORACLE AND KRINON_STAR_SEED_STAR_INDEX AND
       KRINON_STAR_SEED_KRINON_INDEX)
        add_test(NAME seed_search_star_diff
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/integration/run_seed_diff.py
                --star-oracle ${KRINON_STAR_SEED_ORACLE}
                --krinon-trace $<TARGET_FILE:seed-trace>
                --star-index ${KRINON_STAR_SEED_STAR_INDEX}
                --krinon-index ${KRINON_STAR_SEED_KRINON_INDEX}
                --mate1 ${CMAKE_CURRENT_SOURCE_DIR}/../data/test/test_paired1.fastq
                --mate2 ${CMAKE_CURRENT_SOURCE_DIR}/../data/test/test_paired2.fastq
                --sample 1000)
        set_tests_properties(seed_search_star_diff PROPERTIES LABELS integration)
    endif()
    if(KRINON_STAR_BASELINE AND KRINON_STAR_SEED_STAR_INDEX AND
       KRINON_STAR_SEED_KRINON_INDEX)
        add_test(NAME single_end_sam_star_diff
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tools/benchmark/benchmark_se_sam.py
                --star ${KRINON_STAR_BASELINE}
                --krinon $<TARGET_FILE:se-sam-trace>
                --compare-sj
                --compare-stats
                --star-index ${KRINON_STAR_SEED_STAR_INDEX}
                --krinon-index ${KRINON_STAR_SEED_KRINON_INDEX}
                --reads ${CMAKE_CURRENT_SOURCE_DIR}/../docs/examples/STAR_2.7.11b_single_stitch_1000_2026-10-09/reads.fastq
                --work-dir ${CMAKE_CURRENT_BINARY_DIR}/single_end_sam_diff
                --repeats 1
                --output ${CMAKE_CURRENT_BINARY_DIR}/single_end_sam_diff.json)
        set_tests_properties(single_end_sam_star_diff PROPERTIES LABELS integration)
        add_test(NAME product_single_end_sam_star_diff
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tools/benchmark/benchmark_se_sam.py
                --star ${KRINON_STAR_BASELINE}
                --krinon $<TARGET_FILE:krinon-refactored>
                --krinon-mode product
                --compare-sj
                --compare-stats
                --star-index ${KRINON_STAR_SEED_STAR_INDEX}
                --krinon-index ${KRINON_STAR_SEED_KRINON_INDEX}
                --reads ${CMAKE_CURRENT_SOURCE_DIR}/../docs/examples/STAR_2.7.11b_single_stitch_1000_2026-10-09/reads.fastq
                --work-dir ${CMAKE_CURRENT_BINARY_DIR}/product_single_end_sam_diff
                --repeats 1
                --output ${CMAKE_CURRENT_BINARY_DIR}/product_single_end_sam_diff.json)
        set_tests_properties(product_single_end_sam_star_diff PROPERTIES LABELS integration)
        add_test(NAME product_single_end_unmapped_star_diff
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tools/benchmark/benchmark_se_sam.py
                --star ${KRINON_STAR_BASELINE}
                --krinon $<TARGET_FILE:krinon-refactored>
                --krinon-mode product
                --compare-sj
                --compare-stats
                --star-index ${KRINON_STAR_SEED_STAR_INDEX}
                --krinon-index ${KRINON_STAR_SEED_KRINON_INDEX}
                --reads ${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/unmapped_read.fastq
                --work-dir ${CMAKE_CURRENT_BINARY_DIR}/product_single_end_unmapped_diff
                --repeats 1
                --output ${CMAKE_CURRENT_BINARY_DIR}/product_single_end_unmapped_diff.json)
        set_tests_properties(product_single_end_unmapped_star_diff PROPERTIES LABELS integration)
        add_test(NAME product_paired_sam_star_diff
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tools/benchmark/benchmark_se_sam.py
                --star ${KRINON_STAR_BASELINE}
                --krinon $<TARGET_FILE:krinon-refactored>
                --krinon-mode paired
                --compare-sj
                --compare-stats
                --star-index ${KRINON_STAR_SEED_STAR_INDEX}
                --krinon-index ${KRINON_STAR_SEED_KRINON_INDEX}
                --reads ${CMAKE_CURRENT_SOURCE_DIR}/../docs/examples/STAR_2.7.11b_paired_1000_2026-10-09/mate1.fastq
                --mate2 ${CMAKE_CURRENT_SOURCE_DIR}/../docs/examples/STAR_2.7.11b_paired_1000_2026-10-09/mate2.fastq
                --work-dir ${CMAKE_CURRENT_BINARY_DIR}/product_paired_sam_diff
                --repeats 1
                --output ${CMAKE_CURRENT_BINARY_DIR}/product_paired_sam_diff.json)
        set_tests_properties(product_paired_sam_star_diff PROPERTIES LABELS integration)
    endif()
    if(KRINON_STAR_STITCH_ORACLE AND KRINON_STAR_SEED_STAR_INDEX AND
       KRINON_STAR_SEED_KRINON_INDEX)
        add_test(NAME paired_window_stitch_star_diff
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/integration/run_pe_window_diff.py
                --star-oracle ${KRINON_STAR_STITCH_ORACLE}
                --krinon-trace $<TARGET_FILE:window-trace>
                --stitch-trace $<TARGET_FILE:paired-stitch-trace>
                --star-index ${KRINON_STAR_SEED_STAR_INDEX}
                --krinon-index ${KRINON_STAR_SEED_KRINON_INDEX}
                --mate1 ${CMAKE_CURRENT_SOURCE_DIR}/../data/test/test_paired1.fastq
                --mate2 ${CMAKE_CURRENT_SOURCE_DIR}/../data/test/test_paired2.fastq
                --sample 1000)
        set_tests_properties(paired_window_stitch_star_diff PROPERTIES LABELS integration)
        add_test(NAME single_stitch_star_diff
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/integration/run_stitch_diff.py
                --star-oracle ${KRINON_STAR_STITCH_ORACLE}
                --krinon-trace $<TARGET_FILE:stitch-trace>
                --star-index ${KRINON_STAR_SEED_STAR_INDEX}
                --krinon-index ${KRINON_STAR_SEED_KRINON_INDEX}
                --reads ${CMAKE_CURRENT_SOURCE_DIR}/../data/test/test_paired1.fastq
                --sample 1000)
        set_tests_properties(single_stitch_star_diff PROPERTIES LABELS integration)
    endif()
    if(KRINON_STAR_STITCH_ORACLE AND KRINON_STAR_BASELINE)
        add_test(NAME single_stitch_star_edge_diff
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/integration/run_stitch_edge_diff.py
                --star ${KRINON_STAR_BASELINE}
                --krinon $<TARGET_FILE:krinon-refactored>
                --compare-index $<TARGET_FILE:compare-genome-indices>
                --star-oracle ${KRINON_STAR_STITCH_ORACLE}
                --krinon-trace $<TARGET_FILE:stitch-trace>
                --fasta ${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/star_rank_probe.fa
                --gtf ${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/star_rank_probe.gtf
                --reads ${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/seed_edge_reads.fastq)
        set_tests_properties(single_stitch_star_edge_diff PROPERTIES LABELS integration)
    endif()
    if(KRINON_STAR_SEED_ORACLE AND KRINON_STAR_BASELINE)
        add_test(NAME seed_search_star_edge_diff
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/integration/run_seed_edge_diff.py
                --star ${KRINON_STAR_BASELINE}
                --krinon $<TARGET_FILE:krinon-refactored>
                --star-oracle ${KRINON_STAR_SEED_ORACLE}
                --krinon-trace $<TARGET_FILE:seed-trace>
                --fasta ${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/star_rank_probe.fa
                --gtf ${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/star_rank_probe.gtf
                --reads ${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/seed_edge_reads.fastq)
        set_tests_properties(seed_search_star_edge_diff PROPERTIES LABELS integration)
    endif()
    if(KRINON_STAR_BASELINE)
        add_test(NAME genome_generate_star_diff
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/integration/run_genome_generate_diff.py
                --star ${KRINON_STAR_BASELINE}
                --krinon $<TARGET_FILE:krinon-refactored>
                --compare-index $<TARGET_FILE:compare-genome-indices>
                --fasta ${KRINON_STAR_DIFF_FASTA}
                --gtf ${KRINON_STAR_DIFF_GTF}
                --overhang 150 --chr-bin-bits 18 --prefix-bases 10)
        set_tests_properties(genome_generate_star_diff PROPERTIES LABELS integration)
        add_test(NAME genome_generate_star_diff_no_gtf
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/integration/run_genome_generate_diff.py
                --star ${KRINON_STAR_BASELINE}
                --krinon $<TARGET_FILE:krinon-refactored>
                --compare-index $<TARGET_FILE:compare-genome-indices>
                --fasta ${KRINON_STAR_DIFF_FASTA}
                --chr-bin-bits 18 --prefix-bases 10)
        set_tests_properties(genome_generate_star_diff_no_gtf PROPERTIES LABELS integration)
        add_test(NAME genome_generate_star_rank_boundaries
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/integration/run_genome_generate_diff.py
                --star ${KRINON_STAR_BASELINE}
                --krinon $<TARGET_FILE:krinon-refactored>
                --compare-index $<TARGET_FILE:compare-genome-indices>
                --fasta ${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/star_rank_probe.fa
                --gtf ${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/star_rank_probe.gtf
                --overhang 16 --chr-bin-bits 8 --prefix-bases 4)
        set_tests_properties(genome_generate_star_rank_boundaries PROPERTIES LABELS integration)
    endif()
endif()

if(BUILD_TESTING)
    add_executable(krinon_shared_suffix_test tests/seed_search/shared_suffix.cpp)
    target_link_libraries(krinon_shared_suffix_test PRIVATE krinon_contracts)
    add_test(NAME krinon_shared_suffix COMMAND krinon_shared_suffix_test)

    add_executable(krinon_index_rows_test tests/seed_search/index_rows.cpp)
    target_link_libraries(krinon_index_rows_test PRIVATE krinon_seed)
    add_test(NAME krinon_index_rows COMMAND krinon_index_rows_test)
    set_tests_properties(krinon_index_rows PROPERTIES ENVIRONMENT "KRINON_SPARSE_INDEX=1")

    add_executable(krinon_backends_test tests/seed_search/krinon_backends.cpp)
    target_link_libraries(krinon_backends_test PRIVATE krinon_seed krinon_window krinon_input krinon_reference_service)
    add_test(NAME krinon_backends COMMAND krinon_backends_test
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/star_rank_probe.fa
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/star_rank_probe.gtf)
endif()

if(BUILD_TESTING)
    add_test(NAME primary_comparison COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/integration/test_primary_comparison.py)
endif()

if(BUILD_TESTING)
    foreach(KRINON_EXTENSION_K 3 6)
        add_test(NAME krinon_backends_k${KRINON_EXTENSION_K} COMMAND krinon_backends_test
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/star_rank_probe.fa
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/star_rank_probe.gtf
            ${KRINON_EXTENSION_K})
    endforeach()
endif()

if(BUILD_TESTING)
    add_executable(krinon_dp_test tests/stitching/krinon_dp.cpp)
    target_link_libraries(krinon_dp_test PRIVATE krinon_stitching krinon_input krinon_selection)
    add_test(NAME krinon_dp COMMAND krinon_dp_test)
    add_executable(se_stitch_workspace_test tests/stitching/se_workspace.cpp)
    target_link_libraries(se_stitch_workspace_test PRIVATE krinon_stitching krinon_input)
    add_test(NAME se_stitch_workspace COMMAND se_stitch_workspace_test)
endif()

if(BUILD_TESTING)
    foreach(KRINON_SEED_K 3 4 6)
        add_test(NAME krinon_seed_equivalence_k${KRINON_SEED_K} COMMAND krinon_backends_test
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/star_rank_probe.fa
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/star_rank_probe.gtf
            ${KRINON_SEED_K} --seeds-only)
    endforeach()
endif()

if(BUILD_TESTING)
    add_test(NAME fragment_comparison COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/integration/test_fragment_comparison.py
        $<TARGET_FILE:compare-sam-fragments>)
endif()

if(BUILD_TESTING)
    add_test(NAME stitch_difference_explanations COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/integration/test_stitch_explanations.py)
endif()

if(BUILD_TESTING)
    add_test(NAME bam_output COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/integration/bam_output.py
        $<TARGET_FILE:krinon-refactored>)
endif()

if(BUILD_TESTING)
    add_executable(solo_partition_test tests/solo/partition.cpp)
    target_link_libraries(solo_partition_test PRIVATE krinon_solo)
    add_test(NAME solo_partition COMMAND solo_partition_test)
    add_test(NAME twopass COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/integration/twopass.py
        $<TARGET_FILE:krinon-refactored>)
endif()
if(BUILD_TESTING)
    add_test(NAME quantification COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/integration/quantification.py
        $<TARGET_FILE:krinon-refactored>)
endif()
if(BUILD_TESTING)
    add_test(NAME chimeric COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/integration/chimeric.py
        $<TARGET_FILE:krinon-refactored>)
endif()

if(BUILD_TESTING)
    add_executable(seed_index_builder_test tests/index/seed_index_builder.cpp)
    target_link_libraries(seed_index_builder_test PRIVATE krinon_seed_index_builder)
    add_test(NAME seed_index_builder COMMAND seed_index_builder_test)

    add_executable(seed_layer_test tests/index/layer.cpp)
    target_link_libraries(seed_layer_test PRIVATE krinon_contracts)
    add_test(NAME seed_layer COMMAND seed_layer_test)
endif()
