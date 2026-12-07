# Included from the project root; paths and binary names remain root-relative.
if(BUILD_TESTING)
    find_package(Python3 COMPONENTS Interpreter REQUIRED)
    add_test(NAME star_cli COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/integration/star_cli.py $<TARGET_FILE:krinon-refactored>)
    add_test(NAME sam_multiset_comparison COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/integration/test_sam_multiset.py)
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
    if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
        add_executable(mapped_index_file_test tests/index/mapped_index_file.cpp)
        target_link_libraries(mapped_index_file_test PRIVATE krinon_sa_index)
        target_link_options(mapped_index_file_test PRIVATE "-Wl,--wrap=mmap" "-Wl,--wrap=munmap"
            "-Wl,--wrap=madvise" "-Wl,--wrap=mprotect" "-Wl,--wrap=pread")
        add_test(NAME mapped_index_file_test COMMAND mapped_index_file_test)
    endif()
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
    add_executable(krinon_backends_test tests/seed_search/krinon_backends.cpp)
    target_link_libraries(krinon_backends_test PRIVATE krinon_seed krinon_window krinon_input krinon_reference_service)
    if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
        target_link_options(krinon_backends_test PRIVATE -Wl,--wrap=madvise)
        target_compile_definitions(krinon_backends_test PRIVATE KRINON_TEST_WRAP_MADVISE=1)
    endif()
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
    add_executable(splice_scan_test tests/stitching/splice_scan.cpp)
    target_link_libraries(splice_scan_test PRIVATE krinon_stitching)
    add_test(NAME splice_scan COMMAND splice_scan_test)
    # Compile the same module without intrinsics to exercise portable fallback.
    add_executable(splice_scan_portable_test tests/stitching/splice_scan.cpp stitching/krinon_splice_scan.cpp)
    target_link_libraries(splice_scan_portable_test PRIVATE krinon_contracts)
    target_compile_definitions(splice_scan_portable_test PRIVATE KRINON_SPLICE_SCAN_DISABLE_AVX2=1)
    add_test(NAME splice_scan_portable COMMAND splice_scan_portable_test)
    foreach(mode scalar auto avx2 invalid)
        if(mode STREQUAL "avx2")
            add_test(NAME splice_scan_select_${mode} COMMAND splice_scan_test --selection-avx2)
        else()
            add_test(NAME splice_scan_select_${mode} COMMAND splice_scan_test --selection)
        endif()
        set_tests_properties(splice_scan_select_${mode} PROPERTIES ENVIRONMENT "KRINON_SPLICE_SCAN=${mode}")
        add_test(NAME splice_scan_portable_select_${mode} COMMAND splice_scan_portable_test --selection)
        set_tests_properties(splice_scan_portable_select_${mode} PROPERTIES ENVIRONMENT "KRINON_SPLICE_SCAN=${mode}")
    endforeach()
    set_tests_properties(splice_scan_select_invalid splice_scan_portable_select_invalid
        splice_scan_portable_select_avx2 PROPERTIES WILL_FAIL TRUE)
    # auto exercises AVX2 where supported and remains valid on other hosts.
    # krinon_dp contains the independent STAR transition/TailDomain oracles.
    foreach(mode scalar auto)
        add_test(NAME krinon_dp_splice_${mode} COMMAND krinon_dp_test)
        set_tests_properties(krinon_dp_splice_${mode} PROPERTIES ENVIRONMENT "KRINON_SPLICE_SCAN=${mode}")
        add_test(NAME se_stitch_workspace_splice_${mode} COMMAND se_stitch_workspace_test)
        set_tests_properties(se_stitch_workspace_splice_${mode} PROPERTIES ENVIRONMENT "KRINON_SPLICE_SCAN=${mode}")
    endforeach()
endif()

if(BUILD_TESTING)
    add_executable(packed_seed_text_test tests/seed_search/packed_seed_text.cpp)
    target_link_libraries(packed_seed_text_test PRIVATE krinon_seed)
    if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
        target_link_options(packed_seed_text_test PRIVATE -Wl,--wrap=madvise)
        target_compile_definitions(packed_seed_text_test PRIVATE KRINON_TEST_WRAP_MADVISE=1)
    endif()
    add_test(NAME packed_seed_text COMMAND packed_seed_text_test)
    add_executable(krinon_packed_test tests/seed_search/krinon_packed.cpp)
    target_link_libraries(krinon_packed_test PRIVATE krinon_seed krinon_input krinon_reference_service Threads::Threads)
    foreach(k 3 4 6)
        add_test(NAME krinon_packed_k${k} COMMAND krinon_packed_test ${k})
    endforeach()
    # Preserve the existing independent STAR oracle and exercise packed factory
    # delivery in that fixture as well as the direct native differential tests.
    add_test(NAME krinon_backends_packed COMMAND krinon_backends_test
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/star_rank_probe.fa
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/star_rank_probe.gtf)
    set_tests_properties(krinon_backends_packed PROPERTIES ENVIRONMENT "KRINON_SEED_GENOME=packed3")
endif()

if(BUILD_TESTING)
    add_executable(packed_seed_text_portable_test tests/seed_search/packed_seed_text.cpp seed_search/packed_seed_text.cpp)
    target_link_libraries(packed_seed_text_portable_test PRIVATE krinon_contracts)
    target_compile_definitions(packed_seed_text_portable_test PRIVATE KRINON_PACKED_PACKER_DISABLE_BMI2=1)
    add_test(NAME packed_seed_text_portable COMMAND packed_seed_text_portable_test)
endif()

if(BUILD_TESTING)
    add_executable(match_run_test tests/stitching/match_run.cpp)
    target_link_libraries(match_run_test PRIVATE krinon_stitching krinon_input)
    add_test(NAME match_run COMMAND match_run_test)
    foreach(mode scalar word invalid)
        add_test(NAME match_run_factory_${mode} COMMAND match_run_test --factory-selection)
        set_tests_properties(match_run_factory_${mode} PROPERTIES ENVIRONMENT "KRINON_MATCH_RUN=${mode}")
        add_test(NAME match_run_select_${mode} COMMAND match_run_test --selection)
        set_tests_properties(match_run_select_${mode} PROPERTIES ENVIRONMENT "KRINON_MATCH_RUN=${mode}")
    endforeach()
    set_tests_properties(match_run_select_invalid match_run_factory_invalid PROPERTIES WILL_FAIL TRUE)
    add_test(NAME match_run_select_empty COMMAND match_run_test --selection)
    set_tests_properties(match_run_select_empty PROPERTIES ENVIRONMENT "KRINON_MATCH_RUN=" WILL_FAIL TRUE)
    add_test(NAME match_run_word COMMAND match_run_test)
    set_tests_properties(match_run_word PROPERTIES ENVIRONMENT "KRINON_MATCH_RUN=word")
    add_test(NAME krinon_dp_match_word COMMAND krinon_dp_test)
    set_tests_properties(krinon_dp_match_word PROPERTIES ENVIRONMENT "KRINON_MATCH_RUN=word;KRINON_SPLICE_SCAN=avx2")
    add_test(NAME se_stitch_workspace_match_word COMMAND se_stitch_workspace_test)
    set_tests_properties(se_stitch_workspace_match_word PROPERTIES ENVIRONMENT "KRINON_MATCH_RUN=word;KRINON_SPLICE_SCAN=avx2")
endif()

if(BUILD_TESTING)
    add_test(NAME window_workspace_reuse_native COMMAND window_workspace_reuse native)
    add_test(NAME window_workspace_reuse_bitmap COMMAND window_workspace_reuse bitmap)
    add_executable(native_window_test tests/window/native_window.cpp)
    target_link_libraries(native_window_test PRIVATE krinon_backend_selection)
    add_test(NAME native_window COMMAND native_window_test)
endif()

if(BUILD_TESTING)
    add_executable(krinon_tail_test tests/seed_search/krinon_tail.cpp)
    target_link_libraries(krinon_tail_test PRIVATE krinon_backend_selection krinon_input krinon_reference_service Threads::Threads)
    foreach(k 3 4 6)
        add_test(NAME krinon_tail_k${k} COMMAND krinon_tail_test ${k})
    endforeach()
endif()

if(BUILD_TESTING)
    add_executable(krinon_fmd_test tests/seed_search/krinon_fmd.cpp)
    target_link_libraries(krinon_fmd_test PRIVATE krinon_backend_selection krinon_defaults krinon_input krinon_reference_service Threads::Threads)
    foreach(k 3 4 6)
        add_test(NAME krinon_fmd_k${k} COMMAND krinon_fmd_test ${k})
    endforeach()
endif()

if(BUILD_TESTING)
    add_executable(krinon_fmd_sa_test tests/seed_search/krinon_fmd_sa.cpp)
    target_link_libraries(krinon_fmd_sa_test PRIVATE krinon_seed)
    add_test(NAME krinon_fmd_sa COMMAND krinon_fmd_sa_test)
endif()

if(BUILD_TESTING)
    add_executable(krinon_fmd_jump_test tests/seed_search/krinon_fmd_jump.cpp)
    target_link_libraries(krinon_fmd_jump_test PRIVATE krinon_seed)
    add_test(NAME krinon_fmd_jump COMMAND krinon_fmd_jump_test)
endif()

if(BUILD_TESTING)
    add_executable(krinon_fmd_forward_test tests/seed_search/krinon_fmd_forward.cpp)
    target_link_libraries(krinon_fmd_forward_test PRIVATE krinon_seed)
    add_test(NAME krinon_fmd_forward COMMAND krinon_fmd_forward_test)
endif()

if(BUILD_TESTING)
    add_executable(candidate_reuse_test tests/pipeline/candidate_reuse.cpp)
    target_link_libraries(candidate_reuse_test PRIVATE krinon_single_pipeline krinon_input krinon_defaults Threads::Threads)
    add_test(NAME candidate_reuse COMMAND candidate_reuse_test)
endif()

if(BUILD_TESTING)
    add_executable(krinon_demand_test tests/stitching/krinon_demand.cpp)
    target_link_libraries(krinon_demand_test PRIVATE krinon_stitching krinon_input krinon_selection)
    add_test(NAME krinon_demand COMMAND krinon_demand_test)
endif()

if(BUILD_TESTING)
    add_executable(demand_boundaries_test tests/stitching/demand_boundaries.cpp)
    target_link_libraries(demand_boundaries_test PRIVATE krinon_stitching krinon_input krinon_defaults)
    add_test(NAME demand_boundaries COMMAND demand_boundaries_test)
endif()

if(BUILD_TESTING)
    add_executable(demand_workspace_test tests/stitching/demand_workspace.cpp)
    target_link_libraries(demand_workspace_test PRIVATE krinon_stitching krinon_input krinon_defaults)
    add_test(NAME demand_workspace COMMAND demand_workspace_test)
endif()

if(BUILD_TESTING)
    add_executable(full_unique_test tests/pipeline/full_unique.cpp)
    target_link_libraries(full_unique_test PRIVATE krinon_single_pipeline krinon_input krinon_defaults krinon_reference_service Threads::Threads)
    add_test(NAME full_unique COMMAND full_unique_test)
endif()

if(BUILD_TESTING)
    add_executable(resolved_reuse_test tests/pipeline/resolved_reuse.cpp)
    target_link_libraries(resolved_reuse_test PRIVATE krinon_single_pipeline krinon_input krinon_defaults Threads::Threads)
    add_test(NAME resolved_reuse COMMAND resolved_reuse_test)
endif()

if(BUILD_TESTING AND KRINON_ENABLE_PATH_SHAPE)
    add_executable(path_shape_test tests/stitching/path_shape.cpp)
    target_link_libraries(path_shape_test PRIVATE krinon_stitching krinon_input krinon_defaults Threads::Threads)
    add_test(NAME path_shape COMMAND path_shape_test)
endif()
if(BUILD_TESTING AND KRINON_ENABLE_PATH_SHAPE)
    add_executable(path_shape_legacy_test tests/stitching/path_shape_legacy.cpp)
    target_link_libraries(path_shape_legacy_test PRIVATE krinon_stitching krinon_input krinon_selection Threads::Threads)
    add_test(NAME path_shape_legacy COMMAND path_shape_legacy_test)
    add_executable(path_shape_pipeline_test tests/stitching/path_shape_pipeline.cpp)
    target_link_libraries(path_shape_pipeline_test PRIVATE krinon_single_pipeline krinon_input krinon_defaults krinon_reference_service Threads::Threads)
    add_test(NAME path_shape_pipeline COMMAND path_shape_pipeline_test)
endif()

if(BUILD_TESTING)
    add_executable(anchor_unique_test tests/pipeline/anchor_unique.cpp)
    target_link_libraries(anchor_unique_test PRIVATE krinon_single_pipeline krinon_input krinon_defaults krinon_reference_service Threads::Threads)
    add_test(NAME anchor_unique COMMAND anchor_unique_test)
endif()

if(BUILD_TESTING)
 add_executable(anchor_pair_test tests/pipeline/anchor_pair.cpp)
 target_link_libraries(anchor_pair_test PRIVATE krinon_single_pipeline krinon_input krinon_defaults krinon_reference_service Threads::Threads)
 add_test(NAME anchor_pair COMMAND anchor_pair_test)
endif()

if(BUILD_TESTING)
 add_executable(interleaved_search_test tests/pipeline/interleaved_search.cpp)
 target_link_libraries(interleaved_search_test PRIVATE krinon_single_pipeline krinon_input krinon_defaults krinon_reference_service Threads::Threads)
 add_test(NAME interleaved_search COMMAND interleaved_search_test)
endif()

if(BUILD_TESTING)
 add_executable(interleaved_batch_test tests/pipeline/interleaved_batch.cpp)
 target_link_libraries(interleaved_batch_test PRIVATE krinon_single_pipeline krinon_input krinon_defaults krinon_reference_service Threads::Threads)
 add_test(NAME interleaved_batch COMMAND interleaved_batch_test)
endif()

if(BUILD_TESTING)
 add_library(krinon_seed_events STATIC seed_search/krinon_search.cpp seed_search/anchor_pair.cpp seed_search/interleaved_lookup.cpp seed_search/interleaved_search.cpp)
 target_compile_definitions(krinon_seed_events PRIVATE KRINON_INTERLEAVE_TEST_EVENTS)
 target_link_libraries(krinon_seed_events PUBLIC krinon_sa_index)
 add_executable(interleaved_events_test tests/pipeline/interleaved_events.cpp)
 target_compile_definitions(interleaved_events_test PRIVATE KRINON_INTERLEAVE_TEST_EVENTS)
 target_link_libraries(interleaved_events_test PRIVATE krinon_seed_events krinon_single_pipeline krinon_input krinon_defaults krinon_reference_service Threads::Threads)
 add_test(NAME interleaved_events COMMAND interleaved_events_test)
endif()

if(BUILD_TESTING)
add_executable(compact_transition_test tests/stitching/compact_transition.cpp)
target_link_libraries(compact_transition_test PRIVATE krinon_stitching krinon_input)
add_test(NAME compact_transition COMMAND compact_transition_test)
foreach(pair IN ITEMS full_unique anchor_pair interleaved_batch)
    add_executable(compact_${pair}_test tests/pipeline/${pair}.cpp)
    target_compile_definitions(compact_${pair}_test PRIVATE KRINON_TEST_COMPACT=1)
    target_link_libraries(compact_${pair}_test PRIVATE krinon_single_pipeline krinon_input krinon_defaults krinon_reference_service Threads::Threads)
    add_test(NAME compact_${pair} COMMAND compact_${pair}_test)
endforeach()
endif()

if(BUILD_TESTING)
 add_executable(compact_dp_test tests/stitching/krinon_dp.cpp)
 target_compile_definitions(compact_dp_test PRIVATE KRINON_DP_COMPACT=1)
 target_link_libraries(compact_dp_test PRIVATE krinon_stitching krinon_input krinon_selection)
 add_test(NAME compact_dp COMMAND compact_dp_test)
endif()

if(BUILD_TESTING)
 add_executable(compact_direct_dp_test tests/stitching/krinon_dp.cpp)
 target_compile_definitions(compact_direct_dp_test PRIVATE KRINON_DP_DIRECT=1)
 target_link_libraries(compact_direct_dp_test PRIVATE krinon_stitching krinon_input krinon_selection)
 add_test(NAME compact_direct_dp COMMAND compact_direct_dp_test)
 foreach(pair IN ITEMS full_unique anchor_pair interleaved_batch)
  add_executable(compact_direct_${pair}_test tests/pipeline/${pair}.cpp)
  target_compile_definitions(compact_direct_${pair}_test PRIVATE KRINON_TEST_DIRECT=1)
  target_link_libraries(compact_direct_${pair}_test PRIVATE krinon_single_pipeline krinon_input krinon_defaults krinon_reference_service Threads::Threads)
  add_test(NAME compact_direct_${pair} COMMAND compact_direct_${pair}_test)
 endforeach()
endif()
