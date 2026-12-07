cmake_minimum_required(VERSION 3.20)
project(KrinonRefactored VERSION 0.1.0 LANGUAGES C CXX)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# The recursive stitching hot path crosses translation-unit boundaries.
# Release IPO lets the compiler optimize those calls while retaining a
# portable non-IPO build when the selected toolchain does not support it.
option(KRINON_ENABLE_RELEASE_IPO "Enable interprocedural optimization in Release" ON)
if(KRINON_ENABLE_RELEASE_IPO)
    include(CheckIPOSupported)
    check_ipo_supported(RESULT KRINON_IPO_SUPPORTED OUTPUT KRINON_IPO_ERROR
        LANGUAGES CXX)
    if(KRINON_IPO_SUPPORTED)
        set(CMAKE_INTERPROCEDURAL_OPTIMIZATION_RELEASE ON)
    else()
        message(STATUS "Release IPO unavailable: ${KRINON_IPO_ERROR}")
    endif()
endif()

include(CTest)
find_package(Threads REQUIRED)
find_package(OpenMP QUIET COMPONENTS C CXX)

# Third-party implementation is isolated from the index adapters.
add_library(krinon_libsais STATIC third_party/libsais/libsais.c third_party/libsais/libsais64.c)
set_target_properties(krinon_libsais PROPERTIES C_STANDARD 99 C_STANDARD_REQUIRED ON)
target_include_directories(krinon_libsais PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/third_party/libsais)
if(OpenMP_C_FOUND)
    target_compile_definitions(krinon_libsais PUBLIC LIBSAIS_OPENMP)
    target_link_libraries(krinon_libsais PUBLIC OpenMP::OpenMP_C)
endif()

add_library(krinon_contracts INTERFACE)
target_compile_features(krinon_contracts INTERFACE cxx_std_20)
target_include_directories(krinon_contracts INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>)

add_library(krinon_utils STATIC common/sha256.cpp common/file_identity.cpp)
target_link_libraries(krinon_utils PUBLIC krinon_contracts)
add_library(krinon_timing STATIC profiling/stage_progress.cpp)
target_link_libraries(krinon_timing PUBLIC krinon_contracts)

add_library(krinon_reference STATIC reference/genome.cpp reference/synthetic_junction.cpp)
target_link_libraries(krinon_reference PUBLIC krinon_utils Threads::Threads)
add_library(krinon_annotation STATIC annotation/gtf_loader.cpp
    annotation/table_writer.cpp annotation/junction_database.cpp)
target_link_libraries(krinon_annotation PUBLIC krinon_contracts)
add_library(krinon_reference_service STATIC runtime/reference_service.cpp)
target_link_libraries(krinon_reference_service PUBLIC krinon_reference krinon_annotation)

add_library(krinon_genomegenerate STATIC index/sais.cpp
    index/wide_suffix_array.cpp index/star_rank.cpp)
target_link_libraries(krinon_genomegenerate PUBLIC krinon_contracts krinon_libsais)
if(OpenMP_CXX_FOUND)
    target_link_libraries(krinon_genomegenerate PUBLIC OpenMP::OpenMP_CXX)
endif()
add_library(krinon_sa_index STATIC index/suffix_array_index.cpp
    index/packed_suffix_array.cpp index/star_prefix.cpp index/physical_sequence.cpp index/extension.cpp index/krinon_extension.cpp index/krinon_tail_extension.cpp index/krinon_fmd_extension.cpp index/krinon_fmd_jump_keys.cpp)
target_link_libraries(krinon_sa_index PUBLIC krinon_reference krinon_genomegenerate)

add_library(krinon_seed STATIC seed_search/star_search.cpp seed_search/sa_delivery.cpp seed_search/krinon_search.cpp seed_search/full_unique.cpp seed_search/anchor_unique.cpp seed_search/anchor_pair.cpp seed_search/splice_pair.cpp seed_search/splice_pair_projection.cpp seed_search/interleaved_lookup.cpp seed_search/interleaved_search.cpp seed_search/krinon_tail_search.cpp seed_search/krinon_fmd_search.cpp seed_search/krinon_fmd_sa.cpp seed_search/krinon_fmd_hybrid.cpp seed_search/krinon_fmd_jump.cpp seed_search/krinon_fmd_forward.cpp
    seed_search/packed_seed_text.cpp seed_search/krinon_packed_search.cpp)
target_link_libraries(krinon_seed PUBLIC krinon_sa_index)
add_library(krinon_window STATIC window/star_window.cpp window/krinon_window.cpp window/krinon_native_window.cpp)
target_link_libraries(krinon_window PUBLIC krinon_contracts)
add_library(krinon_stitching STATIC stitching/single_stitch.cpp stitching/paired_stitch.cpp
    stitching/extend_alignment.cpp stitching/blocks_overlap.cpp
    stitching/stitch_segments.cpp stitching/stitch_window.cpp
    stitching/krinon_stitch.cpp stitching/krinon_compact.cpp stitching/krinon_compact_transition.cpp stitching/krinon_compact_direct.cpp stitching/krinon_compact_direct_transition.cpp stitching/krinon_demand_stitch.cpp stitching/krinon_demand_bound.cpp stitching/krinon_transition.cpp stitching/krinon_bound.cpp
    stitching/krinon_splice_scan.cpp stitching/krinon_match_run.cpp)
option(KRINON_ENABLE_PATH_SHAPE "Enable explicit path shape diagnostic hooks" OFF)
if(KRINON_ENABLE_PATH_SHAPE)
    target_sources(krinon_stitching PRIVATE stitching/path_shape.cpp)
    target_compile_definitions(krinon_stitching PUBLIC KRINON_ENABLE_PATH_SHAPE=1)
else()
    target_compile_definitions(krinon_stitching PUBLIC KRINON_ENABLE_PATH_SHAPE=0)
endif()
target_link_libraries(krinon_stitching PUBLIC krinon_reference)
add_library(krinon_selection STATIC selection/star_select.cpp)
target_link_libraries(krinon_selection PUBLIC krinon_contracts)

add_library(krinon_input STATIC reads/dispatch.cpp reads/fastq.cpp reads/fastq_prepare.cpp)
target_link_libraries(krinon_input PUBLIC krinon_contracts)
add_library(krinon_sam STATIC sam/encode.cpp sam/star_single.cpp sam/star_paired.cpp)
target_link_libraries(krinon_sam PUBLIC krinon_contracts)
add_library(krinon_sj STATIC splice_junction/star_junction.cpp splice_junction/table_writer.cpp)
target_link_libraries(krinon_sj PUBLIC krinon_contracts)
add_library(krinon_stats STATIC statistics/star_statistics.cpp)
target_link_libraries(krinon_stats PUBLIC krinon_contracts)
add_library(krinon_output STATIC output/file_sink.cpp)
target_link_libraries(krinon_output PUBLIC krinon_sam krinon_stats)

add_library(krinon_single_mapping STATIC pipeline/single_end/mapping_composition.cpp pipeline/single_end/full_unique.cpp pipeline/single_end/anchor_unique.cpp pipeline/single_end/anchor_pair.cpp pipeline/single_end/splice_pair.cpp
    pipeline/single_end/candidate_reuse.cpp pipeline/single_end/candidate_reuse_codec.cpp)
target_link_libraries(krinon_single_mapping PUBLIC krinon_seed krinon_window krinon_stitching)
add_library(krinon_paired_mapping STATIC pipeline/paired_end/mapping_composition.cpp)
target_link_libraries(krinon_paired_mapping PUBLIC krinon_seed krinon_window krinon_stitching)
add_library(krinon_single_pipeline STATIC pipeline/single_end/pipeline.cpp pipeline/single_end/interleaved_pipeline.cpp
    pipeline/single_end/resolved_codec.cpp pipeline/single_end/resolved_table.cpp
    pipeline/single_end/resolved_effects.cpp pipeline/single_end/resolved_reuse.cpp)
target_link_libraries(krinon_single_pipeline PUBLIC krinon_single_mapping
    krinon_selection krinon_sam krinon_sj krinon_stats)
add_library(krinon_paired_pipeline STATIC pipeline/paired_end/pipeline.cpp)
target_link_libraries(krinon_paired_pipeline PUBLIC krinon_paired_mapping krinon_single_mapping
    krinon_selection krinon_sam krinon_sj krinon_stats)

add_library(krinon_parallel STATIC runtime/alignment_scheduler.cpp)
target_link_libraries(krinon_parallel PUBLIC krinon_input krinon_output
    krinon_sj krinon_stats Threads::Threads)
add_library(krinon_defaults STATIC runtime/defaults.cpp)
target_link_libraries(krinon_defaults PUBLIC krinon_contracts)
# Keep the established product entry libraries and command-line interfaces.
add_library(krinon_backend_selection STATIC runtime/mapping_backends.cpp)
target_link_libraries(krinon_backend_selection PUBLIC krinon_seed krinon_window krinon_stitching)
add_library(krinon_se STATIC runtime/single_runner.cpp runtime/single_alignment.cpp)
target_link_libraries(krinon_se PUBLIC krinon_backend_selection krinon_single_pipeline krinon_defaults krinon_parallel)
add_library(krinon_pe STATIC runtime/paired_runner.cpp runtime/paired_alignment.cpp)
target_link_libraries(krinon_pe PUBLIC krinon_backend_selection krinon_paired_pipeline krinon_defaults krinon_parallel)
add_library(krinon_runtime STATIC runtime/planner.cpp)
target_link_libraries(krinon_runtime PUBLIC krinon_se krinon_pe krinon_reference_service)

add_executable(krinon-refactored cli/main.cpp cli/genome_generate.cpp
    cli/align_single.cpp cli/align_paired.cpp cli/align_reads.cpp)
target_link_libraries(krinon-refactored PRIVATE krinon_runtime krinon_sa_index)

include(tools/CMakeLists.txt)
include(tests/CMakeLists.txt)

add_executable(mapping-stage-profile tools/trace/mapping_stage_profile.cpp)
target_link_libraries(mapping-stage-profile PRIVATE krinon_backend_selection krinon_defaults krinon_input krinon_parallel)

add_executable(candidate-reuse-shadow tools/trace/candidate_reuse_shadow.cpp)
target_link_libraries(candidate-reuse-shadow PRIVATE krinon_se)

add_executable(full-unique-shadow tools/trace/full_unique_shadow.cpp)
target_link_libraries(full-unique-shadow PRIVATE krinon_se)
add_executable(full-unique-stage tools/trace/full_unique_stage.cpp)
target_link_libraries(full-unique-stage PRIVATE krinon_se)

add_executable(resolved-reuse-run tools/trace/resolved_reuse_run.cpp)
target_link_libraries(resolved-reuse-run PRIVATE krinon_se)

if(KRINON_ENABLE_PATH_SHAPE)
add_executable(path-shape-run tools/trace/path_shape_run.cpp)
target_link_libraries(path-shape-run PRIVATE krinon_se)
endif()

add_executable(anchor-unique-shadow tools/trace/anchor_unique_shadow.cpp)
target_link_libraries(anchor-unique-shadow PRIVATE krinon_se)
add_executable(anchor-pair-shadow tools/trace/anchor_pair_shadow.cpp)
target_link_libraries(anchor-pair-shadow PRIVATE krinon_se)

if(BUILD_TESTING)
 add_executable(splice_pair_test tests/pipeline/splice_pair.cpp)
 target_link_libraries(splice_pair_test PRIVATE krinon_se krinon_reference_service)
 add_test(NAME splice_pair_test COMMAND splice_pair_test)
endif()

add_executable(splice-pair-shadow tools/trace/splice_pair_shadow.cpp)
target_link_libraries(splice-pair-shadow PRIVATE krinon_se)

if(BUILD_TESTING)
 add_executable(splice_shadow_test tests/pipeline/splice_shadow.cpp)
 target_link_libraries(splice_shadow_test PRIVATE krinon_se)
 add_test(NAME splice_shadow_test COMMAND splice_shadow_test)
endif()

# Fixed aggregate diagnostic only. OFF supplies no compile definition or source.
option(KRINON_ENABLE_FLANK_OBSERVER "Observe legacy finish repeated physical flanks" OFF)
if(KRINON_ENABLE_FLANK_OBSERVER)
 target_sources(krinon_stitching PRIVATE stitching/flank_observer.cpp)
 target_compile_definitions(krinon_stitching PUBLIC KRINON_ENABLE_FLANK_OBSERVER=1)
 add_executable(flank-profile-run tools/trace/flank_profile_run.cpp)
 target_link_libraries(flank-profile-run PRIVATE krinon_se)
 if(BUILD_TESTING)
  add_executable(flank_observer_test tests/stitching/flank_observer.cpp)
  target_link_libraries(flank_observer_test PRIVATE krinon_se krinon_reference_service)
  add_test(NAME flank_observer_test COMMAND flank_observer_test)
  add_executable(flank_dp_test tests/stitching/flank_dp.cpp)
  target_link_libraries(flank_dp_test PRIVATE krinon_se)
  add_test(NAME flank_dp_test COMMAND flank_dp_test)
 endif()
endif()
