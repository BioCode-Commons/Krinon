cmake_minimum_required(VERSION 3.20)
project(KrinonRefactored VERSION 0.1.0 LANGUAGES C CXX)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Release is the default for a single-configuration build. An explicit selection takes precedence.
if(NOT CMAKE_CONFIGURATION_TYPES AND NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build configuration" FORCE)
    set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS Debug Release RelWithDebInfo MinSizeRel)
elseif(CMAKE_GENERATOR STREQUAL "Ninja Multi-Config" AND "Release" IN_LIST CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_DEFAULT_BUILD_TYPE Release CACHE STRING "Default Ninja configuration")
endif()

option(KRINON_ENABLE_RELEASE_IPO "Enable interprocedural optimization in Release" OFF)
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
find_package(ZLIB REQUIRED)
find_package(OpenMP QUIET COMPONENTS C CXX)

# Third-party implementation is isolated from the index adapters.
add_library(krinon_libsais STATIC third_party/libsais/libsais.c third_party/libsais/libsais64.c)
set_target_properties(krinon_libsais PROPERTIES C_STANDARD 99 C_STANDARD_REQUIRED ON)
target_include_directories(krinon_libsais PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/third_party/libsais)
if(OpenMP_C_FOUND)
    target_compile_definitions(krinon_libsais PUBLIC LIBSAIS_OPENMP)
    target_link_libraries(krinon_libsais PUBLIC OpenMP::OpenMP_C)
endif()

# Common headers, build options and support libraries
add_library(krinon_contracts INTERFACE)
target_compile_features(krinon_contracts INTERFACE cxx_std_20)
option(KRINON_SMALL_SAMPLES "Keep four bases per compact search sample to reduce memory use" OFF)
if(KRINON_SMALL_SAMPLES)
    target_compile_definitions(krinon_contracts INTERFACE KRINON_SMALL_SAMPLES)
endif()
target_include_directories(krinon_contracts INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>)

add_library(krinon_utils STATIC common/sha256.cpp common/file_identity.cpp)
target_link_libraries(krinon_utils PUBLIC krinon_contracts)
add_library(krinon_timing STATIC profiling/stage_progress.cpp)
target_link_libraries(krinon_timing PUBLIC krinon_contracts)

# Reference construction, annotation and searchable indices
add_library(krinon_reference STATIC reference/genome.cpp reference/synthetic_junction.cpp)
target_link_libraries(krinon_reference PUBLIC krinon_utils Threads::Threads)
add_library(krinon_annotation STATIC annotation/chain.cpp annotation/gtf_loader.cpp annotation/junction_file.cpp
    annotation/table_writer.cpp annotation/transform.cpp annotation/junction_database.cpp)
target_link_libraries(krinon_annotation PUBLIC krinon_contracts)
add_library(krinon_reference_service STATIC runtime/reference_service.cpp)
target_link_libraries(krinon_reference_service PUBLIC krinon_reference krinon_annotation)

add_library(krinon_genomegenerate STATIC index/sais.cpp
    index/wide_suffix_array.cpp index/star_rank.cpp)
target_link_libraries(krinon_genomegenerate PUBLIC krinon_contracts krinon_libsais)
if(OpenMP_CXX_FOUND)
    target_link_libraries(krinon_genomegenerate PUBLIC OpenMP::OpenMP_CXX)
endif()
add_library(krinon_sa_index STATIC
    index/suffix_array_index.cpp index/junction_insert.cpp index/junction_search.cpp
    index/packed_suffix_array.cpp index/sparse_uniqueness.cpp index/star_prefix.cpp
    index/physical_sequence.cpp index/extension.cpp index/krinon_extension.cpp)
target_link_libraries(krinon_sa_index PUBLIC krinon_reference krinon_genomegenerate)

# Mapping algorithms
add_library(krinon_seed STATIC seed_search/star_search.cpp seed_search/sa_delivery.cpp seed_search/krinon_search.cpp)
target_link_libraries(krinon_seed PUBLIC krinon_sa_index)
add_library(krinon_window STATIC window/star_window.cpp window/krinon_window.cpp)
target_link_libraries(krinon_window PUBLIC krinon_contracts)
add_library(krinon_stitching STATIC stitching/star_stitch.cpp
    stitching/extend_alignment.cpp stitching/blocks_overlap.cpp
    stitching/stitch_segments.cpp stitching/stitch_window.cpp
    stitching/krinon_stitch.cpp stitching/krinon_transition.cpp stitching/krinon_bound.cpp)
target_link_libraries(krinon_stitching PUBLIC krinon_reference)
add_library(krinon_selection STATIC selection/star_select.cpp)
target_link_libraries(krinon_selection PUBLIC krinon_contracts)

# Input, projection, reductions and output
add_library(krinon_bam_input STATIC bam/reader.cpp)
target_link_libraries(krinon_bam_input PUBLIC krinon_contracts PRIVATE ZLIB::ZLIB Threads::Threads)
add_library(krinon_input STATIC
    reads/batch_limits.cpp reads/alignment_input.cpp reads/dispatch.cpp
    reads/fastq.cpp reads/fastq_prepare.cpp reads/clip.cpp reads/stream.cpp)
target_link_libraries(krinon_input PUBLIC krinon_contracts)
add_library(krinon_sam STATIC sam/attributes.cpp sam/original_coordinates.cpp sam/variants.cpp sam/encode.cpp sam/star_single.cpp sam/star_paired.cpp)
target_link_libraries(krinon_sam PUBLIC krinon_contracts)
add_library(krinon_chimeric STATIC chimeric/junction.cpp chimeric/search.cpp chimeric/detector.cpp
    chimeric/records.cpp chimeric/segments.cpp)
target_link_libraries(krinon_chimeric PUBLIC krinon_contracts krinon_sam)
add_library(krinon_sj STATIC splice_junction/star_junction.cpp splice_junction/table_writer.cpp)
target_link_libraries(krinon_sj PUBLIC krinon_contracts)
add_library(krinon_stats STATIC statistics/star_statistics.cpp)
target_link_libraries(krinon_stats PUBLIC krinon_contracts)
target_link_libraries(krinon_input PRIVATE krinon_bam_input ZLIB::ZLIB Threads::Threads)
option(KRINON_LEGACY_STREAM_INPUT "Use the previous serial stream parser" OFF)
option(KRINON_ENABLE_RAPIDGZIP "Use rapidgzip when available for parallel gzip decoding" ON)
option(KRINON_ENABLE_ISAL "Use ISA-L when available for native gzip input" OFF)
if(KRINON_LEGACY_STREAM_INPUT)
    target_compile_definitions(krinon_input PRIVATE KRINON_LEGACY_STREAM_INPUT)
else()
    target_sources(krinon_input PRIVATE reads/parallel_stream.cpp reads/stream_input.cpp)
    if(KRINON_ENABLE_RAPIDGZIP)
        find_path(KRINON_RAPIDGZIP_INCLUDE_DIR rapidgzip/ParallelGzipReader.hpp)
        if(NOT KRINON_RAPIDGZIP_INCLUDE_DIR STREQUAL KRINON_RAPIDGZIP_CHECKED_DIR OR
           NOT EXISTS "${KRINON_RAPIDGZIP_INCLUDE_DIR}/rapidgzip/ParallelGzipReader.hpp")
            unset(KRINON_RAPIDGZIP_SUPPORTED CACHE)
            set(KRINON_RAPIDGZIP_CHECKED_DIR "${KRINON_RAPIDGZIP_INCLUDE_DIR}" CACHE INTERNAL "Last tested rapidgzip headers")
        endif()
        if(EXISTS "${KRINON_RAPIDGZIP_INCLUDE_DIR}/rapidgzip/ParallelGzipReader.hpp")
            # Probe the C++ reader and checksum API together. Some releases require extra headers.
            include(CheckCXXSourceCompiles)
            function(krinon_check_rapidgzip)
                set(CMAKE_CXX_STANDARD 20)
                set(CMAKE_REQUIRED_INCLUDES "${KRINON_RAPIDGZIP_INCLUDE_DIR}")
                set(CMAKE_REQUIRED_DEFINITIONS -DLIBRAPIDARCHIVE_WITH_ZLIB)
                set(CMAKE_REQUIRED_LIBRARIES ZLIB::ZLIB Threads::Threads)
                check_cxx_source_compiles([=[
                    #include <filereader/Standard.hpp>
                    #include <rapidgzip/ParallelGzipReader.hpp>
                    int main(int, char** argv) {
                        rapidgzip::ParallelGzipReader<> reader(
                            std::make_unique<rapidgzip::StandardFileReader>(argv[0]), 2, 1u << 20);
                        reader.setKeepIndex(false);
                        reader.setCRC32Enabled(true);
                        reader.read([](const auto& chunk, size_t pos, size_t n) {
                            (void)chunk->encodedOffsetInBits;
                            (void)chunk->encodedEndOffsetInBits;
                            for (const auto& f : chunk->footers) (void)f.blockBoundary.encodedOffset;
                            rapidgzip::deflate::DecodedData::Iterator it(*chunk, pos, n);
                        }, 1024);
                    }
                ]=] KRINON_RAPIDGZIP_SUPPORTED)
            endfunction()
            krinon_check_rapidgzip()
        endif()
        if(KRINON_RAPIDGZIP_INCLUDE_DIR AND KRINON_RAPIDGZIP_SUPPORTED)
            target_include_directories(krinon_input SYSTEM PRIVATE "${KRINON_RAPIDGZIP_INCLUDE_DIR}")
            target_compile_definitions(krinon_input PRIVATE KRINON_HAVE_RAPIDGZIP LIBRAPIDARCHIVE_WITH_ZLIB)
            message(STATUS "Parallel gzip input: rapidgzip")
        else()
            message(STATUS "Compatible rapidgzip headers not found, using one decoder per file")
        endif()
    endif()
    if(KRINON_ENABLE_ISAL)
        find_path(KRINON_ISAL_INCLUDE_DIR isa-l/igzip_lib.h)
        find_library(KRINON_ISAL_LIBRARY NAMES isal)
        if(KRINON_ISAL_INCLUDE_DIR AND KRINON_ISAL_LIBRARY)
            target_include_directories(krinon_input PRIVATE ${KRINON_ISAL_INCLUDE_DIR})
            target_link_libraries(krinon_input PRIVATE ${KRINON_ISAL_LIBRARY})
            target_compile_definitions(krinon_input PRIVATE KRINON_HAVE_ISAL)
            message(STATUS "Native gzip input: ISA-L")
        else()
            message(STATUS "ISA-L not found, using zlib for native gzip input")
        endif()
    endif()
endif()
add_library(krinon_output STATIC output/file_sink.cpp output/stream_sink.cpp
    output/bam_sink.cpp output/bam_codec.cpp output/bgzf.cpp output/bam_sort.cpp)
target_link_libraries(krinon_output PRIVATE ZLIB::ZLIB Threads::Threads)
target_link_libraries(krinon_output PUBLIC krinon_sam krinon_stats)

# Per-fragment composition for each read layout
add_library(krinon_single_mapping STATIC pipeline/single_end/mapping_composition.cpp pipeline/single_end/anchor_pair.cpp)
target_link_libraries(krinon_single_mapping PUBLIC krinon_seed krinon_window krinon_stitching)
add_library(krinon_paired_mapping STATIC pipeline/paired_end/mapping_composition.cpp)
target_link_libraries(krinon_paired_mapping PUBLIC krinon_seed krinon_window krinon_stitching)
add_library(krinon_single_pipeline STATIC pipeline/single_end/pipeline.cpp
    pipeline/single_end/resolved_codec.cpp)
target_link_libraries(krinon_single_pipeline PUBLIC krinon_single_mapping
    krinon_selection krinon_sam krinon_sj krinon_stats krinon_chimeric)
add_library(krinon_paired_pipeline STATIC pipeline/paired_end/pipeline.cpp
    pipeline/paired_end/star_overlap.cpp)
target_link_libraries(krinon_paired_pipeline PUBLIC krinon_paired_mapping krinon_single_mapping
    krinon_selection krinon_sam krinon_sj krinon_stats krinon_chimeric)

# Quantification and parallel execution
add_library(krinon_quantification STATIC quantification/gene_counts.cpp quantification/transcript_index.cpp
    quantification/transcript_velocity.cpp)
target_link_libraries(krinon_quantification PUBLIC krinon_sam krinon_stats)
add_library(krinon_parallel STATIC runtime/alignment_scheduler.cpp runtime/deferred_reads.cpp runtime/quant_sink.cpp
    runtime/transcript_writer.cpp runtime/sam_sink.cpp runtime/variant_mapping.cpp)
add_library(krinon_solo STATIC
    solo/barcode.cpp solo/complex.cpp solo/umi.cpp solo/multimappers.cpp
    solo/cell_stats.cpp solo/matrix.cpp solo/processor.cpp solo/cells.cpp
    solo/load_matrix.cpp solo/read_tags.cpp solo/junctions.cpp solo/velocity.cpp
    solo/smartseq.cpp solo/transcript_3p.cpp)
target_link_libraries(krinon_solo PUBLIC krinon_quantification Threads::Threads)
target_link_libraries(krinon_parallel PUBLIC krinon_quantification krinon_solo)
target_link_libraries(krinon_parallel PUBLIC krinon_input krinon_output
    krinon_sj krinon_stats Threads::Threads)
add_library(krinon_defaults STATIC runtime/defaults.cpp)
target_link_libraries(krinon_defaults PUBLIC krinon_contracts)
# Keep the established product entry libraries and command-line interfaces.
add_library(krinon_backend_selection STATIC runtime/mapping_backends.cpp)
target_link_libraries(krinon_backend_selection PUBLIC krinon_seed krinon_window krinon_stitching)
add_library(krinon_junction_insert STATIC runtime/two_pass.cpp)
target_link_libraries(krinon_junction_insert PUBLIC krinon_annotation krinon_sa_index)
add_library(krinon_se STATIC runtime/single_runner.cpp runtime/single_alignment.cpp runtime/single_profile.cpp)
target_link_libraries(krinon_se PUBLIC krinon_junction_insert krinon_backend_selection krinon_single_pipeline krinon_defaults krinon_parallel)
add_library(krinon_pe STATIC runtime/paired_runner.cpp runtime/paired_alignment.cpp)
target_link_libraries(krinon_pe PUBLIC krinon_junction_insert krinon_backend_selection krinon_paired_pipeline krinon_defaults krinon_parallel)
add_library(krinon_runtime STATIC runtime/planner.cpp)
target_link_libraries(krinon_runtime PUBLIC krinon_se krinon_pe krinon_reference_service)

add_library(krinon_bam STATIC bam/signal.cpp bam/duplicates.cpp)
target_link_libraries(krinon_bam PUBLIC krinon_output PRIVATE krinon_bam_input Threads::Threads ZLIB::ZLIB)

add_executable(krinon-refactored cli/main.cpp cli/genome_generate.cpp cli/bam_options.cpp
    cli/parameters.cpp cli/lift_over.cpp
    cli/align_single.cpp cli/align_paired.cpp cli/align_reads.cpp cli/genome_load.cpp cli/solo.cpp cli/sam_options.cpp cli/input_options.cpp cli/align_options.cpp cli/clip_options.cpp)
target_link_libraries(krinon-refactored PRIVATE krinon_runtime krinon_sa_index krinon_bam)

include(tools/CMakeLists.txt)
if(BUILD_TESTING)
    include(tests/CMakeLists.txt)
endif()
