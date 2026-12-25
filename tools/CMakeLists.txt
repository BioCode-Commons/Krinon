# Diagnostic executables remain available with BUILD_TESTING=OFF.
add_executable(compare-genome-indices tests/integration/compare_index.cpp)
target_link_libraries(compare-genome-indices PRIVATE krinon_sa_index)

add_executable(seed-trace tools/trace/seed_trace.cpp)
target_link_libraries(seed-trace PRIVATE krinon_seed krinon_timing)

add_executable(stitch-trace tools/trace/stitch_trace.cpp)
target_link_libraries(stitch-trace PRIVATE krinon_single_mapping krinon_timing krinon_backend_selection)

add_executable(paired-stitch-trace tools/trace/paired_stitch_trace.cpp)
target_link_libraries(paired-stitch-trace PRIVATE krinon_paired_mapping krinon_timing krinon_backend_selection)

add_executable(window-trace tools/trace/window_trace.cpp)
target_link_libraries(window-trace PRIVATE krinon_backend_selection)

add_executable(se-sam-trace tools/trace/se_sam_trace.cpp)
target_link_libraries(se-sam-trace PRIVATE krinon_se)


add_executable(krinon-build-search-extension tools/build_search_extension.cpp)
target_link_libraries(krinon-build-search-extension PRIVATE krinon_sa_index)

# Offline benchmark validation; not linked into the aligner or stage modules.
add_executable(compare-sam-fragments tools/benchmark/compare_sam_fragments.cpp)
target_link_libraries(compare-sam-fragments PRIVATE krinon_contracts)

add_library(krinon_seed_index_builder STATIC tools/seed_index_builder.cpp)
target_link_libraries(krinon_seed_index_builder PUBLIC krinon_sa_index Threads::Threads)
add_executable(krinon-build-seed-index tools/build_seed_index.cpp)
target_link_libraries(krinon-build-seed-index PRIVATE krinon_seed_index_builder)

add_executable(mapping-stage-profile tools/trace/mapping_stage_profile.cpp)
target_link_libraries(mapping-stage-profile PRIVATE krinon_backend_selection krinon_defaults krinon_input krinon_parallel)
