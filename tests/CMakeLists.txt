include(GoogleTest)

function(levin_add_test name label source)
  add_executable(${name} ${source})
  target_link_libraries(${name}
    PRIVATE
      LevinLib::levin
      GTest::gtest_main)
  set_tests_properties_target(${name} "${label}")
endfunction()

function(set_tests_properties_target name labels)
  gtest_discover_tests(${name} PROPERTIES LABELS "${labels}")
endfunction()

levin_add_test(levin_intersections_tests intersections test_intersections.cpp)

levin_add_test(levin_math_tests math test_math.cpp)
target_include_directories(levin_math_tests
  PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../src/Internal)

levin_add_test(levin_pairs_tests pairs test_pairs.cpp)

levin_add_test(levin_uv_trimming_tests uv_trimming test_uv_trimming.cpp)
target_include_directories(levin_uv_trimming_tests
  PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../src/Internal)

levin_add_test(levin_partial_uv_tests partial_uv test_partial_uv.cpp)
target_include_directories(levin_partial_uv_tests
  PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../src/Internal)

levin_add_test(levin_nurbs_tests nurbs test_nurbs.cpp)

levin_add_test(levin_serialization_tests serialization test_serialization.cpp)

find_package(Threads QUIET)

levin_add_test(levin_robustness_tests "robustness;concurrency" test_robustness.cpp)
target_link_libraries(levin_robustness_tests PRIVATE Threads::Threads)

levin_add_test(levin_sampling_tests sampling test_sampling.cpp)

levin_add_test(levin_metamorphic_tests metamorphic test_metamorphic.cpp)

levin_add_test(levin_precision_tests precision test_precision.cpp)
