# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
# Copyright (c) 2025, Davide Stocco and Enrico Bertolazzi.                                        #
#                                                                                                 #
# The Sandals project is distributed under the BSD 2-Clause License.                              #
#                                                                                                 #
# Davide Stocco                                                                 Enrico Bertolazzi #
# University of Trento                                                       University of Trento #
# e-mail: davide.stocco@unitn.it                               e-mail: enrico.bertolazzi@unitn.it #
# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #

include(SandalsGTest)
include(SandalsRoot)

# file(GLOB_RECURSE TABLEAU_TESTS "${CMAKE_CURRENT_SOURCE_DIR}/Tableau/test_*.cc")
# add_executable(test_tableau ${TABLEAU_TESTS})
# target_link_libraries(test_tableau PRIVATE Sandals GTest::gtest)

# file(GLOB_RECURSE SYSTEM_TESTS "${CMAKE_CURRENT_SOURCE_DIR}/System/test_*.cc")
# add_executable(test_system ${SYSTEM_TESTS})
# include_directories(${CMAKE_CURRENT_SOURCE_DIR}/DynamicSystems)
# target_link_libraries(test_system PRIVATE Sandals GTest::gtest ROOT::Core ROOT::Gpad)

# file(GLOB_RECURSE ORDER_TESTS "${CMAKE_CURRENT_SOURCE_DIR}/Order/test_*.cc")
# add_executable(test_order ${ORDER_TESTS})
# include_directories(${CMAKE_CURRENT_SOURCE_DIR}/DynamicSystems)
# target_link_libraries(test_order PRIVATE Sandals GTest::gtest)

file(GLOB_RECURSE PROBLEM_TESTS "${CMAKE_CURRENT_SOURCE_DIR}/Problem/test_*.cc")
add_executable(test_problem ${PROBLEM_TESTS})
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/DynamicSystems)
target_link_libraries(test_problem PRIVATE Sandals GTest::gtest ROOT::Core ROOT::Gpad)

file(GLOB_RECURSE SENSITIVITY_TESTS "${CMAKE_CURRENT_SOURCE_DIR}/Sensitivity/test_*.cc")
add_executable(test_sensitivity ${SENSITIVITY_TESTS})
target_link_libraries(test_sensitivity PRIVATE Sandals GTest::gtest)
add_test(NAME test_sensitivity COMMAND test_sensitivity)

file(GLOB_RECURSE PROJECTION_TESTS "${CMAKE_CURRENT_SOURCE_DIR}/Projection/test_*.cc")
add_executable(test_projection ${PROJECTION_TESTS})
target_link_libraries(test_projection PRIVATE Sandals GTest::gtest)
add_test(NAME test_projection COMMAND test_projection)

file(GLOB_RECURSE HESSIAN_TESTS "${CMAKE_CURRENT_SOURCE_DIR}/Hessian/test_*.cc")
add_executable(test_hessian ${HESSIAN_TESTS})
target_link_libraries(test_hessian PRIVATE Sandals GTest::gtest)
add_test(NAME test_hessian COMMAND test_hessian)

file(GLOB_RECURSE SHOOTING_TESTS "${CMAKE_CURRENT_SOURCE_DIR}/Shooting/test_*.cc")
add_executable(test_shooting ${SHOOTING_TESTS})
target_link_libraries(test_shooting PRIVATE Sandals GTest::gtest)
add_test(NAME test_shooting COMMAND test_shooting)

add_executable(test_collocation ${CMAKE_CURRENT_SOURCE_DIR}/OptimalControl/test_collocation.cc)
target_include_directories(test_collocation PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/OptimalControl)
target_link_libraries(test_collocation PRIVATE Sandals GTest::gtest)
add_test(NAME test_collocation COMMAND test_collocation)

if(TARGET Sandals::Ipopt)
  add_executable(test_ipopt ${CMAKE_CURRENT_SOURCE_DIR}/OptimalControl/test_ipopt.cc)
  target_include_directories(test_ipopt PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/OptimalControl)
  target_link_libraries(test_ipopt PRIVATE Sandals::Ipopt GTest::gtest)
  add_test(NAME test_ipopt COMMAND test_ipopt WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
endif()


add_executable(test_multiple_shooting ${CMAKE_CURRENT_SOURCE_DIR}/OptimalControl/test_multiple_shooting.cc)
target_include_directories(test_multiple_shooting PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/OptimalControl)
target_link_libraries(test_multiple_shooting PRIVATE Sandals GTest::gtest)
add_test(NAME test_multiple_shooting COMMAND test_multiple_shooting)

if(TARGET Sandals::CppAD)
  add_executable(test_autodiff ${CMAKE_CURRENT_SOURCE_DIR}/OptimalControl/test_autodiff.cc)
  target_include_directories(test_autodiff PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/OptimalControl)
  target_link_libraries(test_autodiff PRIVATE Sandals::CppAD GTest::gtest)
  add_test(NAME test_autodiff COMMAND test_autodiff)
endif()

if(TARGET Sandals::CppAD AND TARGET Sandals::Ipopt)
  add_executable(test_dae_ocp ${CMAKE_CURRENT_SOURCE_DIR}/OptimalControl/test_dae_ocp.cc)
  target_include_directories(test_dae_ocp PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/OptimalControl)
  target_link_libraries(test_dae_ocp PRIVATE Sandals::CppAD Sandals::Ipopt GTest::gtest)
  # The recorded CppAD functions are about 30 times slower without optimization: optimize this test
  # target also in Debug builds (the assertions stay enabled)
  target_compile_options(test_dae_ocp PRIVATE $<$<CONFIG:Debug>:-O2>)
  add_test(NAME test_dae_ocp COMMAND test_dae_ocp)
endif()

if(TARGET Sandals::CppAD AND TARGET Sandals::Ipopt)
  add_executable(test_hard_ocp ${CMAKE_CURRENT_SOURCE_DIR}/OptimalControl/test_hard_ocp.cc)
  target_include_directories(test_hard_ocp PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/OptimalControl)
  target_link_libraries(test_hard_ocp PRIVATE Sandals::CppAD Sandals::Ipopt GTest::gtest)
  target_compile_options(test_hard_ocp PRIVATE $<$<CONFIG:Debug>:-O2>)
  add_test(NAME test_hard_ocp COMMAND test_hard_ocp)
endif()

# The examples of Gerdts' book: one test executable per domain
if(TARGET Sandals::CppAD AND TARGET Sandals::Ipopt)
  foreach(GERDTS_TEST academic mechanical applications)
    set(GERDTS_TARGET test_gerdts_${GERDTS_TEST})
    add_executable(${GERDTS_TARGET} ${CMAKE_CURRENT_SOURCE_DIR}/OptimalControl/${GERDTS_TARGET}.cc)
    target_include_directories(${GERDTS_TARGET} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/OptimalControl)
    target_link_libraries(${GERDTS_TARGET} PRIVATE Sandals::CppAD Sandals::Ipopt GTest::gtest)
    target_compile_options(${GERDTS_TARGET} PRIVATE $<$<CONFIG:Debug>:-O2>)
    add_test(NAME ${GERDTS_TARGET} COMMAND ${GERDTS_TARGET})
  endforeach()
endif()

if(TARGET Sandals::CppAD AND TARGET Sandals::Ipopt)
  add_executable(test_derivative_checker ${CMAKE_CURRENT_SOURCE_DIR}/OptimalControl/test_derivative_checker.cc)
  target_include_directories(test_derivative_checker PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/OptimalControl)
  target_link_libraries(test_derivative_checker PRIVATE Sandals::CppAD Sandals::Ipopt GTest::gtest)
  target_compile_options(test_derivative_checker PRIVATE $<$<CONFIG:Debug>:-O2>)
  add_test(NAME test_derivative_checker COMMAND test_derivative_checker WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
endif()

# Convenience targets (listed by `make help` in the build directory):
#   run_<test>   builds and runs one test executable (from the tests build directory)
#   build_tests  builds all the test executables
#   check        builds all the test executables and runs them through ctest
get_directory_property(SANDALS_TEST_NAMES TESTS)
set(SANDALS_TEST_TARGETS test_problem)
foreach(SANDALS_TEST IN LISTS SANDALS_TEST_NAMES)
  list(APPEND SANDALS_TEST_TARGETS ${SANDALS_TEST})
endforeach()
foreach(SANDALS_TEST IN LISTS SANDALS_TEST_TARGETS)
  add_custom_target(run_${SANDALS_TEST}
    COMMAND ${SANDALS_TEST}
    DEPENDS ${SANDALS_TEST}
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    COMMENT "Running ${SANDALS_TEST}"
    USES_TERMINAL
  )
endforeach()
add_custom_target(build_tests DEPENDS ${SANDALS_TEST_TARGETS})
add_custom_target(check
  COMMAND ${CMAKE_CTEST_COMMAND} --output-on-failure
  DEPENDS ${SANDALS_TEST_TARGETS}
  WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
  USES_TERMINAL
)
set(SANDALS_TEST_TARGETS ${SANDALS_TEST_TARGETS} PARENT_SCOPE)
