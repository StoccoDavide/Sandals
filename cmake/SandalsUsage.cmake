# Target `usage` (listed by `make help` in the build directory): prints how to build and run the
# tests from this build directory. The built-in `help` target of the Makefile generator cannot be
# replaced, so the instructions live here and in the Makefile at the root of the repository.

set(SANDALS_USAGE_FILE "${CMAKE_BINARY_DIR}/SandalsUsage.txt")

if(SANDALS_BUILD_TESTS)
  string(REPLACE ";" "\n    " SANDALS_USAGE_TESTS "${SANDALS_TEST_TARGETS}")
  set(SANDALS_USAGE_TEXT
"Sandals build directory: ${CMAKE_BINARY_DIR}  (build type: ${CMAKE_BUILD_TYPE})

  cmake --build . --target build_tests --parallel   build all the tests
  cmake --build . --target check                    build and run all the tests (ctest)
  cmake --build . --target run_<test>               build and run one test, e.g. run_test_collocation
  ctest --output-on-failure -R <regex>              run the tests whose name matches <regex>
  ./tests/<test> --gtest_filter='<Suite>.<Case>'    run selected cases of one test
  ./tests/<test> --gtest_list_tests                 list the cases of one test

  (with the Makefile generator `make <target>` works as well, e.g. `make check`)

Test executables:
    ${SANDALS_USAGE_TESTS}
")
else()
  set(SANDALS_USAGE_TEXT
"Sandals build directory: ${CMAKE_BINARY_DIR}

  The tests are disabled. Enable them and reconfigure:
    cmake -DSANDALS_BUILD_TESTS=ON .
  or, from the root of the repository, use `make help`.
")
endif()

file(WRITE "${SANDALS_USAGE_FILE}" "${SANDALS_USAGE_TEXT}")

add_custom_target(usage
  COMMAND ${CMAKE_COMMAND} -E cat "${SANDALS_USAGE_FILE}"
  VERBATIM
)

if(SANDALS_BUILD_TESTS)
  message(STATUS "Sandals: tests enabled; `make usage` (or `cmake --build . --target usage`) lists the commands")
else()
  message(STATUS "Sandals: tests disabled (-DSANDALS_BUILD_TESTS=ON to enable); `make usage` lists the commands")
endif()
