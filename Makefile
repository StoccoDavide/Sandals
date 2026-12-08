# Developer shortcuts around CMake. Run `make help` (or just `make`) for the list of commands.
#
# Variables (override on the command line, e.g. `make check BUILD_TYPE=Debug`):
#   BUILD_DIR   build directory                      (default: build)
#   BUILD_TYPE  Release | Debug | RelWithDebInfo     (default: Release)
#   JOBS        parallel compile jobs                (default: number of CPUs)
#   T           test executable for `run`, e.g. T=test_collocation
#   ARGS        arguments passed to the test, e.g. ARGS="--gtest_filter='Collocation.*'"
#   R           regex of the ctest names for `ctest`, e.g. R=gerdts
#   CMAKE_ARGS  extra arguments for the configure step, e.g. CMAKE_ARGS=-DSANDALS_ENABLE_IPOPT=OFF

BUILD_DIR  ?= build
BUILD_TYPE ?= Release
JOBS       ?= $(shell getconf _NPROCESSORS_ONLN 2>/dev/null || echo 4)
T          ?=
ARGS       ?=
R          ?=
CMAKE_ARGS ?=

CMAKE ?= cmake
CTEST ?= ctest

.DEFAULT_GOAL := help
.PHONY: help configure build build_tests check ctest list run cases usage clean

help:
	@echo "Sandals: developer commands (run from the root of the repository)"
	@echo ""
	@echo "  make configure                  configure $(BUILD_DIR)/ with the tests enabled ($(BUILD_TYPE))"
	@echo "  make build_tests                configure if needed and compile all the tests"
	@echo "  make check                      compile and run all the tests (ctest --output-on-failure)"
	@echo "  make ctest R=<regex>            run only the tests whose name matches <regex>"
	@echo "  make list                       list the tests known to ctest"
	@echo "  make run T=<test> [ARGS=...]    compile and run one test executable"
	@echo "                                  e.g. make run T=test_collocation ARGS=\"--gtest_filter='*Bryson*'\""
	@echo "  make cases T=<test>             list the GoogleTest cases of one test executable"
	@echo "  make build                      compile everything that is enabled"
	@echo "  make usage                      commands to use directly inside $(BUILD_DIR)/"
	@echo "  make clean                      remove the compiled objects (keeps the configuration)"
	@echo ""
	@echo "Variables: BUILD_DIR=$(BUILD_DIR) BUILD_TYPE=$(BUILD_TYPE) JOBS=$(JOBS) CMAKE_ARGS=$(CMAKE_ARGS)"
	@echo "Optional dependencies (ON by default, used when found): -DSANDALS_ENABLE_IPOPT, -DSANDALS_ENABLE_CPPAD"
	@echo "Test executables end up in $(BUILD_DIR)/tests/"

configure:
	$(CMAKE) -S . -B $(BUILD_DIR) -DCMAKE_BUILD_TYPE=$(BUILD_TYPE) -DSANDALS_BUILD_TESTS=ON $(CMAKE_ARGS)

# Configure only when the build directory has no tests enabled yet
$(BUILD_DIR)/tests/CTestTestfile.cmake:
	@$(MAKE) --no-print-directory configure

build: $(BUILD_DIR)/tests/CTestTestfile.cmake
	$(CMAKE) --build $(BUILD_DIR) --parallel $(JOBS)

build_tests: $(BUILD_DIR)/tests/CTestTestfile.cmake
	$(CMAKE) --build $(BUILD_DIR) --target build_tests --parallel $(JOBS)

check: build_tests
	$(CTEST) --test-dir $(BUILD_DIR) --output-on-failure

ctest: build_tests
	$(CTEST) --test-dir $(BUILD_DIR) --output-on-failure $(if $(R),-R '$(R)')

list: $(BUILD_DIR)/tests/CTestTestfile.cmake
	$(CTEST) --test-dir $(BUILD_DIR) -N

run: $(BUILD_DIR)/tests/CTestTestfile.cmake
	@test -n "$(T)" || { echo "usage: make run T=<test> [ARGS=...]; the tests are:"; $(CTEST) --test-dir $(BUILD_DIR) -N | sed -n 's/^ *Test *#[0-9]*: /  /p'; exit 1; }
	$(CMAKE) --build $(BUILD_DIR) --target $(T) --parallel $(JOBS)
	cd $(BUILD_DIR)/tests && ./$(T) $(ARGS)

cases: $(BUILD_DIR)/tests/CTestTestfile.cmake
	@test -n "$(T)" || { echo "usage: make cases T=<test>"; exit 1; }
	$(CMAKE) --build $(BUILD_DIR) --target $(T) --parallel $(JOBS)
	$(BUILD_DIR)/tests/$(T) --gtest_list_tests

usage: $(BUILD_DIR)/tests/CTestTestfile.cmake
	@$(CMAKE) --build $(BUILD_DIR) --target usage

clean:
	@test -d $(BUILD_DIR) && $(CMAKE) --build $(BUILD_DIR) --target clean || true
