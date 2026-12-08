set(OPTIMIST_REQUIRED_VERSION 0.0.0)
cmake_policy(SET CMP0135 NEW)

# list(APPEND CMAKE_PREFIX_PATH "${SANDALS_THIRD_PARTY_DIR}")
find_package(
  Optimist
  ${OPTIMIST_REQUIRED_VERSION}
  NO_MODULE
  QUIET
)

if(NOT TARGET Optimist::Optimist)
  message(STATUS "Sandals: Did not find Optimist ${OPTIMIST_REQUIRED_VERSION} installed, downloading to "
    "${SANDALS_THIRD_PARTY_DIR}")

  include(FetchContent)
  set(FETCHCONTENT_BASE_DIR "${SANDALS_THIRD_PARTY_DIR}")
  fetchcontent_declare(
    Optimist
    # URL "https://github.com/StoccoDavide/Optimist/archive/refs/tags/${OPTIMIST_REQUIRED_VERSION}.tar.gz"
    GIT_REPOSITORY "https://github.com/StoccoDavide/Optimist"
    # The tested commit of the main branch (C++20, Newton<Vector> with callbacks returning bool)
    GIT_TAG        fc88316bbf75be2b29ca22e183c88a6c7a941360
  )

  option(OPTIMIST_BUILD_TESTS OFF)
  option(OPTIMIST_BUILD_BENCHMARKS OFF)
  option(OPTIMIST_BUILD_EXAMPLES OFF)
  option(OPTIMIST_ENABLE_PLOTTING OFF)

  # Optimist bundles Eigen, whose CMakeLists sets CMP0146 to OLD (deprecated in CMake >= 3.27).
  # Silence deprecation warnings from third-party code only, then restore the caller's setting.
  # Eigen resets its policies with cmake_minimum_required, so inside it CMP0218 (CMake >= 4.4) is
  # OLD and CMAKE_WARN_DEPRECATED is still honoured; set CMP0218 to OLD here too, to avoid the
  # warning on the variable itself.
  cmake_policy(PUSH)
  if(POLICY CMP0218)
    cmake_policy(SET CMP0218 OLD)
  endif()
  set(_sandals_warn_deprecated "${CMAKE_WARN_DEPRECATED}")
  set(CMAKE_WARN_DEPRECATED OFF)
  fetchcontent_makeavailable(Optimist)
  set(CMAKE_WARN_DEPRECATED "${_sandals_warn_deprecated}")
  unset(_sandals_warn_deprecated)
  cmake_policy(POP)
else()
  get_target_property(OPTIMIST_INCLUDE_DIRS
    Optimist::Optimist
    INTERFACE_INCLUDE_DIRECTORIES
  )
  message(STATUS "Sandals: Found Optimist installed in ${OPTIMIST_INCLUDE_DIRS}")
endif()
