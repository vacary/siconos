# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
# Siconos is a program dedicated to modeling, simulation and control
# of non smooth dynamical systems.

#-----------------------------------------------
# Ctest driver for siconos install.
# Target : continuous integration on gitlab-ci,
# aims at providing a proper install of siconos for a given configuration.
#
# Input variables :
# - USER_OPTIONS_FILE : user option file used by cmake to configure siconos. Default : siconos_conf.cmake.
#   Warning : always searched in siconos-tutorials/ci directory.
#   using common commands (lsb_release ...)
# ----------------------------------------------


# ============= setup  ================

# -- CI_PROJECT_DIR is a required environment variable --
# --> set by default for gitlab-ci, even inside the docker container

if(DEFINED ENV{GITLAB_CI})
  if($ENV{GITLAB_CI} STREQUAL true)
    set(CI_GITLAB ON)
  endif()
endif()

# if(NOT DEFINED ENV{CI_PROJECT_DIR} )
#   message(FATAL_ERROR "Please set env variable CI_PROJECT_DIR to siconos sources directory (git repo).")
# endif()


# - Source dir and path to siconos install
# if(NOT CTEST_SOURCE_DIRECTORY)
#   set(CTEST_SOURCE_DIRECTORY $ENV{CI_PROJECT_DIR})
# endif()

# # - Top level build directory -
# # If not specified : current dir.
# if(NOT CTEST_BINARY_DIRECTORY)
#   set(CTEST_BINARY_DIRECTORY .)
# endif()
# Build name (for cdash)


if(${CTEST_MODE} STREQUAL "configure" OR ${CTEST_MODE} STREQUAL "all")

  # -- Definition of all variables required for ctest --

  # Parallel build only for siconos_install. For examples it leads to: warning: jobserver unavailable: using -j1. Add `+' to parent make rule.
  #set(CTEST_MEMORYCHECK_SUPPRESSIONS_FILE ${CTEST_SOURCE_DIRECTORY}/cmake/valgrind.supp)

endif()

if(NOT CTEST_CMAKE_GENERATOR)
  set(CTEST_CMAKE_GENERATOR "Unix Makefiles")
endif()

include(${CTEST_SOURCE_DIRECTORY}/ci_gitlab/ctest_tools.cmake)

if(NOT CTEST_BUILD_NAME)
  set_cdash_build_name()
endif()

if(NOT CTEST_SITE)
  set_site_name()
endif()

# =============  Run ctest steps ================
# Either one by one (to split ci jobs) if CTEST_MODE=configure, build, test or
# all in a row if CTEST_MODE=all.
# Submit : only after test phase except if conf or build failed.

# - Configure --
if(${CTEST_MODE} STREQUAL "configure" OR ${CTEST_MODE} STREQUAL "all")

  # ---- CDash conf ----
  message("\n=============== Start conf for Siconos ctest/cdash ===============\n")
  # message("   - CTEST_SOURCE_DIRECTORY: ${CTEST_SOURCE_DIRECTORY}")
  # message("   - CTEST_BINARY_DIRECTORY: ${CTEST_BINARY_DIRECTORY}")
  # message("   - CTEST_MODEL: ${model}")


  if(NOT CTEST_BUILD_CONFIGURATION)
    set(CTEST_BUILD_CONFIGURATION "Release")
  endif()

  # Write a note file for cdash server.
  # Content :
  # - info. regarding the runner, the system
  # - siconos config (user option file)
  write_notes()

  # Current testing model. Priority:
  # Nightly -> set by scheduler on gricad-gitlab
  # Continuous -> set in .gitlab-ci.yml
  # Experimental : default
  ctest_start(${model})

  # ----- Options to configure Siconos with cmake ---

  if(USER_OPTIONS_FILE)
    list(APPEND SICONOS_CMAKE_OPTIONS -DUSER_OPTIONS_FILE=${USER_OPTIONS_FILE})
  endif()

  list(APPEND SICONOS_CMAKE_OPTIONS -DWITH_GIT=ON) # required to generate siconos-commit.txt to tag cdash build in the examples.

  # ccache when CCACHE_DIR is set (CI template .siconos-ci) and ccache is in the image
  if(DEFINED ENV{CCACHE_DIR})
    find_program(CCACHE_PROGRAM ccache)
    if(CCACHE_PROGRAM)
      list(APPEND SICONOS_CMAKE_OPTIONS -DWITH_CCACHE=ON)
    else()
      message(STATUS "CCACHE_DIR set but ccache not found: build without ccache.")
    endif()
  endif()

  if(DEFINED ENV{OCE_INSTALL}) # set if oce has been installed using oce repo, in install_oce.sh
    message("Search oce in $ENV{OCE_INSTALL}.")
    list(APPEND SICONOS_CMAKE_OPTIONS -DOCE_DIR=$ENV{OCE_INSTALL})
  endif()

  # Set CTEST_CONFIGURE_COMMAND to cmake followed by siconos options
  set(CTEST_CONFIGURE_COMMAND ${CMAKE_COMMAND})
  foreach(option IN LISTS SICONOS_CMAKE_OPTIONS)
    set(CTEST_CONFIGURE_COMMAND "${CTEST_CONFIGURE_COMMAND} ${option}")
  endforeach()
  set(CTEST_CONFIGURE_COMMAND "${CTEST_CONFIGURE_COMMAND} ${CTEST_SOURCE_DIRECTORY}")

  message("\n\n=============== Start ctest_configure =============== ")
  message("- Configure command line :\n ${CTEST_CONFIGURE_COMMAND}\n")

  ctest_configure(
    RETURN_VALUE _RESULT
    CAPTURE_CMAKE_ERROR _STATUS
    #QUIET
  )
  post_ctest(PHASE configure FORCE)
endif()

# - Build -
if(${CTEST_MODE} STREQUAL "build" OR ${CTEST_MODE} STREQUAL "all")

  if(${CTEST_MODE} STREQUAL "build")
    ctest_start(APPEND) # Restart from existing (configure step) cdash config
  endif()
  # --- Build ---

  message("\n\n=============== Start ctest_build =============== ")

  cmake_host_system_information(RESULT NP QUERY NUMBER_OF_LOGICAL_CORES)
  # if(NOT ALLOW_PARALLEL_BUILD)
  #   set(NP 1)
  # endif()
  if(DEFINED ENV{CCACHE_DIR})
    find_program(CCACHE_PROGRAM ccache)
  endif()
  if(CCACHE_PROGRAM)
    execute_process(COMMAND ${CCACHE_PROGRAM} --zero-stats OUTPUT_QUIET)
  endif()
  # Output of each target in one piece (GNU make >= 4): the messages of two compilers mixed in
  # one line may match the error patterns of ctest, and the build is then reported as failed.
  set(_build_flags "-j${NP}")
  if(CTEST_CMAKE_GENERATOR MATCHES "Makefiles")
    find_program(_make_program NAMES gmake make)
    if(_make_program)
      execute_process(COMMAND ${_make_program} --version OUTPUT_VARIABLE _make_version ERROR_QUIET)
      if(_make_version MATCHES "GNU Make ([0-9]+)" AND CMAKE_MATCH_1 GREATER_EQUAL 4)
        string(APPEND _build_flags " --output-sync=target")
      endif()
    endif()
  endif()
  ctest_build(
    FLAGS "${_build_flags}"
    CAPTURE_CMAKE_ERROR _STATUS
    RETURN_VALUE _RESULT
  )
  if(CCACHE_PROGRAM)
    message("\n=============== ccache statistics of this build ===============")
    execute_process(COMMAND ${CCACHE_PROGRAM} --show-stats)
  endif()
  post_ctest(PHASE build FORCE)
endif()

# - Test -
if(${CTEST_MODE} STREQUAL "test" OR ${CTEST_MODE} STREQUAL "all")
  # -- Tests --
  set(CTEST_OUTPUT_ON_FAILURE ON)
  if(${CTEST_MODE} STREQUAL "test")
    ctest_start(APPEND)
  endif()
  message("\n\n=============== Start ctest_test =============== ")
  # Tests in parallel: environment variable CTEST_PARALLEL_LEVEL, or the number of cores
  # (as the build). The CI test jobs set OPENBLAS_NUM_THREADS = OMP_NUM_THREADS = 1.
  if(DEFINED ENV{CTEST_PARALLEL_LEVEL} AND NOT "$ENV{CTEST_PARALLEL_LEVEL}" STREQUAL "")
    set(_test_np $ENV{CTEST_PARALLEL_LEVEL})
  else()
    cmake_host_system_information(RESULT _test_np QUERY NUMBER_OF_LOGICAL_CORES)
  endif()
  message(STATUS "Tests run in parallel: ${_test_np}")
  # Tests not run: environment variable CTEST_EXCLUDED_TESTS, complete names separated by spaces
  set(_test_exclude)
  if(DEFINED ENV{CTEST_EXCLUDED_TESTS} AND NOT "$ENV{CTEST_EXCLUDED_TESTS}" STREQUAL "")
    separate_arguments(_excluded_tests UNIX_COMMAND "$ENV{CTEST_EXCLUDED_TESTS}")
    list(JOIN _excluded_tests "|" _excluded_regex)
    set(_test_exclude EXCLUDE "^(${_excluded_regex})$")
    message(STATUS "Tests excluded: ${_excluded_tests}")
  endif()
  ctest_test(
    ${_test_exclude}
    PARALLEL_LEVEL ${_test_np}
    CAPTURE_CMAKE_ERROR _STATUS
    #SCHEDULE_RANDOM ON
    RETURN_VALUE _RESULT
    # QUIET
  )
  post_ctest(PHASE test FORCE)

#   if(WITH_MEMCHECK AND CTEST_COVERAGE_COMMAND)
#     #find_program(CTEST_COVERAGE_COMMAND NAMES gcov)
#     # set(CTEST_COVERAGE_COMMAND gcov)

#     ctest_coverage(
#       CAPTURE_CMAKE_ERROR COVERAGE_STATUS
#       RETURN_VALUE COVERAGE_RESULT
#       )
#   endif()

#   if(WITH_MEMCHECK AND CTEST_MEMORYCHECK_COMMAND)
#     ctest_memcheck()
#   endif()

# if(CDASH_SUBMIT)
#   ctest_submit(
#     RETURN_VALUE RETURN_STATUS
#     CAPTURE_CMAKE_ERROR SUBMISSION_STATUS
#   )
#   if(NOT SUBMISSION_STATUS EQUAL 0)
#     message(WARNING " *** submission failure *** ")
#   endif()
endif()

#   # -- memory check -- Skip this to 'enlight' submit process, since cdash inria is overbooked ...
#   # if(CTEST_BUILD_CONFIGURATION MATCHES "Profiling")
#   #   find_program(CTEST_MEMORYCHECK_COMMAND NAMES valgrind)
#   #   set(CTEST_MEMORYCHECK_COMMAND_OPTIONS "--quiet --leak-check=full --show-leak-kinds=definite,possible --track-origins=yes --error-limit=no --gen-suppressions=all")
#   #   set(CTEST_MEMORYCHECK_COMMAND_OPTIONS "--quiet --leak-check=full --show-reachable=yes --error-limit=no --gen-suppressions=all")
#   #   ctest_memcheck(PARALLEL_LEVEL NP QUIET)
#   # endif()

# endif()


# ============= Summary =============
message(STATUS "\n============================================ Summary ============================================")
message(STATUS "CTest process for Siconos has ended.")
message(STATUS "Ctest model is: ${model}")
message(STATUS "Ctest mode was: ${CTEST_MODE}")
message(STATUS "Ctest executed on sources directory : ${CTEST_SOURCE_DIRECTORY}")
message(STATUS "CTEST_BINARY_DIRECTORY is: ${CTEST_BINARY_DIRECTORY}")
message(STATUS "CTEST_BUILD_CONFIGURATION is: ${CTEST_BUILD_CONFIGURATION}")
if(CDASH_SUBMIT)
  message(STATUS "Cdash server name: ${CTEST_DROP_SITE}/${CTEST_DROP_LOCATION}.")
  message(STATUS "Cdash build name: ${CTEST_BUILD_NAME}")
  message(STATUS "Cdash site name: ${CTEST_SITE}")
endif()
message(STATUS "=================================================================================================\n")
