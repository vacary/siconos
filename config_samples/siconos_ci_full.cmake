# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
# Siconos is a program dedicated to modeling, simulation and control
# of non smooth dynamical systems.

# ===============================================================================
# Setup of the CI job with all the components (ubuntu26.04-full): Release build of
# siconos_ci_default.cmake + mechanisms + vkernel.
# mechanisms needs OpenCASCADE >= 7.6; vkernel needs C++23 with <print> (GCC >= 14) and
# pybind11 >= 3.0.2, some of its python tests need meshio.
#
# ===============================================================================

# --- List of siconos components to build and install ---
# Each component can be enabled/disabled with a WITH_<component> option.
# If the COMPONENTS variable is not set, it is derived from these options.
option(WITH_externals "Build externals component" ON)
option(WITH_numerics "Build numerics component" ON)
option(WITH_kernel "Build kernel component" ON)
option(WITH_control "Build control component" ON)
option(WITH_mechanics "Build mechanics component" ON)
option(WITH_mechanisms "Build mechanisms component" ON)
option(WITH_NONFREE_EXTERNALS "n2qn1 (mechanisms distances), license not open source (externals/README.md)" ON)
option(WITH_io "Build io component" ON)
option(WITH_vkernel "Build vkernel component" ON)
option(WITH_PYB11_WRAPPER "Build and install python bindings" ON)

# --- Build/compiling options ---
set(WARNINGS_LEVEL 1 CACHE STRING "Set compiler diagnostics level. 0: no warnings, 1: developer's minimal warnings, 2: strict level, warnings to errors and so on.")
option(WITH_TESTING "Enable 'make test' target" ON)
set(CMAKE_BUILD_TYPE Release CACHE STRING "build type (compiler options)" FORCE)

# --- Documentation setup ---
option(WITH_DOCUMENTATION "Build Documentation" OFF)

# --- List of external libraries/dependencies to be searched (or not) ---
option(WITH_BULLET "compilation with Bullet Bindings" ON)
option(WITH_OpenCASCADE "compilation with OpenCascade Bindings" ON)
option(WITH_MUMPS "Compilation with the MUMPS solver" OFF)
option(WITH_UMFPACK "Compilation with the UMFPACK solver" OFF)
option(WITH_SUPERLU "Compilation with the SuperLU solver" OFF)
option(WITH_SUPERLU_MT "Compilation with the SuperLU solver, multithreaded version" OFF)
option(WITH_FCLIB "link with fclib when this mode is enable" ON)
