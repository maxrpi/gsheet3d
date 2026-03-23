# Top-level CMake for GSheet3D
cmake_minimum_required(VERSION 3.20)

project(GSheet3D
  VERSION 0.1.0
  DESCRIPTION "2D sheet + 3D bulk thermomechanics (MFEM-based)"
  LANGUAGES CXX)

# ---- Options / project helpers ------------------------------------------------
list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
include(Options)
include(CompilerWarnings)
include(Sanitizers)

# ---- Build settings -----------------------------------------------------------
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# ---- Dependencies -------------------------------------------------------------
#find_package(MPI REQUIRED COMPONENTS CXX)
find_package(MFEM REQUIRED CONFIG)
set(SCOREC_MODULES)
if (ENABLE_SCOREC)
  find_package(SCOREC CONFIG REQUIRED)
  list(APPEND SCOREC_MODULES
    SCOREC::gmi
    SCOREC::apf
    SCOREC::ma
  )
endif()

# mp-units: header-only; package name varies by install.
find_package(mp-units REQUIRED CONFIG)

# Catch2: used only when tests are enabled (via BUILD_TESTING)
include(CTest) # defines BUILD_TESTING option
if (BUILD_TESTING)
  find_package(Catch2 REQUIRED CONFIG)
endif()

# ---- Library ------------------------------------------------------------------
add_library(gsheet3d_lib
  src/app/driver.cpp
  src/integrators/bulk_sheet_trace_mass_mixed_integrator.cpp
  src/integrators/bulk_trace_mass_integrator.cpp
  src/integrators/membrane_elasticity_integrator.cpp
  src/integrators/membrane_thermal_strain_integrator.cpp
  src/integrators/vector_mass_mixed_integrator.cpp
  src/mesh/interface_extractor.cpp
  src/mesh/boundary_discovery.cpp
  src/mesh/embedded_sheet.cpp
  src/mesh/mesh_io.cpp
  src/mesh/submesh_trace_map.cpp
  src/mesh/trace_transfer.cpp
  src/problems/steady_linear_scalar_problem.cpp
  src/problems/steady_linear_vector_problem.cpp
  src/problems/steady_block_vector_problem.cpp
  src/terms/bulk_thermal_strain_term.cpp
  src/terms/bulk_sheet_penalty_term.cpp
  src/utilities/data_utils.cpp
  src/utilities/io_utils.cpp
)

target_include_directories(gsheet3d_lib
  PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)

target_link_libraries(gsheet3d_lib
  PUBLIC
    #MPI::MPI_CXX
    mfem
    mp-units::mp-units
    ${SCOREC_MODULES}
)

if (GSHEET3D_ENABLE_OPENMP)
  find_package(OpenMP REQUIRED)
  target_link_libraries(gsheet3d_lib PUBLIC OpenMP::OpenMP_CXX)
endif()

gsheet3d_set_warnings(gsheet3d_lib)
gsheet3d_enable_sanitizers(gsheet3d_lib)

# ---- Executable ---------------------------------------------------------------
add_executable(gsheet3d
  src/app/main.cpp
)

target_link_libraries(gsheet3d PRIVATE gsheet3d_lib)

gsheet3d_set_warnings(gsheet3d)
gsheet3d_enable_sanitizers(gsheet3d)

# ---- Examples -----------------------------------------------------------------
if (GSHEET3D_ENABLE_EXAMPLES)
  # Add example executables here later
endif()

# ---- Tests --------------------------------------------------------------------
if (BUILD_TESTING)
  enable_testing()

  add_executable(gsheet3d_tests
    #tests/unit/test_bulk_sheet_coupled_penalty_solve.cpp
    tests/unit/test_mp_units.cpp
    tests/unit/test_material_db.cpp
    tests/unit/test_embedded_sheets.cpp
    tests/unit/test_interface_maps.cpp
    tests/unit/test_submesh_trace_map.cpp
    tests/unit/test_bulk_steady_elastic_problem.cpp
    tests/unit/test_bulk_steady_thermal_problem.cpp
    tests/unit/test_bulk_steady_thermomechanical_problem.cpp
    tests/unit/test_surface_steady_elastic_problem.cpp
    tests/unit/test_surface_steady_thermal_problem.cpp
    tests/unit/test_block_vector_problem.cpp
    tests/unit/test_block_term_problem_assembly.cpp
    tests/unit/test_bulk_vector_penalty_coupling.cpp
    tests/unit/test_bulk_sheet_trace_transfer.cpp
    tests/unit/test_bulk_sheet_field_transfer.cpp
    tests/unit/test_bulk_sheet_penalty_term.cpp
    tests/unit/test_bulk_sheet_penalty_enforcement.cpp
    tests/unit/test_submesh_vdof_map.cpp
  )

  target_link_libraries(gsheet3d_tests
    PRIVATE
      gsheet3d_lib
      Catch2::Catch2WithMain
  )

  gsheet3d_set_warnings(gsheet3d_tests)
  gsheet3d_enable_sanitizers(gsheet3d_tests)

  include(Catch)
  catch_discover_tests(gsheet3d_tests)
endif()