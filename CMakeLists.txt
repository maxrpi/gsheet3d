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
find_package(MFEM REQUIRED CONFIG)

set(SCOREC_MODULES)
if (ENABLE_SCOREC)
  find_package(MPI REQUIRED COMPONENTS CXX)
  find_package(SCOREC CONFIG REQUIRED)

  list(APPEND SCOREC_MODULES
    MPI::MPI_CXX
    SCOREC::gmi
    SCOREC::apf
    SCOREC::ma
  )
endif()

find_package(mp-units REQUIRED CONFIG)

find_package(yaml-cpp CONFIG REQUIRED)

# Catch2: used only when tests are enabled (via BUILD_TESTING)
include(CTest) # defines BUILD_TESTING option
if (BUILD_TESTING)
  find_package(Catch2 REQUIRED CONFIG)
endif()

# ---- Library ------------------------------------------------------------------
set(SCOREC_SRCS)
if (ENABLE_SCOREC)
  list(APPEND SCOREC_SRCS
    src/mesh/from_pumi_files.cpp
  )
endif()

add_library(gsheet3d_lib
  src/app/builders/term_builder.cpp
  src/app/builders/problem_builder.cpp
  src/app/driver.cpp
  src/app/io/output_writer.cpp
  src/app/io/probe_writer.cpp
  src/app/io/yaml_reader.cpp
  src/app/model/term_registry.cpp
  src/app/model/field_registry.cpp
  src/app/model/material_library.cpp
  src/app/model/simulation_context.cpp
  src/app/builders/structure_builder.cpp
  src/app/builders/material_builder.cpp
  src/app/builders/field_builder.cpp
  src/app/io/config_validation.cpp
  src/integrators/bulk_sheet_trace_mass_mixed_integrator.cpp
  src/integrators/bulk_trace_mass_integrator.cpp
  src/integrators/membrane_elasticity_integrator.cpp
  src/integrators/membrane_thermal_strain_integrator.cpp
  src/integrators/vector_mass_mixed_integrator.cpp
  src/mesh/interface_extractor.cpp
  src/mesh/boundary_discovery.cpp
  src/mesh/boundary_sheet.cpp
  src/mesh/embedded_sheet.cpp
  src/mesh/interior_face_boundary.cpp
  src/mesh/mesh_face_attributes.cpp
  src/mesh/mesh_io.cpp
  src/mesh/submesh_trace_map.cpp
  src/mesh/tagged_mesh.cpp
  src/mesh/trace_transfer.cpp
  src/problems/steady_linear_scalar_problem.cpp
  src/problems/steady_linear_vector_problem.cpp
  src/problems/steady_block_vector_problem.cpp
  src/terms/bulk_thermal_strain_term.cpp
  src/terms/bulk_sheet_penalty_term.cpp
  src/utilities/data_utils.cpp
  src/utilities/io_utils.cpp
  ${SCOREC_SRCS}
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
  PRIVATE
    yaml-cpp::yaml-cpp
)

if (GSHEET3D_ENABLE_OPENMP)
  find_package(OpenMP REQUIRED)
  target_link_libraries(gsheet3d_lib PUBLIC OpenMP::OpenMP_CXX)
endif()

gsheet3d_set_warnings(gsheet3d_lib)
gsheet3d_enable_sanitizers(gsheet3d_lib)

# ---- Executable ---------------------------------------------------------------
add_executable(gsheet3d
  src/app/gsheet3d.cpp
)

target_link_libraries(gsheet3d PRIVATE gsheet3d_lib)

gsheet3d_set_warnings(gsheet3d)
gsheet3d_enable_sanitizers(gsheet3d)


# ---- Tests --------------------------------------------------------------------
if (BUILD_TESTING)
  enable_testing()

  
  set(SCOREC_TESTS)
  if (ENABLE_SCOREC)
  list(APPEND SCOREC_TESTS
    tests/unit/test_pumi_mesh_import.cpp
    tests/unit/test_pumi_steady_thermal_problem.cpp
  )
  endif()

  add_executable(gsheet3d_tests
    tests/unit/test_app_runtime_build.cpp
    tests/unit/test_app_solve_pumi_sandwich.cpp
    tests/unit/test_app_material_field_pumi_sandwich.cpp
    tests/unit/test_app_problem_builder_pumi_sandwich.cpp
    tests/unit/test_app_structure_builder_pumi_sandwich.cpp
    tests/unit/test_app_term_build.cpp
    tests/unit/test_app_yaml_config.cpp
    tests/unit/test_embedded_sheet.cpp
    #tests/unit/test_embedded_sheet_pumi_sandwich.cpp
    tests/unit/test_mp_units.cpp
    tests/unit/test_material_db.cpp
    tests/unit/test_boundary_sheets.cpp
    tests/unit/test_interface_maps.cpp
    tests/unit/test_submesh_trace_map.cpp
    tests/unit/test_bulk_steady_elastic_problem.cpp
    tests/unit/test_bulk_steady_thermal_problem.cpp
    tests/unit/test_bulk_steady_thermomechanical_problem.cpp
    tests/unit/test_surface_steady_elastic_problem.cpp
    tests/unit/test_surface_steady_thermal_problem.cpp
    tests/unit/test_block_vector_problem.cpp
    tests/unit/test_block_term_problem_assembly.cpp
    #tests/unit/test_bulk_vector_penalty_coupling.cpp
    #tests/unit/test_bulk_sheet_stiffness_sweep.cpp
    tests/unit/test_bulk_sheet_thermoelastic_coupling.cpp
    tests/unit/test_bulk_sheet_thermoelastic_mismatch.cpp
    tests/unit/test_bulk_sheet_trace_transfer.cpp
    tests/unit/test_bulk_sheet_field_transfer.cpp
    tests/unit/test_bulk_sheet_penalty_term.cpp
    tests/unit/test_bulk_sheet_penalty_enforcement.cpp
    tests/unit/test_promoted_interior_boundary_sheet.cpp
    tests/unit/test_pumi_face_attributes.cpp
    tests/unit/test_submesh_vdof_map.cpp
    tests/unit/test_termbuilder_sandwich.cpp
    ${SCOREC_TESTS}
  )

  target_link_libraries(gsheet3d_tests
    PRIVATE
      gsheet3d_lib
      Catch2::Catch2WithMain
  )

  gsheet3d_set_warnings(gsheet3d_tests)
  gsheet3d_enable_sanitizers(gsheet3d_tests)

  add_executable(gsheet3d_test_debug
    tests/unit/test_pumi_face_attributes.cpp
  )
  target_link_libraries(gsheet3d_test_debug
    PRIVATE
      gsheet3d_lib
      Catch2::Catch2WithMain
  )


  include(Catch)
  catch_discover_tests(gsheet3d_tests)

  add_test(
    NAME app_cli_runs_pumi_sandwich
    COMMAND
      $<TARGET_FILE:gsheet3d>
      run
      ${CMAKE_CURRENT_SOURCE_DIR}/data/sandwich.yaml
  )

  set_tests_properties(app_cli_runs_pumi_sandwich
    PROPERTIES
      WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
  )
endif()