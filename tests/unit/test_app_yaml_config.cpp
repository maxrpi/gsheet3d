#include <fstream>
#include <string>

#include <catch2/catch_test_macros.hpp>

#include "gsheet3d/app/io/config_validation.hpp"
#include "gsheet3d/app/io/yaml_reader.hpp"

TEST_CASE("YAML app config parses and validates for film-substrate case",
          "[app][yaml][config]")
{
  const std::string path = "/tmp/test_sandwich.yaml";

  std::ofstream out(path);
  out << R"yaml(
problem:
  name: demo

  formulation:
    regime: steady
    time:
      t0: 0.0
      t_end: 0.0
      dt: 0.0
    body_sources:
      thermal: []

  temperature:
    initializer: uniform
    reference_temperature: 0.0
    T: 1.0

  structure:
    type: toast_and_jam
    bulk_layers:
      - id: substrate
        thickness: 0.2
        in_plane_size: { lx: 1.0, ly: 1.0 }
        material: substrate_mat

    sheets:
      - id: film
        material: film_mat
        source:
          type: boundary_face
          face: zmax

  mesh:
    type: generated_cartesian
    bulk:
      cells:
        nx: 4
        ny: 4
        nz_per_layer: [2]
    sheets:
      default:
        cells:
          nx: 4
          ny: 4

  materials:
    substrate_mat:
      bulk_mechanical:
        constitutive_model: isotropic_linear_elastic
        parameters: { E: 1000.0, nu: 0.25 }
      bulk_thermoelastic:
        constitutive_model: thermal_strain
        parameters: { alpha: 1.0e-3 }

    film_mat:
      sheet_mechanical:
        constitutive_model: membrane_linear_elastic
        parameters: { E: 1000.0, nu: 0.25, thickness: 1.0 }
      sheet_thermoelastic:
        constitutive_model: membrane_thermal_strain
        parameters: { alpha: 1.0e-3 }

  couplings:
    mechanical:
      - sheet: film
        model: penalty_displacement_continuity
        parameters: { stiffness: 1.0e8 }

  boundary_conditions:
    mechanical:
      - region: { face: zmin }
        type: essential
        components: [x, y, z]
        value: [0.0, 0.0, 0.0]

  solver:
    linear:
      type: iterative
      method: minres
      relative_tolerance: 1.0e-12
      absolute_tolerance: 1.0e-20
      max_iterations: 1000
      print_level: 0

  outputs:
    directory: outputs/demo
    fields: [bulk_displacement, sheet_displacement]
    format:
      mesh: vtk
      fields: vtk
    derived: []
)yaml";
  out.close();

  const gsheet3d::app::ProblemConfig cfg =
      gsheet3d::app::YAMLReader::ReadFile(path);

  REQUIRE(cfg.name == "demo");
  REQUIRE(cfg.temperature.initializer ==
          gsheet3d::app::TemperatureInitializerType::Uniform);
  REQUIRE(cfg.temperature.reference_temperature == 0.0);
  REQUIRE(cfg.temperature.T == 1.0);

  REQUIRE(cfg.structure.bulk_layers.size() == 1);
  REQUIRE(cfg.structure.sheets.size() == 1);
  REQUIRE(cfg.structure.sheets.front().source.type ==
          gsheet3d::app::SheetSourceType::BoundaryFace);
  REQUIRE(cfg.structure.sheets.front().source.face.has_value());
  REQUIRE(*cfg.structure.sheets.front().source.face == "zmax");

  REQUIRE(cfg.materials.size() == 2);

  REQUIRE_NOTHROW(gsheet3d::app::ConfigValidator::ValidateOrThrow(cfg));
}