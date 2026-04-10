#include <fstream>
#include <string>

#include <catch2/catch_test_macros.hpp>

#include "gsheet3d/app/io/config_validation.hpp"
#include "gsheet3d/app/io/yaml_reader.hpp"

TEST_CASE("YAML app config parses and validates for film-substrate case",
          "[app][yaml][config]")
{
  const std::string path = "test_app_config.yaml";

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

  structure:
    type: toast_and_jam
    bulk_layers:
      - id: substrate
        thickness: 0.2
        in_plane_size: { lx: 1.0, ly: 1.0 }
        material: substrate_mat
    sheets:
      - id: film
        placement:
          face: zmax
        material: film_mat

  mesh:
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
        parameters: { alpha: 1.0e-3, T_ref: 0.0 }

    film_mat:
      sheet_mechanical:
        constitutive_model: membrane_linear_elastic
        parameters: { E: 1000.0, nu: 0.25, thickness: 1.0 }
      sheet_thermoelastic:
        constitutive_model: membrane_thermal_strain
        parameters: { alpha: 1.0e-3, T_ref: 0.0 }

  couplings:
    mechanical:
      - sheet: film
        model: penalty_displacement_continuity
        parameters: { penalty: 1.0e8 }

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
  REQUIRE(cfg.structure.bulk_layers.size() == 1);
  REQUIRE(cfg.structure.sheets.size() == 1);
  REQUIRE(cfg.materials.size() == 2);

  REQUIRE_NOTHROW(gsheet3d::app::ConfigValidator::ValidateOrThrow(cfg));
}