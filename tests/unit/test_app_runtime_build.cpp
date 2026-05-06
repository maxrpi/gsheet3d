#include <catch2/catch_test_macros.hpp>

#include "gsheet3d/app/run/runtime_build.hpp"

TEST_CASE("App runtime build creates bulk mesh, boundary sheet, materials, and fields",
          "[app][runtime][build]")
{
  using namespace gsheet3d::app;

  ProblemConfig cfg;
  cfg.name = "film_substrate_runtime";

  cfg.formulation.regime = FormulationRegime::Steady;

  cfg.temperature.initializer = TemperatureInitializerType::Uniform;
  cfg.temperature.reference_temperature = 0.0;
  cfg.temperature.T = 1.0;

  cfg.structure.type = StructureType::ToastAndJam;
  cfg.structure.bulk_layers = {
      BulkLayerConfig{
          .id = "substrate",
          .thickness = 0.2,
          .in_plane_size = Vec2{1.0, 1.0},
          .material = "substrate_mat"}};

  SheetConfig film;
  film.id = "film";
  film.material = "film_mat";
  film.source.type = SheetSourceType::BoundaryFace;
  film.source.face = "zmax";
  cfg.structure.sheets.push_back(film);

  cfg.mesh.bulk.nx = 4;
  cfg.mesh.bulk.ny = 4;
  cfg.mesh.bulk.nz_per_layer = {2};
  cfg.mesh.sheet_default.nx = 4;
  cfg.mesh.sheet_default.ny = 4;

  MaterialConfig substrate_mat;
  substrate_mat.bulk_mechanical = ConstitutiveModelConfig{
      .constitutive_model = "isotropic_linear_elastic",
      .parameters = {{"E", 1000.0}, {"nu", 0.25}}};
  substrate_mat.bulk_thermoelastic = ConstitutiveModelConfig{
      .constitutive_model = "thermal_strain",
      .parameters = {{"alpha", 1.0e-3}}};

  MaterialConfig film_mat;
  film_mat.sheet_mechanical = ConstitutiveModelConfig{
      .constitutive_model = "membrane_linear_elastic",
      .parameters = {{"E", 1000.0}, {"nu", 0.25}, {"thickness", 1.0}}};
  film_mat.sheet_thermoelastic = ConstitutiveModelConfig{
      .constitutive_model = "membrane_thermal_strain",
      .parameters = {{"alpha", 1.0e-3}}};

  cfg.materials["substrate_mat"] = substrate_mat;
  cfg.materials["film_mat"] = film_mat;

  cfg.couplings.mechanical.push_back(
      MechanicalCouplingEntry{
          .sheet = "film",
          .model = CouplingModel::PenaltyDisplacementContinuity,
          .parameters = {{"stiffness", 1.0e8}}});

  cfg.boundary_conditions.mechanical.push_back(
      MechanicalBoundaryConditionConfig{
          .region = RegionConfig{.face = "zmin"},
          .type = BoundaryConditionType::Essential,
          .components = {"x", "y", "z"},
          .value = {0.0, 0.0, 0.0},
          .parameters = {}});

  cfg.outputs.directory = "outputs/demo";
  cfg.outputs.fields = {
      "bulk_temperature",
      "bulk_displacement",
      "film_temperature",
      "film_displacement"};
  cfg.outputs.format.mesh = OutputFormat::VTK;
  cfg.outputs.format.fields = OutputFormat::VTK;

  const auto ctx = RuntimeBuild::BuildBasicContext(cfg);

  REQUIRE_NOTHROW(ctx.RequireBulkMesh());
  REQUIRE_NOTHROW(ctx.RequireSheet("film"));

  CHECK(ctx.fields.HasScalar("bulk_temperature"));
  CHECK(ctx.fields.HasVector("bulk_displacement"));
  CHECK(ctx.fields.HasScalar("film_temperature"));
  CHECK(ctx.fields.HasVector("film_displacement"));

  CHECK(ctx.materials.HasMaterial("substrate_mat"));
  CHECK(ctx.materials.HasMaterial("film_mat"));

  CHECK(ctx.RequireBulkMesh().Dimension() == 3);
  CHECK(ctx.RequireSheet("film").Mesh().Dimension() == 2);
}