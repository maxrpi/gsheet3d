#include "gsheet3d/app/builders/field_builder.hpp"
#include "gsheet3d/app/builders/material_builder.hpp"
#include "gsheet3d/app/builders/structure_builder.hpp"
#include "gsheet3d/app/io/yaml_reader.hpp"
#include "gsheet3d/app/model/simulation_context.hpp"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

namespace
{

gsheet3d::app::SimulationContext BuildContextThroughFields()
{
  auto cfg = gsheet3d::app::YAMLReader::ReadFile("data/sandwich.yaml");

  gsheet3d::app::SimulationContext ctx(std::move(cfg));

  gsheet3d::app::StructureBuilder::Build(ctx);
  gsheet3d::app::MaterialBuilder::Build(ctx);
  gsheet3d::app::FieldBuilder::Build(ctx);

  return ctx;
}

} // namespace

TEST_CASE("MaterialBuilder loads sandwich thermoelastic materials",
          "[app][materials][pumi][sandwich]")
{
  auto cfg = gsheet3d::app::YAMLReader::ReadFile("data/sandwich.yaml");

  gsheet3d::app::SimulationContext ctx(std::move(cfg));

  gsheet3d::app::MaterialBuilder::Build(ctx);

  REQUIRE(ctx.materials.HasMaterial("SiO2"));
  REQUIRE(ctx.materials.HasMaterial("BN"));
  REQUIRE(ctx.materials.HasMaterial("graphene"));

  REQUIRE(ctx.materials.GetBulkYoungsModulus("SiO2") ==
          Catch::Approx(70.0e9));
  REQUIRE(ctx.materials.GetBulkPoissonsRatio("SiO2") ==
          Catch::Approx(0.17));
  REQUIRE(ctx.materials.GetBulkAlpha("SiO2") ==
          Catch::Approx(0.5e-6));

  REQUIRE(ctx.materials.GetBulkYoungsModulus("BN") ==
          Catch::Approx(80.0e9));
  REQUIRE(ctx.materials.GetBulkPoissonsRatio("BN") ==
          Catch::Approx(0.20));
  REQUIRE(ctx.materials.GetBulkAlpha("BN") ==
          Catch::Approx(1.0e-6));

  REQUIRE(ctx.materials.GetSheetYoungsModulus("graphene") ==
          Catch::Approx(1.0e12));
  REQUIRE(ctx.materials.GetSheetPoissonsRatio("graphene") ==
          Catch::Approx(0.16));
  REQUIRE(ctx.materials.GetSheetAlpha("graphene") ==
          Catch::Approx(-6.0e-6));
  REQUIRE(ctx.materials.GetSheetThickness("graphene") ==
          Catch::Approx(0.35e-9));
}

TEST_CASE("FieldBuilder creates sandwich bulk and graphene fields",
          "[app][fields][pumi][sandwich]")
{
  auto ctx = BuildContextThroughFields();

  REQUIRE(ctx.config.temperature.initializer ==
          gsheet3d::app::TemperatureInitializerType::Uniform);
  REQUIRE(ctx.config.temperature.reference_temperature ==
          Catch::Approx(25.0));
  REQUIRE(ctx.config.temperature.T == Catch::Approx(50.0));

  REQUIRE(ctx.fields.HasVector("bulk_displacement"));
  REQUIRE(ctx.fields.HasScalar("bulk_temperature"));

  REQUIRE(ctx.fields.HasVector("graphene_sheet_displacement"));
  REQUIRE(ctx.fields.HasScalar("graphene_sheet_temperature"));

  auto& bulk_u = ctx.fields.GetVector("bulk_displacement");
  auto& bulk_T = ctx.fields.GetScalar("bulk_temperature");

  auto& sheet_u = ctx.fields.GetVector("graphene_sheet_displacement");
  auto& sheet_T = ctx.fields.GetScalar("graphene_sheet_temperature");

  REQUIRE(&bulk_u.Mesh() == &ctx.RequireBulkMesh());
  REQUIRE(&bulk_T.Mesh() == &ctx.RequireBulkMesh());

  REQUIRE(&sheet_u.Mesh() == &ctx.RequireBoundarySheet("graphene_sheet").Mesh());
  REQUIRE(&sheet_T.Mesh() == &ctx.RequireBoundarySheet("graphene_sheet").Mesh());

  REQUIRE(bulk_u.FESpace().GetVDim() == 3);
  REQUIRE(sheet_u.FESpace().GetVDim() == 3);

  REQUIRE(bulk_T.X().Min() == Catch::Approx(50.0));
  REQUIRE(bulk_T.X().Max() == Catch::Approx(50.0));

  REQUIRE(sheet_T.X().Min() == Catch::Approx(50.0));
  REQUIRE(sheet_T.X().Max() == Catch::Approx(50.0));
}