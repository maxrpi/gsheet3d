#include "gsheet3d/app/builders/field_builder.hpp"
#include "gsheet3d/app/builders/material_builder.hpp"
#include "gsheet3d/app/builders/structure_builder.hpp"
#include "gsheet3d/app/builders/term_builder.hpp"
#include "gsheet3d/app/io/yaml_reader.hpp"
#include "gsheet3d/app/model/simulation_context.hpp"

#include <catch2/catch_test_macros.hpp>

TEST_CASE("TermBuilder creates sandwich thermoelastic terms",
          "[app][terms][pumi][sandwich]")
{
  auto cfg = gsheet3d::app::YAMLReader::ReadFile("data/sandwich.yaml");

  gsheet3d::app::SimulationContext ctx(std::move(cfg));

  gsheet3d::app::StructureBuilder::Build(ctx);
  gsheet3d::app::MaterialBuilder::Build(ctx);
  gsheet3d::app::FieldBuilder::Build(ctx);
  gsheet3d::app::TermBuilder::Build(ctx);

  CHECK(ctx.terms.HasVectorLinear("bulk_elasticity:substrate"));
  CHECK(ctx.terms.HasVectorLinear("bulk_thermal_strain:substrate"));

  CHECK(ctx.terms.HasVectorLinear("bulk_elasticity:overdeposit"));
  CHECK(ctx.terms.HasVectorLinear("bulk_thermal_strain:overdeposit"));

  CHECK(ctx.terms.HasVectorLinear("sheet_elasticity"));
  CHECK(ctx.terms.HasVectorLinear("sheet_thermal_strain"));

  CHECK(ctx.terms.HasBlockCoupling("bulk_sheet_penalty"));

  CHECK(ctx.terms.AllVectorLinear().size() == 6);
  CHECK(ctx.terms.AllBlockCoupling().size() == 1);
}