#include "gsheet3d/app/builders/field_builder.hpp"
#include "gsheet3d/app/builders/material_builder.hpp"
#include "gsheet3d/app/builders/problem_builder.hpp"
#include "gsheet3d/app/builders/structure_builder.hpp"
#include "gsheet3d/app/builders/term_builder.hpp"
#include "gsheet3d/app/io/yaml_reader.hpp"
#include "gsheet3d/app/model/simulation_context.hpp"

#include <catch2/catch_test_macros.hpp>

TEST_CASE("ProblemBuilder creates sandwich steady block vector problem",
          "[app][problem_builder][pumi][sandwich]")
{
  auto cfg = gsheet3d::app::YAMLReader::ReadFile("data/sandwich.yaml");

  gsheet3d::app::SimulationContext ctx(std::move(cfg));

  gsheet3d::app::StructureBuilder::Build(ctx);
  gsheet3d::app::MaterialBuilder::Build(ctx);
  gsheet3d::app::FieldBuilder::Build(ctx);
  gsheet3d::app::TermBuilder::Build(ctx);
  gsheet3d::app::ProblemBuilder::BuildSteadyThermoelasticProblem(ctx);

  REQUIRE(ctx.steady_block_vector_problem != nullptr);
  REQUIRE(ctx.owned_vector_essential_bcs.size() == 1);
  REQUIRE(ctx.owned_vector_coefficients.size() == 1);
}