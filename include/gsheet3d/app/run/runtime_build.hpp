#pragma once

#include "gsheet3d/app/builders/problem_builder.hpp"
#include "gsheet3d/app/builders/field_builder.hpp"
#include "gsheet3d/app/builders/material_builder.hpp"
#include "gsheet3d/app/builders/structure_builder.hpp"
#include "gsheet3d/app/builders/term_builder.hpp"
#include "gsheet3d/app/io/config_validation.hpp"
#include "gsheet3d/app/model/simulation_context.hpp"

namespace gsheet3d::app
{

class RuntimeBuild
{
public:
  static SimulationContext BuildBasicContext(const ProblemConfig& config,
                                             const FieldBuilder::Options& field_opts =
                                                 FieldBuilder::Options{})
  {
    ConfigValidator::ValidateOrThrow(config);

    SimulationContext ctx(config);
    MaterialBuilder::Build(ctx);
    StructureBuilder::Build(ctx);
    FieldBuilder::Build(ctx, field_opts);
    return ctx;
  }

  static SimulationContext BuildThermoelasticContext(
      const ProblemConfig& config,
      const FieldBuilder::Options& field_opts = FieldBuilder::Options{},
      const TermBuilder::Options& term_opts = TermBuilder::Options{})
  {
    ConfigValidator::ValidateOrThrow(config);

    SimulationContext ctx(config);
    MaterialBuilder::Build(ctx);
    StructureBuilder::Build(ctx);
    FieldBuilder::Build(ctx, field_opts);
    TermBuilder::Build(ctx, term_opts);
    return ctx;
  }

  static SimulationContext BuildSteadyThermoelasticProblemContext(
    const ProblemConfig& config,
    const FieldBuilder::Options& field_opts = FieldBuilder::Options{},
    const TermBuilder::Options& term_opts = TermBuilder::Options{})
  {
    ConfigValidator::ValidateOrThrow(config);

    SimulationContext ctx(config);
    MaterialBuilder::Build(ctx);
    StructureBuilder::Build(ctx);
    FieldBuilder::Build(ctx, field_opts);
    ProblemBuilder::BuildSteadyThermalProblem(ctx);
    TermBuilder::Build(ctx, term_opts);
    ProblemBuilder::BuildSteadyThermoelasticProblem(ctx);
    return ctx;
  }

};

} // namespace gsheet3d::app