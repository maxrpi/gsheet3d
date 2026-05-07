#pragma once

#include "gsheet3d/app/model/simulation_context.hpp"

namespace gsheet3d::app
{

class ProblemBuilder
{
public:
  static void BuildSteadyThermoelasticProblem(SimulationContext& ctx);

private:
  static void AddFields(SimulationContext& ctx,
                        std::vector<VectorField*>& fields);

  static void AddTerms(SimulationContext& ctx,
                       SteadyBlockVectorProblem& problem);

  static void AddEssentialBCs(SimulationContext& ctx,
                              SteadyBlockVectorProblem& problem);

  static void SetSolverOptions(SimulationContext& ctx,
                               SteadyBlockVectorProblem& problem);
};

} // namespace gsheet3d::app