#include <exception>
#include <iostream>
#include <string>

#include "gsheet3d/app/io/output_writer.hpp"
#include "gsheet3d/app/io/yaml_reader.hpp"
#include "gsheet3d/app/run/runtime_build.hpp"

namespace
{

void PrintUsage()
{
  std::cerr << "Usage:\n"
            << "  gsheet3d run <config.yaml>\n";
}

} // namespace

int main(int argc, char** argv)
{
  if (argc != 3)
  {
    PrintUsage();
    return 1;
  }

  const std::string command = argv[1];
  const std::string config_file = argv[2];

  if (command != "run")
  {
    PrintUsage();
    return 1;
  }

  try
  {
    auto cfg = gsheet3d::app::YAMLReader::ReadFile(config_file);

    auto ctx =
        gsheet3d::app::RuntimeBuild::BuildSteadyThermoelasticProblemContext(cfg);
    if (ctx.steady_thermal_problem != nullptr)
    {
      ctx.steady_thermal_problem->Solve();
    }


    if (ctx.steady_block_vector_problem == nullptr)
    {
      throw std::runtime_error("Runtime build did not create a steady block vector problem.");
    }

    ctx.steady_block_vector_problem->Solve();

    gsheet3d::app::OutputWriter::Write(ctx);

    return 0;
  }
  catch (const std::exception& e)
  {
    std::cerr << "gsheet3d: " << e.what() << "\n";
    return 2;
  }
}