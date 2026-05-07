#pragma once

#include <stdexcept>
#include <string>
#include <vector>

#include "gsheet3d/app/config/problem_config.hpp"

namespace gsheet3d::app
{

class ConfigValidationError : public std::runtime_error
{
public:
  explicit ConfigValidationError(const std::string& msg)
      : std::runtime_error(msg)
  {
  }
};

class ConfigValidator
{
public:
  static void ValidateOrThrow(const ProblemConfig& config);

private:
  static void ValidateStructure(const ProblemConfig& config,
                                std::vector<std::string>& errors);
  static void ValidateMesh(const ProblemConfig& config,
                           std::vector<std::string>& errors);
  static void ValidateMaterials(const ProblemConfig& config,
                                std::vector<std::string>& errors);
  static void ValidateTerms(const ProblemConfig& config,
                            std::vector<std::string>& errors);
  static void ValidateCouplings(const ProblemConfig& config,
                                std::vector<std::string>& errors);
  static void ValidateBoundaryConditions(const ProblemConfig& config,
                                         std::vector<std::string>& errors);
  static void ValidateOutputs(const ProblemConfig& config,
                              std::vector<std::string>& errors);
};

} // namespace gsheet3d::app