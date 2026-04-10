#pragma once

#include <string>

#include "gsheet3d/app/config/problem_config.hpp"

namespace gsheet3d::app
{

class YAMLReader
{
public:
  static ProblemConfig ReadFile(const std::string& path);
};

} // namespace gsheet3d::app