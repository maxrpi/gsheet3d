#pragma once

#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>

#include "gsheet3d/fields/fields.hpp"

namespace gsheet3d::app
{

class FieldRegistry
{
public:
  ScalarField& AddScalar(std::unique_ptr<ScalarField> field);
  VectorField& AddVector(std::unique_ptr<VectorField> field);

  bool HasScalar(const std::string& name) const;
  bool HasVector(const std::string& name) const;

  ScalarField& GetScalar(const std::string& name);
  const ScalarField& GetScalar(const std::string& name) const;

  VectorField& GetVector(const std::string& name);
  const VectorField& GetVector(const std::string& name) const;

private:
  std::unordered_map<std::string, std::unique_ptr<ScalarField>> scalars_;
  std::unordered_map<std::string, std::unique_ptr<VectorField>> vectors_;
};

} // namespace gsheet3d::app