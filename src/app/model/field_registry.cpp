#include "gsheet3d/app/model/field_registry.hpp"

namespace gsheet3d::app
{

ScalarField& FieldRegistry::AddScalar(std::unique_ptr<ScalarField> field)
{
  if (!field)
  {
    throw std::runtime_error("FieldRegistry::AddScalar received null field.");
  }

  const std::string name = field->Name();
  auto [it, inserted] = scalars_.emplace(name, std::move(field));
  if (!inserted)
  {
    throw std::runtime_error("Scalar field '" + name + "' already exists.");
  }
  return *(it->second);
}

VectorField& FieldRegistry::AddVector(std::unique_ptr<VectorField> field)
{
  if (!field)
  {
    throw std::runtime_error("FieldRegistry::AddVector received null field.");
  }

  const std::string name = field->Name();
  auto [it, inserted] = vectors_.emplace(name, std::move(field));
  if (!inserted)
  {
    throw std::runtime_error("Vector field '" + name + "' already exists.");
  }
  return *(it->second);
}

bool FieldRegistry::HasScalar(const std::string& name) const
{
  return scalars_.find(name) != scalars_.end();
}

bool FieldRegistry::HasVector(const std::string& name) const
{
  return vectors_.find(name) != vectors_.end();
}

ScalarField& FieldRegistry::GetScalar(const std::string& name)
{
  auto it = scalars_.find(name);
  if (it == scalars_.end())
  {
    throw std::runtime_error("Scalar field '" + name + "' not found.");
  }
  return *(it->second);
}

const ScalarField& FieldRegistry::GetScalar(const std::string& name) const
{
  auto it = scalars_.find(name);
  if (it == scalars_.end())
  {
    throw std::runtime_error("Scalar field '" + name + "' not found.");
  }
  return *(it->second);
}

VectorField& FieldRegistry::GetVector(const std::string& name)
{
  auto it = vectors_.find(name);
  if (it == vectors_.end())
  {
    throw std::runtime_error("Vector field '" + name + "' not found.");
  }
  return *(it->second);
}

const VectorField& FieldRegistry::GetVector(const std::string& name) const
{
  auto it = vectors_.find(name);
  if (it == vectors_.end())
  {
    throw std::runtime_error("Vector field '" + name + "' not found.");
  }
  return *(it->second);
}

} // namespace gsheet3d::app