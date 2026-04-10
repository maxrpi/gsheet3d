#include "gsheet3d/app/model/material_library.hpp"

namespace gsheet3d::app
{
namespace
{

double ComputeLambda(double E, double nu)
{
  return E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
}

double ComputeMu(double E, double nu)
{
  return E / (2.0 * (1.0 + nu));
}

} // namespace

void MaterialLibrary::Load(const std::map<std::string, MaterialConfig>& materials)
{
  materials_.clear();
  owned_coefficients_.clear();

  for (const auto& [name, cfg] : materials)
  {
    materials_.emplace(name, cfg);
  }
}

bool MaterialLibrary::HasMaterial(const std::string& name) const
{
  return materials_.find(name) != materials_.end();
}

const MaterialConfig& MaterialLibrary::GetMaterial(const std::string& name) const
{
  auto it = materials_.find(name);
  if (it == materials_.end())
  {
    throw std::runtime_error("Material '" + name + "' not found.");
  }
  return it->second;
}

mfem::Coefficient& MaterialLibrary::MakeScalarCoefficient(double value)
{
  auto coeff = std::make_unique<mfem::ConstantCoefficient>(value);
  mfem::Coefficient& ref = *coeff;
  owned_coefficients_.push_back(std::move(coeff));
  return ref;
}

mfem::Coefficient& MaterialLibrary::MakeBulkLambdaCoefficient(const std::string& material_name)
{
  const auto& mech = RequireBulkMechanical(material_name);
  const double E = RequireParameter(mech, material_name, "E");
  const double nu = RequireParameter(mech, material_name, "nu");
  return MakeScalarCoefficient(ComputeLambda(E, nu));
}

mfem::Coefficient& MaterialLibrary::MakeBulkMuCoefficient(const std::string& material_name)
{
  const auto& mech = RequireBulkMechanical(material_name);
  const double E = RequireParameter(mech, material_name, "E");
  const double nu = RequireParameter(mech, material_name, "nu");
  return MakeScalarCoefficient(ComputeMu(E, nu));
}

mfem::Coefficient& MaterialLibrary::MakeBulkAlphaCoefficient(const std::string& material_name)
{
  const auto& thermo = RequireBulkThermoelastic(material_name);
  const double alpha = RequireParameter(thermo, material_name, "alpha");
  return MakeScalarCoefficient(alpha);
}

mfem::Coefficient& MaterialLibrary::MakeSheetLambdaCoefficient(const std::string& material_name)
{
  const auto& mech = RequireSheetMechanical(material_name);
  const double E = RequireParameter(mech, material_name, "E");
  const double nu = RequireParameter(mech, material_name, "nu");
  return MakeScalarCoefficient(ComputeLambda(E, nu));
}

mfem::Coefficient& MaterialLibrary::MakeSheetMuCoefficient(const std::string& material_name)
{
  const auto& mech = RequireSheetMechanical(material_name);
  const double E = RequireParameter(mech, material_name, "E");
  const double nu = RequireParameter(mech, material_name, "nu");
  return MakeScalarCoefficient(ComputeMu(E, nu));
}

mfem::Coefficient& MaterialLibrary::MakeSheetAlphaCoefficient(const std::string& material_name)
{
  const auto& thermo = RequireSheetThermoelastic(material_name);
  const double alpha = RequireParameter(thermo, material_name, "alpha");
  return MakeScalarCoefficient(alpha);
}

double MaterialLibrary::GetBulkYoungsModulus(const std::string& material_name) const
{
  const auto& mech = RequireBulkMechanical(material_name);
  return RequireParameter(mech, material_name, "E");
}

double MaterialLibrary::GetBulkPoissonsRatio(const std::string& material_name) const
{
  const auto& mech = RequireBulkMechanical(material_name);
  return RequireParameter(mech, material_name, "nu");
}

double MaterialLibrary::GetSheetYoungsModulus(const std::string& material_name) const
{
  const auto& mech = RequireSheetMechanical(material_name);
  return RequireParameter(mech, material_name, "E");
}

double MaterialLibrary::GetSheetPoissonsRatio(const std::string& material_name) const
{
  const auto& mech = RequireSheetMechanical(material_name);
  return RequireParameter(mech, material_name, "nu");
}

double MaterialLibrary::GetBulkReferenceTemperature(const std::string& material_name) const
{
  const auto& thermo = RequireBulkThermoelastic(material_name);
  return RequireParameter(thermo, material_name, "T_ref");
}

double MaterialLibrary::GetSheetReferenceTemperature(const std::string& material_name) const
{
  const auto& thermo = RequireSheetThermoelastic(material_name);
  return RequireParameter(thermo, material_name, "T_ref");
}

double MaterialLibrary::GetSheetThickness(const std::string& material_name) const
{
  const auto& mech = RequireSheetMechanical(material_name);
  return RequireParameter(mech, material_name, "thickness");
}

const ConstitutiveModelConfig& MaterialLibrary::RequireBulkMechanical(const std::string& material_name) const
{
  const auto& mat = GetMaterial(material_name);
  if (!mat.bulk_mechanical)
  {
    throw std::runtime_error("Material '" + material_name + "' is missing bulk_mechanical.");
  }
  return *mat.bulk_mechanical;
}

const ConstitutiveModelConfig& MaterialLibrary::RequireBulkThermoelastic(const std::string& material_name) const
{
  const auto& mat = GetMaterial(material_name);
  if (!mat.bulk_thermoelastic)
  {
    throw std::runtime_error("Material '" + material_name + "' is missing bulk_thermoelastic.");
  }
  return *mat.bulk_thermoelastic;
}

const ConstitutiveModelConfig& MaterialLibrary::RequireSheetMechanical(const std::string& material_name) const
{
  const auto& mat = GetMaterial(material_name);
  if (!mat.sheet_mechanical)
  {
    throw std::runtime_error("Material '" + material_name + "' is missing sheet_mechanical.");
  }
  return *mat.sheet_mechanical;
}

const ConstitutiveModelConfig& MaterialLibrary::RequireSheetThermoelastic(const std::string& material_name) const
{
  const auto& mat = GetMaterial(material_name);
  if (!mat.sheet_thermoelastic)
  {
    throw std::runtime_error("Material '" + material_name + "' is missing sheet_thermoelastic.");
  }
  return *mat.sheet_thermoelastic;
}

double MaterialLibrary::RequireParameter(const ConstitutiveModelConfig& cfg,
                                         const std::string& material_name,
                                         const std::string& param_name)
{
  auto it = cfg.parameters.find(param_name);
  if (it == cfg.parameters.end())
  {
    throw std::runtime_error("Material '" + material_name +
                             "' is missing parameter '" + param_name + "'.");
  }
  return it->second;
}

} // namespace gsheet3d::app