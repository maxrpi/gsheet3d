#pragma once

#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include "mfem.hpp"

#include "gsheet3d/app/config/problem_config.hpp"

namespace gsheet3d::app
{

class MaterialLibrary
{
public:
  void Load(const std::map<std::string, MaterialConfig>& materials);

  bool HasMaterial(const std::string& name) const;

  const MaterialConfig& GetMaterial(const std::string& name) const;

  mfem::Coefficient& MakeScalarCoefficient(double value);

  mfem::Coefficient& MakeBulkLambdaCoefficient(const std::string& material_name);
  mfem::Coefficient& MakeBulkMuCoefficient(const std::string& material_name);
  mfem::Coefficient& MakeBulkAlphaCoefficient(const std::string& material_name);
  mfem::Coefficient& MakeBulkThermalConductivityCoefficient(const std::string& material_name);

  mfem::Coefficient& MakeSheetLambdaCoefficient(const std::string& material_name);
  mfem::Coefficient& MakeSheetMuCoefficient(const std::string& material_name);
  mfem::Coefficient& MakeSheetAlphaCoefficient(const std::string& material_name);

  double GetBulkYoungsModulus(const std::string& material_name) const;
  double GetBulkPoissonsRatio(const std::string& material_name) const;
  double GetBulkAlpha(const std::string& material_name) const;
  double GetBulkThermalConductivity(const std::string& material_name) const;

  double GetSheetYoungsModulus(const std::string& material_name) const;
  double GetSheetPoissonsRatio(const std::string& material_name) const;
  double GetSheetAlpha(const std::string& material_name) const;
  double GetSheetThickness(const std::string& material_name) const;

private:
  const ConstitutiveModelConfig& RequireBulkMechanical(const std::string& material_name) const;
  const ConstitutiveModelConfig& RequireBulkThermoelastic(const std::string& material_name) const;
  const ConstitutiveModelConfig& RequireSheetMechanical(const std::string& material_name) const;
  const ConstitutiveModelConfig& RequireSheetThermoelastic(const std::string& material_name) const;

  static double RequireAnyParameter(const ConstitutiveModelConfig& cfg,
                                    const std::string& material_name,
                                    const std::vector<std::string>& param_names);

  std::unordered_map<std::string, MaterialConfig> materials_;
  std::vector<std::unique_ptr<mfem::Coefficient>> owned_coefficients_;
};

} // namespace gsheet3d::app