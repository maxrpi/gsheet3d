#pragma once

#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

#include "gsheet3d/terms/block_coupling_term.hpp"
#include "gsheet3d/terms/linear_term.hpp"

namespace gsheet3d::app
{

class TermRegistry
{
public:
  gsheet3d::VectorLinearTerm& AddVectorLinear(
      const std::string& name,
      std::unique_ptr<gsheet3d::VectorLinearTerm> term);

  gsheet3d::BlockCouplingTerm& AddBlockCoupling(
      const std::string& name,
      std::unique_ptr<gsheet3d::BlockCouplingTerm> term);

  bool HasVectorLinear(const std::string& name) const;
  bool HasBlockCoupling(const std::string& name) const;

  gsheet3d::VectorLinearTerm& GetVectorLinear(const std::string& name);
  const gsheet3d::VectorLinearTerm& GetVectorLinear(const std::string& name) const;

  gsheet3d::BlockCouplingTerm& GetBlockCoupling(const std::string& name);
  const gsheet3d::BlockCouplingTerm& GetBlockCoupling(const std::string& name) const;

  std::vector<gsheet3d::VectorLinearTerm*> AllVectorLinear();
  std::vector<const gsheet3d::VectorLinearTerm*> AllVectorLinear() const;

  std::vector<gsheet3d::BlockCouplingTerm*> AllBlockCoupling();
  std::vector<const gsheet3d::BlockCouplingTerm*> AllBlockCoupling() const;

private:
  std::unordered_map<std::string, std::unique_ptr<gsheet3d::VectorLinearTerm>> vector_linear_terms_;
  std::unordered_map<std::string, std::unique_ptr<gsheet3d::BlockCouplingTerm>> block_coupling_terms_;
};

} // namespace gsheet3d::app