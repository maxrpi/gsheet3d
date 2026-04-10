#include "gsheet3d/app/model/term_registry.hpp"

#include <stdexcept>

namespace gsheet3d::app
{

gsheet3d::VectorLinearTerm& TermRegistry::AddVectorLinear(
    const std::string& name,
    std::unique_ptr<gsheet3d::VectorLinearTerm> term)
{
  if (!term)
  {
    throw std::runtime_error("TermRegistry::AddVectorLinear received null term.");
  }

  auto [it, inserted] = vector_linear_terms_.emplace(name, std::move(term));
  if (!inserted)
  {
    throw std::runtime_error("Vector linear term '" + name + "' already exists.");
  }
  return *(it->second);
}

gsheet3d::BlockCouplingTerm& TermRegistry::AddBlockCoupling(
    const std::string& name,
    std::unique_ptr<gsheet3d::BlockCouplingTerm> term)
{
  if (!term)
  {
    throw std::runtime_error("TermRegistry::AddBlockCoupling received null term.");
  }

  auto [it, inserted] = block_coupling_terms_.emplace(name, std::move(term));
  if (!inserted)
  {
    throw std::runtime_error("Block coupling term '" + name + "' already exists.");
  }
  return *(it->second);
}

bool TermRegistry::HasVectorLinear(const std::string& name) const
{
  return vector_linear_terms_.find(name) != vector_linear_terms_.end();
}

bool TermRegistry::HasBlockCoupling(const std::string& name) const
{
  return block_coupling_terms_.find(name) != block_coupling_terms_.end();
}

gsheet3d::VectorLinearTerm& TermRegistry::GetVectorLinear(const std::string& name)
{
  auto it = vector_linear_terms_.find(name);
  if (it == vector_linear_terms_.end())
  {
    throw std::runtime_error("Vector linear term '" + name + "' not found.");
  }
  return *(it->second);
}

const gsheet3d::VectorLinearTerm& TermRegistry::GetVectorLinear(const std::string& name) const
{
  auto it = vector_linear_terms_.find(name);
  if (it == vector_linear_terms_.end())
  {
    throw std::runtime_error("Vector linear term '" + name + "' not found.");
  }
  return *(it->second);
}

gsheet3d::BlockCouplingTerm& TermRegistry::GetBlockCoupling(const std::string& name)
{
  auto it = block_coupling_terms_.find(name);
  if (it == block_coupling_terms_.end())
  {
    throw std::runtime_error("Block coupling term '" + name + "' not found.");
  }
  return *(it->second);
}

const gsheet3d::BlockCouplingTerm& TermRegistry::GetBlockCoupling(const std::string& name) const
{
  auto it = block_coupling_terms_.find(name);
  if (it == block_coupling_terms_.end())
  {
    throw std::runtime_error("Block coupling term '" + name + "' not found.");
  }
  return *(it->second);
}

std::vector<gsheet3d::VectorLinearTerm*> TermRegistry::AllVectorLinear()
{
  std::vector<gsheet3d::VectorLinearTerm*> out;
  out.reserve(vector_linear_terms_.size());
  for (auto& [name, ptr] : vector_linear_terms_)
  {
    (void)name;
    out.push_back(ptr.get());
  }
  return out;
}

std::vector<const gsheet3d::VectorLinearTerm*> TermRegistry::AllVectorLinear() const
{
  std::vector<const gsheet3d::VectorLinearTerm*> out;
  out.reserve(vector_linear_terms_.size());
  for (const auto& [name, ptr] : vector_linear_terms_)
  {
    (void)name;
    out.push_back(ptr.get());
  }
  return out;
}

std::vector<gsheet3d::BlockCouplingTerm*> TermRegistry::AllBlockCoupling()
{
  std::vector<gsheet3d::BlockCouplingTerm*> out;
  out.reserve(block_coupling_terms_.size());
  for (auto& [name, ptr] : block_coupling_terms_)
  {
    (void)name;
    out.push_back(ptr.get());
  }
  return out;
}

std::vector<const gsheet3d::BlockCouplingTerm*> TermRegistry::AllBlockCoupling() const
{
  std::vector<const gsheet3d::BlockCouplingTerm*> out;
  out.reserve(block_coupling_terms_.size());
  for (const auto& [name, ptr] : block_coupling_terms_)
  {
    (void)name;
    out.push_back(ptr.get());
  }
  return out;
}

} // namespace gsheet3d::app