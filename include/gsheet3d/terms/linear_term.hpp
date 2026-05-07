#pragma once

#include "mfem.hpp"

#include "gsheet3d/bc/marker_utils.hpp"

namespace gsheet3d
{

struct LinearTerm
{
  virtual ~LinearTerm() = default;

  virtual void AddBilinearFormIntegrators(mfem::BilinearForm& a) const = 0;
  virtual void AddLinearFormIntegrators(mfem::LinearForm& b) const = 0;

protected:
  mfem::Array<int>& DomainMarker(const mfem::Mesh& mesh,
                                       const mfem::Array<int>& domain_attributes) const
  {
    domain_marker_ = MakeDomainMarker(mesh, domain_attributes);
    return domain_marker_;
  }

  mfem::Array<int>& BoundaryMarker(const mfem::Mesh& mesh,
                                         const mfem::Array<int>& boundary_attributes) const
  {
    boundary_marker_ = MakeBoundaryMarker(mesh, boundary_attributes);
    return boundary_marker_;
  }

private:
  // MFEM stores marker pointers/references until form assembly. These cannot be
  // local temporaries inside AddBilinearFormIntegrators/AddLinearFormIntegrators.
  mutable mfem::Array<int> domain_marker_;
  mutable mfem::Array<int> boundary_marker_;
};

struct ScalarLinearTerm : public LinearTerm
{
  virtual ~ScalarLinearTerm() = default;
};

struct VectorLinearTerm : public LinearTerm
{
  virtual ~VectorLinearTerm() = default;
};

} // namespace gsheet3d