#pragma once

#include <stdexcept>
#include <vector>

#include "mfem.hpp"

namespace gsheet3d
{

inline mfem::Array<int>
MakeBoundaryMarker(const mfem::Mesh& mesh, const std::vector<int>& attributes)
{
  mfem::Array<int> marker(mesh.bdr_attributes.Max());
  marker = 0;

  for (int attr : attributes)
  {
    if (attr < 1 || attr > marker.Size())
    {
      throw std::out_of_range("Boundary attribute out of range in MakeBoundaryMarker.");
    }
    marker[attr - 1] = 1;
  }

  return marker;
}

inline mfem::Array<int>
MakeDomainMarker(const mfem::Mesh& mesh, const std::vector<int>& attributes)
{
  mfem::Array<int> marker(mesh.attributes.Max());
  marker = 0;

  for (int attr : attributes)
  {
    if (attr < 1 || attr > marker.Size())
    {
      throw std::out_of_range("Domain attribute out of range in MakeDomainMarker.");
    }
    marker[attr - 1] = 1;
  }

  return marker;
}

} // namespace gsheet3d