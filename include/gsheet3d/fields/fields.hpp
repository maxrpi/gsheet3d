#pragma once

#include <memory>
#include <string>

#include "mfem.hpp"

namespace gsheet3d
{

struct ScalarField
{
  ScalarField(const std::string &name_, mfem::Mesh &mesh_, int order_)
      : name(name_),
        mesh(mesh_),
        order(order_),
        fec(std::make_unique<mfem::H1_FECollection>(order, mesh.Dimension())),
        fes(std::make_unique<mfem::FiniteElementSpace>(&mesh, fec.get())),
        state(std::make_unique<mfem::GridFunction>(fes.get()))
  {
    *state = 0.0;
  }

  mfem::GridFunction& X() { return *state; }
  const mfem::GridFunction& X() const { return *state; }
  mfem::FiniteElementSpace& FESpace() { return *fes; }
  const mfem::FiniteElementSpace& FESpace() const{ return *fes; }
  mfem::Mesh& Mesh() { return mesh; }
  const mfem::Mesh& Mesh() const { return mesh; }
  const std::string Name() const {return name;}

  std::string name;
  mfem::Mesh &mesh;
  int order;
  std::unique_ptr<mfem::FiniteElementCollection> fec;
  std::unique_ptr<mfem::FiniteElementSpace> fes;
  std::unique_ptr<mfem::GridFunction> state;
};

struct VectorField
{
  VectorField(const std::string &name_, mfem::Mesh &mesh_, int order_, int vdim_ = -1)
      : name(name_),
        mesh(mesh_),
        order(order_),
        vdim(vdim_ > 0 ? vdim_ : mesh.SpaceDimension()),
        fec(std::make_unique<mfem::H1_FECollection>(order, mesh.Dimension())),
        fes(std::make_unique<mfem::FiniteElementSpace>(&mesh, fec.get(), vdim)),
        state(std::make_unique<mfem::GridFunction>(fes.get()))
  {
    *state = 0.0;
  }

  mfem::GridFunction& X() { return *state; }
  const mfem::GridFunction& X() const { return *state; }
  mfem::FiniteElementSpace& FESpace() { return *fes; }
  const mfem::FiniteElementSpace& FESpace() const{ return *fes; }
  mfem::Mesh& Mesh() { return mesh; }
  const mfem::Mesh& Mesh() const { return mesh; }
  const std::string Name() const {return name;}

  std::string name;
  mfem::Mesh &mesh;
  int order;
  int vdim;
  std::unique_ptr<mfem::FiniteElementCollection> fec;
  std::unique_ptr<mfem::FiniteElementSpace> fes;
  std::unique_ptr<mfem::GridFunction> state;
};

} // namespace gsheet3d