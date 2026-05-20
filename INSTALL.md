# GSheet3D Installation Guide

This guide describes how to install and build GSheet3D, including its dependencies and optional components.

---

## Prerequisites

Before installing GSheet3D, ensure you have:

### Required

* **C++17 Compiler** (GCC ≥10, Clang ≥12, MSVC ≥2019)
* **CMake** ≥3.20
* **MFEM** ≥4.8.1 ([https://mfem.org](https://mfem.org))

  * MFEM should be compiled with `MFEM_USE_EXCEPTIONS=YES` if possible
* **MPI** (optional, required for parallel builds or simulations)
* **Python 3.11** (optional for examples and plotting)

### Optional

* **PUMI / SCOREC** for unstructured or CAD-derived meshes ([https://scorec.rpi.edu/software](https://scorec.rpi.edu/software))
* **Catch2** for running unit and integration tests ([https://github.com/catchorg/Catch2](https://github.com/catchorg/Catch2))

---

## Clone Repository

```bash
git clone https://github.com/YourOrg/GSheet3D.git
cd GSheet3D
```

## Configure Build

Configure with CMake. From the repository root:

```bash
cmake -B build -S .
```


Optional flags:

```text
-DMFEM_ROOT=/path/to/mfem  # If MFEM is not in CMAKE_PREFIX_PATH
-DBUILD_TESTING=ON         # Enable unit and integration tests
-DPUMI_ROOT=/path/to/pumi  # Include PUMI support
```

## Build

```bash
cmake --build . -- -j$(nproc)
```

## Run Simulation (Example Command Signature)

gsheet3d run <yaml_config_file> 

* `<yaml_config_file>`: Path to the YAML file describing mesh, materials, BCs, and terms

