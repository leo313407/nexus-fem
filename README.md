# NEXUS

**Declarative physics authoring, automatic analytical linearization, and portable CPU/GPU execution for coupled multiphysics finite elements.**

NEXUS is an open-source, general-purpose C++17/CUDA finite-element multiphysics framework built on [MFEM](https://mfem.org), [hypre](https://github.com/hypre-space/hypre), and MPI. It enforces a strict four-layer separation between:

1. **Application Layer (YAML)** — selects and binds registered physics/material components and directly orchestrates the framework core (steady-state, transient, or eigenvalue problems; solver controls; observations; `cpu` vs. `cuda` backend).
2. **Domain Component & Extension Layer** — combines built-in `Physics Modules` and a physics-independent `MaterialLibrary` with out-of-tree `User SDK Modules` compiled against one relocatable installed SDK.
3. **NEXUS Framework Core** — handles parameter/unit schema validation, finite-element interpolation and quadrature, automatic multi-input material chain-rule Jacobian--vector products (JVPs), element-blocked CPU batching, step-cached tangents, monolithic inexact Newton--Krylov (Eisenstat--Walker Choice 2 + bounded lagged preconditioner reuse) and partitioned Picard/Anderson($m$) solvers, BDF1/BDF2 time integration, coupled steady initialization, and atomic checkpoint/restart.
4. **Execution Backends** — portable CPU/MPI (full or partial assembly, BoomerAMG, local ILU) and single-GPU CUDA (partial assembly, device local ILU).

---

## Repository Structure

| Path | Description |
|---|---|
| `framework/` | NEXUS Framework Core (C++17/CUDA headers and implementation) |
| `materiallibrary/` | Built-in physics-independent constitutive models |
| `modules/` | Built-in physics modules (`diffusion`, `heat_transfer`, `porous_flow`, `neutronics`, `navier_stokes`) and out-of-tree SDK modules (`tutorial`, `neutron_example`, `simplified_pwr`) |
| `apps/nexus/` | Main `nexus` CLI application |
| `cmake/` | CMake build, module registration, boundary checks, and relocatable SDK packaging |
| `examples/` | Declarative YAML examples across built-in modules and the 2D simplified PWR application |
| `tests/` | Unit, integration, SDK, and 2D simplified PWR verification tests |
| `tools/` | Mesh generation and field comparison utilities |
| `docs/` | Authoring, input, material-linearization, equation, and lifecycle contracts |
| `paper-benchmarks/` | Complete reproducibility package for the accompanying *Computer Physics Communications* paper (matched native MFEM 4.9 baseline, independent SciPy FV reference solver, benchmark YAML inputs, and benchmark CSV datasets) |

---

## Requirements

Verified toolchain:
- Linux x86_64 (tested on Ubuntu 24.04 LTS)
- CMake >= 3.28, C++17 compiler (GCC 13.3.0)
- MPI (MPICH 4.3.2)
- MFEM 4.9.0 with hypre 2.33.0
- `yaml-cpp`
- Optional GPU execution: NVIDIA CUDA Toolkit (tested with CUDA 13.4; double precision)

---

## Building and Installing the NEXUS SDK

Point `-DNEXUS_PLATFORM_ROOT` to your dependency installation prefix containing `mfem/` and `hypre/` (and `gslib/` if built with MFEM):

```bash
cmake -S . -B build \
  -DCMAKE_BUILD_TYPE=Release \
  -DNEXUS_PLATFORM_ROOT=/path/to/deps-prefix \
  -DCMAKE_CXX_COMPILER=mpicxx
cmake --build build -j
ctest --test-dir build --output-on-failure
cmake --install build --prefix install/nexus-sdk
```

For CUDA-enabled builds (when MFEM is built with CUDA), pass `-DCMAKE_CUDA_COMPILER=$(which nvcc)` and `-DCMAKE_CUDA_ARCHITECTURES=<arch>` (e.g. `89-real`, `90-real`, or `120-real`). Optional upstream MFEM example/miniapp reference tests are enabled automatically if `-DNEXUS_MFEM_SOURCE_ROOT=/path/to/mfem-4.9` is provided and skipped cleanly otherwise.

---

## Building an Out-of-Tree Physics Module Against the Installed SDK

The 2D simplified PWR core module (`modules/simplified_pwr`) links solely against the installed SDK with zero dependency on the framework source tree:

```bash
cmake -S modules/simplified_pwr -B build-pwr \
  -DCMAKE_BUILD_TYPE=Release \
  -DNexus_DIR=$(pwd)/install/nexus-sdk/lib/cmake/Nexus \
  -DCMAKE_CXX_COMPILER=mpicxx
cmake --build build-pwr -j
ctest --test-dir build-pwr --output-on-failure

# Run a 2D simplified PWR steady-state benchmark
./build-pwr/nexus_simplified_pwr paper-benchmarks/inputs/simplified_pwr/pwr_steady_n100_newton_cpu.yaml --no-vis
```

To switch to GPU execution, set `runtime.device: cuda` in YAML or pass `--device cuda` on the command line.

---

## Reproducing the Paper Benchmarks

See [`paper-benchmarks/README.md`](paper-benchmarks/README.md) for the complete mapping from Sections 4--6 and Tables 2--6 of the *Computer Physics Communications* manuscript to the matched native MFEM 4.9 C++ baseline, independent SciPy finite-volume reference solver, YAML inputs, and benchmark CSV datasets.

---

## License

Licensed under the BSD-3-Clause License. See [`LICENSE`](LICENSE).

## Citation

If you use NEXUS in your research, please cite the accompanying *Computer Physics Communications* paper:

> J. Sun and Z. Li, *NEXUS: Declarative physics authoring, automatic analytical linearization, and portable CPU/GPU execution for coupled multiphysics finite elements*, Computer Physics Communications (submitted, 2026).
