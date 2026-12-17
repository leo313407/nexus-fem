# Paper Reproducibility Materials

This directory provides the reproducibility materials accompanying:

> J. Sun and Z. Li, *NEXUS: Declarative physics authoring, automatic analytical linearization, and portable CPU/GPU execution for coupled multiphysics finite elements*, Computer Physics Communications (submitted, 2026).

## Contents

### 1. Matched Native MFEM 4.9 C++ Baseline (`native_mfem/`)
- `native_mfem/CMakeLists.txt` and `native_mfem/native_mfem_heat.cpp` (226 non-comment SLOC): hand-written native MFEM 4.9 C++ implementation of nonlinear thermal conduction ($k(T) = 1 + 0.1(T-1)^2$) with identical partial assembly, analytical Jacobian--vector product, and BoomerAMG preconditioning used in Section 6.1 (Table 4 and Fig. 15).
- Matched NEXUS YAML inputs live in `inputs/native_mfem_matched/`.

### 2. Independent SciPy Finite-Volume Reference Solver (`scipy_fv/`)
- `scipy_fv/scipy_fv_ref.py`: standalone Python/SciPy cell-centered finite-volume solver for the 2D simplified PWR steady state and coupled transients (Section 5, Figs. 11 & 14, Table 3).

### 3. Declarative YAML Benchmark Inputs (`inputs/`)
- `inputs/native_mfem_matched/` — matched nonlinear conduction inputs ($p=1,2$, $400^2$, CPU/CUDA) for Section 6.1.
- `inputs/scaling/` — $400^2$ assembly-mode scaling inputs (conduction $p=2$, mixed $\mathrm{RT}_1$--$L^2$--$H^1$ Darcy--heat) and strongly nonlinear Darcy--heat ($\gamma = 1.0$, Newton/Anderson/Picard) inputs for Sections 4.1 & 6.2.
- `inputs/simplified_pwr/` — out-of-tree 2D simplified PWR steady-state (`100^2`, `200^2`, `400^2`, Picard/Anderson/Newton, constant vs. Eisenstat--Walker), steady-hold, reactivity-ramp transient (`const`, `EW`, `EW+r3`), and inlet-cooling transient + checkpoint/restart inputs for Sections 5, 6.3, and 6.4.

### 4. Benchmark Audit Datasets (`data/`)
All published tables and figures are backed by the CSV datasets in `data/`:
- `data_fig02b_pwr_iteration_convergence.csv` — per-iteration nonlinear residual histories (Fig. 4).
- `tab02_verification_orders.csv` & `tab02b_newton_quadratic_orders.csv` — JVP, spatial/temporal order, and local quadratic Newton order data (Table 2, Figs. 3--6).
- `tab03_pwr_steady_verification.csv` — 2D simplified PWR mesh convergence, 4-point Gauss conservation closure, and SciPy FV cross-check (Table 3, Fig. 12).
- `tab04_native_mfem_overhead.csv` — NEXUS vs. native MFEM 4.9 timing and $L^2$ agreement (Table 4, Fig. 15).
- `tab05a_largest_mesh_assembly.csv` & `tab05b_boomeramg_strong_scaling.csv` — $400^2$ assembly scaling and 1--16-core BoomerAMG strong scaling (Table 5, Figs. 16--17).
- `tab06a_pwr_strategy_synergy.csv`, `tab06b_pwr_scaling.csv`, & `tab06c_inexact_newton_transient.csv` — 2D simplified PWR strategy synergy, $50^2 \to 400^2$ scaling, and transient EW/PC-reuse ablation (Table 6, Figs. 18 & 20).
- `tabS02_assembly_strong_full.csv`, `tabS03a_pwr_darcy_full.csv`, & `tabS03b_exclusive_micro_profile.csv` — full $25^2 \to 400^2$ timing cohorts and 9-bucket disjoint exclusive leaf-level solve micro-profiles (Fig. 19, Supplementary Tables S3--S4).
