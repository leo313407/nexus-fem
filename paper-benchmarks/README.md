# Paper Reproducibility Materials

This directory provides the reproducibility materials accompanying:

> J. Sun, Z. Li, and P. Shen, *NEXUS: Declarative multiphysics finite elements with consistent analytical linearization and portable CPU/GPU execution*, Computer Physics Communications (submitted, 2026).

## Contents

### 1. Matched Native MFEM 4.9 C++ Baseline & Direct Field Comparison (`native_mfem/`)
- `native_mfem/CMakeLists.txt` and `native_mfem/native_mfem_heat.cpp` (226 non-comment SLOC): hand-written native MFEM 4.9 C++ implementation of nonlinear thermal conduction ($k(T) = 1 + 0.2(T-1)$) with identical partial assembly, analytical Jacobian--vector product, and BoomerAMG preconditioning used in Section 6.1 (Table 4 and Fig. 15).
- `native_mfem/native_mfem_fielddiff.cpp`: direct $L^2(\Omega)$ and nodal field-difference evaluator comparing converged NEXUS and native MFEM 4.9 GridFunctions on the same finite-element space (`tab04_native_mfem_direct_l2.csv`).
- Matched NEXUS YAML inputs live in `inputs/native_mfem_matched/`.

### 2. Independent SciPy Finite-Volume Reference Solver (`scipy_fv/`)
- `scipy_fv/scipy_fv_ref.py`: standalone Python/SciPy cell-centered finite-volume solver for the 2D simplified PWR steady state and coupled transients under the matched strictly axial flow model ($G_x = 0$, matching `MassFlux.cpp` and `EnthalpyFlux.cpp`; pass `--lateral` to enable 2D lateral buoyancy crossflow sensitivity) used in Section 5 (Figs. 11 & 14, Table 3).

### 3. Verification and Analysis Scripts (`scripts/`)
- `scripts/run_state_source_verify.py`: reproduces the $8^2$ $Q_1$ state-source differentiation suite (GMRES relative tolerance $10^{-13}$, absolute $10^{-15}$) on CPU and CUDA, including the five selected active/frozen pairings, frozen-value sensitivity checks, staggered and multi-sweep Picard `Snapshot`-versus-`Accepted` separation, and rollback checks (`tab_state_source_verification.csv`, Section 4.1 Table 2).
- `scripts/extract_timing_categories.py`: extracts the nine non-overlapping solve-time categories derived from nested performance timers in a profiled NEXUS `metrics.json` (Supplementary Section S2 & Table S4).

### 4. Declarative YAML Benchmark Inputs (`inputs/`)
- `inputs/native_mfem_matched/` — matched nonlinear conduction inputs ($p=1,2$, $400^2$, CPU/CUDA) for Section 6.1.
- `inputs/scaling/` — $400^2$ assembly-mode scaling inputs (conduction $p=2$, mixed $\mathrm{RT}_1$--$L^2$--$H^1$ Darcy--heat) and strongly nonlinear Darcy--heat ($\gamma = 1.0$, Newton/Anderson/Picard) inputs for Sections 4.1 & 6.2.
- `inputs/simplified_pwr/` — out-of-tree 2D simplified PWR steady-state (`100^2`, `200^2`, `400^2`, Picard/Anderson/Newton, matched CPU `ILU(0)` and `ILU(1)+RCM`, constant vs. Eisenstat--Walker), steady-hold, reactivity-ramp transient (`const`, `EW`, `EW+r3`), and inlet-cooling transient + checkpoint/restart inputs for Sections 5, 6.3, and 6.4.

### 5. Benchmark Audit Datasets (`data/`)
All published tables and figures are backed by the CSV datasets in `data/`:
- `data_fig02b_pwr_iteration_convergence.csv` — per-iteration nonlinear residual histories (Fig. 4).
- `tab_state_source_verification.csv` — state-source tangent, frozen-value sensitivity, and `Snapshot`-vs-`Accepted` separation verification on CPU and CUDA (Section 4.1 Table 2).
- `tab02_verification_orders.csv` & `tab02b_newton_quadratic_orders.csv` — JVP, spatial/temporal order, and local quadratic Newton order data (Table 3, Figs. 3--6).
- `tab03_pwr_steady_verification.csv` — 2D simplified PWR mesh convergence, 4-point Gauss conservation closure, and matched axial-flow SciPy FV cross-check (Section 5, Fig. 12).
- `tab04_native_mfem_overhead.csv` & `tab04_native_mfem_direct_l2.csv` — NEXUS vs. native MFEM 4.9 timing and direct $L^2(\Omega)$ field differences (Section 6.1, Fig. 15).
- `tab05a_largest_mesh_assembly.csv` & `tab05b_boomeramg_strong_scaling.csv` — $400^2$ assembly scaling and 1--16-core BoomerAMG strong scaling (Section 6.2, Figs. 16--17).
- `tab06a_pwr_strategy_synergy.csv`, `tab06b_pwr_scaling.csv`, & `tab06c_inexact_newton_transient.csv` — 2D simplified PWR strategy synergy (including matched `ILU(0)` CPU/CUDA rows), $50^2 \to 400^2$ scaling (including $n=6$ $400^2$ CUDA EW), and transient EW/PC-reuse ablation (Sections 6.3--6.4, Figs. 18 & 20).
- `tabS02_assembly_strong_full.csv`, `tabS03a_pwr_darcy_full.csv`, & `tabS03b_exclusive_micro_profile.csv` — full $25^2 \to 400^2$ timing cohorts and nine-category nested-timer solve profiles (Fig. 19, Supplementary Tables S3--S4).
- `raw_repetitions.csv` — complete per-repetition unprofiled timing records (753 runs across all 128 cohorts; `gpu_peak_mib` is populated only on single/polled runs and left blank on unprofiled $n=6$ timed runs to avoid NVML polling overhead).
- `ew400_vram_polling.csv` — dedicated six-repeat `nvidia-smi`-polled GPU peak memory verification for $400^2$ CUDA EW (6/6 repeats at `4,638.0 MiB`).

## Provenance Note (Module Rename Mapping)
During preparation of the public release, the out-of-tree reactor benchmark module was renamed from its earlier internal prototype identifier (`simplified_htgr`, frozen timing binary SHA-256 prefix `766b0289`) to `simplified_pwr` (public release binary SHA-256 prefix `eea3a2e0`) with no change to the governing PDEs, material laws, or solver algorithms. Equivalence was verified directly on the $100^2$ steady-state benchmark (`660.052598159121 MW/m` vs. `660.052598159127 MW/m`, relative difference $< 10^{-14}$), generalized eigenvalue criticality ($k_{\mathrm{eff}} = 0.99999999999949$), and $20^2$ six-step transactional checkpoint/restart (`max_rel_diff = 0.0`).
