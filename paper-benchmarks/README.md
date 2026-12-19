# Paper Reproducibility Materials

This directory provides the reproducibility materials accompanying:

> J. Sun, Z. Li, and P. Shen, *NEXUS: Declarative multiphysics finite elements with consistent analytical linearization and portable CPU/GPU execution*, Computer Physics Communications (submitted, 2026).

## Quick Mapping to Manuscript Tables and Figures

| Manuscript Item | Program / Script | Input / Flag | Archived Data File |
|---|---|---|---|
| Table 2 (State-source & separation) | `scripts/run_state_source_verify.py` | Auto-generated $8^2$ cases (`--nexus-bin`) | `data/tab_state_source_verification.csv`, `data/tab_state_source_separation.csv` |
| Table 3 & Figs. 3--6 (Orders & Newton) | `nexus`, `nexus_simplified_pwr` | `inputs/scaling/`, `inputs/simplified_pwr/` | `data/tab02_verification_orders.csv`, `data/tab02b_newton_quadratic_orders.csv`, `data/data_fig02b_pwr_iteration_convergence.csv` |
| Table 4 & Figs. 10--14 (2D PWR & FV) | `nexus_simplified_pwr`, `scipy_fv/scipy_fv_ref.py` | `inputs/simplified_pwr/`, `--n400` (optional `--lateral`) | `data/tab03_pwr_steady_verification.csv` |
| Table 5 & Fig. 15 (Native MFEM overhead) | `native_mfem/native_mfem_heat.cpp`, `native_mfem/native_mfem_fielddiff.cpp` | `inputs/native_mfem_matched/` | `data/tab04_native_mfem_overhead.csv`, `data/tab04_native_mfem_direct_l2.csv` |
| Table 6 & Figs. 16--17 (Assembly & AMG) | `nexus` | `inputs/scaling/` | `data/tab05a_largest_mesh_assembly.csv`, `data/tab05b_boomeramg_strong_scaling.csv`, `data/tabS02_assembly_strong_full.csv` |
| Table 7 & Figs. 18, 20 (PWR perf. & EW) | `nexus_simplified_pwr` | `inputs/simplified_pwr/` (incl. `*_cpu_ilu0.yaml`) | `data/tab06a_pwr_strategy_synergy.csv`, `data/tab06b_pwr_scaling.csv`, `data/tab06c_inexact_newton_transient.csv`, `data/raw_repetitions.csv`, `data/ew400_vram_polling.csv` |
| Fig. 19 & Table S4 (9-category profiles) | `scripts/extract_timing_categories.py` | Profiled `metrics.json` | `data/tabS03b_exclusive_micro_profile.csv` |

## Contents

### 1. Matched Native MFEM 4.9 C++ Baseline & Direct Field Comparison (`native_mfem/`)
- `native_mfem/CMakeLists.txt` and `native_mfem/native_mfem_heat.cpp` (226 non-comment SLOC): hand-written native MFEM 4.9 C++ implementation of nonlinear thermal conduction ($k(T) = 1 + 0.2(T-1)$) with matched partial assembly, analytical Jacobian--vector product, and BoomerAMG preconditioning (Section 6.1, Table 5, Fig. 15).
- `native_mfem/native_mfem_fielddiff.cpp`: direct $L^2(\Omega)$ and nodal field-difference evaluator comparing converged NEXUS and native MFEM 4.9 GridFunctions on the same finite-element space (`data/tab04_native_mfem_direct_l2.csv`).
- Matched NEXUS YAML inputs live in `inputs/native_mfem_matched/`.

### 2. Independent SciPy Finite-Volume Reference Solver (`scipy_fv/`)
- `scipy_fv/scipy_fv_ref.py`: standalone Python/SciPy cell-centered finite-volume solver for the 2D simplified PWR steady state and coupled transients under the matched strictly axial flow model ($G_x = 0$, matching `MassFlux.cpp` and `EnthalpyFlux.cpp`; pass `--n400` to include the $400^2$ chord-Newton solve and `--lateral` to enable 2D lateral crossflow sensitivity) used in Section 5 (Table 4, Figs. 11 & 14).

### 3. Verification and Analysis Scripts (`scripts/`)
- `scripts/run_state_source_verify.py`: reproduces the $8^2$ $Q_1$ state-source differentiation suite (GMRES relative tolerance $10^{-13}$, absolute $10^{-15}$) on CPU and CUDA, including the five active/frozen pairings, frozen-value sensitivity checks, staggered `Snapshot`-versus-`Accepted` separation, same-model five-sweep Picard evolution, and rollback checks (Section 4.1, Table 2).
- `scripts/extract_timing_categories.py`: extracts the nine non-overlapping solve-time categories derived from nested performance timers in a profiled NEXUS `metrics.json` (Supplementary Section S2 & Table S4).

### 4. Declarative YAML Benchmark Inputs (`inputs/`)
- `inputs/native_mfem_matched/` — matched nonlinear conduction inputs ($p=1,2$, $400^2$, CPU/CUDA) for Section 6.1.
- `inputs/scaling/` — $400^2$ assembly-mode scaling inputs (conduction $p=2$, mixed $\mathrm{RT}_1$--$L^2$--$H^1$ Darcy--heat) and strongly nonlinear Darcy--heat ($\gamma = 1.0$, Newton/Anderson/Picard) inputs for Sections 4.1 & 6.2.
- `inputs/simplified_pwr/` — out-of-tree 2D simplified PWR steady-state (`100^2`, `200^2`, `400^2`, Picard/Anderson/Newton, matched CPU `ILU(0)` and `ILU(1)+RCM`, constant vs. Eisenstat--Walker), steady-hold, reactivity-ramp transient (`const`, `EW`, `EW+r3`), and inlet-cooling transient + checkpoint/restart inputs for Sections 5, 6.3, and 6.4.

### 5. Benchmark Audit Datasets (`data/`)
All published tables and figures are backed by the CSV datasets in `data/`:
- `raw_repetitions.csv` — 753 per-repetition unprofiled timing records across 128 cohorts (`gpu_peak_mib` is populated on single/polled runs and left blank on unprofiled $n=6$ timed runs).
- `ew400_vram_polling.csv` — six dedicated `nvidia-smi`-polled runs verifying peak sampled per-process GPU memory (`4,638.0 MiB` on 6/6 repeats) for $400^2$ CUDA EW.

## Provenance Note (Module Rename Mapping)
During preparation of the public release, the out-of-tree reactor module was renamed from its earlier internal prototype identifier (`simplified_htgr`, frozen timing binary SHA-256 prefix `766b0289`) to `simplified_pwr` (public release binary SHA-256 prefix `eea3a2e0`) with identical governing PDEs, material laws, and solver algorithms. On the $100^2$ steady-state PWR benchmark, same-device cross-version runs reproduce total power identically (`660.052598159121 MW/m` on CPU), while same-version CPU-versus-CUDA runs agree to `< 10^{-14}` relative difference (`660.052598159121` vs. `660.052598159127 MW/m`), alongside criticality ($k_{\mathrm{eff}} = 0.99999999999949$) and $20^2$ six-step checkpoint/restart (`max_rel_diff = 0.0`).
