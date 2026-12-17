# Scalar H1 volume execution

This is an internal numerical service. Kernel and Material authors continue to use
`nexus/Kernel.hpp`, `nexus/Material.hpp`, and `nexus/Components.hpp`. They do not
construct quadrature, restrictions, packing, or preconditioner storage.

## Declaration and ownership

The existing EquationDefinition remains the sole input. Local material contributions
are lowered once while the original declaration retains physical lifecycle and
material checkpoint ownership. Before views are constructed, the compiler collects
read channels by field, integration rule and state level, and geometry requirements
by exact space and rule. It does not add physical terms or infer missing derivatives.

```mermaid
flowchart TD
  D[EquationDefinition] --> C[Compile actual read and test demand]
  C --> B[Immutable LocalBinding]
  C --> Q[Plan-owned quadrature views]
  Q --> G[Shared immutable H1 geometry]
  B --> E[LocalState: base, trial, accepted, direction]
  S[EvaluationState: sources, versions, per-action cache] --> E
  E --> R[Residual and analytic action]
  E --> T[Existing explicit tangent]
  E --> P[PreconditionerState: approximation and storage]
```

LocalBinding is held as `unique_ptr<const LocalBinding>`: response declaration,
source indices, channel maps, regions and integration rule cannot change during
execution. It borrows const VolumeQuadrature views from the plan's unique owning
pool. View keys include the exact field, rule and ordered channel list. Views and
evaluation-cache owners outlive their borrowing local states.

LocalState owns the immutable Newton base input, frozen response and analytic
linearization; Trial and Accepted inputs are separate buffers. EvaluationState owns
source snapshots, accepted-source values, versions and the per-action interpolation
cache. Current, Snapshot and Accepted have distinct cache identities even when they
share a channel view. Historical reads still require a time-derivative contribution.

PreconditionerState owns the approximate solver, assembly storage, coefficient and
quadrature backing data. Refresh and rollback clear borrowed audit pointers and the
solver before releasing forms and data. Approximation probes and explicit tangent
assembly consume the same local analytic linearization as JVP; their mathematical
roles remain distinct.

## Quadrature and demand

H1QuadratureData owns one reference shape table, optional physical gradients,
weights and element attributes for an exact scalar H1 space/rule/geometry revision.
A Value-only plan neither allocates physical gradients nor interpolates unread
gradient channels. A view asking for gradients from value-only data is rejected.
Scalar H1 spaces still reject mixed order/topology and nontrivial DOF transforms.
No vector H1, hp, arbitrary face response or automatic state transfer was added.

Interpolation is B R P x; integration is its weighted transpose P^T R^T B^T W f.
Channel order, subsets and repeats are supported. The dense basis is materialized
only for an existing explicit assembly request. The general-space fallback also
computes only requested value/gradient/divergence tables.

The structure signature still rejects evaluation after space, binding or geometry
revision changes. Snapshot-boundary recompilation builds a new owner. Explicitly
passing a stale shared H1 handle to a new view is rejected.

## Direction borrowing and invalidation

Sources and channel selection are compiled once, rather than looked up by field
name for every JVP. Compatible read groups interpolate once per action. Only a
single, owned-Current read group whose full ordered mapping exactly matches the
response input can borrow its interpolation buffer as a direction. All other
layouts use the common packing path; frozen directions remain zero only in their
own read slots.

Newton base and Trial inputs never borrow that cache. PC probing and explicit
assembly detach a borrowed direction before writing into it. An action resets its
cache validity; rollback invalidates material bases and requires a fresh Newton
base. Thus removing a direction copy cannot turn a Trial update or PC probe into
a mutation of a stored base or another contribution's input.

## Source responsibilities and experimental controls

- `discrete_plan_impl.hpp`: private compiled bindings and runtime owners.
- `discrete_plan_compile.cpp`: validation, demand collection and immutable bindings.
- `discrete_plan_native.cpp`: existing native operator compilation and reuse.
- `discrete_plan_local.cpp`: source selection, packing, response and analytic base.
- `discrete_plan_action.cpp`: residual, operator and structured block application.
- `discrete_plan_tangent.cpp`: existing serial full tangent assembly.
- `discrete_plan_preconditioner.cpp`: approximation and preconditioner construction.
- `discrete_plan.cpp`: public facade, state, constraints, transactions and diagnostics.
- `h1_quadrature_data.cpp`: reference/geometry data and revision identity.
- `h1_quadrature_view.cpp`: interpolation, transpose and lazy assembly table.
- `volume_quadrature.cpp`: channel validation and general-space fallback.

NEXUS_DISABLE_COMPACT_H1 selects the dense H1 control;
NEXUS_DISABLE_GROUPED_PACK selects per-channel packing;
NEXUS_DISABLE_DEMAND_CHANNELS restores complete input channels;
NEXUS_DISABLE_DIRECTION_VIEWS forces copying of compatible directions.
These environment controls are for separate attribution runs, not YAML physics.

NEXUS_SEPARATE_PLAN_COMPILATION is a CMake attribution control. It changes only
whether the seven private plan implementation files compile separately or through
a generated single CUDA translation unit. Source responsibilities remain separate;
no alternate numerical runtime or CXX/CUDA ABI mixing is introduced. CMake 3.28
cannot perform CUDA unity builds itself, hence the explicit finite generated group.
The final worklog must state which configuration was measured and selected.

## Qualification

The H1 qualification compares independent MFEM mass/diffusion assembly and weighted
transpose on deformed quad/triangle/hex and static nonconforming meshes, P1--P3,
CPU/CUDA and MPI2. It also checks actual Value-only storage, shared views, stale
geometry, trial isolation, and JVP after PC/tangent probes. Material and group tests
cover real Current/Snapshot/Accepted sources, k(T,p), cross directions, invalid
bindings and transactions. Final status and exact identities belong to the stage3B
report; documentation is not a substitute for executing those checks.
