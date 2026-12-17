# Advanced SDK contract qualification

For a new scalar Kernel or Material, start with [the small authoring project](../../../modules/tutorial/README.md). This directory retains the advanced equation, exchange, provider and lifecycle fixtures for advanced state, material and coupling qualification.

The application links the external physics library, Framework and numerical dependencies. It does not link built-in physics modules or the material library. New modules should register physical items with `registerContribution` and select them through composed YAML, as shown in `composed-material.yaml`. The `registerEquation` example qualifies whole equation declarations with explicit schemas; both use the same `ComponentParameterSchema`, point values and analytic directions. The platform owns FE assembly, constraints and solving.

`case.yaml` supplies typed physical values under `systems[].parameters`. Execution controls remain outside that mapping. Use `registry.equationSchema(type)->definitions()` or `--inspect` to query the same metadata used for validation. The example has a required scalar reaction strength and a required field reference.

```sh
cmake -S tests/sdk/advanced -B /tmp/nexus-external \
  -DNEXUS_SOURCE_DIR=/data/nexus \
  -DNexus_DIR=/data/nexus/install/current/lib/cmake/Nexus \
  -DCMAKE_CXX_COMPILER=/usr/local/mpich/bin/mpicxx \
  -DCMAKE_CUDA_COMPILER=/usr/local/cuda-13.3/bin/nvcc \
  -DCMAKE_CUDA_HOST_COMPILER=/usr/bin/g++-13 \
  -DCUDAToolkit_ROOT=/usr/local/cuda-13.3 \
  -DCMAKE_CUDA_ARCHITECTURES=120-real -DCMAKE_BUILD_TYPE=Release
cmake --build /tmp/nexus-external --target my_simulator -j 6
ctest --test-dir /tmp/nexus-external --output-on-failure
python3 tests/system/check_equation_contract.py \
  --binary /tmp/nexus-external/my_simulator --case tests/sdk/advanced/case.yaml \
  --output /tmp/nexus-external/qualification-cuda --device cuda
```

The CPU backend can run in this CUDA SDK. For an entirely CPU-only SDK, build and install Nexus against a CPU-only MFEM/dependency installation. The consumer inherits its SDK CUDA capability. Do not mix CPU and CUDA MFEM class layouts. Runtime MPI/CUDA checks follow the environment approval rules.

Qualification covers the positive solution and tangent plus missing parameters, incorrect types, unknown parameters, unknown fields and misplaced execution controls. The public interface is source-level; stable binary ABI and dynamic loading are outside this template.

## Analytic scalar materials and state bindings

`material.cpp` defines an independent `PropertyProvider` whose `scalarResponse`
supplies k(T,p), finite scalar input/output contracts, data identity and an exact
direction. The external weak physics declares `k*grad(T)` through the ordinary
`registerEquation` entry. It consumes a `MaterialUse`; Framework binds the fields
and combines delta_k for both JVP and the existing serial CPU/full tangent. No
material enum or constitutive formula is added to Framework.

`material.yaml` binds physical quantities/units, material inputs and current
unknowns through YAML. Changing a material input to `snapshot` or `accepted`
freezes only that material input direction. The pressure equation and temperature
gradient remain current. Accepted uses the independent accepted field store.

```sh
/tmp/nexus-external/my_simulator tests/sdk/advanced/material.yaml --device cuda
python3 tests/system/check_material_response.py \
  --binary /tmp/nexus-external/my_simulator --case tests/sdk/advanced/material.yaml \
  --device cpu --output /tmp/nexus-external/material-contract-cpu
python3 tests/system/check_material_response.py \
  --binary /tmp/nexus-external/my_simulator --case tests/sdk/advanced/material.yaml \
  --device cuda --ranks 2 --output /tmp/nexus-external/material-contract-cuda-mpi2
```

The qualification includes k(T), k(T,p), explicit tangent solving, current,
snapshot, Accepted and uniform inputs, explicit freezing of a value-only material,
and rejection of missing derivatives, unknown bindings, wrong quantities/units,
spaces/components, cross-mesh reads and conflicting refresh policies. CPU/full
explicit tangent qualification runs on one rank; MPI/CUDA use analytic JVP.
See [material-linearization.md](/data/nexus/docs/material-linearization.md) for the
public interfaces and bounded support.

### Reversible member lifecycle

`lifecycle.hpp/.cpp` implements a source-only stateful reaction example using
public weak forms, a private accepted material source and QData, and
`EquationLifecycle::checkpointState()/memberScoped()`. Its formula remains in
the module. `lifecycle.yaml` composes H1 and L2 members that deliberately reuse
local contribution/state/diagnostic names. `a.b` is encoded as `a%2Eb` and has
separate outputs and checkpoint payloads from member `a`.

```sh
/tmp/nexus-external/my_simulator tests/sdk/advanced/lifecycle.yaml --device cpu
python3 tests/system/check_external_lifecycle.py --binary /tmp/nexus-external/my_simulator \
  --case tests/sdk/advanced/lifecycle.yaml --output /tmp/nexus-lifecycle-qualification \
  --device cuda --ranks 2
```

Snapshots capture every owned mutable physical value; committing a local
pending material does not discard the group's independent restore point.
Restore callbacks must be local, and captures must be read-only. Callbacks
that use MPI must preflight fallible local checks before their own MPI work.
Attempt counters remain telemetry; accepted physics and observations roll back.
The example's checkpoint material marker is a uniform scalar by definition.
The qualification also tests stationary observer failures after a prior member
has solved, and unchanged Current fields/physical state after rejection.

新模块优先参考 `composed-material.yaml`：本模块只注册 `external.scalar_flux` 物理项和双依赖材料，YAML 显式选择质量、源、边界、误差观测和字段绑定。`ContributionDescriptor` 负责端口说明与校验，`bindScalarProperty` 消费同一解析材料协议，平台完成链式求导、有限元 JVP/切线及求解。不链接任何内置物理模块。`case.yaml`/`material.yaml` 验证具有显式schema的完整方程声明。

`external_composition_{cpu,cuda}_mpi{1,2}` 验证新组合入口及错误端口/单位/参数；原材料方向、矩阵与JVP资格继续使用原用例，不改变门槛。
## 标准契约与成对交换模板

完整开发步骤和资格门槛见 [模块开发契约](../../../docs/module-development.md)。新增 `exchange.cpp`/`exchange.yaml` 演示通过公开贡献、材料与 YAML 接口注册成对能量交换：温标显式转换、解析交叉导数、Current 联立、Accepted 材料、冻结分区和常容量 BDF 守恒。独立 SDK 的 `external_exchange_*` 测试覆盖 CPU/CUDA、单秩/MPI2；参数仅用于资格，不是高温堆数据。
