# 当前输入契约：case_version 3

输入显式选择已经注册的物理项。系统是 `composed` 或 `transient_composed`，包含具名 `equation.fields/kernels/boundary_conditions/observables`；初始特征平衡与特征问题使用显式 `initial_state/eigenproblem` 声明。Navier/Stokes 保留其专用系统类型。

```yaml
case_version: 3
modules: [tutorial]
meshes: [{name: domain, nx: 8, ny: 8}]
fields:
  - {name: u, mesh: domain, family: H1, order: 1, quantity: concentration, unit: '1', initial_value: 0.7}
systems:
  - name: reaction
    type: composed
    equation:
      fields: [u]
      kernels:
        - name: cubic
          type: CubicReaction
          test_field: u
          parameters: {rate: 2.0}
          bindings:
            concentration: {field: u, unit: '1', time_level: current}
      observables:
        - {name: error, type: l2_error, test_field: u, parameters: {expression: '1'}}
    execution: {check_tangent: true}
    solver: {type: gmres, relative_tolerance: 1.0e-11, max_iterations: 200}
solve: {mode: steady}
```

这个输入由独立教程程序执行。完整可编译工程在 `modules/tutorial`，主程序并不偷偷注册教程物理。

| 位置 | 含义及约束 |
|---|---|
| `parameters` | 当前组件 schema 声明的物理参数；未知、类型错误和非法物理域拒绝 |
| `execution` | 平台 `solve_mode: auto/linear/nonlinear`、`tangent: analytic/assembled/difference`、Newton 容差/次数、残差缩放、BDF 阶数等；禁止混入物理参数 |
| `solver` | Krylov 方法、PC 和线性容差；PC 近似不等于真实切线 |
| `bindings` | 物理端口对应的量、单位、场或显式传递；每个连接唯一 |
| `material_state` | 材料输入的实际来源和时间层；只绑定公式实际使用的输入 |
| `initial_function` | 已注册纯坐标/时间 Function 的名称；平台在真实初始时刻投影 |
| `observables` | 平台观察的场、参考解、事件和频率；输出键由声明名称决定 |

所有项实例必须有唯一名称。标准原生双线性项写 `test_field/trial_field`；`trial_state` 默认为 Current，显式 Snapshot/Accepted 只冻结这一输入方向。Current 必须属于同一求解组，否则建图自动选组或在显式边界处拒绝；分区不是隐式冻结的借口。解析 Kernel/Material 使用具名 bindings 的时间层。无索引 History 不可作为普通读场，BDF 历史通过 storage 声明消费。

命令行只提供 `--execution 系统名.键=值` 和 `--parameter 系统名.键=值`，与文件和 C++ 声明共用类型检查。选择器是实例名，不是类型别名；系统物理参数只适用于注册方程自己的 schema。贡献物理参数直接写在该贡献的 parameters，不通过旧系统平铺键转发。

已删除 `case_version: 2`、scalar/transient_thermal/thermal_conduction 系统预设、thermal.transport 广参数项、thermal.energy.initial/observations 聚合、--system-setting、隐式材料元数据补齐、指标别名和旧检查点读取。活动卡已写出实际展开；历史卡留在历史归档。

类型按 YAML 的实际值校验：数值参数写 `2.0`，表达式文本即使只有常数也写 `expression: '2.0'`。不把带引号的数字偷偷转成物理数值，也不把数值偷偷转换成表达式。

## 标量外边界、储存和伪稳态

局部体/边界项支持 `integration_rule: gauss|nodal`；nodal与显式integration_order互斥。未知场相关外边界用与Kernel相同的bindings/material_state，仍在boundary_conditions中写field/attributes。ValueKernel可选time_derivative，表示BDF1整储存量差分；不是当前容量乘旧字段。响应泛函在observables选择，标量体泛函可选同网格L2/Q0的output_field。详细数学范围见[平台方程](platform-equations.md)。

`solve.initialize: [pressure]`等显式名字列表只做已声明代数一致化。`coupling.field_scales`给字段固定正尺度，`bindings.*.refresh: per_iteration`及`material_state.*.refresh: per_iteration`用于自身Snapshot源反馈。`execution.field_scale/residual_scale`或按方程字段顺序的复数向量控制Newton列/行尺度；未知、非正和布局不匹配均拒绝。`solver.preconditioner: local_ilu`使用同字段局部切线的ILU近似，不改变真实跨字段方向。

`solver.local_ilu`（方程及显式组均可配置）支持`fill_level: 0|1`（默认1）、`reordering: none|rcm`（默认rcm）、`triangular_solve: direct|iterative`（默认direct）。迭代三角求解可另设正整数`lower_iterations`和`upper_iterations`（各默认5）；在direct模式显式给迭代次数会拒绝。未知solver/ILU键、非法枚举/范围，以及对其他PC提供local_ilu参数均拒绝。修改这些选项只改变PC，不改变真实算子、残差、精度或收敛阈值；非默认有效选项进入检查点身份。ILU0、无重排序或少量Jacobi三角迭代可能减弱PC，必须结合真实Krylov收敛和总耗时选择。

`local_ilu`要求并行有限元空间（允许单秩）。对互不共享字段的RT/L2质量–散度鞍点声明，同一配置用于主质量块和近似压力Schur块，其他标量场用于其对角切线块；保留压力零均值处理。数学近似与支持边界见[平台方程](platform-equations.md)。

```yaml
solve: {mode: transient, initialize: [pressure]}
time:
  initial: 0.0
  final: 1.0e12          # 算法失败上限，不是物理终止时间
  dt: 1000.0
  max_steps: 1000
  pseudo_steady:
    residual_tolerance: 1.0e-8
    update_tolerance: 1.0e-8
    balance_tolerance: 1.0e-6
    min_dt: 1.0e-8
    max_dt: 1.0e6
    growth: 2.0
    shrink: 0.5
    max_retries: 12
```

每个参与系统仍须声明 `execution.bdf_order: 1` 和实际time_derivative项。达到时间/步数上限但未满足全部稳态判据时非零退出；失败尝试整体恢复后减步，绝不覆盖上次接受历史。重启沿用time.restart_from、checkpoint_directory/checkpoint_interval和V6身份。

## 耦合非线性稳态初态（`solve.initial_state: steady`）

瞬态工作流支持声明 `solve.initial_state: steady`（默认 `none`）。配置该项时须满足 `solve.mode: transient`，禁止与 `time.pseudo_steady` 或方程级特征初态 `systems[].initial_state` 混用。若 `time.restart_from` 为空，平台在 `TimeDriver` 启动前于整体 `StateTransaction` 保护下将各瞬态系统时间项系数暂置为 `0`（不触发步观察，也不破坏 BDF/局部储存历史），通过 `StationaryDriver`（支持整体 Newton 与多组 Picard/Anderson）求解 `time.initial` 时刻的耦合平衡态并提交 `Accepted` 场；若初态求解未收敛则整体回滚并以非零退出码终止。若同时设置了 `time.restart_from`，平台跳过初态稳态求解而直接从 V6 检查点恢复，允许同一输入卡无需修改地用于续算。`metrics.json` 另报告轻量宏观分阶段耗时 `phase_seconds`（`setup`/`initial_steady`/`solve`）及 `initial_steady` 收敛元数据。

## 分区松弛的位置

`coupling.relaxation_method`支持`fixed`（默认）、`fixed_sweep`、`aitken`、`anderson`。`fixed`在每个求解单元/组完成后立即对该组字段作固定ω混合，后续组读取已经松弛的状态。`fixed_sweep`让所有组按声明顺序完成未松弛扫描，随后统一作`x_next = x_start + ω (G(x_start) - x_start)`；不计算或保留加速历史。ω来自`coupling.relaxation`，范围仍为(0,1]。

Aitken/Anderson同样在整轮之后处理状态，但使用各自的历史修正。Anderson第一轮历史为空，与同ω的fixed_sweep相同；第二轮起即可使用历史，anderson_depth是最大历史深度，不是预热轮数。比较加速本身时，可用fixed_sweep与同ω的Anderson对照。这些方法的分派、场更新、缺陷监控及调度都属于平台，不由物理类决定。方法字符串进入既有检查点指纹，改变方法会拒绝跨方法重启。

所有方法继续检查未松弛缺陷、实际更新和刷新后完整残差；极小ω不能伪造收敛。它们只处理调度图中的循环块，不改变整体Newton内部线搜索，也不向无环链强加外迭代。

## 非线性残差监控与场输出

`coupling.monitor_residual: true`要求循环求解块中的每个系统提供完整刷新残差；缺能力明确拒绝。每次Picard扫描以及扫描前iteration=0计算`R2=sqrt(sum_i ||R_i/s_i||_2^2)`，s_i是固定方程残差尺度，MPI共享真自由度只计一次。日志给出R2、R2,0和R2/R2,0。初始范数为0时分母约定为1并报告原初始值，避免除零。监控计算恢复原计划快照，不替换停止条件；原同字段更新/固定点缺陷及各方程残差门槛仍共同生效。

`solve.groups[].newton.print_level: 0|1`（默认0）或单系统`execution.newton_print_level: 0|1`控制Newton监控，区别于线性求解器的solver.print_level。输出缩放L2残差、归一化L2残差、实际max(atol,rtol*R0)阈值及终点；不是将GMRES线性残差当作非线性残差。伪瞬态每次非线性求解重新建立归一化基准，不使用相对下降替代无时间项的最终稳态判据。

### Newton 非精确强迫项与非线性 PC 跨步复用（P2，默认关闭）

- `solve.groups[].newton.forcing_term`（或单系统 `execution.newton_forcing_term`）：`constant`（默认）或 `eisenstat_walker`（Eisenstat–Walker Choice 2）。默认 `constant` 时每步线性求解保持 `solver.relative_tolerance`，不改默认求解行为与 `physicsFingerprint`。
- 启用 `eisenstat_walker` 时可选以下参数（若在 `constant` 下声明这些参数将被明确拒绝）：
  - `forcing_eta_initial` / `execution.newton_forcing_eta_initial`（默认 `0.1`，范围 `(0, 1)`，且不得大于 `forcing_eta_max`）；
  - `forcing_eta_max` / `execution.newton_forcing_eta_max`（默认 `0.9`，范围 `(0, 1)`，且不得小于 `solver.relative_tolerance`）；
  - `forcing_gamma` / `execution.newton_forcing_gamma`（默认 `0.9`，范围 `(0, 1]`）；
  - `forcing_alpha` / `execution.newton_forcing_alpha`（默认 `2.0`，范围 `(1, 2]`）。
  - 下界夹紧到 `solver.relative_tolerance`，并在满足等价非线性/线性残差尺度时加入 `0.25 * (limit / norm)` 保护以避免接近收敛时过求解；仅调整不精确线性容差，不改变非线性残差收敛判据。
- `solve.groups[].newton.preconditioner_reuse_solves`（或单系统 `execution.preconditioner_reuse_solves`，正整数，默认 `1`）：允许 `DiscretePlan` 仅在每次 `solveNewton()` 的 `iteration == 0` 尝试按需跳过预条件器重建并计入 `operator_cache_hits`，最多跨 `N - 1` 次非线性求解（总计覆盖 `N` 次求解）；同一非线性求解内部若设 `preconditioner_interval` 触发刷新、材料/局部状态变化或系数脏标志置位、回滚，或复用 PC 导致线性求解失败（自动以新 PC 重试一次），均立即重建真实滞后 PC。禁止与 `rebuild_preconditioner_each_step: true` 联用，也禁止在纯线性组上使用非默认 P2 开关；非默认配置计入 `physicsFingerprint`。

`output.file_visualization: {enabled: true, format: vtk, interval: 0}`在直接稳态只输出最终场。瞬态可取interval=2并设置time.output_interval=2，输出初态、每2个接受步以及最终态；最终态不因不整除间隔而丢失，同周期不重复。失败试探不写成接受帧；--no-file-vis显式关闭文件可视化。
