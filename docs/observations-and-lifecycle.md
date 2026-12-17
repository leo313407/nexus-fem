# 观察、绑定与生命周期契约

物理作者声明需要观测的物理量；平台执行观察事件、积分/归约、样本缓存、接受历史和恢复。应用选择场、参考解与指标名。L2不再需要导热模块调用。示例工程见 [modules/tutorial](../modules/tutorial/README.md)。

## YAML 观察

```yaml
observables:
- name: temperature_error
  type: l2_error
  test_field: T
  coefficient: reference_T
  parameters: {execute_on: after_step, initial: true, every: 1}
- name: temperature_range
  type: bounds
  test_field: T
  parameters: {execute_on: accepted, initial: true}
- name: total
  type: scalar_total
  test_field: T
- name: evolution
  type: history
  parameters:
    columns: "total:integral,temperature_error:L2"
    filename: evolution.csv
```

`reference_T` 是注册 Function 或表达式系数，不是材料。也可对 L2 提供 `parameters.expression`。`test_field` 选择完整标量场；标准观察不接受借助 bindings 偷换输入来源。

| 事件/组件 | 实际来源与时刻 | 频率/限制 |
|---|---|---|
| output | 输出请求时的当前解和该时刻参考函数 | 同一版本重复读取只返回结果；不重新算L2；every必须1 |
| accepted | 本次成功求解发布的接受解 | 瞬态包括初始化发布；稳态分区在完整松弛扫描后观察；直接单系统在成功求解后观察 |
| before_step | 步/试算开始时的实际场，参考函数用目标时刻t+dt | every按待接受步编号；不是自动冻结到Accepted |
| after_step | 已求得trial解，参考函数用t+dt，提供实际BDF导数 | 失败/重试会恢复样本及计数；history仅在接受时读取 |
| initial / initial:true | 瞬态setup时刻的场 | initial:true为所选步事件增加初始采样；after_step用于history时宜启用 |
| scalar_total | 初态及每步后，积分与相对上一接受样本的变化 | 此组件仍是单位权重场积分；非线性储能总量使用显式注册的响应泛函 |
| integral / integral_each / integral_family | 计划编译常数/区域权重，接受边界消费已接受向量 | 保留共同DiscretePlan的编译路径；不支持动态权重或任意事件参数 |
| accepted_metrics | 公共局部响应在Accepted点求值，取装配响应向量的全局2范数 | 旧范数语义保留；设置 integral 的 functional 注册才表示体/边界积分 |
| equation_balance | 规范数值角色的原生离散项及Dirichlet反力 | after_step；须完整涵盖accumulation/diffusion/advection/stabilization*/source/boundary*；默认角色分解仍拒绝不完整角色或local/structured项；decomposition: residual 使用完整发布态残差，详见下文 |
| transport_numbers | 实际速度系数和给定扩散系数的单元Pe | before_step；支持既有常速度/显式传递；不是新的流动模型 |

`l2_error`、`vector_l2_error`、`div_l2_error`、`mean`、`minimum`、`maximum`、`bounds`、`coefficient_value`使用共同事件参数。every须正整数，只适用于步事件。稳态只有output/accepted；步事件、initial及步频率要求瞬态，未定义的组合会拒绝。

事件选择与状态层不是同一个概念。Current/Snapshot/Accepted材料输入仍由材料绑定协议决定；观察不会改变算子的材料来源。端口History索引仍不支持。非线性物理守恒可使用明确成对源、总量积分和实际残差验证；`equation_balance`不冒充任意非线性项的逐项分解。

## 标量、向量与散度误差

`l2_error`选择标量未知场及标量参考；`vector_l2_error`对物理向量的全部分量计算L2误差。relative默认false；true时用全域参考L2范数归一化，参考范数为零或非有限时拒绝。分子和分母的MPI全域积分各归约一次后开方，不对分区相对误差取平均。

两者的`parameters.integration_order`默认−1，按每个实际FE阶数p使用2p+3阶规则；显式非负整数选择积分阶；−2使用max(2,2×输入场order+1)。非整数、低于−2或非有限值拒绝。归一化与误差分子消费相同规则；负权重规则使用逐单元积分绝对值求和的误差范数约定。积分选择只影响观察，不改变求解算子或容差。

参考按观察事件时刻求值，平台缓存几何及积分组织，不缓存跨时间的参考数值。标量批量观察复用参考投影，参考由主机或设备写入都应正确更新数据有效性；几何、空间与重绑定遵守相同失效规则。

`div_l2_error`仅提供绝对散度误差，使用expression（默认0）与事件参数；没有relative/integration_order选项。零参考散度是合法的质量约束检查。

## 贡献、资源与事务

`EquationPiece.observations`是既有贡献协议中的观察声明。`ObservationSet`消费声明，属于现有EquationLifecycle/整体事务，没有独立运行时。结果按贡献实例命名；重复观察名、结果名冲突、非有限结果、非法频率、缺失差分输入和任意秩异常均报错。差分基准为上一接受样本，不是最近一次trial。

`FieldResources`管理已声明字段的初值、命名/表达式系数、显式传递、AcceptedMaterialSet、修订、检查点和可选材料诊断；它不保存弱式、求解器或完整热方程。模块使用`attach(piece)`声明资源需求，平台统一刷新/提交。只有选择的材料属性被acquire；setup后禁止新申请，部分commit失败仍恢复材料、场、Accepted、观察和BDF历史。

`BoundScalarFamily`服务**单标量输入、有限标量属性族**的Current/frozen展开，当前两群生产项使用它。模块提供公式及各输出材料响应，平台决定Current链式项或冻结批量系数。它不是通用多输入材料协议的替代品；k(T,p)等仍使用现有ScalarMaterial/MaterialUse。显式冻结只去掉该输入方向，保留弱式中其他当前方向。

`sharedContributionConfig`按注册resource_group与输出字段汇集已提供参数，拒绝共享参数/材料图/状态绑定冲突；不按热/中子字符串选择数值算法。新作者普通Kernel不需要使用它。

## 热生产项

推荐物理项：`thermal.energy.storage/diffusion/advection/source/integral/material_diagnostics`。初值由字段的 `initial_function/initial_value` 声明，不存在 `thermal.energy.initial` 兼容入口。`thermal.energy.stabilization`是既有SUPG声明入口，几何/积分及测试函数权重由平台实现。观测可独立选择通用组件；`thermal.energy.integral`声明当前支持的常量/显式冻结容量加权能量。它不能实现d(rho cp T)/dt或焓储能。

普通 L2、上下界、数值收支和 Pe 在 observables 显式声明。旧 observations 聚合及指标别名删除；模块不再保存这些观察器或调度循环。

独立对流项不接受未执行的 capacity_coefficient；该参数属于储能项。能量观察乘实际容量：容量2、恒定T=4、单位体积得到8。

V6 外层检查点保留实际材料/公式/配置身份和观察样本；缺载荷、损坏或声明不匹配均拒绝。旧 Navier/Stokes 的物理接口保留，不迁移为新的流体模型。

检查点恢复会重建发布态与响应缓存，但不产生新的 `accepted` 事件。已存储的观察样本、差分基准和事件计数原样恢复；不推进时间的恢复不增加步事件/接受事件计数，续算的对应计数与不间断运行一致。`output` 事件仍按恢复后的实际输出请求执行，不与接受事件计数混同。组内与独立方程、CPU/CUDA、MPI1/2由 `check_lifecycle_thermal_group.py` 核验。

`requiresStepData()`按需请求逐项算子视图；只有需要离散收支的观察设置该能力。L2、总量、输出诊断不会为此重建融合算子。旧物理生命周期默认保留完整步数据，不能以此跳过其状态保护。`DiscretePlan::publish`、刷新、时间事件与恢复使输出样本失效；同一发布状态的重复结果读取才使用缓存。

时间步长等控制放`time`；BDF阶数明确放`systems[].execution.bdf_order`。未识别的time键及非有限时间拒绝，不能把`time.order`静默当作已生效。教程采用明确的BDF1，与独立后向Euler递推比较。

## 非线性泛函、完整收支与派生输出

`components.functional<T>`将同一局部公式声明为积分观察，读取本次发布状态的Current值，并保留显式Snapshot/Accepted来源；它不沿用最后一个子求解的陈旧材料值。体/外边界积分使用该项指定的规则和区域。配对交换两侧需用同规则才有离散精确抵消。`output_field`将标量体响应投影为同网格L2/Q0单元平均；场文件写出前刷新一次，恢复点包含派生场、结果及计数。

`equation_balance`的 `parameters: {decomposition: residual, absolute_reference: ...}` 对完整发布态弱残差计算raw_pairing、dirichlet_reaction、自由残差和及L2范数。Snapshot依赖仅在这次完整残差检查中刷新到全部发布字段，随后恢复原求解快照。Dirichlet反力是对应约束处的离散边界通量；将FE边界梯度直接积分得到的是另一个通量估计，网格未细化时两者不要求相等，必须分别报告。归一化使用预设非零参考、raw及反力绝对值的最大值，不用净差作分母。

局部储存的BDF1差分历史由计划保存，含积累收支使用本步起点U。伪稳态额外暂置全部时间系数为零，重算R_st和无积累收支；该检查不提交状态。当使用 `solve.initial_state: steady` 时，初态求解复用该 `time_scale = 0` 机制且 `defer_accept_ = true`，在 `TimeDriver::setupTime(t0)` 才唯一一次初始化 BDF 历史并触发 `t0` 的 `initial`/`accepted` 观测，在第 1 步 `beginStep` 提交稳态积分点储存 `U_prev`。外层扫描、接受步及检查点之间保持Field、材料、物理状态、Accepted、观察及两层U历史的同一事务。载荷文件 `local_storage.txt` 使用 `NEXUS_LOCAL_STORAGE_V1`，同时记录项名、积分点布局和两层向量；外层仍是V6及全载荷校验和，不接受缺失或损坏文件。

伪步变化量按字段名的稳定顺序分别归约真实自由度差，再除以该字段的固定尺度，取所有字段的最大值。不能按进程内对象地址排列集体操作，否则不同秩可能把不同单位的字段混合归约。字段恢复点也使用同一语义身份；不同字段对象占用同一身份时拒绝。

非有限局部泛函明确拒绝，报告响应名、出错秩、相邻体单元及物理积分点坐标和输入值；不得由最终观察的笼统报错覆盖局部响应的故障定位。该诊断与残差共用定位实现，包含边界积分。


求解过程的归一化L2残差监控见[输入契约](input-contract.md#非线性残差监控与场输出)。Picard监控读取刷新后的完整残差并恢复计划快照；Newton监控读取实际基点残差。它们是诊断，不参与物理状态提交，也不以相对初始残差替代原停止门槛。伪步日志保留全部尝试，ParaView只保存所选的接受态；收敛图可按输出的伪步抽样。

多成员Picard监控先在整体恢复事务内同时施加各成员的本质边界，再刷新跨成员Snapshot并计算残差。这样iteration=0也对应同一个满足边界的全耦合状态；监控结束后恢复全部场和计划，不能改变随后实际扫描的初猜、固定点更新或材料状态。具有额外约束投影的LinearSystem可通过prepareCouplingResidual返回相应恢复点；默认无额外投影。
