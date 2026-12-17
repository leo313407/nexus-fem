# 标量材料解析线性化与状态绑定

当前公开源码接口；不提供稳定二进制 ABI，不引入 AD。材料公式和解析方向在材料实现中，平台负责绑定、方向组合、插值、积分、回散、约束和已有切线装配。

## 材料接口

`ScalarMaterialResponse` 位于 `nexus/material/scalar_material_response.hpp`，包含有限个有名字的 `QuantityContract` 输入、标量输出、`Data{response, identity}` 和 `DerivativeCapability`。`LocalResponse` 的 `value/direction` 同时可由 CPU 和 CUDA 执行；作者用 `localResponse(functor, parameters)` 实例化，设备点循环无 host 虚调用。`valueOnlyResponse` 明确不提供方向，不用假零导数冒充冻结。

输入契约包括名称、物理量、单位、允许空间、分量数和说明。当前材料接入验证标量 H1/L2、VALUE 分量 0；同一材料响应可用于标量外边界、非线性积分和BDF1储存；不扩展材料梯度输入、向量H1或复杂DOF变换，不自动选择焓。单位采用既有 canonicalUnit 规则，不自动换算摄氏/开尔文等数值。

`PropertyProvider::scalarResponse(PropertyBinding)` 是设备材料值和解析线性化的共同能力协议。DeviceNative 必须提供该响应；HostStaged/HostOnly 可提供明确的值接口，其执行能力和刷新边界仍受校验。平台不再包含 DeviceFormula 类型枚举和具体常数/线性/二维表公式分派。Provider 的 dependencies 与响应输入名字/单位必须一致。

`revision()` 是数据变化签名；`checkpoint()/replace()` 支持本材料数据恢复，恢复也推进修订。`Data.identity` 应识别作者提供的公式版本和数据，替换数据必须走 replace；禁止绕过修订原地修改响应。绑定包装不改写 provider 所有的共享响应。区域组合保留各材料的依赖及修订，不按材料或算例名称选公式。

## 弱形式组合

模块在已有 `LocalContribution.materials` 中声明 `MaterialUse`；`bindScalarMaterial` 或 `bindScalarProperty` 完成共同绑定。物理响应输入顺序为原 `reads`，后接各材料的标量输出。平台将材料依赖展开为真实 FieldRead，并生成点方向，再调用模块的弱形式方向。

导热只声明 `flux = k*grad(T)` 及对独立参数 k、grad(T) 的方向 `k*grad(delta_T)+delta_k*grad(T)`。模块不认识材料有几个输入，也不拼接 k_T/k_p 或 FE Jacobian 元素。材料 k(T,p) 的实现提供解析 `delta_k=k_T*delta_T+k_p*delta_p`；平台按绑定给入各输入方向。其他弱形式可消费相同材料协议。

材料输出固定时，`affine` 描述物理 reads 的仿射性；当前态材料输入会保守地将该贡献视为非线性。JVP、逐单元显式切线与预处理探测都消费同一个组合响应和 Newton 基点。显式切线仍限既有 serial CPU/full 路径，MPI/CUDA 使用解析 JVP；没有整矩阵有限差分或 AD。

## YAML 与可查询契约

材料声明使用 materials、material_maps、material_state 和统一参数 schema。物理场可声明 `quantity`、`unit`，模块通过 `EquationDefinition.quantities` 声明输入/输出端口。`systems[].bindings` 用同一状态绑定配置校验端口；绑定必须与模块实际声明的字段/层一致，不会偷偷重命名弱形式未知量。`ComponentRegistry::quantityContracts()`、`--inspect` 和 metrics.json.quantities 输出物理量、字段、空间、分量、单位、角色、状态层、导数能力/必要性、刷新及说明。材料响应本身也可查询 inputs/output/derivative/data/revision。

```yaml
fields:
  - {name: T, mesh: mesh, family: H1, order: 2, quantity: temperature, unit: K}
  - {name: p, mesh: mesh, family: H1, order: 2, quantity: pressure, unit: Pa}
systems:
  - name: transport
    # type、parameters、equation 按模块声明
    material_map: properties
    material_state:
      temperature: {field: T, unit: K, time_level: current, refresh: evaluation}
      pressure: {field: p, unit: Pa, time_level: accepted, refresh: accepted}
    bindings:
      temperature: {field: T, unit: K, time_level: current}
      pressure: {field: p, unit: Pa, time_level: current}
```

`material_state` 控制该属性的读取；输出端口 p 仍然可以是当前未知量。将材料 p 输入冻结只令该输入的方向为零，不能删掉其他弱形式中 p 的当前方向。完整独立示例为 `tests/sdk/advanced/material.yaml`，只链接 Framework、自有物理和数值依赖。

## 三种数值来源

| 绑定 | 数值来源与刷新 | 材料输入方向 |
|---|---|---|
| current | 当前组 NewtonBase 或 Trial；evaluation | 当前组方向；不在组内明确报错 |
| snapshot | snapshotExternal 子求解边界的实际字段值；subsolve；自身源的per_iteration另要求外层完整扫描 | 零，必须显式选择 |
| accepted | Field 的独立已接受 true-DOF 存储；子求解边界捕获；接受后刷新 | 零，当前场/外层扫掠不覆盖 |
| value | 显式有限常数，单位仍须匹配 | 零 |

Snapshot 的 `material_state.<input>.refresh: per_iteration` 复用既有依赖调度：每轮子求解开始捕获实际字段，自身依赖形成 Picard 环；单独的 `subsolve` 自身依赖只冻结一次，不自动迭代。Current/Accepted 不接受 `per_iteration`。完整耦合残差监控在事务内施加本组 Dirichlet 值，再刷新 Snapshot 并计算自由自由度残差；初始监控与 Newton 使用相同的边界一致状态，随后恢复原场与快照。

非匹配 refresh、未知字段、错误物理量/单位/空间/分量及当前态缺导数都报错。材料响应不直接读取 coupling buffer 或跨网格场；predictor 和无索引 history 明确拒绝。同网格外部 Accepted 来源使用真实接受存储，不以快照顶替。需要显式传递时通过已注册传递和具名冻结系数执行；跨网格联立导数不受支持。旧 current_nonlinear、current_coupling 和 frozen 输入别名不再接受。

所有输入采用显式量纲和绑定；无旧导热元数据补齐，不接受 current_if_owned。Current 缺导数默认拒绝；Snapshot/Accepted 只冻结被选输入方向。

## Accepted 发布、恢复和失效

`Field::acceptedTrueDofs()` 与 solution 独立。自有场从初值建立存储；外部重绑定使旧 Accepted 失效，必须显式 acceptCurrent 或转移/重建，不能借用旧 owner 的值。checkpointAccepted 记录字段所有者、外部代次及空间/网格序列；不兼容恢复报错，兼容恢复推进 revision/rollback epoch。

`AcceptedFieldScope` 只控制发布，不实现整体事务。Application 使用现有工作流的成功边界：稳态/特征态完成后发布；瞬态在已有 observer 的初始化/重启完成与完整成功步边界发布。子求解的 plan.accept 在 scope 内不推进共享 Accepted。独立计划在 scope 外显式 accept 可发布自身字段。CompiledTransient 的自身 Accepted checkpoint 与材料、物理状态、观察历史和BDF历史共同参与现有组事务；工作流失败或部分commit失败后统一恢复。

局部 current、snapshot、accepted 的插值缓存按不同层区分；trial 不改 base_input。NewtonBase 冻结材料响应；数据修改会使后续 Trial/JVP/显式切线拒绝使用旧基点，调用者必须重新建立 NewtonBase。几何/空间/外部代次改变继续触发原计划重编译或布局拒绝。

跨成员和部分commit故障通过整体事务资格验证，生命周期成员必须有合法恢复能力和成员数据视图，不得通过包装器绕过检查。自动AMR状态转移仍不支持。检查点只读写V6，先完成各秩载荷内容检查，再进入可能含通信的恢复；见[检查点契约](material-checkpoint-identity.md)。

## 资格入口

`nexus_material_contract cpu|cuda [evidence.json]` 覆盖 k(T,p) 的 T、p、联合中心差分、对角/交叉方向、已有显式矩阵/JVP、三种故意不同的数值来源、冻结保持梯度方向、缺导数、错误绑定、修订/恢复和外部重绑定。MPI2 使用 round_robin_shared。

`tests/system/check_material_response.py` 对独立外部程序验证 k(T)、k(T,p)、Current/冻结/Accepted/常数绑定及正负 YAML 资格。`check_equation_contract.py` 验证公开声明schema与真实参数执行。`tests/sdk/qualify.py`统一运行独立作者资格；生产材料来源、跨秩载荷损坏和中子数据身份在主CTest中验证。最终资格须对应最终程序、配置和测试源码身份，不能使用历史或中间程序的通过记录代替。

局部BDF1保存上次接受的**完整材料响应值**U，而非旧场乘当前系数。另保存本步起点U，以便commit之后仍可重算本步含积累收支；两层响应历史都参加事务和检查点。捕获接受U时只对这一捕获操作使用实际当前发布场，不覆盖算子的迭代Snapshot或外部Accepted。材料公式身份和参数变化仍按V6规则拒绝不兼容重启。存在储存历史后改变积分规则/网格的重编译明确拒绝，不能静默丢弃历史。
