# 模块开发与资格流程

从 [modules/tutorial](../modules/tutorial/README.md) 复制一个独立工程；若只需要一个 Kernel 和一个 Material，参考 [modules/neutron_example](../modules/neutron_example/README.md)。资格夹具位于 `tests/sdk/advanced`，不作为初学者模板。

| 层 | 应写内容 | 不应承担 |
|---|---|---|
| framework | 注册与校验、依赖绑定、FE 插值/积分/回散、残差/JVP/切线、PC、调度、观察、时间历史和事务 | 具体材料公式、算例默认参数与制造解 |
| 物理模块 | 弱式项/有限项族、物理边界关系、交换和源项公式、物理状态 | 另建求解器、手接材料偏导、误差观察调度 |
| 材料库 | 参数、有效域、物性值、解析方向及数据身份；读取物性表 | FE 装配和按物理类型分派数值路径 |
| 应用/YAML | 网格、参数表、初/边值、项选择、明确连接、参考解与数值策略 | 隐式添加项或自定义第二套求解器 |

开发顺序：

1. 先写弱式和支持空间，分清输入、输出量纲及 Current/Snapshot/Accepted。
2. Kernel 头文件包含 `<nexus/Kernel.hpp>`；Material 包含 `<nexus/Material.hpp>`。每个 `.cpp` 包含自己的头文件，实现 `validParams()`、构造、`value()` 和解析 `direction()`。仅值公式必须明确声明缺方向能力。
3. 在单独注册文件包含 `<nexus/Components.hpp>`，调用 `kernel<T>/material<T>/function<T>/boundary<T>`。标准扩散可用 `diffusion(...)`。这些均落到同一 ComponentRegistry/EquationPiece/EquationDefinition 编译机制。
4. CMake 列出源文件，链接安装后的 `Nexus::Framework`；不引用内置模块私有头文件。
5. 用当前输入显式选择项、材料和状态绑定。首次运行启用 `execution.check_tangent`，用独立解析解或制造解校核。
6. 完成下列资格后才纳入生产模块。

| 资格 | 必须证明 |
|---|---|
| 数学 | 残差符号、量纲、积分约定；单独及联合扰动的解析方向；支持的显式切线一致 |
| 数值 | 空间收敛、约束提升、PC 绑定、精度门槛；非线性识别和线性快速路径 |
| 状态 | Current/冻结/Accepted 实际值故意不同；基点不受 trial 污染；刷新、重绑定和回滚失效 |
| 事务 | 成员失败、部分 commit 失败后的整体恢复及重试；当前检查点连续/续算一致 |
| 负例 | 未知参数、缺绑定、量纲/空间/分量错误、Current 缺导数、非法状态与执行能力 |
| 独立作者 | 复制到源码树外、安装 SDK 编译，CPU/CUDA 与适用 MPI2 运行；不改 framework |

高级协议仍用于 RT/L2、有限多群项族、外部数据提供者和真实有状态对象。使用 `registerContribution` 或带 schema 的 `registerEquation`，所有参数均显式声明；参数为空也有真实空 schema。它们不是旧接口兼容后门。生命周期必须提供合法成员数据视图和恢复能力，不得用包装器伪装无能力对象。

当前源码 API 可变但只有一套推荐接口；不承诺二进制 ABI 或动态加载。旧源卡不再是验收约束。保留的 Navier/Stokes 是明确隔离的既有物理实现，不代表新流体模块的推荐作者模式。
