# 当前文档入口

活动契约只对应当前源码和 `case_version: 3` / `NEXUS_CHECKPOINT_V6`。

- [用户手册：平台模块重整版](261124-用户手册-平台模块重整.md)：模块源码开发、完整输入结构、Newton/JFNK与分区耦合流程，以及导热、Darcy、多群、Darcy–热和MIPR完整输入解析。
- [长期目标与开发原则](development-principles.md)：后续开发必须保持的职责、数学、状态与演进要求；根目录 [AGENTS.md](../AGENTS.md) 为代码代理提供简明入口。
- [模块开发](module-development.md)、[作者契约](authoring-contract.md)：从单个Kernel/Material到完整模块。
- [输入契约](input-contract.md)：显式物理项、参数、绑定与数值控制。
- [平台方程](platform-equations.md)、[材料线性化](material-linearization.md)：残差、方向、切线、约束与求解。
- [观察与生命周期](observations-and-lifecycle.md)、[检查点身份](material-checkpoint-identity.md)：调度、事务、Accepted和恢复。
- [中子模块](neutronics-development.md)、[测试说明](../tests/README.md)：生产项及独立作者资格。

除上述重整版用户手册外，文件名以日期开头的构建调查、旧用户手册、计划，以及development-checkpoint-R4.md均为历史现场记录，不是当前输入或接口规范。为保留证据，不改写其当时结论；复现它们须使用记录对应的冻结程序和输入。当前API不以通过旧语法作为兼容目标。

从新目录构建、安装SDK和运行联合资格见[构建与验证](build-and-validation.md)。

均匀化压水堆棒束数学应用的五场、四条稳态路线、独立SDK命令及模型修订见[应用说明](../modules/simplified_pwr/README.md)；原图、守恒修正及推荐补充值的区别见[模型规格](../worklogs/261129-简化高温堆/模型.md)。工程标识simplified_pwr保留；当前参数来自9.5mm/12.6mm棒元，不代表实际机组或原图定量复现。
