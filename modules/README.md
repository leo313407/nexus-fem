# 模块目录

这里放物理源码与可独立复制的作者工程。应用参数表和制造解放apps/examples；tests保存资格与故障注入。

新增或迁移模块前遵守[长期目标与开发原则](../docs/development-principles.md)，避免将绑定、观察调度、装配和时间推进重新放回物理类。

| 目录 | 用途 |
|---|---|
| neutron_example | 第一个Kernel/Material工程：一个类一对文件，只链接安装SDK |
| tutorial | 边界、Function、材料、标量值/通量Kernel及双温交换的完整作者练习 |
| [simplified_pwr](simplified_pwr/README.md) | 均匀化压水堆棒束五场自然功率数学应用，独立SDK，无内置物理链接；直接/伪稳态及Picard/Newton |
| diffusion / heat_transfer / neutronics / porous_flow | 内置生产物理声明与公式 |
| navier_stokes | 保留的旧Navier/Stokes程序与物理实现；不是下一阶段流体模块模板 |

从[neutron_example](neutron_example/README.md)或[tutorial](tutorial/README.md)开始，按[开发契约](../docs/module-development.md)资格化。独立源码工程是可选消费者，不会因放在modules就自动注册到主程序。
