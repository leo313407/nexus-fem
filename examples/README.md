# 应用输入与参考资料

活动输入统一采用`case_version: 3`，字段、具名物理项、边界和观察均显式声明。初值写在fields，数值控制写在execution/solver，时间工作流由solve.mode选择。见[当前输入契约](../docs/input-contract.md)。没有运行时旧预设或平铺系统参数展开。

| 目录 | 内容 |
|---|---|
| diffusion | 标量扩散输入 |
| heat_transfer | 导热及热输运输入 |
| neutronics | 两群、多群、TWIGL瞬态与外部截面表 |
| porous_flow | 原有RT/L2 Darcy算例 |
| multiphysics | 现有分区/联立组合及保留的MIPR算例 |
| materials | 材料表、两层介质解析对照 |
| 二维方腔流 | 保留的旧Navier小程序应用 |
| 张汉-高温堆简化 | 原始资料和参考结果图片，保留历史目录名及原貌；不作为定量复现承诺 |
| simplified-pwr | 均匀化压水堆棒束五场数学应用的四份完整活动输入及制造解；见独立模块使用说明 |
| [气冷微堆](气冷微堆/简化模型说明.md) | 最终连续整环均匀化无毒物RMC CSG、原孔道间距与面积守恒、核热力模型及MOOSE耦合约定、几何PNG与精细对照；尚未完成RMC原生运行及耦合求解 |

物理源码不放在examples。学习作者接口从[modules/neutron_example](../modules/neutron_example/README.md)或[modules/tutorial](../modules/tutorial/README.md)开始；复杂状态与故障资格放在tests。

旧算例数据的长度、归一化与参考值仍按各自来源约定。输入格式迁移不是物理数据的SI换算；不能把已有回归卡直接当作工程材料数据库。历史卡、程序和性能证据保存在工作日志索引及冻结归档中，旧语法由历史版本重现。
