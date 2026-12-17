# 用户手册完整输入

创建：2026-11-25；对应平台与模块机制分离、旧接口解除后的 `case_version: 3`。

这些文件与[用户手册第18节](../../docs/261124-用户手册-平台模块重整.md)中的完整输入逐字一致；参数、耦合连接、内外层迭代与结果解释在手册统一维护。

| 输入 | 组织及算法 |
|---|---|
| [heat.yaml](heat.yaml) | 单system、单温度方程，常数导热，线性CG |
| [darcy.yaml](darcy.yaml) | 单system、RT/L2多场混合方程，线性MINRES |
| [multigroup.yaml](multigroup.yaml) | 单system、四群定源，群间交叉块，线性GMRES |
| [darcy-heat-monolithic.yaml](darcy-heat-monolithic.yaml) | flow/energy两system合并，整体解析Newton–FGMRES |
| [darcy-heat-partitioned.yaml](darcy-heat-partitioned.yaml) | 同一物理离散问题，跨成员snapshot，外层Anderson-Picard；energy内部Newton |
| [mipr.yaml](mipr.yaml) | 两群准稳态中子＋专用Navier＋瞬态热输运，六条显式反馈，分区Picard，两个时间步 |

运行例：

```bash
cd /data/nexus
build/contract-cleanup/bin/nexus examples/user-manual/heat.yaml \
  --device cpu --no-vis --no-file-vis --output /tmp/nexus-manual-heat
```

依赖库环境见[构建说明](../../docs/build-and-validation.md)。
MIPR从 `examples/multiphysics/solution-reactor-mipr-target.yaml` 缩小网格与时间区间，保留原物理参数及项，改为显式填写Navier实际消费的三个子求解容差。它说明输入与调度，不证明工程单位、模型、参数或网格已完成物理验收，不是高温堆案例。

Darcy卡的标量与向量相对L2观察均省略积分阶，使用平台自动积分规则。参考范数为零时应选择绝对误差。

独立作者类的完整卡仍归属于 `modules/tutorial`，用该作者工程生成的应用运行，不将它们复制成第二份注册源码。
