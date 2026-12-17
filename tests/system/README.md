# NEXUS 系统测试

系统测试用于验证应用组合，以及跨 framework 或物理模块所有权边界的行为。覆盖范围包括
MPI/CUDA 一致性、非匹配网格传递、checkpoint/restart、集合拒绝、耦合多物理案例、
命令行行为、GLVis 传输和数值参考程序对比。

单模块 YAML 文件放在其所有者的 `modules/<name>/tests` 下；跨模块 YAML 和测试驱动放在
本目录；仅依赖 framework 的可执行测试放在 `framework/tests`。

权威测试清单由 CTest 生成，不把历史测试数量当作覆盖标准。使用以下命令执行：

```bash
ctest --test-dir build/contract-cleanup --output-on-failure --parallel 1
```

测试统一使用 `state_integrity`、`picard_lifecycle`、`interface_flux` 和
`pressure_service` 等能力名称；活动测试套件不再使用产品代际序列名称。

测试清单由 `tests/cmake` 按验证责任组织，完整目录和独立 SDK 资格见
[测试入口](../README.md)。这里的动态输入生成器只写当前契约；旧格式仅作为
明确拒绝的负例。数学误差、守恒和整体恢复门槛不随语法迁移降低。
