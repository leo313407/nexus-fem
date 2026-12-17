# 材料首期示例

这些是软件回归数据，不是工程材料数据库。完整接口与限制见
[材料使用文档](../../docs/261030%20材料与物性首期使用和资格.md)。从仓库根目录运行：

```bash
out=$(mktemp -d /tmp/nexus-material-example.XXXXXXXX)
build/nexus/bin/nexus examples/materials/two-layer-kT.yaml --device cuda --pa --output "$out" --metrics "$out/metrics.json"
```

| 文件 | 用途 |
|---|---|
| two-layer.mesh | x=.4 对齐界面；左右 volume attribute=1/2，边界属性另外定义 |
| two-layer-thermal.yaml | 常量 k=3/.6，400/300 K 的独立双层稳态保持 |
| two-layer-kT.yaml | accepted temperature 驱动的 DeviceNative 线性 k(T) |
| two-layer-host-staged.yaml | 显式 HostStaged，初始化准备与 accepted-step 更新 |
| two-layer-host-staged-2step.yaml | 两个 accepted 步，滞后时间层不是当前试算层 |

输入内的 mesh 路径相对输入文件。`--pa` 覆盖装配；CUDA 必须实际 PA，不能只改设备名字。
模板允许省 properties；本目录显式值覆盖可能不同于模板默认 cp，应查看 inspect 展开值。
MPI 示例（当前仅单卡共享正确性资格，不是多 GPU）：

```bash
out=$(mktemp -d /tmp/nexus-material-mpi.XXXXXXXX)
/usr/local/mpich/bin/mpiexec -n 2 build/nexus/bin/nexus examples/materials/two-layer-kT.yaml --device cuda --device-policy round_robin_shared --pa --output "$out" --metrics "$out/metrics.json"
```

不要在并发调用间共享 output/checkpoint。严格 restart、能量及故障矩阵由 CTest 的
`nexus_material_acceptance_*`、`nexus_material_collective_*` 自动生成独立输入并验证；
它们比较真实场差、逐积分点物性、接受步数和能量，不只比较场范数。

## UO2 material-library example

`uo2-example.yaml` uses the `UO2Example` model registered by
`Nexus::MaterialLibrary`.  It demonstrates three SI properties: constant
mass density, a temperature-dependent quadratic heat capacity, and a
pressure-temperature bilinear thermal-conductivity table.  The table is kept
with the material at
`materiallibrary/materials/uo2/thermal_conductivity.csv`; the pressure
state is supplied as a uniform `1.0e6 Pa` value in the input deck.
