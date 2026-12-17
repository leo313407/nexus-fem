# 从一个物理类开始

本目录就是可以复制走的项目。先看 `src/CubicReaction.cpp`，再看 `src/Conductivity.cpp`；资格测试、故障注入和框架适配代码不放在这里。

| 文件 | 你写什么 |
|---|---|
| `include/CubicReaction.hpp` | 一个类，包含 `<nexus/Kernel.hpp>`，声明参数、输入句柄和函数 |
| `src/CubicReaction.cpp` | 参数声明、构造、反应值与解析方向导数 |
| `include/Conductivity.hpp` | 一个类，包含 `<nexus/Material.hpp>` |
| `src/Conductivity.cpp` | k(T,p) 的参数、公式与解析方向导数 |
| `include/ConductiveLoss.hpp` / `src/ConductiveLoss.cpp` | 自定义 Kernel 使用自定义 Material 的完整示例 |
| `include/NonlinearFlux.hpp` / `src/NonlinearFlux.cpp` | 标量场通量与解析方向；只读材料句柄和梯度句柄 |
| `include/LinearTemperature.hpp` / `src/LinearTemperature.cpp` | 只依赖坐标、时间、常数的Function |
| `src/register.cpp` | 组件注册；不装配矩阵，不创建求解器 |
| `CMakeLists.txt` | 列出你自己的源文件，链接已安装 Nexus SDK |
| `reaction.yaml` / `conduction.yaml` | 网格、变量、物理项选择、具名绑定、边界、初值、数值策略及误差观察 |

## 编译与运行

下面命令在本机已配置的 CUDA 13.3 / MPI 环境使用；SDK 路径可替换为其他安装位置。SDK 的 MFEM/MPI 依赖必须与构建 SDK 时一致。

```bash
cp -a /data/nexus/modules/tutorial /tmp/my-nexus-physics
cmake -S /tmp/my-nexus-physics -B /tmp/my-nexus-physics/build \
  -DNexus_DIR=/data/nexus/install/current/lib/cmake/Nexus \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_COMPILER=/usr/local/mpich/bin/mpicxx \
  -DCMAKE_CUDA_COMPILER=/usr/local/cuda-13.3/bin/nvcc \
  -DCMAKE_CUDA_HOST_COMPILER=/usr/bin/g++-13 \
  -DCUDAToolkit_ROOT=/usr/local/cuda-13.3 \
  -DCMAKE_CUDA_ARCHITECTURES=120-real
cmake --build /tmp/my-nexus-physics/build -j 4
export LD_LIBRARY_PATH=/usr/local/mpich/lib:/usr/local/cuda-13.3/lib64
/tmp/my-nexus-physics/build/my_physics /tmp/my-nexus-physics/reaction.yaml --device cpu --no-vis --no-file-vis
/tmp/my-nexus-physics/build/my_physics /tmp/my-nexus-physics/conduction.yaml --device cuda --pa --no-vis --no-file-vis
```

## 照写一个新 Kernel

1. 复制 CubicReaction 的头文件和源文件，改类名；头文件仅需 `<nexus/Kernel.hpp>`。
2. `validParams()` 声明参数默认值、单位和具名输入；构造函数保存数值与输入句柄。
3. `value(state)` 返回弱式中乘测试函数的标量；`direction(state, delta)` 返回其解析方向导数。积分、测试函数、约束和链式组合由平台执行。
4. 在 `register.cpp` 加 `components.kernel<你的类>("你的类型")`，在 CMake 的 SOURCES 中加该源文件，YAML 中选择类型并连接输入。

这是标量 **ValueKernel**，表示 ∫v f(u,…) dx。标量梯度弱式用 **FluxKernel**，表示 ∫∇v·q dx；本例q=k∇T，物理导热热流为−q。任意向量场或自定义面响应不在本轮支持范围。标准扩散通过 `components.diffusion(...)` 注册，表示 ∫∇v·k∇u dx。其他现有弱式仍可使用既有贡献接口；本阶段没有新增其简易作者接口。

## 照写一个新 Material

复制 Conductivity，头文件仅需 `<nexus/Material.hpp>`。只改参数、属性声明、公式及方向导数。在注册文件加 `components.material<你的类>("你的材料")`，YAML 的 provider 使用该名称。一个类提供一个标量属性；默认声明solid，可用`phases(...)`声明该公式支持的相并接受已有属性能力校验；这不新增多相物理。输入来自同网格 H1/L2 标量或显式常量。

`state[temperature_]` 是已解析的具名输入。`delta[temperature_]` 是该输入的扰动；不要手写 FE 插值或矩阵元素。Current 输入需要解析导数；Snapshot/Accepted 是显式配置的来源和冻结方向，不能用零导数冒充 Current。冻结材料温度也不会删除扩散项的 ∇δT。

`ConductiveLoss` 用 `parameters.material("conductivity", "thermal_conductivity", "W/(m K)")` 声明材料输入，然后像字段一样通过 `state[conductivity_]` / `delta[conductivity_]` 使用值和方向。它不写 k 对 T/p 的偏导接线：平台负责这部分链式求导。

`MFEM_HOST_DEVICE` 仅标记同一公式在 CPU/GPU 编译。对象保存标量和输入句柄，不保存网格、指针所有者或求解器。没有 AD、动态插件或稳定二进制 ABI 承诺。

## 三个问题的验收值

- reaction：rate·(u³−1)=0，从 u=0.7 出发，精确解 u=1。
- material-kernel：体损失 k(T,p)(T−2)/length²=0，精确解 T=2、p=3；初始 T=2.4、p=2.8，使初始材料交叉方向非零。
- conduction：k=2[1+0.2(T−1)][1+0.1(p−2)]，T=2+x，p=3，源项 −0.44。这些 SI 参数仅用于制造解资格，不代表真实材料数据。

循环分区的数值控制同样由YAML和平台负责：`coupling.relaxation_method: fixed`在每个求解组后松弛，`fixed_sweep`在整轮后统一固定松弛，`anderson`在整轮后使用历史加速；`relaxation`设置ω。普通Kernel/Material不实现这些机制。非循环的单个教程方程不会因此增加外层Picard；参见[输入契约](../../docs/input-contract.md#分区松弛的位置)与公共dependency_schedule资格。

YAML 已启用解析 JVP 检查和 L2 误差观察。完整正负资格在 `tests/authoring` 和 `tests/system/check_authoring.py`，不会增加物理模板的内容。边界、初值、源项和观察器在本例使用既有 YAML 组件；ScalarFunction已有同等简易类接口；已提供预给定Dirichlet/Neumann/Robin类接口；标量外边界响应、响应泛函及Q0派生投影沿用同一贡献协议；内部面/DG和任意后处理调度基类未增加。现有Function初值与平台观察可直接组合。

更详细的支持范围与尚未定稿项见 [作者接口契约](../../docs/authoring-contract.md)。


## 通量与函数

`flux.yaml`把标准Conduction换成15行的NonlinearFlux实现；k(T,p)材料仍是同一个类。`function.yaml`使用LinearTemperature给初值、边界和L2参考：字段`initial_function: linear_T`，边界`value: linear_T`，观察`coefficient: linear_T`。不要在边界写`coefficient:`，这是Kernel/观察的语法。

完整契约、仿射承诺、Current/冻结区别和格式边界见[作者契约](/data/nexus/docs/authoring-contract.md)。第一次写模块只需照抄一个类；不需要把本目录所有示例类复制进自己的项目。


## 边界与RT材料

`WallTemperature`、`WallFlux`、`WallExchange`各自一个类、一对文件，hpp只包含`nexus/Boundary.hpp`，实现validParams、构造与value(FunctionPoint)。分别展开为Dirichlet约束、∫v q边界载荷和∫v h u边界质量；Robin的外界载荷h T_ext由已有Neumann项显式组合，不隐藏增加物理项。这些是预给定x/t函数；未知场相关外边界参见下方CubicBoundary。

`boundary.yaml`、`neumann.yaml`、`robin.yaml`均有解析L2资格。`LinearTemperature`同时用于字段初值和参考观察；已有integral观察检查总量，不另写积分循环。

`darcy.yaml`使用本工程自己的LinearResistance材料、公共RT vectorMass结构及Divergence项，测试u=(1,0)、p=0；只链接安装Framework。它是原有RT/L2能力的最小资格，不是高温堆流动模型。ScalarMaterial只写阻力公式与解析方向，平台绑定、插值和链式导数。有限项组合仍显式在YAML声明，不把RT伪装成标量FluxKernel。

若希望从更少文件开始，见[仅一个Kernel和一个Material的工程](../neutron_example/README.md)。Darcy示例现在完整声明velocity/m/s、pressure/Pa，不再以空元数据作为新模板。


## 完整的双温交换问题

`exchange.yaml`将本目录的`Exchange`、`NonlinearFlux`与`Conductivity`组合成一个可运行瞬态问题。`Exchange.hpp`只包含`nexus/Kernel.hpp`；cpp写输入/参数、构造、交换值、解析方向。两个方程交换端口顺序，在YAML显式给出正负配对，没有隐式添加方程。储能采用常容量1 J/(m³ K)，封闭边界，初始Ts=3、Tf=1；这是资格数据。

平台负责常质量BDF、k(T,p)链式导数、JVP、L2、积分、上下界和CSV历史。每步应保持Ts+Tf=4；后向Euler精确递推为Ts=2+(1+2dt)^(-n)、Tf=2-(1+2dt)^(-n)。这个可独立计算的递推用来验证实现，不是用程序输出自证。材料/通量的非零梯度与压力交叉导数另由conduction.yaml和flux.yaml检验。

```bash
build/my_physics exchange.yaml --device cuda --pa --no-vis --no-file-vis
```

如果只想写第一个类，先用reaction.yaml；如果想看一套完整组合，运行exchange.yaml；想看更少文件的工程，用modules/neutron_example。无需复制目录内所有类。每个hpp/cpp对应一个物理类，register.cpp只登记类型，CMake只列源码，YAML定义最终问题。高级故障注入保留在tests，不混入作者实现。

[观察事件与生命周期](../../docs/observations-and-lifecycle.md)明确哪些量是trial、接受、历史以及每次计算的时刻。该工程另提供下述标量外边界及BDF1非线性储存示例，不提供内部面/DG、向量H1或流体模型。


## 非线性外边界、储存与伪稳态

`nonlinear-storage.yaml`复用原CubicReaction，加入各自一对文件的CubicStorage和CubicBoundary。前者给U=u+u³及δU；后者给外边界响应u³−1及其方向。平台执行BDF1的整U历史、外边界积分、Newton和伪稳态停止。StoredQuantity/BoundaryExchange由同一物理类通过functional注册，不另写积分代码。数学稳态为u=1、单位域储存积分2、净边界交换0。

```bash
/tmp/my-nexus-physics/build/my_physics /tmp/my-nexus-physics/nonlinear-storage.yaml --device cpu --no-vis --no-file-vis
```

输入初值0.7，平台逐步推进，不能用到达max_steps代替R_st收敛。这是无量纲数学演示；实际能量储存的单位、温标及乘积/焓选择必须由物理作者明确。带梯度和材料的边界方向由framework/tests/boundary_response.cpp独立资格；整U历史及跨行储存见local_storage.cpp与group_transaction.cpp。

## 归一化非线性残差监控

分区迭代可设置`coupling.monitor_residual: true`，平台刷新耦合依赖后输出完整自由残差的全局L2范数、初始范数及比值。整体Newton可设置`solve.groups[].newton.print_level: 1`；单个编译方程使用`execution.newton_print_level: 1`。这是求解诊断，原停止条件不变。普通公式作者无需手写范数、MPI归约或监控循环。选项、状态恢复和抽样输出语义见[观察契约](../../docs/observations-and-lifecycle.md)。
## 选择局部切线预处理

对平行标量方程，物理作者仍只提供公式和解析方向；应用可选择公共`solver.preconditioner: local_ilu`。例如`local_ilu: {fill_level: 0, reordering: none}`让平台为各字段组装对角切线并使用ILU(0)。真实算子仍可按PA执行，跨字段方向仍在真实JVP中。该选项是数值配置，不写入物理类。默认ILU(1)+RCM不变；何者更快须测完整求解，不能只测一次PC调用。支持范围、其他三角求解选项及计时解释见[平台方程](../../docs/platform-equations.md)和[输入契约](../../docs/input-contract.md)。

