# 均匀化压水堆独立数学应用

`nexus_simplified_pwr`只链接安装SDK的Framework与数值依赖。本目录的每个物理类一对hpp/cpp，只声明参数、公式和解析方向；没有FE装配、Picard、Newton或时间循环，也不链接内置热、中子、Darcy、Navier模块。完整数学规格及资料来源见[模型.md](../../worklogs/261129-简化高温堆/模型.md)。

当前按包壳外径9.5mm、正方形棒距12.6mm建立均匀化压水堆棒束简化数学模型。工程名`nexus_simplified_pwr`和材料键`pwr_*`是保留的软件标识，不表示氦气或球床物性。本例不代表实际机组或原图定量复现。

2026-11-29棒束修订只调整堆型相关补充值：ε=0.5535261763251468、A=187.9889783894119m⁻¹、W=1.7s⁻¹、p_out=15.5MPa。原图参数、α、E_eff=E_f=200MeV、ν=2.43、相内速度、cpθ乘积储能、温标和其余边界保留。W由裸棒束Cheng–Todreas摩擦在入口处估算，不包括未给出的格架等局部损失。估算见[模型6.3](../../worklogs/261129-简化高温堆/模型.md)，新运行证据见[棒束修订结果](../../results/homogenized-pwr-261129/README.md)。旧球床补参版H0—H6归档保留原貌。

## 构建

先按[构建与验证](../../docs/build-and-validation.md)安装当前SDK，然后复制本目录，在源码树外独立构建：

```bash
cp -a /data/nexus/modules/simplified_pwr /tmp/my-simplified-pwr
cmake -S /tmp/my-simplified-pwr -B /tmp/my-simplified-pwr/build \
  -DNexus_DIR=/data/nexus/install/current/lib/cmake/Nexus \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_COMPILER=/usr/local/mpich/bin/mpicxx \
  -DCMAKE_CUDA_COMPILER=/usr/local/cuda-13.3/bin/nvcc \
  -DCMAKE_CUDA_HOST_COMPILER=/usr/bin/g++-13 \
  -DCUDAToolkit_ROOT=/usr/local/cuda-13.3 \
  -DCMAKE_CUDA_ARCHITECTURES=120-real
cmake --build /tmp/my-simplified-pwr/build -j 4
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export LD_LIBRARY_PATH=/usr/local/mpich/lib:/usr/local/cuda-13.3/lib64
```

120-real对应本机5090，其他设备需选择实际架构。CPU与CUDA执行同一套物理公式；本阶段CUDA资格包括单卡被MPI2共享，不宣称多卡扩展性。

## 四份活动输入

| 输入（examples/simplified-pwr） | 时间项 | 耦合方式 |
|---|---|---|
| steady-picard.yaml | 无 | 中子(phi,C)→固体(Ts)→流体(p,Tf)三组；保幅源滞后+Anderson(深度8、ω=1) |
| steady-newton.yaml | 无 | 五场Current整体解析Newton–GMRES |
| pseudo-steady-picard.yaml | BDF1整量历史 | 每步同一接受历史上的Picard |
| pseudo-steady-newton.yaml | BDF1整量历史 | 每步五场Current Newton |

三组仍保留五个主未知场。流体组把压力/质量方程与能量方程共同交给平台Newton，u/G的动量关系及其压力、温度方向在同一组执行；外层仍是Picard。中子组只把prompt裂变通量保留为每轮刷新Snapshot，其余组内依赖Current；先驱核伪步仍保留真实BDF1历史。固体材料在外层冻结。采用平台现有Anderson加速；每轮仍检查未松弛缺陷、更新与刷新后的完整残差，不以加速更新很小代替方程收敛。四卡采用公共ILU(0)、无重排序、直接三角求解；物理类没有增加求解流程。

四卡均为自然功率模式，不给目标功率、不每轮归一化φ、不增加k。自然分支已可找到，因而未启用条件性的目标功率P5；本应用不接受未实现的P_target输入。独立冻结温度谱诊断仅用于事后检查，不参与自然迭代。

```bash
/tmp/my-simplified-pwr/build/nexus_simplified_pwr \
  /data/nexus/examples/simplified-pwr/steady-picard.yaml --no-vis
/usr/local/mpich/bin/mpiexec -n 2 /tmp/my-simplified-pwr/build/nexus_simplified_pwr \
  /data/nexus/examples/simplified-pwr/pseudo-steady-newton.yaml \
  --device cuda --device-policy round_robin_shared --no-vis
```

默认100×100网格，2m×3m、z向上、单位厚度1m。φ、Ts、Tf、p为Q1，C为L2/Q0，共50804个原始主自由度、50202个自由主未知量；辅助u为10000个Q0单元平均值，不参与求解。25×25资格网格有3329个原始主自由度、3177个自由主未知量；MPI共享自由度不能重复计入全局数。

按当前棒束参数生成其他网格的四份完整卡（含监控与ParaView输出配置）：

```bash
python3 /data/nexus/tests/simplified_pwr/make_inputs.py --grid 100 --output /tmp/pwr100
```

所有场的初值由YAML给定；平台先施加固定Dirichlet，再仅作压力一致化。四卡统一采用均匀内部Ts=Tf=593.15K、φ=3e18、C=βF(320,320)φ/λ、p=15.5MPa。旧球床参数版用φ=1e18；本次棒束参数下该Newton起点线搜索停滞，3e18与1e19的独立均匀种子进入正分支，故选择较小的3e18作为四路线共同初猜。原290°C冷态另行资格并记录分支；不预先求热/核稳态，不声称任意非零初猜都收敛。失败日志和种子试验见新结果目录candidate-check-n25与seed-probes。

另一项有证据的修订是固体数学工作区间250—2500°C（流体仍250—400°C）。原800°C上限不足以包含找到的正分支；多项式、物理参数和边界没有改动，扩区的正性另有极值资格。旧参数版约2030°C的计算固温不代表真实材料适用性；当前棒束结果单独报告。

## 方程、数值和输出

u是相内轴向速度，G=ερu=ε²(ρg_z−p_z)/W。压力是真实求解场，无横向压力扩散；稳态满足∂zG=0，伪步包含δτ(ερ)。流体对流为∂z(G cp θ)，θ=T−273.15。热源Q=(1−ε)(E_f/ν)Fφ，F=νΣ_f。伪储存差分完整Us=(1−ε)ρs cps θs、Uf=ερf cpf θf，不替换成焓或当前容量乘旧场。

完整参数和边界在四卡显式给出。α=4105、A≈187.989m⁻¹为比接触面积，W=1.7s⁻¹；入口相内速度5m/s、入口温度563.15K、出口p=15.5MPa；出口能量流出保留。两温保留二维导热；中子四边外推Robin。

热项和配对积分使用nodal Gauss–Lobatto规则，流体使用完整响应残差的streamline稳定化。它不保证严格最大值原理：旧参数版较粗网格出现过很小流温下冲；新棒束参数下的最小温度与网格趋势以本次结果文档为准。局部同字段真实切线用于PC，跨字段块仅在PC忽略；真实JVP包含压力/温度→u/G、材料和出口方向。四份通用卡选择ILU(0)、无重排序；CPU整体Newton还提供显式ILU(1)+RCM的完整对照卡，见第三批目录的inputs-n100/*-cpu-ilu1.yaml。较强填充在CPU上有益，在本机CUDA上却触发昂贵的主机因子分解；硬件比较须同时注明PC配置。

输出目录包含五场、u的每秩MFEM场/网格和metrics.json。指标含功率（单位厚度W/m；厚度1m时数值同W）、成对交换、质量/能量出口积分、全残差、约束反作用及求解计数。原始梯度边界通量和离散Dirichlet反作用分别报告，不能混称同一通量。壁面导热损失对网格比总体功率更敏感。

单群中子参考速度为2200m/s，伪步中子mass项显式scale=1/2200，不影响去掉时间项的稳态。稳态只输出一次最终ParaView场；伪瞬态输出初态、每2个接受步和最终态，入口为`output.directory/core/core.pvd`，只包含真实接受态。伪时间不是物理时间。`output.file_visualization.interval: 2`和`time.output_interval: 2`控制抽样；`checkpoint_interval`仍默认0。上面运行命令不要加`--no-file-vis`，否则会关闭这些文件。

Picard设置`coupling.monitor_residual: true`：每次扫描结束刷新全耦合残差，按固定方程尺度构成MPI全局L2范数，并除以该次耦合求解初始范数。`iteration=0`是初始残差；监控不替代更新量、固定点缺陷和完整残差的原停止条件。Newton设置`solve.groups[].newton.print_level: 1`，输出同一定义的缩放/归一化L2残差及实际停止阈值`max(atol,rtol*R0)`。伪步内曲线是含BDF项的非线性残差；每个接受步另报去掉积累项的R_st、更新量和无积累收支。完整日志保留，过程图/CSV仅选ParaView对应的抽样伪步。

整体Newton内部atol为1e−9，依据15.5MPa下细网格压力梯度的舍入诊断设置；最终无积累残差仍要求1e−8、收支1e−6。监控曲线会显示每次求解的实际绝对阈值；后期伪步可能在iteration=0已满足atol，此时归一化值为1也能正确结束该步非线性求解，是否到稳态仍由独立外层条件决定。原始Transient Picard日志的step是本次尝试开始前的接受步计数；过程CSV按接受事件映射为PVD中的本次接受步编号。

对照原图时将通量统一单位：程序m⁻²s⁻¹除以1e4才是图3.11的cm⁻²s⁻¹。图中约6e14cm⁻²s⁻¹与当前约9.65e18m⁻²s⁻¹同量级，不能据数字差称功率高四个数量级。

```bash
python3 /data/nexus/tests/simplified_pwr/run_case.py \
  /tmp/my-simplified-pwr/build/nexus_simplified_pwr \
  /data/nexus/examples/simplified-pwr/pseudo-steady-newton.yaml /tmp/pwr-pseudo-newton
python3 /data/nexus/tests/simplified_pwr/report_process.py /tmp/pwr-pseudo-newton
```

该运行包装只保存输入/程序身份和原始日志；调用正常应用，不另写迭代或时间循环。`convergence.csv/png`展示所选求解的归一化L2残差；`pseudo-steady.csv`保留外层稳态停止概览。

四份主输入不加载参考解，也不配置参考解L2误差观察。上述`R0`是自身初始残差；收敛由自身方程标准决定。`run_case.py`在应用退出时固定整程墙钟，独立的`analyze.py`、路线间场差比较及绘图在其后执行，不计入该墙钟。路线间比较使用同网格自由度向量的2范数差，不等同于制造解资格中的有限元积分L2误差；应用内的物理观察、收敛监控及输出仍计入整程时间，并另报可用的分项。

第三批对1 s起步、10 s起步及1000 s起步进行了有耗时门槛的同网格比较；小步未体现总耗时优势，活动卡暂保留初始Δτ=1000、成功倍增、失败减半。这是已测求解配置，不是物理时间尺度要求，也不预设必须到上万伪秒。成功需R_st≤1e−8、接受步变化≤1e−8、无积累归一化收支≤1e−6，达到步数/时间上限不算成功。过小步长还可能受大储存量差分舍入限制而被拒绝。检查点按V6同时保存场、材料、Accepted、观察、BDF和两层局部U历史；通过time.checkpoint_interval/checkpoint_directory启用，time.restart_from指向已COMMITTED的step目录。

求解器允许数学上的零分支。正分支验收应另外运行：

```bash
python3 /data/nexus/tests/simplified_pwr/analyze.py /data/nexus/results/simplified-pwr/steady-picard
```

## 资格和复现证据

第三批求解优化的独立运行、公共ILU控制、失败试验及物理温差解释见[第三批目录](../../worklogs/261129-简化高温堆/批次3-求解与预处理优化/README.md)。前两批文档副本及原始证据入口分别位于同级批次1、批次2目录；其数字不冒充第三批最终程序的验收结果。

[当前棒束版结果](../../results/homogenized-pwr-261129/README.md)给出100×100四路线的五场/u、功率与完整收支、抽样ParaView序列、归一化残差曲线、分支范围及最终身份。284项联合回归、独立SDK作者工程和最终审计通过；[性能报告](../../results/homogenized-pwr-261129/PERFORMANCE.md)分列普通墙钟、独立profile、MPI2、显存及200网格Newton探索，并说明桌面GPU活动限制。最终源码/SDK/程序/输入和证据归档见该结果文档末节。

`tests/simplified_pwr` 负责输入编排及独立检查；本目录 `tests/` 仅负责公式、全方向与冻结温度谱资格，不进入生产应用。

所有已测一致性限于记录的初猜、网格和参数范围；未证明全局唯一性、真实动力学稳定性、真实材料有效性、物理瞬态时间精度或多卡性能。本次不扩展真实物理瞬态、完整NS或跨维模型。

## 焓模型独立对照（2026-12-04）

原cpθ模型及上述四份活动卡保留。另提供积分能量材料`SensibleEnthalpy`，以原cp多项式和显式`reference_temperature`计算h(T)=∫cp dT、dh/dT=cp；属性`pwr_specific_energy`的单位为J/kg，允许参考温度以下的负显热。该材料沿用原温标和温度区间，不改变密度、比热或导热数据。

`EnthalpyFlux`、`EnthalpyOutflow`分别声明体弱通量εk∇T−e_zGh和出口Gh及完整方向；同一出口响应注册为`EnthalpyOutflowIntegral`。`SolidSensibleStorage`、`FluidEnthalpyStorage`声明(1−ε)ρ_s h_s和ερ_f h_f的整量储存及方向，由现有`time_derivative: true`协议处理历史。固体采用固定密度、忽略机械功的比内能近似，流体采用近等压、忽略压力功/耗散的焓近似；不等同于完整可压缩热力学或两相水模型。

本次测试卡把能量参考温度设为入口563.15K，两相h(T_ref)=0。比热系数仍原样显式给定；核热参数、边界、求解器和A≈188保持原值。完整输入与结果位于[焓模型测试目录](../../worklogs/261129-简化高温堆/测试-焓模型-CUDA-Newton-261204/范围与结束条件.md)。生产计算范围仅100×100 CUDA整体Newton直接稳态，未运行焓伪瞬态。新增物理类不负责FE、预处理、松弛或调度；平台源码没有因本扩展改变。
