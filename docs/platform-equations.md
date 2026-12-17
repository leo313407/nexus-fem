# 平台数值执行契约

当前主线的入口是 ComponentRegistry、带 schema 的贡献/方程声明、EquationPiece 和 EquationDefinition。普通作者通过 Kernel/Material 类产生同一声明，不建立并列运行时。输入格式见 [input-contract.md](input-contract.md)。

## 声明、依赖与编译

Application 先声明各方程，枚举原生项、LocalContribution、材料输入、系数及显式传递的真实依赖，建立场所有权与连接图，选择求解组，再编译 DiscretePlan。零结构不产生假依赖；完整传递身份包含生产者/消费者、源/目标场、输入名、用途和刷新边界，歧义拒绝。

Current 读场必须是组未知量。未指定组边界时平台合并必要组；若跨显式组边界，要求输入显式改为 Snapshot/Accepted 或合并组。局部项和原生双线性项均不再执行 current-if-owned 推断。原生项使用 trial_state，局部/材料输入使用 FieldRead 的 level。History 由带 time_derivative 的项和时间积分器提供，普通 FieldRead 不接受无索引历史。

Snapshot 按子求解边界捕获；Accepted 使用独立接受态，不在 Newton/trial 或分区扫掠中跟随当前解。显式传递可声明 setup/per_step/per_iteration 等受支持边界；普通直接读场不能只改元数据就声称具有这些存储平面。Accepted 不构成反馈边。单向链按拓扑顺序求一次，循环连通组按所选分区策略求解，组内传递导数不受支持而明确拒绝。

## 离散和线性化

标准贡献声明 Diffusion/Mass/VectorMass/Divergence/Source 等数学角色；平台根据 FE 空间、积分规则和系数能力选择完整或部分装配。LocalContribution 声明测试通道、输入读场和静态编译的 value/direction 函数。有限多群族可展开为普通贡献，或使用相同数学含义的 StructuredMassContribution。选择与物理系统名称无关。

残差 F(x) 包含实际边界提升、约束、体/边界项及时间历史。解析 JVP 是真实 dF(x)[δx]，包含材料链式方向和交叉方向。预处理可以近似，但不能以其省略项冒充真实切线。已有显式切线支持 serial CPU/full 的相应空间和 fp64 结构项；不要求 GPU 建立稀疏矩阵。

线性识别消费整个当前依赖结构；冻结某个材料输入只删除该输入方向，仍保留弱式其他当前方向。线性问题使用线性快速路径，不强迫 Newton。非线性执行保存独立 Newton 基点、trial 和有效线性化缓存，采用残差缩放、线搜索和可选择 PC 更新间隔。默认线性强迫项保持固定 `solver.relative_tolerance`，并支持显式启用 Eisenstat–Walker Choice 2 自适应线性容差与跨非线性求解的有界 PC 复用（默认关闭，含线性求解未收敛时的单次自动刷新回退；回滚、时间导数尺度变化或强制重建开关会立即失效复用槽位）。强制 linear 与真实非线性或非默认 P2 开关冲突时拒绝。

约束由平台统一处理。鞍点结构显式声明乘子/主块与零均值；Krylov 方法必须符合算子性质。Darcy 的最终鞍点 PC 直接建设并绑定真实速度块，不能为恢复旧迭代数回退正确绑定。原生线性质量仍支持既有BDF1–3。局部非线性储存另以同一LocalResponse的BDF1整量差分执行；不隐式改成焓，BDF2/3明确拒绝。

## 状态、观察与事务

物理状态由其所有者提供生命周期，平台拥有组事务、接受场、观察历史和 BDF 历史。组合生命周期要求合法成员数据视图、成员作用域和恢复点；不能删除能力检查或用空包装器绕过。共享资源按真实场、材料图和绑定身份去重。

贡献、诊断和状态以成员身份隔离；成员名转义避免路径或点分隔歧义。新主线只发布声明名称，不复制旧诊断别名。组内任一成员或部分 commit 失败后，恢复材料、物理状态、Accepted、观察和 BDF 历史，再允许重试。检查点采用 [V6 身份与载荷契约](material-checkpoint-identity.md)。

L2、积分、上下界、数值收支和输运数均由平台观察服务调度。物理模块只提供需要的量或物理权重。选择场、参考函数、时间事件与频率属于输入；观察工作量不会为性能数字而移除。

## 复用与计量

静态原生算子缓存按数值系数身份、空间/网格/几何/区域和装配方式区分；时间/刷新依赖不会误命中静态缓存。可合并原生项共用执行，局部贡献保留各自材料基点与区域限制后共用测试积分。限制映射、中间向量、积分权重和批量 L2 按真实布局复用，回滚和重绑定推进失效身份。

`RegionalTimeCoefficient`保留主机权威区域表及独立的设备投影缓存；主机`Eval`/区域观察与PA投影必须得到相同当前数值。版本只在区域值真实变化时递增，平台不因时间推进到同值平台段而重建原生算子；恢复旧时刻时重新计算数值并保持版本单调。CPU/CUDA使用同一预条件复用条件：启用复用、已有对象、未失效且没有局部响应项。系数版本变化、BDF质量项尺度变化、重绑定或回滚仍触发更新；不通过忽略失效或冻结真实物理系数实现复用。

无 profile 的整程 AB/BA 统计从启动到退出，覆盖配置、声明/编译、求解、接受/误差观察和场输出。Profile/trace 单独归因：父子 scope 不相加，跨秩 max 与 CUDA 等待不能再次当成额外工作量。主要报告中位数、均值、绝对秒；历史 App total_seconds 不等同于统一整程边界。

## 保留与限制

旧 Navier/Stokes 小程序的物理源保留，其专用构造受明确调度与依赖检查；不把它当作新流体模块模板。MFEM/Hypre 的版本适配属于依赖桥，不是历史 Nexus 接口兼容层。FrozenResponseCoefficient 是显式冻结值提供者的 FE 适配，不能用于声称 Current 导数的路径。

当前不扩展 AD、向量 H1、内部面/DG跳跃、hp/复杂 DOF 变换、自动 AMR 状态转移、跨网格联立导数、动态 ABI。标量外边界响应的范围见下文。后续若增加数学范围，先定义离散、状态和资格，不通过隐式冻结改变方程。

串行非一致网格的 `equation.local_algebra` 仍是显式的离散代数选择，仅用于保持 MFEM ex5 的局部自由度参考口径；常规路径使用 true DOF。它不是旧 YAML 别名，不能把该参考测试解释为已经验证一般 hp/复杂 DOF 约束。未因清理而静默更换这个离散问题；若以后统一其数学口径，应对照包含约束的参考再单独迁移。

## 局部响应扩展与数值选择

外边界LocalContribution使用体单元内侧值、物理梯度和材料链。`NormalValue`测试通道是v n_i，BoundaryValue则直接配对v。边界与体内共享解析方向；serial/full真实切线、MPI/CUDA JVP包含出口交叉项。强约束自由度去重；分布式边界提升在所有秩参与，即使某秩的本地约束集为空。

局部项的 `integration_rule` 为 `gauss`（默认）或 `nodal`。nodal在张量单元上采用按读/测试最高阶确定的p+1点Gauss–Lobatto，不能同时指定integration_order；不支持单纯形nodal规则。同点反应及配对积分必须显式选择同一规则。该选择改变离散积分，必须作制造解和网格资格，不能宣称自动满足严格最大值原理。

`streamline_residual`沿同一EquationDefinition消费完整局部体响应，R=s−div(q)，添加τ(d·∇v)R。输入direction必须为单位向量，τ=strength/||J⁻¹d||。div(q)由同一积分点通量的单元张量插值导数得到，材料、源和整量BDF储存都进入R及其方向。支持1—3维标量H1张量单元；该行局部体项必须同规则；允许原生标量Source及边界项，拒绝其他原生体项/structured混合。不增加横向压力扩散；常数测试下稳定化和为零。

`local_ilu`组装同字段局部真实切线（含材料、边界、储存、稳定化）及原生对角项，使用Hypre块Jacobi ILU、跨字段/跨秩独立预处理。填充级别0/1、RCM/无重排序和直接/迭代三角求解由`solver.local_ilu`选择，默认保持ILU(1)+RCM+direct。交叉字段方向仅在PC省略，真实JVP保留。要求平行空间，不支持structured；CPU后端的MPI1平行空间也可用。未知PC名称拒绝。CUDA路径仍有主机局部矩阵构造，不宣称全流程设备驻留。

对于声明的互不共享字段的RT/L2质量–散度鞍点块，`local_ilu`沿用分块对角Schur结构：主块M由原生质量和局部Value–Value切线构成，压力近似S=B diag(M)⁻¹ Bᵀ，包含散度项尺度平方。M和S分别应用相同ILU配置；其余标量场应用同字段真实切线ILU。主块强约束消元后构造S；零均值压力保留常数模投影、仅PC内固定一个压力自由度及输出零均值修正，真实方程不加压力正则项。CPU/full与CUDA/partial均显式组装同一PC矩阵，真实算子继续使用各自后端。拒绝共享鞍点字段、非RT/L2及含主块梯度方向的组合。该分派只依赖空间与数值角色，不识别物理模块名。

显式`mass_schur_amg`采用主质量块Jacobi、上述近似压力Schur块AMG；同组或独立标量椭圆块采用滞后扩散/质量近似AMG。CPU与CUDA均组装PC矩阵，使用统一的BoomerAMG参数：PMIS(8)、无激进粗化、extended+i(6)、强连接阈值0.25、Pmax=4、l1-Jacobi(18)、前后各1次平滑、粗层直接松弛(9)、最多25层、每次一次V-cycle、内部容差0。`auto`仍保留既有后端默认；仅写AMG名称而依赖MFEM默认不能声称CPU/CUDA同配置。相同参数不保证并行粗化的层次或浮点结果逐位相同。上述显式PC要求并行空间（允许MPI1），真实残差及JVP不受PC近似影响。

开启`NEXUS_PROFILE=1`时，`<plan>.<field>.ilu.setup`记录懒分解，`ilu.apply`包含分解与实际应用，`ilu.vector`再包含MFEM向量包装。用`ilu.apply.exclusive_seconds`看排除分解的应用，用`ilu.vector.exclusive_seconds`看包装；不能把父子inclusive时间相加。原`preconditioner_apply`仍是包含这些工作的父区间。资格分别检查默认与原MFEM路径一致、选项真实改变PC、精确外层残差、分解只发生一次以及CPU/CUDA/MPI2；不从小矩阵资格推断任意应用下迭代式三角求解都有效。

Newton `field_scale(s)` 与 `residual_scale(s)` 定义固定列/行尺度：求解R⁻¹JS的修正，回到物理场时乘S；不改变物理方程。JFNK扰动使用列尺度。PC同样进行左右变换。逐列/联合有限差分资格采用有量纲尺度及步长扫描，不能用绝对1e−6扰动1e18量级未知量。

## 分区扫描、初始化和伪稳态

自身Snapshot并声明 `refresh: per_iteration` 的项建立真实反馈循环。每次扫描先保存子求解快照，再按调度顺序更新。fixed在每个求解组返回后松弛，fixed_sweep在整轮未松弛扫描后统一作固定混合；Aitken/Anderson也在整轮后处理，并使用历史。fixed_sweep不存储加速历史，其扫描映射与相同分组的Anderson一致。完整扫描及所选松弛完成后刷新全残差和观察。收敛同时检查更新、未松弛固定点缺陷及完整尺度残差，极小松弛不能伪造成功。coupling.field_scales是固定非零参考，不随初猜或净差改变。

`solve.initialize: [system_names]`用于固定外部初值的代数一致化：先对全部场施加Dirichlet，按列表求解；移除时间贡献，外部Current显式冻结为Snapshot。只允许无物理生命周期、无特征初态的普通代数方程。它不预解未列出的热/核系统。

`time.pseudo_steady`使用原有TimeDriver。一次尝试在同一真实已接受历史上求解；失败或部分commit失败恢复整个事务，再乘shrink减步，成功后乘growth增步，受min_dt/max_dt/max_retries约束。成功停止须同时满足移除全部时间项后的完整R_st、接受步变化及无积累常数测试收支。max_steps/final是失败上限，小更新、含时间残差通过都不能替代稳态判据。它只是求稳态的算法时间，不能解释为物理瞬态精度资格。
