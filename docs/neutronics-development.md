# 中子模块作者入口与有限项族

第一次写模块从[最小中子作者工程](../modules/neutron_example/README.md)开始：一个19行Material公式、一个吸收Kernel和注册文件。只包含`nexus/Material.hpp`、`nexus/Kernel.hpp`、注册时包含`nexus/Components.hpp`。不要从多群表读入器或故障注入测试复制整套系统。

## 生产职责

| 源文件/类 | 唯一职责 |
|---|---|
| ExponentialCrossSection、ExponentialDiffusivity | 温度指数反馈的值和解析方向，分别声明截面1/m、扩散长度m |
| FissionHeat | E Sigma_f(T) phi及温度/通量方向，输出W/m3 |
| two_group_data | 有限两群物理数据/输入声明、物理域校验；冻结场捕获委托LocalPropertyBatch |
| two_group_terms | 两群弱式有限展开；Current采用MaterialUse，显式冻结采用共同批量系数 |
| multigroup_cross_sections、multigroup_data | 物理表含义、读入及群/材料索引校验、实际数组身份，不构造求解器 |
| multigroup_terms | 扩散、移出、散射、裂变、1/v储存的有限展开；StructuredMass或原生表示由共同平台消费 |
| neutron_boundary | 泄漏/反射/反照率物理边界，显式选择群 |
| *_observations | 物理诊断含义；积分执行仍由平台承担 |
| precursor_terms | 单个先驱核组的物理项，不含TWIGL参数/初态/扰动/求解器 |
| frozen_formulas | 显式冻结反馈/裂变公式，交由平台FrozenResponseCoefficient绑定和更新 |
| examples/neutronics | 显式材料表、TWIGL参数/扰动/初态平衡/归一化、参考数据；无运行时预设展开 |

已删除未使用的declareTwoGroupEquation/declareMultigroupEquation完整实现和头文件，以及其独占诊断/PW系数实现。生产只有注册有限项族→EquationDefinition→公共计划这一条链。tests/reference的旧TWIGL是独立数值参考，不是第二个生产入口。旧Navier/Stokes未改物理实现。

## 量纲与输入边界

推荐新输入完整声明：群通量neutron_flux、`1/(m2 s)`、标量H1；先驱核密度neutron_precursor_density、`1/m3`、标量L2；温度temperature/K、标量H1或L2。Darcy速度velocity/m/s为单份原生RT（components=1），压力pressure/Pa为L2，阻力Pa s/m2。分量数不是RT空间维度。

物理项要求显式quantity/unit；缺失或错误声明均拒绝。单位标签不转换数值。历史TWIGL/WIMS数值回归保留原输入长度与归一化约定，其本轮输入迁移不是经过独立核实的SI数据转换，不能直接用作新的工程输入。新SI物理组件资格使用modules/neutron_example及tests/system/check_neutron_contract.py中的独立数据。

两群推荐项要求明确提供完整有限材料表：diffusion[2]、absorption[2]、nu_fission[2]、neutron_speed[2]、temperature_coefficients[7]、downscatter和reference_temperature。固定源/特征/瞬态均显式选择有限物理项和完整参数；不再有应用别名或隐式subcritical_fuel默认值。完整表便于同一材料被多个项共享，单一新公式无需使用此进阶项族。

两群温度Current读取当前基点/trial，材料与通量/梯度的两个方向全部保留。Snapshot/Accepted明确冻结材料输入，仍保留通量方向；原生批量执行用于冻结材料，不伪装为当前切线。跨网格传递继续仅支持显式冻结值，没有新增跨网格联立导数。

## 单先驱核组符号

∂C/∂t + lambda C − beta sum_g(nuSigma_fg phi_g) = 0；通量方程的延迟发射项为−chi_d lambda C。lambda是衰变常数1/s，不是半衰期。storage/decay作用于自身密度；birth从H1通量到L2密度，emission反向耦合；beta和spectrum属于[0,1]。跨项的谱归一化及多先驱核群模型不在本轮自动补造。

TWIGL输入显式选择这四类物理项，名称、原始参数、平衡与特征值归一化关系不变。没有新增时间离散或非线性储能；BDF、初态平衡解、历史/整体事务由现有平台完成。

## 开发资格与剩余边界

先独立运行最小Kernel/Material例，再用生产两群项验证Current/冻结/Accepted及显式切线；检查CPU/CUDA、MPI2和缺参/单位/分量/来源负例。已有TWIGL阶跃、斜坡、平衡、加密、重启及Darcy–热/事务联合测试仍需最终候选通过。测试数量不是正确性证明。

一般任意G的温度依赖全截面族、多个先驱核组/延迟谱、一般流体模型及非线性储能均未在4C扩展；可用公开ScalarMaterial/Kernel构造受支持的小型组合，但不能因此宣称大G高效Current族已实现。下一阶段先确认物理定义与输入参数，再决定是否需要新的通用机制。本轮不开始高温堆。

静态多群不接受无效temperature设置；推荐项也不接受temperature_coefficients、reference_temperature或downscatter占位字段：当前执行不消费的物理选项必须报错，不能以schema接受代替支持。温度反馈应选择明确支持的两群Material或公开Material/Kernel组合，不能默认为静态模型悄悄忽略。
