# 模块作者契约

复制 [最小源码工程](/data/nexus/modules/tutorial/README.md)，先写一个物理类，再在 `register.cpp` 注册名字。该工程仅链接安装SDK的Framework和数值依赖；不链接内置热、中子或Darcy模块。高级、有状态资格在tests/sdk/advanced，不是初学模板。

## 一个文件写什么

| 对象 | 唯一直接平台头文件 | 作者写的内容 | 平台完成的内容 |
|---|---|---|---|
| ValueKernel | `<nexus/Kernel.hpp>` | validParams、构造、value(Point)、direction(Point,Point) | ∫v f、场插值、积分回散、约束、材料链式导数 |
| FluxKernel | `<nexus/Kernel.hpp>` | 同上；value/direction返回PointVector | 标量未知量的∫∇v·q；不是向量H1 |
| BoundaryValueKernel / BoundaryFluxKernel | `<nexus/Boundary.hpp>` | Point输入、value/direction，与体响应相同 | 外边界内侧值/梯度/材料迹；∫v f或∫v q·n，平台提供外法向 |
| ScalarMaterial | `<nexus/Material.hpp>` | 参数/依赖/输出、标量公式和方向导数 | Provider适配、绑定、Current链式组合、Accepted投影、区域选择与校验 |
| ScalarFunction | `<nexus/Function.hpp>` | validParams、构造、value(FunctionPoint) | 坐标/时间传入、CPU/CUDA投影，接入初值/边界/源/误差参考 |
| DirichletValue / NeumannFlux / RobinCoefficient | `<nexus/Boundary.hpp>` | validParams、构造、value(FunctionPoint) | 已有标量H1约束、边界载荷、边界质量；时间与事务恢复 |
| 注册 | `<nexus/Components.hpp>`及自己类的头文件 | 名称与类型对应 | 使用既有ComponentRegistry；不建立第二套注册/求解器 |

每个物理类一对hpp/cpp。hpp声明类及纯值成员；cpp写上述方法。构造发生在主机，只保存double和输入句柄；不保存GridFunction、FE空间、mfem向量、虚拟owner或设备指针。公式标记`MFEM_HOST_DEVICE`，不得分出另一份CPU物理公式。没有AD，Current必要方向缺失即报错。

`Parameters`同时驱动参数解析和绑定。`real/requiredReal`声明常数、单位、说明；`range`为有限闭区间；跨参数关系在构造中校验。`input(name,quantity,unit)`读标量值；`gradient`读标量H1场梯度。梯度声明中的单位是原场单位，空间微分由FE处理。`material(name,quantity,unit)`追加一个材料输出；构造用`input(name)`取得它的句柄。`property`声明材料输出和是否严格为正；`phases`声明该公式支持的材料相，不转换单位，也不新增多相数学模型。

默认Kernel按非线性处理。`affine()`是作者对“材料输出固定时，显式场读取是仿射关系”的承诺；材料Current依赖仍由平台加入非线性及交叉方向。不要给u*v或u³错误标注affine。值和方向的输入顺序由句柄生成，作者不用维护通道编号。

通量示例为 [NonlinearFlux.cpp](/data/nexus/modules/tutorial/src/NonlinearFlux.cpp)。这里q是∫∇v·q的弱式通道系数；导热取q=k∇T，物理热流为−q。其方向为δk∇T+k∇δT；δk来自同一ScalarMaterial。对于已知标准扩散，注册`components.diffusion("Conduction","temperature","K","thermal_conductivity")`可以使用已有原生PA编译；自定义Flux不是声称任意公式都自动优化为原生算子。

## YAML与来源

YAML选择组件、材料、参数和具名绑定。Current读取当前求解状态并参与JVP；Snapshot按子求解冻结；Accepted读取实际已接受数据；冻结一个材料输入只去掉该输入方向，不能去掉∇δT。标量材料快捷接口暂不接受History；历史与有状态本构使用已有高级协议，不以轻量类包装绕过事务能力。

具名Function在`coefficients`声明：`{name: prescribed, type: LinearTemperature, parameters: {...}}`。字段使用`initial_function: prescribed`（与initial_value互斥）；Dirichlet/Neumann用`value: prescribed`，Robin用`h: prescribed`；体源和L2参考用`coefficient: prescribed`。Function不读取未知场或其他材料，初值按time.initial投影。标量H1/L2支持这一初值入口。初值声明进入当前格式的物理指纹；不保留旧指纹算法。

参数单位、字段quantity/unit、空间和分量按既有契约验证。平台尚无任意弱式的自动量纲推导；Function参数单位声明不意味着自动确认任意源、边界公式的量纲。模型作者仍须给出弱式单位与正负约定。非线性响应积分通过 `components.functional<T>` 明确注册；原有 integral 仍表示常数/区域权重。两者不能互相冒充。

## 身份与状态

`formulaRevision("2")`是作者显式提供的公式语义版本，不能自动识别任意C++公式变更。公式/规范参数进入材料数据身份；使用到的Kernel、Material、Function版本进入检查点，联立组及声明角色汇合时检查冲突。运行数据revision、场/网格/Accepted版本与公式版本不同。

公式使用 formulaRevision 声明修订。任何缺失或不匹配的必需身份记录都拒绝；没有兼容标志。更改公式必须提升修订。

轻量对象是无状态公式。状态、共享、Accepted提交与失败恢复继续由FieldRegistry、材料缓存、EquationLifecycle和整体事务管理。AcceptedMaterialSet按所选属性收集跨秩一致的依赖并集，并校验全部已配置绑定；不构造未用材料，不静默忽略非法绑定。局部非线性储存支持BDF1整响应历史；仍不支持向量H1、内部面/DG跳跃、hp/复杂DOF、AMR历史转移或跨网格联立导数。

thermal.energy项要求合法瞬态生命周期；仅选扩散而没有储能时须显式使用transient_composed。稳态导热用thermal.conduction；不允许未初始化Accepted属性进入稳态数值执行。

当前仅支持 case_version 3 的显式组合输入；旧 scalar/热预设、旧材料元数据补齐、旧诊断别名与旧源码原型删除。高级 ComponentRegistry/EquationPiece/生命周期协议用于真实高级能力，不承担历史源码兼容。旧 Navier/Stokes 物理源保持不变。

## 新模块资格步骤

1. 复制工程；先保留一个最小物理类、注册和YAML。列出物理公式、量纲、定义域与解析方向。
2. 参数默认/范围、物理量名称、单位、H1/L2及分量先声明；不要在公式里猜字段名或寻找耦合系统。
3. 加材料时只写ScalarMaterial；材料绑定和有限元矩阵元素由平台处理。常数/标准质量/源项直接使用已有注册项。
4. 先CPU执行制造解与JVP差分检查；已有显式切线支持范围内比较切线。再CUDA和MPI2。
5. 分别扰动各Current依赖和联合方向；让Current、冻结、Accepted数值故意不同。验证正负源收支和必要的守恒。
6. 拒绝单位/数量/空间/分量、参数范围、缺导数及公式版本错误；做重启、版本变化及需要的状态事务故障恢复。
7. 从源码树外复制并编译，只链接安装SDK。保存源、参数、构建、程序哈希和原始结果；测试数不代替数值证据。

当前资格入口与分层测试见[测试说明](../tests/README.md)。普通模板不包含上述负例和故障注入；它们位于tests/system/check_authoring.py、check_scalar_authoring.py及tests/authoring。

检查点外层只写/读 V6。每秩实际身份、根清单和载荷一致性必须校验；旧版本由历史冻结程序负责。见[检查点契约](material-checkpoint-identity.md)。

## 边界、RT材料与热项

边界通过 `components.boundary<MyBoundary>("MyBoundary")` 注册，YAML边界项写 `type: MyBoundary`、`name`、`field`、`attributes`、`parameters`。这三个预给定类型只接受坐标/时间/常量参数。未知场相关的外边界改用 BoundaryValueKernel/BoundaryFluxKernel，不能向预给定Function偷偷增加读场。NeumannFlux表示右端的 ∫v q，RobinCoefficient表示左端的 ∫v h u；外界温度的 h T_ext 须另声明Neumann载荷，不隐式增加项。初值沿用 ScalarFunction 与字段 initial_function，积分/L2观察选择已有组件即可。

Darcy使用原有RT/L2及有限项族。`components.vectorMass(name, property, material_inputs)` 表示 ∫v·r u：r由同一ScalarMaterial提供，r的场依赖、交叉JVP、Current/冻结遵循公共材料协议。`material_inputs`来自材料的 validParams().inputs()，不自行编号通道。Divergence和转置项在YAML显式选择；不存在新的流动方程或一般RT Kernel作者基类。见外部darcy.yaml和23行LinearResistance.cpp。

热生产项为 thermal.energy.storage/diffusion/advection/source/stabilization/integral/material_diagnostics。每项只接收自身参数；未知参数和共享资源冲突拒绝。初值由字段 initial_function/initial_value 声明，普通观察在 observables 显式选择；没有旧 thermal.transport 广参数项、initial 或 observations 聚合兼容入口。

观察优化只复用几何、积分权重及scratch：每次重新读取场与参考函数，不缓存trial/Accepted值。标量L2批量路径覆盖固定阶VALUE四边形/六面体；其他空间、负积分权重继续MFEM原路径。网格/节点/空间版本改变失效。不增加hp、AMR状态转移承诺。ScalarIntegral缓存线性积分权重；常量弱测试配对一次构造、一次MPI归约多个项。`NEXUS_DISABLE_BATCHED_OBSERVATIONS=1`仅用于独立消融，退回原L2/积分，不改变观测频率。

历史各阶段证据保留在工作日志和冻结归档中。旧 Navier/Stokes 未迁移；旧darcy_linear_system.hpp/declareDarcyEquation重复完整声明已删除，外部作者使用现有贡献组合。


## 统一观察与完整作者工程

观察事件、实际状态来源、频率、事务、资源与支持边界见[观察与生命周期契约](observations-and-lifecycle.md)。作者源码现位于modules/tutorial、modules/neutron_example；examples 仅存算例输入。独立工程的exchange.yaml给出常容量双温交换、k(T,p)材料、时间推进、L2、积分与接受历史的完整组合，非高温堆数据。

## 局部边界、泛函与整量储存

未知量相关边界的YAML同时支持 `bindings/material_map/material_state`，沿用体响应的schema、材料链及Current方向。边界 `attributes` 选择外表面，材料区域仍取相邻体单元属性；两者不可混淆。BoundaryFluxKernel返回的PointVector维度必须等于空间维度，平台计算法向配对；作者不用读取FE法向。当前边界范围为同网格、标量H1/L2、固定阶四边形/六面体，非内部面通量。

`components.functional<Formula>("Name")`复用同一个Value或边界公式。YAML放在observables，使用test_field和相同的具名绑定；结果为与常数测试函数1的积分。可选 `output_field` 必须为同网格标量L2/Q0，由平台生成逐单元平均值；输出字段须声明且不能占用求解未知量。不添加作者侧投影或观察循环。

ValueKernel项的 `time_derivative: true` 声明完整储存量U(x)。作者只写U和δU，平台执行 `(U_current−U_accepted)/dt`。测试字段可与读字段不同（例如测试压力、储存密度依赖温度）。只能使用Current/Snapshot读场；不能把Accepted/History作为新储存状态，也不能给边界、泛函、Gradient测试通道加该标志。当前局部储存仅BDF1；完整历史、材料及场的提交/恢复由平台处理。

可复制的非核示例为 [nonlinear-storage.yaml](../modules/tutorial/nonlinear-storage.yaml)、[CubicStorage.cpp](../modules/tutorial/src/CubicStorage.cpp) 和 [CubicBoundary.cpp](../modules/tutorial/src/CubicBoundary.cpp)。综合独立应用见 [simplified_pwr](../modules/simplified_pwr/README.md)。
