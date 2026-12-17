# 验证组织

测试按责任组织，历史阶段编号不再决定入口。主构建只使用当前输入；过去版本的兼容资格在历史标签与归档中重现。

| 位置 | 验证责任 |
|---|---|
| framework/tests | 离散、材料链式导数、约束、状态版本、依赖图、成员视图、整体事务、部分commit恢复 |
| materiallibrary/tests | 材料定义域、表格插值和解析方向、CPU/CUDA一致性 |
| modules/*/tests | 内置物理生产路径、制造解与收敛、保留Navier/Stokes参考 |
| tests/system | 应用输入、负例、联立/分区、连续/重启、跨秩故障和输出 |
| tests/simplified_pwr | 五场独立数学应用的完整输入、制造解、分支/网格/伪步/重启、逐坐标场比较和性能证据 |
| tests/authoring | 缺导数等故意不合格作者类，独立SDK编译 |
| tests/sdk/advanced | 完整方程、有状态材料/交换的高级资格夹具；不是初学模板 |
| modules/tutorial、modules/neutron_example | 可以复制走的独立作者工程，源码仅链接安装SDK |
| tests/cmake | 目标定义与分域测试清单；顶层CMake只包含入口 |

`tests/CMakeLists.txt`给全部测试设置同一依赖运行环境。CPU/CUDA/MPI2及必要MPI4项保留；GPU/集体故障测试串行执行。`production.cmake`按材料、求解器、中子、标量配置、渗流、运行时索引清单，`contracts.cmake`补充跨模块公共契约。

```bash
cmake --build build/contract-cleanup -j 10
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 ctest --test-dir build/contract-cleanup --output-on-failure -j 2
cmake --install build/contract-cleanup
```

完整验收必须在构建完成后冻结程序，运行期间不重编译。最终记录保存测试清单、主程序和测试程序哈希、SDK库身份、原始日志；中间通过记录不替代最终资格。

独立作者依次运行check_authoring.py、check_scalar_authoring.py、check_boundary_authoring.py、check_complete_authoring.py与check_neutron_contract.py（external模式），覆盖单独及联合材料扰动、实际Current/Snapshot/Accepted来源、显式切线、交换守恒、事件频率、初态/边界/参考函数、重启与负例。外部高级工程自带10项CTest。复制工程后按照各模块README配置SDK，不把主源码作为子工程加入。

`nexus_regional_time_coefficient_{cpu,debug,cuda}`检查区域时变系数在PA投影后的主机Eval、区域观察、完整/部分组装质量积分、同值平台段、返回初值及状态恢复；版本只随真实数值变化递增。TWIGL系统资格同时检查末态截面和时刻，阶跃平台段检查预条件器复用，不能仅凭功率参考吻合掩盖主机观察失同步。

旧断言的处理原则：保留同一数学量的阈值与恢复要求；删除的诊断别名改读显式观察名；旧输入改为结构化修改当前YAML；不再要求匿名项、隐式冻结、旧预设或旧检查点读取成功。旧格式、未知字段、无效参数、缺载荷须明确失败。动态恢复载荷先通过各秩完整性检查，再进入含通信的恢复函数。

旧scripts下三个acceptance脚本已经退役，其旧构建目录、历史输出位置和重复编排不再作为活动入口。使用这里的CTest命令；按域执行可用`ctest --test-dir build/contract-cleanup -L darcy --output-on-failure`。负例必须匹配退出码与目标错误文本，不能仅使用WILL_FAIL判断“失败即通过”。历史脚本仍可从4D标签或阶段5归档恢复。

独立作者已编译的四个消费者可用同一入口执行：

```bash
python3 tests/sdk/qualify.py \
  --tutorial build/sdk-tutorial/my_physics \
  --neutron build/sdk-neutron/neutron_example \
  --fixtures build/sdk-fixtures-final/authoring_qualification \
  --advanced build/sdk-advanced/my_simulator \
  --sources build/installed-author-sources --output results/sdk-qualification
ctest --test-dir build/sdk-advanced --output-on-failure
```

sources包含独立复制的tutorial、neutron、advanced源码与输入。驱动执行CPU/CUDA、1/2秩的作者正负例、实际来源、公式版本、独立生命周期，并核验运行前后程序身份；高级工程的10项CTest另行执行。性能不使用这些有并发和故障注入的运行。

`nexus_boundary_response`覆盖标量外边界值/梯度/材料、泛函、Q0平均和反作用，以及MPI仅部分秩有强约束时的集体边界提升。`nexus_local_storage`覆盖整U历史、跨行方向、不同Accepted来源、变步BDF1、小更新但R_st大时拒绝；`nexus_group_transaction`保留原BDF2资格并增加局部BDF1的跨成员、部分commit失败与减步重试。新储存不宣称BDF2/3或AMR历史转移。

`nexus_pseudo_stop_order_{cpu,cuda}_mpi2`在两个秩上故意颠倒字段对象的地址顺序，以相差17个数量级的两个场验证伪步变化量按语义身份归约；两场相对更新均为1e−9，应在一个接受步后满足稳态停止条件。`nexus_local_ilu_*`验证公共ILU选项实际改变PC、保持真实线性解精度、默认行为与旧Hypre配置一致、惰性setup的计数及CPU/CUDA、MPI2；配置负例覆盖未知项和不支持组合。
