# 构建、安装SDK与验证

本机验证使用GCC 13、MPICH、CUDA 13.3以及`deps/install/gpu-cuda133`下的MFEM 4.9/Hypre 2.33。其他环境应先提供相同受支持依赖；不要混用CPU和CUDA版MFEM的头文件/库。下列架构120是本机GPU，应按目标设备设置。

```bash
cmake -S /data/nexus -B /data/nexus/build/contract-cleanup \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_COMPILER=/usr/local/mpich/bin/mpicxx \
  -DCMAKE_CUDA_COMPILER=/usr/local/cuda-13.3/bin/nvcc \
  -DCMAKE_CUDA_HOST_COMPILER=/usr/bin/g++-13 \
  -DCMAKE_CUDA_ARCHITECTURES=120-real \
  -DCUDAToolkit_ROOT=/usr/local/cuda-13.3 \
  -DNEXUS_PLATFORM_ROOT=/data/nexus/deps/install/gpu-cuda133 \
  -DNEXUS_MFEM_SOURCE_ROOT=/data/nexus/deps/mfem-4.9 \
  -DCMAKE_INSTALL_PREFIX=/data/nexus/install/current
cmake --build /data/nexus/build/contract-cleanup -j 10
cmake --install /data/nexus/build/contract-cleanup
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export LD_LIBRARY_PATH=/usr/local/mpich/lib:/usr/local/cuda-13.3/lib64
ctest --test-dir /data/nexus/build/contract-cleanup --output-on-failure -j 2
```

从已有缓存切换CUDA版本应使用新的构建目录，避免旧工具链探测值。构建结束后再启动验收；测试运行中不重链接其可执行文件。依赖库运行路径与编译版本一起记录。

只构建应用/SDK时可设置`BUILD_TESTING=OFF`；测试目标和夹具不进入生产模块。实际CUDA SDK同时验证`--device cpu`与`--device cuda`，这不等同于另行验证了CPU-only依赖构建。

新作者从[教程工程](../modules/tutorial/README.md)或[两个物理类的工程](../modules/neutron_example/README.md)开始。复制整个目录后，`find_package(Nexus)`只读取安装头文件、Framework库和数值依赖，不把主源码作为子工程加入。若更改SDK公开头文件，重新安装并重新编译消费者。

[测试目录](../tests/README.md)说明资格责任和独立SDK运行入口。主CTest、独立作者、TWIGL加密以及性能必须标记所用程序/输入身份。性能用`tools/perf/review_abba.py`分别指定基准和候选卡；无profile整程墙钟与同步profile/显存采样分开执行。旧结果、旧运行时和输入保留在历史标签及results归档，不恢复成第二个开发仓库。

独立均匀化棒束应用[simplified_pwr](../modules/simplified_pwr/README.md)同样通过nexus_add_physics_application构建；不会自动加入内置nexus程序。完整资格须复制模块到源码树外，用安装SDK编译，核查link.txt/ldd无内置物理库，再运行CPU/CUDA×MPI1/2。局部储存、边界与约束公共资格在主CTest；应用制造解、四路线、网格和恢复由tests/simplified_pwr编排。

第三批的公共ILU配置/分项、三组Picard和MPI伪步归约修复，见[第三批证据](../worklogs/261129-简化高温堆/批次3-求解与预处理优化/结果.md)。其中candidate-final/freeze.json和platform-program-sha256.json标记最终应用及联合验收程序，qualification-final保存本轮结果；candidate与runs/final是已被MPI资格淘汰的较早候选，不能作为最终交付程序的验收。用户要求本批次每个选定配置只作一次普通计时及一次独立归因，不为统计均值刻意重复。

后补`coupling.relaxation_method: fixed_sweep`将已有整轮固定混合独立开放，资格覆盖独立双场首轮代数值、无历史首轮Anderson等价、极小更新拒绝、BDF历史/回滚及跨方法检查点拒绝；见[整轮松弛补充](../worklogs/261129-简化高温堆/批次3-求解与预处理优化/fixed-sweep-ablation/结果.md)。该补充使用自己的candidate身份和安装SDK；此前六组合和旧批次均继续引用各自冻结程序，不作为新程序重跑结果。
