# 最小中子材料/Kernel作者工程

这里只有一个Material、一个Kernel和注册文件；只链接安装后的`Nexus::Framework`，不链接内置中子或导热模块。复制整个目录到源码树外即可。它是公共接口资格例，不是高温堆，也不指定后续流体模型。

| 文件 | 照写内容 |
|---|---|
| `include/CrossSection.hpp`、`src/CrossSection.cpp` | `#include <nexus/Material.hpp>`；声明参数/单位/输入/输出，构造保存参数与输入句柄，写值和解析方向 |
| `include/Absorption.hpp`、`src/Absorption.cpp` | `#include <nexus/Kernel.hpp>`；声明通量与材料输入，写弱式被积值Sigma*phi及其方向；不写FE矩阵元素 |
| `src/register.cpp` | `#include <nexus/Components.hpp>`，注册两个类 |
| `two-group.yaml` | 两个通量复用同一个类和材料；配置未知量、材料、连接、数值策略和参考源 |
| `CMakeLists.txt` | 声明应用与源文件，使用已安装SDK |

CPU/CUDA同一公式。Current的温度/通量交叉导数由平台链式组合；把材料输入显式改为snapshot/accepted仅冻结该输入，通量方向仍保留。这个例的温度初值300 K，求解值330 K；Current通量应为exp(-0.3)，冻结初值时为1。T方程只是可控资格载荷，不是物理能量方程。

```bash
cmake -S . -B build -DNexus_DIR=/data/nexus/install/current/lib/cmake/Nexus \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER=/usr/local/mpich/bin/mpicxx \
  -DCMAKE_CUDA_COMPILER=/usr/local/cuda-13.3/bin/nvcc -DCMAKE_CUDA_HOST_COMPILER=/usr/bin/g++-13 \
  -DCMAKE_CUDA_ARCHITECTURES=120-real -DCUDAToolkit_ROOT=/usr/local/cuda-13.3
cmake --build build -j4
OMP_NUM_THREADS=1 build/neutron_example two-group.yaml --device cpu --no-vis
```

按本机CUDA架构调整最后一项。公式改变时同时更新`formulaRevision`；默认修订1不是源文件自动哈希。公开契约和完整资格见[模块契约](../../docs/module-development.md)。多群有限项族属于进阶接口；不要从大型资格/故障注入文件开始照写普通材料。
