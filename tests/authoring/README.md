# 作者负例与状态夹具

`ValueOnlyConductivity` 故意没有解析方向，用于验证 Current 拒绝及显式冻结；
`VersionedReaction` 验证公式修订和状态恢复。它们不是用户需要照抄的物理模板。
正例类来自 `modules/tutorial`，夹具只链接安装 SDK，不增加第二套执行路径。

复制到源码树外时，保持本目录相对 `../../modules/tutorial` 的布局，或仅修改
CMake 中教程源码路径。完整资格由 [SDK 驱动](../sdk/qualify.py) 调用。
