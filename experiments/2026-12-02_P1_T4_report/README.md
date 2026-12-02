# P1 T4：轨道正交归一（只报告）+ 积分硬检查（2026-12-02）

## 积分硬检查（代码正确性）

- `tests/test_integrals.cpp`：libcint 的重叠矩阵和偶极积分，对照独立实现（原始笛卡尔 Gaussian 的 Obara–Saika 递推，经同一个基函数→GTF 展开变换到基函数层）。
- 命令：`OMP_NUM_THREADS=8 OPENMTF_EXAMPLES=<本地 examples> /home/kasuga/scratch/openMTF_build/tests/openmtf_tests '[integrals]'`
- 结果：examples 中 97 个有基函数层的文件（graphene.fch 为 PBC 跳过）全部通过，重叠差 ≤ 1e-13，偶极差 ≤ 1e-12 × max(1, max|D|)；`All tests passed (487 assertions in 2 test cases)`，耗时 2 s。

## T4 报告（输入文件质量，不当门）

- 用户 2026-12-02 选择："T4 改为只报告，积分另设硬检查"。
- 判据推导（`apps/openmtf/main.cpp` 的 `cmd_orthonorm`）：对文件给出的每个数（MO 系数、指数、收缩系数）按其打印位数做一阶最坏情况传播得到上界 B_ij（指数/收缩系数的 ∂S 用 libcint 中心差分），比值 = |CSCᵀ − I| / B。
- 结果见 `t4_summary.md`：74 个在上界内，23 个超出（比值 1.1–770，偏差 1e-11–1e-6）；其中 17 个只有虚轨道超出，6 个占据轨道也超出（最多 11 倍，propylene N±1）。
- 结论（有依据的部分）：积分已被独立实现验证；基函数→GTF 展开与原版一致（密度对照 199707 个值 0 不通过）；这些偏差不能用文件的打印精度解释。
- 【未核实】偏差来自文件中的轨道本身（尤其虚轨道）正交性不够；没有 Gaussian 无法直接证明。

## 过程中的错误（记录）

- 我一度认为"libcint 路径有约 1e-6 的误差"，是把"全体最大偏差"的轨道对和"比值最大"的轨道对混在一起比较；独立积分对照证明 libcint 没有问题。`orthonorm` 现在同时输出最坏轨道对处的偏差和上界，避免再混淆。
- 第一次运行带导数上界的 T4 时没限制线程，Eigen 在 32 个并发进程里各用满 80 线程（82 s 内约 6400 CPU 秒）；已在 `p1_t4.py` 里给子进程设 `OMP_NUM_THREADS=1`。
