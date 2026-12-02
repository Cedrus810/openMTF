# P1 M1 对照：wfn 读入 + 密度求值（2026-12-02）

- 命令（本地盘运行）：
  `python3 -I tools/parity/p1_parity.py --cli /home/kasuga/scratch/openMTF_build/apps/openmtf/openmtf --refroot /home/kasuga/scratch/openMTF_p0 --out /home/kasuga/scratch/openMTF_p1/parity_wfn --formats wfn`
- 日志：`[2026-12-02 06:25:50] END   values=75214 failed=660 load_errors=0  total 1.0s`
- 判据：逐值 ≤ 原版打印值最后一位的 1 个单位（`refdata/tolerances.toml`，用户 2026-12-02 确认）。
- 范围：95 个 wfn；其中 `Pt(NH3)2Cl2.wfn` 含 ECP，T2（点值）跳过，EDF 放到 P2。

## 结果

- T1（加载信息：原子坐标、GTF 中心/类型/指数、轨道能量/占据/自旋、电子数、总能量、wfntype、计数）：全部通过。
- T2（核位置 + 偏移点/键中点/远场点）：ρ、α/β 密度、自旋密度、拉普拉斯量、轨道值全部通过。
- 不通过 660 个，全部是梯度或 Hessian 的分量，而且全部是"接近零"的值：
  - 以该点的尺度 s = max(ρ, 同一梯度/Hessian 的最大分量) 衡量，|openMTF − 原版| / s 的最大值是 1.06e-16（`water_tetramer__wfn__complex.wfn` pt21 Hessian），分布：≤1e-20 有 382 个，≤1e-19 有 112 个，≤1e-18 有 105 个，≤1e-17 有 52 个，≤1e-16 有 7 个，≤1e-15 有 2 个。
  - 双精度机器精度 ε = 2.2e-16。这些分量是对称性为零或由大项相减得到的值，原版和 openMTF 的这几位都是舍入噪声。
  - 按已确认的规则，这属于"由大项相减得到的接近零的量"，报告给用户，不自行放宽。

## 过程中修正的问题

- 抽数规则：负占据打印成 `Occ:-0.000000`（冒号后没有空格），原规则漏掉了这些行，导致 2 个文件的轨道数对不上。已修正规则并重新抽数（不重跑原版），NFS 上的 `refdata/runs/inv/` 也已更新。

## 加尺度判据后（用户 2026-12-02 选择"导数分量加尺度判据"）

- 判据补充写进 `refdata/tolerances.toml` 的 `[derivative_components]`：梯度/Hessian 分量先按 1 个打印单位判，不过的再按 |差| ≤ 1e-14 × max(ρ, 同一张量最大分量) 判。
- 重跑日志：`[2026-12-02 06:50:28] END   values=75214 failed=0 load_errors=0  total 1.1s`
- 靠尺度判据通过的正好是之前那 660 个（核位置：梯度 34、Hessian 240；其他点：梯度 68、Hessian 318），其余量不受影响。
- **M1 对照全部通过。**
