# P1 M3 对照：fch（2026-12-02）

- 命令：`python3 -I tools/parity/p1_parity.py --cli /home/kasuga/scratch/openMTF_build/apps/openmtf/openmtf --refroot /home/kasuga/scratch/openMTF_p0 --out /home/kasuga/scratch/openMTF_p1/parity_fch --formats fch`
- 日志：`[2026-12-02 06:57:05] END   values=98166 failed=6 load_errors=1  total 1.6s`
- fchk（同一读入器）：`experiments/2026-12-02_P1_parity_fchk/`，`values=13668 failed=0 load_errors=0`。

## 结果

- 85 个 fch：84 个能读；`graphene.fch` 是周期性体系（含 translation vectors），P1 不做 PBC，按设计报 Unsupported。
- T1 全部通过（含基函数数、GTF 中心/类型/指数、轨道能量/占据/自旋、原子坐标、wfntype）。
- T2：只有 6 个轨道值不通过，全部是轨道节点附近的抵消量。以 S = Σ_j |c_ij g_j(r)|（该点各 GTF 贡献绝对值之和，openMTF 计算）衡量：

| 文件 | 位置 | 值 | S | \|差\|/S |
|---|---|---|---|---|
| ClPO2.fch | orb24 核 1 | 2.76e-19 | 4.46e-02 | 2.4e-21 |
| ClPO2.fch | orb24 pt7 | -2.89e-19 | 1.51e-02 | 3.4e-24 |
| biphenyl.fch | orb41 pt37 | -3.28e-31 | 4.08e-16 | 3.0e-20 |
| biphenyl.fch | orb42 pt35 | 1.98e-16 | 3.39e-02 | 8.0e-19 |
| water_tetramer/fch/2.fch | orb5 pt4 | -5.12e-10 | 4.13e-01 | 2.2e-18 |
| water_tetramer/fch/3.fch | orb5 pt4 | 5.12e-10 | 4.13e-01 | 2.2e-18 |

  全部远低于双精度机器精度 2.2e-16，属于"由大项相减得到的接近零的量"；按已确认的规则报告给用户，不自行放宽。

## 过程中修正的问题（都在抽数/对照工具里，不在 openMTF 库里）

- Fortran E 格式在指数为 3 位时省略字母 E（`0.1231098109-103` = 0.1231098109E-103），原规则把它拆成两个数。已修正 `mwfnref.py` 的数字正则和 `rules.toml` 的 scalar 规则，本地和项目内的参考数据都已重新抽数（不重跑原版），atoms/points 打包文件已重新生成并写回。
- 原版读 fch 时把 wfntype 0 打印成 "restricted single-determinant"（wfn 是 "restricted closed-shell …"），对照改为比类型编号。
- `noise.py` 以前会覆盖 `refdata/tolerances.toml`，已改为只写 `refdata/tolerances_proposal_T04.toml`。

## 加轨道值尺度判据后（用户 2026-12-02 选择"轨道值加尺度判据"）

- 写进 `refdata/tolerances.toml` 的 `[orbital_values]`。
- 重跑日志（四种格式，同一时间点）：
  - wfn `[2026-12-02 07:04:16] END   values=75214 failed=0 load_errors=0`
  - wfx `[2026-12-02 07:04:16] END   values=3822 failed=0 load_errors=0`
  - fch `[2026-12-02 07:04:18] END   values=98166 failed=0 load_errors=1`（graphene.fch，PBC，按设计不支持）
  - fchk `[2026-12-02 07:04:18] END   values=13668 failed=0 load_errors=0`
