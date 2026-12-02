# P1 对照结果（2026-12-02 07:04:16，由 tools/parity/p1_parity.py 生成）

判据：逐值 |openMTF − 原版| ≤ 原版打印值最后一位的 1 个单位（refdata/tolerances.toml，用户 2026-12-02 确认）。
格式：['wfx']；文件 6 个；CLI：`/home/kasuga/scratch/openMTF_build/apps/openmtf/openmtf`。

导数分量（grad/hessian）另有尺度判据：|差| ≤ 1e-14 × max(ρ, 同一张量最大分量)（用户 2026-12-02 确认）。
轨道值另有尺度判据：|差| ≤ 1e-14 × Σ_j|c_ij·g_j(r)|（用户 2026-12-02 确认）。

| 量 | 比较个数 | 其中靠尺度判据通过 | 不通过 |
|---|---|---|---|
| T1:atom_xyz | 54 | 0 | 0 |
| T1:electrons | 18 | 0 | 0 |
| T1:energy | 6 | 0 | 0 |
| T1:gtf_center | 847 | 0 | 0 |
| T1:gtf_exp | 847 | 0 | 0 |
| T1:gtf_type | 847 | 0 | 0 |
| T1:natoms | 6 | 0 | 0 |
| T1:ngtf | 6 | 0 | 0 |
| T1:norb | 6 | 0 | 0 |
| T1:orb_energy | 57 | 0 | 0 |
| T1:orb_occ | 57 | 0 | 0 |
| T1:orb_spin | 57 | 0 | 0 |
| T1:wfntype | 6 | 0 | 0 |
| T2nuc:grad | 48 | 5 | 0 |
| T2nuc:hessian | 144 | 16 | 0 |
| T2nuc:laplacian | 16 | 0 | 0 |
| T2nuc:orbital | 16 | 0 | 0 |
| T2nuc:rho | 16 | 0 | 0 |
| T2nuc:rho_alpha | 16 | 0 | 0 |
| T2nuc:rho_beta | 16 | 0 | 0 |
| T2nuc:spin | 16 | 0 | 0 |
| T2pts:grad | 120 | 10 | 0 |
| T2pts:hessian | 360 | 38 | 0 |
| T2pts:laplacian | 40 | 0 | 0 |
| T2pts:orbital | 40 | 0 | 0 |
| T2pts:rho | 40 | 0 | 0 |
| T2pts:rho_alpha | 40 | 0 | 0 |
| T2pts:rho_beta | 40 | 0 | 0 |
| T2pts:spin | 40 | 0 | 0 |

## 每个文件

| 文件 | 状态 | 比较个数 | 不通过 |
|---|---|---|---|
| Cl_lanl2.wfx | T2 skipped (EDF, P2) | 68 | 0 |
| Pt_lanl2.wfx | T2 skipped (EDF, P2) | 194 | 0 |
| polar__polardens__Z+1.wfx | ok | 890 | 0 |
| polar__polardens__Z+2.wfx | ok | 890 | 0 |
| polar__polardens__Z-1.wfx | ok | 890 | 0 |
| polar__polardens__Z-2.wfx | ok | 890 | 0 |
