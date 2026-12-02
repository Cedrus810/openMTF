# P1 对照结果（2026-12-02 07:04:18，由 tools/parity/p1_parity.py 生成）

判据：逐值 |openMTF − 原版| ≤ 原版打印值最后一位的 1 个单位（refdata/tolerances.toml，用户 2026-12-02 确认）。
格式：['fchk']；文件 6 个；CLI：`/home/kasuga/scratch/openMTF_build/apps/openmtf/openmtf`。

导数分量（grad/hessian）另有尺度判据：|差| ≤ 1e-14 × max(ρ, 同一张量最大分量)（用户 2026-12-02 确认）。
轨道值另有尺度判据：|差| ≤ 1e-14 × Σ_j|c_ij·g_j(r)|（用户 2026-12-02 确认）。

| 量 | 比较个数 | 其中靠尺度判据通过 | 不通过 |
|---|---|---|---|
| T1:atom_xyz | 225 | 0 | 0 |
| T1:electrons | 18 | 0 | 0 |
| T1:energy | 6 | 0 | 0 |
| T1:gtf_center | 1762 | 0 | 0 |
| T1:gtf_exp | 1762 | 0 | 0 |
| T1:gtf_type | 1762 | 0 | 0 |
| T1:natoms | 6 | 0 | 0 |
| T1:nbasis | 6 | 0 | 0 |
| T1:ngtf | 6 | 0 | 0 |
| T1:norb | 6 | 0 | 0 |
| T1:orb_energy | 859 | 0 | 0 |
| T1:orb_occ | 859 | 0 | 0 |
| T1:orb_spin | 859 | 0 | 0 |
| T1:wfntype | 6 | 0 | 0 |
| T2nuc:grad | 195 | 7 | 0 |
| T2nuc:hessian | 585 | 42 | 0 |
| T2nuc:laplacian | 65 | 0 | 0 |
| T2nuc:orbital | 65 | 0 | 0 |
| T2nuc:rho | 65 | 0 | 0 |
| T2nuc:rho_alpha | 65 | 0 | 0 |
| T2nuc:rho_beta | 65 | 0 | 0 |
| T2nuc:spin | 65 | 0 | 0 |
| T2pts:grad | 726 | 10 | 0 |
| T2pts:hessian | 2178 | 84 | 0 |
| T2pts:laplacian | 242 | 0 | 0 |
| T2pts:orbital | 242 | 0 | 0 |
| T2pts:rho | 242 | 0 | 0 |
| T2pts:rho_alpha | 242 | 0 | 0 |
| T2pts:rho_beta | 242 | 0 | 0 |
| T2pts:spin | 242 | 0 | 0 |

## 每个文件

| 文件 | 状态 | 比较个数 | 不通过 |
|---|---|---|---|
| AdNDP__NBO6__Li5+.fchk | ok | 1296 | 0 |
| CH3Cl.fchk | ok | 942 | 0 |
| Re2Cl82-.fchk | T2 skipped (EDF, P2) | 2325 | 0 |
| excit__D-pi-A.fchk | ok | 4419 | 0 |
| excit__NH2_C8_NO2__NH2_C8_NO2.fchk | ok | 3531 | 0 |
| oxirane.fchk | ok | 1155 | 0 |
