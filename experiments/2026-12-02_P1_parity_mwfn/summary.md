# P1 对照结果（2026-12-02 07:09:05，由 tools/parity/p1_parity.py 生成）

判据：逐值 |openMTF − 原版| ≤ 原版打印值最后一位的 1 个单位（refdata/tolerances.toml，用户 2026-12-02 确认）。
格式：['mwfn']；文件 3 个；CLI：`/home/kasuga/scratch/openMTF_build/apps/openmtf/openmtf`。

导数分量（grad/hessian）另有尺度判据：|差| ≤ 1e-14 × max(ρ, 同一张量最大分量)（用户 2026-12-02 确认）。
轨道值另有尺度判据：|差| ≤ 1e-14 × Σ_j|c_ij·g_j(r)|（用户 2026-12-02 确认）。

| 量 | 比较个数 | 其中靠尺度判据通过 | 不通过 |
|---|---|---|---|
| T1:atom_xyz | 138 | 0 | 0 |
| T1:electrons | 9 | 0 | 0 |
| T1:energy | 3 | 0 | 0 |
| T1:gtf_center | 987 | 0 | 0 |
| T1:gtf_exp | 987 | 0 | 0 |
| T1:gtf_type | 987 | 0 | 0 |
| T1:natoms | 3 | 0 | 0 |
| T1:nbasis | 3 | 0 | 0 |
| T1:ngtf | 3 | 0 | 0 |
| T1:norb | 3 | 0 | 0 |
| T1:orb_energy | 525 | 0 | 0 |
| T1:orb_occ | 525 | 0 | 0 |
| T1:orb_spin | 525 | 0 | 0 |
| T1:wfntype | 3 | 0 | 0 |
| T2nuc:grad | 36 | 4 | 0 |
| T2nuc:hessian | 108 | 8 | 0 |
| T2nuc:laplacian | 12 | 0 | 0 |
| T2nuc:orbital | 12 | 0 | 0 |
| T2nuc:rho | 12 | 0 | 0 |
| T2nuc:rho_alpha | 12 | 0 | 0 |
| T2nuc:rho_beta | 12 | 0 | 0 |
| T2nuc:spin | 12 | 0 | 0 |
| T2pts:grad | 132 | 10 | 0 |
| T2pts:hessian | 396 | 24 | 0 |
| T2pts:laplacian | 44 | 0 | 0 |
| T2pts:orbital | 44 | 0 | 0 |
| T2pts:rho | 44 | 0 | 0 |
| T2pts:rho_alpha | 44 | 0 | 0 |
| T2pts:rho_beta | 44 | 0 | 0 |
| T2pts:spin | 44 | 0 | 0 |

## 每个文件

| 文件 | 状态 | 比较个数 | 不通过 |
|---|---|---|---|
| C6H5Br.mwfn | ok | 2637 | 0 |
| Ni(NH3)2(OH)2.mwfn | T2 skipped (EDF, P2) | 1338 | 0 |
| ferrocene.mwfn | T2 skipped (EDF, P2) | 1734 | 0 |
