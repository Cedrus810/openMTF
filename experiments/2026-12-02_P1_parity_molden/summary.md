# P1 对照结果（2026-12-02 07:08:03，由 tools/parity/p1_parity.py 生成）

判据：逐值 |openMTF − 原版| ≤ 原版打印值最后一位的 1 个单位（refdata/tolerances.toml，用户 2026-12-02 确认）。
格式：['molden']；文件 4 个；CLI：`/home/kasuga/scratch/openMTF_build/apps/openmtf/openmtf`。

导数分量（grad/hessian）另有尺度判据：|差| ≤ 1e-14 × max(ρ, 同一张量最大分量)（用户 2026-12-02 确认）。
轨道值另有尺度判据：|差| ≤ 1e-14 × Σ_j|c_ij·g_j(r)|（用户 2026-12-02 确认）。

| 量 | 比较个数 | 其中靠尺度判据通过 | 不通过 |
|---|---|---|---|
| T1:atom_xyz | 48 | 0 | 0 |
| T1:electrons | 12 | 0 | 0 |
| T1:gtf_center | 305 | 0 | 0 |
| T1:gtf_exp | 305 | 0 | 0 |
| T1:gtf_type | 305 | 0 | 0 |
| T1:natoms | 4 | 0 | 0 |
| T1:nbasis | 4 | 0 | 0 |
| T1:ngtf | 4 | 0 | 0 |
| T1:norb | 4 | 0 | 0 |
| T1:orb_energy | 159 | 0 | 0 |
| T1:orb_occ | 159 | 0 | 0 |
| T1:orb_spin | 159 | 0 | 0 |
| T1:wfntype | 4 | 0 | 0 |
| T2nuc:grad | 48 | 0 | 0 |
| T2nuc:hessian | 144 | 6 | 0 |
| T2nuc:laplacian | 16 | 0 | 0 |
| T2nuc:orbital | 16 | 0 | 0 |
| T2nuc:rho | 16 | 0 | 0 |
| T2nuc:rho_alpha | 16 | 0 | 0 |
| T2nuc:rho_beta | 16 | 0 | 0 |
| T2nuc:spin | 16 | 0 | 0 |
| T2pts:grad | 228 | 0 | 0 |
| T2pts:hessian | 684 | 12 | 0 |
| T2pts:laplacian | 76 | 0 | 0 |
| T2pts:orbital | 76 | 0 | 0 |
| T2pts:rho | 76 | 0 | 0 |
| T2pts:rho_alpha | 76 | 0 | 0 |
| T2pts:rho_beta | 76 | 0 | 0 |
| T2pts:spin | 76 | 0 | 0 |

## 每个文件

| 文件 | 状态 | 比较个数 | 不通过 |
|---|---|---|---|
| CDA__COBH3_ORCA__BH3.molden | ok | 632 | 0 |
| CDA__COBH3_ORCA__CO.molden | ok | 518 | 0 |
| CDA__COBH3_ORCA__COBH3.molden | ok | 1034 | 0 |
| HNO2_FOD.molden.input | ok | 944 | 0 |
