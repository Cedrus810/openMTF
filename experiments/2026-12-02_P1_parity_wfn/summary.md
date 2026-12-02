# P1 对照结果（2026-12-02 07:04:16，由 tools/parity/p1_parity.py 生成）

判据：逐值 |openMTF − 原版| ≤ 原版打印值最后一位的 1 个单位（refdata/tolerances.toml，用户 2026-12-02 确认）。
格式：['wfn']；文件 95 个；CLI：`/home/kasuga/scratch/openMTF_build/apps/openmtf/openmtf`。

导数分量（grad/hessian）另有尺度判据：|差| ≤ 1e-14 × max(ρ, 同一张量最大分量)（用户 2026-12-02 确认）。
轨道值另有尺度判据：|差| ≤ 1e-14 × Σ_j|c_ij·g_j(r)|（用户 2026-12-02 确认）。

| 量 | 比较个数 | 其中靠尺度判据通过 | 不通过 |
|---|---|---|---|
| T1:atom_xyz | 1584 | 0 | 0 |
| T1:electrons | 285 | 0 | 0 |
| T1:energy | 95 | 0 | 0 |
| T1:gtf_center | 12246 | 0 | 0 |
| T1:gtf_exp | 12246 | 0 | 0 |
| T1:gtf_type | 12246 | 0 | 0 |
| T1:natoms | 95 | 0 | 0 |
| T1:ngtf | 95 | 0 | 0 |
| T1:norb | 95 | 0 | 0 |
| T1:orb_energy | 2024 | 0 | 0 |
| T1:orb_occ | 2024 | 0 | 0 |
| T1:orb_spin | 2024 | 0 | 0 |
| T1:wfntype | 95 | 0 | 0 |
| T2nuc:grad | 1551 | 34 | 0 |
| T2nuc:hessian | 4653 | 240 | 0 |
| T2nuc:laplacian | 517 | 0 | 0 |
| T2nuc:orbital | 517 | 0 | 0 |
| T2nuc:rho | 517 | 0 | 0 |
| T2nuc:rho_alpha | 517 | 0 | 0 |
| T2nuc:rho_beta | 517 | 0 | 0 |
| T2nuc:spin | 517 | 0 | 0 |
| T2pts:grad | 3459 | 68 | 0 |
| T2pts:hessian | 10377 | 318 | 0 |
| T2pts:laplacian | 1153 | 0 | 0 |
| T2pts:orbital | 1153 | 0 | 0 |
| T2pts:rho | 1153 | 0 | 0 |
| T2pts:rho_alpha | 1153 | 0 | 0 |
| T2pts:rho_beta | 1153 | 0 | 0 |
| T2pts:spin | 1153 | 0 | 0 |

## 每个文件

| 文件 | 状态 | 比较个数 | 不通过 |
|---|---|---|---|
| 2-pyridoxine_2-aminopyridine.wfn | ok | 2915 | 0 |
| C2H2.wfn | ok | 485 | 0 |
| C2H4_HF.wfn | ok | 1082 | 0 |
| C2H5F.wfn | ok | 701 | 0 |
| C4H8-UNO.wfn | ok | 1616 | 0 |
| C4H8.wfn | ok | 1538 | 0 |
| CH3COCl.wfn | ok | 929 | 0 |
| CH3NH2.wfn | ok | 725 | 0 |
| COBH3_CCSD.wfn | ok | 827 | 0 |
| COCl2.wfn | ok | 824 | 0 |
| ClF3.wfn | ok | 746 | 0 |
| FOX-7.wfn | ok | 1826 | 0 |
| G.wfn | ok | 2144 | 0 |
| GC.wfn | ok | 3737 | 0 |
| H2CO.wfn | ok | 488 | 0 |
| H2O_m3ub3lyp.wfn | ok | 353 | 0 |
| H2_CCSD.wfn | ok | 344 | 0 |
| HCN.wfn | ok | 335 | 0 |
| HF_HF.wfn | ok | 638 | 0 |
| LiF.wfn | ok | 344 | 0 |
| PH3.wfn | ok | 659 | 0 |
| PhenolDimer.wfn | ok | 2798 | 0 |
| Pt(NH3)2Cl2.wfn | T2 skipped (EDF, P2) | 560 | 0 |
| SiH4_C6__H.wfn | ok | 128 | 0 |
| SiH4_C6__Si.wfn | ok | 341 | 0 |
| ThioformicAcid.wfn | ok | 1952 | 0 |
| Vn__H2O-HF.wfn | ok | 1667 | 0 |
| Vn__H2O.wfn | ok | 1013 | 0 |
| Vn__HF.wfn | ok | 770 | 0 |
| acetic_acid.wfn | ok | 932 | 0 |
| acrolein.wfn | ok | 929 | 0 |
| atomwfn__Al.wfn | ok | 284 | 0 |
| atomwfn__Ar.wfn | ok | 284 | 0 |
| atomwfn__As.wfn | ok | 404 | 0 |
| atomwfn__B_.wfn | ok | 200 | 0 |
| atomwfn__Be.wfn | ok | 191 | 0 |
| atomwfn__Br.wfn | ok | 404 | 0 |
| atomwfn__C_.wfn | ok | 200 | 0 |
| atomwfn__Ca.wfn | ok | 359 | 0 |
| atomwfn__Cl.wfn | ok | 284 | 0 |
| atomwfn__Co.wfn | ok | 488 | 0 |
| atomwfn__Cr.wfn | ok | 485 | 0 |
| atomwfn__Cu.wfn | ok | 500 | 0 |
| atomwfn__F_.wfn | ok | 200 | 0 |
| atomwfn__Fe.wfn | ok | 488 | 0 |
| atomwfn__Ga.wfn | ok | 404 | 0 |
| atomwfn__Ge.wfn | ok | 404 | 0 |
| atomwfn__H_.wfn | ok | 116 | 0 |
| atomwfn__He.wfn | ok | 116 | 0 |
| atomwfn__K_.wfn | ok | 359 | 0 |
| atomwfn__Kr.wfn | ok | 404 | 0 |
| atomwfn__Li.wfn | ok | 191 | 0 |
| atomwfn__Mg.wfn | ok | 275 | 0 |
| atomwfn__Mn.wfn | ok | 488 | 0 |
| atomwfn__N_.wfn | ok | 200 | 0 |
| atomwfn__Na.wfn | ok | 275 | 0 |
| atomwfn__Ne.wfn | ok | 200 | 0 |
| atomwfn__Ni.wfn | ok | 488 | 0 |
| atomwfn__O_.wfn | ok | 200 | 0 |
| atomwfn__P_.wfn | ok | 284 | 0 |
| atomwfn__S_.wfn | ok | 284 | 0 |
| atomwfn__Sc.wfn | ok | 488 | 0 |
| atomwfn__Se.wfn | ok | 404 | 0 |
| atomwfn__Si.wfn | ok | 284 | 0 |
| atomwfn__Ti.wfn | ok | 491 | 0 |
| atomwfn__V_.wfn | ok | 500 | 0 |
| atomwfn__Zn.wfn | ok | 503 | 0 |
| benzene.wfn | ok | 1367 | 0 |
| dopamine.wfn | ok | 2351 | 0 |
| ethane.wfn | ok | 803 | 0 |
| ethene.wfn | ok | 644 | 0 |
| formamide-m3.wfn | ok | 602 | 0 |
| genpromol__CH3NH2__CH3.wfn | ok | 446 | 0 |
| genpromol__CH3NH2__CH3NH2.wfn | ok | 725 | 0 |
| genpromol__CH3NH2__NH2.wfn | ok | 368 | 0 |
| genpromol__COBH3__BH3.wfn | ok | 404 | 0 |
| genpromol__COBH3__CO.wfn | ok | 347 | 0 |
| genpromol__COBH3__COBH3.wfn | ok | 689 | 0 |
| orb_densdiff__H2CO__S1.wfn | ok | 746 | 0 |
| phenanthrene.wfn | ok | 2687 | 0 |
| phenol.wfn | ok | 1430 | 0 |
| phenol_631Gxx.wfn | ok | 1484 | 0 |
| phenol_N+1.wfn | ok | 1508 | 0 |
| phenol_N-1.wfn | ok | 1502 | 0 |
| polyyne.wfn | ok | 2177 | 0 |
| polyyne_field.wfn | ok | 2177 | 0 |
| rho_overlap__monomer1.wfn | ok | 536 | 0 |
| rho_overlap__monomer2.wfn | ok | 536 | 0 |
| solvatedelectron.wfn | ok | 827 | 0 |
| uracil.wfn | ok | 1121 | 0 |
| water_tetramer__wfn__complex.wfn | ok | 1538 | 0 |
| water_tetramer__wfn__water1.wfn | ok | 431 | 0 |
| water_tetramer__wfn__water2.wfn | ok | 431 | 0 |
| water_tetramer__wfn__water3.wfn | ok | 431 | 0 |
| water_tetramer__wfn__water4.wfn | ok | 431 | 0 |
