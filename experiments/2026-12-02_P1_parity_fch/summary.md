# P1 对照结果（2026-12-02 07:04:18，由 tools/parity/p1_parity.py 生成）

判据：逐值 |openMTF − 原版| ≤ 原版打印值最后一位的 1 个单位（refdata/tolerances.toml，用户 2026-12-02 确认）。
格式：['fch']；文件 85 个；CLI：`/home/kasuga/scratch/openMTF_build/apps/openmtf/openmtf`。

导数分量（grad/hessian）另有尺度判据：|差| ≤ 1e-14 × max(ρ, 同一张量最大分量)（用户 2026-12-02 确认）。
轨道值另有尺度判据：|差| ≤ 1e-14 × Σ_j|c_ij·g_j(r)|（用户 2026-12-02 确认）。

| 量 | 比较个数 | 其中靠尺度判据通过 | 不通过 |
|---|---|---|---|
| T1:atom_xyz | 1671 | 0 | 0 |
| T1:electrons | 252 | 0 | 0 |
| T1:energy | 84 | 0 | 0 |
| T1:gtf_center | 9779 | 0 | 0 |
| T1:gtf_exp | 9779 | 0 | 0 |
| T1:gtf_type | 9779 | 0 | 0 |
| T1:natoms | 84 | 0 | 0 |
| T1:nbasis | 84 | 0 | 0 |
| T1:ngtf | 84 | 0 | 0 |
| T1:norb | 84 | 0 | 0 |
| T1:orb_energy | 5940 | 0 | 0 |
| T1:orb_occ | 5940 | 0 | 0 |
| T1:orb_spin | 5940 | 0 | 0 |
| T1:wfntype | 84 | 0 | 0 |
| T2nuc:grad | 1557 | 47 | 0 |
| T2nuc:hessian | 4671 | 320 | 0 |
| T2nuc:laplacian | 519 | 0 | 0 |
| T2nuc:orbital | 519 | 1 | 0 |
| T2nuc:rho | 519 | 0 | 0 |
| T2nuc:rho_alpha | 519 | 0 | 0 |
| T2nuc:rho_beta | 519 | 0 | 0 |
| T2nuc:spin | 519 | 0 | 0 |
| T2pts:grad | 6540 | 152 | 0 |
| T2pts:hessian | 19620 | 832 | 0 |
| T2pts:laplacian | 2180 | 0 | 0 |
| T2pts:orbital | 2180 | 5 | 0 |
| T2pts:rho | 2180 | 0 | 0 |
| T2pts:rho_alpha | 2180 | 0 | 0 |
| T2pts:rho_beta | 2180 | 0 | 0 |
| T2pts:spin | 2180 | 0 | 0 |

## 每个文件

| 文件 | 状态 | 比较个数 | 不通过 |
|---|---|---|---|
| AdNDP__B11-.fch | ok | 1656 | 0 |
| AdNDP__Li5+.fch | ok | 1296 | 0 |
| AdNDP__phenanthrene.fch | ok | 3147 | 0 |
| Au_def2TZVP.fch | T2 skipped (EDF, P2) | 477 | 0 |
| CDA__CH3CH3__CH3_1.fch | ok | 636 | 0 |
| CDA__CH3CH3__CH3_1_UKS.fch | ok | 699 | 0 |
| CDA__CH3CH3__CH3_2.fch | ok | 636 | 0 |
| CDA__CH3CH3__CH3_2_UKS.fch | ok | 699 | 0 |
| CDA__CH3CH3__ethane.fch | ok | 1155 | 0 |
| CDA__CH3NH2__CH3.fch | ok | 780 | 0 |
| CDA__CH3NH2__CH3NH2.fch | ok | 1134 | 0 |
| CDA__CH3NH2__NH2.fch | ok | 636 | 0 |
| CDA__COBH3__BH3.fch | ok | 636 | 0 |
| CDA__COBH3__CO.fch | ok | 525 | 0 |
| CDA__COBH3__COBH3.fch | ok | 1044 | 0 |
| CDA__Pt(NH3)2Cl2__(NH3)2.fch | ok | 1149 | 0 |
| CDA__Pt(NH3)2Cl2__Cl2.fch | ok | 687 | 0 |
| CDA__Pt(NH3)2Cl2__Pt(NH3)2Cl2.fch | T2 skipped (EDF, P2) | 1017 | 0 |
| CDA__Pt(NH3)2Cl2__Pt.fch | T2 skipped (EDF, P2) | 207 | 0 |
| CH3CONH2.fch | ok | 1452 | 0 |
| CH3Cl_631+Gxx.fch | ok | 1044 | 0 |
| CO.fch | ok | 759 | 0 |
| ClPO2.fch | ok | 1581 | 0 |
| EDA__EDA_SBL__ethane_eclipsed.fch | ok | 1533 | 0 |
| EDA__EDA_SBL__ethane_staggered.fch | ok | 1533 | 0 |
| EI_BPI__CH3.fch | ok | 699 | 0 |
| EI_BPI__CH3F.fch | ok | 858 | 0 |
| EI_BPI__CH3NH2.fch | ok | 1044 | 0 |
| EI_BPI__F.fch | ok | 348 | 0 |
| EI_BPI__F2.fch | ok | 525 | 0 |
| EI_BPI__N2H4.fch | ok | 933 | 0 |
| EI_BPI__ethane.fch | ok | 1155 | 0 |
| ETS-NOCV__(CO)5CrCH2__(CO)5Cr.fch | T2 skipped (EDF, P2) | 1896 | 0 |
| ETS-NOCV__(CO)5CrCH2__(CO)5CrCH2.fch | T2 skipped (EDF, P2) | 2103 | 0 |
| ETS-NOCV__(CO)5CrCH2__CH2.fch | ok | 558 | 0 |
| ETS-NOCV__C2H2_trimerization_TS__1.fch | ok | 711 | 0 |
| ETS-NOCV__C2H2_trimerization_TS__2.fch | ok | 711 | 0 |
| ETS-NOCV__C2H2_trimerization_TS__3.fch | ok | 711 | 0 |
| ETS-NOCV__C2H2_trimerization_TS__TS.fch | ok | 1899 | 0 |
| ETS-NOCV__COBH3__BH3.fch | ok | 636 | 0 |
| ETS-NOCV__COBH3__CO.fch | ok | 525 | 0 |
| ETS-NOCV__COBH3__COBH3.fch | ok | 1044 | 0 |
| ETS-NOCV__ethane__CH3_1.fch | ok | 699 | 0 |
| ETS-NOCV__ethane__CH3_2.fch | ok | 699 | 0 |
| ETS-NOCV__ethane__ethane.fch | ok | 1155 | 0 |
| ETS-NOCV__ethene__CH2_1.fch | ok | 582 | 0 |
| ETS-NOCV__ethene__CH2_2.fch | ok | 582 | 0 |
| ETS-NOCV__ethene__ethene.fch | ok | 933 | 0 |
| H2.fch | ok | 351 | 0 |
| H2CO_aVTZ.fch | ok | 1461 | 0 |
| H2O.fch | ok | 561 | 0 |
| H2O2.fch | ok | 711 | 0 |
| H2O_iijj.fch | ok | 525 | 0 |
| He2.fch | ok | 363 | 0 |
| Li6.fch | ok | 1377 | 0 |
| N-phenylpyrrole.fch | ok | 3234 | 0 |
| N2.fch | ok | 591 | 0 |
| O2.fch | ok | 615 | 0 |
| SN2__P.fch | ok | 969 | 0 |
| SN2__R.fch | ok | 969 | 0 |
| SN2__TS+1.fch | ok | 969 | 0 |
| SN2__TS-1.fch | ok | 969 | 0 |
| SN2__TS.fch | ok | 969 | 0 |
| SiH4_C6__SiH4.fch | ok | 1038 | 0 |
| benzene.fch | ok | 1899 | 0 |
| biphenyl.fch | ok | 3531 | 0 |
| butadiene.fch | ok | 1635 | 0 |
| cycloheptatriene.fch | ok | 2307 | 0 |
| ethanol_triplet.fch | ok | 1674 | 0 |
| excit__4-nitroaniline.fch | ok | 3033 | 0 |
| excit__CH3Cl__CH3Cl.fch | ok | 1236 | 0 |
| excit__N-phenylpyrrole.fch | ok | 3498 | 0 |
| excit__NTO__uracil.fch | ok | 2121 | 0 |
| graphene.fch | load_error: openmtf: error: /home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples/graphene.fch: periodic (translation vectors) fch is not supported in P1 | 0 | 0 |
| orb_densdiff__H2CO__S0.fch | ok | 747 | 0 |
| orb_densdiff__butadiene__butadiene.fch | ok | 1527 | 0 |
| orb_densdiff__butadiene__butadiene_N-1.fch | ok | 1743 | 0 |
| phenanthrene.fch | ok | 3975 | 0 |
| propylene__N+1.fch | ok | 1512 | 0 |
| propylene__N-1.fch | ok | 1512 | 0 |
| sulfur_cc-pVTZ.fch | ok | 660 | 0 |
| water_tetramer__fch__1.fch | ok | 690 | 0 |
| water_tetramer__fch__2.fch | ok | 690 | 0 |
| water_tetramer__fch__3.fch | ok | 690 | 0 |
| water_tetramer__fch__4.fch | ok | 690 | 0 |
