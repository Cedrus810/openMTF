# P1 对照结果（2026-12-02 07:09:27，由 tools/parity/p1_parity.py 生成）

判据：逐值 |openMTF − 原版| ≤ 原版打印值最后一位的 1 个单位（refdata/tolerances.toml，用户 2026-12-02 确认）。
格式：['wfn', 'wfx', 'fch', 'fchk', 'molden', 'mwfn']；文件 199 个；CLI：`/home/kasuga/scratch/openMTF_build/apps/openmtf/openmtf`。

导数分量（grad/hessian）另有尺度判据：|差| ≤ 1e-14 × max(ρ, 同一张量最大分量)（用户 2026-12-02 确认）。
轨道值另有尺度判据：|差| ≤ 1e-14 × Σ_j|c_ij·g_j(r)|（用户 2026-12-02 确认）。

| 量 | 比较个数 | 其中靠尺度判据通过 | 不通过 |
|---|---|---|---|
| T1:atom_xyz | 3720 | 0 | 0 |
| T1:electrons | 594 | 0 | 0 |
| T1:energy | 194 | 0 | 0 |
| T1:gtf_center | 25926 | 0 | 0 |
| T1:gtf_exp | 25926 | 0 | 0 |
| T1:gtf_type | 25926 | 0 | 0 |
| T1:natoms | 198 | 0 | 0 |
| T1:nbasis | 97 | 0 | 0 |
| T1:ngtf | 198 | 0 | 0 |
| T1:norb | 198 | 0 | 0 |
| T1:orb_energy | 9564 | 0 | 0 |
| T1:orb_occ | 9564 | 0 | 0 |
| T1:orb_spin | 9564 | 0 | 0 |
| T1:wfntype | 198 | 0 | 0 |
| T2nuc:grad | 3435 | 97 | 0 |
| T2nuc:hessian | 10305 | 632 | 0 |
| T2nuc:laplacian | 1145 | 0 | 0 |
| T2nuc:orbital | 1145 | 1 | 0 |
| T2nuc:rho | 1145 | 0 | 0 |
| T2nuc:rho_alpha | 1145 | 0 | 0 |
| T2nuc:rho_beta | 1145 | 0 | 0 |
| T2nuc:spin | 1145 | 0 | 0 |
| T2pts:grad | 11205 | 250 | 0 |
| T2pts:hessian | 33615 | 1308 | 0 |
| T2pts:laplacian | 3735 | 0 | 0 |
| T2pts:orbital | 3735 | 5 | 0 |
| T2pts:rho | 3735 | 0 | 0 |
| T2pts:rho_alpha | 3735 | 0 | 0 |
| T2pts:rho_beta | 3735 | 0 | 0 |
| T2pts:spin | 3735 | 0 | 0 |

## 每个文件

| 文件 | 状态 | 比较个数 | 不通过 |
|---|---|---|---|
| 2-pyridoxine_2-aminopyridine.wfn | ok | 2915 | 0 |
| AdNDP__B11-.fch | ok | 1656 | 0 |
| AdNDP__Li5+.fch | ok | 1296 | 0 |
| AdNDP__NBO6__Li5+.fchk | ok | 1296 | 0 |
| AdNDP__phenanthrene.fch | ok | 3147 | 0 |
| Au_def2TZVP.fch | T2 skipped (EDF, P2) | 477 | 0 |
| C2H2.wfn | ok | 485 | 0 |
| C2H4_HF.wfn | ok | 1082 | 0 |
| C2H5F.wfn | ok | 701 | 0 |
| C4H8-UNO.wfn | ok | 1616 | 0 |
| C4H8.wfn | ok | 1538 | 0 |
| C6H5Br.mwfn | ok | 2637 | 0 |
| CDA__CH3CH3__CH3_1.fch | ok | 636 | 0 |
| CDA__CH3CH3__CH3_1_UKS.fch | ok | 699 | 0 |
| CDA__CH3CH3__CH3_2.fch | ok | 636 | 0 |
| CDA__CH3CH3__CH3_2_UKS.fch | ok | 699 | 0 |
| CDA__CH3CH3__ethane.fch | ok | 1155 | 0 |
| CDA__CH3NH2__CH3.fch | ok | 780 | 0 |
| CDA__CH3NH2__CH3NH2.fch | ok | 1134 | 0 |
| CDA__CH3NH2__NH2.fch | ok | 636 | 0 |
| CDA__COBH3_ORCA__BH3.molden | ok | 632 | 0 |
| CDA__COBH3_ORCA__CO.molden | ok | 518 | 0 |
| CDA__COBH3_ORCA__COBH3.molden | ok | 1034 | 0 |
| CDA__COBH3__BH3.fch | ok | 636 | 0 |
| CDA__COBH3__CO.fch | ok | 525 | 0 |
| CDA__COBH3__COBH3.fch | ok | 1044 | 0 |
| CDA__Pt(NH3)2Cl2__(NH3)2.fch | ok | 1149 | 0 |
| CDA__Pt(NH3)2Cl2__Cl2.fch | ok | 687 | 0 |
| CDA__Pt(NH3)2Cl2__Pt(NH3)2Cl2.fch | T2 skipped (EDF, P2) | 1017 | 0 |
| CDA__Pt(NH3)2Cl2__Pt.fch | T2 skipped (EDF, P2) | 207 | 0 |
| CH3COCl.wfn | ok | 929 | 0 |
| CH3CONH2.fch | ok | 1452 | 0 |
| CH3Cl.fchk | ok | 942 | 0 |
| CH3Cl_631+Gxx.fch | ok | 1044 | 0 |
| CH3NH2.wfn | ok | 725 | 0 |
| CO.fch | ok | 759 | 0 |
| COBH3_CCSD.wfn | ok | 827 | 0 |
| COCl2.wfn | ok | 824 | 0 |
| ClF3.wfn | ok | 746 | 0 |
| ClPO2.fch | ok | 1581 | 0 |
| Cl_lanl2.wfx | T2 skipped (EDF, P2) | 68 | 0 |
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
| FOX-7.wfn | ok | 1826 | 0 |
| G.wfn | ok | 2144 | 0 |
| GC.wfn | ok | 3737 | 0 |
| H2.fch | ok | 351 | 0 |
| H2CO.wfn | ok | 488 | 0 |
| H2CO_aVTZ.fch | ok | 1461 | 0 |
| H2O.fch | ok | 561 | 0 |
| H2O2.fch | ok | 711 | 0 |
| H2O_iijj.fch | ok | 525 | 0 |
| H2O_m3ub3lyp.wfn | ok | 353 | 0 |
| H2_CCSD.wfn | ok | 344 | 0 |
| HCN.wfn | ok | 335 | 0 |
| HF_HF.wfn | ok | 638 | 0 |
| HNO2_FOD.molden.input | ok | 944 | 0 |
| He2.fch | ok | 363 | 0 |
| Li6.fch | ok | 1377 | 0 |
| LiF.wfn | ok | 344 | 0 |
| N-phenylpyrrole.fch | ok | 3234 | 0 |
| N2.fch | ok | 591 | 0 |
| Ni(NH3)2(OH)2.mwfn | T2 skipped (EDF, P2) | 1338 | 0 |
| O2.fch | ok | 615 | 0 |
| PH3.wfn | ok | 659 | 0 |
| PhenolDimer.wfn | ok | 2798 | 0 |
| Pt(NH3)2Cl2.wfn | T2 skipped (EDF, P2) | 560 | 0 |
| Pt_lanl2.wfx | T2 skipped (EDF, P2) | 194 | 0 |
| Re2Cl82-.fchk | T2 skipped (EDF, P2) | 2325 | 0 |
| SN2__P.fch | ok | 969 | 0 |
| SN2__R.fch | ok | 969 | 0 |
| SN2__TS+1.fch | ok | 969 | 0 |
| SN2__TS-1.fch | ok | 969 | 0 |
| SN2__TS.fch | ok | 969 | 0 |
| SiH4_C6__H.wfn | ok | 128 | 0 |
| SiH4_C6__Si.wfn | ok | 341 | 0 |
| SiH4_C6__SiH4.fch | ok | 1038 | 0 |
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
| benzene.fch | ok | 1899 | 0 |
| benzene.wfn | ok | 1367 | 0 |
| biphenyl.fch | ok | 3531 | 0 |
| butadiene.fch | ok | 1635 | 0 |
| cycloheptatriene.fch | ok | 2307 | 0 |
| dopamine.wfn | ok | 2351 | 0 |
| ethane.wfn | ok | 803 | 0 |
| ethanol_triplet.fch | ok | 1674 | 0 |
| ethene.wfn | ok | 644 | 0 |
| excit__4-nitroaniline.fch | ok | 3033 | 0 |
| excit__CH3Cl__CH3Cl.fch | ok | 1236 | 0 |
| excit__D-pi-A.fchk | ok | 4419 | 0 |
| excit__N-phenylpyrrole.fch | ok | 3498 | 0 |
| excit__NH2_C8_NO2__NH2_C8_NO2.fchk | ok | 3531 | 0 |
| excit__NTO__uracil.fch | ok | 2121 | 0 |
| ferrocene.mwfn | T2 skipped (EDF, P2) | 1734 | 0 |
| formamide-m3.wfn | ok | 602 | 0 |
| genpromol__CH3NH2__CH3.wfn | ok | 446 | 0 |
| genpromol__CH3NH2__CH3NH2.wfn | ok | 725 | 0 |
| genpromol__CH3NH2__NH2.wfn | ok | 368 | 0 |
| genpromol__COBH3__BH3.wfn | ok | 404 | 0 |
| genpromol__COBH3__CO.wfn | ok | 347 | 0 |
| genpromol__COBH3__COBH3.wfn | ok | 689 | 0 |
| graphene.fch | load_error: openmtf: error: /home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples/graphene.fch: periodic (translation vectors) fch is not supported in P1 | 0 | 0 |
| orb_densdiff__H2CO__S0.fch | ok | 747 | 0 |
| orb_densdiff__H2CO__S1.wfn | ok | 746 | 0 |
| orb_densdiff__butadiene__butadiene.fch | ok | 1527 | 0 |
| orb_densdiff__butadiene__butadiene_N-1.fch | ok | 1743 | 0 |
| oxirane.fchk | ok | 1155 | 0 |
| phenanthrene.fch | ok | 3975 | 0 |
| phenanthrene.wfn | ok | 2687 | 0 |
| phenol.wfn | ok | 1430 | 0 |
| phenol_631Gxx.wfn | ok | 1484 | 0 |
| phenol_N+1.wfn | ok | 1508 | 0 |
| phenol_N-1.wfn | ok | 1502 | 0 |
| polar__polardens__Z+1.wfx | ok | 890 | 0 |
| polar__polardens__Z+2.wfx | ok | 890 | 0 |
| polar__polardens__Z-1.wfx | ok | 890 | 0 |
| polar__polardens__Z-2.wfx | ok | 890 | 0 |
| polyyne.wfn | ok | 2177 | 0 |
| polyyne_field.wfn | ok | 2177 | 0 |
| propylene__N+1.fch | ok | 1512 | 0 |
| propylene__N-1.fch | ok | 1512 | 0 |
| rho_overlap__monomer1.wfn | ok | 536 | 0 |
| rho_overlap__monomer2.wfn | ok | 536 | 0 |
| solvatedelectron.wfn | ok | 827 | 0 |
| sulfur_cc-pVTZ.fch | ok | 660 | 0 |
| uracil.wfn | ok | 1121 | 0 |
| water_tetramer__fch__1.fch | ok | 690 | 0 |
| water_tetramer__fch__2.fch | ok | 690 | 0 |
| water_tetramer__fch__3.fch | ok | 690 | 0 |
| water_tetramer__fch__4.fch | ok | 690 | 0 |
| water_tetramer__wfn__complex.wfn | ok | 1538 | 0 |
| water_tetramer__wfn__water1.wfn | ok | 431 | 0 |
| water_tetramer__wfn__water2.wfn | ok | 431 | 0 |
| water_tetramer__wfn__water3.wfn | ok | 431 | 0 |
| water_tetramer__wfn__water4.wfn | ok | 431 | 0 |
