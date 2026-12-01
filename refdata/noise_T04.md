# T0.4 原版自身波动：nt=1 vs nt=32（由 tools/mwfn_ref/noise.py 生成）

子集 30 个文件，可比 30 个。数据：`refdata/runs/points/<文件>/nt1|nt32/`。
打印精度 = 最后一位的半个单位；相对打印精度取该量所有非零值中最大的。

| 量 | 值个数 | 不同的个数 | 超过 1 个打印单位的个数 | 最大相对差 | 最大相对打印精度 |
|---|---|---|---|---|---|
| G_xyz | 1959 | 0 | 0 | 0.00e+00 | 4.98e-10 |
| esp_total | 653 | 0 | 0 | 0.00e+00 | 4.98e-10 |
| grad | 1959 | 0 | 0 | 0.00e+00 | 4.95e-10 |
| hessian | 5877 | 0 | 0 | 0.00e+00 | 4.99e-10 |
| lap_xyz | 1959 | 0 | 0 | 0.00e+00 | 4.99e-10 |
| orbval | 653 | 0 | 0 | 0.00e+00 | 5.00e-10 |
| scalar:Average local ionization energy (ALIE) | 653 | 0 | 0 | 0.00e+00 | 4.66e-10 |
| scalar:Delta-g (under Hirshfeld partition) | 653 | 0 | 0 | 0.00e+00 | 4.92e-10 |
| scalar:Delta-g (under promolecular approximation) | 653 | 0 | 0 | 0.00e+00 | 4.84e-10 |
| scalar:Density of Alpha electrons | 653 | 0 | 0 | 0.00e+00 | 4.98e-10 |
| scalar:Density of Beta electrons | 653 | 0 | 0 | 0.00e+00 | 4.99e-10 |
| scalar:Density of all electrons | 653 | 0 | 0 | 0.00e+00 | 4.66e-10 |
| scalar:Determinant of Hessian | 653 | 0 | 0 | 0.00e+00 | 4.98e-10 |
| scalar:ESP from electrons | 653 | 0 | 0 | 0.00e+00 | 4.98e-10 |
| scalar:ESP from nuclear charges | 653 | 0 | 0 | 0.00e+00 | 5.00e-10 |
| scalar:Eigenvalues of Hessian | 653 | 0 | 0 | 0.00e+00 | 4.88e-10 |
| scalar:Eigenvalues of stress tensor | 653 | 0 | 0 | 0.00e+00 | 4.99e-10 |
| scalar:Electron localization function (ELF) | 653 | 0 | 0 | 0.00e+00 | 4.65e-10 |
| scalar:Energy density E(r) or H(r) | 653 | 0 | 0 | 0.00e+00 | 4.97e-10 |
| scalar:G(r) in X,Y,Z | 653 | 0 | 0 | 0.00e+00 | 4.98e-10 |
| scalar:Hamiltonian kinetic energy K(r) | 653 | 0 | 0 | 0.00e+00 | 4.97e-10 |
| scalar:Interaction region indicator (IRI) | 653 | 0 | 0 | 0.00e+00 | 4.99e-10 |
| scalar:Lagrangian kinetic energy G(r) | 653 | 0 | 0 | 0.00e+00 | 4.96e-10 |
| scalar:Laplacian of electron density | 653 | 0 | 0 | 0.00e+00 | 4.88e-10 |
| scalar:Local information entropy | 653 | 0 | 0 | 0.00e+00 | 4.90e-10 |
| scalar:Localized orbital locator (LOL) | 653 | 0 | 0 | 0.00e+00 | 4.98e-10 |
| scalar:Norm of gradient is | 653 | 0 | 0 | 0.00e+00 | 5.00e-10 |
| scalar:Potential energy density V(r) | 653 | 0 | 0 | 0.00e+00 | 4.99e-10 |
| scalar:Reduced density gradient (RDG) | 653 | 0 | 0 | 0.00e+00 | 5.00e-10 |
| scalar:Reduced density gradient with promolecular approximation | 653 | 0 | 0 | 0.00e+00 | 5.00e-10 |
| scalar:Sign(lambda2)*rho | 653 | 0 | 0 | 0.00e+00 | 4.66e-10 |
| scalar:Sign(lambda2)*rho with promolecular approximation | 647 | 0 | 0 | 0.00e+00 | 4.99e-10 |
| scalar:Spin density of electrons | 653 | 0 | 0 | 0.00e+00 | 4.72e-10 |
| scalar:Total | 653 | 0 | 0 | 0.00e+00 | 4.88e-10 |
| scalar:Total ESP | 653 | 0 | 0 | 0.00e+00 | 4.98e-10 |
| scalar:User-defined real space function | 653 | 0 | 0 | 0.00e+00 | 5.00e-10 |
| scalar:Wavefunction value for orbital | 653 | 0 | 0 | 0.00e+00 | 5.00e-10 |

## 超过 1 个打印单位的差异（最差一处）

- 无
