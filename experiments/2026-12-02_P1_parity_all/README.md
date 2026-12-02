# P1 M1–M4 汇总对照：六种格式（2026-12-02）

- 命令：`python3 -I tools/parity/p1_parity.py --cli /home/kasuga/scratch/openMTF_build/apps/openmtf/openmtf --refroot /home/kasuga/scratch/openMTF_p0 --out /home/kasuga/scratch/openMTF_p1/parity_all --formats wfn wfx fch fchk molden mwfn`
- 日志：`[2026-12-02 07:09:27] END   values=199707 failed=0 load_errors=1  total 3.6s`
- 判据：`refdata/tolerances.toml`（逐值 ≤ 1 个打印单位；梯度/Hessian 分量和轨道值另有 1e-14 × 尺度判据，均经用户 2026-12-02 确认）。
- 199 个文件：187 个 T1+T2 全部通过；11 个含 ECP，只比 T1（T2 等 P2 的 EDF）；`graphene.fch` 是周期性体系，按设计 Unsupported。
- 靠尺度判据通过的值：梯度 347、Hessian 1940、轨道值 6，全部是对称性为零/节点处的抵消量（分析见 `..._wfn/README.md` 和 `..._fch/README.md`）。
- 单元测试：14 个测试用例、329 条断言全部通过（自检，不算对照证据）。
