# P8 工程整合验收记录（2026-12-12）

状态：**P8-M0–M7 实施完成，用户 2026-12-12 验收通过（“可以 继续干”）**。本记录由施工方整理；未运行 git 提交。

## 1. 交付范围

| 里程碑 | 交付 | 状态 |
|---|---|---|
| M0 | 命令/Python/对照脚本清单，pilot 黄金基线 | 完成 |
| M1 | `Result`、canonical envelope、text/JSON/artifact renderer；5 个 pilot 命令迁移 | 完成 |
| M2 | 命令注册表、help 生成、API 一致性检查器、`openmtf.run()` | 完成 |
| M3 | 统一对照引擎、P1/P2 suite、旧入口薄包装 | 完成；`p2.integrals` 仅子集对照 |
| M4 | 剩余 30 个命令迁移，35/35 stable | 完成 |
| M5 | P3/P4/P6 特殊规则与旧包装，26 个 suite | 完成 |
| M6 | 平台无关 CI、CTest 注册、格式检查、GitHub Actions、source-only smoke | 完成 |
| M7 | canonical JSON 默认切换、legacy 兼容、文档同步、机器路径清理、验收记录 | 完成 |

## 2. JSON 契约（M7）

- `--json` 现在输出 canonical envelope（`schema_version: 1`）。
- `--json-envelope` 保留为 `--json` 的别名。
- `--json-legacy` 输出 P8-M7 之前的 JSON 形状，供旧脚本和黄金基线使用。
- `--json-legacy` 不能与 `--json` / `--json-envelope` 同时使用；冲突退出码为 2。
- canonical JSON 模式下，用法错误和运行错误在 stdout 输出 `status="error"` 的 envelope，同时保留 stderr 文本。
- `openmtf.run()` 继续返回 canonical envelope，与 CLI `--json` 一致。
- `openmtf commands --json` 仍表示命令注册表 JSON，不受命令 JSON 默认切换影响。

## 3. 验证结果

### 3.1 构建与测试

- 现有构建：**CTest 69/69 通过**。
- 新增 JSON 模式 smoke：canonical、别名、legacy、冲突和 usage error envelope 均通过。
- Python API、CI 工具、parity guards/rules/text/P6 单测全部通过。
- M6 干净构建目录此前已完成 configure/build；M7 后现有构建重新编译通过。

### 3.2 API 一致性

- 35 个命令全部 stable。
- 56 组 CLI↔Python 行为用例，**0 失败**。
- legacy 缺口 0；文档生成块与注册表一致。

### 3.3 黄金输出回归

| 批次 | 用例数 | 结果 |
|---|---:|---|
| M4 第 2 批 | 187 | 14 处已知用法错误差异，与 M4 完成时一致 |
| M4 第 3 批 | 257 | 36 处已知用法错误差异，与 M4 完成时一致 |
| M4 第 4 批 | 886 | 30 处已知用法错误差异，与 M4 完成时一致 |
| M4 第 5 批 | 895 | 5 处已知用法错误差异，与 M4 完成时一致 |

黄金用例中的旧 JSON 调用已改为 `--json-legacy`；文本、成功 JSON 和文件产物保持原行为。

### 3.4 对照引擎抽样

- `p1.t4`：98 组、98 值、0 失败、24 个只报告项，与历史一致。
- `p3.m1`：97 组、33395 值、0 失败、0 只报告，与历史一致。
- 统一引擎内已无 `/home/` 机器专属绝对路径；legacy 默认路径改由 `OPENMTF_CLI` / `OPENMTF_REFROOT` 或仓库相对路径提供。

### 3.5 格式与 CI

- changed-file 格式检查通过；3 个历史 C++ 文件登记在 `.format-baseline.json`，不做整文件机械重排。
- Ruff、clang-format、JSON/TOML/Markdown 基础检查通过。
- GitHub Actions YAML 可解析。

## 4. 兼容性说明

- 旧 `--json` 用户如需保留原形状，应改用 `--json-legacy`。
- legacy renderer 和旧 Python API 按 P8 兼容策略保留，未删除。
- 全量 Multiwfn 参考对照未在 M7 重跑；M6 普通 CI 不依赖参考数据。

## 5. 待用户决定 / 非 P8 阻塞项

- `p1_t4_report_only` 是否写入 `refdata/tolerances.toml`。
- 是否运行 `p2.integrals` 全量新旧对照（预计 >10 分钟）。
- `data/element_atmC6_free.txt`、`element_atmpol_free.txt`、`element_atmwei.txt` 未被 git 跟踪（非 P8）。

## 6. 输出位置

- API/黄金/抽样对照：`/home/kasuga/scratch/openMTF_p0/p8_review/m7/`
- M6 干净构建：`/home/kasuga/scratch/openMTF_p0/p8_review/m6_clean/`
