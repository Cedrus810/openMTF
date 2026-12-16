# P8 工程整合施工计划（v0.1，2026-12-09）

上位文档见 [整体路线图](../PLAN_overall.md)。本期不新增化学分析算法，只整理已经实现的 P0–P6 能力，为 P7 及后续开发建立稳定底座。

> 状态：**P8-M0–M7 实施完成，用户 2026-12-12 验收通过（35/35 个命令全部 stable；M3 的 p2.integrals 只对照了子集）**。最新状态见末尾"状态快照（2026-12-12，M7 完成）"。
>
> 用户 2026-12-09 要求先处理四件事：计算与打印分离、CLI 选项一致性强校验、统一对照引擎、CI。

## 1. 目标与边界

### 1.1 目标

1. **计算与打印分离**：核心只返回结构化结果、报告文本和文件产物；CLI 负责 stdout/stderr 和落盘，Python 直接消费同一份核心结果。
2. **统一 CLI 选项表**：建立单一事实源，自动检查 CLI、Python 绑定和文档三者的命令、选项、类型、默认值、单位和序号约定。
3. **统一对照引擎**：收敛 P1–P6 的对照脚本，统一用例、判据、报告、覆盖统计和退出码。
4. **CI**：干净环境自动完成构建、ctest、Python 测试、格式检查、API 一致性检查、对照引擎单测和小型端到端测试。

### 1.2 非目标

- 不改变任何数值算法、默认参数、打印格式或已确认的对照判据。
- 不编译、不修改 Fortran；原版参考仍使用官网预编译版。
- 不在本期实现 P5、P7 或 P3/P6 已登记的功能缺口。
- 不做全库机械格式化，不借本期重排无关代码。
- 不迁移、不删除 `experiments/` 下的历史原始输出；旧入口保留为兼容包装。

## 2. 现状盘点

| 领域 | 现状 | 主要问题 |
|---|---|---|
| CLI | `apps/openmtf/main.cpp` 约 3800 行，命令解析、计算、文本/JSON 打印、文件写入混在一起 | 新增命令容易漏文档、漏 JSON、漏 Python；错误输出格式不统一 |
| JSON | P4 使用全局 `CliOutput`，P1–P3/P6 各自手写 JSON 字符串 | 字段结构不一致；部分输出含非标准 `NaN`；没有 schema |
| 核心结果 | `ChargeResult`、`OrbCompResult`、`Topology` 等已有 typed result，但许多结果同时携带 `report`；`otherfunc.hpp` 基本只返回文本 | 计算与展示耦合；Python 只能拿文本或另写一套转换 |
| 文件产物 | 核心常通过 `std::map<std::string,std::string>* files` 返回文本，CLI 再写文件；也有核心直接写文件的路径 | 产物生命周期、错误处理和 CLI/Python 一致性不统一 |
| Python | `python/bindings.cpp` 直接绑定核心；`python/openmtf/__init__.py` 手工维护导出 | 绑定、CLI、文档可能漂移；部分能力只有 CLI |
| 对照脚本 | `tools/parity/` 与 `experiments/2026-12-*_P*R_*/run_cpp.py`、`cmp*.py` 多套并存 | token 解析、判据、报告和覆盖统计重复；跨目录 import；硬编码 `/home/...` |
| 容差 | `refdata/tolerances.toml` 是权威来源 | 仍有脚本把常量写在 Python 中，例如核附近 CP 的 `1e-5` |
| 测试 | Catch2 测试由 `catch_discover_tests` 注册；Python 测试和 parity guard 测试需手工运行 | CI 无法一次覆盖；干净环境缺少小型测试夹具 |
| 格式/CI | 无 `.clang-format`、`pyproject.toml`、CI 配置；项目目录无 `.git` | 无法稳定做 changed-file 检查和自动回归 |

关键文件：

- `apps/openmtf/main.cpp`
- `cpp/include/openmtf/*.hpp`、`cpp/src/*.cpp`
- `python/bindings.cpp`、`python/openmtf/__init__.py`
- `tools/parity/*.py`
- `experiments/2026-12-05_P6R_M1/run_cpp.py`
- `experiments/2026-12-04_P4R_M4/cmp2.py`
- `tests/CMakeLists.txt`、`tests/test_python_api.py`、`tests/test_parity_guards.py`
- `refdata/tolerances.toml`

## 3. 总体架构

目标数据流：

```text
CLI 参数 / Python 调用
        |
        v
CommandSpec + 参数校验 + 单位/序号转换
        |
        v
核心 execute：typed result + report + artifacts + diagnostics
        |
        +----> text renderer ----> CLI stdout / Python as_text
        +----> JSON renderer ----> CLI --json / Python dict
        +----> artifact writer --> CLI 落盘 / Python 显式写文件
```

原则：

- **核心不直接写 stdout/stderr，不自行决定文件落盘位置。**
- 文本、JSON、文件内容都是 `Result` 的渲染结果。
- 数值计算只做一次；CLI 和 Python 不通过 subprocess 互相调用。
- 旧 API 和旧输出在迁移期保持不变，新框架通过 adapter 包住旧实现。

## 4. 工作项 A：计算与打印分离

### 4.1 通用结果模型

新增内部公共类型，建议放在 `cpp/include/openmtf/result.hpp` 与 `cpp/src/result.cpp`：

```cpp
enum class DiagnosticSeverity { info, warning, error };

struct Diagnostic {
  DiagnosticSeverity severity;
  std::string code;
  std::string message;
};

struct Artifact {
  std::string name;       // 逻辑名，例如 CPprop.txt
  std::string media_type; // text/plain、application/x-cube 等
  std::string content;    // P8 只处理文本产物
};

struct ResultMeta {
  std::string command;
  std::string input_path;
  std::string input_sha256;
  std::map<std::string, std::string> parameters;
  std::map<std::string, std::string> units;
};

template <class T>
struct Result {
  ResultMeta meta;
  T value;
  std::string report;
  std::vector<Artifact> artifacts;
  std::vector<Diagnostic> diagnostics;
};
```

说明：

- 已有 `ChargeResult`、`PointReport`、`GridStats`、`Topology` 等可以直接作为 `T`。
- 没有 typed payload 的命令使用 `std::monostate`，先统一 `report + artifacts + diagnostics`。
- `Artifact` 的二进制内容留到确实需要时扩展，不在 P8 提前设计。
- `report` 是展示产物，不参与数值判断；对照引擎优先比较 typed payload，其次才是文本和文件。

### 4.2 统一 JSON envelope

新增 canonical JSON schema v1：

```json
{
  "schema_version": 1,
  "command": "charge",
  "status": "ok",
  "input": {"path": "benzene.fch", "sha256": "..."},
  "parameters": {"method": 5, "nthreads": 1},
  "units": {"coordinates": "bohr", "charge": "elementary_charge"},
  "result": {"population": [], "charge": []},
  "report": "...",
  "artifacts": [{"name": "benzene.chg", "media_type": "text/plain", "sha256": "..."}],
  "diagnostics": []
}
```

约定：

- 数值字段保留双精度可往返精度。
- canonical JSON 只输出标准 JSON：非有限值写 `null`，同时在 `diagnostics` 中记录 `nonfinite_value`。
- 大文件不默认内嵌到 JSON；只记录名称、媒体类型、哈希和实际写入路径。
- `status` 取值：`ok`、`ok_with_warnings`、`error`。
- 每个命令的 `result` 字段由该命令的 serializer 定义，但外层 envelope 完全一致。

### 4.3 渲染与写入层

新增 `cpp/src/render/`：

- `render_text.cpp`：从 `Result` 生成与原版一致文本。
- `render_json.cpp`：生成 canonical JSON。
- `render_legacy_json.cpp`：迁移期把新结果投影成旧 `--json` 形状。
- `artifact_writer.cpp`：只负责写文件、生成哈希、处理重名和错误。

CLI 职责：

1. 解析参数；
2. 调用核心；
3. 选择 renderer；
4. 写 stdout/stderr；
5. 调 artifact writer。

Python 职责：

1. 直接调用核心；
2. 返回 typed dict/NumPy 对象；
3. 提供 `as_text=True` 或 `write_artifacts=True` 时才渲染/落盘。

### 4.4 兼容策略

- 现有 `--json` 在迁移期继续输出旧形状，由 legacy renderer 保证。
- 新增 `--json-envelope` 输出 canonical JSON；全部命令迁移完成后，再切换 `--json` 的默认形状，并保留一个版本的 `--json-legacy`。
- 现有 Python 方法返回值保持不变；新增通用 `openmtf.run(command, path, **params)` 返回 canonical dict。
- 旧 C++ API 不删除；新命令和迁移命令提供 `run_<command>()` structured API。
- 任何文本或文件字节变化都视为回归，必须在本期修到与迁移前基线一致。

### 4.5 迁移顺序

1. **低风险 pilot**：`info`、`orthonorm`、`point`、`func`、`integrate`。
2. **typed result 已较完整**：`charge`、`orbcomp`、`bondorder`、`chgint`。
3. **P4 命令**：`gridproc`、`weak`、`igm`、`topo`、`basin`、`surface`。
4. **会话型命令**：`geom`、`modwfn`、`adndp`、`cda`、`cdft`、`etsnocv`、`other`。
5. **导出与工具**：`export`、`scfmon`、`aom`、`intgrid`、`line`、`plane`、`grid`、`aigm`、`anci`、`vdwpot`、`fuzzy`、`nbo`。

每批迁移都必须同时交付：核心 structured API、text renderer、JSON serializer、CLI 接线、Python 接线或明确标记、黄金输出测试。

## 5. 工作项 B：统一 CLI 选项表与一致性检查

### 5.1 单一事实源

新增命令注册表，建议放在 `apps/openmtf/command_spec.hpp/.cpp`，或核心的 `cpp/include/openmtf/command_spec.hpp`（若 Python 也需要读取）：

```cpp
enum class OptionKind { flag, integer, real, string, enumeration, list };

struct OptionSpec {
  std::string name;          // --method
  std::string short_name;    // 可空
  OptionKind kind;
  bool required;
  std::string default_value;
  std::vector<std::string> choices;
  std::string unit;          // bohr/angstrom/elementary_charge/...
  std::string python_name;   // method/nthreads/...
  std::string doc_id;
};

struct CommandSpec {
  std::string name;
  std::string summary;
  std::vector<std::string> positionals;
  std::vector<OptionSpec> options;
  std::string python_api;
  std::string doc_anchor;
};
```

注册表必须覆盖：

- 命令名和别名；
- 位置参数；
- 长选项、短选项；
- 类型、arity、是否必填、默认值、枚举；
- 单位与序号约定；
- Python 参数名；
- 文档锚点；
- 状态：stable / legacy / CLI-only / planned。

### 5.2 CLI 解析迁移

- 新框架使用注册表生成 help、校验未知选项、统一 missing value 和类型错误。
- 已迁移命令必须走注册表解析；未迁移命令先登记为 `legacy`，由检查器报告覆盖缺口。
- 通用选项 `--nthreads`、`--json`、`--json-envelope`、`--unit` 只在注册表声明的作用域内允许出现。
- 错误格式统一为：
  - stderr：`openmtf: error: <message>`；
  - canonical JSON 模式下 stdout 输出 `status="error"` 的 envelope；
  - 退出码保持现有约定：0 成功、1 运行/对照失败、2 用法错误。

### 5.3 一致性检查器

新增 `tools/api/check_consistency.py`，支持：

```sh
python3 tools/api/check_consistency.py --cli build/apps/openmtf/openmtf \
  --pythonpath build/python --docs doc --check
python3 tools/api/check_consistency.py --write-generated
```

检查维度：

1. **注册表 ↔ CLI help**：每个命令的选项、默认值、枚举和位置参数一致。
2. **注册表 ↔ Python**：用 `inspect.signature` 和绑定元数据检查参数名、默认值、关键字参数和单位说明。
3. **注册表 ↔ 文档**：检查 `doc/cli*.md`、`doc/python*.md` 的命令表和选项表。
4. **CLI ↔ Python 行为**：小型用例调用同一命令，比较 typed result、文本和文件产物。
5. **遗留缺口**：输出 `cli_only`、`python_only`、`undocumented`、`default_mismatch`、`unit_mismatch` 清单。

文档生成策略：

- 手工说明保留；
- 命令签名、选项表和 Python 参数表由生成器写入标记块；
- CI 运行 `--check`，禁止手改生成块。

### 5.4 通用 Python 入口

新增：

```python
result = openmtf.run("charge", "benzene.fch", method=5, nthreads=1)
text = openmtf.render_text(result)
openmtf.write_artifacts(result, "out/")
```

现有 `w.charges(...)`、`w.point_report(...)` 等方法继续可用，内部逐步改为调用同一 structured API，避免 CLI/Python 各写一套。

## 6. 工作项 C：统一对照引擎

### 6.1 目标结构

新增 Python 包 `tools/parity/openmtf_parity/`：

```text
openmtf_parity/
  __main__.py
  cli.py
  cases.py
  runner.py
  compare/
    text.py
    json.py
    cube.py
    files.py
  rules/
    __init__.py
    p1.py
    p2.py
    p3.py
    p4.py
    p6.py
  report.py
  coverage.py
  legacy.py
```

职责：

- `cases.py`：用例清单和旧目录布局适配。
- `runner.py`：启动 openMTF、管理工作目录、收集 stdout/stderr/artifacts。
- `compare/`：通用比较器。
- `rules/`：只实现 tolerances.toml 中没有通用表达式的特殊规则。
- `report.py`：统一 JSONL、Markdown 和汇总。
- `coverage.py`：按阶段、命令、格式、周期/非周期、自旋汇总覆盖。
- `legacy.py`：让旧 `run_cpp.py` 入口变成薄包装。

### 6.2 用例清单

canonical 用例格式使用 TOML，建议 `refdata/parity/<suite>/case.toml`：

```toml
schema_version = 1
id = "p4_m4_acet_rho"
phase = "P4"
milestone = "M4"
command = ["topo", "$INPUT", "--func", "1", "--nthreads", "1"]
inputs = { main = "$EXAMPLES/acetic_acid.wfn" }
reference_dir = "cases/p4_m4_acet_rho"
compare = [
  { kind = "screen", rule = "text_skeleton_one_unit" },
  { kind = "file", name = "CPs.txt", rule = "text_skeleton_one_unit" },
  { kind = "file", name = "CPprop.txt", rule = "p4_point_report" }
]
report_only = ["p4_cp_near_nucleus"]
tags = ["nonperiodic", "closed_shell", "wfn"]
status = "reference"
```

要求：

- 所有路径相对于 `--refroot` 或显式环境变量，不出现 `/home/...`。
- `$INPUT`、`$EXAMPLES`、`$CASE` 等占位符由 runner 展开。
- 旧用例目录不移动；`legacy.py` 从 `main.txt`、`cmd.txt`、`cpp_args.txt`、`ref.out` 生成等价 case 描述。
- 状态至少分为：`reference`、`reference_bugfix`、`no_reference`、`suspended`、`mapped`、`deferred`、`visualization_only`。

### 6.3 判据注册

- `refdata/tolerances.toml` 继续是唯一权威来源。
- 每个比较器通过 rule id 读取判据，例如 `one_printed_unit`、`p4_cp_near_nucleus`、`p6_matrix_rounding`。
- 禁止在规则实现中硬编码 tolerances.toml 已有的常数。
- 特殊规则实现必须写清：适用文件、适用列/块、前置条件、失败条件、只报告条件、参考依据。
- 新增规则时先在 `tests/test_parity_rules.py` 加入最小正例、反例、边界例。

首批迁移规则：

- 通用 token 比较、Fortran 数字格式、cube 数据段；
- P2 point report、梯度/Hessian/轨道尺度判据；
- P3 LOBA 临界、AEMBIS 符号、矩阵舍入；
- P4 核附近 CP、路径周期容差、盆对称代表点、模糊空间相消；
- P6 矩阵舍入、双正交轨道、LMO 非唯一、NOCV 符号、病态拟合、随机/统计类规则。

### 6.4 统一报告与退出码

每次运行输出：

```text
out/
  summary.json
  summary.md
  cases.jsonl
  failures.jsonl
  reports.jsonl
  coverage.json
  logs/<case-id>.stdout.txt
  logs/<case-id>.stderr.txt
```

计数口径固定为：

- `cases_total`
- `cases_passed`
- `cases_failed`
- `cases_skipped`
- `values_compared`
- `values_failed`
- `values_reported`
- `artifacts_compared`
- `missing_reference`

退出码：

- `0`：全部通过或按状态跳过；
- `1`：存在对照失败；
- `2`：参数、环境或用例清单错误；
- `3`：没有可运行用例（CI 中视为配置错误）。

大数据量用例默认只写失败/只报告样本；`--detail all` 才写逐值记录，可流式写入 gzip。

### 6.5 覆盖统计

`coverage.json` 按以下维度汇总：

- phase / milestone；
- command / action；
- 输入格式；
- periodic / nonperiodic；
- closed_shell / open_shell；
- reference / bugfix / no_reference / suspended；
- pass / fail / reported / skipped。

同时输出“预期矩阵 vs 实际矩阵”的缺口清单，避免只统计成功用例而看不到未覆盖分支。

### 6.6 迁移与验收

1. 先移植通用比较器和 P1/P2 脚本。
2. 再迁移 P3、P4、P6 的特殊规则。
3. 每个旧脚本改为调用统一引擎，保持原命令行参数可用。
4. 用同一批 archived cases 重跑，要求新旧引擎的 `cases_failed`、`values_failed`、`values_reported` 完全一致。
5. 最后删除重复实现时只删除已被新引擎覆盖的代码；历史脚本保留薄包装。

## 7. 工作项 D：CI 与自动检查

### 7.1 CI 形态

采用“平台无关脚本 + 首个平台适配器”：

- 核心入口：`tools/ci/run_checks.py` 或 `tools/ci/run_all.sh`。
- 首个适配器建议为 `.github/workflows/ci.yml`；若最终部署平台不同，只替换适配器。
- CI 不编译 Fortran，不依赖原版 Multiwfn 二进制。
- 全量 Multiwfn 对照单独运行，不阻塞普通 PR。

### 7.2 检查项目

| 检查 | 命令/实现 | 是否阻塞 CI |
|---|---|---|
| C++ 构建 | CMake Release，`OPENMTF_BUILD_TESTS=ON`、`OPENMTF_BUILD_PYTHON=ON` | 是 |
| Catch2 | `ctest --test-dir build --output-on-failure` | 是 |
| Python API | 注册为 CTest，使用仓库内小型夹具 | 是 |
| Parity guard/rules | `tests/test_parity_guards.py`、新增 `tests/test_parity_rules.py` | 是 |
| API 一致性 | `tools/api/check_consistency.py --check` | 是 |
| 格式检查 | C++/Python/TOML/JSON/Markdown 基础检查 | 是 |
| 小型端到端 | 读入 → 点值 → 格点/cube → 一种分析 → CLI/Python 一致 | 是 |
| 全量 Multiwfn 对照 | 需要 `OPENMTF_REFROOT` 和参考输出 | 手动/夜间 |

### 7.3 CMake 与 CTest 调整

- 当 `OPENMTF_BUILD_TESTS=ON` 且 Python 可用时，用 `find_package(Python3 COMPONENTS Interpreter)` 注册 Python 测试。
- CTest 环境注入：
  - `OPENMTF_PYTHONPATH=<build>/python`
  - `OPENMTF_CLI=<build>/apps/openmtf/openmtf`
  - `OPENMTF_TEST_WFN=<repo>/tests/data/minimal.wfn`
  - `OPENMTF_TEST_FCH=<repo>/tests/data/minimal.fch`
- 新增 `tests/data/` 小型、可自行分发的波函数夹具，避免 CI 依赖 Multiwfn examples。
- parity guard 和规则单测不依赖 NumPy 之外的重型第三方；需要 NumPy 时在 CI 明确安装。

### 7.4 格式检查

新增：

- `.clang-format`；
- `pyproject.toml` 或 `ruff.toml`；
- `tools/format/check.py`；
- 基础 Markdown/TOML/JSON 检查。

分层策略：

1. **新增/修改文件强制通过**。
2. 历史未格式化文件先登记基线，不在本期一次性重排。
3. 提供 `--all` 全量报告；清零历史基线后转为全量阻塞。
4. 在 Git 初始化前，CI 使用显式 changed-files 清单；初始化后改用 `git diff --name-only`。

Python 检查至少包含：

- `py_compile`；
- Ruff（或等价 linter）只检查 `tools/`、`tests/`、`python/`；
- import 顺序、未使用变量、行尾空白和冲突标记。

### 7.5 CI 作业划分

建议最小作业集：

1. `format`：格式和静态基础检查。
2. `build`：配置、编译、安装依赖缓存。
3. `test`：ctest、Python、parity rules。
4. `api-consistency`：CLI/Python/文档一致性。
5. `smoke`：小型端到端。
6. `parity-full`：仅 `workflow_dispatch` 或夜间，挂载参考数据后运行。

构建缓存：

- CMake/FetchContent 依赖缓存；
- 编译目录缓存可选；
- Python wheel/依赖缓存；
- 测试报告和 `coverage.json` 作为 artifact 上传。

## 8. 里程碑与交付顺序

| 里程碑 | 内容 | 完成条件 |
|---|---|---|
| **P8-M0 基线** | 盘点命令、Python API、对照脚本；冻结当前文本/JSON/文件输出样本 | 形成 `command_inventory`、`parity_inventory` 和黄金输出基线 |
| **P8-M1 结果框架** | `Result`、envelope、text/JSON/artifact renderer；迁移 5 个低风险命令 | pilot 命令文本和文件与基线逐字节一致；canonical JSON 通过 schema 校验 |
| **P8-M2 API 注册表** | `CommandSpec`、help 生成、一致性检查器、通用 `openmtf.run` | 所有命令至少登记；已迁移命令 CLI/Python/文档零不一致 |
| **P8-M3 对照引擎** | 通用比较器、规则注册、用例清单、报告和覆盖统计；迁移 P1/P2 | 旧 P1/P2 入口得到相同计数；无硬编码路径 |
| **P8-M4 全命令迁移** | 按 §4.5 迁移剩余命令；旧 JSON 由 legacy renderer 输出 | 所有 stable 命令具备 structured API、text/JSON renderer；CLI/Python 行为一致 |
| **P8-M5 特殊规则迁移** | P3/P4/P6 规则进入统一引擎；旧脚本变薄包装 | 新旧引擎在 archived cases 上失败数、只报告数一致 |
| **P8-M6 CI** | CMake/CTest、格式、API 一致性、parity 单测、smoke、全量对照手动作业 | 干净环境一次命令完成所有普通检查 |
| **P8-M7 收尾** | 切换 canonical JSON 默认、文档同步、清理重复实现、验收记录 | 满足 §9 全部验收标准 |

依赖关系：

```text
M0 -> M1 -> M2 -> M4 -> M7
          \-> M3 -> M5 -> M7
M2/M3/M4 完成后 -> M6（可先做不完整 CI，再逐步扩展）
```

P7 可与 M1–M3 并行；P7 的数据契约应直接消费 canonical `Result`，不要等待 M4 全量迁移。

## 9. 验收标准

### 9.1 计算与打印分离

- 已迁移命令的核心 API 不写 stdout/stderr，不直接创建输出文件。
- CLI 与 Python 对同一输入得到逐值相同的 typed result。
- 文本输出和文件产物与迁移前黄金基线逐字节一致。
- canonical JSON 满足 schema；非有限值策略有测试。
- 至少覆盖点值、电荷、拓扑、格点处理、一个 P6 会话命令。

### 9.2 API 一致性

- 所有 stable 命令均在注册表中。
- 不存在未声明的 `cli_only`、`python_only`、`undocumented`；确有的 CLI-only 能力必须写明原因和文档锚点。
- 默认值、枚举、单位、序号约定不一致为零。
- 文档生成块检查通过。
- 未知选项、缺参数、类型错误、越界序号有统一测试。

### 9.3 对照引擎

- P1–P6 现有入口仍可运行。
- 同一批 archived cases 新旧引擎的失败数、只报告数一致。
- `tools/parity/openmtf_parity/` 中无 `/home/` 等机器专属绝对路径。
- tolerances.toml 中的常数不在规则实现中重复硬编码。
- 汇总报告和覆盖矩阵可由一条命令生成。
- 通用规则和特殊规则均有正例、反例、边界例。

### 9.4 CI

- 干净构建目录完成 configure、build、ctest、Python、API 一致性、格式和 smoke。
- CI 不需要 Fortran 编译器、Multiwfn 二进制或 NFS 路径。
- 全量对照作业在无参考数据时明确跳过，不伪装成通过。
- 失败时上传日志、summary 和 coverage artifact。

### 9.5 数值回归

- P1–P6 已有关键对照计数不回退。
- 文本/JSON/文件兼容性测试通过。
- 任何已知只报告项的数量变化都必须定位并记录，不能静默改变判据。

## 10. 风险与控制

| 风险 | 控制 |
|---|---|
| 全量迁移过大 | 分批 adapter 迁移；每批独立黄金测试；不做大爆炸重写 |
| 文本格式脆弱 | 文本 renderer 独立；逐字节黄金测试；禁止顺手改格式 |
| 旧 JSON 用户受影响 | legacy renderer；canonical JSON 先走新选项；迁移完成后设弃用周期 |
| Python 签名反射不稳定 | 注册表显式记录 Python 元数据，`inspect.signature` 只做校验 |
| 对照规则隐藏常量 | 规则实现只读 tolerances.toml；单测检查关键常量来源 |
| 历史用例目录不统一 | legacy adapter 读取旧布局，不移动原始数据 |
| CI 依赖外部 examples | 新增仓库内最小夹具；全量对照独立 |
| 格式检查引发大 diff | 新增/修改文件优先；历史基线单独管理 |
| 项目无 Git | 先完成不依赖 Git 的检查；Git 初始化后启用 changed-file 模式 |

## 11. 本计划采用的默认决策

以下先按推荐值写入，开工前如用户有不同选择，只调整对应章节：

1. **P8 作为横切工程期**：不与 P5/P7 争功能范围，可与 P7 并行。
2. **JSON 兼容**：先保留旧 `--json`，新增 `--json-envelope`；全量迁移后再切换默认形状。
3. **CI 平台**：先实现平台无关检查脚本，首个适配器使用 GitHub Actions。
4. **格式检查**：新增/修改文件立即阻塞，历史文件基线分期清零，不做一次性全库重排。
5. **Git**：P8 不自动初始化或修改 Git 状态；需要 changed-file 检查时再由用户决定初始化 Git。

## 12. 施工记录

- 2026-12-09：完成现状盘点，写入 v0.1 施工计划。
- 2026-12-09：P8-M0 基线完成。新增 `tools/api/inventory.py` 与 `tools/api/capture_pilot_baseline.py`；生成 `refdata/p8/command_inventory.json`（35 个 CLI 命令、22 个 Python 顶层导出、24 个对照/比较脚本）和 `docs/plans/P8_baseline.md`；5 个 pilot 命令的 10 组文本/旧 JSON 黄金输出打包为 `refdata/p8/pilot_golden.tar.zst`。
- 2026-12-09：P8-M1 结果框架与 pilot 迁移完成。新增 `cpp/include/openmtf/result.hpp`、`cpp/src/result.cpp`、`cpp/include/openmtf/pilot_commands.hpp`、`cpp/src/pilot_commands.cpp`、`cpp/include/openmtf/render.hpp`、`cpp/src/render.cpp`；`info`、`orthonorm`、`point`、`func`、`integrate` 改为核心 structured result + text/JSON renderer；新增 `--json-envelope` 与 SHA-256 输入身份；旧 `--json` 形状保持不变。验证：构建通过；ctest 60/60 通过（1 个既有示例测试跳过）；Python API 16/16 通过；10 组 pilot 文本/旧 JSON 黄金输出逐字节一致；5 个 envelope JSON 均可由标准 JSON 解析且输入哈希与 `sha256sum` 一致。
- 2026-12-09（复核后修正，用户原话："修"）：① `--json-envelope` 只允许 `info`/`orthonorm`/`point`/`func`/`integrate` 使用，其他命令报 `unknown option --json-envelope`（原先会令 `charge` 等静默输出旧形状 JSON）；② SHA-256 改为流式（1 MB 分块读文件，不再把整个输入读进内存再复制），测试补 448 位与 100 万个 `a` 两个标准向量；③ `info` 文本的 title/format/EDF 路径不再经 512 字节缓冲（原先超长会截断）；④ `capture_pilot_baseline.py` 加 `--examples` 与 19 组补充用例（ELF/LOL 积分、开壳层 O2、多点、Å 输入、轨道函数、wfn/wfx、ECP 提示、`--with-coef`）。验证：ctest 60/60（1 个既有跳过）；原 10 组黄金输出仍逐字节一致；envelope 输入哈希与 Python `hashlib` 一致（含 1.3 MB 的 phenanthrene.fch）。补充用例尚缺迁移前版本的输出作对照（需从 git HEAD 取迁移前代码构建）。
- 2026-12-09：用户决定不从 git HEAD 构建迁移前版本做对照（问"可以跑吗？"，答"不跑"）；19 组补充用例目前只作为以后的基线，没有和迁移前的输出比对过。
- 2026-12-10：P8-M2 API 注册表与一致性检查器完成（用户原话："开干"）。
  - 注册表 `cpp/include/openmtf/command_spec.hpp`、`cpp/src/command_spec.cpp`：35 个命令全部登记；5 个 pilot 命令为 stable（选项的类型、元数、必填、默认值、枚举、单位、序号基、Python 名、CLI-only 理由齐全），其余 30 个为 legacy（只登记选项名，类型待 M4 迁移时补）。
  - CLI：新增 `openmtf commands [--json]`、`openmtf help <命令>`（由注册表生成）。stable 命令先经 `validate_arguments` 校验：未知选项、缺值、整数/实数格式、枚举与整数可选值、必填项，出错 stderr 为 `openmtf: error: …`、退出码 2（原先这些命令的未知选项退出 1、`--deriv 3` 等不报错）。`--json-envelope` 是否接受改由注册表判定。行为变化：`integrate` 不再接受无作用的 `--esp-code`（原先静默忽略）；`integrate` 的 `--orbital` 越界信息与 `func` 统一为 "func 4/44: --orbital must be in 1..N"。
  - CLI 与 Python 共用的参数辅助：`parse_reference_point`、`checked_func_params`、`check_orbital_list`（`pilot_commands.hpp`），CLI 原先的同名逻辑改为调用它们。
  - Python：`openmtf.run(command, path, **params)`（关键字名、默认值、可选值读注册表；与 CLI 调同一 `run_*()` 和 `render_json`，返回同一 envelope），`openmtf.command_specs()`、`openmtf.command_help()`、`openmtf.render_text()`、`openmtf.write_artifacts()`。legacy 命令调 `run()` 抛 `Unsupported` 并给出对应的 Python 方法。
  - 检查器 `tools/api/check_consistency.py --check`：注册表 ↔ CLI usage、↔ `openmtf.command_specs()`、↔ doc/cli*.md（概要行与生成的选项表）、↔ Python（入口存在、旧方法默认值一致）、CLI ↔ Python 行为（12 组 envelope 逐项相等；`Wavefunction.func/density/integrate` 与 `run()` 数值相等；5 种用法错误退出 2；`run()` 未知/缺少关键字抛 TypeError）。`--write-generated` 写 doc 的生成块。stable 命令的问题记失败，legacy 命令的缺口只报告。
  - 检查器发现并已修：`integrate` 实际接受 `--orbital/--edr-d/--ref` 但 usage 与文档没写；`func` 的文档缺 `--ref`；文档说 `--per-atom` 另打印原子贡献，实际总会打印。
  - 验证：构建通过；ctest 60/60（1 个既有跳过）；Python API 16/16；10 组 pilot 黄金输出与 19 组补充用例逐字节不变；检查器 0 失败。legacy 缺口（报告）：cli_only 5（modwfn/adndp/cdft/etsnocv/cda 无 Python）、undocumented 26（13 个命令 × 2 份文档）、doc_mismatch 14（charge 的 `--pbc-grid/--pbc-spacing` 在文档不在 usage；grid 的 `--esp-code/--lengths/--nthreads/--orbital/--ref` 在 usage 不在文档），留给 M4。

- 2026-12-10：P8-M3 统一对照引擎完成（P1/P2 部分）。
  - 引擎 `tools/parity/openmtf_parity/`，入口 `python3 -I tools/parity/parity.py list|run --suite S [--suite S2 …] --cli CLI --refroot R --out DIR [--files …] [--jobs 16] [--detail failures|all] [--no-logs] [--tolerances T]`（`-I` 不读 PYTHONPATH，`parity.py` 自己把目录放进 sys.path）。与 §6.1 目标结构的差别：特殊规则按 suite 分文件（`suites/p1.py`、`suites/p2.py`、`suites/manifest.py`），通用规则在 `rules/basic.py`、`rules/scale.py`；P3/P4/P6 规则留到 M5。
  - 唯一的数字解析 `numbers.py`（含 Fortran 省略 E 的三位指数）；判据常数只从 `refdata/tolerances.toml` 读（`tolerances.py`）；输出 summary.json/md、cases.jsonl、failures.jsonl、reports.jsonl、coverage.json（`--detail all` 另写 values.jsonl）、logs/；退出码 0 通过、1 有失败、2 配置错误、3 无可运行用例。
  - 9 个 suite：manifest（case.toml schema v1）、p1.load_points、p1.t4、p2.points、p2.grids、p2.intgrid、p2.integrals、p2.plane_extra、p2.point_report。
  - 新旧对照（同一 refroot `/home/kasuga/scratch/openMTF_p0`、同一 CLI，输出 `/home/kasuga/scratch/openMTF_p0/p8_review/m3/`）：

    | suite | 范围 | 旧脚本 | 新引擎 |
    |---|---|---|---|
    | p1.load_points | 6 种格式 199 文件 | 208074 值，0 失败，尺度判据 2652 | 208074 值，0 失败，derivative_components 2643 + orbital_values 9；逐文件、逐量计数相同 |
    | p1.t4 | 98 文件 | 超上界 24（只报告） | reported 24，文件集合相同 |
    | p2.points | 198 文件（graphene 无参考） | 67470 值，0 失败，尺度判据 81 | 67470 值，0 失败，p2_functions 81；逐函数计数相同 |
    | p2.grids | 30 文件 | 统计量 cube 30/cube stats 330/line stats 120/plane stats 60，0 失败 | 同上，0 失败；另逐值计 line/plane/cube 数据共 6225536 值（旧脚本不计逐值） |
    | p2.intgrid | 30 文件 | 0 失败，abs_tol 通过 2532 | 30498048 值（含原子序号列），0 失败，becke_weight 2532 |
    | p2.integrals | 子集 8 个小分子（int 8、esp 5） | f1/f3 各 8 总值 + 114 原子值，f8/f12 各 5 + 20，0 失败 | 294 值，各量相同，0 失败 |
    | p2.plane_extra | 8 用例 | 12016 值，0 失败 | 12016 值，0 失败 |
    | p2.point_report | 396 用例 | 514632 值，0 失败 | 514632 值，0 失败 |

    p2.integrals 全量没有对照：旧脚本全量超过 10 分钟，按规则停下（见下方当前状态的计划表）。
  - 对照中发现并修正的移植错误：旧脚本对逐字相同的行先放行、再查列数（cube 每个 z 行末行不足 6 列），移植时次序反了，cube 数据误报 76791 个失败；已改回旧次序。intgrid 的 Python 比较原先比旧脚本慢 10 倍（逐值记录、对整段文本做不区分大小写的正则），改为相同行批量计数后 13.7 秒（旧脚本 8.9 秒）。
  - 7 个旧脚本（p1_parity、p1_t4、p2_parity、p2_grids_parity、p2_intgrid_parity、p2_plane_extra_parity、p2_point_report_parity）改为薄包装：原命令行参数照收（默认值不变），调引擎；输出改为引擎格式（原 failures.csv/per_file.csv/t3.csv 等不再生成）。7 个包装都在子集上跑过。p3_m1_parity.py 留到 M5。
  - 测试：`tests/test_parity_guards.py` 改测引擎（原 5 项守护不变：积分 NaN/Inf 不通过、相同的 NaN 行不通过、列数检查、ρ ≤ 0 时无尺度判据、"not implemented" 记失败）；新增 `tests/test_parity_rules.py`（29 项：数字解析、一个打印单位的边界、浮点守护、列/统计量/文本/cube/JSON 比较、becke_weight 与 list_directed 边界、只报告计数、退出码、判据常数来自 toml、case.toml 配置错误退出 2）。均通过（`python3 -I tests/test_parity_*.py`）。
  - 不在 tolerances.toml、原样沿用旧脚本的常数（待用户定是否写进 toml）：point_report 本征矢量正交检查 1e-8、重建下限 1e-12；p1.t4 只报告的规则名 `p1_t4_report_only`（依据 P1 验收记录，toml 无此节）。各旧脚本的浮点守护（p1 1e-9、plane_extra/point_report 1e-6）不是容差，原样保留以使计数一致。

- 2026-12-10：P8-M4 第 2 批（`charge`、`orbcomp`、`bondorder`、`chgint`）迁移完成。
  - 做法：迁移前先用 `tools/api/golden.py capture --set m4_b2` 存 187 组黄金输出（每例独立空目录；stdout、stderr、退出码、目录里留下的全部文件；用例在 `tools/api/golden_cases.py`，含 atmrad 目录、苯的 AV1245、BOD 先跑 `aom` 写 AOM.txt 的前置调用），迁移后 `golden.py compare` 逐字节比。
  - 核心：`cpp/include/openmtf/population_commands.hpp`、`cpp/src/population_commands.cpp`。参数结构 `ChargeArgs/OrbcompArgs/BondorderArgs/ChgintArgs` 由 `*_args(const ArgValues&)` 从注册表校验后的值填入；`run_charge/run_orbcomp/run_bondorder/run_chgint` 返回 `Result<…>`，文本报告在 `Result::report`，`.chg` 和 MBIS 多极文件（`.mbis_mpl` 等，按输入文件名命名）在 `Result::artifacts`。渲染 `cpp/src/render_population.cpp`：legacy JSON 与旧 CLI 逐字节相同（旧代码用 %.17g 处仍用 %.17g，NaN 打成 nan）。公共工具抽出为 `cpp/src/render_util.hpp`（JSON/envelope、g17、vec_json/mat_json）和 `cpp/src/command_util.hpp`（make_meta、note_nonfinite）。
  - 注册表：新增 `OptionKind::index_set`（原版 str2arr 写法，如 `1,3-5`）、`parse_index_set`、`ArgValues`、`collect_arguments`；4 个命令改为 stable（类型、默认值、可选值、Python 名齐全；`--out` 为 CLI-only）。
  - CLI：`apps/openmtf/main.cpp` 新增 `cmd_population`，删掉 4 个命令的旧分支；`--out` 保持旧行为（只在文本模式写，写失败不报错）。usage 补上实际接受但没写的 `--json-envelope`、`--pbc-grid/--pbc-spacing/--out`（charge）、`--orbital/--pbc-spacing`（bondorder）。通用解析器里只给这 4 个命令用的变量现在未使用（编译警告），留到通用解析器整体退役时删。
  - Python：`openmtf.run()` 支持这 4 个命令（`run_arguments`：关键字转成与 CLI 相同的 token 再走 `collect_arguments`；未知或缺必填关键字抛 TypeError，值非法抛 ValueError），产物随结果返回。
  - 文档与检查：`doc/cli.md`、`doc/cli.zh-CN.md` 概要行更新、选项表重生成；`tools/api/check_consistency.py` 加 16 组 CLI↔Python 用例（chgint 用 examples/ClF3.chg）、4 个用法错误、Python TypeError/ValueError、`Wavefunction.charges/bond_order` 与 `run()` 数值一致；`tests/test_python_api.py` 加 `test_run_population_artifacts_match_cli`。
  - 验证：golden 187 例中 180 例逐字节相同；其余 7 例全是用法错误（14 处差异：退出码 1→2，报错信息更明确）。**行为变化**：`orbcomp --method 7` 以前用未定义的方法码照样运行并输出，现在被拒（退出 2）。检查器 0 失败（28 组行为用例）；ctest 60/60（1 个既有跳过）；Python API 17/17；29 组 pilot 基线 58 个输出文件逐字节不变。
  - `tools/parity/p3_m1_parity.py` 实跑（`/home/kasuga/scratch/openMTF_p0/experiments/2026-12-10_p8_m4b2/p3_m1`，56 秒）：33516 个值，29 个失败，都与迁移无关。① graphene.fch 17 个（charge6 13、charge7 4）：P3-M1 施工记录写明 graphene 按 PBC 范围排除（当时 97 个文件、33395 个值），脚本本身不排除，现在把它也扫进来了；② benzene.fch `grid_charge10` 12 个：脚本拿 12-03 探针 stdout 里 "Becke charge of atom" 行（未校正的 Becke 电荷，C −0.212）比 JSON 的 `charge`，而 12-04 起 Becke（7 → 10）补了原子偶极校正，`charge` 是校正后的值（C −0.041）。迁移前后 `charge --method 10 --json` 输出逐字节相同（golden `charge_m10_json`）。脚本按计划在 M5 变成引擎包装时一并处理。

- 2026-12-10：P8-M4 第 3 批（`gridproc`、`weak`、`igm`、`topo`、`basin`、`surface`）迁移完成。
  - 做法同第 2 批：迁移前用 `golden.py capture --set m4_b3` 存 257 组黄金输出（`tools/api/make_golden_m4_b3.py` 生成 `golden_m4_b3.json`：M1 gridproc 用例、M2 IGM/weak 后处理、P4R 各 runner 的 topo/basin/surface stdin 转成的命令行，加手写的 JSON、文件往返、用法错误、中途失败用例；占位 {ex}/{data}，--nthreads 一律 1）。
  - 核心：`cpp/include/openmtf/p4_commands.hpp`、`cpp/src/p4_commands.cpp`，代码从 main.cpp 的 cmd_* 原样搬来。topo/basin/surface 是会话：选项按给出的顺序执行、可重复（`CommandSpec.ordered`、`ArgValues::entries()`）；前面动作写的文件后面读时先从 artifacts 取（Files 类；`grids` 新增 `parse_cube` 从文本读 cube），所以 Python 不落盘也能 `--export` 后 `--load`。已有输出后失败抛 `CommandFailure`（带已产生的 report 和 artifacts），CLI 照旧先写文件、打印文本再报错。渲染 `cpp/src/render_p4.cpp`，legacy JSON（含失败对象）与旧 CLI 逐字节相同。
  - 注册表：`OptionSpec.optional_value`；6 个命令改 stable。choices 只加在核心本来就会拒绝的值上（weak --option、igm --type、gridproc --option、topo --search、basin --attfile、--mixed-multipoles），不新增拦截。
  - CLI：`cmd_p4`/`finish_p4` 取代 6 个旧函数；用法错误带 --json 时仍打印旧的 JSON 错误对象。Python：`openmtf.run()` 支持这 6 个命令（repeatable 给列表、元数>1 给序列、可选值给 True 或值、会话命令用 `steps=[(kw, value), ...]`）。
  - 文档：`doc/cli.md`、`doc/cli.zh-CN.md` 新增拓扑/盆/表面分析各一节，生成表已更新。检查器改为每个 CLI 调用在独立临时子目录里跑，并比较 Python artifacts 与 CLI 写出的文件；加 8 组第 3 批行为用例。`tests/test_python_api.py` 加 `test_run_session_artifacts_match_cli`。
  - 验证：golden 257 例中 240 例逐字节相同（含中途失败的部分输出与文件），其余 17 例全是用法错误（退出 1→2，信息改为 `openmtf: error: …`）；第 2 批 golden 187 例重跑，结果与第 2 批完成时相同（只有 7 个用法错误例的 14 处已知差异）；29 组 pilot 基线 59 个文件逐字节不变；检查器 0 失败（36 组行为用例）；ctest 60/60（1 个既有跳过）；Python API 18/18。输出：`/home/kasuga/scratch/openMTF_p0/p8_review/m4/`（golden_b3、new_b3、after_b3_b2、pilot_after_b3）。
  - 提交：合并稿 `.commit_drafts/2026-12-10_1510_P8_M0_to_M4b3_combined.md`（M0–M4 第 3 批一个提交）。Claude 2026-12-10 试过直接 `git add && git commit`，被权限分类器拦下，未提交。

- 2026-12-10：point_report 两个本征向量判据常数写入 `refdata/tolerances.toml`（用户原话："可以"）。`[point_report]` 新增 `eigenvector_orthogonality_abs = 1e-8` 与 `eigenvector_reconstruction_floor = 1e-12`；`tools/parity/openmtf_parity/suites/p2.py` 改为从 toml 读取，删除模块内硬编码。测试补常数来源断言；parity guards/rules 5 + 29 全过；`p2.point_report` 全量 396 组、514632 个值，0 失败、0 只报告，与迁移前计数一致。提交稿 `.commit_drafts/2026-12-10_1755_P8_point_report_tolerances.md`。

- 2026-12-10：P8-M4 第 4 批（`geom`、`modwfn`、`adndp`、`cda`、`cdft`、`etsnocv`、`other`）迁移完成。
  - 核心：`cpp/include/openmtf/session_commands.hpp`、`cpp/src/session_commands.cpp`。geom/modwfn 按注册表收集有序动作，返回 `Result<GeomCommandResult>` / `Result<ModwfnCommandResult>`；五个动作会话返回 `Result<ActionSessionResult>`。CLI 保持原来的即时落盘行为，Python 只返回 artifacts。
  - 注册表：7 个命令改 stable；geom/modwfn 为 ordered、repeatable 动作。通用校验新增保护：必填选项的值不能是另一个已注册选项，修复 `modwfn --write-wfn --json` 把 `--json` 当文件名写出的回归。
  - Python：`openmtf.run()` 支持这 7 个命令；ordered 命令用 `steps=[(keyword, value), ...]` 表达重复动作。`tests/test_python_api.py` 新增 modwfn 写文件后继续动作的 CLI↔Python artifacts 对照。
  - CLI/文档：usage 补齐 7 个命令的注册选项；`doc/cli.md`、`doc/cli.zh-CN.md` 新增几何/波函数会话和动作会话章节，生成选项表。检查器新增 7 组行为用例和 batch-4 用法错误、Python TypeError/ValueError 用例。
  - 黄金对照：`m4_b4` 886 例中 859 例退出 0；30 处差异全部来自 15 个手写用法错误用例（退出码 `1 -> 2`、报错改为 `openmtf: error: ...`）。其余成功、运行失败和文件输出逐字节相同；`modwfn_missing_value_json` 不再产生 `--json` 文件。第 2 批 187 例的 14 处差异、第 3 批 257 例的 36 处差异均与各自完成时相同；pilot 原始 10 组输出 0 差异。
  - 验证：构建通过；API 一致性 0 失败（35 个命令、22 个 stable、43 组行为用例）；ctest 60 通过、1 个既有示例测试跳过；Python API 18 通过、1 跳过；parity guards/rules 5 + 29 全过。输出在 `/home/kasuga/scratch/openMTF_p0/p8_review/m4/`（`new_b4_final/`、`after_b4_b2/`、`after_b4_b3/`、`pilot_after_b4/`、`check_b4.json`）。
  - 提交稿：`.commit_drafts/2026-12-10_1800_P8_M4_batch4.md`（未提交；由用户执行）。

- 2026-12-10：P8-M4 第 5 批（`export`、`scfmon`、`aom`、`intgrid`、`line`、`plane`、`grid`、`aigm`、`anci`、`vdwpot`、`fuzzy`、`nbo`、`point-report`）迁移完成，P8-M4 收尾。
  - 核心：新增 `cpp/include/openmtf/batch5_commands.hpp`、`cpp/src/batch5_commands.cpp`、`cpp/src/render_batch5.cpp`。13 个命令统一返回 `Result<Batch5CommandResult>`：文本在 `report`，文件在 `artifacts`，legacy JSON 与 canonical result 分别保存。`grids.hpp/.cpp` 新增 `line_txt`/`plane_txt` 文本接口，原写文件函数复用同一格式代码。
  - 注册表：13 个命令全部改 stable，补齐类型、默认值、必填项、枚举、单位、Python 名和文档锚点；`export` 的全部既有选项和 `fuzzy` 的 PBC/FOM 选项一并登记。35/35 个命令现均为 stable。
  - Python：`openmtf.run()` 支持全部 35 个命令；第 5 批返回相同 envelope 和 artifacts，不落盘。
  - CLI/文档：usage 补齐全部注册选项；中英文文档更新 point-report/intgrid/line/plane/grid/aom/nbo/aigm/anci/vdwpot，并新增 fuzzy、export、scfmon 章节和生成选项表。检查器新增 13 组行为用例及用法错误、Python TypeError/ValueError 用例；数值列表默认值比较支持 `100,100` 与 `[100, 100]`。
  - 黄金基线：迁移前二进制 `…/m4/openmtf_pre_b5`；`m4_b5` 895 例来自 P2–P6 用例目录和手写边界用例。Molden 输出含当前时间，基线统一传 `--date 2000-01-01` 冻结时间。最终对照仅 3 个手写用法错误用例出现 5 处预期差异（退出码 `1 -> 2`、报错更明确），其余 stdout/stderr/退出码/文件逐字节一致。
  - 回归：第 2 批 187 例/14 处差异、第 3 批 257 例/36 处差异、第 4 批 886 例/30 处差异，均与各自完成时相同；pilot 原始 10 组 0 差异；API 一致性 0 失败（35 个 stable、56 组行为用例，legacy 缺口 0）；ctest 60 通过、1 个既有示例测试跳过；Python API 19 通过、1 跳过；parity guards/rules 5 + 29 全过。P2 全量回归：point_report 396 组/514632 值、grids 30 组/6225536 值、intgrid 30 组/30498048 值，均 0 失败。
  - 输出：`/home/kasuga/scratch/openMTF_p0/p8_review/m4/`（`golden_b5_fixed/`、`new_b5_final/`、`after_b5_b2..b4/`、`pilot_after_b5/`、`parity_b5/`、`check_b5.json`）。
  - 提交稿：`.commit_drafts/2026-12-10_1830_P8_M4_batch5.md`（未提交；由用户执行）。

- 2026-12-11：P8-M5 启动，完成 P3-M1 规则迁移。
  - 新增 `tools/parity/openmtf_parity/suites/p3.py` 的 `p3.m1` suite，覆盖电荷、布居、轨道成分和键级；绝对容差集中写入 `refdata/tolerances.toml [p3_m1]`。
  - 按 P3-M1 验收范围排除 graphene；移除旧脚本误混入的 P3-M2 格点电荷探针（包括已过时的 benzene Becke 未校正参考）。
  - `tools/parity/p3_m1_parity.py` 改为薄包装，兼容旧 `--refroot` 指向 `refdata/runs/p3r_m1` 的用法。
  - 验证：97 组、33395 个值，0 失败、0 只报告，与 P3-M1 验收基线一致；parity guards/rules 5 + 29 全过。输出 `/home/kasuga/scratch/openMTF_p0/p8_review/m5/p3_m1_final/`。
  - 迁移清单：`docs/plans/P8_M5_rule_inventory.md`。
- 2026-12-11：P8-M5 继续完成 P3 LOBA/AEMBIS 与 P4-M3。
  - 新增 `p3.loba`：按原版 nt1/2/4/8 的逐轨道归属比对，只有满足 `report_only.loba_critical` 的阈值/并列临界差异才只报告；2 组、262 值、0 失败、202 报告，与原诊断日志的 202 个临界归属差异一致。
  - 新增 `p3.aembis`：AEMBIS Beta 向量整体反号只报告；H2O/O2/苯 3 组、78 值、0 失败、12 报告。
  - 新增共享 `rules/text.py`，统一旧 P4/P6 的有序 skeleton + 一个打印单位比较，NaN/Infinity/星号必须同形。
  - 新增 `p4.m3`：122 组、38107 值、4 失败、44 报告，与同日旧 `run_cpp.py + cmp.py` 实跑基线完全一致；4 个失败是已知 O2 ∇²ρ 项，保留不拦截。
  - 新增 `tests/test_parity_text.py`（4 项）覆盖打印单位边界、非有限值、星号、有序 skeleton 匹配。
  - 新增 `p4.m6`：移植 surface 菜单参数解析及屏幕/16 类产物比较；26 组、1335005 值、0 失败、0 报告，与 P4-M6 验收基线一致。
  - 新增 `p4.m4`：36 组、145624 值、15 失败、74 报告；相对旧 cmp2 的 18 失败/71 报告，3 个核附近 CP 项按验收规则转为只报告，其余计数一致。
  - 新增 `p4.m5`：43 组、23833754 值、325 失败、94 报告，与同日旧 `cmp.py --rules` 实跑基线完全一致。
  - 新增 `p4.m1`：72 组、6393801 值、0 失败；新增 `p4.m2`：32 组、26336476 值、0 失败、94 个 `igm_dg_inter` 只报告。
  - 为恢复旧 P4 比较脚本兼容性，`p2_point_report_parity.py` 重新导出 `parse_num/tokens`，`p2_parity.py` 重新导出 `scale_bound`。
  - **P4-M1–M6 已全部迁入统一引擎。**
- 2026-12-11：P8-M5 继续完成 P6-M1–M7。
  - 新增 `rules/p6_files.py` 与 `rules/p6_special.py`，移植矩阵/WFN/NBO47 舍入、bugfix/illcond、distmap 原点修正、Monte Carlo 4σ、平面法向反号、零和噪声、point-report 等规则。
  - 新增 `p6.m1`：222 组、248634 值、2 个已知 Mg→C 失败、14 只报告，与历史 `full_m1_rerun7.log` 基线完全一致。
  - 新增 `p6.m2`–`p6.m7`，移植 LMO/双正交/NO/NOCV、AdNDP/轨道对应并列、周期格点/IGM、Fukui/矩/随机位移/拟合质量等规则。
  - M2：411 组、4213218 值、0 失败、95244 报告；M3：34 组、848321 值、0 失败、13474 报告；M4：16 组、2420281 值、0 失败、1 报告。
  - M5：186 组、1968000 值、0 失败、394 报告；M6：813 组、6073954 值、0 失败、59448 报告；M7：130 组、10755995 值、0 失败、19848 报告。
  - `Runner` 支持继承宿主线程环境并以 `errors=replace` 读取子进程输出；P6 旧用例的相对模板/输入文件路径已恢复。
  - 新增 `tests/test_p6_rules.py`（3 项）覆盖矩阵舍入边界、打印单位和 NBO47 舍入。
  - **P6-M1–M7 已全部迁入统一引擎。**
- 2026-12-11：P8-M5 收尾完成。
  - 新增 `p3.nbo`：H2O NAO/NBO 轨道 1–5 的 NAO、壳层、角型和离域指数对照，1 组、185 值、0 失败，最大差 0.484 个打印单位。
  - 新增 `openmtf_parity/legacy.py`；P4-M1/M2/M5/M6 的 `run_cpp.py`/`cmp.py` 与 P6 `run_cpp.py` 改为薄包装，保留原命令行并路由到对应 suite。
  - 包装冒烟：P4-M1 单例、P4-M5 单例、P4-M6 全 26 组、P6-M7 单例均通过。
  - 最终回归：CTest 60/61（1 个既有跳过）；Python API 20/20；API 一致性 35 个 stable、56 组行为、0 失败、legacy 缺口 0；Parity guards/rules/text/P6 5+29+4+3 全过。
  - **P8-M5 完成。** 下一步 P8-M6 CI。

- 2026-12-12：P8-M6 CI 完成。
  - 新增平台无关入口 `tools/ci/run_checks.py`：一条命令完成 configure、build、CTest、API 一致性、self-contained smoke 和 changed-file 格式检查；`--api-fixture` 跑完整 CLI↔Python 行为用例，`--refroot ... --full-parity` 才跑全量参考对照，无参考数据时明确跳过。
  - CMake/CTest 注册 Python API、smoke、CI 工具和 4 组 parity 单测；新增可自分发的 `tests/data/minimal.wfn` 与 `tests/test_ci_smoke.py`，不依赖上游 examples。依赖上游 examples 的 29 个 C++ 参考测试和既有积分测试通过 `tests/example_guard.hpp` 在缺少 examples 时明确跳过。
  - 新增 `.clang-format`、`ruff.toml`、`tools/format/check.py`：改动文件强制检查 C++ 格式、Python lint/语法、JSON/TOML/Markdown、冲突标记、行尾空白和结尾换行；不全库重排历史代码。
  - 新增 `.github/workflows/ci.yml`：PR/push 运行 format 与 build-test 并上传报告；`workflow_dispatch` 可在带 `openmtf-reference` 标签的 self-hosted runner 上跑全量对照。使用说明见 `doc/ci.md`。
  - API 检查器新增 `--registry-only`，供无 examples 的 source-only CI 检查注册表、help、Python 元数据和文档；完整行为模式仍保留。
  - 验证：现有构建 CTest 68/68；无 examples 模拟 68/68（30 个参考测试明确跳过）；全新本地构建目录 configure/build 成功，source-only CI 入口的 CTest/API/smoke/format 全过；API 一致性 35 个 stable、56 组行为、0 失败；Ruff/clang-format/基础格式检查通过；工作流 YAML 可解析。全量参考对照未跑（M6 普通 CI 不需要）。

- 2026-12-12：P8-M7 收尾完成。
  - `--json` 切换为 canonical envelope，`--json-envelope` 保留为别名；新增 `--json-legacy` 保留旧 JSON 形状，并拒绝与 canonical 选项同时使用。
  - canonical 模式下用法错误和运行错误输出 `status="error"` envelope；`openmtf.run()` 与 CLI `--json` 返回同一 envelope。
  - parity/golden 内部 legacy 消费者改用 `--json-legacy`；四批黄金回归分别为 14/36/30/5 处已知用法错误差异，与 M4 完成时一致。
  - 文档同步 JSON 契约和生成选项表；统一引擎移除 `/home/` 绝对路径，legacy 默认路径支持环境变量和仓库相对路径。
  - 新增 `.format-baseline.json`，历史 C++ 文件不做整文件机械重排；验收记录见 `docs/acceptance/P8_acceptance_2026-12-12.md`。
  - 验证：CTest 69/69；API 35 个 stable、56 组行为、0 失败；`p1.t4` 98 组/24 只报告、`p3.m1` 97 组/33395 值/0 失败；格式与 YAML 检查通过。
  - **P8-M0–M7 实施完成，待用户验收。**

**状态快照（2026-12-10，M2 完成）**
- 用户 12-09 贴出 P7、P8 两行并说"开干"。次序：P8 依次做 M3 → M4 → M5 → M6 → M7；P7 在 P7-R 原型后要用户选图形后端。
- 下一步 P8-M3：在 `tools/parity/openmtf_parity/` 建统一对照引擎（通用比较器、读 tolerances.toml 的规则注册、TOML 用例清单与旧布局适配、summary/coverage 报告、退出码 0/1/2/3），先迁移 P1/P2 脚本，要求新旧入口计数一致。
- 复核用的临时目录：`/home/kasuga/scratch/openMTF_p0/p8_review/`（`new/`=修正后 29 组基线，`m2_report.json`=检查器报告）。
- 检查器命令：`python3 -I tools/api/check_consistency.py --cli <build>/apps/openmtf/openmtf --pythonpath <build>/python --fixture <examples>/H2O.fch --check`。

**状态快照（2026-12-10，M3 完成）**
- M3 结果见上条施工记录。M2、M3 改动合写提交稿 `.commit_drafts/2026-12-10_0100_P8_M2_M3.md`（未提交；M0/M1 稿 `.commit_drafts/2026-12-09_2341_P8_M0_M1.md` 也未提交）。
- 待用户定：① point_report 两个常数（1e-8、1e-12）与 `p1_t4_report_only` 是否写进 tolerances.toml；② p2.integrals 全量新旧对照要不要跑（旧脚本全量 >10 分钟，新引擎相同，本机 16 进程；需"跑"）。
- 对照输出：`/home/kasuga/scratch/openMTF_p0/p8_review/m3/`（old_*、new_*、final/、wrap/）。
- 下一步 P8-M4：30 个 legacy 命令迁移到注册表（类型、默认值、Python 名、文档生成块），清掉 check_consistency 报告的 legacy 缺口（cli_only 5、undocumented 26、doc_mismatch 14）。之后 M5（P3/P4/P6 特殊规则进引擎，p3_m1_parity.py 变包装）→ M6 CI → M7；P7 在 P7-R 原型后让用户选图形后端。

**当前状态（2026-12-12，M7 完成）**
- **P8-M0–M7 实施完成，用户 2026-12-12 验收通过**。验收记录：`docs/acceptance/P8_acceptance_2026-12-12.md`。
- JSON 默认形状已切换：`--json` = canonical envelope，`--json-envelope` 为别名，`--json-legacy` 保留旧形状。
- 最终验证：CTest 69/69；API 35 个 stable、56 组行为、0 失败；四批黄金回归差异与 M4 记录一致；`p1.t4` 与 `p3.m1` 抽样计数一致；格式和 YAML 检查通过。
- 下一步由用户验收 P8；P7 在 P7-R 原型后让用户选图形后端。
- 仍待用户定：`p1_t4_report_only` 是否进 toml；p2.integrals 全量新旧对照要不要跑（>10 分钟，需"跑"）；`data/element_atmC6_free.txt`、`element_atmpol_free.txt`、`element_atmwei.txt` 未被 git 跟踪（非 P8）。
