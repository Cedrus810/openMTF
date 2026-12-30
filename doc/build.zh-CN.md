# 构建与测试

[English](build.md)

## 依赖

- CMake 3.24 或更新。
- 支持 OpenMP 的 C++20 编译器。参考构建用 GCC 14。
- 带 LAPACKE C 接口的 BLAS/LAPACK：OpenBLAS（自带 LAPACKE），或参考 LAPACK 加 `liblapacke`；找到 `liblapacke` 就链接。
- 可选，Python 模块需要：Python 3 及其开发头文件（`Python.h`）。解释器是 pybind11 找到的那个。
- 可选，绘图与三维显示（[viz.zh-CN.md](viz.zh-CN.md)）需要：同一个 Python 里装 Matplotlib（2D）和 VTK（3D）。构建不需要。

第三方库不用手工安装。CMake 下载固定版本的压缩包并校验 SHA256：

| 库 | 版本 | 用途 |
|---|---|---|
| [Eigen](https://eigen.tuxfamily.org) | 3.4.0 | 稠密矩阵和求解 |
| [libcint](https://github.com/sunqm/libcint) | 6.1.2 | 单电子积分 |
| [libxc](https://libxc.gitlab.io) | 7.0.0 | 交换相关泛函（[functionals.zh-CN.md](functionals.zh-CN.md)） |
| [pybind11](https://github.com/pybind/pybind11) | 3.0.1 | Python 模块 |
| [Catch2](https://github.com/catchorg/Catch2) | 3.7.1 | 单元测试 |

## 配置与构建

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 16
```

不给 `CMAKE_BUILD_TYPE` 时默认是 `Release`。

| 构建选项 | 默认 | 含义 |
|---|---|---|
| `OPENMTF_BUILD_TESTS` | `ON` | 构建 Catch2 单元测试 |
| `OPENMTF_BUILD_PYTHON` | `ON` | 构建 pybind11 模块 `openmtf._core` |
| `OPENMTF_DEPS_DIR` | 空 | 存放预先下载好的依赖压缩包的目录 |

要给绑定指定解释器，传 `-DPython_EXECUTABLE=/path/to/python3`。

构建目录里有：

| 路径 | 内容 |
|---|---|
| `build/apps/openmtf/openmtf` | 命令行工具 |
| `build/python/openmtf/` | Python 包（`__init__.py`、编译出的 `_core` 模块和 `viz/`） |
| `build/tests/openmtf_tests` | 单元测试可执行文件 |

### 安装

用 CMake 安装命令行工具和许可证文件：

```sh
cmake --install build --component openmtf --prefix /path/to/prefix
```

命令位于 `<prefix>/bin/openmtf`。只把 Python 模块装进 site-packages：

```sh
cmake --install build --component python --prefix /path/to/site-packages
```

构建 Python wheel：

```sh
python3 -m pip wheel . --wheel-dir dist
```

绘图依赖仍是可选项；需要 Matplotlib 和 VTK 时安装 `openmtf[viz]`。

## 离线构建

把 `cmake/deps.cmake` 列出的五个压缩包（文件名 `eigen-3.4.0.tar.gz`、`v6.1.2.tar.gz`、`libxc-7.0.0.tar.gz`、`v3.0.1.tar.gz`、`v3.7.1.tar.gz`）下载到同一个目录，设 `-DOPENMTF_DEPS_DIR=<目录>`。校验方式与在线下载相同。

## 测试

```sh
ctest --test-dir build --output-on-failure
```

测试用 Catch2。`tests/test_python_api.py` 要单独运行，并把构建目录加进路径：

```sh
PYTHONPATH=build/python python3 tests/test_python_api.py
```

### 需要 Multiwfn 示例文件的测试

有一部分测试要读 Multiwfn 自带示例集里的波函数文件。路径相对于源码树是写死的：

```
Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples/
```

这个目录不在本仓库里。从干净克隆出发时，打开这些文件的测试预计会因解析失败而报错；只有 `test_integrals.cpp` 里那一项会显式检查目录并报告为跳过。要跑完整套测试，请在仓库根目录解压 Multiwfn 2026.11.29 的官方程序包，使上面的路径存在。

## 提示

- 网络盘慢的话，把构建目录放到本地盘：`-B /本地盘上的路径`。
- 不设 `OPENMTF_DEPS_DIR` 的话，第一次配置需要联网。
