# OpenRelTime

**语言：中文** · [English](README.md)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23053145.svg)](https://doi.org/10.5281/zenodo.23053145)
[![PyPI](https://img.shields.io/pypi/v/openreltime)](https://pypi.org/project/openreltime/)
[![Python](https://img.shields.io/badge/python-3.10--3.13-blue)](https://pypi.org/project/openreltime/)
[![CI](https://github.com/ZengZichao/OpenRelTime/actions/workflows/ci.yml/badge.svg)](https://github.com/ZengZichao/OpenRelTime/actions/workflows/ci.yml)
[![License: GPL-3.0](https://img.shields.io/badge/License-GPL--3.0-blue.svg)](LICENSE)
[![ORCID](https://img.shields.io/badge/ORCID-0000--0001--6553--970X-a6ce39?logo=orcid&logoColor=white)](https://orcid.org/0000-0001-6553-970X)

**OpenRelTime** 是用于**非贝叶斯**分子定年的**相对速率框架**（Relative Rate
Framework, RRF；Tamura et al. 2018, *MBE* 35:1770-1782）的开源 Python 实现；
该框架即 MEGA 中 RelTime 所依据的方法。软件从带枝长的系统树出发，估计谱系相对
速率与节点分化时间；用户给定的校正（硬边界或概率密度）会转换为绝对时间并给出
解析置信区间。软件还提供 CorrTest 速率自相关检验、ddBD 物种分化树先验估计与
BLB（bag-of-little-bootstraps）管线。所有分析都同时提供 Python API 与命令行入口。

- **文档：** [docs/README.md](docs/README.md)（使用说明、参数手册、方法、教程与来源记录）
- **中文文档：** [README-zh.md](README-zh.md) ·
  [使用说明](docs/usage-zh.md) · [参数手册](docs/parameters-zh.md) ·
  [文档目录](docs/README.md)
- **项目政策：** [参与贡献](CONTRIBUTING-zh.md) ·
  [安全策略](SECURITY-zh.md) · [引用信息](CITATION.cff) · [许可](LICENSE)

## 为什么选择 OpenRelTime

| 工具 | 语言 | 开源 | 校正 | 解析置信区间 | CorrTest | ddBD | API 与 CLI |
|---|---|---|---|---|---|---|---|
| MEGA11/12（RelTime） | Pascal | GPL-3 | ✓ | ✓ | ✓ | – | 弱 |
| R3F | R | GPL-3 | – | – | ✓ | ✓ | – |
| **OpenRelTime** | **Python** | **GPL-3** | **✓（边界 + 密度）** | **✓** | **✓** | **✓** | **✓** |

OpenRelTime 在 274 分类群哺乳动物基准树上与 R3F 数值一致：回归斜率 1.0000，
速率与时间的实测中位相对偏差分别为 6.8e-16 和 8.7e-16。自动化检查要求速率
（G2a）斜率 ≥ 0.999 且中位相对偏差 ≤ 1e-6，时间（G2b）逐节点最大相对偏差
≤ 1e-6；实测速率最大偏差（约 4.8e-15）仅作报告，不参与断言。在共享核心之上，
OpenRelTime 提供校正转换与解析置信区间（Tao et al. 2020），以及端到端的 BLB 管线。

## 环境要求与安装

OpenRelTime 需要 Python ≥ 3.10，支持 Linux、macOS 与 Windows，且不含编译扩展。
核心依赖为 numpy、scipy、pandas 与 click；可选组 `plot` 增加 matplotlib，`dev`
为开发者增加 pytest、pytest-cov、ruff 与 mypy。

推荐从 PyPI 安装：

```bash
python -m pip install openreltime             # 引擎
python -m pip install "openreltime[plot]"     # 引擎 + 绘图
```

从源码检出安装：

```bash
git clone https://github.com/ZengZichao/OpenRelTime
cd OpenRelTime
python -m pip install --editable ".[dev,plot]"
```

各版本的 sdist 与 wheel 也挂在对应的 GitHub Release 上（例如
[v0.1.2](https://github.com/ZengZichao/OpenRelTime/releases/tag/v0.1.2)）。
在 conda 或 micromamba 环境中，请先激活目标环境再安装。桌面图形界面独立发行，
见下文「OpenRelTime Studio（独立桌面图形界面）」。

CI 在 Ubuntu 上以 Python 3.10～3.13、在 macOS 与 Windows 上以 Python 3.13 运行
测试套件，并另有一个基于 Python 3.10 的最低支持依赖版本检查作业。

## 快速开始

```python
import openreltime as ort

tree = ort.read_tree("example.nwk", outgroup=["Out1", "Out2"])  # 置根并剔除外群
times = ort.rrf_rates_times(tree)             # 相对速率 + 相对节点时间
times.write("quickstart", with_rate=True, nexus=True)   # CSV + NEXUS 时间树
```

等价命令行：

```bash
openreltime rates-times -i example.nwk --outgroup "Out1,Out2" -o quickstart
```

从比对出发的 BLB 管线（需要 IQ-TREE）：

```bash
openreltime blb -a alignment.fasta --iqtree iqtree --seed 42 -o blb_out
```

## 功能总览

- **RRF 核心**：两套平均约定——几何平均（Tamura et al. 2018，式 28～42；R3F 与
  本项目默认）与算术平均（式 1～27；2012 年 RelTime 语义）；极端速率保护；
  多分叉处理；Newick 与 NEXUS（`[&rate=...]`）读写。
- **校正转换**：支持硬边界的下限与上限，以及 `uniform`、`exponential`、`normal`、
  `lognormal` 四类概率密度，经全局时间因子 *f* 转换为绝对时间；同时支持
  Tao et al. 2020 的有效边界（effective bounds）重采样法。
- **解析置信区间**：采用 delta 方法；抽样方差按显式枝长方差 → Poisson 近似 → 零
  的顺序取第一个已提供的来源，结果按硬边界截断；有效边界复制还给出经验的节点年龄
  区间。
- **CorrTest**：基于 Tao et al.（2019）已发表的固定系数逻辑回归模型的速率自相关检验。
- **ddBD**：为贝叶斯定年估计出生-死亡物种分化树先验（出生率、死亡率、抽样比例）。
- **BLB 管线**：对位点执行两级重采样（无放回子采样，再 bootstrap 上采样至原始长度），
  经 IQ-TREE 推断树后按各节点所代表单系群聚合时间。
- **MEGA-CC 桥接**（可选）：生成 `.mao`、调用 `megacc`，并将 RelTime 输出解析回
  OpenRelTime 表格，便于 MEGA 用户迁移与第三方对照。

## 命令行一览

```text
openreltime rates        -i tree.nwk [--outgroup og.txt] [--mean geometric] [-o prefix]
openreltime times        -i tree.nwk [--normalize] [--no-guard] [--r3f-compat] [-o prefix]
openreltime rates-times  -i tree.nwk [--plot timetree.png] [--r3f-compat] [-o prefix]
openreltime calibrate    -i tree.nwk -c calibrations.tsv [--method effective] [-o prefix]
openreltime ci           -c <calibrated prefix> [--n-sites 1000] [-o prefix]
openreltime corrtest     -i tree.nwk [--sister-resample 100] [-o prefix]
openreltime ddbd         -i tree.nwk [--anchor-time 1.85] [-o prefix]
openreltime tree2table   -i tree.nwk [--time] [-o prefix]
openreltime monophyly    -i tree.nwk [--taxon-table taxa.tsv] [--groups A,B] [-o prefix]
openreltime blb          -a aln.fasta --iqtree iqtree [--gamma 0.7 ...] [-o dir]
openreltime megacc       -i tree.nwk -c calibrations.tsv --megacc /path/to/megacc
```

运行 `openreltime --help` 或 `openreltime <subcommand> --help` 可查看完整选项。
所有可能改变数值结果的步骤（`rates`、`times`、`rates-times`、`calibrate`、`ci`、
`corrtest`、`ddbd`）都会把参数、警告与随机种子写入 `<prefix>_report.json`；共用同一
前缀的运行在该文件中各占一个顶层键。`tree2table` 与 `monophyly` 只输出结果表；
`blb` 与 `megacc` 除结果表外还写出报告（`blb_report.json`、`<prefix>_report.json`），
记录所调用外部程序的版本横幅。

## 校正文件格式

`calibrations.tsv` 使用制表符分隔。节点既可用分类群集合的 MRCA 指定，也可用内部
节点 id 指定；每行可以给硬边界、密度或两者。密度支持 `uniform`、`exponential`、
`normal` 与 `lognormal`，参数写成 `key=value;...`。

```text
node_id	taxon_set	min_bound	max_bound	density	density_params
	Homo_sapiens|Pan_troglodytes	6.0	8.5	.
	Elephas_maximus|Loxodonta_africana	.	.	exponential	offset=60;mean=20
	Dasypus_novemcinctus|Choloepus_didactylus	70	105	.
```

上面三行只演示语法。作为数值，它们无法被同一棵树的任何速率缩放同时满足；
`calibrate` 会抛出错误并点名有问题的节点 id，而不是返回彼此矛盾的年龄。只给密度、
不给硬边界的行在默认 `--method bounds` 下也会被拒绝。可直接运行的示例表见
`data/examples/example_calibrations_feasible.tsv`；两条规则的完整说明见
[`docs/tutorials/tutorial2-end-to-end-zh.md`](docs/tutorials/tutorial2-end-to-end-zh.md)。

## 测试与可复现性

在仓库根目录运行单元测试与端到端测试：

```bash
python -m pytest
python -m pytest e2e_tests/cases
```

测试套件包含 3 与 4 分类群 RRF 手算值、274 分类群哺乳动物基准树的 R3F 金标准回归、
NEXUS `[&rate=...]` 往返检查、CorrTest 与 R3F 参考得分（0.9996）的一致性检查，以及
校正与置信区间的回归检查。金标准、示例输入与生成金标准的 R 脚本位于
`data/golden/r3f/`、`data/examples/`（见该目录的
[README-zh.md](data/examples/README-zh.md)）、`data/PROVENANCE-zh.md` 与
`reproduce/golden_r3f.R`。

## 文档

完整手册同时提供中英两个版本，每篇文档开头都有指向另一语言版本的链接。完整索引见
[docs/README.md](docs/README.md)。

| 文档 | 内容 | English |
|---|---|---|
| [docs/usage-zh.md](docs/usage-zh.md) | 使用说明——安装、输入、全部子命令、输出、FAQ 与故障排查 | [docs/usage.md](docs/usage.md) |
| [docs/parameters-zh.md](docs/parameters-zh.md) | 参数手册——全部选项及各子命令选项对照表 | [docs/parameters.md](docs/parameters.md) |
| [docs/methods-zh.md](docs/methods-zh.md) | 方法、假设、局限与测试摘要 | [docs/methods.md](docs/methods.md) |
| [docs/tutorials/](docs/tutorials/) | 三篇逐步教程（中文版为 `*-zh.md`） | [docs/tutorials/](docs/tutorials/) |
| [data/examples/README-zh.md](data/examples/README-zh.md) | 随包示例树、校正表与分类表说明 | [data/examples/README.md](data/examples/README.md) |
| [data/PROVENANCE-zh.md](data/PROVENANCE-zh.md) | 随包第三方文件的来源、许可与引用 | [data/PROVENANCE.md](data/PROVENANCE.md) |
| [THIRD-PARTY-NOTICES-zh.md](THIRD-PARTY-NOTICES-zh.md) | 参考材料与被改造的常数，逐来源说明 | [THIRD-PARTY-NOTICES.md](THIRD-PARTY-NOTICES.md) |
| [e2e_tests/README-zh.md](e2e_tests/README-zh.md) | 端到端测试的目录、依赖与覆盖范围 | [e2e_tests/README.md](e2e_tests/README.md) |
| [CONTRIBUTING-zh.md](CONTRIBUTING-zh.md) | 开发环境、检查项与贡献流程 | [CONTRIBUTING.md](CONTRIBUTING.md) |
| [SECURITY-zh.md](SECURITY-zh.md) | 支持版本与漏洞私下报告方式 | [SECURITY.md](SECURITY.md) |

机器可读的引用元数据见 [`CITATION.cff`](CITATION.cff)。

## OpenRelTime Studio（独立桌面图形界面）

**OpenRelTime Studio** 是面向偏好点选操作的研究者的独立桌面前端。它通过本引擎的
公开 Python API 调用分析功能，不属于本仓库，也不是本包的可选依赖。它可加载
Newick 或 NEXUS 树、运行 RRF 与校正、计算解析置信区间、CorrTest 与 ddBD，并导出
CSV/NEXUS/JSON/PNG 文件及等效命令行。

安装引擎与 v0.1.4 Studio wheel：

```bash
python -m pip install "openreltime[plot]" \
  "OpenRelTime-Studio @ https://github.com/ZengZichao/OpenRelTime-Studio/releases/download/v0.1.4/openreltime_studio-0.1.4-py3-none-any.whl"
openreltime-studio
```

同一 Release 还提供独立构建包（`OpenRelTimeStudio-v0.1.4-macOS-arm64.zip`、
`OpenRelTimeStudio-v0.1.4-Windows-x64.zip` 与
`OpenRelTimeStudio-v0.1.4-Linux-x86_64.tar.gz`）。项目主页与手册：
<https://github.com/ZengZichao/OpenRelTime-Studio>。

## 参与贡献与获取支持

欢迎用中文或英文提交贡献与问题报告。发起 pull request 前请阅读
[CONTRIBUTING-zh.md](CONTRIBUTING-zh.md)，并通过 GitHub issue 模板提交缺陷或功能建议。

使用问题请先查阅[文档目录](docs/README.md)与[使用说明](docs/usage-zh.md)。安全漏洞请
按 [SECURITY-zh.md](SECURITY-zh.md) 私下报告，不要公开提交 issue。

## 引用

首选引用信息记录在 [`CITATION.cff`](CITATION.cff) 中，指向当前版本的存档记录：
**v0.1.2** 的
[10.5281/zenodo.25475400](https://doi.org/10.5281/zenodo.25475400)。跨版本引用
本软件整体可用 Zenodo *concept* DOI
[10.5281/zenodo.23053145](https://doi.org/10.5281/zenodo.23053145)；更早的存档
记录为 **v0.1.0** 的
[10.5281/zenodo.23053146](https://doi.org/10.5281/zenodo.23053146) 与 **v0.1.1** 的
[10.5281/zenodo.23356479](https://doi.org/10.5281/zenodo.23356479)。

```bibtex
@software{openreltime,
  author    = {曾子超 and 王寅炤},
  title     = {OpenRelTime: relative rate framework based molecular dating in Python},
  year      = {2026},
  version   = {0.1.2},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25475400},
  url       = {https://github.com/ZengZichao/OpenRelTime}
}
```

## 许可

本项目采用 **GPL-3.0-or-later**，见 [`LICENSE`](LICENSE)。对 R3F、MEGA 源码与 ape 的
行为参考记录在 [`THIRD-PARTY-NOTICES-zh.md`](THIRD-PARTY-NOTICES-zh.md)，随包第三方
文件的逐文件来源说明见 [`data/PROVENANCE-zh.md`](data/PROVENANCE-zh.md)。CorrTest
仓库未提供许可证，本项目未复制其任何代码，只引用 Tao et al. (2019) 的已发表常数。

## 作者

曾子超（Zichao Zeng）· [zengzichao@sjtu.edu.cn](mailto:zengzichao@sjtu.edu.cn) ·
[ORCID 0000-0001-6553-970X](https://orcid.org/0000-0001-6553-970X)

王寅炤（Yinzhao Wang）· [wyz@sjtu.edu.cn](mailto:wyz@sjtu.edu.cn) ·
[ORCID 0000-0001-8715-1386](https://orcid.org/0000-0001-8715-1386)