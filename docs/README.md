# OpenRelTime documentation / 文档目录

**English** · [中文](../README-zh.md) · [Project README](../README.md)

The manual and tutorial pages are available in **both** languages.  English is
canonical; the Chinese counterpart carries the `-zh` suffix, and each document
links to its counterpart at the top.  Data, provenance, testing and governance
documents follow the same pairing (`README.md` / `README-zh.md`).  This index
and `CITATION.cff` are single bilingual or machine-readable files.

使用手册与教程均提供**中、英两个版本**：英文版为准，中文版以 `-zh` 结尾，每篇文档
开头都有指向另一语言版本的链接。数据、来源、测试与治理文档遵循同样的成对命名
（`README.md` / `README-zh.md`）。本索引为中英合排，`CITATION.cff` 为机器可读元数据。

## Manuals / 使用手册

| | English | 中文 | Content / 内容 |
|---|---|---|---|
| User guide | [usage.md](usage.md) | [usage-zh.md](usage-zh.md) | Installation, inputs, every subcommand, calibration format, output inventory, desktop-GUI pointer, FAQ and troubleshooting.<br>安装、输入准备、全部子命令、校正格式、输出清单、图形界面指引、FAQ 与故障排查 |
| Parameter handbook | [parameters.md](parameters.md) | [parameters-zh.md](parameters-zh.md) | Semantics, default, range and recommendation for every option, plus a per-subcommand option matrix.<br>全部选项的语义、默认值、取值范围与建议，含各子命令选项对照表 |
| Methods | [methods.md](methods.md) | [methods-zh.md](methods-zh.md) | RRF computation, relation to MEGA RelTime, calibrations, confidence intervals, assumptions, limitations and test summary.<br>RRF 计算原理、与 MEGA RelTime 的关系、校正、置信区间、假设、局限与测试摘要 |

## Tutorials / 教程

| English | 中文 |
|---|---|
| [Tutorial 1 — five minutes with OpenRelTime](tutorials/tutorial1-quickstart.md) | [教程 1 —— 五分钟上手 OpenRelTime](tutorials/tutorial1-quickstart-zh.md) |
| [Tutorial 2 — end-to-end dating with calibrations and CIs](tutorials/tutorial2-end-to-end.md) | [教程 2 —— 带校正与置信区间的端到端定年](tutorials/tutorial2-end-to-end-zh.md) |
| [Tutorial 3 — MCMCTree priors with ddBD and the MEGA-CC bridge](tutorials/tutorial3-priors-megacc.md) | [教程 3 —— 用 ddBD 生成 MCMCTree 树先验，以及 MEGA-CC 桥接](tutorials/tutorial3-priors-megacc-zh.md) |

## Data, provenance and testing / 数据、来源与测试

| English | 中文 | Content / 内容 |
|---|---|---|
| [data/examples/README.md](../data/examples/README.md) | [data/examples/README-zh.md](../data/examples/README-zh.md) | Bundled example trees, calibration and taxon tables, and which values are illustrative only.<br>随包示例树、校正表与分类表，以及其中哪些数值只是示意值 |
| [data/PROVENANCE.md](../data/PROVENANCE.md) | [data/PROVENANCE-zh.md](../data/PROVENANCE-zh.md) | Origin, licence, citation and regeneration record for bundled third-party data.<br>随包第三方文件的来源、许可、引用与再生记录 |
| [THIRD-PARTY-NOTICES.md](../THIRD-PARTY-NOTICES.md) | [THIRD-PARTY-NOTICES-zh.md](../THIRD-PARTY-NOTICES-zh.md) | Reference material and adapted constants, per source.<br>参考材料与被改造的常数，逐来源说明 |
| [e2e_tests/README.md](../e2e_tests/README.md) | [e2e_tests/README-zh.md](../e2e_tests/README-zh.md) | End-to-end test layout, environment requirements, skip conditions and coverage.<br>端到端测试目录、环境要求、跳过条件与覆盖范围 |

## Project governance / 项目治理

| Document | 内容 |
|---|---|
| [CONTRIBUTING.md](../CONTRIBUTING.md) · [CONTRIBUTING-zh.md](../CONTRIBUTING-zh.md) | Development setup, required checks, documentation conventions and pull-request workflow.<br>开发环境、必过检查、文档约定与 PR 流程 |
| [SECURITY.md](../SECURITY.md) · [SECURITY-zh.md](../SECURITY-zh.md) | Supported versions and private vulnerability reporting.<br>支持版本与漏洞私下报告方式 |
| [CITATION.cff](../CITATION.cff) | Machine-readable citation metadata for the software and its methodology references.<br>软件与方法学参考文献的机器可读引用元数据 |
| [LICENSE](../LICENSE) | GPL-3.0-or-later licence text.<br>GPL-3.0-or-later 许可文本 |

## Distribution / 分发方式

The package is on PyPI: `python -m pip install openreltime`, and
`python -m pip install "openreltime[plot]"` adds matplotlib.  Each release's
sdist and wheel are also attached to its GitHub release for provenance.

本包已发布到 PyPI：`python -m pip install openreltime`；`python -m pip install
"openreltime[plot]"` 增加 matplotlib 绘图依赖。各版本的 sdist 与 wheel 同时挂在
对应的 GitHub Release 上，供溯源使用。

## Desktop GUI / 图形界面

**OpenRelTime Studio** is an independently installed desktop application that
uses this engine's public API.  It lives in a separate repository and has its own
documentation: <https://github.com/ZengZichao/OpenRelTime-Studio>.  The usage
guide (§7) only points to it and describes engine-side behaviour.

**OpenRelTime Studio** 是一款独立安装的桌面程序，通过本引擎的公开 API 工作；它位于
独立仓库，并拥有自己的文档：<https://github.com/ZengZichao/OpenRelTime-Studio>。
使用说明第 7 节仅给出指引，并说明引擎侧的行为。

## Reading order / 阅读顺序建议

**English**

- New user: [user guide](usage.md) → [tutorial 1](tutorials/tutorial1-quickstart.md).
- Choosing options: [parameter handbook](parameters.md).
- Assessing a result: [methods](methods.md).
- Regenerating reference data: `reproduce/golden_r3f.R` and
  [data/PROVENANCE.md](../data/PROVENANCE.md).

**中文**

- 新用户：[使用说明](usage-zh.md) → [教程 1](tutorials/tutorial1-quickstart-zh.md)。
- 选择参数：[参数手册](parameters-zh.md)。
- 评估结果：[方法说明](methods-zh.md)。
- 重新生成参考数据：`reproduce/golden_r3f.R` 与
  [data/PROVENANCE-zh.md](../data/PROVENANCE-zh.md)。