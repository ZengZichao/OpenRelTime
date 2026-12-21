# 参与贡献 OpenRelTime

**语言：中文** · [English](CONTRIBUTING.md)

感谢关注！本文档说明一个补丁被接受所需满足的要求。
Issue 与 PR 使用中文或英文均可。

## 开发环境

```bash
git clone https://github.com/ZengZichao/OpenRelTime
cd OpenRelTime
python -m pip install --upgrade pip
python -m pip install --editable ".[dev,plot]"
# dev = pytest、pytest-cov、ruff、mypy；plot = matplotlib
```

可选外部依赖：`blb` 与 `megacc` 两个端到端用例会调用 **IQ-TREE** 和
**MEGA-CC**。未安装时这两个模块会跳过，其余用例正常运行。

## 每个 PR 必须通过的检查

```bash
python -m ruff check . --select F,E9     # 语法 / 未使用名称
python -m pytest                         # 单元测试（tests/）
python -m pytest e2e_tests/cases         # 端到端测试
python -m build                          # 仅在改动打包相关文件时
                                         # 需先安装：python -m pip install build
```

CI 在 Ubuntu（Python 3.10–3.13）、macOS（Python 3.13）与 Windows
（`windows-latest`，Python 3.13）上运行同样的检查及端到端套件，另有
`minimum-versions` 作业按 `.github/constraints-minimum.txt` 钉住依赖的
最低声明版本。`mypy` 目前在 CI 中为**建议模式**（不阻塞），本地可运行
`python -m mypy openreltime --python-version 3.12`，请避免引入新的类型
问题。

## 约定

- 提交信息遵循 Conventional Commits
  （`feat:`、`fix:`、`docs:`、`chore:` 等）。
- 面向用户的文档为中英双语：英文版为准，中文版以 `-zh` 结尾。新增、重命名或
  修改面向用户的文档时，请在同一个 PR 中同步两种语言版本并更新
  `docs/README.md` 的索引。
- 仓库文档只覆盖软件的安装、使用、测试与贡献。不要向仓库加入开发方案、审阅或
  审计记录、修复报告、手稿草稿以及手稿插图脚本与数据；文档描述当前行为，而不
  是变更历史。
- `data/golden/` 与 `e2e_tests/data/golden/` 下的金标准（golden）数据
  由 `reproduce/` 中的脚本再生成，**不要手改**。若改动确实会改变
  输出，请再生成金标准文件并在 PR 描述中说明原因。

## 提交方式

按 PR 模板向 `main` 发起 pull request。合并前 `all-green` 检查必须通过。
