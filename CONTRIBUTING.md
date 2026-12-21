# Contributing to OpenRelTime

**Language: English** · [中文](CONTRIBUTING-zh.md)

Thanks for your interest!  This document covers what a patch needs to get
accepted.  Issues and PRs may be written in English or Chinese.

## Development setup

```bash
git clone https://github.com/ZengZichao/OpenRelTime
cd OpenRelTime
python -m pip install --upgrade pip
python -m pip install --editable ".[dev,plot]"
# dev = pytest, pytest-cov, ruff, mypy;  plot = matplotlib
```

Optional externals: the `blb` and `megacc` end-to-end cases shell out to
**IQ-TREE** and **MEGA-CC**.  Without them installed, those two modules
skip; everything else runs.

## Checks every PR must pass

```bash
python -m ruff check . --select F,E9     # syntax / unused names
python -m pytest                         # unit suite (tests/)
python -m pytest e2e_tests/cases         # end-to-end suite
python -m build                          # only when packaging files change
                                         # requires: python -m pip install build
```

CI runs the same checks plus the end-to-end suite on Ubuntu (Python 3.10–3.13),
macOS (Python 3.13) and Windows (`windows-latest`, Python 3.13), plus a
`minimum-versions` job that pins the oldest declared dependency floors
(`.github/constraints-minimum.txt`).  `mypy` currently runs **advisory**
(non-blocking) in CI — run it locally with
`python -m mypy openreltime --python-version 3.12` and avoid introducing new
findings.

## Conventions

- Commit messages follow Conventional Commits
  (`feat:`, `fix:`, `docs:`, `chore:`, ...).
- User-facing documentation is bilingual: English is canonical and the Chinese
  counterpart carries the `-zh` suffix.  If you add, rename or change a
  user-facing document, update both language versions and the index in
  `docs/README.md` in the same PR.
- Repository documentation covers installing, using, testing and contributing
  to the software.  Do not add development plans, review or audit records,
  fix reports, manuscript drafts, or manuscript figure scripts and data to the
  repository; describe current behaviour rather than a change history.
- Golden data under `data/golden/` and `e2e_tests/data/golden/` is
  regenerated with the scripts in `reproduce/` — never edited by hand.
  If a change legitimately alters outputs, regenerate the golden files and
  explain why in the PR description.

## Submitting

Open a pull request against `main` using the PR template.  The `all-green`
check must pass before merge.
