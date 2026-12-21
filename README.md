# OpenRelTime

**Language: English** · [中文](README-zh.md)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23053145.svg)](https://doi.org/10.5281/zenodo.23053145)
[![PyPI](https://img.shields.io/pypi/v/openreltime)](https://pypi.org/project/openreltime/)
[![Python](https://img.shields.io/badge/python-3.10--3.13-blue)](https://pypi.org/project/openreltime/)
[![CI](https://github.com/ZengZichao/OpenRelTime/actions/workflows/ci.yml/badge.svg)](https://github.com/ZengZichao/OpenRelTime/actions/workflows/ci.yml)
[![License: GPL-3.0](https://img.shields.io/badge/License-GPL--3.0-blue.svg)](LICENSE)
[![ORCID](https://img.shields.io/badge/ORCID-0000--0001--6553--970X-a6ce39?logo=orcid&logoColor=white)](https://orcid.org/0000-0001-6553-970X)

**OpenRelTime** is an open-source Python implementation of the **relative
rate framework (RRF)** for non-Bayesian molecular dating (Tamura et al. 2018,
*MBE* 35:1770-1782), the method behind RelTime in MEGA.  It estimates relative
lineage rates and divergence times from a branch-length tree, converts
calibrations (min/max bounds or probability densities) into absolute times with
analytical confidence intervals, and provides CorrTest rate-autocorrelation
testing, birth-death (ddBD) tree-prior estimation, and a bag-of-little-bootstraps
(BLB) pipeline.  Every analysis is available through both the Python API and the
command line.

- **Documentation:** [docs/README.md](docs/README.md) — user guide, parameter
  handbook, methods, tutorials and provenance records
- **中文文档：** [README-zh.md](README-zh.md) ·
  [使用说明](docs/usage-zh.md) · [参数手册](docs/parameters-zh.md) ·
  [文档目录](docs/README.md)
- **Project policies:** [Contributing](CONTRIBUTING.md) ·
  [Security](SECURITY.md) · [Citation](CITATION.cff) · [License](LICENSE)

## Why OpenRelTime

| Tool | Language | Open source | Calibration | Analytical CI | CorrTest | ddBD | API + CLI |
|---|---|---|---|---|---|---|---|
| MEGA11/12 (RelTime) | Pascal | GPL-3 | ✓ | ✓ | ✓ | – | weak |
| R3F | R | GPL-3 | – | – | ✓ | ✓ | – |
| **OpenRelTime** | **Python** | **GPL-3** | **✓ (bounds + densities)** | **✓** | **✓** | **✓** | **✓** |

OpenRelTime reproduces R3F numerically on the 274-tip mammalian benchmark
(regression slope 1.0000; observed median relative deviation 6.8e-16 for rates
and 8.7e-16 for times).  The automated checks require a slope >= 0.999 and a
median relative deviation <= 1e-6 for rates (G2a), and a per-node maximum
<= 1e-6 for times (G2b); the observed rate maximum (~4.8e-15) is reported for
information only.  On top of the shared core, OpenRelTime provides calibration
conversion with analytical confidence intervals (Tao et al. 2020) and an
end-to-end BLB pipeline.

## Requirements and installation

OpenRelTime requires Python >= 3.10 and runs on Linux, macOS and Windows.  It
has no compiled extensions.  Core dependencies are numpy, scipy, pandas and
click; the optional `plot` extra adds matplotlib, and `dev` adds pytest,
pytest-cov, ruff and mypy for contributors.

Install from PyPI (recommended):

```bash
python -m pip install openreltime             # engine
python -m pip install "openreltime[plot]"     # engine + plotting
```

Install from a source checkout:

```bash
git clone https://github.com/ZengZichao/OpenRelTime
cd OpenRelTime
python -m pip install --editable ".[dev,plot]"
```

The sdist and wheel of each release are also attached to the corresponding
GitHub release (for example,
[v0.1.2](https://github.com/ZengZichao/OpenRelTime/releases/tag/v0.1.2)).
In a conda or micromamba environment, activate the target environment before
installing.  The desktop GUI is distributed separately; see
[OpenRelTime Studio](#openreltime-studio-separate-desktop-gui).

CI runs the test suites on Ubuntu with Python 3.10-3.13, on macOS with Python
3.13, and on Windows with Python 3.13, plus a minimum-supported-dependency job
on Python 3.10.

## Quick start

```python
import openreltime as ort

tree = ort.read_tree("example.nwk", outgroup=["Out1", "Out2"])  # root and prune outgroup
times = ort.rrf_rates_times(tree)             # rates + relative times
times.write("quickstart", with_rate=True, nexus=True)   # CSV + NEXUS timetree
```

Equivalent CLI:

```bash
openreltime rates-times -i example.nwk --outgroup "Out1,Out2" -o quickstart
```

From an alignment (BLB, requires IQ-TREE):

```bash
openreltime blb -a alignment.fasta --iqtree iqtree --seed 42 -o blb_out
```

## Features

- **RRF core** — two averaging conventions: geometric mean (Tamura et al. 2018,
  eqs 28-42; used by R3F and the default here) and arithmetic mean (eqs 1-27;
  the 2012 RelTime semantics); extreme-rate guard; polytomy handling; Newick
  and NEXUS (`[&rate=...]`) I/O.
- **Calibration** — hard min/max bounds and probability densities
  (uniform/exponential/normal/lognormal) converted to absolute times via a
  global factor *f*; the effective-bounds resampling method of Tao et al. 2020.
- **Analytical confidence intervals** — delta method with sampling variance
  taken from the first supplied source (explicit branch variances, then the
  Poisson approximation, then zero) and truncation at hard bounds; empirical
  node-age intervals from effective-bounds replicates.
- **CorrTest** — autocorrelated-rates test using the published
  fixed-coefficient logistic model of Tao et al. (2019).
- **ddBD** — birth-death speciation prior (birth, death, sampling fraction)
  for Bayesian dating pipelines.
- **BLB pipeline** — two-level site resampling (subsample without replacement,
  then bootstrap up to the original length) through IQ-TREE, with per-clade
  time aggregation.
- **MEGA-CC bridge** (optional) — generate `.mao` files, run `megacc`, and
  parse RelTime output back into OpenRelTime tables for migration and
  cross-comparison.

## Command-line overview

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

Run `openreltime --help` or `openreltime <subcommand> --help` for the complete
option list.  Every analysis stage whose parameters can change the numbers
(`rates`, `times`, `rates-times`, `calibrate`, `ci`, `corrtest`, `ddbd`) merges
its parameters, warnings and random seed into `<prefix>_report.json`; runs that
share a prefix contribute their own key.  `tree2table` and `monophyly` write
only their result table; `blb` and `megacc` write their tables plus a report
(`blb_report.json`, `<prefix>_report.json`) recording the external tool's
version banner.

## Calibration file format

`calibrations.tsv` is tab-separated.  Identify a node by the MRCA of a taxon
set or by an internal node id, and supply hard bounds, a density, or both.
Densities are `uniform`, `exponential`, `normal` and `lognormal`, with
parameters written as `key=value;...`.

```text
node_id	taxon_set	min_bound	max_bound	density	density_params
	Homo_sapiens|Pan_troglodytes	6.0	8.5	.
	Elephas_maximus|Loxodonta_africana	.	.	exponential	offset=60;mean=20
	Dasypus_novemcinctus|Choloepus_didactylus	70	105	.
```

The three rows above illustrate the syntax only.  As numbers they cannot be
satisfied jointly by any rate rescaling of a single tree; `calibrate` raises an
error naming the offending node ids instead of returning inconsistent ages.  A
density-only row is also rejected under the default `--method bounds`.  For a
table that runs as shipped, use
`data/examples/example_calibrations_feasible.tsv`; both rules are explained in
[`docs/tutorials/tutorial2-end-to-end.md`](docs/tutorials/tutorial2-end-to-end.md).

## Testing and reproducibility

Run the unit and end-to-end suites from the repository root:

```bash
python -m pytest
python -m pytest e2e_tests/cases
```

The test suite includes hand-computed 3-/4-taxon RRF values, regression against
the stored R3F golden outputs on the 274-tip mammalian benchmark, NEXUS
`[&rate=...]` round-trip checks, CorrTest agreement with the R3F reference
score (0.9996), and calibration/confidence-interval regression checks.  Golden
files, example inputs and the R script that generated the goldens live in
`data/golden/r3f/`, `data/examples/` (see its
[README](data/examples/README.md)), `data/PROVENANCE.md` and
`reproduce/golden_r3f.R`.

## Documentation

The manuals are available in both English and Chinese; each document links to
its counterpart at the top.  See the full index at
[docs/README.md](docs/README.md).

| Document | Content | 中文 |
|---|---|---|
| [docs/usage.md](docs/usage.md) | User guide — installation, inputs, subcommands, outputs, FAQ and troubleshooting | [docs/usage-zh.md](docs/usage-zh.md) |
| [docs/parameters.md](docs/parameters.md) | Parameter handbook — every option and per-subcommand matrix | [docs/parameters-zh.md](docs/parameters-zh.md) |
| [docs/methods.md](docs/methods.md) | Methods, assumptions, limitations and test summary | [docs/methods-zh.md](docs/methods-zh.md) |
| [docs/tutorials/](docs/tutorials/) | Three step-by-step tutorials (`*-zh.md` for Chinese) | [docs/tutorials/](docs/tutorials/) |
| [data/examples/README.md](data/examples/README.md) | Description of bundled example trees, calibrations and taxon tables | [data/examples/README-zh.md](data/examples/README-zh.md) |
| [data/PROVENANCE.md](data/PROVENANCE.md) | Origin, licence and citation of bundled third-party data | [data/PROVENANCE-zh.md](data/PROVENANCE-zh.md) |
| [THIRD-PARTY-NOTICES.md](THIRD-PARTY-NOTICES.md) | Reference material and adapted constants, per source | [THIRD-PARTY-NOTICES-zh.md](THIRD-PARTY-NOTICES-zh.md) |
| [e2e_tests/README.md](e2e_tests/README.md) | End-to-end test layout, requirements and coverage | [e2e_tests/README-zh.md](e2e_tests/README-zh.md) |
| [CONTRIBUTING.md](CONTRIBUTING.md) | Development setup, checks and contribution workflow | [CONTRIBUTING-zh.md](CONTRIBUTING-zh.md) |
| [SECURITY.md](SECURITY.md) | Supported versions and private vulnerability reporting | [SECURITY-zh.md](SECURITY-zh.md) |

Machine-readable citation metadata is in [`CITATION.cff`](CITATION.cff).

## OpenRelTime Studio (separate desktop GUI)

**OpenRelTime Studio** is an independent desktop front end for researchers who
prefer point-and-click work.  It uses this engine's public Python API, is not
part of this repository, and is not an extra of this package.  It can load a
Newick/NEXUS tree, run RRF and calibrations, compute analytical CIs, CorrTest
and ddBD, and export CSV/NEXUS/JSON/PNG files with an equivalent command-line
record.

Install the engine and the v0.1.3 Studio wheel from its release:

```bash
python -m pip install "openreltime[plot]" \
  "OpenRelTime-Studio @ https://github.com/ZengZichao/OpenRelTime-Studio/releases/download/v0.1.3/openreltime_studio-0.1.3-py3-none-any.whl"
openreltime-studio
```

Standalone builds (`OpenRelTimeStudio-v0.1.3-macOS-arm64.zip`,
`OpenRelTimeStudio-v0.1.3-Windows-x64.zip` and
`OpenRelTimeStudio-v0.1.3-Linux-x86_64.tar.gz`) are attached to the same
release.
Project and manual: <https://github.com/ZengZichao/OpenRelTime-Studio>.

## Contributing and support

Contributions and reports are welcome in English or Chinese.  Read
[CONTRIBUTING.md](CONTRIBUTING.md) before opening a pull request, and use the
GitHub issue templates for bug reports and feature requests.

For usage questions, start with the [documentation index](docs/README.md) and
the [user guide](docs/usage.md).  Please report security vulnerabilities
privately as described in [SECURITY.md](SECURITY.md), not in a public issue.

## Citation

The preferred citation is recorded in [`CITATION.cff`](CITATION.cff) and points
at the archived record for the current release:
[10.5281/zenodo.25475400](https://doi.org/10.5281/zenodo.25475400) for **v0.1.2**.
The Zenodo *concept* DOI
[10.5281/zenodo.23053145](https://doi.org/10.5281/zenodo.23053145) resolves to
the software across versions; earlier archived records are
[10.5281/zenodo.23053146](https://doi.org/10.5281/zenodo.23053146) for
**v0.1.0** and
[10.5281/zenodo.23356479](https://doi.org/10.5281/zenodo.23356479) for
**v0.1.1**.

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

## License

OpenRelTime is licensed under **GPL-3.0-or-later**; see [`LICENSE`](LICENSE).
Behavioural references (R3F, MEGA sources, ape) are credited in
[`THIRD-PARTY-NOTICES.md`](THIRD-PARTY-NOTICES.md), with per-file provenance
in [`data/PROVENANCE.md`](data/PROVENANCE.md).  The CorrTest repository (no
licence) was not copied; only published constants of Tao et al. (2019) are
used.

## Authors

曾子超 (Zichao Zeng) · [zengzichao@sjtu.edu.cn](mailto:zengzichao@sjtu.edu.cn) ·
[ORCID 0000-0001-6553-970X](https://orcid.org/0000-0001-6553-970X)

王寅炤 (Yinzhao Wang) · [wyz@sjtu.edu.cn](mailto:wyz@sjtu.edu.cn) ·
[ORCID 0000-0001-8715-1386](https://orcid.org/0000-0001-8715-1386)