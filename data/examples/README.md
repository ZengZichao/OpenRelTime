# Example data

**Language: English** · [中文](README-zh.md)

Files in this directory are **worked examples** used by the tutorials and the
test suite.  They are input fixtures, not analysis results, and they are not
recommended settings for a real study.

## `example.nwk`

A 274-tip mammalian chronogram (7,370 sites) redistributed from R3F
(Tao, Sharma, Tamura & Kumar 2025), originally dos Reis et al. 2012.  Used as
the regression input for the golden-standard tests.  Provenance and licence:
see `data/PROVENANCE.md`.  The outgroup used by the tests and tutorials is the
three monotreme tips `Ornithorhynchus_anatinus`, `Zaglossus_bruijni`,
`Tachyglossus_aculeatus`.

## `example_calibrations.tsv` and `example_taxa.tsv`

**These files illustrate the file format only.**  They show how a
`key=value` calibration table and a tip-to-group classification table are laid
out; the *numbers* in them must not be read as suggested fossil constraints or
as a curated taxonomy.

| taxon set | illustrative value |
|---|---|
| `Homo_sapiens\|Pan_troglodytes` | min 6.0 / max 8.5 |
| `Elephas_maximus\|Loxodonta_africana` | exponential density `offset=60;mean=20` |
| `Dasypus_novemcinctus\|Choloepus_didactylus` | min 70.0 / max 105.0 |

The three rows exercise the parser branches: hard bounds, a density, and a wide
hard bound.  They are not jointly satisfiable, and the second row is
density-only, so under the documented default `method='bounds'` the table is
rejected during parsing with the offending row named.  Under
`method='effective'` a solve may produce negative ages or ancestor–descendant
inversions; the post-solve validation rejects such a vector with `ValueError`
naming the offending nodes.  Either way this file is a **format illustration
that is expected to fail**, not a runnable calibration set.  Use
`example_calibrations_feasible.tsv` for anything you intend to run.

The loader (`openreltime.calibrate.parse_calibrations`) reads the file with a
strict tab-separated `key=value` parser and has **no comment syntax**.  A
leading `#` line is therefore parsed as a data row and is not a safe place for
such a notice; this README carries it instead.  For analysis, supply real,
individually justified bounds.

## `example_calibrations_feasible.tsv` — the one file that runs as shipped

This file is a **worked example**: four hard bounds, no densities, chosen so
that all four are jointly satisfiable by a single global time factor.  It runs
under the documented default `method='bounds'`:

```bash
openreltime calibrate -i data/examples/example.nwk \
    -c data/examples/example_calibrations_feasible.tsv \
    --outgroup "Ornithorhynchus_anatinus,Zaglossus_bruijni,Tachyglossus_aculeatus"
```

```python
cal = openreltime.calibrate(times, openreltime.parse_calibrations(
    "data/examples/example_calibrations_feasible.tsv"))          # method='bounds'
```

Both give `time_factor = 371.60` and these node ages, each strictly inside its
own bound:

| taxon set | bound | calibrated age |
|---|---|---|
| `Homo_sapiens\|Pan_troglodytes` | 5.0 – 8.0 | 5.59 |
| `Loxodonta_africana\|Elephas_maximus` | 2.0 – 4.0 | 2.70 |
| `Mus_musculus\|Rattus_norvegicus` | 12.0 – 18.0 | 14.76 |
| `Dasypus_novemcinctus\|Choloepus_didactylus` | 43.0 – 52.0 | 47.50 |

The bounds are illustrative soft bounds, not a curated fossil calibration set;
they were chosen for consistency with each other, not for palaeontological
justification.  Three of the four taxon sets are two-tip sets whose MRCA also
subtends close relatives (`Pan_paniscus`; the other `Mus`/`Rattus` species; the
other xenarthrans), so the loader prints the warn-only "not a complete clade"
notice while still targeting the correct MRCA — the standard behaviour of an
MRCA calibration, not an error.