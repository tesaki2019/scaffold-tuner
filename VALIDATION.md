# Validation of Scaffold-tuner 2.1.2

## Dependency and installation update

Version 2.1.2 pins RDKit to 2025.09.4 and requires Python 3.10 or later.
All 93 tests were rerun successfully under Python 3.13.5, RDKit 2025.09.4,
NumPy 2.3.5, Linux. Molecular editing and test code are unchanged from 2.1.1.

A user reported `RuntimeError: bad any cast` in RDKit's `MurckoDecompose`
with Python 3.11, RDKit 2026.09.3 and an Anaconda base environment on macOS ARM64.
The root cause (RDKit release, environment interaction or another issue) has
not been isolated. The pinned version is available for Python 3.11 on macOS
ARM64, but this environment has not been tested locally. See README for clean
installation and an independent RDKit smoke test.

The legacy CSV audit and packaging details below are historical v2.1.1 results;
the CSV audit was not rerun for this dependency-only update.

## Historical validation of Scaffold-tuner 2.1.1

Local environment: Python 3.13.5, RDKit 2025.09.4, Linux.

## Automated tests

`python -m pytest -q`: **93 passed** (84 prior tests plus 9 new cases).

Tests cover exact descriptor constraints, integer deltas, the default/custom
pools, all three tiers, duplicate removal, generation accounting, aromatic
nitrogen, scaffold and assigned-stereo preservation, new undefined stereo,
ranking and reproducibility. New tests check that changing an E/Z reference
ligand is allowed if the mapped geometry is retained, but geometry inversion is
rejected. The representative pyrrolyl and indolyl HBD +1 / HBA 0 products and the
amino HBD +1 / HBA +1 product are explicitly tested.

## Legacy HBD +1 reproduction audit

The author-provided `generated_smiles.csv` was used locally; it is not included
in this source distribution. The audit enumerates each of 59 unique parents
without a proposal limit, applies HBD +1, and compares each legacy product using
RDKit canonical isomeric SMILES. If exact matching fails, it compares the graph
with stereochemistry removed (isotopes retained) and checks stereo compatibility
using chirality-aware substructure matching on the equal-sized graph.

```bash
python examples/check_reproduction.py /path/to/generated_smiles.csv --output audit.csv
```

| Metric | v2.1.0 (previous audit) | v2.1.1 (this audit) |
|---|---:|---:|
| Legacy rows | 385 | 385 |
| Exact isomeric matches | 326 | 330 |
| Stereo-compatible, nonexact matches | 55 | 55 |
| Missing graph matches | 4 | 0 |
| Exact or stereo-compatible graph matches | 381 | 385 |
| Unique valid enumerated candidates | 13,691 | 13,782 |
| HBD +1 candidates | 2,461 | 2,484 |

The 385 rows contain 375 distinct canonical parent/product pairs. The 55 nonexact
matches retain assigned information compatible with the legacy molecules; they
are not claimed to be identical stereochemical structures. All four previously
missing imine products now match exactly. No stereo conflicts were found by the
audit. Results by legacy HBA delta:

| HBA delta | Rows | Exact | Stereo-compatible nonexact | Missing |
|---|---:|---:|---:|---:|
| 0 | 157 | 135 | 22 | 0 |
| +1 | 228 | 195 | 33 | 0 |

All 59 parents had at least one new HBD +1 / HBA 0 candidate and at least one
HBD +1 / HBA +1 candidate. This is a regression audit on historical input, not
an independent benchmark or an estimate of prospective performance. Candidate
counts are not measures of speed or chemical diversity.

## Packaging check

A wheel was built with `python -m pip wheel --no-deps --no-build-isolation .`,
installed into a separate target directory, and imported from outside the source
tree. Version metadata matched 2.1.1; the installed package returned both
representative donor-only products (16 candidates in total).

## Scope

The checks assess software behavior and legacy structure reproduction only.
They do not establish docking-score reproduction, biological activity, synthetic
feasibility, causal effects, or superiority to CReM, MMPA or LibInvent. The full
comparative experiments repository was not updated or executed. The GitHub
Actions workflow is included but has not run on GitHub; macOS and other
Python/RDKit combinations were not tested locally.
