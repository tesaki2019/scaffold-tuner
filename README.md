# Scaffold-tuner

**Descriptor-constrained molecular editing for hypothesis-driven molecular design.**

Scaffold-tuner proposes local structural edits that achieve specified changes in
molecular descriptors while retaining the parent Murcko scaffold as a substructure.
It is intended to translate hypotheses from QSAR or causal-discovery analyses into
chemical structures that can subsequently be evaluated, for example by docking.
It neither predicts nor optimizes the docking score itself.

The method uses RDKit and a small, manually curated R-group pool. It does not
require a trained model or a transformation database.

## Installation

Python 3.10 or later is required.

```bash
pip install git+https://github.com/tesaki2019/scaffold-tuner.git
```

A fresh Python environment is recommended.
RDKit 2025.9.4 is installed automatically.

### Installation for development


Use Python 3.10 or later in a fresh virtual environment. This release pins
RDKit to the tested version (2025.09.4) for reproducible molecular editing.

```bash
git clone https://github.com/tesaki2019/scaffold-tuner.git
cd scaffold-tuner
python -m venv .venv
source .venv/bin/activate  # macOS/Linux; Windows: .venv\Scripts\activate
python -m pip install --upgrade pip
python -m pip install -e '.[dev]'
python -m pytest -q
```

For Anaconda users, create a fresh environment instead of installing into
`base`:

```bash
conda create -n scaffold-tuner python=3.11 pip -y
conda activate scaffold-tuner
python -m pip install -e '.[dev]'
python -m pytest -q
```

If `RuntimeError: bad any cast` appears in RDKit's `MurckoDecompose`, check the
RDKit version and avoid mixing conda and pip RDKit installations in the same
environment. This error was reported with RDKit 2026.09.3 in an Anaconda base
environment on Apple Silicon; the exact underlying cause has not been isolated.
Check the dependency and scaffold extraction independently:

```bash
python -m pip check
python -c "import rdkit; from rdkit import Chem; from rdkit.Chem.Scaffolds import MurckoScaffold; print(rdkit.__version__); print(Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(Chem.MolFromSmiles('Cc1ccccc1'))))"
```

Expected output: RDKit `2025.09.4` and `c1ccccc1`.
For research reproducibility, record Python, RDKit and the Scaffold-tuner
version or commit. See [VALIDATION.md](VALIDATION.md).

## Quick start

Increase H-bond donors by one, while keeping H-bond acceptors unchanged:

```python
from scaffold_tuner import propose_structures

parent = "CN(C)c1ccccc1"
results = propose_structures(
    parent,
    descriptor_changes={"HBD": 1, "HBA": 0},
    max_candidates=None,
)

for r in results:
    print(r["generated_smiles"], r["descriptor_deltas"])
```

The first candidate is N-methylaniline (`CNc1ccccc1`). Its HBD count increases by
one; the other four supported descriptor counts are unchanged.

The equivalent target-based API is:

```python
results = propose_structures(parent, "NumHDonors", 1,
                             constraints={"NumHAcceptors": 0},
                             max_candidates=None)
```

All specified changes must be met exactly. Unspecified descriptors are free to
change; use `strict=True` to fix all unspecified supported descriptors at zero.
The default `max_candidates=10` returns only the top ten matching candidates.
Set `max_candidates=None` to retrieve **all** matching candidates, including
lower-ranked hypotheses that may be valuable for docking.

### Supported descriptors

| Short name | RDKit name | Allowed delta |
|---|---|---|
| HBD | NumHDonors | Any integer |
| HBA | NumHAcceptors | Any integer |
| AR | NumAromaticRings | Nonnegative integer |
| RotB | NumRotatableBonds | Any integer |
| HA | NumHeteroatoms | Any integer |

Deltas are changes relative to the parent, not absolute values. At least one
requested change must be nonzero. Negative aromatic-ring changes are unsupported
because the parent aromatic rings are part of the protected Murcko scaffold.
Invalid requests raise an exception; a valid but unreachable request returns `[]`.
All integer changes are subject to what can be achieved by one edit.

## Algorithm

The method is intentionally a transparent **enumerate-and-filter** approach:

1. Parse one connected parent molecule and identify the original atoms of its
   Murcko scaffold.
2. Enumerate single-site edits using the same pool for every descriptor task:
   - **Tier 1:** replace an existing singly attached R-group.
   - **Tier 2:** attach a fragment at a carbon-bound H within an existing R-group.
   - **Tier 3:** attach a fragment at an eligible H on the scaffold itself.
     At scaffold N/O/S-H sites, only carbon-root fragments are tried.
3. Sanitize the edited graph; check retained parent atoms and bonds, scaffold
   containment and assigned stereochemistry. Remove unchanged and duplicate molecules.
4. Recalculate the five descriptors on the complete product and retain candidates
   satisfying every requested delta.
5. Rank by the sum of absolute unspecified descriptor changes, edit size, then
   chirality-aware Morgan similarity to the parent (radius 2, 2048 bits), breaking
   ties by generation order. Edit size counts the added/deleted heavy atoms and
   bonds of the operation; it is not a minimum graph edit distance.

Scaffold containment is distinct from exact Murcko scaffold equality: adding an
aromatic ring may change the extracted product scaffold while keeping every
original core atom and bond. Both measures are reported. Existing specified
stereochemistry is checked using atom correspondence rather than fixed CIP
labels. New stereocenters or E/Z elements are left unspecified and reported.

## Reuse one candidate set for multiple hypotheses

```python
from scaffold_tuner import generate_candidates, select_candidates

raw, stats = generate_candidates(parent, return_stats=True)

for hba_delta in (0, 1):
    hits = select_candidates(
        raw, descriptor_changes={"HBD": 1, "HBA": hba_delta},
        max_candidates=None,
    )
    print(hba_delta, len(hits))
```

`generate_candidates` returns valid, unique structures **before descriptor
filtering**. `propose_structures` uses this same engine and `select_candidates`;
no separate implementation is needed for a benchmark. Use `tiers=(1,)` or
`tiers=(1, 2)` for ablation against the default `(1, 2, 3)`.

For a fair comparison with other editing methods, apply the same descriptor and
scaffold criteria and record edit attempts, valid unique candidates, time and
coverage. `max_candidates` limits returned proposals, not computation. Exact
success of the filtered proposals is by construction and is not evidence of
superior generation efficiency.

### R-group pool

The default 25-entry pool and its literature metadata are defined in
[`rgroup_pool.py`](scaffold_tuner/rgroup_pool.py). All descriptor tasks use this
one pool. The entries are manually curated candidate substituents, not 25
experimentally validated replacement rules. The pyrrolyl fragment's attachment is
at C2 (the earlier "3-pyrrolyl" name was inaccurate); its SMILES is unchanged.

A custom pool replaces the default pool. To extend it instead:

```python
from scaffold_tuner.rgroup_pool import R_GROUP_SMILES
pool = (*R_GROUP_SMILES, "[*:1]C(F)(F)F")
results = propose_structures(parent, "HBD", 1, rgroup_pool=pool)
```

Each fragment must be connected, nonradical and have one neutral, nonisotopic
attachment dummy with a single bond to a heavy atom. Specified stereochemistry
in custom fragments is not supported.

## API reference

| Function | Purpose |
|---|---|
| `propose_structures` | Enumerate, filter and rank candidates in one call |
| `generate_candidates` | Enumerate without a descriptor target; optionally return counters |
| `select_candidates` | Apply exact delta constraints and ranking to raw records |
| `count_features` | Compute the five RDKit descriptor counts of a molecule |
| `extract_rgroups_for_smiles` | Inspect existing singly attached R-groups (not needed for generation) |
| `print_proposals` | Display selected proposals |

Optional parameters (where applicable):

| Parameter | Default | Meaning |
|---|---|---|
| `descriptor_changes` | None | Exact delta mapping; alternative to `target` and `delta` |
| `constraints` | None | Additional exact deltas |
| `strict` | False | Fix unspecified supported descriptors at delta zero |
| `max_candidates` | 10 | Return top N matches; None = all, 0 = none |
| `rgroup_pool` | None | Replace the default pool |
| `tiers` | (1, 2, 3) | Nonempty subset of the three edit types |
| `max_cuts` | None | Cap the number of selected sites (not edits); keep unselected groups |
| `shuffle_sites`, `random_seed` | False, None | Optionally shuffle sites, using a local RNG |
| `rank_descriptors` | None | Rank using only these unspecified descriptors; [] disables collateral ranking |
| `diversity` | False | Optional MaxMin selection among exact hits; may favor diversity over locality |
| `return_stats` | False | For `generate_candidates`, return `(records, counters)` |

Legacy `mode` values (`add_hbd`, `remove_hbd`, `add_hba`, `remove_hba`, `add_ar`,
`add_rb`, `remove_rb`, `add_ha`, `remove_ha`) remain available. Do not mix mode,
target/delta and descriptor_changes. `remove_ar` is explicitly unsupported.

### Results and accounting

Each record is a dictionary containing:

| Fields | Meaning |
|---|---|
| `parent_smiles`, `generated_smiles` | Canonical isomeric SMILES (atom-map annotations removed) |
| `parent_features`, `generated_features` | Five counts in HBA, HBD, AR, RotB, HA order |
| `descriptor_deltas` | All five changes, keyed by the short names |
| `site`, `tier`, `edit_type` | Edit provenance |
| `edit_atom_index`, `scaffold_anchor_index`, `removed_parent_atom_indices` | Zero-based indices in the parsed canonical parent |
| `from_fragment`, `to_fragment`, `pool_fragment` | Original R-group (may be None), edited R-group and grafted fragment |
| `parent_scaffold_smiles`, `generated_murcko_scaffold` | Extracted Murcko scaffolds |
| `scaffold_preserved`, `exact_murcko_match` | Core containment/protection and exact scaffold equality, respectively |
| `specified_stereo_preserved`, `unassigned_atom_stereo`, `unassigned_bond_stereo` | Assigned-stereo check and unresolved stereo counts |
| `heavy_atoms_added`, `heavy_atoms_removed`, `bonds_added`, `bonds_removed`, `edit_size` | Operation size |
| `parent_similarity`, `generation_rank`, `attempt_index` | Similarity and enumeration provenance |

Selected records additionally include `requested_changes`, `effective_constraints`,
`collateral_change`, `ranking_collateral_change` and the legacy scalar fields
`target_descriptor`, `requested_delta`, `actual_delta`. For multiple constraints,
use the mapping fields, not just the scalar fields.

With `return_stats=True`, `attempted = rejected + unchanged + duplicate + unique_valid`.
The stats also contain site counts, per-tier attempt/unique counts and a status.
Duplicates are attributed to the first successful edit that generated them.
`generation_rank` is the order of valid unique structures before selection;
`attempt_index` is the corresponding trial index. Neither is a post-filter rank.

## Limitations

- Single-site edits only; no iterative optimization, R-group deletion-to-H,
  scaffold-ring removal, or continuous-descriptor constraints (TPSA, logP, MW).
- No candidates for an empty Murcko scaffold. Salts/mixtures, invalid molecules
  and parents with dummy atoms are rejected. Standardize inputs separately.
- Stereo handling is conservative; enhanced relative stereochemistry and
  non-tetrahedral configurations are outside the supported scope. Edits that
  remove a specified stereo element/reference or make it ambiguous can be rejected.
  Enumerate relevant new stereoisomers separately before docking.
- RDKit validity does not guarantee chemical stability, synthetic accessibility,
  binding affinity or an isolated causal intervention. Other properties can change.
- The limited fragment pool and single-site rules constrain chemical coverage.
  No claim of superiority to CReM, MMPA or generative AI is made by this release.

## Tests and reproducibility

```bash
python -m pytest -q
python examples/descriptor_hypothesis.py
python examples/check_reproduction.py /path/to/generated_smiles.csv --output audit.csv
```

The last command checks old HBD+1 parent/product pairs (columns `parent_smiles`,
`generated_smiles`). It distinguishes exact stereochemical matches, compatible
stereochemical refinements, stereo conflicts and missing structures. Input data
are not bundled. For a general smoke test, see `examples/check_parent_set.py`.

See [CHANGELOG.md](CHANGELOG.md) and [VALIDATION.md](VALIDATION.md). The older
experiment code written for v1.0.3 must be migrated to the public generation and
selection APIs before new benchmarks are run.

## License and citation

MIT license ([LICENSE](LICENSE)). For research use, cite the repository URL and
exact version or commit. A manuscript is in preparation.
