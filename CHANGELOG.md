# Changelog

## 2.1.2

- Pin RDKit to 2025.9.4, the version used for the prior validation, rather than
  automatically installing newer untested releases. Require Python 3.10 or later.
- Document installation in a clean environment and an independent Murcko
  scaffold smoke test after a macOS/Anaconda `bad any cast` report.
- Add a macOS Python 3.11 job to the CI test matrix.
- No change to molecular editing, ranking, descriptor constraints or fragment pool.

## 2.1.1

- Simplified maintenance: one enumeration/filtering API, with RDKit graph editing
  in `_chemistry.py` and compatibility-only R-group inspection in `_rgroups.py`.
  The public v2.1.0 API, result fields and 25 default fragment SMILES are retained.
- Corrected E/Z comparison to use the same mapped reference ligands instead of
  requiring identical CIP labels or stereo-reference indices. Lost or inverted
  assigned geometry is still rejected.
- Corrected the historical 3-pyrrolyl name to 2-pyrrolyl without changing its
  SMILES; the old name remains a lookup alias.
- Removed the unused pandas runtime dependency; package version is defined once.
- Added regression tests for both HBD +1 / HBA 0 pyrrolyl and indolyl products,
  the HBD +1 / HBA +1 amino product, and geometry-preserving imine edits.
- Added an optional CSV reproduction audit, updated documentation, and added a
  GitHub Actions test workflow. No private input CSV is bundled.

## 2.1.0

- Direct graph editing preserves original Murcko-core atom identities and
  conservatively protects specified stereochemistry.
- Added scaffold-H substitution (Tier 3), exact multiple descriptor constraints,
  arbitrary supported integer deltas, full RDKit descriptor aliases and custom pools.
- Separated enumeration and selection; exposed trial counters, provenance and
  locality metrics. Retained optional diversity selection and legacy modes.
- Removed the old descriptor-specific generation paths. AR decrease is explicitly
  unsupported. A valid but unreachable request yields no candidates.
