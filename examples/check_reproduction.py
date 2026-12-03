"""Check legacy parent_smiles/generated_smiles pairs without publishing the input data."""
import argparse
import csv
import json
from collections import Counter
from functools import lru_cache

from rdkit import Chem, rdBase
from scaffold_tuner import __version__, count_features, generate_candidates, select_candidates


def canonical(smi, stereo=True):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smi!r}")
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    if not stereo:
        Chem.RemoveStereochemistry(mol)
    return Chem.MolToSmiles(mol, isomericSmiles=True)


@lru_cache(maxsize=None)
def candidates(parent):
    raw = generate_candidates(parent)
    hits = select_candidates(raw, "HBD", 1, max_candidates=None)
    by_graph = {}
    for rank, r in enumerate(hits, 1):
        by_graph.setdefault(canonical(r["generated_smiles"], stereo=False), []).append((rank, r))
    return raw, hits, by_graph


def check(input_path, output_path=None):
    with open(input_path, newline="", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    report, groups = [], {}
    parents, pairs = set(), set()
    for i, row in enumerate(rows, 1):
        parent = canonical(row["parent_smiles"])
        expected = canonical(row["generated_smiles"])
        p = Chem.MolFromSmiles(parent)
        g = Chem.MolFromSmiles(expected)
        pfeat, gfeat = count_features(p), count_features(g)
        hbd, hba = gfeat[1]-pfeat[1], gfeat[0]-pfeat[0]
        if hbd != 1:
            raise ValueError(f"Row {i}: this HBD +1 audit requires HBD delta 1.")
        raw, hits, by_graph = candidates(parent)
        matches = by_graph.get(canonical(expected, stereo=False), [])
        exact = [(rank, r) for rank, r in matches if r["generated_smiles"] == expected]
        compatible = [(rank, r) for rank, r in matches
                      if Chem.MolFromSmiles(r["generated_smiles"]).HasSubstructMatch(g, useChirality=True)]
        # Same stereo-ignored graph is not necessarily the same stereoisomer.
        status = ("exact" if exact else "stereo_compatible" if compatible else
                  "stereo_conflict" if matches else "missing")
        selected = (exact or compatible or matches or [(None, {})])[0]
        rank, record = selected
        group = groups.setdefault(str(hba), Counter())
        group[status] += 1
        parents.add(parent)
        pairs.add((parent, expected))
        report.append(dict(row=i, parent_smiles=row["parent_smiles"],
                           legacy_generated_smiles=row["generated_smiles"], hbd_delta=hbd,
                           hba_delta=hba, status=status,
                           matched_smiles=record.get("generated_smiles", ""),
                           hbd_rank=rank, tier=record.get("tier", ""),
                           parent_candidate_count=len(raw), hbd_candidate_count=len(hits)))
    if output_path and report:
        with open(output_path, "w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=list(report[0]))
            writer.writeheader()
            writer.writerows(report)
    return dict(version=__version__, rdkit=rdBase.rdkitVersion, rows=len(rows),
                parents=len(parents), unique_pairs=len(pairs),
                counts=dict(Counter(r["status"] for r in report)),
                hba_groups={k: dict(v) for k, v in groups.items()},
                raw_candidates=sum(len(candidates(p)[0]) for p in parents),
                hbd_candidates=sum(len(candidates(p)[1]) for p in parents),
                parents_with_hbd_hba_unchanged=sum(any(r["descriptor_deltas"]["HBA"] == 0
                    for r in candidates(p)[1]) for p in parents),
                parents_with_hbd_hba_plus1=sum(any(r["descriptor_deltas"]["HBA"] == 1
                    for r in candidates(p)[1]) for p in parents))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv_path")
    parser.add_argument("--output", help="Optional per-row report CSV")
    args = parser.parse_args()
    summary = check(args.csv_path, args.output)
    print(json.dumps(summary, indent=2))
    if summary["counts"].get("missing", 0) or summary["counts"].get("stereo_conflict", 0):
        raise SystemExit(1)
