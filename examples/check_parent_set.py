"""Optional smoke test on a user-supplied parent CSV (not a comparative benchmark)."""
import argparse
import csv
import json
import random
import time
from collections import Counter

from rdkit import Chem, rdBase
from rdkit.Chem.Scaffolds import MurckoScaffold
from scaffold_tuner import __version__, count_features, generate_candidates, select_candidates


def stereo_counts(m):
    return (sum(a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for a in m.GetAtoms()),
            sum(b.GetStereo() not in (Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY) for b in m.GetBonds()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('csv_path')
    parser.add_argument('--smiles-column', default='smiles')
    parser.add_argument('--sample', type=int, default=20)
    parser.add_argument('--seed', type=int, default=42)
    args = parser.parse_args()
    with open(args.csv_path, encoding='utf-8-sig', newline='') as f:
        rows = list(csv.DictReader(f))
    rows = random.Random(args.seed).sample(rows, min(args.sample, len(rows)))
    result, failures = Counter(), []
    start = time.perf_counter()
    for row in rows:
        s = row[args.smiles_column]
        result['sampled_parents'] += 1
        parent = Chem.MolFromSmiles(s)
        if parent is None or parent.GetNumAtoms() == 0 or len(Chem.GetMolFrags(parent)) != 1:
            result['invalid_or_multicomponent_skipped'] += 1
            continue
        try:
            records, stats = generate_candidates(s, return_stats=True)
            result['evaluated_parents'] += 1
            result['attempts'] += stats['attempted']
            result['unique_valid_candidates'] += len(records)
            result[f"status_{stats['status']}"] += 1
            result['parents_with_candidates'] += bool(records)
            assert stats['attempted'] == sum(stats[k] for k in ('rejected','unchanged','duplicate','unique_valid'))
            assert len(records) == len({r['generated_smiles'] for r in records})
            core = MurckoScaffold.GetScaffoldForMol(parent)
            pfeat = count_features(parent)
            pstereo = stereo_counts(parent)
            for r in records:
                m = Chem.MolFromSmiles(r['generated_smiles'])
                assert m is not None and m.HasSubstructMatch(core)
                assert r['generated_features'] == count_features(m) and r['parent_features'] == pfeat
                # Count check only; orientation is tested separately by pytest.
                assert stereo_counts(m) == pstereo
            selected = select_candidates(records, 'HBD', 1, constraints={'HBA':0}, max_candidates=None)
            assert all(r['descriptor_deltas']['HBD'] == 1 and r['descriptor_deltas']['HBA'] == 0 for r in selected)
            result['parents_with_hbd_plus1_hba_unchanged'] += bool(selected)
        except Exception as e:
            failures.append({'id':row.get('chembl_id'), 'smiles':s, 'error':repr(e)})
    print(json.dumps({'version':__version__, 'rdkit':rdBase.rdkitVersion, 'seed':args.seed,
                      'counts':dict(result), 'failures':failures,
                      'elapsed_seconds':round(time.perf_counter()-start, 2)}, indent=2))
    if failures:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
