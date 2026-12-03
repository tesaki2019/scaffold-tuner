"""Example: generate once, then compare exact descriptor-change conditions."""
from scaffold_tuner import generate_candidates, select_candidates, print_proposals

parent = 'CN(C)c1ccccc1'
raw, stats = generate_candidates(parent, return_stats=True)
print('Enumeration:', stats)
for label, changes in [
    ('HBD +1, HBA unchanged', {'HBD': 1, 'HBA': 0}),
    ('HBD +1, HBA +1', {'HBD': 1, 'HBA': 1}),
    ('HBA +2', {'HBA': 2}),
]:
    hits = select_candidates(raw, descriptor_changes=changes, max_candidates=None)
    print(f'\n{label}: {len(hits)} unique candidates')
    print_proposals(hits[:2])
# These are molecular hypotheses; score them independently with docking/QSAR.
