"""Enumerate scaffold-preserving single-site edits, then select exact deltas."""
from __future__ import annotations

import random
from collections.abc import Mapping

from rdkit import Chem, DataStructs
from rdkit.Chem import Descriptors, Lipinski, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold

from ._chemistry import (
    _integer, _parent, _scaffold, _boundaries, _pool, _can_replace_h,
    _edit, _edited_rgroup, _assigned_stereo_counts, _stereo_summary,
    normalize_fragment_smiles,
)
# Keep previous module-level inspection helpers available to existing notebooks.
from ._rgroups import (
    make_murcko_core_with_rlabels, get_r_labels, get_original_rgroups,
    extract_rgroups_for_smiles, _rgroup_sub_substitutions,
)

# Keep one descriptor definition and a stable feature-vector order.
_DESCRIPTORS = {
    "HBA": Lipinski.NumHAcceptors,
    "HBD": Lipinski.NumHDonors,
    "AR": Descriptors.NumAromaticRings,
    "RotB": Descriptors.NumRotatableBonds,
    "HA": Descriptors.NumHeteroatoms,
}
DESCRIPTOR_NAMES = ["NumHAcceptors", "NumHDonors", "NumAromaticRings",
                    "NumRotatableBonds", "NumHeteroatoms"]
_DESC_INDEX = {name: i for i, name in enumerate(_DESCRIPTORS)}

# Legacy mode strings for backward compatibility
_MODE_MAP: dict[str, tuple[str, int]] = {
    "add_hbd":    ("HBD",  +1),
    "remove_hbd": ("HBD",  -1),
    "add_hba":    ("HBA",  +1),
    "remove_hba": ("HBA",  -1),
    "add_ar":     ("AR",   +1),
    "add_rb":     ("RotB", +1),
    "remove_rb":  ("RotB", -1),
    "add_ha":     ("HA",   +1),
    "remove_ha":  ("HA",   -1),
}


def count_features(mol: Chem.Mol) -> tuple[int, ...]:
    """Return (HBA, HBD, NumAromaticRings, NumRotatableBonds, NumHeteroatoms)."""
    return tuple(count(mol) for count in _DESCRIPTORS.values())

_FPGEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)
_ALIASES = {**{k: k for k in _DESC_INDEX}, **dict(zip(DESCRIPTOR_NAMES, _DESC_INDEX))}


def _descriptor(name):
    if not isinstance(name, str) or name not in _ALIASES:
        raise ValueError(f"Unknown descriptor {name!r}. Use {list(_DESC_INDEX)} or {DESCRIPTOR_NAMES}.")
    return _ALIASES[name]


def generate_candidates(parent_smiles, *, max_cuts=None, shuffle_sites=False,
                        random_seed=None, rgroup_pool=None, tiers=(1, 2, 3),
                        return_stats=False):
    """Enumerate unique valid core-preserving structures before descriptor filtering.

    Tier 1: replace one existing single-attachment R-group.
    Tier 2: replace one C-bound H within an existing R-group with a fragment.
    Tier 3: replace one C/N/O/S-bound H on the parent core with a fragment.
    At heteroatom-H sites in Tier 3, only carbon-root fragments are tried.
    Each candidate is a single edit of the original parent (no iterative edits).
    max_cuts caps attachment sites (existing R-groups or new core-H sites), not
    the number of carbon positions within a selected existing R-group.
    Set tiers=(1,) or (1, 2) for ablation. Return all unique valid candidates;
    return_stats=True returns (records, counters). Counters are attempts, not
    measured wall-clock time. No descriptor target is used during enumeration.
    """
    if max_cuts is not None:
        max_cuts = _integer(max_cuts, "max_cuts", 0)
    if random_seed is not None:
        random_seed = _integer(random_seed, "random_seed")
    tiers = tuple(dict.fromkeys(_integer(t, "tier") for t in tiers))
    if not tiers or not set(tiers) <= {1, 2, 3}:
        raise ValueError("tiers must be a nonempty subset of (1, 2, 3).")
    fragments = _pool(rgroup_pool)
    parent = _parent(parent_smiles)
    core, core_ids = _scaffold(parent)
    parent_smi = Chem.MolToSmiles(parent)
    core_smi = Chem.MolToSmiles(core)
    pfeat = count_features(parent)
    pfp = _FPGEN.GetFingerprint(parent)
    stats = dict(sites_available=0, sites_evaluated=0, attempted=0,
                 rejected=0, unchanged=0, duplicate=0, unique_valid=0,
                 attempted_by_tier={t: 0 for t in tiers},
                 unique_valid_by_tier={t: 0 for t in tiers}, status="ok")
    records = []
    if not core_ids:
        stats["status"] = "no_murcko_scaffold"
        return (records, stats) if return_stats else records
    sites = []
    if 1 in tiers or 2 in tiers:
        sites = [(f"R{i}", a, root, side)
                 for i, (a, root, side, _) in enumerate(_boundaries(parent, core_ids), 1)]
    if 3 in tiers:
        sites += [(f"H{i+1}", i, None, frozenset()) for i in sorted(core_ids)
                  if parent.GetAtomWithIdx(i).GetAtomicNum() in (6, 7, 8, 16)
                  and _can_replace_h(parent.GetAtomWithIdx(i))]
    stats["sites_available"] = len(sites)
    if shuffle_sites:
        random.Random(random_seed).shuffle(sites)
    if max_cuts is not None:
        sites = sites[:max_cuts]
    stats["sites_evaluated"] = len(sites)
    if not sites:
        stats["status"] = "no_eligible_sites"
    seen = set()
    for site, anchor, root, side in sites:
        original_fragment = None
        if root is not None:
            try:
                original_fragment = normalize_fragment_smiles(_edited_rgroup(parent, anchor, root))
            except (ValueError, RuntimeError, StopIteration):
                # Provenance remains recoverable from the canonical parent and
                # edit indices; metadata extraction must not drop valid edits.
                pass
        operations = []
        if root is None:
            operations.append((3, anchor, frozenset(), True, None))
        else:
            if 1 in tiers:
                operations.append((1, anchor, side, False, root))
            if 2 in tiers:
                operations.extend((2, i, frozenset(), True, None) for i in sorted(side)
                                  if parent.GetAtomWithIdx(i).GetAtomicNum() == 6 and _can_replace_h(parent.GetAtomWithIdx(i)))
        for tier, edit_atom, removed, replace_h, replacement_root in operations:
            removed_heavy = sum(parent.GetAtomWithIdx(i).GetAtomicNum() > 1 for i in removed)
            removed_bonds = sum(b.GetBeginAtomIdx() in removed or b.GetEndAtomIdx() in removed
                                for b in parent.GetBonds())
            for pool_smi, frag, dummy, nbr in fragments:
                # Conservative rule for new N/O/S-H sites: allow C-root
                # fragments (e.g. N-alkylation), not N-halogen/N-O/N-N grafts.
                # This is a heuristic, not a synthesis-validity guarantee.
                if (tier == 3 and parent.GetAtomWithIdx(edit_atom).GetAtomicNum() != 6
                        and frag.GetAtomWithIdx(nbr).GetAtomicNum() != 6):
                    continue
                stats["attempted"] += 1
                stats["attempted_by_tier"][tier] += 1
                product = _edit(parent, edit_atom, removed, frag, dummy, nbr, replace_h, replacement_root)
                if product is None or not product.HasSubstructMatch(core):
                    stats["rejected"] += 1
                    continue
                smi = Chem.MolToSmiles(product, isomericSmiles=True)
                if smi == parent_smi:
                    stats["unchanged"] += 1
                    continue
                if smi in seen:
                    stats["duplicate"] += 1
                    continue
                # Use the final serializable molecule for descriptor values.
                final = Chem.MolFromSmiles(smi)
                if (final is None or not final.HasSubstructMatch(core)
                        or _assigned_stereo_counts(final) != _assigned_stereo_counts(product)):
                    stats["rejected"] += 1
                    continue
                gfeat = count_features(final)
                added_heavy = frag.GetNumHeavyAtoms()
                # The pool dummy bond is replaced by a parent-fragment bond.
                added_bonds = frag.GetNumBonds()
                try:
                    to_fragment = (normalize_fragment_smiles(_edited_rgroup(product, anchor, root))
                                   if tier == 2 else pool_smi)
                except (ValueError, RuntimeError, StopIteration):
                    stats["rejected"] += 1
                    continue
                seen.add(smi)
                gen_core_smi = Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(final))
                stats["unique_valid_by_tier"][tier] += 1
                records.append(dict(
                    parent_smiles=parent_smi, generated_smiles=smi,
                    site=site, tier=tier, edit_type={1:"rgroup_replacement",2:"rgroup_h_substitution",3:"core_h_substitution"}[tier],
                    edit_atom_index=edit_atom, scaffold_anchor_index=anchor,
                    from_fragment=original_fragment, to_fragment=to_fragment, pool_fragment=pool_smi,
                    removed_parent_atom_indices=sorted(removed),
                    parent_scaffold_smiles=core_smi, generated_murcko_scaffold=gen_core_smi,
                    scaffold_preserved=True, specified_stereo_preserved=True,
                    exact_murcko_match=core_smi == gen_core_smi,
                    parent_features=pfeat, generated_features=gfeat,
                    descriptor_deltas={k: gfeat[i]-pfeat[i] for k, i in _DESC_INDEX.items()},
                    heavy_atoms_added=added_heavy, heavy_atoms_removed=removed_heavy,
                    bonds_added=added_bonds, bonds_removed=removed_bonds,
                    edit_size=added_heavy+removed_heavy+added_bonds+removed_bonds,
                    parent_similarity=DataStructs.TanimotoSimilarity(pfp, _FPGEN.GetFingerprint(final)),
                    generation_rank=len(records)+1, attempt_index=stats["attempted"],
                    **_stereo_summary(final),
                ))
    stats["unique_valid"] = len(records)
    if not records and stats["status"] == "ok":
        stats["status"] = "no_valid_edits"
    return (records, stats) if return_stats else records

def _changes(mapping, name):
    if mapping is None:
        return {}
    if not isinstance(mapping, Mapping):
        raise ValueError(f"{name} must be a descriptor-to-integer mapping.")
    result = {}
    for key, value in mapping.items():
        key = _descriptor(key)
        value = _integer(value, f"{name}[{key}]")
        if key in result and result[key] != value:
            raise ValueError(f"Conflicting values for {key}.")
        result[key] = value
    return result


def _resolve(target, delta, mode, descriptor_changes, constraints, strict):
    if descriptor_changes is not None:
        if target is not None or delta is not None or mode is not None:
            raise ValueError("Use descriptor_changes OR target/delta OR mode, not both.")
        requested = _changes(descriptor_changes, "descriptor_changes")
    elif mode is not None and target is None:
        if mode == "remove_ar":
            raise NotImplementedError("Aromatic-ring removal is incompatible with this core-retaining workflow.")
        if mode not in _MODE_MAP or delta is not None:
            raise ValueError("Use a supported legacy mode without a separate delta.")
        target, delta = _MODE_MAP[mode]
        requested = {target: delta}
    else:
        if target is None or delta is None or mode is not None:
            raise ValueError("Specify target and delta, descriptor_changes, or a legacy mode.")
        requested = {_descriptor(target): _integer(delta, "delta")}
    for key, val in _changes(constraints, "constraints").items():
        if key in requested and requested[key] != val:
            raise ValueError(f"Conflicting requested change for {key}.")
        requested[key] = val
    if not any(requested.values()):
        raise ValueError("At least one requested descriptor change must be nonzero.")
    if requested.get("AR", 0) < 0:
        raise NotImplementedError("Aromatic-ring removal is incompatible with this core-retaining workflow.")
    effective = dict(requested)
    if strict:
        for key in _DESC_INDEX:
            effective.setdefault(key, 0)
    return requested, effective


def _maxmin_select(candidates, n):
    if n == 0:
        return []
    if len(candidates) <= n:
        return candidates
    fps = [_FPGEN.GetFingerprint(Chem.MolFromSmiles(r["generated_smiles"])) for r in candidates]
    selected, remaining = [0], list(range(1, len(candidates)))
    distances = [1-v for v in DataStructs.BulkTanimotoSimilarity(fps[0], fps)]
    while len(selected) < n and remaining:
        best = max(remaining, key=lambda i: distances[i])
        remaining.remove(best)
        selected.append(best)
        sims = DataStructs.BulkTanimotoSimilarity(fps[best], fps)
        for i in remaining:
            distances[i] = min(distances[i], 1-sims[i])
    return [candidates[i] for i in selected]


def select_candidates(candidates, target=None, delta=None, mode=None, *,
                      descriptor_changes=None, constraints=None, strict=False,
                      max_candidates=10, diversity=False, rank_descriptors=None):
    """Filter/rank the raw records from generate_candidates; reusable per task.

    strict fixes all unspecified descriptors to zero change. Explicit requests
    (including multiple nonzero changes) take precedence. rank_descriptors
    optionally selects the unspecified descriptors contributing to ranking.
    The default ranks by total collateral change, edit size, parent similarity,
    then generation order. MaxMin is an optional alternative selection step.
    """
    requested, effective = _resolve(target, delta, mode, descriptor_changes, constraints, strict)
    if max_candidates is not None:
        max_candidates = _integer(max_candidates, "max_candidates", 0)
    if rank_descriptors is None:
        ranked_on = [k for k in _DESC_INDEX if k not in requested]
    else:
        if isinstance(rank_descriptors, str):
            raise ValueError("rank_descriptors must be an iterable of descriptor names.")
        ranked_on = list(dict.fromkeys(_descriptor(k) for k in rank_descriptors))
        if any(k in requested for k in ranked_on):
            raise ValueError("rank_descriptors must contain only unspecified descriptors.")
    if max_candidates == 0:
        return []
    # Legacy scalar fields refer to the explicitly supplied target, or the
    # first nonzero descriptor in a multi-target request. All constraints are
    # always represented in requested_changes and effective_constraints.
    primary = _descriptor(target) if target is not None else next(k for k, v in requested.items() if v)
    result = []
    for r in candidates:
        changes = r["descriptor_deltas"]
        if any(changes[k] != v for k, v in effective.items()):
            continue
        record = dict(r)
        record.update(target_descriptor=primary, requested_delta=requested[primary], actual_delta=changes[primary],
                      requested_changes=dict(requested), effective_constraints=dict(effective),
                      collateral_change=sum(abs(changes[k]) for k in _DESC_INDEX if k not in requested),
                      ranking_collateral_change=sum(abs(changes[k]) for k in ranked_on))
        result.append(record)
    result.sort(key=lambda r: (r["ranking_collateral_change"], r["edit_size"], -r["parent_similarity"], r["generation_rank"]))
    if max_candidates is None:
        return result
    return _maxmin_select(result, max_candidates) if diversity else result[:max_candidates]


def propose_structures(parent_smiles, target=None, delta=None, mode=None,
                       max_cuts=None, max_candidates=10, shuffle_sites=False,
                       random_seed=None, strict=False, diversity=False, *,
                       constraints=None, descriptor_changes=None, rank_descriptors=None,
                       rgroup_pool=None, tiers=(1, 2, 3)):
    """Propose single-site edits satisfying exact whole-molecule descriptor changes.

    Backward compatible with target/delta and legacy mode. New keyword options:
    constraints={"HBA": 0}, descriptor_changes={"HBD": 1, "HBA": 0},
    rank_descriptors, rgroup_pool, tiers. All integer deltas are accepted
    except negative aromatic-ring changes. Unreachable requests return [].
    max_candidates=None returns all matching unique candidates.
    """
    _resolve(target, delta, mode, descriptor_changes, constraints, strict)
    if max_candidates is not None:
        _integer(max_candidates, "max_candidates", 0)
    candidates = generate_candidates(parent_smiles, max_cuts=max_cuts,
                                     shuffle_sites=shuffle_sites, random_seed=random_seed,
                                     rgroup_pool=rgroup_pool, tiers=tiers)
    return select_candidates(candidates, target, delta, mode, descriptor_changes=descriptor_changes,
                             constraints=constraints, strict=strict, max_candidates=max_candidates,
                             diversity=diversity, rank_descriptors=rank_descriptors)


def print_proposals(results):
    """Print the selected structures and their confirmed descriptor deltas."""
    if not results:
        print("No valid candidates found.")
        return
    for i, r in enumerate(results, 1):
        print(f"=== Candidate {i} ===")
        print(f"requested: {r['requested_changes']}  actual: {r['descriptor_deltas']}")
        print(f"site: {r['site']}  tier: {r['tier']}  edit_size: {r['edit_size']}")
        print(f"collateral: {r['collateral_change']}  scaffold_preserved: {r['scaffold_preserved']}")
        print(f"to_fragment: {r['to_fragment']}")
        print(f"parent:    {r['parent_smiles']}")
        print(f"generated: {r['generated_smiles']}\n")


def get_version():
    """Return the package version (legacy helper)."""
    from . import __version__
    return __version__
