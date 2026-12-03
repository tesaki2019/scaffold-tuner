"""R-group inspection and compatibility helpers (not used for generation)."""
from __future__ import annotations

import json
from typing import Optional

from rdkit import Chem
from rdkit.Chem import rdRGroupDecomposition

from ._chemistry import (
    _ORIGIN, _parent, _scaffold, _boundaries, _integer, _cut_fragments,
    _origins, _pool, _can_replace_h, _edit, normalize_fragment_smiles,
)

def make_murcko_core_with_rlabels(parent_smiles, max_cuts=None):
    """Compatibility helper: label selected *existing* R-group boundaries.

    With max_cuts, the unselected side chains remain attached to the labeled
    core; they must not disappear during reconstruction. The enumeration API
    also supports new H sites and does not depend on this helper.
    """
    parent = _parent(parent_smiles, canonical=False)
    core, ids = _scaffold(parent)
    boundaries = _boundaries(parent, ids)
    if max_cuts is not None:
        boundaries = boundaries[:_integer(max_cuts, "max_cuts", 0)]
    if not boundaries:
        return parent, core, Chem.Mol(parent) if ids else core
    parts = _cut_fragments(parent, [b[3] for b in boundaries])
    labeled = next(m for m in parts if ids <= set(_origins(m)))
    rgroups = {}
    for m in parts:
        if m is labeled:
            continue
        labels = get_r_labels(m)
        if len(labels) == 1:
            rgroups[f"R{labels[0]}"] = Chem.MolToSmiles(m)
    labeled.SetProp("_st_rgroups", json.dumps(rgroups))
    labeled.SetProp("_st_parent", Chem.MolToSmiles(parent))
    return parent, core, labeled

def get_r_labels(core_mol: Chem.Mol) -> list[int]:
    """Return sorted attachment-site map numbers from the labeled core."""
    return sorted({
        atom.GetAtomMapNum()
        for atom in core_mol.GetAtoms()
        if atom.GetAtomicNum() == 0 and atom.GetAtomMapNum() > 0
    })


def get_original_rgroups(
    parent_smiles: str,
    core_with_labels: Chem.Mol,
) -> dict[str, str]:
    """Return {"R1": SMILES, "R2": SMILES, ...} for each attachment site."""
    parent_mol = _parent(parent_smiles, canonical=False)
    if core_with_labels.HasProp("_st_rgroups"):
        if core_with_labels.GetProp("_st_parent") != Chem.MolToSmiles(parent_mol):
            raise ValueError("Labeled core was generated for a different parent.")
        return json.loads(core_with_labels.GetProp("_st_rgroups"))
    if not get_r_labels(core_with_labels):
        return {}
    params = rdRGroupDecomposition.RGroupDecompositionParameters()
    params.labels = rdRGroupDecomposition.RGroupLabels.AtomMapLabels
    params.rgroupLabelling = rdRGroupDecomposition.RGroupLabelling.AtomMap
    params.onlyMatchAtRGroups = True

    rgd = rdRGroupDecomposition.RGroupDecomposition(core_with_labels, params)
    if rgd.Add(parent_mol) < 0:
        raise ValueError("RGroupDecomposition.Add() failed.")
    if not rgd.Process():
        raise RuntimeError("RGroupDecomposition.Process() failed.")

    rows = rgd.GetRGroupsAsRows()
    if not rows:
        raise RuntimeError("No R-group decomposition result.")

    return {
        key: Chem.MolToSmiles(mol)
        for key, mol in rows[0].items()
        if key != "Core" and mol is not None
    }

def _rgroup_sub_substitutions(rgroup_smi, pool):
    """Return unique C-H substitutions of a labeled R-group (legacy helper)."""
    mol = Chem.MolFromSmiles(rgroup_smi)
    if mol is None:
        return []
    for atom in mol.GetAtoms():
        atom.SetIntProp(_ORIGIN, atom.GetIdx())
    fragments = _pool(pool)
    seen = {}
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 6 or not _can_replace_h(atom):
            continue
        for _, frag, dummy, nbr in fragments:
            edited = _edit(mol, atom.GetIdx(), (), frag, dummy, nbr, True)
            if edited is not None:
                seen[Chem.MolToSmiles(edited)] = None
    return list(seen)

def extract_rgroups_for_smiles(
    parent_smiles: str,
    max_cuts: Optional[int] = None,
) -> list[str] | None:
    """
    Extract and normalize the R-group SMILES for a parent molecule.

    Returns a list of normalized R-group SMILES (attachment dummy = [*:1]),
    or None if extraction fails for any reason.
    """
    try:
        _, _, core = make_murcko_core_with_rlabels(parent_smiles, max_cuts=max_cuts)
        rgroups    = get_original_rgroups(parent_smiles, core)
    except Exception:
        return None
    if not rgroups:
        return None
    return [normalize_fragment_smiles(smi) for smi in rgroups.values()]
