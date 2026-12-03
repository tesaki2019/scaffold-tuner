"""Internal RDKit graph operations. No descriptor-specific generation rules."""
from __future__ import annotations

from collections.abc import Mapping
from numbers import Integral

from rdkit import Chem, rdBase
from rdkit.Chem.Scaffolds import MurckoScaffold

from .rgroup_pool import R_GROUP_SMILES

_ORIGIN = "_st_origin"
_TETRA = (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
_TRANS = (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOTRANS)
_CIS = (Chem.BondStereo.STEREOZ, Chem.BondStereo.STEREOCIS)
_UNSPECIFIED = (Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY)

def _integer(value, name, minimum=None):
    if isinstance(value, bool) or not isinstance(value, Integral):
        raise ValueError(f"{name} must be an integer.")
    value = int(value)
    if minimum is not None and value < minimum:
        raise ValueError(f"{name} must be >= {minimum}.")
    return value

def _parent(parent_smiles, canonical=True):
    mol = Chem.MolFromSmiles(parent_smiles) if isinstance(parent_smiles, str) else None
    if mol is None or mol.GetNumAtoms() == 0:
        raise ValueError("Invalid or empty parent SMILES.")
    if len(Chem.GetMolFrags(mol)) != 1 or any(a.GetAtomicNum() == 0 for a in mol.GetAtoms()):
        raise ValueError("Use one connected parent molecule without dummy atoms; standardize salts separately.")
    if mol.GetStereoGroups():
        raise ValueError("Enhanced relative/OR/AND stereochemistry is not supported by the SMILES output format.")
    # Atom maps are annotations, not molecular identity. Canonical order makes
    # site indices and seeded sampling reproducible for equivalent SMILES.
    for a in mol.GetAtoms():
        a.SetAtomMapNum(0)
    if canonical:
        mol = Chem.MolFromSmiles(Chem.MolToSmiles(mol, isomericSmiles=True))
    for a in mol.GetAtoms():
        a.SetIntProp(_ORIGIN, a.GetIdx())
    return mol


def _scaffold(parent):
    core = MurckoScaffold.GetScaffoldForMol(parent)
    # RDKit preserves atom properties when extracting the scaffold. Do not use
    # an arbitrary symmetry-related substructure match to identify edit sites.
    if any(not a.HasProp(_ORIGIN) for a in core.GetAtoms()):
        raise RuntimeError("RDKit did not preserve atom identities in Murcko extraction.")
    ids = {a.GetIntProp(_ORIGIN) for a in core.GetAtoms()}
    return core, ids


def _boundaries(parent, ids):
    result = []
    for bond in parent.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if (a in ids) == (b in ids):
            continue
        anchor, root = (a, b) if a in ids else (b, a)
        # Traverse only outside the core. A component with >1 core attachment
        # is not a single R-group and is not eligible for replacement.
        side, todo = set(), [root]
        while todo:
            i = todo.pop()
            if i in side or i in ids:
                continue
            side.add(i)
            todo.extend(n.GetIdx() for n in parent.GetAtomWithIdx(i).GetNeighbors())
        crossings = [(i, n.GetIdx()) for i in side for n in parent.GetAtomWithIdx(i).GetNeighbors()
                     if n.GetIdx() in ids]
        if len(crossings) == 1 and bond.GetBondType() == Chem.BondType.SINGLE:
            result.append((anchor, root, frozenset(side), bond.GetIdx()))
    return sorted(result, key=lambda x: (x[0], x[1]))


def _cut_fragments(mol, bond_ids):
    cut = Chem.FragmentOnBonds(mol, bond_ids, addDummies=True,
                              dummyLabels=[(i, i) for i in range(1, len(bond_ids)+1)])
    for a in cut.GetAtoms():
        if a.GetAtomicNum() == 0:
            a.SetAtomMapNum(a.GetIsotope())
            a.SetIsotope(0)
    return Chem.GetMolFrags(cut, asMols=True, sanitizeFrags=True)


def _origins(mol):
    return {a.GetIntProp(_ORIGIN): a.GetIdx() for a in mol.GetAtoms() if a.HasProp(_ORIGIN)}


def normalize_fragment_smiles(smi: str) -> str:
    """Canonicalize a fragment SMILES; normalize the attachment dummy to [*:1]."""
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return smi
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 0:
            atom.SetAtomMapNum(1)
    return Chem.MolToSmiles(mol)


def _pool(rgroup_pool):
    if rgroup_pool is None:
        rgroup_pool = R_GROUP_SMILES
    if isinstance(rgroup_pool, (str, bytes, Mapping)) or not hasattr(rgroup_pool, "__iter__"):
        raise ValueError("rgroup_pool must be an iterable of single-attachment fragment SMILES.")
    result, seen = [], set()
    for smi in rgroup_pool:
        m = Chem.MolFromSmiles(smi) if isinstance(smi, str) else None
        if m is None or len(Chem.GetMolFrags(m)) != 1:
            raise ValueError(f"Invalid or disconnected fragment: {smi!r}")
        # Custom stereodefined fragments need independent stereochemical
        # attachment rules; reject rather than silently alter a specified isomer.
        if (m.GetStereoGroups() or any(a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for a in m.GetAtoms())
                or any(b.GetStereo() != Chem.BondStereo.STEREONONE for b in m.GetBonds())):
            raise ValueError(f"Stereodefined custom fragments are not supported: {smi!r}")
        if any(a.GetNumRadicalElectrons() for a in m.GetAtoms()):
            raise ValueError(f"Radical fragments are not supported: {smi!r}")
        ds = [a for a in m.GetAtoms() if a.GetAtomicNum() == 0]
        if len(ds) != 1 or ds[0].GetDegree() != 1 or ds[0].GetIsotope() or ds[0].GetFormalCharge():
            raise ValueError(f"Fragment requires one neutral, singly attached dummy: {smi!r}")
        d = ds[0].GetIdx()
        n = ds[0].GetNeighbors()[0].GetIdx()
        if m.GetBondBetweenAtoms(d, n).GetBondType() != Chem.BondType.SINGLE or m.GetAtomWithIdx(n).GetAtomicNum() <= 1:
            raise ValueError(f"Fragment requires a single bond to a heavy atom: {smi!r}")
        for a in m.GetAtoms():
            a.SetAtomMapNum(1 if a.GetIdx() == d else 0)
        canonical = Chem.MolToSmiles(m)
        if canonical not in seen:
            seen.add(canonical)
            result.append((canonical, m, d, n))
    if not result:
        raise ValueError("rgroup_pool must contain at least one fragment.")
    return result


def _can_replace_h(atom):
    # Do not silently replace isotope-labeled explicit H or change a specified
    # stereocenter by H substitution. Newly created stereo is left unspecified.
    return (atom.GetTotalNumHs() > 0
            and not any(n.GetAtomicNum() == 1 for n in atom.GetNeighbors())
            and atom.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED
            and not atom.GetNumRadicalElectrons())


def _atom_signature(a):
    return (a.GetAtomicNum(), a.GetIsotope(), a.GetFormalCharge(), a.GetIsAromatic(), a.GetNumRadicalElectrons())


def _neighbor_ids(atom):
    return [n.GetIntProp(_ORIGIN) if n.HasProp(_ORIGIN) else None for n in atom.GetNeighbors()]


def _parity(old, new):
    if len(old) != len(new) or len(set(old)) != len(old) or set(old) != set(new):
        return None
    perm = [old.index(x) for x in new]
    return sum(perm[i] > perm[j] for i in range(len(perm)) for j in range(i+1, len(perm))) % 2


def _bond_geometry(bond, ids, product):
    """Compare the same retained reference ligands, not E/Z (CIP) labels.

    An E/Z designation can flip when one endpoint changes its highest-priority
    ligand. Switching the reference ligand at one end flips cis/trans; switching
    both leaves it unchanged. Reject lost ligands and unassignable stereo.
    """
    a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
    if a not in ids or b not in ids:
        return False
    new = product.GetBondBetweenAtoms(ids[a], ids[b])
    if new is None or new.GetStereo() not in _TRANS + _CIS:
        return False
    refs = list(bond.GetStereoAtoms())
    if len(refs) != 2 or any(r not in ids for r in refs):
        return False
    old_refs = [ids[r] for r in refs]
    new_refs = list(new.GetStereoAtoms())
    if len(new_refs) != 2:
        return False
    if new.GetBeginAtomIdx() != ids[a]:
        new_refs.reverse()
    switches = 0
    for end, other, old_ref, new_ref in zip((ids[a], ids[b]), (ids[b], ids[a]), old_refs, new_refs):
        ligands = {n.GetIdx() for n in product.GetAtomWithIdx(end).GetNeighbors()} - {other}
        if old_ref not in ligands or new_ref not in ligands or len(ligands) > 2:
            return False
        switches += old_ref != new_ref
    same_reference_geometry = (bond.GetStereo() in _TRANS) == (new.GetStereo() in _TRANS)
    return same_reference_geometry == (switches % 2 == 0)


def _stereo_ok(parent, product, anchor, replacement_root, fragment_root):
    """Protect assigned tetrahedral and double-bond geometry by atom identity."""
    ids = _origins(product)
    for atom in parent.GetAtoms():
        tag = atom.GetChiralTag()
        if tag == Chem.ChiralType.CHI_UNSPECIFIED:
            continue
        i = atom.GetIntProp(_ORIGIN)
        if i not in ids or tag not in _TETRA:
            return False
        edited = product.GetAtomWithIdx(ids[i])
        old = _neighbor_ids(atom)
        if i == anchor and replacement_root is not None:
            old = [fragment_root if n == replacement_root else n for n in old]
        parity = _parity(old, _neighbor_ids(edited))
        if (parity is None or edited.GetChiralTag() not in _TETRA
                or (tag != edited.GetChiralTag()) != bool(parity)):
            return False
    return all(b.GetStereo() in _UNSPECIFIED or (
        b.GetStereo() in _TRANS + _CIS and _bond_geometry(b, ids, product)
    ) for b in parent.GetBonds())


def _edit(parent, anchor, removed, frag, dummy, nbr, replace_h, replacement_root=None):
    removed = set(removed)
    # New fragment atom identities are negative and distinct from the parent's.
    f = Chem.Mol(frag)
    for atom in f.GetAtoms():
        atom.SetIntProp(_ORIGIN, -1-atom.GetIdx())
        # Dummy-map numbers should not leak into output.
        atom.SetAtomMapNum(0)
    frag_root = -1-nbr
    with rdBase.BlockLogs():
        try:
            combined = Chem.RWMol(Chem.CombineMols(parent, f))
            offset = parent.GetNumAtoms()
            a = combined.GetAtomWithIdx(anchor)
            if replace_h and a.GetNumExplicitHs():
                a.SetNumExplicitHs(a.GetNumExplicitHs()-1)
            combined.AddBond(anchor, offset+nbr, Chem.BondType.SINGLE)
            if replacement_root is not None and a.GetChiralTag() in _TETRA:
                old = [n.GetIdx() for n in parent.GetAtomWithIdx(anchor).GetNeighbors()]
                if (len(old)-1-old.index(replacement_root)) % 2:
                    a.InvertChirality()
            for i in sorted(removed | {offset+dummy}, reverse=True):
                combined.RemoveAtom(i)
            product = combined.GetMol()
            Chem.SanitizeMol(product)
            Chem.AssignStereochemistry(product, cleanIt=True, force=True)
            ids = _origins(product)
            retained = set(range(parent.GetNumAtoms())) - removed
            if {i for i in ids if i >= 0} != retained:
                return None
            if any(_atom_signature(parent.GetAtomWithIdx(i)) != _atom_signature(product.GetAtomWithIdx(ids[i]))
                   for i in retained):
                return None
            if not _stereo_ok(parent, product, anchor, replacement_root, frag_root):
                return None
            # Verify every retained parent bond, not merely scaffold containment.
            for b in parent.GetBonds():
                i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
                if i in removed or j in removed:
                    continue
                new = product.GetBondBetweenAtoms(ids[i], ids[j])
                if new is None or new.GetBondType() != b.GetBondType() or new.GetIsAromatic() != b.GetIsAromatic():
                    return None
            return product
        except (ValueError, RuntimeError):
            return None


def _edited_rgroup(product, anchor, root):
    ids = _origins(product)
    bond = product.GetBondBetweenAtoms(ids[anchor], ids[root])
    parts = _cut_fragments(product, [bond.GetIdx()])
    return Chem.MolToSmiles(next(m for m in parts if root in _origins(m)))


def _assigned_stereo_counts(mol):
    return (sum(a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for a in mol.GetAtoms()),
            sum(b.GetStereo() not in (Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY)
                for b in mol.GetBonds()))


def _stereo_summary(mol):
    unassigned = [s for s in Chem.FindPotentialStereo(mol) if s.specified == Chem.StereoSpecified.Unspecified]
    return {
        "unassigned_atom_stereo": sum(s.type == Chem.StereoType.Atom_Tetrahedral for s in unassigned),
        "unassigned_bond_stereo": sum(s.type == Chem.StereoType.Bond_Double for s in unassigned),
    }
