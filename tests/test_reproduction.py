"""Regressions for the representative hypotheses and stereo-reference changes."""
import pytest
from rdkit import Chem

from scaffold_tuner import generate_candidates, select_candidates
from scaffold_tuner._chemistry import _parent, _origins, _pool, _edit, _bond_geometry
from scaffold_tuner.rgroup_pool import R_GROUP_BY_NAME


@pytest.fixture(scope="module")
def hypothesis_candidates():
    # Parent and pyrrole/amino examples already present in the original tests.
    return generate_candidates("NCC(=O)Nc1ccc(Cl)cc1C(=O)c1ccc[nH]1")


@pytest.mark.parametrize("fragment", ["c1ccc[nH]1", "c1ccc2[nH]ccc2c1"])
def test_both_donor_only_hypotheses(hypothesis_candidates, fragment):
    expected = Chem.MolToSmiles(Chem.MolFromSmiles(
        "NC(C(=O)Nc1ccc(Cl)cc1C(=O)c1ccc[nH]1)" + fragment))
    hits = select_candidates(hypothesis_candidates, "HBD", 1,
                             constraints={"HBA": 0}, max_candidates=None)
    record = next(r for r in hits if r["generated_smiles"] == expected)
    assert record["tier"] == 2
    assert record["descriptor_deltas"]["HBD"] == 1
    assert record["descriptor_deltas"]["HBA"] == 0
    assert record["scaffold_preserved"]
    assert record["unassigned_atom_stereo"] >= 1


def test_donor_acceptor_hypothesis(hypothesis_candidates):
    expected = Chem.MolToSmiles(Chem.MolFromSmiles(
        "NC(N)C(=O)Nc1ccc(Cl)cc1C(=O)c1ccc[nH]1"))
    hits = select_candidates(hypothesis_candidates, "HBD", 1,
                             constraints={"HBA": 1}, max_candidates=None)
    assert expected in {r["generated_smiles"] for r in hits}


@pytest.mark.parametrize("fragment,product", [
    ("[*:1]N", r"CN/N=C(\N)c1ccccc1"),
    ("[*:1]NC", r"CN/N=C(\NC)c1ccccc1"),
    ("[*:1]O", r"CN/N=C(\O)c1ccccc1"),
    ("[*:1]c1ccc[nH]1", r"CN/N=C(/c1ccccc1)c1ccc[nH]1"),
])
def test_imine_substitution_preserves_geometry(fragment, product):
    records = generate_candidates("CN/N=C/c1ccccc1", tiers=(2,), rgroup_pool=[fragment])
    expected = Chem.MolToSmiles(Chem.MolFromSmiles(product))
    assert expected in {r["generated_smiles"] for r in records}


def test_reference_switch_allowed_but_geometry_inversion_rejected():
    parent = _parent("CN/N=C/c1ccccc1")
    bond = next(b for b in parent.GetBonds() if b.GetStereo() == Chem.BondStereo.STEREOE)
    anchor = next(a.GetIdx() for a in (bond.GetBeginAtom(), bond.GetEndAtom())
                  if a.GetAtomicNum() == 6)
    _, frag, dummy, neighbor = _pool(["[*:1]N"])[0]
    edited = _edit(parent, anchor, (), frag, dummy, neighbor, True)
    assert edited is not None
    ids = _origins(edited)
    new = edited.GetBondBetweenAtoms(ids[bond.GetBeginAtomIdx()], ids[bond.GetEndAtomIdx()])
    assert new.GetStereo() == Chem.BondStereo.STEREOZ
    assert _bond_geometry(bond, ids, edited)
    new.SetStereo(Chem.BondStereo.STEREOE)
    assert not _bond_geometry(bond, ids, edited)


def test_pyrrolyl_name_matches_attachment_position():
    entry = R_GROUP_BY_NAME["2-pyrrolyl"]
    mol = Chem.MolFromSmiles(entry["smiles"])
    dummy = next(a for a in mol.GetAtoms() if a.GetAtomicNum() == 0)
    assert any(n.GetAtomicNum() == 7 for n in dummy.GetNeighbors()[0].GetNeighbors())
    assert R_GROUP_BY_NAME["3-pyrrolyl"] is entry  # historical lookup alias
