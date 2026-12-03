"""Regression and API tests for the v2.1 descriptor-constrained graph engine."""
import random

import pytest
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold

from scaffold_tuner import generate_candidates, select_candidates, propose_structures, count_features
from scaffold_tuner.scaffold_intervention import (
    make_murcko_core_with_rlabels, get_original_rgroups, get_r_labels,
)

BENZANILIDE = 'O=C(Nc1ccccc1)c1ccccc1'
DIMETHYLANILINE = 'CN(C)c1ccccc1'


def canonical(s):
    return Chem.MolToSmiles(Chem.MolFromSmiles(s))


def smiles(records):
    return {r['generated_smiles'] for r in records}


@pytest.fixture(scope='module')
def benzanilide_raw():
    return generate_candidates(BENZANILIDE, return_stats=True)


@pytest.fixture(scope='module')
def dimethyl_raw():
    return generate_candidates(DIMETHYLANILINE)


def test_full_rdkit_descriptor_names_and_constraints(dimethyl_raw):
    records = select_candidates(dimethyl_raw, target='NumHDonors', delta=1,
                                constraints={'NumHAcceptors': 0}, max_candidates=None)
    assert canonical('CNc1ccccc1') in smiles(records)
    for r in records:
        assert r['descriptor_deltas']['HBD'] == 1
        assert r['descriptor_deltas']['HBA'] == 0
        assert r['effective_constraints'] == {'HBD': 1, 'HBA': 0}
    # Unspecified descriptors are not forced to be invariant.
    assert any(r['descriptor_deltas']['AR'] != 0 for r in records)


def test_multiple_changes_and_strict(dimethyl_raw):
    records = select_candidates(dimethyl_raw,
                                descriptor_changes={'HBD': 1, 'HBA': 0},
                                strict=True, max_candidates=None)
    assert canonical('CNc1ccccc1') in smiles(records)
    assert all(r['descriptor_deltas'] == {'HBA': 0, 'HBD': 1, 'AR': 0, 'RotB': 0, 'HA': 0} for r in records)
    assert all(r['collateral_change'] == 0 for r in records)
    both = select_candidates(dimethyl_raw, descriptor_changes={'HBD': 1, 'HA': 1}, strict=True)
    assert all(r['effective_constraints'] == {'HBD': 1, 'HA': 1, 'HBA': 0, 'AR': 0, 'RotB': 0} for r in both)


def test_arbitrary_positive_delta(benzanilide_raw):
    raw, _ = benzanilide_raw
    records = select_candidates(raw, 'NumHAcceptors', 2, max_candidates=None)
    assert records
    assert all(r['actual_delta'] == 2 for r in records)
    # Two aromatic rings can be added in one indolyl edit.
    assert select_candidates(raw, 'AR', 2)


def test_arbitrary_negative_delta():
    raw = generate_candidates('CS(=O)(=O)c1ccccc1', tiers=(1,))
    records = select_candidates(raw, 'NumHAcceptors', -2)
    assert records and all(r['actual_delta'] == -2 for r in records)


def test_new_core_h_positions(benzanilide_raw):
    records, stats = benzanilide_raw
    assert records and {r['tier'] for r in records} == {3}
    assert canonical('N#Cc1ccc(NC(=O)c2ccccc2)cc1') in smiles(records)
    assert stats['attempted_by_tier'][3] > 0
    assert not generate_candidates(BENZANILIDE, tiers=(1, 2))


def test_heteroatom_h_substitution():
    records = propose_structures('c1cc[nH]c1', 'HBD', -1, max_candidates=None)
    assert canonical('Cn1cccc1') in smiles(records)
    assert canonical('Fn1cccc1') not in smiles(records)


def test_aromatic_n_regression():
    records = generate_candidates('Cn1cccc1', tiers=(1,))
    assert canonical('CCn1cccc1') in smiles(records)
    assert records
    parent, scaffold, labeled = make_murcko_core_with_rlabels('Cn1cccc1')
    assert get_r_labels(labeled) == [1]
    assert get_original_rgroups('Cn1cccc1', labeled) == {'R1': 'C[*:1]'}


def test_chiral_core_attachment_retains_orientation():
    records = generate_candidates('C[C@H]1CCCN1', tiers=(1,), rgroup_pool=['[*:1]CC'])
    assert smiles(records) == {canonical('CC[C@H]1CCCN1')}
    assert canonical('CC[C@@H]1CCCN1') not in smiles(records)


def test_chiral_sidechain_preserved_and_not_deleted():
    parent = 'C[C@H](O)c1ccccc1'
    # Replacing the entire sidechain would remove a known stereocenter.
    assert not generate_candidates(parent, tiers=(1,))
    records = generate_candidates(parent, tiers=(3,), rgroup_pool=['[*:1]F'])
    assert records
    q = Chem.MolFromSmiles(parent)
    for r in records:
        m = Chem.MolFromSmiles(r['generated_smiles'])
        assert m.HasSubstructMatch(q, useChirality=True)
        assert len(Chem.FindMolChiralCenters(m, includeUnassigned=False)) == 1


def test_double_bond_stereo_preserved():
    parent = 'C/C=C/c1ccccc1'
    q = Chem.MolFromSmiles(parent)
    records = generate_candidates(parent, tiers=(3,), rgroup_pool=['[*:1]F'])
    assert records
    assert not generate_candidates(parent, tiers=(1,))
    for r in records:
        m = Chem.MolFromSmiles(r['generated_smiles'])
        assert m.HasSubstructMatch(q, useChirality=True)
        assert any(b.GetStereo() == Chem.BondStereo.STEREOE for b in m.GetBonds())


def test_new_stereocenter_is_reported_not_invented():
    records = generate_candidates('CC1CCCCC1', tiers=(3,), rgroup_pool=['[*:1]F'])
    assert any(r['unassigned_atom_stereo'] >= 1 for r in records)
    assert all('@' not in r['generated_smiles'] for r in records)


def test_raw_generation_counts_and_descriptor_roundtrip(benzanilide_raw):
    records, stats = benzanilide_raw
    assert stats['attempted'] == sum(stats[k] for k in ('rejected','unchanged','duplicate','unique_valid'))
    assert stats['attempted'] == sum(stats['attempted_by_tier'].values())
    assert stats['unique_valid'] == len(records) == sum(stats['unique_valid_by_tier'].values())
    assert len(smiles(records)) == len(records)
    assert [r['generation_rank'] for r in records] == list(range(1, len(records)+1))
    parent = Chem.MolFromSmiles(BENZANILIDE)
    core = MurckoScaffold.GetScaffoldForMol(parent)
    for r in records:
        m = Chem.MolFromSmiles(r['generated_smiles'])
        assert m.HasSubstructMatch(core)
        assert r['generated_features'] == count_features(m)
        assert r['parent_features'] == count_features(parent)
        assert r['edit_size'] == sum(r[k] for k in ('heavy_atoms_added','heavy_atoms_removed','bonds_added','bonds_removed'))
        assert r['generated_smiles'] != canonical(BENZANILIDE)
    assert all('requested_delta' not in r for r in records)


def test_select_reuses_identical_raw_set(dimethyl_raw):
    direct = propose_structures(DIMETHYLANILINE, 'HBD', 1, constraints={'HBA': 0}, max_candidates=None)
    reused = select_candidates(dimethyl_raw, 'HBD', 1, constraints={'HBA': 0}, max_candidates=None)
    assert direct == reused
    assert all('requested_changes' not in r for r in dimethyl_raw)


def test_ranking_and_diversity(dimethyl_raw):
    r = select_candidates(dimethyl_raw, 'HBD', 1, max_candidates=None)
    keys = [(x['ranking_collateral_change'], x['edit_size'], -x['parent_similarity'], x['generation_rank']) for x in r]
    assert keys == sorted(keys)
    d = select_candidates(dimethyl_raw, 'HBD', 1, max_candidates=3, diversity=True)
    assert len(d) == 3 and d[0] == r[0] and smiles(d) <= smiles(r)
    assert not select_candidates(dimethyl_raw, 'HBD', 1, max_candidates=0, diversity=True)
    # Disable collateral ranking so locality can be prioritized independently.
    assert all(x['ranking_collateral_change'] == 0 for x in select_candidates(dimethyl_raw, 'HBD', 1, rank_descriptors=[]))


def test_custom_pool():
    r = generate_candidates('c1ccccc1', tiers=(3,), rgroup_pool=['[*:4]O', 'O[*:7]'])
    assert smiles(r) == {canonical('Oc1ccccc1')}
    assert r[0]['pool_fragment'] == 'O[*:1]'


@pytest.mark.parametrize('pool', [[], ['CC'], ['[*:1]C[*:2]'], ['[*:1]=O'], ['[*:1]C.C'], ['[*:1][C@H](F)C'], ['[*:1]/C=C/C'], ['[*:1][O]'], 'C[*:1]'])
def test_invalid_pool(pool):
    with pytest.raises(ValueError):
        generate_candidates('c1ccccc1', rgroup_pool=pool)


def test_max_cuts_retains_untouched_rgroups():
    p = 'Cc1ccc(CC)cc1'
    r = generate_candidates(p, max_cuts=1, tiers=(1,), rgroup_pool=['[*:1]F'])
    assert len(r) == 1
    assert r[0]['generated_smiles'] in {canonical('Fc1ccc(CC)cc1'), canonical('Cc1ccc(F)cc1')}
    _, _, core = make_murcko_core_with_rlabels(p, max_cuts=1)
    assert len(get_r_labels(core)) == 1
    assert len(get_original_rgroups(p, core)) == 1
    assert not generate_candidates(p, max_cuts=0)


def test_seed_does_not_modify_global_random():
    state = random.getstate()
    kwargs = dict(max_cuts=2, shuffle_sites=True, random_seed=42, rgroup_pool=['[*:1]F'])
    a = generate_candidates('Cc1ccc(CC)cc1', **kwargs)
    b = generate_candidates('CCc1ccc(C)cc1', **kwargs)
    assert a == b
    assert random.getstate() == state


@pytest.mark.parametrize('parent', ['', 'bad-smiles', 'CC.[Na+]', '*c1ccccc1'])
def test_invalid_or_disconnected_parent(parent):
    with pytest.raises(ValueError):
        generate_candidates(parent)


def test_no_scaffold_status():
    r, stats = generate_candidates('CCCC', return_stats=True)
    assert r == [] and stats['status'] == 'no_murcko_scaffold'


@pytest.mark.parametrize('kwargs', [
    {'target':'HBD','delta':1.5}, {'target':'HBD','delta':True},
    {'target':'HBD','delta':0}, {'target':'TPSA','delta':1},
    {'target':'HBD','delta':1,'constraints':{'NumHDonors':2}},
    {'descriptor_changes':{'HBD':1,'NumHDonors':2}},
    {'target':'HBD','delta':1,'descriptor_changes':{'HBA':0}},
    {'target':'HBD','delta':1,'max_candidates':-1},
    {'target':'HBD','delta':1,'rank_descriptors':['HBD']},
])
def test_invalid_requests(dimethyl_raw, kwargs):
    with pytest.raises(ValueError):
        select_candidates(dimethyl_raw, **kwargs)


def test_ar_negative_and_unreachable(dimethyl_raw):
    with pytest.raises(NotImplementedError):
        select_candidates(dimethyl_raw, descriptor_changes={'HBD': 1, 'AR': -2})
    assert select_candidates(dimethyl_raw, 'HBD', 99) == []
