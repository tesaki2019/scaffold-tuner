"""One manually curated, literature-informed pool for all descriptor tasks.

References are documentary context, not validated reaction/replacement rules.
The order is stable and influences deterministic enumeration only.
"""

REFERENCES = {'takeuchi2021': {'citation': 'Takeuchi K, Kunimoto R, Bajorath J. Systematic mapping of R-group space '
                              'enables the generation of an R-group replacement system for medicinal '
                              'chemistry. Eur J Med Chem. 2021;225:113771.',
                  'doi': '10.1016/j.ejmech.2021.113771'},
 'kenny2022': {'citation': 'Kenny PW. Hydrogen-Bond Donors in Drug Design. J Med Chem. '
                           '2022;65(21):14261-14275.',
               'doi': '10.1021/acs.jmedchem.2c01147'},
 'ward2014': {'citation': 'Ward SE, Beswick P. What does the aromatic ring number mean for drug design? '
                          'Expert Opin Drug Discov. 2014;9(9):995-1003.',
              'doi': '10.1517/17460441.2014.932346'},
 'pollock2015': {'citation': 'Pollock J, et al. Rational Design of Orthogonal Multipolar Interactions '
                             'with Fluorine in Protein-Ligand Complexes. J Med Chem. '
                             '2015;58(18):7465-7474.',
                 'doi': '10.1021/acs.jmedchem.5b00975'},
 'lovering2009': {'citation': 'Lovering F, Bikker J, Humblet C. Escape from Flatland: Increasing '
                              'Saturation as an Approach to Improving Clinical Success. J Med Chem. '
                              '2009;52(21):6752-6756.',
                  'doi': '10.1021/jm901241e'},
 'veber2002': {'citation': 'Veber DF, et al. Molecular Properties That Influence the Oral '
                           'Bioavailability of Drug Candidates. J Med Chem. 2002;45(12):2615-2623.',
               'doi': '10.1021/jm020017n'}}

# (name, SMILES, evidence level, reference keys, evidence note)
_ROWS = (
    ('amino', '[*:1]N', 'explicit_rgroup_or_replacement', ['takeuchi2021', 'kenny2022'],
        "Amino is named in Takeuchi's preferred replacement discussion; NH2/NH donor motifs are explicitly discussed by Kenny."),
    ('methylamino', '[*:1]NC', 'literature_rationale', ['kenny2022'],
        'N-H donor chemistry is supported, but this exact R-group replacement was not verified in the supplied papers.'),
    ('hydroxy', '[*:1]O', 'explicit_rgroup_or_replacement', ['takeuchi2021', 'kenny2022'],
        "Hydroxyl is named in Takeuchi's preferred replacements and OH donor motifs are explicitly discussed by Kenny."),
    ('2-pyrrolyl', '[*:1]c1ccc[nH]1', 'explicit_motif', ['kenny2022'],
        'Pyrrole is explicitly listed as an H-bond donor motif; not verified as a preferred R-group replacement.'),
    ('indolyl', '[*:1]c1ccc2[nH]ccc2c1', 'explicit_motif', ['kenny2022'],
        'Indole is explicitly listed as an H-bond donor motif; not verified as a preferred R-group replacement.'),
    ('methyl', '[*:1]C', 'explicit_rgroup_or_replacement', ['takeuchi2021'],
        'Methyl is explicitly reported among the most frequent R-groups.'),
    ('ethyl', '[*:1]CC', 'literature_rationale', ['veber2002'],
        'Simple alkyl R-group retained from the prior pool; exact replacement not verified.'),
    ('fluoro', '[*:1]F', 'explicit_rgroup_or_replacement', ['takeuchi2021', 'pollock2015'],
        "Fluorine is named in Takeuchi's replacement hierarchy and directly studied as a substitution by Pollock."),
    ('chloro', '[*:1]Cl', 'explicit_rgroup_or_replacement', ['takeuchi2021'],
        'Chlorine is explicitly named as a preferred replacement for methoxy.'),
    ('isopropyl', '[*:1]C(C)C', 'literature_rationale', ['lovering2009'],
        'Saturated alkyl design rationale is supported; exact replacement not verified.'),
    ('methoxy', '[*:1]OC', 'explicit_rgroup_or_replacement', ['takeuchi2021'],
        'Methoxy is explicitly used as a central R-group in the replacement hierarchy.'),
    ('cyano', '[*:1]C#N', 'literature_rationale', [],
        'Retained from the prior curated pool; exact literature support not verified in the supplied papers.'),
    ('acetyl', '[*:1]C(=O)C', 'literature_rationale', [],
        'Retained from the prior curated pool; exact literature support not verified in the supplied papers.'),
    ('dimethylamino', '[*:1]N(C)C', 'literature_rationale', ['kenny2022'],
        'Amine/H-bond chemistry is supported; exact R-group replacement not verified.'),
    ('methylsulfonyl', '[*:1]S(=O)(=O)C', 'literature_rationale', ['kenny2022'],
        'Sulfonyl/sulfonamide H-bond chemistry is discussed; exact methylsulfonyl replacement not verified.'),
    ('phenyl', '[*:1]c1ccccc1', 'explicit_rgroup_or_replacement', ['takeuchi2021', 'ward2014'],
        'Phenyl is explicitly among the most frequent R-groups; aromatic-ring design is reviewed by Ward & Beswick.'),
    ('pyridyl', '[*:1]c1ccncc1', 'literature_rationale', ['ward2014'],
        'Heteroaromatic design is supported; exact pyridyl replacement not verified in the supplied papers.'),
    ('2-furyl', '[*:1]c1ccco1', 'literature_rationale', ['ward2014'],
        'Heteroaromatic design is supported; exact furyl replacement not verified.'),
    ('2-thienyl', '[*:1]c1cccs1', 'literature_rationale', ['ward2014'],
        'Heteroaromatic design is supported; exact thienyl replacement not verified.'),
    ('n-propyl', '[*:1]CCC', 'literature_rationale', ['veber2002'],
        'Flexible alkyl R-group retained from the prior pool; exact replacement not verified.'),
    ('n-butyl', '[*:1]CCCC', 'literature_rationale', ['veber2002'],
        'Flexible alkyl-chain rationale is consistent with rotatable-bond considerations.'),
    ('methoxymethyl', '[*:1]COC', 'literature_rationale', ['veber2002'],
        'Flexible heteroatom-containing side chain retained from the prior pool; exact replacement not verified.'),
    ('acetonyl', '[*:1]CC(=O)C', 'literature_rationale', ['veber2002'],
        'Flexible carbonyl-containing side chain retained from the prior pool; exact replacement not verified.'),
    ('cyclopropyl', '[*:1]C1CC1', 'literature_rationale', ['lovering2009'],
        'Rigid saturated ring is consistent with saturation/3D design rationale; exact replacement not verified.'),
    ('cyclohexyl', '[*:1]C1CCCCC1', 'literature_rationale', ['lovering2009'],
        'Saturated cycloalkyl design rationale is supported; exact replacement not verified.'),
)

R_GROUP_POOL = [
    dict(id=i, name=name, smiles=smiles, evidence_level=level,
         references=refs, evidence_note=note)
    for i, (name, smiles, level, refs, note) in enumerate(_ROWS, 1)
]
R_GROUP_SMILES = tuple(item["smiles"] for item in R_GROUP_POOL)
R_GROUP_BY_NAME = {item["name"]: item for item in R_GROUP_POOL}
# Historical lookup spelling; the attachment in the unchanged SMILES is at C2.
R_GROUP_BY_NAME["3-pyrrolyl"] = R_GROUP_BY_NAME["2-pyrrolyl"]


def get_rgroup_pool():
    return list(R_GROUP_POOL)


def get_rgroup_smiles():
    return list(R_GROUP_SMILES)


def validate_pool():
    """Validate the documented default pool (custom pools use _chemistry._pool)."""
    required = {"id", "name", "smiles", "evidence_level", "references", "evidence_note"}
    if len(R_GROUP_POOL) != 25:
        raise ValueError("Expected 25 default R-groups.")
    if any(not required <= item.keys() for item in R_GROUP_POOL):
        raise ValueError("Missing R-group metadata.")
    for key in ("name", "smiles"):
        if len({item[key] for item in R_GROUP_POOL}) != len(R_GROUP_POOL):
            raise ValueError(f"Duplicate R-group {key}.")
    return True
