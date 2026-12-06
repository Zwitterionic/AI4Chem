"""Elicit label-free substrate-pair and reagent properties from the frozen Astra model."""

from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256

from . import astra


PATHWAYS = {
    'carbodiimide': 'Carbodiimide activation through an O-acylisourea before direct transfer or additive capture.',
    'uronium': 'Uronium or guanidinium coupling activation, including fluoroformamidinium reagents.',
    'phosphonium': 'Phosphonium or related P-mediated carboxyl activation.',
    'activated_ester': 'Acyl transfer through an activated ester such as OBt, OAt, Oxyma, NHS or pentafluorophenyl.',
    'acyl_halide': 'Acid halide or acyl-pyridinium-like electrophilic transfer.',
    'mixed_anhydride': 'Acyl transfer through a mixed anhydride or chloroformate activation.',
    'imidazole': 'Acyl imidazole route, e.g. CDI.',
    'triazine': 'Triazine-mediated activation such as DMT-MM or a chlorotriazine.',
}
CONDITION_TRAITS = {
    'activation_strength': 'Effective electrophilicity of the acyl donor this recipe would produce.',
    'persistence': 'How long the activated acyl donor is likely to persist in typical amide coupling.',
    'base_strength': 'Effective ability of the recipe to free a protonated amine, accounting for acid or salt counterions.',
    'base_nucleophilicity': 'Propensity of a basic or catalytic component to attack the acyl intermediate.',
    'side_pathway': 'Propensity for unproductive donor rearrangement, trapping or competing activation before aminolysis.',
    'steric_tolerance': 'Expected aptitude of the activation system for a hindered or electronically weak external amine.',
}
PAIR_TRAITS = {
    'aminolysis': 'Intrinsic ease of aminolysis by this particular nitrogen at this activated acid.',
    'acid_base_trapping': 'Likelihood that acid-base equilibria limit free nucleophile in this pair.',
    'steric_mismatch': 'Extent to which both partners together obstruct the approach required for aminolysis.',
    'competitive_acylation': 'Likelihood that another group on either partner intercepts an activated species.',
    'activation_sensitivity': 'Expected sensitivity to switching the chemical activation mechanism.',
}


def pair_key(amine, acid):
    return 'p_' + sha256(astra.compact([amine, acid]).encode()).hexdigest()[:20]


def condition_key(recipe):
    return 'c_' + sha256(recipe.encode()).hexdigest()[:20]


def structures(groups, kind):
    if kind == 'conditions':
        return {condition_key(r['condition_smiles']): r['condition_smiles'] for rows in groups.values() for r in rows}
    if kind != 'pairs':
        raise ValueError(kind)
    return {pair_key(r['amine_smiles'], r['acid_smiles']): [r['amine_smiles'], r['acid_smiles']]
            for rows in groups.values() for r in rows[:1]}


def estimate(groups, kind, archive, cache, workers=6):
    items = structures(groups, kind)
    missing = sorted(items.keys() - archive.keys())
    if kind == 'conditions':
        instructions = ('Analyze each recipe for ordinary acid-amine coupling, interpreting all dot-separated SMILES together. '
                        'For each named pathway give its qualitative participation or relevance on a 0-100 scale. '
                        'Several pathways may participate. For each additional property give its relative intensity from 0 to 100.')
        traits = CONDITION_TRAITS
    else:
        instructions = ('Each entry supplies [amine SMILES, carboxylic acid SMILES]. Identify the expected amide-forming sites. '
                        'Assess the susceptibility of this particular pair to productive transfer using each named activation '
                        'pathway, with all other conditions assumed typical. For a pathway 0 means very poor compatibility, '
                        '50 intermediate, 100 very good. Also rate each additional pair property from 0 (very low) to 100 (very high).')
        traits = PAIR_TRAITS
    keys = list(PATHWAYS) + list(traits)
    jobs = []
    for start in range(0, len(missing), 8):
        batch = missing[start:start+8]
        payload = {'pathways': PATHWAYS, 'additional_properties': traits, 'structures': {k:items[k] for k in batch}}
        prompt = (instructions + ' Use molecular structure and chemical reasoning only. Values are comparative descriptors. '
                  'Use no tools or external information. Return only the JSON object in the requested schema.\n\n'
                  + astra.compact(payload) + '\n')
        jobs.append((prompt, {k:keys for k in batch}))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for result in pool.map(lambda job: astra.fetch(job, cache), jobs):
            archive.update(result)
    for key in items:
        astra.checked_values({key: archive[key]}, {key: keys})
    return archive
