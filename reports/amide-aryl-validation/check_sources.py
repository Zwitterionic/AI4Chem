"""Audit external panel eligibility and exact formulation support without fitting to outcomes."""

import argparse
import csv
import io
import json
import sys
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile

from rdkit import Chem, rdBase

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from benchmark.aryl_validation import aryl, WORK
from benchmark.condition_selection import digest
from data.download import DESTINATION
from skills.amide_coupling.predict import DATA, load
from skills.amide_coupling.role_retrieval import pair_identity, recipe, substrate_identity


NJOO_URL = 'https://raw.githubusercontent.com/sourodeepdeb/MLDD_Njoo/725052d1c4e212abd98fba7182b22a5d0be9595c/Cleaned%20Data.zip'
NJOO_DIGEST = 'f811464c1c7f4e84d21c89d033346f3958a94d926a277eec21caeefeccec0d10'
ROY_URL = 'https://ndownloader.figshare.com/files/56809408'
ROY_DIGEST = 'e15ce2c2013e060b06df78ac30a71c01587bad9a56f03a807e509737631ba103'


def pinned(path, url, checksum):
    if path.is_file():
        content = path.read_bytes()
    else:
        with urlopen(url, timeout=45) as response:
            content = response.read()
    if digest(content) != checksum:
        raise ValueError(f'Unexpected source bytes for {path.name}')
    if not path.is_file():
        path.write_bytes(content)
    return content


@lru_cache(None)
def identity(smiles):
    if not smiles or Chem.MolFromSmiles(smiles) is None:
        return None
    return substrate_identity(smiles)


def njoo(raw, original):
    groups = defaultdict(set)
    count = 0
    with ZipFile(io.BytesIO(raw)) as archive, rdBase.BlockLogs():
        for name in sorted(archive.namelist()):
            with archive.open(name) as stream:
                for r in csv.DictReader(io.TextIOWrapper(stream, encoding='utf-8-sig')):
                    count += 1
                    pair = tuple(identity(r[c]) for c in ('Amine SMILES', 'COOH SMILES'))
                    parts = [r[c].strip() for c in ('Coupling Agent SMILES', 'Solvent SMILES', 'Additive SMILES') if r[c].strip()]
                    if None in pair or pair in original or not parts:
                        continue
                    mix = Chem.MolFromSmiles('.'.join(parts))
                    if mix is not None:
                        groups[pair].add(Chem.MolToSmiles(mix))
    return {'article': '10.1021/acsomega.6c01866', 'source_sha256': NJOO_DIGEST, 'source_csv_rows': count,
            'potential_pairs_outside_original': len(groups), 'max_formulations': max(map(len, groups.values())),
            'pairs_at_least_four': sum(len(c) >= 4 for c in groups.values())}


def roy(train, original):
    amine, acid = 'Cc1cc(C)cc(N)c1', 'O=C(O)Cc1ccc(O)cc1'
    target = (identity(amine), identity(acid))
    bank = defaultdict(set)
    for rs in train.values():
        key = pair_identity(rs[0])
        if aryl(rs[0]['amine_smiles']) and set(key).isdisjoint(target):
            for r in rs:
                bank[recipe(r['condition_smiles']).fragments].add(key)
    # The SI gives the aqueous micellar medium by name and concentration. No invented polymer SMILES.
    support = {name: len(bank[recipe(f'CCN=C=NCCCN(C)C.Cl.n1ccccc1.{smiles}').fragments])
               for name, smiles in [('DMF', 'CN(C)C=O'), ('DCM', 'ClCCl'), ('water', 'O')]}
    return {'article': '10.1021/acscatal.5c03190', 'supplement': '10.1021/acscatal.5c03190.s001', 'si_sha256': ROY_DIGEST,
            'table': 'S1', 'amine_smiles': amine, 'acid_smiles': acid, 'is_aryl': aryl(amine), 'pair_in_original': target in original,
            'measured_formulations': 4, 'aryl_training_pairs_per_exact_recipe': support, 'named_medium': '3 wt% PS-750-M in water',
            'fallback_due_to_known_insufficient_support': min(support.values()) < 8}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache', type=Path, default=WORK / 'sources')
    parser.add_argument('--out', type=Path, default=WORK / 'source-audit.json')
    args = parser.parse_args()
    args.cache.mkdir(exist_ok=True, parents=True)
    cleaned = pinned(args.cache / 'njoo.zip', NJOO_URL, NJOO_DIGEST)
    pinned(args.cache / 'roy.pdf', ROY_URL, ROY_DIGEST)
    with DESTINATION.open(encoding='utf-8-sig') as f:
        original = {(identity(r['sub_1_smiles']), identity(r['sub_2_smiles'])) for r in csv.DictReader(f)}
    _, train = load(DATA / 'train.csv')
    answer = {'chalasani': njoo(cleaned, original), 'roy': roy(train, original)}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(answer, indent=2) + '\n')
    print(json.dumps(answer))


if __name__ == '__main__':
    main()
