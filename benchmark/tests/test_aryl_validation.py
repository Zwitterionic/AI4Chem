import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock

import numpy as np

from benchmark import aryl_validation as study
from benchmark.dataset import INPUT_FIELDS


class ArylValidationTests(unittest.TestCase):
    def test_reactive_nitrogen_defines_the_stratum(self):
        for s in ('Nc1ccccc1', 'CNc1ccccn1', study.DISCOVERY):
            self.assertTrue(study.aryl(s), s)
        for s in ('NCc1ccccc1', 'CC(=O)Nc1ccccc1', 'c1cc[nH]c1', 'NCCc1ccc(N)cc1'):
            self.assertFalse(study.aryl(s), s)

    def test_aryl_control_and_support_fallback(self):
        groups, forecasts = {}, {}
        for p, amine in [('ar', 'Nc1ccccc1'), ('control', 'NCCO')]:
            rows = []
            for i, mix in enumerate(['CCO', 'C1CCOC1', 'CC#N', 'O']):
                cid = f'{p}-c{i}'
                rows.append(dict(zip(INPUT_FIELDS, (cid, p, amine, 'CC(=O)O', f'c{i}', mix))))
                forecasts[cid] = 70 - i
            groups[p] = rows
        histories = [Mock(), Mock()]
        for h in histories:
            h.match.return_value = ([0, 1], list(range(4)), 10)
        histories[0].deviations.return_value = np.zeros((2, 4))
        histories[1].deviations.return_value = np.array([[25, 25, 25, -60], [-40, -40, -40, 60]])
        ar, control = study.slates(histories, groups, forecasts)
        self.assertEqual(ar['aryl_history'].split('|')[:2], ['ar-c0', 'ar-c3'])
        self.assertEqual(ar['gate_only'], ar['ranked'])
        self.assertEqual(control['aryl_history'], control['ranked'])
        histories[1].match.return_value = ([0, 1], list(range(4)), 7)
        fallback = next(study.slates(histories, groups, forecasts))
        self.assertEqual(fallback['ranked'], fallback['aryl_history'])

    @unittest.skipUnless(study.DESTINATION.is_file() and (study.predict.DATA / 'split_manifest.csv').is_file(), 'prepared HTE data needed')
    def test_new_roster_is_excluded_and_substrate_disjoint(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            meta = study.prepare(tmp)
            train = study.predict.load(tmp / 'train.csv')[1]
            groups = study.read_query((tmp / 'inputs.csv').read_bytes())
            identity = lambda pool: {s for rs in pool.values() for s in study.pair_identity(rs[0])}
            self.assertTrue(identity(train).isdisjoint(identity(groups)))
            self.assertEqual((len(train), meta['fresh_pairs'], meta['fresh_cases'], meta['aryl_pairs']), (148, 53, 4168, 27))
            self.assertNotIn(study.substrate_identity(study.DISCOVERY), identity(groups))
            self.assertTrue(groups.keys() <= study.masked_excluded().keys())


if __name__ == '__main__':
    unittest.main()
