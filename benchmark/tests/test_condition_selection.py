import csv
import io
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from benchmark.dataset import INPUT_FIELDS
from skills.amide_coupling import recommend


MIXTURES = ['O.CCO', 'CC#N', 'CN(C)C=O', 'C1CCOC1']


def panel(pair, amine, acid, yields=None):
    rows = []
    for i, mixture in enumerate(MIXTURES):
        row = dict(zip(INPUT_FIELDS, (f'{pair}-c{i}', pair, amine, acid, f'c{i}', mixture)))
        if yields is not None:
            row['yield_pct'] = yields[i]
        rows.append(row)
    return rows


def csv_data(fields, rows):
    stream = io.StringIO(newline='')
    writer = csv.DictWriter(stream, fields)
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode()


class TestConditionSelection(unittest.TestCase):
    def setUp(self):
        self.query = panel('new', 'NCCO', 'O=C(O)c1ccccc1')
        self.forecasts = {r['case_id']: 75 - i for i, r in enumerate(self.query)}
        self.training = {str(i): panel(str(i), 'C' * i + 'N', 'C' * i + 'C(=O)O',
                                       [90, 85, 80, 1] if i % 2 else [4, 7, 18, 91]) for i in range(1, 9)}

    def test_joint_scenarios_reward_a_condition_that_rescues_the_first(self):
        cs = recommend.ranked_candidates(self.query, self.forecasts)
        joint = np.array([[-35, -35, -35, 20], [10, 10, 10, -20]])
        self.assertEqual([c.condition_id for c in recommend.complementary(cs, joint, 1)], ['c0', 'c3', 'c1'])
        self.assertEqual(recommend.complementary(cs, None, 1), cs[:3])
        self.assertEqual(recommend.complementary(cs, joint, 0), cs[:3])

    def test_molecule_holdout_and_missing_joint_observations(self):
        cs = recommend.ranked_candidates(self.query, self.forecasts)

        def run(training):
            history = recommend.ResponseHistory(training)
            refs, cols, count = history.match(self.query[0], cs)
            return count, history.paired_third(self.query[0], cs, refs, cols), history.deviations(refs, cols)

        before = run(self.training)
        after = run({**self.training, 'same_amine': panel('a', 'NCCO', 'O=C(O)Cl', [4, 4, 99, 0]),
                     'same_acid': panel('b', 'NN', 'O=C(O)c1ccccc1', [1, 1, 100, 3])})
        self.assertEqual(before[:2], after[:2])
        np.testing.assert_array_equal(before[2], after[2])
        self.assertEqual(before[0], 8)
        self.assertEqual(before[1], [cs[0], cs[1], cs[3]])
        # Each formulation has eight histories but only seven contain the whole comparison.
        partial = {**self.training, '1': self.training['1'][:-1], '9': panel('9', 'CC(C)N', 'OC(=O)CO', [1, 1, 1, 99])[1:]}
        support, picks, _ = run(partial)
        self.assertEqual(support, 8)
        self.assertEqual(picks, cs[:3])

    def test_inputs_aliases_ties_small_panels_and_unseen_recipe(self):
        first = self.query[0]
        alias = dict(first, condition_smiles='CCO.O', condition_id='alias', case_id='alias')
        two = [first, alias, self.query[1]]
        ranked = recommend.ranked_candidates(two, dict.fromkeys([r['case_id'] for r in two], 80))
        self.assertEqual([c.case_id for c in ranked], ['alias', 'new-c1'])
        small = list(recommend.recommendations(recommend.ResponseHistory(self.training), {'new': two},
                     {r['case_id']: 80 for r in two}, 'paired_third', 0.5))
        self.assertEqual([c.case_id for c in small], ['alias', 'new-c1'])
        novel = [*self.query[:3], dict(self.query[3], condition_smiles='CCOC(=O)C')]
        for method in ('paired_third', 'complementary'):
            choices = list(recommend.recommendations(recommend.ResponseHistory(self.training), {'new': novel},
                                                     self.forecasts, method, 0.5))
            self.assertEqual([c.case_id for c in choices], [r['case_id'] for r in novel[:3]])
            self.assertTrue(all(c.strategy_used == 'ranked_fallback' and c.min_history_pairs == 0 for c in choices))
        with self.assertRaises(ValueError):
            recommend.read_query(csv_data([*INPUT_FIELDS, 'yield_pct'], self.training['1']))
        for content in (b'case_id,predicted_yield_pct\nnew-c0,74\n', b'case_id,predicted_yield_pct\nother,77\n'):
            with self.assertRaises(ValueError):
                recommend.forecasts_for(content, {'new': self.query})

    def test_cli_keeps_original_forecasts_and_orders_by_rank(self):
        with tempfile.TemporaryDirectory() as temp:
            base = Path(temp)
            (base / 'train').write_bytes(csv_data([*INPUT_FIELDS, 'yield_pct'], [r for panel in self.training.values() for r in panel]))
            (base / 'query').write_bytes(csv_data(INPUT_FIELDS, reversed(self.query)))
            (base / 'mu').write_bytes(csv_data(['case_id', 'predicted_yield_pct'], [dict(case_id=cid, predicted_yield_pct=v)
                                                                                    for cid, v in self.forecasts.items()]))
            argv = ['recommend', '--train', str(base / 'train'), '--inputs', str(base / 'query'), '--predictions',
                    str(base / 'mu'), '--output', str(base / 'out'), '--strategy', 'paired_third']
            with patch.object(sys, 'argv', argv):
                recommend.main()
            with (base / 'out').open() as f:
                rows = list(csv.DictReader(f))
            self.assertEqual([(r['rank'], r['case_id']) for r in rows], [('1', 'new-c0'), ('2', 'new-c1'), ('3', 'new-c3')])
            self.assertTrue(all(float(r['predicted_yield_pct']) == self.forecasts[r['case_id']] for r in rows))


if __name__ == '__main__':
    unittest.main()
