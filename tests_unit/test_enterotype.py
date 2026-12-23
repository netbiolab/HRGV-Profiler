import gzip
import json
import logging
from types import SimpleNamespace
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

from hrgv_profiler.enterotype import load_reference, read_abundance, to_genus, predict_genus, run_enterotype
from hrgv_profiler.cli import build_parser


class FakeClassifier:
    classes_ = np.array([0, 1])

    def predict_proba(self, x):
        self.seen = x.copy()
        return np.array([[0.2, 0.8]] * len(x))

    def predict(self, x):
        return np.ones(len(x), dtype=int)


class EnterotypeTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.path = Path(self.tmp.name)/'abundance.tsv'
        self.root, self.manifest, self.features = load_reference()

    def write(self, text):
        self.path.write_text(text)
        return self.path

    def test_rank_required_and_family_rejected(self):
        parser = build_parser()
        with self.assertRaises(SystemExit):
            parser.parse_args(['enterotype', '-i', 'in.tsv', '-o', 'out'])
        with self.assertRaises(SystemExit):
            parser.parse_args(['enterotype', '-i', 'in.tsv', '-o', 'out', '--input-rank', 'family'])
        args = parser.parse_args(['enterotype', '-i', 'in.tsv', '-o', 'out', '--input-rank', 'genus'])
        self.assertEqual(args.command, 'enterotype')

    def test_invalid_abundance_and_duplicate_ids(self):
        for text in ['feature\ts\ns__x\t-0.1\n', 'feature\ts\ns__x\tnan\n',
                     'feature\ts\ns__x\tinf\n', 'feature\ts\ns__x\t\n',
                     'feature\ts\ns__x\t20\n', 'feature\ts\ts\ns__x\t0.1\t0.2\n',
                     'feature\ts\ns__x\t0.1\ns__x\t0.2\n']:
            with self.subTest(text=text), self.assertRaises(ValueError):
                read_abundance(self.write(text))

    def test_percent_and_gzip_and_string_sample_id(self):
        p = Path(self.tmp.name)/'table.tsv.gz'
        with gzip.open(p, 'wt') as h:
            h.write('feature\t001\ng__A\t25\ng__B\t75\n')
        result = read_abundance(p, 'percent')
        self.assertEqual(result.columns.tolist(), ['001'])
        np.testing.assert_allclose(result['001'], [0.25, 0.75])

    def test_order_zero_fill_scale_and_final_label_mapping(self):
        genus = pd.DataFrame({'s1': [0.03, 0.2], 'empty': [0., 0.]}, index=['g__B', 'g__A'])
        model = FakeClassifier()
        result = predict_genus(genus, ['g__A', 'g__missing', 'g__B'], model, self.manifest)
        np.testing.assert_allclose(model.seen, [[0.2, 0., 0.03]])
        self.assertEqual(model.seen.dtype, np.float32)
        self.assertEqual(result.index.name, 'sample')
        self.assertEqual(result.columns.tolist(), ['enterotype', 'probability'])
        self.assertEqual(result.loc['s1', 'enterotype'], 'Toyama')
        self.assertAlmostEqual(result.loc['s1', 'probability'], 0.8)
        self.assertEqual(result.loc['empty', 'enterotype'], 'Unassigned')
        self.assertTrue(np.isnan(result.loc['empty', 'probability']))

    def test_alis_probability_uses_predicted_class_column(self):
        genus = pd.DataFrame({'001': [0.1]}, index=['g__A'])
        model = FakeClassifier()
        model.classes_ = np.array([1, 0])
        model.predict = lambda x: np.zeros(len(x), dtype=int)
        result = predict_genus(genus, ['g__A'], model, self.manifest)
        self.assertEqual(result.loc['001', 'enterotype'], 'Alis')
        self.assertAlmostEqual(result.loc['001', 'probability'], 0.8)

    def test_zero_model_mass_never_calls_classifier(self):
        genus = pd.DataFrame({'s': [1.]}, index=['g__outside_model'])
        result = predict_genus(genus, ['g__A'], None, self.manifest)
        self.assertEqual(result.loc['s', 'enterotype'], 'Unassigned')

    def test_real_model_writes_only_three_column_result(self):
        try:
            import xgboost
            import sklearn
        except ImportError:
            self.skipTest('Install .[enterotype] to run the real-model output test')
        frame = pd.DataFrame({'001': [0.1], 'empty': [0.]}, index=[self.features[0]])
        frame.to_csv(self.path, sep='\t')
        out = Path(self.tmp.name)/'result'
        args = SimpleNamespace(input=str(self.path), output=str(out), input_rank='genus',
                               abundance_unit='fraction', threads=1)
        run_enterotype(args, logging.getLogger(__name__))
        self.assertEqual(sorted(p.name for p in out.iterdir()), ['enterotypes.tsv'])
        result = pd.read_csv(out/'enterotypes.tsv', sep='\t', dtype={'sample': str})
        self.assertEqual(result.columns.tolist(), ['sample', 'enterotype', 'probability'])
        self.assertEqual(result['sample'].tolist(), ['001', 'empty'])
        self.assertIn(result.loc[0, 'enterotype'], ['Toyama', 'Alis'])
        self.assertTrue(0. <= result.loc[0, 'probability'] <= 1.)
        self.assertEqual(result.loc[1, 'enterotype'], 'Unassigned')
        self.assertTrue(pd.isna(result.loc[1, 'probability']))
        with self.assertRaises(ValueError):
            run_enterotype(args, logging.getLogger(__name__))

    def test_species_and_variant_sum_without_reclosure(self):
        meta = Path(self.tmp.name)/'metadata.tsv'
        pd.DataFrame({'feature': ['s__A', 's__B', 's__C'],
                      'genus': ['g__same', 'g__same', 'g__other']}).to_csv(meta, sep='\t', index=False)
        frame = pd.DataFrame({'s': [.1, .2, .05]}, index=['s__A', 's__B', 's__C'])
        with patch('hrgv_profiler.enterotype.metadata_path', return_value=meta):
            for rank in ['species', 'variant']:
                grouped = to_genus(frame, rank)
                self.assertAlmostEqual(grouped.loc['g__same', 's'], .3)
                self.assertAlmostEqual(grouped['s'].sum(), .35)
            with self.assertRaises(ValueError):
                to_genus(frame, 'genus')
            with self.assertRaises(ValueError):
                to_genus(pd.DataFrame({'s': [1.]}, index=['s__unknown']), 'species')

    def test_bundled_resources_match_dimensions_and_v8(self):
        self.assertEqual(len(self.features), 1780)
        model = json.loads(self.root.joinpath('model.json').read_text())
        self.assertEqual(int(model['learner']['learner_model_param']['num_feature']), len(self.features))
        frame = pd.DataFrame({'s': np.zeros(len(self.features))}, index=self.features)
        self.assertEqual(to_genus(frame, 'genus').index.tolist(), self.features)


if __name__ == '__main__':
    unittest.main()
