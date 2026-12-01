"""Small input/correction-contract tests; full mixed-model checks are separate."""
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd
from scipy.stats import chi2

from urban_perception.behavior import GROUP_RUN_TASK
from urban_perception.behavior_differences import prepare_model_data
from urban_perception.common import fdr_bh
from urban_perception.difference_figures import ENDPOINTS, load_eye
from urban_perception.eye_differences import _asset, load_spec, prepare_cases


class DifferenceContracts(unittest.TestCase):
    def behavior_data(self):
        rows = [dict(Group=g, Subject=s, Run=r, Trial=1,
                     Task=GROUP_RUN_TASK[g][r-1], ImageName=f'image{r}.png',
                     RawKey=1 if s == 1 else 2)
                for g in GROUP_RUN_TASK for s in (1, 2) for r in range(1, 5)]
        return pd.DataFrame(rows), pd.DataFrame({'File_Name': [f'image{i}.png' for i in range(1, 5)]})

    def test_invalid_response_is_excluded_not_negative(self):
        d, images = self.behavior_data()
        d.loc[0, 'RawKey'] = np.nan
        output, meta = prepare_model_data(d, images, expected_images=4)
        self.assertEqual(meta['n_valid_trials'], 31)
        self.assertEqual(meta['n_invalid_responses'], 1)
        self.assertEqual(meta['n_image_task_cells'], 16)
        self.assertEqual(output.SignedScore.value_counts().to_dict(), {1: 16, -1: 15})

    def test_duplicate_and_wrong_task_are_rejected(self):
        d, images = self.behavior_data()
        with self.assertRaisesRegex(ValueError, 'Duplicate'):
            prepare_model_data(pd.concat([d, d.iloc[[0]]]), images, 4)
        d.loc[0, 'Task'] = 'Beauty'
        with self.assertRaisesRegex(ValueError, 'Latin-square'):
            prepare_model_data(d, images, 4)

    def test_wrong_positive_encoding_is_rejected(self):
        d, images = self.behavior_data()
        d['Positive'] = 1  # deliberately contradict every key-1 response
        with self.assertRaisesRegex(ValueError, 'Positive disagrees'):
            prepare_model_data(d, images, 4)

    def test_endpoint_config_has_the_current_family(self):
        spec = load_spec(_asset('config/eye_difference_endpoints.json'))
        self.assertEqual(tuple(e['FeatureID'] for e in spec['endpoints']), ENDPOINTS)
        self.assertFalse(spec['resampling'])
        with tempfile.TemporaryDirectory() as td:
            spec['endpoints'] = spec['endpoints'][:-1]
            path = Path(td)/'invalid.json'
            path.write_text(json.dumps(spec), encoding='utf-8')
            with self.assertRaisesRegex(ValueError, 'exactly 13'):
                load_spec(path)

    def test_native_rates_and_zero_area_cases(self):
        spec = load_spec(_asset('config/eye_difference_endpoints.json'))
        e = next(x for x in spec['endpoints'] if x['FeatureID'] == 'Density_Nature')
        d = pd.DataFrame({g: [str(i) for i in range(8)] for g in (
            'Participant', 'Image', 'OrderPosition', 'SubjectTask', 'ImageTask', 'GroupRun', 'Group')})
        d['Task'] = [task for task in ('Safety','Vitality','Beauty','Imageability') for _ in range(2)]
        d['Run'] = [1, 1, 2, 2, 3, 3, 4, 4]
        d['NativeRateFactor'] = [500, 1000]*4; d['Order_z'] = 0.
        d['ExposureSeconds'] = 4.; d['BaseQC'] = True
        d[e['Column']] = 2; d['Area_Nature'] = [.1, .2]*4
        out = prepare_cases(d, e)
        self.assertEqual(out.NativeRateFactor.tolist(), [500, 1000]*4)
        self.assertEqual(out[e['Column']].tolist(), [2]*8)
        d.loc[0, 'Area_Nature'] = 0
        self.assertEqual(len(prepare_cases(d, e)), 7)

    def test_plot_rejects_reduced_or_wrong_correction_family(self):
        stat = np.linspace(.5, 20, 13)
        p = chi2.sf(stat, 3)
        t = pd.DataFrame({'FeatureID': ENDPOINTS, 'Statistic': stat,
                          'PValue': p, 'Q_BH13': fdr_bh(p)})
        with tempfile.TemporaryDirectory() as td:
            folder = Path(td)
            t.to_csv(folder/'TaskEffects_FDR13.csv', index=False)
            self.assertEqual(len(load_eye(folder)), 13)
            t.iloc[:-1].to_csv(folder/'TaskEffects_FDR13.csv', index=False)
            with self.assertRaisesRegex(ValueError, 'exactly'):
                load_eye(folder)
            t['Q_BH13'] = 1
            t.to_csv(folder/'TaskEffects_FDR13.csv', index=False)
            with self.assertRaisesRegex(ValueError, 'BH across thirteen'):
                load_eye(folder)


if __name__ == '__main__':
    unittest.main()
