"""Relative external calibration through the report interface."""

from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from standards_calibration import fit_curve


def standards(levels, areas):
    return [dict(filename=f'std{index}.mzML', level=level, area=area)
            for index, (level, area) in enumerate(zip(levels, areas, strict=True))]


def injection(area, name='leaf', role='sample'):
    return dict(filename=name + '.mzML', sample_id=name, role=role, area=area)


class Calibration(unittest.TestCase):
    def test_external_standard_with_intercept(self):
        # The workflow fixture has response 5 + 10 * level.
        report = fit_curve(standards([10, 0.5, 1], [105, 10, 15]),
                           [injection(55)], 'none', None, None)
        self.assertEqual(report['status'], 'fitted')
        model = report['model']
        for name, expected in dict(intercept=5, slope=10, r_squared=1,
                                   min_level=0.5, max_level=10).items():
            self.assertAlmostEqual(model[name], expected)
        self.assertEqual(model['weighting'], 'none')
        self.assertAlmostEqual(report['samples'][0]['estimate'], 5)
        for row in report['calibration']:
            self.assertTrue(row['included'])
            self.assertAlmostEqual(row['residual'], 0)
            self.assertAlmostEqual(row['back_calculated'], row['level'])
            self.assertAlmostEqual(row['bias_percent'], 0)

    def test_weighted_fit_and_signed_residual_in_area_units(self):
        # Exact solutions of the intercept and slope normal equations at levels 1, 2, 4.
        cases = [('none', 11 / 7, 1, 121 / 133, 6 / 7, 28 / 11, 300 / 11),
                 ('1/x', 23 / 13, 7 / 13, 529 / 585, 12 / 13, 58 / 23, 600 / 23),
                 ('1/x2', 2, 1 / 7, 28 / 31, 6 / 7, 17 / 7, 150 / 7)]
        for weighting, slope, intercept, r_squared, residual, back_calculated, bias in cases:
            with self.subTest(weighting=weighting):
                report = fit_curve(standards([1, 2, 4], [2, 5, 7]), [], weighting, None, None)
                model = report['model']
                self.assertAlmostEqual(model['slope'], slope)
                self.assertAlmostEqual(model['intercept'], intercept)
                self.assertAlmostEqual(model['r_squared'], r_squared)
                middle = report['calibration'][1]
                self.assertAlmostEqual(middle['residual'], residual)
                self.assertAlmostEqual(middle['back_calculated'], back_calculated)
                self.assertAlmostEqual(middle['bias_percent'], bias)

    def test_only_observed_reviewed_range_can_produce_sample_estimates(self):
        calibrants = standards([0, 0.5, 1, 2, 3, 4, 5, 6], [1, 99, 0, 5, 7, 9, None, 14])
        samples = [injection(4), injection(5), injection(9, 'pool', 'QC'),
                   injection(10), injection(0, 'solvent', 'blank'), injection(None)]
        report = fit_curve(calibrants, samples, '1/x2', 1, 5)
        self.assertEqual((report['model']['min_level'], report['model']['max_level']), (2, 4))
        self.assertEqual([row['included'] for row in report['calibration']],
                         [False, False, False, True, True, True, False, False])
        for row, original in zip(report['calibration'], calibrants):
            self.assertEqual(row['area'], original['area'])
            if not row['included']:
                self.assertIsNone(row['back_calculated'])
                self.assertIsNone(row['bias_percent'])
                self.assertIsNone(row['residual'])
                self.assertTrue(row['exclusion'])
        expected = [('below_range', None), ('in_range', 2), ('in_range', 4),
                    ('above_range', None), ('not_detected', None), ('not_detected', None)]
        for row, original, (flag, estimate) in zip(report['samples'], samples, expected):
            self.assertEqual(row['flag'], flag)
            self.assertEqual(row['estimate'], estimate)
            self.assertEqual({key: row[key] for key in original}, original)

    def test_unidentifiable_curves_preserve_measurements_without_estimates(self):
        cases = [([], [], 'three distinct'),
                 ([1, 1, 2, 4], [1, 2, 3, 0], 'three distinct'),
                 ([1, 2, 4], [8, 6, 3], 'positive slope'),
                 ([1, 2, 4], [4, 4, 4], 'positive slope')]
        for levels, areas, reason in cases:
            with self.subTest(areas=areas):
                report = fit_curve(standards(levels, areas), [injection(7)], 'none', None, None)
                self.assertEqual(report['status'], 'withheld')
                self.assertIsNone(report['model'])
                self.assertIn(reason, report['reason'])
                self.assertEqual([row['area'] for row in report['calibration']], areas)
                self.assertFalse(any(row['included'] for row in report['calibration']))
                self.assertIsNone(report['samples'][0]['estimate'])
                self.assertEqual(report['samples'][0]['flag'], 'no_curve')

    def test_invalid_numbers_and_review_settings_are_rejected(self):
        for level, area, sample_area, weighting, lower, upper in [
            (float('nan'), 1, 2, 'none', 1, None),
            (1, float('inf'), 2, '1/x', 2, None),
            (1, -5, 2, 'none', None, None),
            (1, 1, float('nan'), 'none', None, None),
            (1, 1, 2, 'auto', None, None),
            (1, 1, 2, 'none', float('inf'), None),
            (1, 1, 2, 'none', 4, 1),
        ]:
            with self.subTest(level=level, area=area, sample_area=sample_area,
                              weighting=weighting, lower=lower, upper=upper):
                with self.assertRaises(ValueError):
                    fit_curve(standards([level, 2, 3, 4], [area, 2, 3, 4]),
                              [injection(sample_area)], weighting, lower, upper)
