"""Relative external calibration through the report interface."""

from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from standards_calibration import fit_curve
import standards_calibration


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

    def test_precision_summarizes_triplicates_by_nominal_level(self):
        report = fit_curve(standards([3, 2, 1] * 3, [27, 18, 9, 30, 20, 10, 33, 22, 11]),
                           [], 'none', None, None)
        self.assertEqual([row['level'] for row in report['precision']], [1, 2, 3])
        for row, expected in zip(report['precision'], [(10, 1, 1, 0.1), (20, 2, 2, 0.2), (30, 3, 3, 0.3)]):
            with self.subTest(level=row['level']):
                self.assertEqual((row['injections'], row['detected'], row['fitted']), (3, 3, 3))
                for field, value in zip(('mean_area', 'sd_area', 'mean_back_calculated', 'sd_back_calculated'), expected):
                    self.assertAlmostEqual(row[field], value)
                self.assertAlmostEqual(row['cv_area_percent'], 10)
                self.assertAlmostEqual(row['cv_back_calculated_percent'], 10)
                self.assertAlmostEqual(row['mean_bias_percent'], 0)

    def test_precision_excludes_missing_and_zero_areas(self):
        report = fit_curve(standards([1, 1, 1, 2, 2, 3, 4, 4], [10, None, 0, 20, 20, 30, None, 0]),
                           [], 'none', None, None)
        first, second, third, fourth = report['precision']
        self.assertEqual(first, dict(level=1, injections=3, detected=1, mean_area=10,
                                     sd_area=None, cv_area_percent=None, fitted=1,
                                     mean_back_calculated=1, sd_back_calculated=None,
                                     cv_back_calculated_percent=None, mean_bias_percent=0))
        self.assertEqual(second['sd_area'], 0)
        self.assertEqual(second['cv_back_calculated_percent'], 0)
        self.assertEqual((third['detected'], third['mean_area'], third['sd_area'], third['cv_area_percent']),
                         (1, 30, None, None))
        self.assertEqual(fourth, dict(level=4, injections=2, detected=0, mean_area=None,
                                      sd_area=None, cv_area_percent=None, fitted=0,
                                      mean_back_calculated=None, sd_back_calculated=None,
                                      cv_back_calculated_percent=None, mean_bias_percent=None))

    def test_precision_keeps_areas_outside_the_reviewed_range(self):
        report = fit_curve(standards([0.5, 0.5, 0.5, 1, 2, 3, 4, 4, 4], [4, 5, 6, 10, 20, 30, 39, 40, 41]),
                           [], 'none', 1, 3)
        first, *inside, last = report['precision']
        self.assertEqual([row['fitted'] for row in inside], [1, 1, 1])
        for row, level, mean, cv in [(first, 0.5, 5, 20), (last, 4, 40, 2.5)]:
            with self.subTest(level=level):
                self.assertEqual(row, dict(level=level, injections=3, detected=3, mean_area=mean,
                                           sd_area=1, cv_area_percent=cv, fitted=0,
                                           mean_back_calculated=None, sd_back_calculated=None,
                                           cv_back_calculated_percent=None, mean_bias_percent=None))

    def test_precision_preserves_area_statistics_for_a_withheld_curve(self):
        report = fit_curve(standards([1, 1, 1, 2, 2, 2], [9, 10, 11, 18, 20, 22]),
                           [], 'none', None, None)
        self.assertEqual(report['status'], 'withheld')
        self.assertEqual([row['level'] for row in report['precision']], [1, 2])
        for row, mean, sd in zip(report['precision'], [10, 20], [1, 2]):
            with self.subTest(level=row['level']):
                self.assertEqual(row, dict(level=row['level'], injections=3, detected=3, mean_area=mean,
                                           sd_area=sd, cv_area_percent=10, fitted=0,
                                           mean_back_calculated=None, sd_back_calculated=None,
                                           cv_back_calculated_percent=None, mean_bias_percent=None))

    def test_precision_has_no_back_calculated_cv_when_the_mean_is_zero(self):
        # The line is area = 10 + 5 * level, so the first level back-calculates to -0.2, 0 and 0.2.
        report = fit_curve(standards([1, 1, 1, 2, 2, 2, 3, 3, 3], [9, 10, 11, 30, 30, 30, 20, 20, 20]),
                           [], 'none', None, None)
        first = report['precision'][0]
        self.assertEqual(first['fitted'], 3)
        self.assertEqual(first['mean_back_calculated'], 0)
        self.assertAlmostEqual(first['sd_back_calculated'], 0.2)
        self.assertIsNone(first['cv_back_calculated_percent'])
        self.assertAlmostEqual(first['mean_bias_percent'], -100)

    def test_precision_has_no_back_calculated_cv_when_the_mean_is_negative(self):
        # A steep upper curve puts the intercept above the lowest level, as in unweighted wide-range fits.
        report = fit_curve(standards([0.1] * 3 + [10] * 3 + [20] * 3, [0.5, 1, 1.5] + [100] * 3 + [150] * 3),
                           [], 'none', None, None)
        first = report['precision'][0]
        self.assertEqual(first['fitted'], 3)
        self.assertLess(first['mean_back_calculated'], 0)
        self.assertGreater(first['sd_back_calculated'], 0)
        self.assertIsNone(first['cv_back_calculated_percent'])
        self.assertAlmostEqual(first['cv_area_percent'], 50)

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


class RangeSuggestion(unittest.TestCase):
    def test_suggest_excludes_saturated_top_level(self):
        calibrants = standards([1, 2, 3, 4, 5, 6, 100] * 3, [10, 20, 30, 40, 50, 60, 60] * 3)
        samples = [injection(35), injection(5), injection(65), injection(0),
                   injection(35, 'quality-control', 'qc'), injection(0, 'solvent', 'blank')]
        suggestion = standards_calibration.suggest_range(calibrants, samples)
        self.assertEqual(suggestion, dict(weighting='none', min_level=1, max_level=6, levels=6,
                                          passing=18, standards=18, meets_level_minimum=True,
                                          in_range=1, below_range=1, above_range=1, not_detected=1))

    def test_suggest_requires_half_the_standards_at_every_level(self):
        # Level 3 has two 25% errors on a line of slope 10. The full fit still passes 16 of 18.
        calibrants = standards([1, 2, 3, 4, 5, 6] * 3,
                               [10, 20, 22.5, 40, 50, 60, 10, 20, 30, 40, 50, 60,
                                10, 20, 37.5, 40, 50, 60])
        suggestion = standards_calibration.suggest_range(calibrants, [])
        self.assertEqual((suggestion['min_level'], suggestion['max_level']), (4, 6))

    def test_suggest_allows_twenty_percent_at_the_lowest_level(self):
        # Biases at level 1 are -18%, 0% and 18%. The 15% limit would leave only one pass there.
        calibrants = standards([1, 2, 3] * 3, [8.2, 20, 30, 10, 20, 30, 11.8, 20, 30])
        suggestion = standards_calibration.suggest_range(calibrants, [])
        self.assertEqual((suggestion['min_level'], suggestion['max_level']), (1, 3))
        self.assertEqual((suggestion['passing'], suggestion['standards']), (9, 9))
        self.assertFalse(suggestion['meets_level_minimum'])

    def test_suggest_returns_none_when_fewer_than_three_quarters_pass(self):
        # At each level exactly two of four injections pass, so only six of twelve pass overall.
        calibrants = standards([1, 2, 3] * 4, [7, 14, 21, 10, 20, 30, 10, 20, 30, 13, 26, 39])
        self.assertIsNone(standards_calibration.suggest_range(calibrants, []))

    def test_suggest_breaks_equal_width_ties_by_total_absolute_bias(self):
        # Level 4 fails with two 25% errors. Levels 1–3 have 20% total absolute bias
        # from level 2's ±10% errors. Levels 5–7 have zero total absolute bias.
        calibrants = standards([1, 2, 3, 4, 5, 6, 7] * 3,
                               [10, 18, 30, 30, 50, 60, 70, 10, 20, 30, 40, 50, 60, 70,
                                10, 22, 30, 50, 50, 60, 70])
        suggestion = standards_calibration.suggest_range(calibrants, [])
        self.assertEqual((suggestion['min_level'], suggestion['max_level']), (5, 7))
        self.assertEqual((suggestion['passing'], suggestion['standards']), (9, 9))

    def test_suggest_reports_the_levels_the_fit_includes(self):
        # Level 1 is never detected, so the nominal runs 1–4 and 2–4 give the same fit on levels 2, 3 and 4.
        calibrants = standards([1, 2, 3, 4] * 3, [0, 20, 30, 40] * 3)
        suggestion = standards_calibration.suggest_range(calibrants, [])
        self.assertEqual((suggestion['min_level'], suggestion['max_level'], suggestion['levels']), (2, 4, 3))
