"""External calibration of raw peak areas against nominal mixture levels."""

from collections import Counter
from math import fsum, isfinite, sqrt


def _nonnegative(value, label):
    if not isfinite(value) or value < 0:
        raise ValueError(f'{label} must be a finite nonnegative number')


def _check_area(row):
    if row['area'] is not None:
        _nonnegative(row['area'], f"Peak area for {row['filename']}")


def _model(calibrants, weighting):
    try:
        exponent = {'none': 0, '1/x': 1, '1/x2': 2}[weighting]
    except KeyError:
        raise ValueError('Weighting must be none, 1/x or 1/x2') from None
    if len({row['level'] for row in calibrants}) < 3:
        return None, 'Need at least three distinct observed positive levels within the reviewed range'
    lowest = min(row['level'] for row in calibrants)
    highest = max(row['level'] for row in calibrants)
    # Scaling every weight by the same factor leaves the fitted line unchanged.
    weights = [(lowest / row['level']) ** exponent for row in calibrants]
    total_weight = fsum(weights)
    average_level = fsum(weight * row['level'] for weight, row in zip(weights, calibrants)) / total_weight
    average_area = fsum(weight * row['area'] for weight, row in zip(weights, calibrants)) / total_weight
    level_variation = fsum(weight * (row['level'] - average_level) ** 2
                           for weight, row in zip(weights, calibrants))
    covariance = fsum(weight * (row['level'] - average_level) * (row['area'] - average_area)
                      for weight, row in zip(weights, calibrants))
    slope = covariance / level_variation
    if slope <= 0 or all(row['area'] == calibrants[0]['area'] for row in calibrants):
        return None, 'No identifiable positive slope'
    intercept = average_area - slope * average_level
    residual_variation = fsum(weight * (row['area'] - (intercept + slope * row['level'])) ** 2
                              for weight, row in zip(weights, calibrants))
    area_variation = fsum(weight * (row['area'] - average_area) ** 2
                          for weight, row in zip(weights, calibrants))
    return dict(weighting=weighting, slope=slope, intercept=intercept, min_level=lowest,
                max_level=highest, r_squared=1 - residual_variation / area_variation), ''


def _exclusion(row, min_level, max_level):
    level = row['level']
    if level == 0:
        return 'Zero nominal level'
    if row['area'] in (None, 0):
        return 'Not detected'
    if (min_level is not None and level < min_level) or (max_level is not None and level > max_level):
        return 'Outside reviewed range'
    return ''


def _sample(row, model):
    _check_area(row)
    if row['area'] in (None, 0):
        return dict(row, estimate=None, flag='not_detected')
    if model is None:
        return dict(row, estimate=None, flag='no_curve')
    estimate = (row['area'] - model['intercept']) / model['slope']
    if estimate < model['min_level']:
        return dict(row, estimate=None, flag='below_range')
    if estimate > model['max_level']:
        return dict(row, estimate=None, flag='above_range')
    return dict(row, estimate=estimate, flag='in_range')


def _mean_sd_cv(values):
    count = len(values)
    if not count:
        return None, None, None
    mean = fsum(values) / count
    if count == 1:
        return mean, None, None
    deviation = sqrt(fsum((value - mean) ** 2 for value in values) / (count - 1))
    return mean, deviation, 100 * deviation / mean if mean > 0 else None


def _within_level_precision(calibration):
    by_level = {}
    for row in calibration:
        by_level.setdefault(row['level'], []).append(row)
    precision = []
    for level, rows in sorted(by_level.items()):
        areas = [row['area'] for row in rows if row['area'] is not None and row['area'] > 0]
        back_calculated = [row['back_calculated'] for row in rows if row['included']]
        mean_area, sd_area, cv_area = _mean_sd_cv(areas)
        mean_back_calculated, sd_back_calculated, cv_back_calculated = _mean_sd_cv(back_calculated)
        fitted = len(back_calculated)
        mean_bias = fsum(row['bias_percent'] for row in rows if row['included']) / fitted if fitted else None
        precision.append(dict(level=level, injections=len(rows), detected=len(areas),
                              mean_area=mean_area, sd_area=sd_area, cv_area_percent=cv_area,
                              fitted=fitted, mean_back_calculated=mean_back_calculated,
                              sd_back_calculated=sd_back_calculated,
                              cv_back_calculated_percent=cv_back_calculated, mean_bias_percent=mean_bias))
    return precision


def fit_curve(calibrants, samples, weighting, min_level, max_level):
    """Fit a reviewed range in nominal mixture levels, giving each injection its specified weight.

    Residuals are observed minus predicted peak area. R squared uses the fit weights.
    Missing or zero areas denote nondetection. Invalid numbers or settings raise ValueError.
    """
    for bound in (min_level, max_level):
        if bound is not None:
            _nonnegative(bound, 'Level bound')
    if min_level is not None and max_level is not None and min_level > max_level:
        raise ValueError('Minimum level exceeds maximum level')
    calibration = []
    for row in calibrants:
        _nonnegative(row['level'], f"Nominal level for {row['filename']}")
        _check_area(row)
        exclusion = _exclusion(row, min_level, max_level)
        calibration.append(dict(row, included=not exclusion, exclusion=exclusion,
                                residual=None, back_calculated=None, bias_percent=None))
    included = [row for row in calibration if row['included']]
    model, reason = _model(included, weighting)
    if model is None:
        for row in included:
            row.update(included=False, exclusion=reason)
    else:
        slope, intercept = model['slope'], model['intercept']
        for row in included:
            residual = row['area'] - (intercept + slope * row['level'])
            back_calculated = (row['area'] - intercept) / slope
            row.update(residual=residual, back_calculated=back_calculated,
                       bias_percent=100 * (back_calculated - row['level']) / row['level'])
    estimates = [_sample(row, model) for row in samples]
    return dict(status='fitted' if model else 'withheld', reason=reason,
                model=model, calibration=calibration, precision=_within_level_precision(calibration),
                samples=estimates)


def suggest_range(calibrants, samples):
    """Suggest the widest passing calibration range and summarize sample coverage."""
    levels = sorted({row['level'] for row in calibrants if row['level'] != 0})
    best_rank = None
    suggestion = None
    for start in range(len(levels) - 2):
        minimum = levels[start]
        for end in range(start + 2, len(levels)):
            maximum = levels[end]
            for priority, weighting in enumerate(('none', '1/x', '1/x2')):
                fit = fit_curve(calibrants, (), weighting, minimum, maximum)
                if fit['status'] != 'fitted':
                    continue
                model = fit['model']
                totals = Counter()
                passes = Counter()
                for row in fit['calibration']:
                    if row['included']:
                        level = row['level']
                        totals[level] += 1
                        if abs(row['bias_percent']) <= (20 if level == model['min_level'] else 15):
                            passes[level] += 1
                passing, standards = sum(passes.values()), sum(totals.values())
                if passing * 4 < standards * 3 or any(passes[level] * 2 < count for level, count in totals.items()):
                    continue
                bias = fsum(abs(row['bias_percent']) for row in fit['calibration'] if row['included'])
                rank = (-len(totals), bias, priority, model['min_level'])
                if best_rank is None or rank < best_rank:
                    best_rank = rank
                    best_model = model
                    suggestion = dict(weighting=weighting, min_level=model['min_level'], max_level=model['max_level'],
                                      levels=len(totals), passing=passing, standards=standards,
                                      meets_level_minimum=len(totals) >= 6)
    if suggestion is None:
        return None
    sample_counts = Counter(_sample(row, best_model)['flag'] for row in samples if row['role'] == 'sample')
    suggestion.update({flag: sample_counts[flag] for flag in ('in_range', 'below_range', 'above_range', 'not_detected')})
    return suggestion
