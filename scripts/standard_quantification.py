"""Prepare and review external standard curves in relative mixture-level units."""

import argparse
from bisect import bisect_left, bisect_right
import csv
import hashlib
import importlib.metadata
import json
import math
import os
from pathlib import Path
import platform
import re
import shutil
import sys
from uuid import uuid4

from standards_inputs import (ASSIGNMENT_FIELDS, LEVEL_FIELDS, area, checked_levels, features,
                             identities, injections, keyed, number, propose_levels, records)


def checksum(path):
    with Path(path).open('rb') as source:
        digest = hashlib.sha256()
        for block in iter(lambda: source.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    staging = path.with_name(f'.{path.name}.{uuid4().hex}')
    try:
        with staging.open('x', encoding='utf-8') as output:
            json.dump(value, output, ensure_ascii=False, allow_nan=False, separators=(',', ':'))
            output.write('\n')
        staging.replace(path)
    finally:
        staging.unlink(missing_ok=True)


def write_table(path, fields, rows, *, quoting=csv.QUOTE_MINIMAL):
    with path.open('x', newline='', encoding='utf-8') as output:
        writer = csv.DictWriter(output, fields, delimiter='\t', lineterminator='\n', quoting=quoting)
        writer.writeheader()
        writer.writerows(rows)


def environment():
    folder = Path(__file__).resolve().parent
    modules = ['standard_quantification.py', 'standards_inputs.py', 'standards_ions.py', 'standards_calibration.py', 'standards_structures.py']
    packages = {}
    for package in ('pyteomics', 'numpy', 'lxml'):
        packages[package] = importlib.metadata.version(package)
    return dict(python=platform.python_version(), packages=packages, code_sha256={name: checksum(folder / name) for name in modules})


def propose(args):
    paths = {name: str(getattr(args, name).resolve(strict=True)) for name in ('metadata', 'quant', 'audit')}
    samples = injections(paths['metadata'], args.sample_id_column)
    compounds = identities(paths['audit'])
    if getattr(args, 'structures', None):
        from standards_structures import attach_structures
        paths['structures'] = str(args.structures.resolve(strict=True))
        attach_structures(compounds, paths['structures'])
    levels = propose_levels(samples, {row['mix'] for row in compounds})
    batch = args.batch.resolve(strict=True)
    if not batch.is_dir():
        raise ValueError('Expected a batch directory')
    inputs = dict(batch=os.path.relpath(batch, args.work.resolve()),
                  paths={name: os.path.relpath(path, batch) for name, path in paths.items()},
                  sha256={name: checksum(path) for name, path in paths.items()}, sample_id_column=args.sample_id_column)
    if getattr(args, 'separate_report', False):
        inputs['report_name'] = args.work.resolve().name
        if report_root(dict(inputs, batch=str(batch))).exists():
            raise ValueError('Named report directory already exists. Choose a new workspace name.')
    args.work.mkdir(parents=True, exist_ok=False)
    write_table(args.work / 'levels.tsv', LEVEL_FIELDS, levels)
    write_table(args.work / 'assignments.tsv', ASSIGNMENT_FIELDS,
                (dict(qid=row['qid'], weighting='none') for row in compounds))
    write_json(args.work / 'inputs.json', inputs)
    print(f'{len(compounds)} QIDs and {len(levels)} standard injections. Review {args.work / "levels.tsv"} before running review.')


def load_inputs(work):
    inputs = json.loads((work / 'inputs.json').read_text())
    batch = (work / inputs['batch']).resolve(strict=True)
    inputs['batch'] = str(batch)
    inputs['paths'] = {name: str((batch / path).resolve(strict=True)) for name, path in inputs['paths'].items()}
    for name, path in inputs['paths'].items():
        if checksum(path) != inputs['sha256'][name]:
            raise ValueError(f'{name} changed after proposal. Prepare a new work directory.')
    return inputs


def collect_candidates(compounds, levels, samples, quant, polarity, ppm, adducts):
    from standards_ions import target_ions
    targets = []
    for compound in compounds:
        ions = target_ions(compound['formula'], polarity, adducts)
        compound.update(targets=ions, candidates=[], model=None, samples=[], calibration=[],
                        feature_id=None, evidence='', status='unresolved', reason='No reviewed feature assignment')
        targets.extend((ion['target_mz'], compound, ion) for ion in ions)
    targets.sort(key=lambda item: item[0])
    masses = [item[0] for item in targets]
    by_mix = {mix: [row for row in levels if row['mix'] == mix] for mix in {row['mix'] for row in levels}}
    fraction = ppm / 1e6
    for feature, row in features(quant, samples):
        mass = number(row['row m/z'], feature)
        start = bisect_left(masses, math.nextafter(mass / (1 + fraction), -math.inf))
        stop = bisect_right(masses, math.nextafter(mass / (1 - fraction), math.inf))
        matched = set()
        for index in range(start, stop):
            target, compound, ion = targets[index]
            error = (mass - target) * 1e6 / target
            if abs(error) > ppm:
                continue
            if compound['qid'] in matched:
                raise ValueError(f'{feature}: overlapping adduct matches for {compound["qid"]}. Narrow the ppm tolerance.')
            matched.add(compound['qid'])
            points = [dict(filename=level['filename'], level=level['level'], area=area(row, level['filename']))
                      for level in by_mix[compound['mix']]]
            candidate = dict(feature_id=feature, mz=mass, rt=number(row['row retention time'], feature, allow_zero=True),
                             **ion, ppm_error=error, points=points, traces=[])
            compound['candidates'].append(candidate)
    for compound in compounds:
        if not compound['candidates']:
            compound['reason'] = 'No MZmine feature within the target-ion mass tolerance'


def report_root(inputs):
    root = Path(inputs['batch']) / 'results/stats'
    if 'report_name' not in inputs:
        return root
    name = inputs['report_name']
    if not isinstance(name, str) or not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]*', name):
        raise ValueError('Named review requires an alphanumeric workspace name, optionally containing hyphens and underscores')
    return root / 'reviews' / name


def install_review_dashboard(inputs):
    from standards_server import ASSETS
    destination = report_root(inputs) / 'dashboard'
    sources = Path(__file__).resolve().parents[1] / 'dashboard'
    vendor = Path(inputs['batch']) / 'results/stats/dashboard/plotly.min.js'
    if not vendor.is_file():
        raise ValueError('Publish the batch dashboard before installing a separate review')
    destination.mkdir(parents=True, exist_ok=True)
    for filename in ASSETS:
        shutil.copyfile(vendor if filename == vendor.name else sources / filename, destination / filename)


def publish(inputs, report):
    destination = report_root(inputs) / 'standards/report.json'
    write_json(destination, report)
    print(f'{report["stage"]} report: {destination}')


def review(args):
    from standards_ions import extract_traces
    inputs = load_inputs(args.work)
    paths = inputs['paths']
    samples = injections(paths['metadata'], inputs['sample_id_column'])
    compounds = identities(paths['audit'])
    if 'structures' in paths:
        from standards_structures import attach_structures
        attach_structures(compounds, paths['structures'])
    levels = checked_levels(args.work / 'levels.tsv', samples, {item['mix'] for item in compounds})
    ppm = number(args.ppm, 'ppm')
    if ppm >= 1e6:
        raise ValueError('Tolerance must be below one million ppm')
    window = number(args.rt_window, 'retention time half-window in minutes')
    review_file = args.work / 'review.json'
    if review_file.exists():
        raise ValueError('A review exists. Use a new work directory for changes to levels, polarity or search windows.')
    collect_candidates(compounds, levels, samples, paths['quant'], args.polarity, ppm, getattr(args, 'adduct', None))
    files = [args.mzml_dir / row['filename'] for row in levels]
    before = [(path.stat().st_size, path.stat().st_mtime_ns) for path in files]
    raw_hashes = {path.name: checksum(path) for path in files}
    extract_traces(compounds, levels, args.mzml_dir, args.polarity, ppm, window)
    if before != [(path.stat().st_size, path.stat().st_mtime_ns) for path in files]:
        raise ValueError('A chromatogram source changed during review extraction')
    provenance = dict(input_sha256=inputs['sha256'], input_files={name: Path(path).name for name, path in paths.items()},
                      levels_sha256=checksum(args.work / 'levels.tsv'), mzml_sha256=raw_hashes, polarity=args.polarity,
                      adducts=[ion['adduct'] for ion in compounds[0]['targets']],
                      mass_tolerance_ppm=ppm, rt_half_window_min=window, review_environment=environment(),
                      sample_id_column=inputs['sample_id_column'])
    report = dict(schema_version=1, batch=Path(inputs['batch']).name, stage='review', unit='nominal mixture level',
                  levels=levels, provenance=provenance, compounds=compounds)
    if 'report_name' in inputs:
        install_review_dashboard(inputs)
    write_json(review_file, report)
    write_json(args.work / 'review_sha256.json', checksum(review_file))
    publish(inputs, report)


def selected_features(compounds, assignments):
    by_feature = {}
    if set(assignments) != {compound['qid'] for compound in compounds}:
        raise ValueError('assignments.tsv must list every audited QID once')
    for compound in compounds:
        assignment = assignments[compound['qid']]
        feature = assignment['feature_id'].strip()
        evidence = assignment['evidence'].strip()
        if not feature:
            if evidence:
                compound['reason'] = evidence
            continue
        if feature in by_feature:
            other = by_feature[feature][0]
            identity = (f' These standards share formula {other["formula"]} and are possible isomers.'
                        if other['formula'] == compound['formula'] else '')
            raise ValueError(f'Feature {feature} is assigned to both {other["label"]} ({other["qid"]}) and '
                             f'{compound["label"]} ({compound["qid"]}).{identity} Assign this feature to only one standard.')
        if not evidence:
            raise ValueError(f'Feature {feature} for {compound["label"]} ({compound["qid"]}) needs assignment evidence.')
        candidate = next((item for item in compound['candidates'] if item['feature_id'] == feature), None)
        if candidate is None:
            raise ValueError(f'{feature}: feature was not reviewed for {compound["qid"]}')
        if not any(any(value > 0 for value in trace['intensity']) for trace in candidate['traces']):
            raise ValueError(f'{feature}: no positive chromatographic signal in the reviewed standard traces')
        by_feature[feature] = (compound, candidate, assignment)
        compound.update(feature_id=feature, evidence=evidence)
        compound['quantifier_adduct'] = candidate.get('adduct') or compound['adduct']
    return by_feature


def _reviewed_calibration(work):
    inputs = load_inputs(work)
    review_file = work / 'review.json'
    if checksum(review_file) != json.loads((work / 'review_sha256.json').read_text()):
        raise ValueError('Review artifact changed. Prepare a new review.')
    report = json.loads(review_file.read_text())
    provenance = report['provenance']
    if (provenance['levels_sha256'] != checksum(work / 'levels.tsv') or
            provenance['input_sha256'] != inputs['sha256'] or provenance['sample_id_column'] != inputs['sample_id_column']):
        raise ValueError('Inputs or level mapping changed. Prepare a new review.')
    assignments_file = work / 'assignments.tsv'
    assignments = keyed(records(assignments_file, ASSIGNMENT_FIELDS), 'qid', assignments_file)
    return inputs, report, assignments


def _assigned_curves(inputs, compounds, assignments):
    selected = selected_features(compounds, assignments)
    samples = injections(inputs['paths']['metadata'], inputs['sample_id_column'])
    observed = [sample for sample in samples if sample['role'] != 'standard']
    for feature, row in features(inputs['paths']['quant'], samples):
        if feature not in selected:
            continue
        compound, candidate, assignment = selected[feature]
        sample_areas = [dict(**sample, area=area(row, sample['filename'])) for sample in observed]
        yield compound, candidate['points'], sample_areas, assignment


def fitted_report(work):
    from standards_calibration import fit_curve
    inputs, report, assignments = _reviewed_calibration(work)
    for compound, calibrants, sample_areas, assignment in _assigned_curves(inputs, report['compounds'], assignments):
        bounds = [number(assignment[name], name, allow_zero=True) if assignment[name].strip() else None
                  for name in ('min_level', 'max_level')]
        compound.update(fit_curve(calibrants, sample_areas, assignment['weighting'], *bounds))
    report['stage'] = 'fit'
    report['provenance'].update(assignments_sha256=checksum(work / 'assignments.tsv'),
                                review_sha256=checksum(work / 'review.json'), fit_environment=environment())
    return inputs, report


def fit(args):
    publish(*fitted_report(args.work))


def suggest_ranges(args):
    from standards_calibration import suggest_range
    inputs, report, assignments = _reviewed_calibration(args.work)
    compounds = report['compounds']
    suggestions = {
        compound['qid']: suggest_range(calibrants, samples)
        for compound, calibrants, samples, assignment in _assigned_curves(inputs, compounds, assignments)
    }
    flags = ('in_range', 'below_range', 'above_range', 'not_detected')
    output = csv.writer(sys.stdout, delimiter='\t', lineterminator='\n')
    output.writerow(('qid', 'label', 'feature', 'weighting', 'min', 'max', 'levels', 'passing/standards',
                     'six levels', *flags))
    changed = False
    for compound in compounds:
        qid = compound['qid']
        feature = compound.get('feature_id', '')
        prefix = (qid, compound['label'], feature)
        suggestion = suggestions.get(qid)
        if suggestion is None:
            output.writerow((*prefix, 'No passing range' if feature else 'Unassigned'))
            continue
        settings = dict(weighting=suggestion['weighting'], min_level=f"{suggestion['min_level']:g}",
                        max_level=f"{suggestion['max_level']:g}")
        output.writerow((*prefix, *settings.values(), suggestion['levels'],
                         f"{suggestion['passing']}/{suggestion['standards']}",
                         'yes' if suggestion['meets_level_minimum'] else 'no',
                         *(suggestion[flag] for flag in flags)))
        assignment = assignments[qid]
        if args.write and any(assignment[field] != value for field, value in settings.items()):
            assignment.update(settings)
            changed = True
    if changed:
        destination = args.work / 'assignments.tsv'
        staging = destination.with_name(f'.{destination.name}.{uuid4().hex}')
        rows = assignments.values()
        quoting = csv.QUOTE_ALL if any('\r' in value for row in rows for value in row.values()) else csv.QUOTE_MINIMAL
        try:
            write_table(staging, next(iter(rows)).keys(), rows, quoting=quoting)
            staging.replace(destination)
        finally:
            staging.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    prepare = commands.add_parser('propose', help='Write editable levels and QID assignments to a new directory')
    for name in ('batch', 'metadata', 'quant', 'audit'):
        prepare.add_argument('--' + name, type=Path, required=True)
    prepare.add_argument('--sample-id-column', default='sample_id')
    prepare.add_argument('--structures', type=Path, help='Revision-pinned Wikidata structure snapshot')
    prepare.add_argument('--separate-report', action='store_true', help='Publish independently under results/stats/reviews/<workspace name>')
    preview = commands.add_parser('review', help='Publish candidates and extracted standard chromatograms')
    preview.add_argument('--mzml-dir', type=Path, required=True)
    preview.add_argument('--polarity', required=True, choices=('positive', 'negative'))
    preview.add_argument('--adduct', action='append', help='Ion to search, repeatable. Default searches all supported ions of this polarity.')
    preview.add_argument('--ppm', type=float, default=5)
    preview.add_argument('--rt-window', type=float, default=0.3, help='Retention time half-window in minutes')
    calculate = commands.add_parser('fit', help='Fit only reviewed assignments and publish relative sample estimates')
    suggest = commands.add_parser('suggest-ranges', help='Suggest calibration weighting and nominal level bounds')
    suggest.add_argument('--write', action='store_true', help='Save suggestions to assignments.tsv')
    trends = commands.add_parser('trends', help='Build the static compound trends dashboard from the saved fit')
    editor = commands.add_parser('serve', help='Edit the reviewed batch assignments and fit from a local browser')
    editor.add_argument('--port', type=int, default=8094)
    for command in (prepare, preview, calculate, suggest, editor, trends):
        command.add_argument('--work', type=Path, required=True)
    args = parser.parse_args()
    try:
        if args.command == 'serve':
            from standards_server import serve
            serve(args)
        elif args.command == 'trends':
            from standards_trends import build_trends
            print(build_trends(args.work) / 'index.html')
        else:
            {'propose': propose, 'review': review, 'fit': fit, 'suggest-ranges': suggest_ranges}[args.command](args)
    except (OSError, ValueError, ImportError) as error:
        parser.exit(1, f'{args.command}: {error}\n')


if __name__ == '__main__':
    main()
