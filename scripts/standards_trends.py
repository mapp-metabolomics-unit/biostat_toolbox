"""Publish biological injection trends from a saved external-standard fit."""

import hashlib
import json
from math import inf
from pathlib import Path
import re
import shutil
from tempfile import TemporaryDirectory

from rdkit import Chem, rdBase
from rdkit.Chem.Draw import rdMolDraw2D

from standard_quantification import checksum, load_inputs, report_root, write_json
from standards_inputs import keyed, records


ASSETS = Path(__file__).resolve().parents[1] / 'dashboard/compound-trends'
IDENTITY = ('qid', 'label', 'formula', 'revision')
GROUP_LABELS = {
    'ATTRIBUTE_field_observation_subject': 'Plant part',
    'ATTRIBUTE_part': 'Plant part',
    'ATTRIBUTE_col_scientific_name': 'Scientific name',
    'ATTRIBUTE_col_order': 'Order',
    'ATTRIBUTE_col_family': 'Family',
    'ATTRIBUTE_col_genus': 'Genus',
}


def _read_artifact(path):
    content = path.read_bytes()
    return json.loads(content), hashlib.sha256(content).hexdigest()


def _adduct(compound):
    if compound['feature_id'] is not None:
        return compound.get('quantifier_adduct') or compound.get('adduct')
    return None


def _check_compounds(review, report, assignment_file):
    reviewed = keyed(review['compounds'], 'qid', 'review')
    fitted = keyed(report['compounds'], 'qid', 'fit')
    assignments = keyed(records(assignment_file, ('qid', 'feature_id')), 'qid', assignment_file)
    if not fitted.keys() == reviewed.keys() == assignments.keys():
        raise ValueError('Saved fit, assignments and private review contain different QIDs')
    for identifier, compound in fitted.items():
        archived = reviewed[identifier]
        if (not re.fullmatch(r'Q[1-9][0-9]*', identifier) or
                any(compound.get(name) != archived.get(name) for name in (*IDENTITY, 'reference_structure'))):
            raise ValueError(f'{identifier}: identity or structure differs from private review')
        feature = assignments[identifier]['feature_id'].strip() or None
        if feature != compound['feature_id']:
            raise ValueError(f'{identifier}: quantifier feature differs from assignments.tsv')
        if feature is not None:
            candidate = next((item for item in archived['candidates'] if item['feature_id'] == feature), None)
            ion = (candidate.get('adduct') or archived.get('adduct')) if candidate else None
            if not ion or ion != _adduct(compound):
                raise ValueError(f'{identifier}: quantifier ion does not match the reviewed feature')


def _saved_fit(work, inputs):
    review, review_digest = _read_artifact(work / 'review.json')
    report, fit_digest = _read_artifact(report_root(inputs) / 'standards/report.json')
    if review_digest != json.loads((work / 'review_sha256.json').read_bytes()):
        raise ValueError('The private review digest no longer matches review.json')
    batch = Path(inputs['batch']).name
    for artifact, stage in ((review, 'review'), (report, 'fit')):
        if (artifact.get('stage') != stage or artifact.get('batch') != batch or
                artifact.get('schema_version') != 1 or artifact.get('unit') != 'nominal mixture level'):
            raise ValueError(f'Expected a schema 1 {stage} for {batch} in nominal mixture levels')
    levels_digest = checksum(work / 'levels.tsv')
    assignments_digest = checksum(work / 'assignments.tsv')
    for artifact in (review, report):
        source = artifact['provenance']
        if source.get('levels_sha256') != levels_digest:
            raise ValueError('Saved levels do not match levels.tsv. Prepare the matching review and fit.')
        if (source.get('input_sha256') != inputs['sha256'] or
                source.get('sample_id_column') != inputs['sample_id_column']):
            raise ValueError('Saved input hashes or sample identifier column differ from the current workspace')
    if report['provenance'].get('review_sha256') != review_digest:
        raise ValueError('Saved fit does not match review.json')
    if report['provenance'].get('assignments_sha256') != assignments_digest:
        raise ValueError('Saved fit does not match assignments.tsv. Save a fit for the current assignment sheet.')
    _check_compounds(review, report, work / 'assignments.tsv')
    provenance = dict(fit_sha256=fit_digest, review_sha256=review_digest, levels_sha256=levels_digest,
                      assignments_sha256=assignments_digest, metadata_sha256=inputs['sha256']['metadata'],
                      renderer='RDKit', renderer_version=rdBase.rdkitVersion)
    return report, provenance


def _metadata(inputs):
    path = inputs['paths']['metadata']
    identifier = inputs['sample_id_column']
    groups = None
    filenames = set()
    injections = {}
    for row in records(path, ('filename', 'sample_type', identifier)):
        if groups is None:
            groups = [{'key': name, 'label': GROUP_LABELS.get(name) or name.removeprefix('ATTRIBUTE_').replace('_', ' ').capitalize()}
                      for name in row if name.startswith('ATTRIBUTE_') and name != 'ATTRIBUTE_']
        filename, role = row['filename'], row['sample_type']
        if not filename or filename in filenames:
            raise ValueError(f'{path}: empty or duplicate filename {filename!r}')
        filenames.add(filename)
        if Path(filename).name != filename or filename in ('.', '..') or not row[identifier].strip():
            raise ValueError(f'{path}: expected a filename basename and a sample identifier')
        if role == 'standard':
            continue
        if role not in ('sample', 'QC', 'blank'):
            raise ValueError(f'{filename}: unknown injection role {role!r}')
        values = {}
        if role == 'sample':
            for group in groups:
                name = group['key']
                value = row[name].strip()
                values[name] = None if value in ('', 'NA', 'N/A') else value
        injections[filename] = dict(role=role, sample_id=row[identifier], groups=values)
    if groups is None:
        raise ValueError(f'{path}: no injection metadata')
    return injections, groups


def _depict(directory, compound):
    structure = compound.get('reference_structure')
    if structure is None:
        return None
    molecule = Chem.MolFromSmiles(structure['smiles'])
    if molecule is None or not molecule.GetNumAtoms():
        raise ValueError(f"{compound['qid']}: RDKit could not read the archived SMILES")
    drawing = rdMolDraw2D.MolDraw2DSVG(320, 220)
    rdMolDraw2D.PrepareAndDrawMolecule(drawing, molecule)
    drawing.FinishDrawing()
    relative = f"structures/{compound['qid']}.svg"
    (directory / relative).write_text(drawing.GetDrawingText(), encoding='utf-8')
    return relative


def _check_measurement(sample, status):
    area, estimate, flag = sample['area'], sample['estimate'], sample['flag']
    for value in (area, estimate):
        if value is not None and (type(value) not in (float, int) or not 0 <= value < inf):
            raise ValueError(f"{sample['filename']}: invalid saved area or estimate")
    if area in (None, 0):
        flags = ('not_detected',)
    elif status == 'withheld':
        flags = ('no_curve',)
    else:
        flags = ('below_range', 'in_range', 'above_range')
    if flag not in flags or (flag == 'in_range') != (estimate is not None):
        raise ValueError(f"{sample['filename']}: saved area or estimate disagrees with range flag {flag!r}")


def _samples(compound, injections):
    identifier = compound['qid']
    status = compound['status']
    if (status == 'fitted') != (compound['model'] is not None):
        raise ValueError(f'{identifier}: saved model disagrees with fit status')
    if status == 'unresolved' and not compound['samples'] and compound['feature_id'] is None:
        return []
    if status not in ('fitted', 'withheld') or not compound['feature_id']:
        raise ValueError(f'{identifier}: inconsistent fit status or quantifier')
    observations = {}
    if compound['samples']:
        observations = keyed(compound['samples'], 'filename', identifier)
    if observations.keys() != injections.keys():
        differences = sorted(observations.keys() ^ injections.keys())
        raise ValueError(f'{identifier}: fit and metadata injection filenames differ at {differences}')
    public = []
    for filename, sample in observations.items():
        injection = injections[filename]
        if sample.get('role') != injection['role'] or sample.get('sample_id') != injection['sample_id']:
            raise ValueError(f'{identifier}, {filename}: fit and metadata injection roles or sample identifiers differ')
        _check_measurement(sample, status)
        if status == 'fitted' and injection['role'] == 'sample':
            row = {name: sample[name] for name in ('filename', 'sample_id', 'area', 'estimate', 'flag')}
            row['groups'] = injection['groups']
            public.append(row)
    return public


def _card(compound, injections, directory):
    card = {name: compound[name] for name in (*IDENTITY, 'status', 'feature_id')}
    card.update(adduct=_adduct(compound),
                samples=_samples(compound, injections), depiction=_depict(directory, compound))
    return card


def build_trends(work):
    """Write an offline dashboard from the published fit and return its directory."""
    work = Path(work)
    inputs = load_inputs(work)
    report, provenance = _saved_fit(work, inputs)
    injections, groups = _metadata(inputs)
    destination = Path(inputs['batch']) / 'results/stats/compound-trends'
    with TemporaryDirectory(dir=destination.parent, prefix='.compound-trends-') as temporary:
        parent = Path(temporary)
        bundle = parent / 'bundle'
        (bundle / 'structures').mkdir(parents=True)
        cards = [_card(compound, injections, bundle) for compound in report['compounds']]
        write_json(bundle / 'data.json', dict(schema_version=1, batch=report['batch'], unit=report['unit'],
                                              groups=groups, compounds=cards, provenance=provenance))
        for filename in ('index.html', 'trends.css', 'trends.js'):
            shutil.copyfile(ASSETS / filename, bundle / filename)
        previous = parent / 'previous'
        if destination.exists():
            destination.rename(previous)
        try:
            bundle.rename(destination)
        finally:
            if previous.exists() and not destination.exists():
                previous.rename(destination)
    return destination
