import csv
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest
from xml.etree import ElementTree


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from standards_trends import build_trends


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path, data):
    path.write_text(json.dumps(data), encoding='utf-8')


class CompoundTrends(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.batch = Path(temporary.name) / 'batch'
        self.work = self.batch / 'recipes' / 'named'
        self.work.mkdir(parents=True)
        self.report_path = self.batch / 'results/stats/reviews/named/standards/report.json'
        self.report_path.parent.mkdir(parents=True)
        self.output = self.batch / 'results/stats/compound-trends'
        self.metadata = self.batch / 'metadata.tsv'
        with self.metadata.open('w', newline='', encoding='utf-8') as stream:
            writer = csv.writer(stream, delimiter='\t')
            writer.writerow(['filename', 'sample_type', 'original_sample_id', 'ATTRIBUTE_field_observation_subject',
                             'ATTRIBUTE_col_family', 'ATTRIBUTE_soil_type', 'collector', 'latitude'])
            writer.writerows([
                ['second.mzML', 'sample', 'shared-id', 'Root', 'NA', 'Clay', 'Private Person', '50.1209'],
                ['first.mzML', 'sample', 'shared-id', 'Leaf', 'Rose family', '', 'Private Person', '50.1209'],
                ['qc.mzML', 'QC', 'Control', 'QC part', '', '', '', ''],
                ['blank.mzML', 'blank', 'Solvent', '', '', '', '', ''],
                ['standard.mzML', 'standard', 'Reference', '', '', '', '', ''],
            ])
        self.assignments = self.work / 'assignments.tsv'
        self.assignments.write_text('qid\tfeature_id\tevidence\tweighting\tmin_level\tmax_level\n'
                                    'Q10\t42\tPrivate review evidence\tnone\t\t\nQ20\t\t\tnone\t\t\n')
        self.levels = self.work / 'levels.tsv'
        self.levels.write_text('filename\tmix\tlevel\nstandard.mzML\tA\t1\n')
        save(self.work / 'inputs.json', dict(batch='../..', paths={'metadata': 'metadata.tsv'},
             sha256={'metadata': digest(self.metadata)}, sample_id_column='original_sample_id', report_name='named'))
        reviewed = [dict(qid='Q10', label='Ethanol', formula='C2H6O', revision='501',
                         reference_structure={'property': 'P233', 'smiles': 'CCO'},
                         candidates=[{'feature_id': '42', 'adduct': '[M+Na]+'}]),
                    dict(qid='Q20', label='Unassigned', formula='CH4', revision='777',
                         reference_structure=None, candidates=[])]
        for compound in reviewed:
            compound.update(status='unresolved', model=None, samples=[], feature_id=None)
        self.review = dict(schema_version=1, batch='batch', stage='review', unit='nominal mixture level',
                           provenance=dict(input_sha256={'metadata': digest(self.metadata)},
                                           input_files={'metadata': 'metadata.tsv'}, levels_sha256=digest(self.levels),
                                           sample_id_column='original_sample_id'), compounds=reviewed)
        self.review_path = self.work / 'review.json'
        save(self.review_path, self.review)
        save(self.work / 'review_sha256.json', digest(self.review_path))
        self.fit = json.loads(self.review_path.read_bytes())
        self.fit['stage'] = 'fit'
        self.fit['provenance'].update(assignments_sha256=digest(self.assignments), review_sha256=digest(self.review_path))
        self.fit['compounds'][0].update(status='fitted', model={'slope': 3, 'intercept': 1}, feature_id='42',
            quantifier_adduct='[M+Na]+', evidence='Private review evidence', samples=[
                dict(filename='first.mzML', role='sample', sample_id='shared-id', area=7, estimate=2, flag='in_range'),
                dict(filename='qc.mzML', role='QC', sample_id='Control', area=19, estimate=None, flag='above_range'),
                dict(filename='second.mzML', role='sample', sample_id='shared-id', area=0, estimate=None, flag='not_detected'),
                dict(filename='blank.mzML', role='blank', sample_id='Solvent', area=None, estimate=None, flag='not_detected'),
            ])
        save(self.report_path, self.fit)

    def test_named_fit_publishes_each_injection_with_its_own_public_groups(self):
        build_trends(self.work)
        text = (self.output / 'data.json').read_text()
        data = json.loads(text)
        self.assertEqual((data['schema_version'], data['batch'], data['unit']), (1, 'batch', 'nominal mixture level'))
        self.assertEqual({group['key']: group['label'] for group in data['groups']}, {
            'ATTRIBUTE_field_observation_subject': 'Plant part', 'ATTRIBUTE_col_family': 'Family',
            'ATTRIBUTE_soil_type': 'Soil type'})
        fitted, unresolved = data['compounds']
        self.assertEqual((fitted['qid'], fitted['revision'], fitted['feature_id'], fitted['adduct']),
                         ('Q10', '501', '42', '[M+Na]+'))
        self.assertEqual(fitted['samples'], [
            dict(filename='first.mzML', sample_id='shared-id', area=7, estimate=2, flag='in_range', groups={
                'ATTRIBUTE_field_observation_subject': 'Leaf', 'ATTRIBUTE_col_family': 'Rose family', 'ATTRIBUTE_soil_type': None}),
            dict(filename='second.mzML', sample_id='shared-id', area=0, estimate=None, flag='not_detected', groups={
                'ATTRIBUTE_field_observation_subject': 'Root', 'ATTRIBUTE_col_family': None, 'ATTRIBUTE_soil_type': 'Clay'})])
        self.assertEqual((unresolved['qid'], unresolved['status'], unresolved['samples'], unresolved['depiction']),
                         ('Q20', 'unresolved', [], None))
        self.assertEqual(fitted['depiction'], 'structures/Q10.svg')
        drawing = ElementTree.parse(self.output / fitted['depiction'])
        self.assertIsNotNone(drawing.find('.//{http://www.w3.org/2000/svg}path'))
        for filename in ('index.html', 'trends.js', 'trends.css'):
            self.assertEqual((self.output / filename).read_bytes(), (ROOT / 'dashboard/compound-trends' / filename).read_bytes())
        for private in ('Private Person', '50.1209', 'collector', 'latitude', 'Private review evidence',
                        'standard.mzML', 'qc.mzML', 'blank.mzML', 'QC part', str(self.batch)):
            self.assertNotIn(private, text)
        provenance = data['provenance']
        self.assertEqual(provenance['fit_sha256'], digest(self.report_path))
        self.assertEqual(provenance['review_sha256'], digest(self.review_path))
        self.assertEqual(provenance['assignments_sha256'], digest(self.assignments))
        self.assertEqual(provenance['levels_sha256'], digest(self.levels))
        self.assertEqual(provenance['metadata_sha256'], digest(self.metadata))
        from rdkit import rdBase
        self.assertEqual(provenance['renderer_version'], rdBase.rdkitVersion)

    def test_refuses_stale_artifacts_without_replacing_previous_publication(self):
        self.output.mkdir()
        previous = self.output / 'data.json'
        previous.write_text('previous publication')
        for path, detail in ((self.assignments, 'assignments'), (self.levels, 'levels'), (self.metadata, 'metadata'),
                             (self.review_path, 'review'), (self.work / 'review_sha256.json', 'review')):
            with self.subTest(path=path.name):
                original = path.read_bytes()
                path.write_bytes(b'"incorrect review digest"' if path.name == 'review_sha256.json' else original + b'\n')
                try:
                    with self.assertRaisesRegex(ValueError, detail):
                        build_trends(self.work)
                    self.assertEqual(previous.read_text(), 'previous publication')
                finally:
                    path.write_bytes(original)

    def test_published_fit_must_belong_to_the_private_review_and_same_batch(self):
        for field, value in [('stage', 'review'), ('batch', 'different-batch'), ('schema_version', 2),
                             ('unit', 'mg/mL')]:
            with self.subTest(field=field):
                save(self.report_path, dict(self.fit, **{field: value}))
                with self.assertRaises(ValueError):
                    build_trends(self.work)
        for field, value in [('input_sha256', {'metadata': 'wrong'}), ('review_sha256', 'wrong'),
                             ('sample_id_column', 'other_id'), ('levels_sha256', 'wrong'), ('assignments_sha256', 'wrong')]:
            with self.subTest(field=field):
                save(self.report_path, dict(self.fit, provenance=dict(self.fit['provenance'], **{field: value})))
                with self.assertRaises(ValueError):
                    build_trends(self.work)
        for field, value in [('qid', '../elsewhere'), ('reference_structure', {'property': 'P233', 'smiles': 'CC'})]:
            with self.subTest(field=field):
                first, second = self.fit['compounds']
                save(self.report_path, dict(self.fit, compounds=[dict(first, **{field: value}), second]))
                with self.assertRaises(ValueError):
                    build_trends(self.work)
        save(self.report_path, dict(self.fit, compounds=self.fit['compounds'][:1]))
        with self.assertRaises(ValueError):
            build_trends(self.work)
        self.assertFalse(self.output.exists())

    def test_exact_filename_join_rejects_incomplete_duplicate_or_conflicting_observations(self):
        compound = self.fit['compounds'][0]
        first, quality_control, second, blank = compound['samples']
        for description, rows in {
            'missing blank': [first, quality_control, second],
            'missing biological injection': [first, quality_control, blank],
            'duplicate injection': [first, quality_control, first, blank],
            'filename case changed': [dict(first, filename='First.mzML'), quality_control, second, blank],
            'standard included': [first, quality_control, second, blank, dict(first, filename='standard.mzML')],
            'conflicting role': [first, dict(quality_control, role='sample'), second, blank],
            'conflicting identifier': [dict(first, sample_id='another'), quality_control, second, blank],
        }.items():
            with self.subTest(description=description):
                compound['samples'] = rows
                save(self.report_path, self.fit)
                with self.assertRaises(ValueError):
                    build_trends(self.work)
                self.assertFalse(self.output.exists())

    def save_revised_fixture(self):
        inputs_path = self.work / 'inputs.json'
        inputs = json.loads(inputs_path.read_bytes())
        inputs['sha256']['metadata'] = digest(self.metadata)
        save(inputs_path, inputs)
        self.review['provenance']['input_sha256'] = inputs['sha256']
        save(self.review_path, self.review)
        save(self.work / 'review_sha256.json', digest(self.review_path))
        self.fit['provenance'].update(input_sha256=inputs['sha256'], review_sha256=digest(self.review_path))
        save(self.report_path, self.fit)

    def test_duplicate_metadata_filename_is_ambiguous_even_if_values_agree(self):
        lines = self.metadata.read_text().splitlines()
        self.metadata.write_text('\n'.join([*lines, lines[1]]) + '\n')
        self.save_revised_fixture()
        with self.assertRaisesRegex(ValueError, 'duplicate filename'):
            build_trends(self.work)
        self.assertFalse(self.output.exists())

    def test_invalid_archived_structure_keeps_last_complete_bundle(self):
        self.output.mkdir()
        previous = self.output / 'data.json'
        previous.write_text('previous publication')
        for source in (self.review, self.fit):
            source['compounds'][1]['reference_structure'] = {'smiles': 'C1CC', 'property': 'P233'}
        self.save_revised_fixture()
        with self.assertRaisesRegex(ValueError, 'Q20.*SMILES'):
            build_trends(self.work)
        self.assertEqual(previous.read_text(), 'previous publication')
        self.assertFalse((self.output / 'structures/Q10.svg').exists())

    def test_preserves_missing_and_out_of_range_areas_and_omits_withheld_responses(self):
        compound = self.fit['compounds'][0]
        first, _, second, _ = compound['samples']
        first.update(area=80, estimate=None, flag='above_range')
        second.update(area=None, estimate=None, flag='not_detected')
        save(self.report_path, self.fit)
        build_trends(self.work)
        data = json.loads((self.output / 'data.json').read_bytes())
        self.assertEqual([(row['area'], row['estimate'], row['flag']) for row in data['compounds'][0]['samples']],
                         [(80, None, 'above_range'), (None, None, 'not_detected')])
        compound.update(status='withheld', model=None)
        for row in compound['samples']:
            if row['area']:
                row.update(estimate=None, flag='no_curve')
        save(self.report_path, self.fit)
        build_trends(self.work)
        card = json.loads((self.output / 'data.json').read_bytes())['compounds'][0]
        self.assertEqual((card['status'], card['feature_id'], card['samples']), ('withheld', '42', []))

    def test_refuses_to_publish_a_different_quantifier_or_inconsistent_measurement(self):
        compound = self.fit['compounds'][0]
        for changes in [dict(feature_id='99'), dict(quantifier_adduct='[M+H]+'), dict(model=None)]:
            with self.subTest(changes=changes):
                save(self.report_path, dict(self.fit, compounds=[dict(compound, **changes), self.fit['compounds'][1]]))
                with self.assertRaises(ValueError):
                    build_trends(self.work)
        for changes in [dict(area=-1), dict(area=True), dict(flag='above_range'), dict(flag='unknown'),
                        dict(estimate=None), dict(estimate='2')]:
            with self.subTest(changes=changes):
                first, *others = compound['samples']
                changed = dict(compound, samples=[dict(first, **changes), *others])
                save(self.report_path, dict(self.fit, compounds=[changed, self.fit['compounds'][1]]))
                with self.assertRaises(ValueError):
                    build_trends(self.work)
