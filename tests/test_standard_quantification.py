import base64
import csv
import json
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import unittest


COMMAND = Path(__file__).resolve().parents[1] / 'scripts' / 'standard_quantification.py'


def table(path, header, rows, delimiter='\t'):
    with path.open('w', newline='') as output:
        writer = csv.writer(output, delimiter=delimiter)
        writer.writerow(header)
        writer.writerows(rows)


def small_spectrum(path, mass=287.055014):
    def array(value, accession, name):
        data = base64.b64encode(struct.pack('<d', value)).decode()
        return f'<binaryDataArray encodedLength="12"><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="{accession}" name="{name}"/><binary>{data}</binary></binaryDataArray>'
    arrays = array(mass, 'MS:1000514', 'm/z array') + array(123, 'MS:1000515', 'intensity array')
    path.write_text(f'<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0"><run id="test"><spectrumList count="1"><spectrum id="scan=1" index="0" defaultArrayLength="1"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/><cvParam cvRef="MS" accession="MS:1000130" name="positive scan"/><scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="4.2" unitCvRef="UO" unitAccession="UO:0000031" unitName="minute"/></scan></scanList><binaryDataArrayList count="2">{arrays}</binaryDataArrayList></spectrum></spectrumList></run></mzML>')


class StandardWorkflow(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.batch = Path(self.temporary.name) / 'batch'
        self.batch.mkdir()
        self.work = self.batch / 'recipe'
        self.audit = self.batch / 'audit.tsv'
        table(self.audit, ['mix', 'wikidata_qid', 'wikidata_label', 'wikidata_formula', 'wikidata_revision', 'reported_m_minus_h_mz'], [['FL1', 'Q393336', 'kaempferol', 'C15H10O6', '2563900711', '285.04046'], ['FL1', 'Q415011', 'luteolin', 'C15H10O6', '2520076452', '285.04046']])
        self.meta = self.batch / 'metadata.tsv'
        identifiers = ['FL_10', 'FL_0-5', 'FL_1', 'leaf', 'control', 'solvent']
        self.files = [name + '.mzML' for name in identifiers]
        table(self.meta, ['filename', 'sample_type', 'original_sample_id'], zip(self.files, ['standard'] * 3 + ['sample', 'QC', 'blank'], identifiers))
        for name in self.files[:3]:
            small_spectrum(self.batch / name)
        self.quant = self.batch / 'areas.csv'
        table(self.quant, ['row ID', 'row m/z', 'row retention time'] + [name + ' Peak area' for name in self.files], [['482', 287.055014, 4.2, 105, 10, 15, 55, 200, 0]], ',')

    def invoke(self, *arguments, success=True):
        result = subprocess.run([sys.executable, str(COMMAND), *map(str, arguments), '--work', str(self.work)], capture_output=True, text=True, timeout=30)
        if success:
            self.assertEqual(result.returncode, 0, result.stderr)
        else:
            self.assertNotEqual(result.returncode, 0)
        return result

    def propose(self):
        return self.invoke('propose', '--batch', self.batch, '--audit', self.audit, '--metadata', self.meta, '--quant', self.quant, '--sample-id-column', 'original_sample_id')

    def test_review_then_fit_exact_curve_only_for_assigned_standard(self):
        self.propose()
        self.invoke('review', '--mzml-dir', self.batch, '--polarity', 'positive')
        report = self.batch / 'results/stats/standards/report.json'
        draft = json.loads(report.read_text())
        self.assertEqual([row['level'] for row in draft['levels']], [0.5, 1, 10])
        self.assertEqual([row['mix'] for row in draft['levels']], ['FL1'] * 3)
        for compound in draft['compounds']:
            self.assertIsNone(compound['model'])
            candidate, = compound['candidates']
            self.assertEqual(candidate['traces'][0]['intensity'], [123])
        assignments = self.work / 'assignments.tsv'
        with assignments.open() as source:
            reader = csv.DictReader(source, delimiter='\t')
            fields = reader.fieldnames
            rows = list(reader)
        rows[0].update(feature_id='482', evidence='Individual standard coelution at 4.20 min')
        table(assignments, fields, ([row[key] for key in fields] for row in rows))
        self.invoke('fit')
        fitted, unresolved = json.loads(report.read_text())['compounds']
        self.assertAlmostEqual(fitted['samples'][0]['estimate'], 5)
        self.assertIsNone(fitted['samples'][1]['estimate'])
        self.assertIsNone(unresolved['model'])
        self.assertEqual(unresolved['samples'], [])
        rows[1].update(feature_id='482', evidence='Same peak')
        table(assignments, fields, ([row[key] for key in fields] for row in rows))
        warning = self.invoke('fit', success=False).stderr
        for detail in ('482', 'kaempferol (Q393336)', 'luteolin (Q415011)', 'possible isomers', 'C15H10O6'):
            self.assertIn(detail, warning)
        self.assertEqual(json.loads(report.read_text())['compounds'][0]['status'], 'fitted')
        self.quant.write_text(self.quant.read_text() + '\n')
        self.assertIn('changed', self.invoke('fit', success=False).stderr)

    def test_suggest_ranges_writes_only_suggested_settings_for_fit(self):
        self.propose()
        self.invoke('review', '--mzml-dir', self.batch, '--polarity', 'positive')
        report = self.batch / 'results/stats/standards/report.json'
        review = report.read_bytes()
        assignments = self.work / 'assignments.tsv'
        fields = ['qid', 'feature_id', 'evidence', 'weighting', 'min_level', 'max_level']
        unassigned = ['Q415011', '', 'Identity unresolved', '1/x', '2', '8']
        assigned = ['Q393336', '482', 'Individual standard coelution at 4.20 min', '1/x2', '1', '1.5']
        table(assignments, fields, [unassigned, assigned])
        original = assignments.read_bytes()

        preview = self.invoke('suggest-ranges').stdout
        self.assertEqual(assignments.read_bytes(), original)
        self.assertEqual(self.invoke('suggest-ranges', '--write').stdout, preview)
        self.assertIn('Q393336\tkaempferol\t482\tnone\t0.5\t10\t3\t3/3\tno\t1\t0\t0\t0', preview)
        self.assertIn('Q415011\tluteolin\t\tUnassigned', preview)
        self.assertEqual(report.read_bytes(), review)
        with assignments.open() as source:
            self.assertEqual(list(csv.reader(source, delimiter='\t')),
                             [fields, unassigned, [*assigned[:3], 'none', '0.5', '10']])

        self.invoke('fit')
        fitted, unresolved = json.loads(report.read_text())['compounds']
        self.assertEqual(fitted['status'], 'fitted')
        self.assertEqual(fitted['model']['weighting'], 'none')
        self.assertEqual((fitted['model']['min_level'], fitted['model']['max_level']), (0.5, 10))
        self.assertIsNone(unresolved['model'])

    def test_sodium_quantifier_keeps_the_two_responses_separate(self):
        for name in self.files[:3]:
            small_spectrum(self.batch / name, 309.036958)
        with self.quant.open('a', newline='') as output:
            csv.writer(output).writerow(['512', 309.036958, 4.2, 210, 20, 30, 60, 400, 0])
        structures = self.batch / 'structures.json'
        structures.write_text(json.dumps({'schema': 'wikidata-structures-v1', 'items': {
            'Q393336': {'revision': '2563900711', 'reference_structure': None},
            'Q415011': {'revision': '2520076452', 'reference_structure': None}}}))
        self.invoke('propose', '--batch', self.batch, '--audit', self.audit, '--metadata', self.meta,
                    '--quant', self.quant, '--sample-id-column', 'original_sample_id', '--structures', structures,
                    '--separate-report')
        primary = self.batch / 'results/stats/dashboard'
        primary.mkdir(parents=True)
        (primary / 'plotly.min.js').write_text('/* fixture vendor asset */')
        self.invoke('review', '--mzml-dir', self.batch, '--polarity', 'positive', '--adduct', '[M+H]+', '--adduct', '[M+Na]+')
        assignments = self.work / 'assignments.tsv'
        with assignments.open() as source:
            reader = csv.DictReader(source, delimiter='\t')
            rows, fields = list(reader), reader.fieldnames
        rows[0].update(feature_id='512', evidence='Confirmed sodiated standard at 4.2 min')
        table(assignments, fields, ([row[key] for key in fields] for row in rows))
        self.invoke('fit')
        results = self.batch / 'results/stats'
        self.assertFalse((results / 'standards/report.json').exists())
        fitted = json.loads((results / 'reviews/recipe/standards/report.json').read_text())['compounds'][0]
        self.assertEqual([(row['feature_id'], row['adduct']) for row in fitted['candidates']], [('482', '[M+H]+'), ('512', '[M+Na]+')])
        self.assertEqual(fitted['quantifier_adduct'], '[M+Na]+')
        self.assertAlmostEqual(fitted['samples'][0]['estimate'], 2.5)

    def test_reviewed_batch_can_be_relocated_and_fitted_offline(self):
        self.propose()
        self.invoke('review', '--mzml-dir', self.batch, '--polarity', 'positive')
        relocated = self.batch.rename(self.batch.with_name('other-checkout'))
        self.work = relocated / 'recipe'
        self.invoke('fit')
        inputs = json.loads((self.work / 'inputs.json').read_text())
        self.assertEqual(inputs['batch'], '..')
        self.assertEqual(inputs['paths']['audit'], 'audit.tsv')
        report = json.loads((relocated / 'results/stats/standards/report.json').read_text())
        self.assertEqual(report['stage'], 'fit')

    def test_preparation_preserves_user_edits(self):
        self.propose()
        levels = self.work / 'levels.tsv'
        levels.write_text('reviewed by analyst\n')
        self.invoke('propose', '--batch', self.batch, '--audit', self.audit, '--metadata', self.meta, '--quant', self.quant, '--sample-id-column', 'original_sample_id', success=False)
        self.assertEqual(levels.read_text(), 'reviewed by analyst\n')
