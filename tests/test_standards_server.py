from concurrent.futures import ThreadPoolExecutor
from copy import deepcopy
import http.client
import json
from pathlib import Path
import shutil
import sys
import tempfile
import threading
import unittest
from types import SimpleNamespace
from uuid import uuid4

from test_standard_quantification import small_spectrum, table

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import standard_quantification as workflow
from standards_server import create_server


class ReviewService(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.batch = Path(temporary.name) / 'batch'
        self.batch.mkdir()
        self.work = self.batch / 'recipes' / 'standards'
        self.stats = self.batch / 'results/stats'
        self.report = self.stats / 'standards/report.json'
        metadata, audit, quant = (self.batch / name for name in ('metadata.tsv', 'audit.tsv', 'quant.csv'))
        names = ['FL_1', 'FL_2', 'FL_3', 'sample']
        filenames = [name + '.mzML' for name in names]
        table(metadata, ['filename', 'sample_type', 'original_sample_id'], zip(filenames, ['standard'] * 3 + ['sample'], names))
        table(audit, ['mix', 'wikidata_qid', 'wikidata_label', 'wikidata_formula', 'wikidata_revision'],
              [['FL1', 'Q393336', 'kaempferol', 'C15H10O6', '1'], ['FL1', 'Q415011', 'luteolin', 'C15H10O6', '2']])
        table(quant, ['row ID', 'row m/z', 'row retention time'] + [name + ' Peak area' for name in filenames],
              [['482', 287.055014, 4.2, 10, 20, 30, 25], ['483', 287.055014, 4.22, 10, 20, 30, -1]], ',')
        for name in filenames[:3]:
            small_spectrum(self.batch / name)
        workflow.propose(SimpleNamespace(work=self.work, batch=self.batch, audit=audit, quant=quant,
                                         metadata=metadata, sample_id_column='original_sample_id'))
        workflow.review(SimpleNamespace(work=self.work, mzml_dir=self.batch, polarity='positive', ppm=5, rt_window=0.3))
        dashboard = self.stats / 'dashboard'
        dashboard.mkdir()
        for name in ('standards.html', 'standards.js', 'standards.css', 'dashboard.css', 'plotly.min.js'):
            (dashboard / name).write_text(name)
        self.server = create_server(self.work, 0)
        self.addCleanup(self.server.server_close)
        self.server.timeout = 0.05
        stopped = threading.Event()

        def listen():
            while not stopped.is_set():
                self.server.handle_request()

        listener = threading.Thread(target=listen, daemon=True)
        listener.start()
        self.addCleanup(listener.join, 2)
        self.addCleanup(stopped.set)
        self.origin = f'http://127.0.0.1:{self.server.server_port}'

    def request(self, path, body=None, *, token=None, origin=None, host=None):
        identifier = str(uuid4())
        headers = {'Authorization': 'Bearer ' + (self.server.token if token is None else token),
                   'X-Request-ID': identifier}
        if host is not None:
            headers['Host'] = host
        if body is not None:
            headers.update({'Content-Type': 'application/json', 'Origin': self.origin if origin is None else origin})
        connection = http.client.HTTPConnection(*self.server.server_address, timeout=5)
        try:
            connection.request('GET' if body is None else 'POST', path,
                               json.dumps(body).encode() if body is not None else None, headers)
            response = connection.getresponse()
            content = response.read()
            if path.startswith('/api/'):
                self.assertEqual(response.getheader('X-Request-ID'), identifier)
                content = json.loads(content)
            return response.status, content
        finally:
            connection.close()

    def test_token_reads_assignment_draft(self):
        status, result = self.request('/api/assignments', token='expired')
        self.assertEqual(status, 401)
        self.assertIn('error', result)
        status, draft = self.request('/api/assignments')
        self.assertEqual(status, 200)
        self.assertEqual([row['qid'] for row in draft['rows']], ['Q393336', 'Q415011'])
        self.assertRegex(draft['version'], r'^[a-f0-9]{64}$')

    def test_save_fit_and_recover_from_failed_fit(self):
        _, draft = self.request('/api/assignments')
        before = self.report.read_bytes()
        draft['rows'][0].update(feature_id='482', evidence='Coeluted with reference at 4.2 min\nNo interference')
        status, saved = self.request('/api/assignments', draft)
        self.assertEqual(status, 200, saved)
        self.assertNotEqual(saved['version'], draft['version'])
        self.assertEqual(saved['rows'], draft['rows'])
        self.assertEqual(self.report.read_bytes(), before)
        self.assertEqual(self.request('/api/assignments'), (200, saved))
        self.assertEqual(self.request('/api/fit', {'version': draft['version']})[0], 409)
        self.assertEqual(self.request('/api/fit', {'version': saved['version']}), (200, {'version': saved['version']}))
        status, report = self.request('/standards/report.json')
        self.assertEqual(status, 200)
        fitted = json.loads(report)
        self.assertEqual(fitted['stage'], 'fit')
        self.assertEqual(fitted['provenance']['assignments_sha256'], saved['version'])
        self.assertAlmostEqual(fitted['compounds'][0]['samples'][0]['estimate'], 2.5)
        self.assertIsNone(fitted['compounds'][1]['model'])
        with create_server(self.work, 0) as reopened:
            self.assertNotEqual(reopened.token, self.server.token)
        saved['rows'][0]['feature_id'] = '483'
        status, saved = self.request('/api/assignments', saved)
        self.assertEqual(status, 200, saved)
        status, error = self.request('/api/fit', {'version': saved['version']})
        self.assertEqual(status, 400)
        self.assertIn('sample.mzML', error['error'])
        self.assertEqual(self.request('/api/assignments'), (200, saved))
        self.assertEqual(self.request('/standards/report.json'), (200, report))

    def test_only_one_stale_writer_can_save(self):
        _, draft = self.request('/api/assignments')
        drafts = [deepcopy(draft), deepcopy(draft)]
        drafts[0]['rows'][0]['evidence'] = 'First assessment'
        drafts[1]['rows'][0]['evidence'] = 'Second assessment'
        start = threading.Barrier(2, timeout=2)

        def save(candidate):
            start.wait()
            return self.request('/api/assignments', candidate)

        with ThreadPoolExecutor(max_workers=2) as pool:
            replies = list(pool.map(save, drafts, timeout=6))
        winner, conflict = sorted(replies, key=lambda reply: reply[0])
        self.assertEqual(winner[0], 200, winner)
        self.assertEqual(conflict[0], 409, conflict)
        self.assertEqual(self.request('/api/assignments'), winner)

    def test_rejected_rows_preserve_sheet(self):
        _, draft = self.request('/api/assignments')
        for changes in [
            [{'feature_id': '999', 'evidence': 'Unreviewed feature'}],
            [{'feature_id': '482', 'evidence': ' '}],
            [{'feature_id': '482', 'evidence': 'First'}, {'feature_id': '482', 'evidence': 'Second'}],
            [{'weighting': '1/x3'}], [{'max_level': 'NaN'}], [{'min_level': '-1'}],
            [{'min_level': '5', 'max_level': '4'}], [{'qid': 'Q415011'}], [{'qid': 'Q999'}],
        ]:
            with self.subTest(changes=changes):
                edited = deepcopy(draft)
                for row, values in zip(edited['rows'], changes):
                    row.update(values)
                status, result = self.request('/api/assignments', edited)
                self.assertEqual(status, 400, result)
                self.assertIn('error', result)
        self.assertEqual(self.request('/api/assignments'), (200, draft))

    def test_browser_entry_points_redirect_to_the_standards_page(self):
        for path in ('/', '/dashboard', '/dashboard/'):
            with self.subTest(path=path):
                connection = http.client.HTTPConnection(*self.server.server_address, timeout=5)
                try:
                    connection.request('GET', path)
                    response = connection.getresponse()
                    self.assertEqual(response.status, 302)
                    destination = response.getheader('Location')
                    self.assertEqual(destination, '/dashboard/standards.html')
                    self.assertEqual(self.request(destination), (200, b'standards.html'))
                finally:
                    connection.close()

    def test_forwarded_loopback_origin_and_read_only_assets(self):
        _, draft = self.request('/api/assignments')
        local = f'localhost:{self.server.server_port}'
        self.assertEqual(self.request('/api/assignments', draft, host=local, origin=f'http://{local}')[0], 200)
        _, saved = self.request('/api/assignments')
        self.assertEqual(self.request('/api/assignments', saved, origin='http://localhost:123')[0], 403)
        self.assertEqual(self.request('/api/fit', {'version': saved['version']}, token='expired')[0], 401)
        self.assertEqual(self.request('/dashboard/plotly.min.js'), (200, b'plotly.min.js'))
        self.assertEqual(self.request('/recipes/standards/assignments.tsv')[0], 404)
        asset = self.stats / 'dashboard/standards.js'
        asset.unlink()
        asset.symlink_to(self.work / 'assignments.tsv')
        self.assertEqual(self.request('/dashboard/standards.js')[0], 404)

    def test_external_assignment_edit_and_replaced_private_review_are_preserved(self):
        _, draft = self.request('/api/assignments')
        path = self.work / 'assignments.tsv'
        edited = path.read_bytes().replace(b'\tnone\t', b'\t1/x\t', 1)
        path.write_bytes(edited)
        self.assertEqual(self.request('/api/assignments', draft)[0], 409)
        _, current = self.request('/api/assignments')
        self.assertEqual(current['rows'][0]['weighting'], '1/x')
        review = self.work / 'review.json'
        review.write_bytes(review.read_bytes() + b'\n')
        workflow.write_json(self.work / 'review_sha256.json', workflow.checksum(review))
        self.assertEqual(self.request('/api/assignments', current)[0], 409)
        self.assertEqual(self.request('/api/fit', {'version': current['version']})[0], 409)
        self.assertEqual(path.read_bytes(), edited)

    def test_refuses_mismatched_published_report(self):
        report = json.loads(self.report.read_bytes())
        report['batch'] = 'another-batch'
        workflow.write_json(self.report, report)
        self.assertEqual(self.request('/api/assignments')[0], 409)
        with self.assertRaisesRegex(ValueError, 'review'):
            with create_server(self.work, 0):
                self.fail('Started with a report from another batch')

    def test_refuses_public_or_external_workspace(self):
        inputs = workflow.load_inputs(self.work)
        for folder in (self.stats / 'copied', self.batch.parent / 'copied'):
            shutil.copytree(self.work, folder)
            workflow.write_json(folder / 'inputs.json', inputs)
            with self.assertRaisesRegex(ValueError, 'private workspace'):
                with create_server(folder, 0):
                    self.fail('Started from a workspace outside private batch storage')

    def test_rejects_changed_candidates_in_fit_report(self):
        _, draft = self.request('/api/assignments')
        self.assertEqual(self.request('/api/fit', {'version': draft['version']})[0], 200)
        report = json.loads(self.report.read_bytes())
        report['compounds'][0]['candidates'][0]['rt'] = 15
        workflow.write_json(self.report, report)
        self.assertEqual(self.request('/api/assignments', draft)[0], 409)

    def test_fit_validates_settings_on_manually_edited_unresolved_rows(self):
        path = self.work / 'assignments.tsv'
        path.write_bytes(path.read_bytes().replace(b'\tnone\t', b'\tunknown\t', 1))
        before = self.report.read_bytes()
        _, draft = self.request('/api/assignments')
        status, error = self.request('/api/fit', {'version': draft['version']})
        self.assertEqual(status, 400)
        self.assertIn('Weighting', error['error'])
        self.assertEqual(self.report.read_bytes(), before)
