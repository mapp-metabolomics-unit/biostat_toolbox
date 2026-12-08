"""Serve the published standards review and save analyst decisions on loopback."""

from contextlib import contextmanager
import csv
import fcntl
import hashlib
import hmac
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import io
import json
import os
from pathlib import Path
import re
import secrets
import shutil
import tempfile
from time import monotonic, sleep

from standards_inputs import ASSIGNMENT_FIELDS, keyed, number


BODY_LIMIT = 1024 * 1024
READ_TIMEOUT = 10
ASSETS = {'standards.html': 'text/html; charset=utf-8', 'standards.js': 'text/javascript',
          'depiction.js': 'text/javascript',
          'standard-suggestions.js': 'text/javascript',
          'standards.css': 'text/css', 'dashboard.css': 'text/css', 'plotly.min.js': 'text/javascript'}
REVISION = re.compile(r'[a-f0-9]{64}')
ASSIGNMENT_COLUMNS = frozenset(ASSIGNMENT_FIELDS)
FIT_FIELDS = frozenset(('feature_id', 'evidence', 'model', 'reason', 'status', 'calibration', 'samples'))


class RequestError(ValueError):
    def __init__(self, status, message):
        super().__init__(message)
        self.status = status


def regular_file(path):
    if path.resolve(strict=True) != path or not path.is_file():
        raise ValueError(f'Expected a regular file without symlinks at {path}')
    return path


def signature(path):
    information = path.stat()
    return information.st_dev, information.st_ino, information.st_size, information.st_mtime_ns, information.st_ctime_ns


class ReviewWorkspace:
    def __init__(self, work):
        import standard_quantification as workflow

        self.work = Path(work).resolve(strict=True)
        self.assignments = self.work / 'assignments.tsv'
        review_file = self.work / 'review.json'
        digest_file = self.work / 'review_sha256.json'
        levels_file = self.work / 'levels.tsv'
        inputs_file = self.work / 'inputs.json'
        for path in (inputs_file, review_file, digest_file, levels_file, self.assignments):
            regular_file(path)
        self.context = {path: signature(path) for path in (inputs_file, review_file, digest_file, levels_file)}
        inputs = workflow.load_inputs(self.work)
        batch = Path(inputs['batch']).resolve(strict=True)
        self.stats = workflow.report_root(inputs)
        self.report = self.stats / 'standards/report.json'
        if not self.work.is_relative_to(batch) or self.work == batch or self.work.is_relative_to(batch / 'results/stats'):
            raise ValueError('The private workspace must be inside its batch and outside results/stats')
        self.context.update({Path(path): signature(Path(path)) for path in inputs['paths'].values()})
        review_digest = workflow.checksum(review_file)
        if json.loads(digest_file.read_text()) != review_digest:
            raise ValueError('Review artifact changed. Prepare a new review.')
        review = json.loads(review_file.read_bytes())
        provenance = review['provenance']
        if (review['schema_version'] != 1 or review['stage'] != 'review' or review['batch'] != batch.name or
                provenance['input_sha256'] != inputs['sha256'] or
                provenance['input_files'] != {name: Path(path).name for name, path in inputs['paths'].items()} or
                provenance['sample_id_column'] != inputs['sample_id_column'] or
                provenance['levels_sha256'] != workflow.checksum(levels_file)):
            raise ValueError('Private review does not match the batch inputs and level mapping')
        self.review = review
        self.review_digest = review_digest
        self.published_signature = None
        self.check_context()

    def verify_fitted_report(self, report):
        if (report['stage'] != 'fit' or report['provenance']['review_sha256'] != self.review_digest or
                not REVISION.fullmatch(report['provenance']['assignments_sha256']) or
                any(report.get(key) != value for key, value in self.review.items()
                    if key not in ('compounds', 'provenance', 'stage')) or
                any(report['provenance'].get(key) != value for key, value in self.review['provenance'].items())):
            raise ValueError('Published report does not belong to this private review')
        for fitted, reviewed in zip(report['compounds'], self.review['compounds'], strict=True):
            if any(fitted.get(key) != value for key, value in reviewed.items() if key not in FIT_FIELDS):
                raise ValueError('Published compound or candidates differ from the private review')

    def check_context(self):
        import standard_quantification as workflow

        try:
            if any(signature(path) != original for path, original in self.context.items()):
                raise ValueError('Private review or inputs changed. Reopen the service with the matching review.')
            published = signature(regular_file(self.report))
            if published != self.published_signature:
                if workflow.checksum(self.report) != self.review_digest:
                    self.verify_fitted_report(json.loads(self.report.read_bytes()))
                self.published_signature = published
        except (OSError, KeyError, TypeError, AttributeError, ValueError) as error:
            raise RequestError(409, f'Review context changed or unavailable. {error}') from error

    @contextmanager
    def locked(self, *, readonly=False):
        # Separate file descriptions give threads and other review services the same lock.
        descriptor = os.open(self.work, os.O_RDONLY | os.O_DIRECTORY)
        try:
            mode = fcntl.LOCK_SH if readonly else fcntl.LOCK_EX
            deadline = monotonic() + 2
            while True:
                try:
                    fcntl.flock(descriptor, mode | fcntl.LOCK_NB)
                    break
                except BlockingIOError as error:
                    remaining = deadline - monotonic()
                    if remaining <= 0:
                        raise RequestError(503, 'Another review operation is running. Retry when it finishes.') from error
                    sleep(min(0.025, remaining))
            self.check_context()
            yield
        finally:
            os.close(descriptor)

    def assignment_bytes(self):
        with regular_file(self.assignments).open('rb') as source:
            data = source.read(BODY_LIMIT + 1)
        if len(data) > BODY_LIMIT:
            raise ValueError('Assignment table exceeds the review service size limit')
        return data

    def draft(self):
        data = self.assignment_bytes()
        reader = csv.DictReader(io.StringIO(data.decode('utf-8-sig'), newline=''), delimiter='\t', strict=True)
        if sorted(reader.fieldnames or ()) != sorted(ASSIGNMENT_FIELDS):
            raise ValueError('Unexpected assignments.tsv columns')
        rows = list(reader)
        if any(None in row or None in row.values() for row in rows):
            raise ValueError('Malformed assignments.tsv row')
        if keyed(rows, 'qid', 'assignments').keys() != {compound['qid'] for compound in self.review['compounds']}:
            raise ValueError('assignments.tsv must list every audited QID once')
        return {'version': hashlib.sha256(data).hexdigest(), 'rows': rows}

    def require_revision(self, version):
        if not isinstance(version, str) or not REVISION.fullmatch(version):
            raise ValueError('Expected a SHA-256 assignment version')
        if hashlib.sha256(self.assignment_bytes()).hexdigest() != version:
            raise RequestError(409, 'Assignments changed. Reload the saved draft before continuing.')

    @staticmethod
    def validate_settings(rows):
        if not isinstance(rows, list):
            raise ValueError('Expected a list of assignment rows')
        for row in rows:
            if (not isinstance(row, dict) or row.keys() != ASSIGNMENT_COLUMNS or
                    not all(isinstance(value, str) and len(value) <= csv.field_size_limit() for value in row.values())):
                raise ValueError('Each assignment needs exactly the six text fields from assignments.tsv')
            if row['weighting'] not in ('none', '1/x', '1/x2'):
                raise ValueError('Weighting must be none, 1/x or 1/x2')
            lower, upper = (number(row[field], field, allow_zero=True) if row[field].strip() else None
                            for field in ('min_level', 'max_level'))
            if lower is not None and upper is not None and lower > upper:
                raise ValueError('Minimum level exceeds maximum level')

    def save(self, rows, version):
        from standard_quantification import selected_features

        self.validate_settings(rows)
        assignments = keyed(rows, 'qid', 'assignments')
        selected_features([compound.copy() for compound in self.review['compounds']], assignments)
        with tempfile.NamedTemporaryFile(mode='w', dir=self.work, encoding='utf-8', newline='', delete=False) as staging:
            staged = Path(staging.name)
            try:
                quoting = csv.QUOTE_ALL if any('\r' in value for row in rows for value in row.values()) else csv.QUOTE_MINIMAL
                writer = csv.DictWriter(staging, ASSIGNMENT_FIELDS, delimiter='\t', lineterminator='\n', quoting=quoting)
                writer.writeheader()
                writer.writerows(rows)
                staging.flush()
                os.fsync(staging.fileno())
                data = staged.read_bytes()
                if len(data) > BODY_LIMIT:
                    raise ValueError('Assignment table exceeds the review service size limit')
                self.check_context()
                self.require_revision(version)
                staged.replace(self.assignments)
            finally:
                staged.unlink(missing_ok=True)
        return {'version': hashlib.sha256(data).hexdigest(), 'rows': rows}

    def fit(self, version):
        from standard_quantification import fitted_report, write_json

        original = signature(self.assignments)
        self.validate_settings(self.draft()['rows'])
        _, report = fitted_report(self.work)
        if report['provenance']['assignments_sha256'] != version:
            raise RequestError(409, 'Assignments changed during fitting. Reload before fitting again.')
        staged = self.report.with_name(f'.report.{secrets.token_hex(16)}.json')
        try:
            write_json(staged, report)
            self.check_context()
            self.require_revision(version)
            if signature(self.assignments) != original:
                raise RequestError(409, 'Assignments changed during fitting. Reload before fitting again.')
            staged.replace(self.report)
        finally:
            staged.unlink(missing_ok=True)
        return {'version': version}


class ReviewHandler(BaseHTTPRequestHandler):
    timeout = READ_TIMEOUT

    def send_content(self, status, content_type, length):
        self.send_response(status)
        self.send_header('Content-Type', content_type)
        self.send_header('Content-Length', str(length))
        self.send_header('Cache-Control', 'no-store')
        self.send_header('Referrer-Policy', 'no-referrer')
        self.send_header('X-Content-Type-Options', 'nosniff')
        if self.identifier:
            self.send_header('X-Request-ID', self.identifier)
        self.end_headers()

    def send_json(self, status, value):
        data = json.dumps(value, ensure_ascii=False, allow_nan=False).encode()
        self.send_content(status, 'application/json', len(data))
        self.wfile.write(data)

    def body(self):
        if self.headers.get_content_type() != 'application/json':
            raise RequestError(415, 'Expected application/json')
        lengths = self.headers.get_all('Content-Length') or []
        if self.headers.get('Transfer-Encoding') or len(lengths) != 1 or not re.fullmatch(r'[0-9]{1,12}', lengths[0]):
            raise RequestError(400, 'Expected a single Content-Length')
        length = int(lengths[0])
        if length > BODY_LIMIT:
            raise RequestError(413, 'Request body is too large')
        data = bytearray()
        deadline = monotonic() + READ_TIMEOUT
        while len(data) < length:
            remaining = deadline - monotonic()
            if remaining <= 0:
                raise TimeoutError('Request body deadline expired')
            self.connection.settimeout(remaining)
            chunk = self.rfile.read1(min(65536, length - len(data)))
            if not chunk:
                raise ValueError('Incomplete request body')
            data.extend(chunk)
        self.connection.settimeout(READ_TIMEOUT)
        value = json.loads(data.decode('utf-8'))
        if not isinstance(value, dict):
            raise ValueError('Expected a JSON object')
        return value

    def api(self, path, host):
        workspace = self.server.workspace
        if not hmac.compare_digest(self.headers.get('Authorization', '').encode(), self.server.authorization):
            raise RequestError(401, 'Review authorization expired or missing. Reopen the printed launch URL.')
        if not self.identifier:
            raise RequestError(400, 'Expected X-Request-ID')
        if self.command == 'GET' and path == '/api/assignments':
            with workspace.locked(readonly=True):
                return workspace.draft()
        if self.command != 'POST' or path not in ('/api/assignments', '/api/fit'):
            raise RequestError(404, 'Unknown review endpoint')
        if self.headers.get_all('Origin') != [f'http://{host}']:
            raise RequestError(403, 'A matching loopback Origin is required')
        body = self.body()
        required = {'version', 'rows'} if path == '/api/assignments' else {'version'}
        if body.keys() != required:
            raise ValueError(f'Expected fields {", ".join(sorted(required))}')
        with workspace.locked():
            workspace.require_revision(body['version'])
            if path == '/api/assignments':
                return workspace.save(body['rows'], body['version'])
            return workspace.fit(body['version'])

    def static(self, path):
        if path in ('/', '/dashboard', '/dashboard/'):
            self.send_response(302)
            self.send_header('Location', '/dashboard/standards.html')
            self.send_header('Content-Length', '0')
            self.send_header('Cache-Control', 'no-store')
            self.end_headers()
            return
        workspace = self.server.workspace
        if path == '/standards/report.json':
            with workspace.locked(readonly=True):
                source = workspace.report.open('rb')
            content_type = 'application/json'
        elif path.startswith('/dashboard/') and (name := path.removeprefix('/dashboard/')) in ASSETS:
            try:
                source = regular_file(workspace.stats / 'dashboard' / name).open('rb')
            except (OSError, ValueError) as error:
                raise RequestError(404, 'Published dashboard asset unavailable') from error
            content_type = ASSETS[name]
        else:
            raise RequestError(404, 'Unknown published asset')
        with source:
            self.send_content(200, content_type, os.fstat(source.fileno()).st_size)
            shutil.copyfileobj(source, self.wfile)

    def dispatch(self):
        self.identifier = self.headers.get('X-Request-ID', '')
        if not re.fullmatch(r'[A-Za-z0-9._-]{1,128}', self.identifier):
            self.identifier = ''
        try:
            hosts = self.headers.get_all('Host') or []
            if len(hosts) != 1 or not re.fullmatch(r'(?:127\.0\.0\.1|localhost|\[::1\])(?::[0-9]{1,5})?', hosts[0]):
                raise RequestError(403, 'A loopback Host is required')
            path = self.path.partition('?')[0]
            if path.startswith('/api/'):
                self.send_json(200, self.api(path, hosts[0]))
            elif self.command == 'GET':
                self.static(path)
            else:
                raise RequestError(404, 'Unknown review endpoint')
        except RequestError as error:
            self.send_json(error.status, {'error': str(error)})
        except (BrokenPipeError, ConnectionResetError):
            pass
        except TimeoutError:
            self.send_json(408, {'error': 'Request timed out'})
        except (ValueError, csv.Error, RecursionError, ArithmeticError) as error:
            self.send_json(400, {'error': str(error)})
        except (OSError, ImportError) as error:
            self.send_json(500, {'error': f'Workspace operation failed. {error}'})

    do_GET = dispatch
    do_POST = dispatch


class ReviewServer(ThreadingHTTPServer):
    def __init__(self, workspace, port):
        self.workspace = workspace
        self.token = secrets.token_urlsafe(32)
        self.authorization = f'Bearer {self.token}'.encode('ascii')
        super().__init__(('127.0.0.1', port), ReviewHandler)


def create_server(work, port=8094):
    """Return a loopback HTTP server for a reviewed workspace. Port zero selects a free port."""
    if not 0 <= port <= 65535:
        raise ValueError('Port must be between 0 and 65535')
    try:
        workspace = ReviewWorkspace(work)
    except (KeyError, TypeError, AttributeError) as error:
        raise ValueError(f'Incomplete private review workspace. {error}') from error
    return ReviewServer(workspace, port)


def serve(args):
    with create_server(args.work, args.port) as server:
        print(f'http://127.0.0.1:{server.server_port}/dashboard/standards.html#review={server.token}', flush=True)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass
