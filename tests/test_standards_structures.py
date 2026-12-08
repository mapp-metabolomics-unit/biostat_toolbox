from contextlib import redirect_stderr
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
from urllib.error import URLError


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from standards_structures import attach_structures, main


def statement(property_id, smiles, rank='normal'):
    return {'rank': rank, 'mainsnak': {'property': property_id, 'snaktype': 'value',
                                      'datavalue': {'type': 'string', 'value': smiles}}}


class StructureSnapshot(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.audit = Path(temporary.name) / 'audit.tsv'
        self.audit.write_text('mix\twikidata_qid\twikidata_revision\twikidata_label\twikidata_formula\n'
                              'FL1\tQ17\t123\tstandard\tC4H8\n')
        self.output = Path(temporary.name) / 'structures.json'
        self.compounds = [{'qid': 'Q17', 'revision': '123'}]

    def run_cli(self):
        main(['--audit', str(self.audit), '--output', str(self.output)])

    def fetch(self, claims, *, envelope_qid='Q17', status=200, **overrides):
        entity = {'id': 'Q17', 'lastrevid': 123, 'type': 'item', 'claims': claims, **overrides}
        payload = json.dumps({'entities': {envelope_qid: entity}}).encode()

        def endpoint(request, *, timeout):
            self.assertEqual(request.full_url, 'https://www.wikidata.org/wiki/Special:EntityData/Q17.json?revision=123')
            self.assertGreater(timeout, 0)
            response = io.BytesIO(payload)
            response.status = status
            return response

        with patch('urllib.request.urlopen', side_effect=endpoint):
            self.run_cli()

    def test_pinned_isomeric_claim_round_trip(self):
        self.fetch({'P2017': [statement('P2017', 'C/C=C/C', 'preferred'),
                              statement('P2017', 'C/C=C/C', 'preferred'),
                              statement('P2017', 'CC=CC')], 'P233': [statement('P233', 'CC=CC')]})
        attach_structures(self.compounds, self.output)
        self.assertEqual(self.compounds[0]['reference_structure'], {'property': 'P2017', 'smiles': 'C/C=C/C'})

    def test_conflicting_isomers_never_fall_back_to_canonical(self):
        canonical = statement('P233', 'CC=CC')
        for alternatives in ([statement('P2017', 'C/C=C\\C'), statement('P2017', 'C/C=C/C')],
                             [{'rank': 'preferred', 'mainsnak': {'property': 'P2017', 'snaktype': 'somevalue'}},
                              statement('P2017', 'C/C=C/C')]):
            with self.subTest(alternatives=alternatives):
                self.fetch({'P2017': alternatives, 'P233': [canonical]})
                self.compounds[0]['candidates'] = [{'smiles': 'CC=CC'}]
                attach_structures(self.compounds, self.output)
                self.assertIsNone(self.compounds[0]['reference_structure'])

    def test_canonical_only_if_unambiguous_and_no_isomeric_evidence(self):
        for canonical, expected in (
            ([], None),
            ([statement('P233', 'CC=CC'), statement('P233', 'CCCC', 'deprecated')], {'smiles': 'CC=CC', 'property': 'P233'}),
            ([statement('P233', 'CC=CC'), statement('P233', 'CCCC')], None),
        ):
            with self.subTest(canonical=canonical):
                self.fetch({'P2017': [statement('P2017', 'C/C=C/C', 'deprecated')], 'P233': canonical})
                attach_structures(self.compounds, self.output)
                self.assertEqual(self.compounds[0]['reference_structure'], expected)

    def test_refuses_wrong_entity_revision_status_and_malformed_claims(self):
        self.output.write_text('previous snapshot')
        for overrides in ({'envelope_qid': 'Q18'}, {'id': 'Q18'}, {'lastrevid': 124}, {'type': 'property'},
                          {'status': 503}, {'claims': None}, {'claims': {'P233': [statement('P2017', 'CCCC')]}}):
            with self.subTest(overrides=overrides), redirect_stderr(io.StringIO()) as diagnostic:
                with self.assertRaises(SystemExit) as failure:
                    self.fetch(**{'claims': {}, **overrides})
                self.assertNotEqual(failure.exception.code, 0)
                self.assertIn('Q17 revision 123', diagnostic.getvalue())
                self.assertEqual(self.output.read_text(), 'previous snapshot')

    def test_network_failure_is_not_an_unavailable_structure(self):
        with patch('urllib.request.urlopen', side_effect=URLError('offline')), redirect_stderr(io.StringIO()) as diagnostic:
            with self.assertRaises(SystemExit) as failure:
                self.run_cli()
        self.assertNotEqual(failure.exception.code, 0)
        self.assertIn('offline', diagnostic.getvalue())
        self.assertFalse(self.output.exists())

    def test_attach_checks_complete_identity_set_before_mutation(self):
        self.fetch({'P233': [statement('P233', 'CC=CC')]})
        original = json.loads(self.output.read_text())
        record = original['items']['Q17']
        compounds = [*self.compounds, {'qid': 'Q18', 'revision': '456'}]
        for items in (
            {'Q17': record},
            {'Q17': record, 'Q18': {**record, 'revision': '457'}},
            {'Q17': record, 'Q18': {**record, 'revision': '456'}, 'Q19': record},
            {'Q17': record, 'Q18': {'revision': '456', 'reference_structure': {'smiles': 'CCCC', 'property': 'P274'}}},
        ):
            with self.subTest(items=items):
                self.output.write_text(json.dumps({**original, 'items': items}))
                with self.assertRaises(ValueError):
                    attach_structures(compounds, self.output)
                self.assertNotIn('reference_structure', compounds[0])
        self.output.write_text(json.dumps(original))
        with self.assertRaises(ValueError):
            attach_structures([*self.compounds, *self.compounds], self.output)
