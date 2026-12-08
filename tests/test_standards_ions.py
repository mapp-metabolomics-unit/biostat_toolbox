import base64
from pathlib import Path
import struct
import sys
import tempfile
import unittest
from unittest.mock import patch
from xml.etree import ElementTree
import zlib


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from standards_ions import extract_traces, target_ions


def write_injection(path, scans):
    namespace = '{http://psi.hupo.org/ms/mzml}'
    fixture = Path(__file__).parent / 'fixtures' / 'enrichment.mzML'
    root = ElementTree.parse(fixture).getroot().find(namespace + 'mzML')
    listing = root.find('.//' + namespace + 'spectrumList')
    listing.remove(listing[0])
    listing.set('count', str(len(scans)))

    def child(parent, tag, **attributes):
        return ElementTree.SubElement(parent, namespace + tag, attributes)

    def parameter(parent, accession, name, **attributes):
        return child(parent, 'cvParam', cvRef='MS', accession='MS:' + accession, name=name, **attributes)

    for index, (level, polarity, time, unit, masses, intensities) in enumerate(scans):
        spectrum = child(listing, 'spectrum', index=str(index), id=f'scan={index + 1}', defaultArrayLength=str(len(masses)))
        parameter(spectrum, '1000511', 'ms level', value=str(level))
        parameter(spectrum, {'positive': '1000130', 'negative': '1000129'}[polarity], f'{polarity} scan')
        scan = child(child(spectrum, 'scanList', count='1'), 'scan')
        options = {} if unit is None else dict(unitCvRef='UO', unitName=unit, unitAccession={'minute': 'UO:0000031', 'second': 'UO:0000010'}[unit])
        parameter(scan, '1000016', 'scan start time', value=str(time), **options)
        arrays = child(spectrum, 'binaryDataArrayList', count='2')
        for name, accession, values, packing, precision in (
            ('m/z array', '1000514', masses, 'd', '64'), ('intensity array', '1000515', intensities, 'f', '32'),
        ):
            data = base64.b64encode(zlib.compress(struct.pack(f'<{len(values)}{packing}', *values))).decode()
            if level == 2:
                data = 'corrupt compressed payload'
            array = child(arrays, 'binaryDataArray', encodedLength=str(len(data)))
            parameter(array, '1000523' if precision == '64' else '1000521', precision + '-bit float')
            parameter(array, '1000574', 'zlib compression')
            parameter(array, accession, name)
            child(array, 'binary').text = data
    ElementTree.ElementTree(root).write(path, encoding='utf-8', xml_declaration=True)


class StandardIons(unittest.TestCase):
    def test_monoisotopic_adduct_masses_for_kaempferol(self):
        # Neutral C15H10O6 is 286.04773804 Da. Reference masses include the ionic charge.
        for polarity, expected in (
            ('positive', [('[M+H]+', 287.05501451), ('[M+Na]+', 309.03695874),
                          ('[M+K]+', 325.01089595), ('[M+NH4]+', 304.08156359)]),
            ('negative', [('[M-H]-', 285.04046157), ('[M+Cl]-', 321.01713930),
                          ('[M+HCOO]-', 331.04594089)]),
        ):
            with self.subTest(polarity=polarity):
                targets = target_ions('C15H10O6', polarity)
                self.assertEqual([target['adduct'] for target in targets], [adduct for adduct, _ in expected])
                for target, (_, expected_mass) in zip(targets, expected):
                    self.assertAlmostEqual(target['target_mz'], expected_mass, delta=5e-7)

    def test_selected_ions_follow_requested_order(self):
        requested = ['[M+K]+', '[M+H]+']
        targets = target_ions('C15H10O6', 'positive', requested)
        self.assertEqual([target['adduct'] for target in targets], requested)

    def test_refuses_invalid_ion_selections(self):
        for polarity, adducts, reason in (
            ('both', None, 'polarity'),
            ('positive', [], 'adduct'),
            ('positive', ['[M+Na]+', '[M+Na]+'], 'uplicate'),
            ('positive', ['[M-H]-'], 'adduct'),
            ('negative', ['[M+Br]-'], 'adduct'),
        ):
            with self.subTest(polarity=polarity, adducts=adducts):
                with self.assertRaisesRegex(ValueError, reason):
                    target_ions('C15H10O6', polarity, adducts)

    def test_adduct_windows_remain_separate_in_one_pass_per_injection(self):
        levels = [dict(filename=f'level{level}.mzML', mix='A', level=level) for level in (1, 2)]
        protonated = dict(adduct='[M+H]+', rt=2, target_mz=100.0)
        sodiated = dict(adduct='[M+Na]+', rt=2, target_mz=121.98194)
        compounds = [dict(mix='A', candidates=[protonated, sodiated])]
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            for level in levels:
                write_injection(directory / level['filename'], [
                    (1, 'positive', 2, 'minute', [100, 121.98249, 121.98265], [7, level['level'], 99]),
                ])
            with patch('builtins.open', wraps=open) as reader:
                extract_traces(compounds, levels, directory, 'positive', 5, 0.25)
            opened = [call.args[0] for call in reader.call_args_list]
            for level in levels:
                self.assertEqual(opened.count(str(directory / level['filename'])), 1)
        self.assertEqual([trace['intensity'] for trace in protonated['traces']], [[7], [7]])
        self.assertEqual([trace['intensity'] for trace in sodiated['traces']], [[1], [2]])

    def test_standard_windows_select_ions_at_each_level(self):
        levels = [dict(filename='low.mzML', mix='A', level=1), dict(filename='high.mzML', mix='A', level=2),
                  dict(filename='other.mzML', mix='B', level=1)]
        def candidate(minutes):
            return dict(rt=minutes, mz=100.0004, traces=[])
        early, late, isomer, other = map(candidate, (2, 5, 2, 2))
        compounds = [dict(mix='A', target_mz=100.0, candidates=[early, late]),
                     dict(mix='A', target_mz=100.0, candidates=[isomer]), dict(mix='B', target_mz=101.0, candidates=[other])]
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            for number, row in enumerate(levels, start=1):
                write_injection(directory / row['filename'], [
                    (1, 'negative', 1.75, 'minute', [100.0], [99]),
                    (2, 'positive', 'invalid', None, [100.0], [99]),
                    (1, 'positive', 120, 'second', [99.9996, 100.0004, 100.0008, 101.0], [2, number, 90, 14]),
                    (1, 'positive', 2.25, 'minute', [95.0], [50]),
                    (1, 'positive', 2.5, 'minute', [100.0], [70]),
                    (1, 'positive', 300, 'second', [100.0], [9]),
                ])
            extract_traces(compounds, levels, directory, 'positive', 5.0, 0.25)
        self.assertEqual(early['traces'], [dict(filename='low.mzML', level=1, time=[2, 2.25], intensity=[3, 0]),
                                           dict(filename='high.mzML', level=2, time=[2, 2.25], intensity=[4, 0])])
        self.assertEqual(isomer['traces'], early['traces'])
        self.assertEqual(late['traces'], [dict(filename='low.mzML', level=1, time=[5], intensity=[9]),
                                          dict(filename='high.mzML', level=2, time=[5], intensity=[9])])
        self.assertEqual(other['traces'], [dict(filename='other.mzML', level=1, time=[2, 2.25], intensity=[14, 0])])

    def test_empty_scan_and_window_have_distinct_traces(self):
        level = dict(filename='negative.mzML', mix='A', level=1)
        candidates = [dict(rt=1.0), dict(rt=4.0)]
        compounds = [dict(mix='A', target_mz=100.0, candidates=candidates)]
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            write_injection(directory / level['filename'], [(1, 'negative', 1, 'minute', [], [])])
            extract_traces(compounds, [level], directory, 'negative', 5, 0.25)
        self.assertEqual(candidates[0]['traces'], [dict(filename='negative.mzML', level=1, time=[1], intensity=[0])])
        self.assertEqual(candidates[1]['traces'], [dict(filename='negative.mzML', level=1, time=[], intensity=[])])

    def test_every_listed_file_must_contain_requested_ms1_even_without_candidates(self):
        level = dict(filename='standard.mzML', mix='A', level=1)
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            with self.assertRaises(FileNotFoundError):
                extract_traces([], [level], directory, 'positive', 5, 0.25)
            write_injection(directory / level['filename'], [(1, 'negative', 1, 'minute', [], []), (2, 'positive', 1, None, [], [])])
            with self.assertRaisesRegex(ValueError, 'standard.mzML.*positive MS1'):
                extract_traces([], [level], directory, 'positive', 5, 0.25)

    def test_missing_or_conflicting_time_unit_refuses_review(self):
        level = dict(filename='standard.mzML', mix='A', level=1)
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            path = directory / level['filename']
            for unit in (None, 'second'):
                with self.subTest(unit=unit):
                    write_injection(path, [(1, 'positive', 60, unit, [], [])])
                    if unit:
                        path.write_bytes(path.read_bytes().replace(b'unitName="second"', b'unitName="minute"'))
                    with self.assertRaisesRegex(ValueError, 'standard.mzML.*scan=1'):
                        extract_traces([], [level], directory, 'positive', 5, 0.25)

    def test_irrelevant_ms2_metadata_is_not_required_to_parse(self):
        level = dict(filename='standard.mzML', mix='A', level=1)
        candidate = dict(rt=2)
        compounds = [dict(mix='A', target_mz=100, candidates=[candidate])]
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / level['filename']
            write_injection(path, [(2, 'positive', 2, None, [], []), (1, 'positive', 2, 'minute', [100], [9])])
            document = ElementTree.parse(path)
            tandem_scan = document.find('.//{*}spectrum/{*}scanList')
            tandem_scan.set('count', 'invalid')
            document.write(path)
            extract_traces(compounds, [level], path.parent, 'positive', 5, 0.25)
        self.assertEqual(candidate['traces'][0]['intensity'], [9])
