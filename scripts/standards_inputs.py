"""Read QID snapshots, injection metadata and unprocessed MZmine peak areas."""

import csv
import math
from pathlib import Path
import re


LEVEL_FIELDS = ('filename', 'mix', 'level')
ASSIGNMENT_FIELDS = ('qid', 'feature_id', 'evidence', 'weighting', 'min_level', 'max_level')


def records(path, fields, delimiter='\t'):
    with Path(path).open(encoding='utf-8-sig', newline='') as source:
        reader = csv.DictReader(source, delimiter=delimiter)
        header = reader.fieldnames or []
        missing = set(fields).difference(header)
        if missing or len(set(header)) != len(header):
            raise ValueError(f'{path}: missing columns {sorted(missing)} or duplicate header')
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f'{path}:{reader.line_num}: wrong number of fields')
            yield row


def keyed(rows, key, description):
    result = {}
    for row in rows:
        value = row[key]
        if not value or value in result:
            raise ValueError(f'{description}: empty or duplicate {key} {value!r}')
        result[value] = row
    if not result:
        raise ValueError(f'{description}: no records')
    return result


def number(text, description, *, allow_zero=False):
    value = float(text)
    if not math.isfinite(value) or value < 0 or (value == 0 and not allow_zero):
        raise ValueError(f'{description}: invalid value {text!r}')
    return value


def identities(path):
    fields = ['mix', 'wikidata_qid', 'wikidata_label', 'wikidata_formula', 'wikidata_revision']
    result = []
    for row in keyed(records(path, fields), 'wikidata_qid', path).values():
        if (not all(row[field].strip() for field in fields) or
                not re.fullmatch(r'Q[1-9][0-9]*', row['wikidata_qid']) or
                not re.fullmatch(r'[1-9][0-9]*', row['wikidata_revision'])):
            raise ValueError(f'{path}: expected a QID, a numeric revision, a Wikidata label and formula, and a mix')
        result.append(dict(qid=row['wikidata_qid'], label=row['wikidata_label'], formula=row['wikidata_formula'],
                           revision=row['wikidata_revision'], mix=row['mix'],
                           reported_m_minus_h_mz=row.get('reported_m_minus_h_mz', '')))
    return result


def injections(path, sample_id_column):
    source = keyed(records(path, ['filename', 'sample_type', sample_id_column]), 'filename', path)
    rows = []
    for filename, row in source.items():
        if Path(filename).name != filename or filename in ('.', '..'):
            raise ValueError(f'{path}: filenames must be basenames')
        role = row['sample_type']
        if role not in ('sample', 'QC', 'blank', 'standard'):
            raise ValueError(f'{filename}: unknown sample_type {role!r}')
        rows.append(dict(filename=filename, role=role, sample_id=row[sample_id_column]))
    keyed(rows, 'sample_id', path)
    return rows


def propose_levels(samples, mixes):
    result = []
    for row in samples:
        if row['role'] != 'standard':
            continue
        prefix, _, suffix = row['sample_id'].rpartition('_')
        matches = [mix for mix in mixes if prefix and re.sub(r'\d+$', '', mix) == prefix]
        mix = prefix if prefix in mixes else matches[0] if len(matches) == 1 else ''
        level = suffix.replace('-', '.') if re.fullmatch(r'\d+(?:[-.]\d+)?', suffix) else ''
        result.append(dict(filename=row['filename'], mix=mix, level=level))
    if not result:
        raise ValueError('No metadata injections marked standard')
    return result


def checked_levels(path, samples, mixes):
    levels = keyed(records(path, LEVEL_FIELDS), 'filename', path)
    if set(levels) != {row['filename'] for row in samples if row['role'] == 'standard'}:
        raise ValueError('levels.tsv must map every standard filename exactly once')
    for row in levels.values():
        if row['mix'] not in mixes:
            raise ValueError(f"{row['filename']}: confirm the mixture in levels.tsv")
        row['level'] = number(row['level'], row['filename'], allow_zero=True)
    if mixes != {row['mix'] for row in levels.values()}:
        raise ValueError('At least one standard mixture has no mapped injections')
    return sorted(levels.values(), key=lambda row: (row['mix'], row['level'], row['filename']))


def features(path, samples):
    area_suffix = ' Peak area'
    names = {row['filename'] for row in samples}
    required = ['row ID', 'row m/z', 'row retention time', *(name + area_suffix for name in names)]
    seen = set()
    for row in records(path, required, ','):
        if not seen:
            if names != {key[:-len(area_suffix)] for key in row if key.endswith(area_suffix)}:
                raise ValueError('Quantification and metadata injection filenames differ')
        feature = row['row ID']
        if not feature or feature in seen:
            raise ValueError(f'{path}: missing or duplicate feature identifier {feature!r}')
        seen.add(feature)
        yield feature, row
    if not seen:
        raise ValueError(f'{path}: no feature rows')


def area(row, filename):
    text = row[filename + ' Peak area'].strip()
    return None if text in ('', 'NA') else number(text, filename, allow_zero=True)
