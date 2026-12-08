"""Fetch audited Wikidata structure statements and attach the saved evidence offline."""

import argparse
from http.client import HTTPException
import json
from pathlib import Path
import re
import urllib.request

from standards_inputs import identities


PROPERTIES = ('P2017', 'P233')


def _valid_smiles(value):
    return isinstance(value, str) and re.fullmatch(r'[!-~]+', value) is not None


def _structure(claims):
    if not isinstance(claims, dict):
        raise ValueError('invalid Wikidata claims')
    for property_id in PROPERTIES:
        statements = claims.get(property_id, [])
        if not isinstance(statements, list) or any(
            not isinstance(statement, dict) or statement.get('rank') not in ('preferred', 'normal', 'deprecated')
            for statement in statements
        ):
            raise ValueError(f'invalid {property_id} statements or ranks')
        rank = 'preferred' if any(statement['rank'] == 'preferred' for statement in statements) else 'normal'
        values = set()
        for statement in statements:
            if statement['rank'] != rank:
                continue
            snak = statement.get('mainsnak')
            if not isinstance(snak, dict) or snak.get('property') != property_id:
                raise ValueError(f'invalid {property_id} statement')
            kind = snak.get('snaktype')
            if kind in ('novalue', 'somevalue'):
                values.add((kind, None))
            elif kind == 'value':
                data = snak.get('datavalue')
                if not isinstance(data, dict) or data.get('type') != 'string' or not _valid_smiles(data.get('value')):
                    raise ValueError(f'invalid {property_id} SMILES value')
                values.add((kind, data['value']))
            else:
                raise ValueError(f'invalid {property_id} snak type')
        if not values or values == {('novalue', None)}:
            continue
        if len(values) == 1:
            kind, value = values.pop()
            if kind == 'value':
                return {'smiles': value, 'property': property_id}
        return None
    return None


def _fetch(qid, revision):
    url = f'https://www.wikidata.org/wiki/Special:EntityData/{qid}.json?revision={revision}'
    request = urllib.request.Request(url, headers={
        'User-Agent': 'biostat-toolbox/1.0 (https://github.com/mapp-metabolomics-unit/biostat_toolbox)',
        'Accept': 'application/json',
    })
    try:
        with urllib.request.urlopen(request, timeout=30) as response:
            if response.status != 200:
                raise ValueError(f'HTTP {response.status}')
            payload = json.load(response)
        entities = payload.get('entities') if isinstance(payload, dict) else None
        if not isinstance(entities, dict) or entities.keys() != {qid}:
            raise ValueError('unexpected Wikidata entity')
        entity = entities[qid]
        if (not isinstance(entity, dict) or entity.get('type') != 'item' or entity.get('id') != qid or
                type(entity.get('lastrevid')) is not int or str(entity['lastrevid']) != revision):
            raise ValueError('wrong Wikidata item or revision')
        return _structure(entity.get('claims'))
    except (OSError, HTTPException, ValueError) as error:
        raise ValueError(f'{qid} revision {revision}: {error}') from error


def _unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f'duplicate JSON key {key!r}')
        result[key] = value
    return result


def attach_structures(compounds, path):
    """Attach a complete pinned snapshot in place only after validating every record."""
    with Path(path).open(encoding='utf-8') as source:
        snapshot = json.load(source, object_pairs_hook=_unique_object)
    if not isinstance(snapshot, dict) or snapshot.keys() != {'schema', 'items'} or snapshot['schema'] != 'wikidata-structures-v1':
        raise ValueError('invalid structure snapshot schema')
    items = snapshot['items']
    qids = {compound['qid'] for compound in compounds}
    if not isinstance(items, dict) or len(qids) != len(compounds) or items.keys() != qids:
        raise ValueError('structure snapshot QIDs do not match compounds')
    for compound in compounds:
        qid, revision = compound['qid'], compound['revision']
        item = items[qid]
        if (not isinstance(qid, str) or not re.fullmatch(r'Q[1-9][0-9]*', qid) or
                not isinstance(revision, str) or not re.fullmatch(r'[1-9][0-9]*', revision) or
                not isinstance(item, dict) or item.keys() != {'revision', 'reference_structure'} or item['revision'] != revision):
            raise ValueError(f'{qid}: invalid structure record or mismatched revision {revision}')
        structure = item['reference_structure']
        if structure is not None and (not isinstance(structure, dict) or structure.keys() != {'smiles', 'property'} or
                                      structure['property'] not in PROPERTIES or not _valid_smiles(structure['smiles'])):
            raise ValueError(f'{qid}: invalid reference structure')
    for compound in compounds:
        compound['reference_structure'] = items[compound['qid']]['reference_structure']


def main(arguments=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    options = parser.parse_args(arguments)
    try:
        items = {}
        for compound in identities(options.audit):
            qid, revision = compound['qid'], compound['revision']
            items[qid] = {'revision': revision, 'reference_structure': _fetch(qid, revision)}
        snapshot = {'schema': 'wikidata-structures-v1', 'items': items}
        options.output.write_text(json.dumps(snapshot, indent=2, sort_keys=True) + '\n', encoding='utf-8')
    except (OSError, ValueError) as error:
        parser.exit(1, f'{parser.prog}: {error}\n')


if __name__ == '__main__':
    main()
