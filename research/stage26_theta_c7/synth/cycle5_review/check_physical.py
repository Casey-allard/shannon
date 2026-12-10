"""Reconstruct every selected rectangle from the two parent sources and verify the final 700-code."""
import argparse
from collections import Counter
from functools import cache
from hashlib import sha256
import json
from math import prod
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
STAGE = HERE.parents[1]
sys.path.insert(0, str(HERE.parent / 'cycle4_review'))
import verify as cycle4

geometry = cycle4.geometry
check = geometry.check
BASE_EDITS = 'e73e1a0fdb0d4ee55ad867ff57a231a27458c5b85ec51550dc85583671d9c361'
BASE_ROWS = '4210bd34ef62b1918bbe3305dc8605e0891db44d4a1f9328821ad6853c5e8985'


def immutable_factor(words):
    points = tuple(sorted(words))
    check(points and len(points) == len(set(points)), 'Empty or repeated point in physical factor')
    check(all(type(x) is int and 0 <= x < 7**5 for x in points), 'Out-of-range factor word')
    return points


def indexed_rectangles(packet, name, width):
    bank = [immutable_factor(words) for words in packet['factors']]
    for row in packet['rows'].get(name, []):
        check(len(row) == width, 'Wrong appended width')
        check(all(type(i) is int and 0 <= i < len(bank) for i in row), 'Invalid appended factor index')
        yield tuple(bank[i] for i in row)


def edit_row(rows, key, slot, drops, additions):
    check(key in rows and 0 <= slot < len(rows[key]), 'Invalid physical slot address')
    row = list(rows[key])
    old = set(row[slot])
    remove, add = set(drops), set(additions)
    check(len(drops) == len(remove) and len(additions) == len(add), 'Duplicate edit point')
    check(remove <= old and not add & old, 'Incorrect point edit')
    row[slot] = immutable_factor((old - remove) | add)
    rows[key] = tuple(row)


def incumbents(ahmed, sparks):
    inputs = {name: cycle4.read_checked(STAGE / 'primal/mixed700' / name, digest)
              for name, digest in cycle4.BASELINE.items()}
    point_edits = cycle4.read_checked(STAGE / 'primal/cycle4_physical/physical_changes.json', BASE_EDITS)
    appended = cycle4.read_checked(HERE.parent / 'cycle4_review/physical_rows.json', BASE_ROWS)
    masks = {'shared' + k: v for k, v in inputs['mincut_masks.json']['selection'].items()}
    masks.update({'H' + str(key): v for key, _, v in inputs['cycle3_role_masks.json']['exceptions']})
    catalogs = [ahmed['books'], sparks['rows']]
    banks = [list(map(immutable_factor, bank))
             for bank in [ahmed['factors'], ahmed['factors'][:8] + sparks['factors']]]
    books = {}
    for name, selectors in masks.items():
        width = cycle4.decode_tag(name)[0]
        rows = {}
        for source, mask in enumerate(selectors):
            bits = int(mask, 16)
            raw = catalogs[source][str(width)]
            check(0 <= bits < 1 << len(raw), 'Source selector out of range')
            for i, word in enumerate(raw):
                if (bits >> i) & 1:
                    rows[source, i] = tuple(banks[source][j] for j in word)
        books[name] = rows

    for book in inputs['cycle3_physical_extension.json']['books']:
        name = {'shared': 'shared9', 'H:9:155:15': 'H[9, 155, 15, 0]'}[book['target']]
        for e in book['edits']:
            key = {'Ahmed': 0, 'Sparks': 1}[e['source']], e['sourceRow']
            edit_row(books[name], key, e['slot'], [], e['add'])
            check(books[name][key][e['slot']] == immutable_factor(e['newPoints']), 'Earlier factor mismatch')
    for name, book in inputs['cycle3_appended_rows.json']['books'].items():
        books[name][2, 0] = tuple(map(immutable_factor, book['row']))
    for name, book in point_edits['books'].items():
        for source, i, slot, drop, add in book['originalRowEdits']:
            edit_row(books[name], (source, i), slot, [drop], [add])
        for i, row in enumerate(indexed_rectangles(appended, name, cycle4.decode_tag(name)[0])):
            books[name][3, i] = row
    return books


def verify(ahmed_path, sparks_path, changes):
    ahmed = geometry.load(ahmed_path / 'data/improved-books.json')
    sparks = geometry.load(sparks_path / 'updates/2026-12-07/certificate.json')
    books = incumbents(ahmed, sparks)
    check(changes['cycle4ChangesSHA256'] == BASE_EDITS and changes['cycle4RowsSHA256'] == BASE_ROWS,
          'Wrong baseline')
    retired_count = new_rows = 0
    additions = {'factors': changes['factors'],
                 'rows': {name: info['newRows'] for name, info in changes['books'].items()}}
    for name, book in changes['books'].items():
        rows = books[name]
        width = cycle4.decode_tag(name)[0]
        # Source IDs 0/1 index the original Ahmed/Sparks books, 2 the cycle-three
        # append, and 3 the cycle-four append. These addresses are local to a book.
        for address in book['retired']:
            key = tuple(address)
            check(key in rows, 'Absent or repeated retirement in ' + name)
            del rows[key]
            retired_count += 1
        for i, row in enumerate(indexed_rectangles(additions, name, width)):
            rows[4, i] = row
            new_rows += 1

    # Give each physically distinct factor one label. Encode each complete book in
    # its own consecutive range of the combined width catalog and select only that
    # range. The eight seed labels retain their physical meaning for the grammar.
    bank = [immutable_factor(words) for words in ahmed['factors'][:8]]
    indexes = {factor: i for i, factor in enumerate(bank)}
    catalogs = {str(k): [] for k in range(3, 10)}
    shared = {'columns': ['Ahmed', 'Sparks X002'], 'selection': {}}
    overrides = {}
    even, odd = geometry.around(bank[1]), geometry.around(set(bank[2]) | set(bank[3]))

    @cache
    def moment(factor):
        counts = Counter(int(geometry.star(x) in even) + 2 * int(geometry.star(x) in odd) for x in factor)
        return len(factor), len(factor) - counts[0], counts[1] + counts[2], counts[1] - counts[2]

    provided_profiles = {}
    for name, rows in books.items():
        tag = cycle4.decode_tag(name)
        width = str(tag[0])
        combined = catalogs[width]
        begin = len(combined)
        size = outside = 0
        for physical in rows.values():
            check(len(physical) == tag[0], 'Wrong book width')
            labels = []
            for factor in physical:
                if factor not in indexes:
                    indexes[factor] = len(bank)
                    bank.append(factor)
                labels.append(indexes[factor])
            combined.append(labels)
            volume, nonempty, single, signed = map(prod, zip(*map(moment, physical)))
            size += volume
            outside += volume - nonempty + (single - signed) // 2
        masks = [format(((1 << len(rows)) - 1) << begin, 'x'), '0']
        provided_profiles[name] = [size, outside]
        if len(tag) == 1:
            shared['selection'][width] = masks
        else:
            overrides[tag] = (size, outside), masks

    data = ahmed_path / 'third_party/lvfa/data'
    rules = geometry.load(data / 'rules.json')
    seed, relations, sizes, identities, reports = geometry.side_counts(
        geometry.load(data / 'bpz_seed.json'), {'factors': bank, 'books': catalogs},
        {'factors': [], 'rows': {k: [] for k in catalogs}}, geometry.load(data / 'exchanges.txt'),
        rules, shared, overrides)
    target = changes
    check(re.fullmatch(r'[0-9]+\.[0-9]{30}', target['root']), 'Malformed root')
    terminal = geometry.replay_grammar(geometry.load(data / 'rectangles.json.gz'), rules,
                                       geometry.PhysicalSets(seed, relations, sizes, identities),
                                       int(target['root'].replace('.', '')), overrides)
    check(terminal['cardinality'] == target['M'], 'Physical mass differs from serialized M')
    for name, value in target.get('books', {}).items():
        if 'side' in value:
            check(provided_profiles[name] == value['side'], 'Wrong side cardinalities for ' + name)
    return {'root': target['root'], 'M': terminal['cardinality'], 'retirements': retired_count,
            'new_rectangles': new_rows,
            'side_profiles': provided_profiles, 'side_pairs': sum(r.get('pairs', 0) for r in reports.values()),
            'terminal': terminal}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('ahmed', 'sparks', 'changes'):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    raw = args.changes.read_bytes()
    result = verify(args.ahmed, args.sparks, json.loads(raw))
    result['input_sha256'] = sha256(raw).hexdigest()
    print(json.dumps(result, indent=2))
