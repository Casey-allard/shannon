"""Check the cycle-four physical certificate from the original catalogs and finite row edits."""
import argparse
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import re
import sys


HERE = Path(__file__).resolve().parent
STAGE = HERE.parents[1]
sys.path.insert(0, str(HERE.parent / 'mixed700'))
import replay as geometry
import verify_cycle3_extension as previous


BASELINE = {
    'mincut_masks.json': '6749e9c7a5606ccc428c1fde0fece94218d2faecfd84c29b454dc4f20ff4e29e',
    'cycle3_role_masks.json': '2c481c9800e5284f1a90f1fe5b70e986765ce497c6ffddaaeae6659a01a77941',
    'cycle3_physical_extension.json': '0dd5628da1ec5f4ac89b56d097357b1f78fcaa98b9ab2393c4b024924e6f63c3',
    'cycle3_appended_rows.json': 'c1c8b8f9f3049302a426983987f51de9378aa8459fbf6a77b85dab414e5ffe1b',
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_checked(path, expected_digest):
    raw = path.read_bytes()
    require(sha256(raw).hexdigest() == expected_digest, f'Unexpected input digest for {path}')
    return json.loads(raw)


def decode_tag(name):
    if name.startswith('shared'):
        tag = (int(name[6:]),)
    else:
        tag = tuple(json.loads(name[1:]))
        require(len(tag) == 4 and tag[3] == {'H': 0, 'V': 1}[name[0]], 'Invalid role key')
    require(3 <= tag[0] <= 9, 'Invalid book width')
    return tag


def verify(ahmed_dir, sparks_dir, append_path, edit_path):
    baseline = {name: read_checked(STAGE / 'primal/mixed700' / name, digest)
                for name, digest in BASELINE.items()}
    shared = baseline['mincut_masks.json']
    roles = baseline['cycle3_role_masks.json']
    factor_edits = baseline['cycle3_physical_extension.json']
    old_append = baseline['cycle3_appended_rows.json']
    edit_bytes = edit_path.read_bytes()
    certificate = json.loads(edit_bytes)
    require(certificate['baselineSHA256'] == BASELINE['cycle3_appended_rows.json'], 'Wrong baseline')
    appended = read_checked(append_path, certificate['appendSHA256'])

    data = ahmed_dir / 'third_party/lvfa/data'
    ahmed = geometry.load(ahmed_dir / 'data/improved-books.json')
    sparks = geometry.load(sparks_dir / 'updates/2026-12-07/certificate.json')
    original_lengths = [{width: len(rows) for width, rows in catalog.items()}
                        for catalog in (ahmed['books'], sparks['rows'])]

    # The previous replay validates its physical code and extends these local catalogs
    # and masks with its explicit factor and rectangles. Original indices stay fixed.
    before = previous.apply_packet(geometry, data, shared, roles, factor_edits,
                                   ahmed, sparks, old_append)
    require(before['terminal']['cardinality'] == old_append['M'], 'Baseline mass mismatch')
    overrides = {tuple(key): (counts, masks) for key, counts, masks in roles['exceptions']}
    tags = {(width,) for width in range(3, 10)} | set(overrides)
    require({decode_tag(name) for name in certificate['books']} == tags, 'Incomplete side inventory')
    banks = [ahmed['factors'], ahmed['factors'][:8] + sparks['factors']]
    catalogs = [ahmed['books'], sparks['rows']]
    even = geometry.around(ahmed['factors'][1])
    odd = geometry.around(set(ahmed['factors'][2]) | set(ahmed['factors'][3]))

    def parity(point):
        image = geometry.star(point)
        return int(image in even) + 2 * int(image in odd)

    def selector(tag):
        return shared['selection'][str(tag[0])] if len(tag) == 1 else overrides[tag][1]

    def insert(tag, physical, changes):
        require(len(physical) == tag[0], 'Wrong rectangle width')
        labels = []
        for factor in physical:
            physical_set = set(factor)
            require(physical_set and len(physical_set) == len(factor), 'Empty or repeated physical word')
            require(all(geometry.ball(x) & physical_set == {x} for x in factor), 'Dependent factor')
            labels.append(len(banks[0]))
            banks[0].append(factor)
        # A new catalog index is shared by no other book unless its own mask selects it.
        rows = catalogs[0][str(tag[0])]
        masks = selector(tag)
        masks[0] = format(int(masks[0], 16) | (1 << len(rows)), 'x')
        rows.append(labels)
        size, outside = previous.row_cardinalities(labels, banks[0], parity)
        changes[tag][0] += size
        changes[tag][1] += outside

    added = defaultdict(lambda: [0, 0])
    swapped = defaultdict(lambda: [0, 0])
    swap_count = 0
    for name, book in certificate['books'].items():
        tag = decode_tag(name)
        width = str(tag[0])
        grouped = defaultdict(list)
        for source, index, slot, drop, new in book['originalRowEdits']:
            require(source in (0, 1) and 0 <= index < original_lengths[source][width], 'Invalid source row')
            require(0 <= slot < tag[0], 'Invalid factor slot')
            grouped[source, index].append((slot, drop, new))
            swap_count += 1
        # Within one row the supplied exchange order is retained. Different rows
        # have independent source indices. Their final separation is checked below.
        for (source, index), row_changes in grouped.items():
            masks = selector(tag)
            bits = int(masks[source], 16)
            require(bits & (1 << index), 'Attempt to edit an unselected row')
            masks[source] = format(bits ^ (1 << index), 'x')
            labels = catalogs[source][width][index]
            size, outside = previous.row_cardinalities(labels, banks[source], parity)
            swapped[tag][0] -= size
            swapped[tag][1] -= outside
            physical = [set(banks[source][i]) for i in labels]
            for slot, drop, new in row_changes:
                require(drop in physical[slot] and new not in physical[slot], 'Invalid point exchange')
                physical[slot].remove(drop)
                physical[slot].add(new)
            insert(tag, [sorted(factor) for factor in physical], swapped)

    factors = appended['factors']
    append_count = 0
    for name, rows in appended['rows'].items():
        tag = decode_tag(name)
        require(tag in tags, 'Unknown append target')
        for row in rows:
            require(all(type(i) is int and 0 <= i < len(factors) for i in row), 'Invalid factor index')
            insert(tag, [factors[i] for i in row], added)
            append_count += 1

    for tag, (counts, masks) in overrides.items():
        counts[:] = [int(old) + delta + extra
                     for old, delta, extra in zip(counts, swapped[tag], added[tag], strict=True)]
    checked_overrides = {tag: (tuple(map(int, counts)), masks)
                         for tag, (counts, masks) in overrides.items()}
    rules = geometry.load(data / 'rules.json')
    seed, relation, profiles, identity, reports = geometry.side_counts(
        geometry.load(data / 'bpz_seed.json'), ahmed, sparks, geometry.load(data / 'exchanges.txt'),
        rules, shared, checked_overrides)
    for name, book in certificate['books'].items():
        tag = decode_tag(name)
        require(list(profiles[tag]) == book['side'], 'Side size or outside count mismatch')
        require(added[tag] == book['addJQ'], 'Appended rectangle profile mismatch')
        require(swapped[tag] == [0, book['deltaQ']], 'Point exchange profile mismatch')

    # This interpreter builds the physical sets and re-evaluates all terminal word
    # counts. Its integer check proves both inequalities enclosing the 700th root.
    require(re.fullmatch(r'[0-9]+\.[0-9]{30}', certificate['root']), 'Expected a decimal with 30 places')
    lower = int(certificate['root'].replace('.', ''))
    physical = geometry.PhysicalSets(seed, relation, profiles, identity)
    terminal = geometry.replay_grammar(geometry.load(data / 'rectangles.json.gz'),
                                       rules, physical, lower, checked_overrides)
    require(terminal['cardinality'] == certificate['M'], 'Terminal cardinality mismatch')
    require(int(certificate['M']) > int(old_append['M']), 'No improvement on the baseline')
    return {
        'baselineM': old_append['M'], 'M': terminal['cardinality'], 'root': certificate['root'],
        'gain': str(int(certificate['M']) - int(old_append['M'])),
        'physical_rows_sha256': certificate['appendSHA256'],
        'point_exchanges_sha256': sha256(edit_bytes).hexdigest(),
        'added_rectangles': append_count, 'point_exchanges': swap_count,
        'added_side_profiles': {str(k): v for k, v in added.items() if any(v)},
        'source_swap_profile_changes': {str(k): v for k, v in swapped.items() if any(v)},
        'side_pairs': sum(book.get('pairs', 0) for book in reports.values()),
        'terminal': terminal,
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('ahmed', type=Path)
    parser.add_argument('sparks', type=Path)
    parser.add_argument('--additions', type=Path, default=HERE / 'physical_rows.json')
    parser.add_argument('--edits', type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(verify(args.ahmed, args.sparks, args.additions, args.edits), indent=2))
