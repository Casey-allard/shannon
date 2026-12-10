"""Replay physical point additions against two pinned side-book inventories."""
import argparse
from collections import Counter
import hashlib
import importlib.util
import json
from pathlib import Path


def factor_digest(points):
    encoded = json.dumps(sorted(points), separators=(',', ':')).encode('ascii')
    return hashlib.sha256(encoded).hexdigest()


def row_cardinalities(row, bank, point_parity):
    """Count physical words and words outside the ordinary neutral neighborhood."""
    size = nonempty = singletons = signed_singletons = 1
    for index in row:
        points = bank[index]
        histogram = Counter(point_parity(point) for point in points)
        size *= len(points)
        nonempty *= len(points) - histogram[0]
        singletons *= histogram[1] + histogram[2]
        signed_singletons *= histogram[1] - histogram[2]
    outside = size - nonempty + (singletons - signed_singletons) // 2
    return size, outside


def apply_packet(geometry, base, shared, roles, packet, ahmed, sparks):
    # Sparks' first eight labels are inherited from the BPZ seed. The geometry
    # replay checks Ahmed's first eight labels against that seed independently.
    catalogs = {
        'Ahmed': (ahmed['factors'], ahmed['books']),
        'Sparks': (ahmed['factors'][:8] + sparks['factors'], sparks['rows']),
    }
    source_columns = {'Ahmed': 0, 'Sparks': 1}
    original_factors = {frozenset(points) for bank, _ in catalogs.values() for points in bank}
    role_selectors = {tuple(key): (counts, masks) for key, counts, masks in roles['exceptions']}
    neutral, odd_a, odd_d = (set(points) for points in ahmed['factors'][1:4])
    even_neighborhood = geometry.around(neutral)
    odd_neighborhood = geometry.around(odd_a | odd_d)

    def point_parity(point):
        image = geometry.star(point)
        return int(image in even_neighborhood) + 2 * int(image in odd_neighborhood)

    edits = []
    new_factors = set()
    book_checks = {}
    for book in packet['books']:
        width = book['width']
        width_key = str(width)
        if book['target'] == 'shared':
            tag = (width,)
            masks = shared['selection'][width_key]
        else:
            axis, declared_width, left, right = book['target'].split(':')
            geometry.check(int(declared_width) == width, 'role width')
            tag = (width, int(left), int(right), {'H': 0, 'V': 1}[axis])
            counts, masks = role_selectors[tag]
            geometry.check(counts == book['beforeSideCounts'], 'pre-edit role counts')
            counts[:] = book['afterSideCounts']
        geometry.check(tag not in book_checks, 'one edit list per book')
        size_change = outside_change = 0
        for edit in book['edits']:
            source = edit['source']
            bank, source_rows = catalogs[source]
            column = source_columns[source]
            index, slot = edit['sourceRow'], edit['slot']
            bits = int(masks[column], 16)
            geometry.check(0 <= index < len(source_rows[width_key]) and 0 <= slot < width,
                           'physical row address')
            geometry.check(bits & (1 << index), 'edit must select the original source row')
            row = list(source_rows[width_key][index])
            old_points = set(bank[row[slot]])
            added_points = set(edit['add'])
            augmented_points = old_points | added_points
            geometry.check(len(added_points) == len(edit['add']) and old_points.isdisjoint(added_points),
                           'distinct new points')
            geometry.check(edit['oldPoints'] == sorted(old_points) and edit['newPoints'] == sorted(augmented_points),
                           'original and augmented point lists')
            geometry.check((len(old_points), len(augmented_points)) == (edit['beforeFactorSize'], edit['afterFactorSize']),
                           'factor sizes')
            geometry.check(factor_digest(old_points) == edit['beforeFactorSHA256'], 'original factor digest')
            geometry.check(factor_digest(augmented_points) == edit['afterFactorSHA256'], 'augmented factor digest')
            geometry.check(frozenset(augmented_points) not in original_factors, 'new factor and rectangle')
            geometry.check(all(geometry.ball(point) & augmented_points == {point} for point in augmented_points),
                           'independence of augmented factor')
            geometry.check([point_parity(x) for x in edit['add']] == edit['addedPointParityMasks'],
                           'parities of new points')

            # Adding a new source row leaves every original row at its original
            # index. Only this book's mask exchanges the old bit for the new bit.
            # All other masks still name precisely the same rows as before.
            before_size, before_outside = row_cardinalities(row, bank, point_parity)
            row[slot] = len(bank)
            bank.append(sorted(augmented_points))
            new_index = len(source_rows[width_key])
            source_rows[width_key].append(row)
            masks[column] = format((bits ^ (1 << index)) | (1 << new_index), 'x')
            after_size, after_outside = row_cardinalities(row, bank, point_parity)
            size_change += after_size - before_size
            outside_change += after_outside - before_outside
            edits.append({'book': tag, 'source': source, 'row': index, 'slot': slot,
                          'old': len(old_points), 'new': len(augmented_points)})
            new_factors.add(frozenset(augmented_points))
        book_checks[tag] = (book, size_change, outside_change)

    sparks['factors'] = catalogs['Sparks'][0][8:]
    overrides = {key: (tuple(map(int, counts)), masks) for key, (counts, masks) in role_selectors.items()}
    rules = geometry.load(base / 'rules.json')
    geometry.check_parity_rule(rules['S2a'])
    seed, relation, sides, identities, reports = geometry.side_counts(
        geometry.load(base / 'bpz_seed.json'), ahmed, sparks, geometry.load(base / 'exchanges.txt'),
        rules, shared, overrides)
    for tag, (book, size_change, outside_change) in book_checks.items():
        size, outside = sides[tag]
        geometry.check([size, outside] == book['afterSideCounts'] and reports[tag]['rows'] == book['rowCount'],
                       'recomputed edited book counts')
        geometry.check([size - size_change, outside - outside_change] == book['beforeSideCounts'],
                       'recomputed original book counts')
    lower = int(packet['root'].replace('.', ''))
    terminal = geometry.replay_grammar(geometry.load(base / 'rectangles.json.gz'), rules,
                                       geometry.PhysicalSets(seed, relation, sides, identities), lower, overrides)
    geometry.check(terminal['cardinality'] == packet['M'], 'exact serialized cardinality')
    geometry.check(int(terminal['cardinality']) - int(roles['M']) == int(packet['gainWords']), 'exact gain')
    return {'root': packet['root'], 'unique_new_factors': len(new_factors), 'edits': edits,
            'side_pairs': sum(book.get('pairs', 0) for book in reports.values()), 'terminal': terminal}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('verifier', 'ahmed', 'sparks', 'shared', 'roles', 'packet'):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    spec = importlib.util.spec_from_file_location('independent_geometry', args.verifier)
    geometry = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(geometry)
    shared, roles, packet = [json.loads(path.read_bytes()) for path in (args.shared, args.roles, args.packet)]
    geometry.check(hashlib.sha256(args.shared.read_bytes()).hexdigest() == packet['sharedMasksSHA256'],
                   'shared selector hash')
    geometry.check(hashlib.sha256(args.roles.read_bytes()).hexdigest() == packet['roleMasksSHA256'],
                   'role selector hash')
    geometry.check(roles['M'] == packet['baseM'], 'unedited mass')
    result = apply_packet(geometry, args.ahmed / 'third_party/lvfa/data', shared, roles, packet,
                          geometry.load(args.ahmed / 'data/improved-books.json'),
                          geometry.load(args.sparks / 'updates/2026-12-07/certificate.json'))
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
