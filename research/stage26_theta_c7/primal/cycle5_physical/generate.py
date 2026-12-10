"""Generate the frozen physical packet from the Cycle 4 books and construction recipe."""

import argparse
import json
import math
from pathlib import Path

from start import ADD_FILE, EDIT_FILE, HERE, Start, Terminal, sha


def shifted(point, offset):
    """Add coordinatewise in Z7^5 using the little-endian base-seven encoding."""
    result = 0
    for j in range(5):
        point, letter = divmod(point, 7)
        offset, step = divmod(offset, 7)
        result += ((letter + step) % 7) * 7**j
    return result


def generate(base, recipe):
    old = {}
    raw = {}
    for name in base.selections:
        keys, rows = base.rows(name)
        old[name] = dict(zip(keys, rows, strict=True))
        book = raw[name] = old[name].copy()
        for source, address, slot, removed, added in recipe['expand'].get(name, []):
            key = source, address
            row = book[key]
            factor = set(base.phys[row[slot]])
            assert set(removed) <= factor and not factor.intersection(added)
            points = (factor - set(removed)) | set(added)
            new = base.factor(points)
            book[key] = row[:slot] + (new,) + row[slot + 1:]
        for i, labels in enumerate(recipe['rows'].get(name, [])):
            book[4, i] = tuple(base.factor(recipe['factors'][k]) for k in labels)

    selected = {}
    for name in raw:
        cuts = recipe['transfer'].get(name, {})
        book = selected[name] = raw[name].copy()
        for key in cuts.get('retired', []):
            del book[tuple(key)]
        for donor, source, address in cuts.get('borrowed', []):
            book[donor, source, address] = raw[donor][source, address]
        for slot, offset, keys in recipe['translate'].get(name, []):
            for raw_key in keys:
                key = tuple(raw_key)
                row = book[key]
                new = base.factor(shifted(point, offset) for point in base.phys[row[slot]])
                book[key] = row[:slot] + (new,) + row[slot + 1:]
        assert len(book) == len(set(book.values()))

    hist = base.api.F.mask_histograms(dict(enumerate(base.phys)), base.balls['N'],
                                     base.balls['A'] | base.balls['D'])
    moments = {f: (z+e+o+t, e+o+t, e+o, e-o) for f, (z, e, o, t) in hist.items()}
    packet = {'cycle4ChangesSHA256': sha(EDIT_FILE), 'cycle4RowsSHA256': sha(ADD_FILE),
              'factors': [], 'books': {}}
    sides = base.side.copy()
    factor_index = {}
    for name, book in selected.items():
        before = set(old[name].values())
        after = set(book.values())
        retired = sorted(key for key, row in old[name].items() if row not in after)
        added_rows = []
        for row in sorted(after - before):
            word = []
            for f in row:
                if f not in factor_index:
                    factor_index[f] = len(packet['factors'])
                    packet['factors'].append(list(base.phys[f]))
                word.append(factor_index[f])
            added_rows.append(word)
        if not (retired or added_rows):
            continue
        total = outside = 0
        for row in after:
            size, nonempty, singleton, signed = (math.prod(moments[f][j] for f in row)
                                                 for j in range(4))
            total += size
            outside += size - nonempty + (singleton - signed)//2
        sides[name] = total, outside
        packet['books'][name] = {'retired': retired, 'newRows': added_rows,
                                 'side': list(sides[name])}
    mass = Terminal(base).mass(sides)
    packet['M'] = str(mass)
    packet['root'] = base.api.X.checked_floor(mass, 700, 30)
    return packet


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('ahmed', type=Path)
    parser.add_argument('sparks', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    packet = generate(Start(args.ahmed.resolve(), args.sparks.resolve()),
                      json.loads((HERE/'construction.json').read_text()))
    args.output.write_text(json.dumps(packet, separators=(',', ':')) + '\n')
    print(sha(args.output), packet['root'])
