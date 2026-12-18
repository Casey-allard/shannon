"""Verify the complete Cycle 5 physical delta against the certified Cycle 4 code."""

import argparse
import json
import math
from pathlib import Path

from start import ADD_FILE, EDIT_FILE, HERE, Start, Terminal, sha


def verify(base, packet):
    assert packet['cycle4ChangesSHA256'] == sha(EDIT_FILE)
    assert packet['cycle4RowsSHA256'] == sha(ADD_FILE)
    assert packet['books'].keys() <= base.selections.keys()
    bank = []
    for points in packet['factors']:
        assert points and points == sorted(set(points))
        assert all(type(x) is int and 0 <= x < 7**5 for x in points)
        assert base.api.F.independent(points)
        bank.append(base.factor(points))
    sides = base.side.copy()
    tested_pairs = 0
    for name in base.selections:
        keys, words = base.rows(name)
        if name in packet['books']:
            item = packet['books'][name]
            gone = {tuple(key) for key in item['retired']}
            assert len(gone) == len(item['retired']) and gone <= set(keys)
            words = [w for key, w in zip(keys, words, strict=True) if key not in gone]
            width = base.selections[name][0]
            for raw in item['newRows']:
                assert len(raw) == width
                assert all(type(i) is int and 0 <= i < len(bank) for i in raw)
                words.append(tuple(bank[i] for i in raw))
        # All physical pairs are covered by a packed intersection, including
        # C4 rows not listed in the delta. Each factor is represented physically.
        factors = {f for w in words for f in w}
        hist = base.api.F.mask_histograms({f:base.phys[f] for f in factors},
                                         base.balls['N'], base.balls['A'] | base.balls['D'])
        separated = {f: {g for g in factors if not (base.halos[f] & base.masks[g])} for f in factors}
        labels = {f: chr(0x100 + i) for i, f in enumerate(sorted(factors))}
        encoded = [''.join(labels[f] for f in w) for w in words]
        encoded_sep = {labels[f]: {labels[g] for g in separated[f]} for f in factors}
        row_counts = base.api.F.count_flat(encoded, len(words[0]), encoded_sep,
                                          {labels[f]: values for f, values in hist.items()})
        jq = tuple(row_counts)
        expected = tuple(packet['books'][name]['side']) if name in packet['books'] else base.side[name]
        assert jq == expected, (name, jq, expected)
        sides[name] = jq
        tested_pairs += math.comb(len(words),2)
    m = Terminal(base).mass(sides)
    root = base.api.X.checked_floor(m,700,30)
    numerator = int(root.replace('.', ''))
    assert m == int(packet['M']) and m > int(base.cycle4['M']) and root == packet['root']
    assert numerator**700 < m * 10**21000 < (numerator + 1)**700
    return {'M': str(m), 'root': root, 'sidePairs': tested_pairs, 'side': sides}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('ahmed', type=Path)
    parser.add_argument('sparks', type=Path)
    parser.add_argument('packet', type=Path, nargs='?', default=HERE/'joint_physical.json')
    args = parser.parse_args()
    data = json.loads(args.packet.read_text())
    print(json.dumps(verify(Start(args.ahmed.resolve(), args.sparks.resolve()), data)))
