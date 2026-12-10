"""Use point-neutral substitutions as a physical coordinate ascent in a side book."""
import argparse
from collections import defaultdict
from functools import cache
import hashlib
import json
import math
from pathlib import Path
from search_replacement import Baseline, BEFORE, PROFILE, bits, pockets
from terminal import Terminal

class RowIndex:
    """Exact conflict lookup with committed row replacements included."""

    def __init__(self, base, rows):
        self.base = base
        self.rows = list(rows)
        self.columns = [defaultdict(int) for _ in rows[0]]
        for i, row in enumerate(rows):
            for column, f in zip(self.columns, row, strict=True):
                column[f] |= 1 << i

    def conflicts(self, trial, skip=None):
        remaining = (1 << len(self.rows)) - 1
        if skip is not None:
            remaining ^= 1 << skip
        for f, cols in zip(trial, self.columns, strict=True):
            remaining &= sum((m for other, m in cols.items() if self.base.halos[f] & self.base.masks[other]))
            if not remaining:
                break
        return remaining

    def change(self, i, j, f):
        old = self.rows[i][j]
        self.columns[j][old] ^= 1 << i
        self.columns[j][f] |= 1 << i
        self.rows[i] = self.rows[i][:j] + (f,) + self.rows[i][j + 1:]

class Swaps:

    def __init__(self, base):
        self.base = base
        F = base.api.F
        ev = base.balls['N']
        odd = base.balls['A'] | base.balls['D']
        self.cls = [int(F.image(x, F.STAR) in ev) + 2 * int(F.image(x, F.STAR) in odd) for x in range(16807)]
        self.masks = [bits((i for i, c in enumerate(self.cls) if c == k)) for k in range(4)]

    @cache
    def different_profiles(self, factor):
        owners = defaultdict(list)
        for point in self.base.phys[factor]:
            for x in self.base.api.F.neighborhood([point]):
                owners[x].append(point)
        groups = defaultdict(list)
        for x, old in owners.items():
            if len(old) == 1 and self.cls[x] != self.cls[old[0]]:
                groups[self.cls[old[0]], self.cls[x]].append((x, old[0]))
        return {p: (bits((x for x, _ in v)), dict(v)) for p, v in groups.items()}

    @cache
    def changes(self, factor, pool):
        ans = []
        for (a, b), (mask, owners) in self.different_profiles(factor).items():
            valid = mask & pool
            if valid:
                x = (valid & -valid).bit_length() - 1
                ans.append((a, b, owners[x], x))
        return ans

    @cache
    def moments(self, factor):
        z, e, o, t = ((self.base.masks[factor] & m).bit_count() for m in self.masks)
        return (e + o + t, e + o, e - o)

    def proposals(self, name, keys, index):
        """Compute exact changes to the outside-neutral count from parity moments."""
        cat = [(0, 0, 0), (1, 1, 1), (1, 1, -1), (1, 0, 0)]
        indices = {key: i for i, key in enumerate(keys)}
        result = []
        for key, w, j, pool in pockets(self.base, name, (keys, index.rows)):
            candidates = self.changes(w[j], pool)
            if not candidates:
                continue
            near, one, sgn = (math.prod((self.moments(f)[h] for i, f in enumerate(w) if i != j)) for h in range(3))
            for a, b, drop, insert in candidates:
                n, o, s = (v - u for u, v in zip(cat[a], cat[b]))
                gain = -n * near + (o * one - s * sgn) // 2
                if gain > 0:
                    result.append((gain, indices[key], j, drop, insert))
        return sorted(result, reverse=True)

def addon_rows(base, packet, name):
    return [tuple((base.factor(packet['factors'][k]) for k in indexes)) for indexes in packet['rows'].get(name, ())]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('ahmed', type=Path)
    ap.add_argument('sparks', type=Path)
    ap.add_argument('addons', type=Path)
    ap.add_argument('out', type=Path)
    ap.add_argument('--passes', type=int, default=16)
    args = ap.parse_args()
    b = Baseline(args.ahmed.resolve(), args.sparks.resolve())
    geometry = Terminal(b)
    swaps = Swaps(b)
    side = b.side.copy()
    assert str(geometry.mass(side)) == b.append['M']
    adds = json.loads(args.addons.read_text())
    final = {}
    for name in b.selections:
        keys, rows = b.rows(name)
        oldlen = len(rows)
        extras = addon_rows(b, adds, name)
        index = RowIndex(b, rows + extras)
        extraJ = extraQ = 0
        for i, row in enumerate(extras, oldlen):
            assert not index.conflicts(row, i)
            dj, dq = PROFILE(b.api, [b.phys[f] for f in row], b.balls)
            extraJ += dj
            extraQ += dq
        sJ, sQ = side[name]
        side[name] = (sJ + extraJ, sQ + extraQ)
        edits = []
        net = 0
        for sweep in range(args.passes):
            candidates = swaps.proposals(name, keys, index)
            modified = set()
            for gain, i, j, drop, insert in candidates:
                if i in modified:
                    continue
                row = index.rows[i]
                orig = b.phys[row[j]]
                assert drop in orig and insert not in orig
                new = b.factor(set(orig) - {drop} | {insert})
                trial = row[:j] + (new,) + row[j + 1:]
                if index.conflicts(trial, i):
                    continue
                oldprofile = PROFILE(b.api, [b.phys[f] for f in row], b.balls)
                newprofile = PROFILE(b.api, [b.phys[f] for f in trial], b.balls)
                assert newprofile[0] == oldprofile[0] and newprofile[1] - oldprofile[1] == gain
                index.change(i, j, new)
                modified.add(i)
                edits.append([*keys[i], j, drop, insert])
                net += gain
            print(name, sweep, 'accepted', len(modified), 'of', len(candidates), 'net Q', net, flush=True)
            if not modified:
                break
        side[name] = (side[name][0], side[name][1] + net)
        final[name] = {'originalRowEdits': edits, 'addJQ': [extraJ, extraQ], 'deltaQ': net, 'side': list(side[name])}
    mass = geometry.mass(side)
    root = b.api.X.checked_floor(mass, 700, 30)
    print('BATCH ENDPOINT', root, mass, flush=True)
    result = {
        'baselineSHA256': source_digest(BEFORE / 'cycle3_appended_rows.json'),
        'appendSHA256': source_digest(args.addons),
        'books': final,
        'root': root,
        'M': str(mass),
    }
    args.out.write_text(json.dumps(result, separators=(',', ':')) + '\n')

def source_digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
if __name__ == '__main__':
    main()
