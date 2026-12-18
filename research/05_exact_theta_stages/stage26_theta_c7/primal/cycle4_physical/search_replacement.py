"""Expose the admissible point sets after withdrawing one original Cartesian row."""
import importlib
import json
import sys
from functools import cache
from pathlib import Path
HERE = Path(__file__).resolve().parent
BEFORE = HERE.parent / 'mixed700'
sys.path.insert(0, str(BEFORE))
from verify_physical_extension import local_module
source = local_module('widths_replay', 'verify.py')
decode = local_module('role_replay', 'verify_roles.py').decode
PROFILE = local_module('appended_replay', 'verify_appended_rows.py').row_profile
UNIVERSE = (1 << 16807) - 1

def read(name):
    return json.loads((BEFORE / name).read_text())

def bits(points):
    raw = bytearray(2101)
    for x in points:
        raw[x // 8] |= 1 << x % 8
    return int.from_bytes(raw, 'little')

def members(mask):
    while mask:
        bit = mask & -mask
        yield (bit.bit_length() - 1)
        mask ^= bit

class Baseline:

    def __init__(self, ahmed, sparks):
        sys.path.insert(0, str(ahmed / 'src'))
        self.api = importlib.import_module('verify_final')
        A = source.parse_books(ahmed / 'data/improved-books.json', source.AHMED_BOOK_HASH)
        S = source.parse_books(sparks / 'updates/2026-12-07/certificate.json', source.X002_HASH)
        self.catalogs = [A['books'], S['rows']]
        seed = self.api.read(self.api.DATA / 'bpz_seed.json')
        region, self.balls, _, _ = self.api.F.seed_families(seed)
        self.banks = [A['factors'], [region[x] for x in 'BNADOHVZ'] + S['factors']]
        original = read('cycle3_physical_extension.json')
        edit, = original['books'][0]['edits']
        assert original['books'][1]['edits'] == [edit]
        self.catalogs[0]['9'][edit['sourceRow']][edit['slot']] = len(self.banks[0])
        self.banks[0].append(edit['newPoints'])
        self.phys, self.ids, self.masks, self.halos = ([], {}, [], [])
        self.append = read('cycle3_appended_rows.json')
        self.roles = read('cycle3_role_masks.json')
        self.selections = {'shared' + str(k): (int(k), m) for k, m in read('mincut_masks.json')['selection'].items()}
        self.selections.update({'H' + str(key): (key[0], m) for key, _, m in self.roles['exceptions']})
        defaults = source.side_profiles(read('mincut_result.json')['sideCounts'])
        defaults[9] = tuple(original['books'][0]['afterSideCounts'])
        roles = {tuple(k): tuple(jq) for k, jq, _ in self.roles['exceptions']}
        roles[9, 155, 15, 0] = tuple(original['books'][1]['afterSideCounts'])
        self.side = {'shared' + str(k): pair for k, pair in defaults.items()}
        self.side.update({'H' + str(list(k)): pair for k, pair in roles.items()})
        for name, row in self.append['books'].items():
            self.side[name] = tuple((x + y for x, y in zip(self.side[name], row['addProfile'])))

    def factor(self, points):
        """Intern a complete physical point set, regardless of its source label."""
        points = tuple(sorted(points))
        if points not in self.ids:
            self.ids[points] = len(self.phys)
            self.phys.append(points)
            self.masks.append(bits(points))
            self.halos.append(bits(self.api.F.neighborhood(points)))
        return self.ids[points]

    def rows(self, name):
        k, mask = self.selections[name]
        keys = decode(mask, k, self.catalogs)
        rows = [tuple((self.factor(self.banks[s][i]) for i in self.catalogs[s][str(k)][r])) for s, r in keys]
        if name in self.append['books']:
            rows.append(tuple((self.factor(p) for p in self.append['books'][name]['row'])))
        return (keys, rows)

def pockets(base, name, book=None):
    """Yield each original-row slot and its entire permitted replacement-point set.

    An incumbent matters here precisely if it collides in every fixed slot.
    Its factor in the free slot then forbids that factor’s closed neighborhood.
    The candidate’s own old rectangle has been removed.
    """
    keys, rows = base.rows(name) if book is None else book
    k = len(rows[0])
    factors = set((f for w in rows for f in w))
    allrows = (1 << len(rows)) - 1
    cols = []
    for j in range(k):
        c = {}
        for i, w in enumerate(rows):
            f = w[j]
            c[f] = c.get(f, 0) | 1 << i
        cols.append(c)
    conflict = [{f: sum((b for g, b in c.items() if base.halos[f] & base.masks[g])) for f in factors} for c in cols]

    @cache
    def admissible(blockers):
        avail = UNIVERSE
        for f in blockers:
            avail &= ~base.halos[f]
        return avail
    for i, (key, w) in enumerate(zip(keys, rows)):
        prefix = [allrows ^ 1 << i]
        for j, f in enumerate(w):
            prefix.append(prefix[-1] & conflict[j][f])
        back = allrows
        for j in reversed(range(k)):
            contact = prefix[j] & back
            back &= conflict[j][w[j]]
            blockers = tuple((f for f, b in cols[j].items() if contact & b))
            pool = admissible(blockers)
            assert base.masks[w[j]] & pool == base.masks[w[j]]
            yield (key, w, j, pool)
