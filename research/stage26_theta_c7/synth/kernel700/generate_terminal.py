"""Compress the exact fixed terminal rectangle list into a Lean proof of its packing.

Leaves are the concrete side-dependent token sizes and separation bits. Every
internal Cartesian-product union is kernel-checked for both size and separation.
"""
import argparse
import hashlib
import json
import sys
from collections import defaultdict
from functools import cache
from pathlib import Path


def cut(lo, hi):
    size = hi - lo
    return lo + {10: 7, 7: 6, 6: 3, 3: 2}.get(size, size // 2)


def build(rows):
    groups, indices = {}, {}

    @cache
    def intern(lo, hi, words):
        if hi == lo + 1:
            desc = tuple(sorted(w[0] for w in words))
        else:
            mid = cut(lo, hi)
            tails, heads = defaultdict(list), defaultdict(list)
            for word in words:
                tails[word[:mid-lo]].append(word[mid-lo:])
            for prefix, suffixes in tails.items():
                heads[tuple(sorted(suffixes))].append(prefix)
            desc = tuple(sorted((intern(lo, mid, tuple(sorted(prefixes))), intern(mid, hi, suffixes))
                                for suffixes, prefixes in heads.items()))
        shapes = groups.setdefault((lo, hi), [])
        ids = indices.setdefault((lo, hi), {})
        if desc not in ids:
            ids[desc] = len(shapes)
            shapes.append(desc)
        return ids[desc]

    if len(rows) != len(set(rows)) or intern(0, 10, tuple(sorted(rows))) != 0:
        raise ValueError('Expected a duplicate-free terminal code and one root')
    return groups


def array(values):
    return '#[' + ','.join(map(str, values)) + ']'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('witness', type=Path)
    parser.add_argument('ahmed', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--roles', type=Path, help='apply a context-specific override certificate to the default witness')
    parser.add_argument('--extension', type=Path, help='apply the audited replacement profiles before evaluating terminal tokens')
    parser.add_argument('--append', type=Path, help='add physical row profiles to the selected books')
    args = parser.parse_args()
    sys.path.insert(0, str(args.ahmed / 'src'))
    import verify_final as api
    witness = json.loads(args.witness.read_text())
    rect = api.read(api.DATA / 'rectangles.json.gz')
    region = api.F.seed_families(api.read(api.DATA / 'bpz_seed.json'))[0]
    seed = {x: len(region[x]) for x in api.V.ALPHABET}
    rule = api.read(api.DATA / 'rules.json')['S3b']
    side = {int(k): tuple(map(int, v)) for k, v in witness['sideCounts'].items()}
    class Geometry(api.V.Geometry):
        def make_node(self, key):
            node = super().make_node(key)
            if key[0] == 'h':
                left, right = self.nodes[key[1]], self.nodes[key[2]]
                k = left.width // 5
                for role, mode in enumerate(key[4:]):
                    address = k, key[1], key[2], role
                    if mode != 'flat' or address not in overrides:
                        continue
                    seen.add(address)
                    new_j, new_q = overrides[address]
                    old_j, old_q = side[k]
                    outer, label = (('D', 'A'), ('A', 'D'))[role]
                    node.sizes['N'] += (new_q - old_q) * right.sizes[outer]
                    node.sizes[label] += (new_j - old_j - new_q + old_q) * right.sizes[outer]
            return node

    overrides, seen = {}, set()
    if args.roles:
        roles = json.loads(args.roles.read_text())
        overrides = {tuple(key): tuple(map(int, pair)) for key, pair, _ in roles['exceptions']}
        assert len(overrides) == len(roles['exceptions'])
        witness = {**witness, 'M': roles['M']}
    if args.extension:
        ext = json.loads(args.extension.read_text())
        if not args.roles or ext['baseM'] != witness['M'] or ext['sharedMasksSHA256'] != witness['maskSHA256']:
            raise ValueError('Extension disagrees with its base witness')
        if hashlib.sha256(args.roles.read_bytes()).hexdigest() != ext['roleMasksSHA256']:
            raise ValueError('Extension uses different role selectors')
        edited = set()
        for book in ext['books']:
            k, target = book['width'], book['target']
            address = target, k
            if address in edited:
                raise ValueError('Duplicate extension profile')
            edited.add(address)
            if target == 'shared':
                dest, key = side, k
            else:
                role, width, left, right = target.split(':')
                if int(width) != k or role not in ('H', 'V'):
                    raise ValueError('Invalid exceptional profile address')
                dest, key = overrides, (k, int(left), int(right), int(role == 'V'))
            if dest[key] != tuple(map(int, book['beforeSideCounts'])):
                raise ValueError('Extension input profile mismatch')
            dest[key] = tuple(map(int, book['afterSideCounts']))
        witness = {**witness, 'M': ext['M']}
    if args.append:
        extra = json.loads(args.append.read_text())
        if not args.extension or extra['baselineM'] != witness['M']:
            raise ValueError('Appended rows require their audited physical-factor base')
        if extra['baselineSHA256'] != hashlib.sha256(args.extension.read_bytes()).hexdigest():
            raise ValueError('Appended rows use a different base packet')
        for target, book in extra['books'].items():
            k = book['width']
            if target == f'shared{k}':
                dest, key = side, k
            else:
                key = tuple(json.loads(target[1:]))
                if len(key) != 4 or key[0] != k or target[0] not in ('H', 'V') or key[3] != int(target[0] == 'V'):
                    raise ValueError('Invalid role for appended row')
                dest = overrides
            size, outside = map(int, book['addProfile'])
            if not 0 <= outside <= size:
                raise ValueError('Invalid appended row profile')
            old_size, old_outside = dest[key]
            dest[key] = old_size + size, old_outside + outside
        witness = {**witness, 'M': extra['M']}
    geometry = Geometry(seed, side, rule, rect['nodes'])
    assert seen == overrides.keys()
    weights, sep, triples, templates, parents = api.V.load_tables(rect, geometry)
    reps = [geometry.representation(r) for r in rect['representations']]
    token_dims = [reps[i][1] for i, _ in rect['tokens']]
    rows = [tuple(p[:-1] + triples[i]) for p in parents for i in templates[p[-1]]]
    levels = build(rows)
    dims = api.V.WIDTHS
    widths = sorted(set(dims))
    assert len(rows) == 22001 and sum(dims) == witness['dimension'] == 700
    lines = ['import TerminalGrammar', '', 'namespace Mixed700.Terminal', 'open C7Audit Mixed700.Grammar',
             'set_option maxRecDepth 100000', 'set_option maxHeartbeats 0', '',
             'def tokenMask : Array Nat := ' + array(sum(1 << j for j, b in enumerate(r) if b) for r in sep)]
    for d in widths:
        lines.append(f'def tokens{d} : Profile Nat := table 87 ' + array(w if x == d else 0 for w, x in zip(weights, token_dims)) + ' tokenMask')
    lines += ['', 'structure TokenFamilies where']
    lines += [f'  width{d} : Physical tokens{d} {d}' for d in widths]
    total, apart = {}, {}
    for (lo, hi), desc in levels.items():
        name = f'g{lo}_{hi}'
        if hi == lo + 1:
            prim_size = weights.__getitem__
            prim_sep = lambda a, b: sep[a][b]
            dim = dims[lo]
            profile = f'tokens{dim}'
            physical = f'h.width{dim}'
        else:
            mid = cut(lo, hi)
            l, r = (lo, mid), (mid, hi)
            def prim_size(pair):
                return total[l][pair[0]] * total[r][pair[1]]
            def prim_sep(a, b):
                return apart[l][a[0]][b[0]] or apart[r][a[1]][b[1]]
            dim = sum(dims[lo:hi])
            profile = f'(product g{lo}_{mid} g{mid}_{hi})'
            physical = f'(physicalProduct (real{lo}_{mid} h) (real{mid}_{hi} h))'
        mat = [[all(prim_sep(a, b) for a in u for b in v) for v in desc] for u in desc]
        sizes = [sum(map(prim_size, u)) for u in desc]
        if any(not prim_sep(a, b) for u in desc for i, a in enumerate(u) for b in u[i+1:]):
            raise ValueError(f'Failed separation at {lo}:{hi}')
        total[lo, hi], apart[lo, hi] = sizes, mat
        kind = 'Nat' if hi == lo + 1 else '(Nat × Nat)'
        members = ['[' + ','.join(map(str, alts)) + ']' for alts in desc]
        lines += ['', f'def {name}Rows : Array (List {kind}) := ' + array(members),
                  f'def {name}Sizes : Array Nat := ' + array(sizes),
                  f'def {name}Masks : Array Nat := ' + array(sum(1 << j for j, b in enumerate(row) if b) for row in mat),
                  f'def {name} : Profile Nat := table {name}Rows.size {name}Sizes {name}Masks',
                  f'private theorem checked{lo}_{hi} : RowsOK {profile} {name}Rows {name} := by decide +kernel',
                  f'def real{lo}_{hi} (h : TokenFamilies) : Physical {name} {dim} :=',
                  f'  collect {profile} {physical} {name}Rows {name}Sizes {name}Masks checked{lo}_{hi}']
    if total[0, 10] != [int(witness['M'])]:
        raise ValueError('Terminal root disagrees with witness')
    lines.extend(['', f'def mass : Nat := {witness["M"]}', 'theorem terminalMass : g0_10.size 0 = mass := by decide +kernel',
                  'def cycleDistance (x y : Fin 7) := min ((x.val + 7 - y.val) % 7) ((y.val + 7 - x.val) % 7)', '',
                  'theorem encoderOfTokens (h : TokenFamilies) : ∃ f : Fin mass → Fin 700 → Fin 7,',
                  '    ∀ i j, i ≠ j → ∃ k, 1 < cycleDistance (f i k) (f j k) := by',
                  '  rw [← terminalMass]', '  obtain ⟨f, hf⟩ := encoder (real0_10 h).system 0',
                  '  refine ⟨f, ?_⟩', '  intro i j hij', '  obtain ⟨k, hk⟩ := hf i j hij',
                  '  exact ⟨k, (by decide : ∀ a b : Fin 7, closed a b = false → 1 < cycleDistance a b) _ _ hk⟩',
                  '', '#print axioms terminalMass', '#print axioms encoderOfTokens', 'end Mixed700.Terminal', ''])
    args.output.write_text('\n'.join(lines))
    print(f'{len(levels)} shapes, {sum(len(x) for x in levels.values())} states, '
          f'{sum(len(r) for x in levels.values() for r in x)} alternatives, {len(rows)} terminal rectangles')


if __name__ == '__main__':
    main()
