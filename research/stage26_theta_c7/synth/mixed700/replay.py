#!/usr/bin/env python3
"""Independent seven-cycle physical-set and integer audit, with no third-party imports."""
import argparse
from collections import Counter, defaultdict
from functools import cache
import gzip
import hashlib
from itertools import combinations, product
import json
from math import comb, prod
from pathlib import Path

PORTS = 'BNADOHV'
FLIP = dict(zip(PORTS, 'BNDAOVH'))
LOWER = 3258840750238792847802290239647
INPUTS = {
    'bpz_seed.json': 'fc10630c2b33803fbac4987fb3d195cfa0c7af308e1cc46a66a0f39e74fdc5e8',
    'rules.json': '074adea9b28907e5a14cb40a1f7f34509e6c0a99d103ad915cd8c6044e479e80',
    'exchanges.txt': 'f11b9725ab3045a5c0e618f0929abefef4af1fbcdd54ef1b7e4681c3bf366e1a',
    'rectangles.json.gz': '3ce42a57757da666b9ed07b705b023d28907be6bf02f97636f247e7f3092055c',
    'improved-books.json': 'e431c24180b686c67d6ef218597ed5525a0fe7e92059c49122d92f016f4ecb95',
    'certificate.json': 'e50245bf8d594265c91cc90c134feca20cec0a47618e0d6f308c0d1d8c73fcf1',
}


def check(condition, description):
    if not condition:
        raise ValueError(description)


def load(path):
    data = path.read_bytes()
    check(hashlib.sha256(data).hexdigest() == INPUTS[path.name], f'digest for {path}')
    if path.suffix == '.gz':
        data = gzip.decompress(data)
    return data.decode().splitlines() if path.suffix == '.txt' else json.loads(data)


def coordinates(x):
    check(type(x) is int and 0 <= x < 7**5, 'five-letter point')
    return tuple(x // (7**j) % 7 for j in range(5))


def pack(coords):
    return sum(7**j * (c % 7) for j, c in enumerate(coords))


@cache
def ball(x):
    steps = [[7**j * ((c + d) % 7) for d in (-1, 0, 1)] for j, c in enumerate(coordinates(x))]
    return frozenset(map(sum, product(*steps)))


def around(points):
    return set().union(*(ball(x) for x in points))


@cache
def star(x):
    a,b,c,d,e = coordinates(x)
    return pack((a, 2-c, e, b, 2-d))


@cache
def ten_transform(x):
    a,b,c,d,e = coordinates(x)
    return pack((2-b, d, a, 2-c, e))


def side_counts(seed, ahmed, sparks, exchange, rules, selection, overrides):
    centers = {a for a,b in seed['private_pairs']}
    h, v, main, auxiliary = map(set, (seed['PH'], seed['PV'], seed['I0'], seed['X']))
    for a,b in seed['private_pairs']:
        check(ball(b) & main == {a} and len({a,b} & h) == len({a,b} & v) == 1, 'private pair')
    a, d = auxiliary & around(v), auxiliary & around(h)
    check(not a & d, 'seed auxiliary assignment')
    n = auxiliary - a - d
    regions = dict(zip(PORTS, [main - centers, n, a, d, centers, h, v]))
    even, odd = around(n), around(a | d)
    xlabels = list(regions.values()) + [(n - {4092,15643}) | {6494,15685}]
    check(xlabels == list(map(set, ahmed['factors'][:8])), 'eight common physical labels')
    libraries = {
        'Ahmed': ahmed['factors'],
        'Sparks': [sorted(x) for x in xlabels] + sparks['factors'],
    }
    # Identify a label by its complete set of physical words across both donors.
    by_points = {}
    relabel = {}
    for source, library in libraries.items():
        relabel[source] = []
        for entries in library:
            ends = frozenset(entries)
            check(len(ends) == len(entries), 'no repeated point in a physical label')
            if ends not in by_points:
                check(all(ball(x) & ends == {x} for x in ends), 'factor independence')
                by_points[ends] = len(by_points)
            relabel[source].append(by_points[ends])
    points = list(by_points)
    neighborhoods = [around(xs) for xs in points]
    separated = [[not (neighborhood & ys) for ys in points] for neighborhood in neighborhoods]
    seed_ids = relabel['Ahmed'][:7]
    base_relation = {(a,b) for a,i in zip(PORTS,seed_ids) for b,j in zip(PORTS,seed_ids) if separated[i][j]}
    profiles = []
    for xs in points:
        masks = Counter((star(x) in even) + 2*(star(x) in odd) for x in xs)
        profiles.append((len(xs), len(xs)-masks[0], masks[1]+masks[2], masks[1]-masks[2]))

    reports, side, identity, certificates = {}, {}, {}, {}
    if selection is not None:
        check(selection['columns'] == ['Ahmed','Sparks X002'] and
              set(selection['selection']) == set(map(str,range(3,10))), 'selection grammar')
    for tag in [(k,) for k in range(3,10)] + list(overrides):
        k = tag[0]
        rows, counts = [], {}
        for source_index,(source,books) in enumerate((('Ahmed',ahmed['books']),('Sparks',sparks['rows']))):
            book = books[str(k)]
            if tag in overrides:
                masks = overrides[tag][1]
            elif selection is not None:
                masks = selection['selection'][str(k)]
            else:
                masks = None
            if masks is None:
                chosen = (source == 'Sparks') == (k in (3,5,6,8))
                mask = (1 << len(book)) - 1 if chosen else 0
            else:
                check(len(masks) == 2, 'two source masks')
                mask = int(masks[source_index],16)
                check(0 <= mask < (1 << len(book)), 'selection indices in range')
            counts[source] = mask.bit_count()
            for i,r in enumerate(book):
                if (mask >> i) & 1:
                    check(len(r) == k and all(0 <= x < len(relabel[source]) for x in r), 'side row grammar')
                    rows.append(tuple(relabel[source][x] for x in r))
        check(rows, 'nonempty book')
        check_rows(rows, separated)
        total = outside = 0
        for r in rows:
            size, nonempty, single, signed = map(prod, zip(*(profiles[i] for i in r)))
            check((single-signed) % 2 == 0, 'parity count')
            total += size
            outside += size - nonempty + (single-signed)//2
        side[tag] = total, outside
        if tag in overrides:
            check(side[tag] == overrides[tag][0], 'independent side counts differ at ' + str(tag))
        row_set = tuple(sorted(rows))
        identity[tag] = certificates.setdefault(row_set,len(certificates))
        reports[tag] = {'source_rows':counts,'rows':len(rows),'pairs':comb(len(rows),2),'size':total,'outside':outside}

    core_rows = rules['S2a']['B'] + rules['S2a']['O']
    for u,v in combinations(core_rows,2):
        check(any(pair in base_relation for pair in zip(u,v)), 'ten-letter base rows')
    core = {(ten_transform(x),ten_transform(y)) for a,b in core_rows for x in regions[a] for y in regions[b]}
    changes = defaultdict(set)
    for line in exchange:
        if line and not line.startswith('#'):
            op,x,y = line.split()
            point = int(x),int(y)
            check(op in ('+', '-') and point not in changes[op], 'exchange grammar')
            changes[op].add(point)
    removed, added = changes['-'], changes['+']
    check(removed <= core and not added & core, 'exchange membership')
    keep = core - removed
    fibers = defaultdict(set)
    for x,y in keep:
        fibers[x].add(y)
    for x,y in sorted(added):
        check(all(not ball(y) & fibers[q] for q in ball(x)), 'ten-letter exchange collision')
        fibers[x].add(y)
    physical = keep | added
    outside = sum(not ((x in even and y in even) or (x in odd and y in odd)) for x,y in physical)
    side[(2,)] = len(physical),outside
    identity[(2,)] = len(certificates)
    reports[(2,)] = {'source':'Inan','removed':len(removed),'inserted':len(added),'size':len(physical),'outside':outside}
    return regions, base_relation, side, identity, reports


def check_rows(rows, separated):
    """Prove every pair has some far slot. Bit i represents row i."""
    slot_masks = []
    for column in zip(*rows):
        by_label = defaultdict(int)
        for i,label in enumerate(column):
            by_label[label] |= 1 << i
        far = {a:sum(mask for b,mask in by_label.items() if separated[a][b]) for a in by_label}
        slot_masks.append(far)
    for i,row in enumerate(rows):
        remaining = (1 << i) - 1
        for labels,a in zip(slot_masks,row):
            remaining &= ~labels[a]
        check(not remaining, f'unseparated pair of rectangles ending at {i}')


def check_parity_rule(rule):
    """Ordinary N is even parity, and A union D is odd parity."""
    even = {x+y for x,y in product('NAD',repeat=2) if (x!='N') == (y!='N')}
    odd = {x+y for x,y in product('NAD',repeat=2) if (x!='N') != (y!='N')}
    check(set(rule['N']) == even and set(rule['A']+rule['D']) == odd, 'ordinary parity rule')
    check(FLIP['N'] == 'N' and {FLIP['A'],FLIP['D']} == {'A','D'}, 'flip preserves parity')


class PhysicalSets:
    """Finite sets as unions of aligned Cartesian rectangles, with an inside and an outside leaf for each physical book."""
    def __init__(self, seed, base_relation, side, identity):
        self.size = []
        self.width = []
        self.rows = []
        self.special = {}
        self.intern = {}
        self.ordinary_neutral = set()
        self.base_relation = base_relation
        self.union_row_pairs = 0
        self.base = {a:self.leaf(('seed',a),5,len(seed[a])) for a in PORTS}
        self.flat = {}
        unique = {}
        for tag,(size,outside) in side.items():
            for mode,count in [('out',outside),('in',size-outside)]:
                key = 'flat',identity[tag],mode
                if key not in unique:
                    unique[key] = self.leaf(key,5*tag[0],count)
                self.flat[tag,mode] = unique[key]
        self.ordinary_neutral.add(self.base['N'])

    def leaf(self, name, width, size):
        i = len(self.size)
        self.size.append(size)
        self.width.append(width)
        self.rows.append(None)
        self.special[i] = name
        return i

    @cache
    def far(self, u, v):
        if u > v:
            return self.far(v,u)
        if not self.size[u] or not self.size[v]:
            return True
        if u == v or self.width[u] != self.width[v]:
            return False
        a,b = self.special.get(u),self.special.get(v)
        if a and b and a[0] == b[0] == 'seed':
            return (a[1],b[1]) in self.base_relation
        if a and b and a[0] == b[0] == 'flat':
            return a[1] == b[1] and a[2] != b[2]
        for leaf, other in ((a,v),(b,u)):
            if leaf and leaf[0] == 'flat' and leaf[2] == 'out' and other in self.ordinary_neutral:
                return True
        if a or b:
            return False
        return all(self.rectangle_far(x,y) for x in self.rows[u] for y in self.rows[v])

    def rectangle_far(self,x,y):
        if len(x) != len(y) or any(self.width[i] != self.width[j] for i,j in zip(x,y)):
            return False
        return any(self.far(i,j) for i,j in zip(x,y))

    def union(self, rectangles, width):
        rows = tuple(sorted(tuple(row) for row in rectangles))
        key = width,rows
        if key not in self.intern:
            check(all(sum(self.width[x] for x in row) == width for row in rows), 'physical alignment')
            for x,y in combinations(rows,2):
                check(self.rectangle_far(x,y), 'nonseparated physical grammar union ' + str((x,y)))
            self.union_row_pairs += comb(len(rows),2)
            i = len(self.size)
            self.size.append(sum(prod(self.size[x] for x in row) for row in rows))
            self.width.append(width)
            self.rows.append(rows)
            self.intern[key] = i
        return self.intern[key]


def replay_grammar(archive,rules,sets,lower,overrides):
    def dimensions(family):
        return sets.width[family['N']]

    def expand(rule,children):
        return {a:[tuple(child[letter] for child,letter in zip(children,pattern))
                   for pattern in patterns] for a,patterns in rule.items()}

    nodes, ordinary = [], []
    canonical_ids, canonical_keys = [], {}
    used = defaultdict(list)
    for instruction in archive['nodes']:
        op,*args = instruction
        check(op in ('b','f','h','p'), 'instruction type')
        required = {'b':0,'f':1,'p':2,'h':3}[op]
        check(len(args) == required + (2 if op == 'h' else 0) and
              all(type(i) is int and 0 <= i < len(nodes) for i in args[:required]), 'grammar operands')
        key = (op, *(canonical_ids[i] for i in args[:required]), *args[required:])
        canonical_ids.append(canonical_keys.setdefault(key,len(canonical_keys)))
        if op == 'b':
            family, is_ordinary = sets.base, True
        elif op == 'f':
            i, = args
            family = {a:nodes[i][FLIP[a]] for a in PORTS}
            is_ordinary = ordinary[i]
        else:
            left,right = map(nodes.__getitem__,args[:2])
            width = dimensions(left) + dimensions(right)
            rows = expand(rules['S2a'],(left,right))
            is_ordinary = op == 'p' and all(ordinary[i] for i in args[:2])
            if op == 'h':
                src = nodes[args[2]]
                check(dimensions(src) == dimensions(left), 'auxiliary width')
                for letter in 'NAD':
                    rows[letter] = [(src[letter],right['N'])]
                for role,(mode,port,opposite) in enumerate(zip(args[3:], 'AD','DA')):
                    if mode == 'own':
                        out = [left['A'],left['D']]
                        inside = left['N']
                    else:
                        check(mode == 'flat' and ordinary[args[0]], 'flat side requires ordinary left input')
                        k = dimensions(left)//5
                        request = k,key[1],key[2],role
                        tag = request if request in overrides else (k,)
                        if request in overrides:
                            used[request].append(len(nodes))
                        out, inside = [sets.flat[tag,'out']], sets.flat[tag,'in']
                    rows['N'].extend((part,right[opposite]) for part in out)
                    rows[port].append((inside,right[opposite]))
            family = {a:sets.union(rr,width) for a,rr in rows.items()}
        nodes.append(family)
        ordinary.append(is_ordinary)
        if is_ordinary:
            sets.ordinary_neutral.add(family['N'])
    check(set(used) == set(overrides), 'unused role override')
    representations = []
    for ids in archive['representations']:
        if len(ids) == 1:
            rep = nodes[ids[0]]
        else:
            check(len(ids) == 3, 'ternary representation')
            children = [nodes[i] for i in ids]
            rr = expand(rules['S3b'],children)
            rep = {a:sets.union(rows,sum(map(dimensions,children))) for a,rows in rr.items()}
        representations.append(rep)
    labels = [a for r,a in archive['tokens']]
    tokens = [representations[r][a] for r,a in archive['tokens']]
    rows = [tuple(parent[:7] + archive['tail_triples'][tail]) for parent in archive['parents']
            for tail in archive['templates'][parent[7]]]
    widths = [40,80,55,40,80,55,175,40,80,55]
    check(all([sets.width[tokens[t]] for t in row] == widths for row in rows), 'ten terminal block widths')
    expected = Counter(x+y+w[2]+z for w in rules['K4a'] for x,y,z in
                       product(*(rules['S3b'][w[i]] for i in (0,1,3))))
    observed = Counter(''.join(labels[t] for t in row) for row in rows)
    check(expected == observed and set(observed.values()) == {1}, 'one rectangle per permitted terminal label')
    far = [[sets.far(x,y) for y in tokens] for x in tokens]
    check_rows(rows,far)
    size = sum(prod(sets.size[tokens[t]] for t in row) for row in rows)
    check(sum(widths) == 700 and lower**700 < size*10**21000 < (lower+1)**700, 'exact root bracket')
    result = {'instructions':len(nodes),'physical_sets':len(sets.size),'grammar_union_pairs':sets.union_row_pairs,
            'representations':len(representations),
            'tokens':len(tokens),'widths':widths,'parents':len(archive['parents']),'rectangles':len(rows),
            'terminal_pairs':comb(len(rows),2),'terminal_grammar_words':len(observed),'cardinality':str(size),
            'lower_numerator':str(lower),'upper_numerator':str(lower+1),'root_denominator':str(10**30)}
    if overrides:
        result['role_nodes'] = [{'key':key,'instructions':indices} for key,indices in sorted(used.items())]
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('ahmed', type=Path, help='Ahmed repository checkout')
    parser.add_argument('sparks', type=Path, help='Sparks repository checkout')
    parser.add_argument('--selection', type=Path, help='two hexadecimal source-row masks per width')
    parser.add_argument('--roles', type=Path, help='side mask overrides keyed by width, left, right, role')
    parser.add_argument('--lower', type=int, default=LOWER, help='expected root times 10^30, rounded down')
    args = parser.parse_args()
    selection = json.loads(args.selection.read_bytes()) if args.selection else None
    roles = json.loads(args.roles.read_bytes()) if args.roles else None
    overrides = {}
    if roles:
        for key,counts,masks in roles['exceptions']:
            tag = tuple(key)
            check(len(tag)==4 and 3<=tag[0]<=9 and tag[-1] in (0,1) and tag not in overrides, 'override key')
            overrides[tag] = tuple(map(int,counts)),masks
    data = args.ahmed / 'third_party/lvfa/data'
    rules = load(data/'rules.json')
    check_parity_rule(rules['S2a'])
    seed,rel,side,identity,reports = side_counts(load(data/'bpz_seed.json'), load(args.ahmed/'data/improved-books.json'),
        load(args.sparks/'updates/2026-12-07/certificate.json'),load(data/'exchanges.txt'),rules,selection,overrides)
    result = replay_grammar(load(data/'rectangles.json.gz'),rules,PhysicalSets(seed,rel,side,identity),args.lower,overrides)
    report = {'books':{tag[0]:reports[tag] for tag in sorted(reports) if len(tag) == 1},'terminal':result}
    if roles:
        check(result['cardinality'] == str(roles['M']), 'claimed cardinality differs from replay')
        report['role_books'] = [{'key':tag,**reports[tag]} for tag in sorted(overrides)]
    print(json.dumps(report,indent=2))


if __name__ == '__main__':
    main()
