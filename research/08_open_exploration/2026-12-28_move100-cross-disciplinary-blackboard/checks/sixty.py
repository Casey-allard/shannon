"""Check Champagne's pinned partial-code grammar using output boxes and inferred relations."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
import sys
from cover import library, tile

if not __debug__:
    raise RuntimeError("Assertions required")

U = 1 << 224


def geometry(c):
    out = set().union(*(tile(x, 1) for x in c))
    assert len(out) == 32*len(c) and c
    return out


def public(data, z, base):
    # Mask of parities touched by a word, bit 0 even, bit 1 odd.
    out, width, profile = {}, {}, {}
    nodes = data['public']
    even, odd = base['N'], base['A'] | base['D']

    def size(u):
        return -u if u < 0 else width[u]

    def weights(u):
        return {(0, 3): 1} if u < 0 else profile[u]

    @lru_cache(None)
    def apart(a, b):
        assert size(a) == size(b)
        if min(a, b) < 0:
            return False
        if a in out:
            return out[a].isdisjoint(out[b])
        return all(apart(i, k) or apart(j, l)
                   for (i, j), (k, l) in product(nodes[a], nodes[b]))

    for u, node in enumerate(nodes):
        count = Counter()
        if type(node[0]) is int:
            width[u] = 1
            out[u] = geometry(node)
            for x in node:
                f = tile(x, 1)
                count[1, int(bool(f & even)) + 2*int(bool(f & odd))] += 1
        else:
            assert all(type(a) is int and a < u for pair in node for a in pair)
            (l, r), = {(size(a), size(b)) for a, b in node}
            width[u] = l+r
            for (a, b), (c, d) in combinations(node, 2):
                assert apart(a, c) or apart(b, d)
            for a, b in node:
                for (i, x), n in weights(a).items():
                    for (j, y), m in weights(b).items():
                        mask = sum({1 << (s ^ t) for s in range(2) for t in range(2)
                                    if (x >> s)&1 and (y >> t)&1})
                        count[i+j, mask] += n*m
        profile[u] = count
    coefficients = []
    for k, rows in enumerate(data['rows'], 1):
        table = []
        for u, labels in rows:
            assert u >= 0 and size(u) == k
            pq = [0, 0]
            for (d, mask), count in weights(u).items():
                pq[not (mask & 1)] += count * (U*z**d//U**d)
            table.append((labels, pq))
        tests = {(a, b) for (u, a), (v, b) in combinations(rows, 2) if not apart(u, v)}
        coefficients.append((table, tests))
    return coefficients


def leaf(seed, reverse):
    sets = dict(seed)
    if reverse:
        for a, b in ('AD', 'HV'):
            sets[a], sets[b] = sets[b], sets[a]
    for role, body in zip('TIGXLJRKYZW', ('N','A','D','ND','N','NA','D','D','A','N','ND')):
        sets[role] = set().union(*(sets[x] for x in body))
        assert len(sets[role]) == sum(len(sets[x]) for x in body)
    relation = frozenset((a, b) for a, b in product(sets, repeat=2)
                         if sets[a].isdisjoint(sets[b]))
    return {x: len(y)//32 for x,y in sets.items()}, relation


@lru_cache(None)
def combine(left, right, form):
    grammar = dict(form)

    def separated(pair, other):
        return (pair[0], other[0]) in left or (pair[1], other[1]) in right

    for terms in grammar.values():
        assert all(separated(x,y) for x,y in combinations(terms, 2))
    return frozenset((a,b) for a,b in product(grammar, repeat=2)
                     if all(separated(x,y) for x,y in product(grammar[a],grammar[b])))


def tree(node, leaves, previous, yz):
    if isinstance(node, str):
        return (1, *leaves[node])
    l, r, *bits = node
    k, x, rel = tree(l, leaves, previous, yz)
    j, y, right = tree(r, leaves, previous, yz)
    x = dict(x)
    x['*'] = U
    # Ordinary N, A, D always refer to the physical spine, irrespective
    # of any calls in the other labels. Only N needs a parity guarantee.
    i, h = bits or [0, 0]
    if i or h:
        x['P'], x['Q'] = previous[k-1]
        rel = rel.union({('P','Q'), ('Q','P'), ('N','Q'), ('Q','N')})
    n, a, d = 'NAD' if bits else 'TIG'
    def split(call):
        return ('P', 'Q') if call else (n, a+d)
    p, q = split(i)
    u, v = split(h)
    f, g = split(i and k > yz)
    forms = {
        'N': [('N','N'),('AD','AD')], 'A': [('A','N'),('N','D')],
        'D': [('D','N'),('N','A')],
        'B': [('B','B'),('H','G'),('V','I'),(d,'V'),(a,'H')],
        'H': [('H','T'),(n,'V')], 'V': [('V','T'),(n,'H')],
        'T': [('T','T'),(q,'G'),(v,'I')],
        'G': [('G','T'),(u,'I')], 'I': [('I','T'),(p,'G')],
        'Y': [('Y','T'),(f,'G')], 'Z': [('Z','T'),(g,'G')],
        'L': [('L','T'),(q,'G')], 'J': [('J','T'),('*','G')],
        'K': [('K','T'),('*','I')], 'R': [('R','T'),('*','I')],
        'X': [('X','T'),(q,'G'),('*','I')]}
    forms['W'] = forms['Z']+forms['K']
    grammar = {a:tuple(t for s in terms for t in product(*s)) for a,terms in forms.items()}
    relation = combine(rel, right, tuple(grammar.items()))
    weights = {c:sum(x[m]*y[b] for m,b in terms)//U for c,terms in grammar.items()}
    return k+j, weights, relation


def evaluate(data, numerator, extra=0):
    z = U * 10**65 // numerator**5
    base = {a:geometry(c) for a,c in data['seed'].items()}
    coeff = public(data, z, base)
    leaves = {}
    for name in 'ab':
        counts, rel = leaf(base, name=='b')
        assert all((a,b) in rel for a,b in combinations('NAD',2))
        assert counts['N']==322 and counts['A']+counts['D']==45
        leaves[name] = {a:w*z for a,w in counts.items()}, rel
    previous = []
    e, o = U, 0
    for _ in coeff:
        e, o = (322*e+45*o)*z//U, (45*e+322*o)*z//U
        previous.append([e,o])

    def process(forest, tests, rows):
        ts = [tree(node, leaves, previous, data['yz']) for node in forest]
        for a,b in tests:
            assert any((x,y) in t[2] for t,x,y in zip(ts,a,b,strict=True))
        total = [0,0]
        for labels, pq in rows:
            mass = U
            for (_, wt, _), role in zip(ts,labels,strict=True):
                if role != '*':
                    assert role in 'BHVTIGXLJRKYZW'
                    mass = mass * wt[role]//U
            for bit in range(2):
                total[bit] += mass*pq[bit]//U
        return total

    depth = 0
    for reps, forests in [(data['start'],data['trees'])]+data['later']:
        for _ in range(reps):
            previous = [process(t, tests, rows) for t,(rows,tests)
                        in zip(forests,coeff,strict=True)]
            depth += 1
    patterns, roots = data['inner']
    assert depth == 60 and all(set(p)-{'*'} for p in patterns)
    forests = data["later"][-1][1]
    for _ in range(extra):
        previous = [process(t, tests, rows) for t,(rows,tests)
                    in zip(forests,coeff,strict=True)]
    final = process(roots, combinations(patterns,2), [(p,[U,0]) for p in patterns])
    return final[0]-U


if __name__ == '__main__':
    data = library(sys.argv[1])
    margin = evaluate(data, 32588576710968)
    assert margin * 10**13 > 217*U
    print('PASS 60 rounds, lower margin in units 2^-224:', margin)
    assert evaluate(data, 32588576710969) < 0
    print('PASS adjacent threshold fails this lower certificate')
    extended = evaluate(data, 32588576710969, extra=20)
    assert extended * 10**16 > 970*U
    print('PASS 80 rounds, lower margin in units 2^-224:', extended)
