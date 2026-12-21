"""Exact decomposition of the d10 M=134705 seed into 5 disjoint Cartesian rectangles over Z7^5 x Z7^5.
Writes factors.json and verifies the decomposition from the raw seed."""
import json, hashlib, os, sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
CAMPAIGN = os.path.abspath(os.path.join(HERE, '..', '..', '..', '..', '..', '..'))
SEED_D10 = os.path.join(CAMPAIGN, 'seeds', 'd10_M134705.json')
SEED_D5 = os.path.join(CAMPAIGN, 'seeds', 'd5_M367.txt')

def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()

with open(SEED_D10) as f:
    d10 = json.load(f)
pts = [tuple(p) for p in d10['points']]
assert len(pts) == 134705 and len(set(pts)) == 134705 and all(len(p) == 10 and all(0 <= x < 7 for x in p) for p in pts)
with open(SEED_D5) as f:
    d5 = [tuple(map(int, line.split())) for line in f if line.strip() and not line.startswith('#')]
assert len(d5) == 367 and len(set(d5)) == 367
A = set(d5)

rows = defaultdict(set)
for p in pts:
    rows[p[:5]].add(p[5:])
R = set(rows)
# row classes
H = {r for r in R if len(rows[r]) == 363}
E = {r for r in R if len(rows[r]) == 358}
assert E == A - H and len(E) == 4
F = {r for r in R if len(rows[r]) == 9}
Gp = {r for r in R if len(rows[r]) == 4 and rows[r] != E}
B0 = {r for r in R if len(rows[r]) == 4 and rows[r] == E}
G = rows[next(iter(F))]
C1 = rows[next(iter(E))]
for r in E: assert rows[r] == C1
for r in F: assert rows[r] == G
for r in H: assert rows[r] == H
for r in Gp: assert rows[r] == F
for r in B0: assert rows[r] == E
assert len(H)==363 and len(E)==4 and len(B0)==358 and len(C1)==358 and len(F)==4 and len(G)==9 and len(Gp)==9
rects = [('H','H'),('E','C1'),('B0','E'),('F','G'),('Gp','F')]
sets = {'H':H,'E':E,'B0':B0,'C1':C1,'F':F,'G':G,'Gp':Gp}
# exact reconstruction check
S = set()
for xname, yname in rects:
    for a in sets[xname]:
        for b in sets[yname]:
            S.add(a + b)
assert S == set(pts), (len(S), len(set(pts)), len(S - set(pts)), len(set(pts) - S))
# python exact packing + cross-conflict veracity
def cyc(a,b):
    d = abs(a-b)
    return min(d, 7-d)
def conf(p,q):
    return all(cyc(p[i],q[i]) < 2 for i in range(len(p)))
def ispack(X):
    X = sorted(X); n = len(X)
    return all(not conf(X[i], X[j]) for i in range(n) for j in range(i))
pack = {k: ispack(v) for k,v in sets.items()}
assert all(pack.values()), pack
cross = {}
names = ['H','E','B0','C1','F','G','Gp']
for i,n1 in enumerate(names):
    for n2 in names[i:]:
        if n1 == n2:
            continue
        cross[f'{n1}-{n2}'] = sum(1 for a in sets[n1] for b in sets[n2] if conf(a,b))
zero_pairs = [k for k,v in cross.items() if v == 0]
# rectangle cross conditions
rect_pair_evidence = []
for i in range(len(rects)):
    for j in range(i):
        x1,y1 = rects[i]; x2,y2 = rects[j]
        rx = sum(1 for a in sets[x1] for b in sets[x2] if a != b and conf(a,b))
        ry = sum(1 for a in sets[y1] for b in sets[y2] if a != b and conf(a,b))
        # careful same-set case: distinct pairs only; packing guarantees zero anyway
        assert rx == 0 or ry == 0, (rects[i], rects[j], rx, ry)
        rect_pair_evidence.append({'r1': list(rects[i]), 'r2': list(rects[j]),
                                   'row_distinct_conflicts': rx, 'col_distinct_conflicts': ry,
                                   'witness_factor': 'row' if rx == 0 else 'col'})
out = {
    'source_d10': SEED_D10, 'sha256_d10': sha(SEED_D10),
    'source_d5': SEED_D5, 'sha256_d5': sha(SEED_D5),
    'd': 10, 'M': 134705,
    'rectangles': [list(r) for r in rects],
    'factor_sizes': {k: len(v) for k,v in sets.items()},
    'factor_lists': {k: [list(x) for x in sorted(v)] for k,v in sets.items()},
    'factor_packing_python': pack,
    'distinct_cross_conflict_counts': cross,
    'zero_conflict_factor_pairs': zero_pairs,
    'rectangle_pair_evidence': rect_pair_evidence,
    'length_sum_check': sum(len(sets[x])*len(sets[y]) for x,y in rects),
    'exact_set_match_seed': True,
}
with open(os.path.join(HERE, 'd10_factors.json'), 'w') as f:
    json.dump(out, f, indent=1)
print(json.dumps({k: out[k] for k in ('factor_sizes','factor_packing_python','zero_conflict_factor_pairs','length_sum_check','exact_set_match_seed')}, indent=1))
print('wrote', os.path.join(HERE, 'd10_factors.json'))
