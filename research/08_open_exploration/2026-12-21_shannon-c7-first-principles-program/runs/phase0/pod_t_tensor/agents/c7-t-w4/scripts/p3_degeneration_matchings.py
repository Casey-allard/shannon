"""Enumerate all monomial-degeneration 4-matchings D for the P3-star support.

A monomial degeneration <4> <=_deg T via coordinate weights alpha,beta,gamma exists
with leading diagonal set D = {(a,b_a,c_a): a in A*} (|A*|=4, all a, b_a, c_a
distinct) iff
  * b_a in N[a]={a-1,a,a+1} is the unique beta-minimum over N[a] for each a in A*
    (and globally the strict preference constraints are acyclic), and similarly c_a
    for gamma, and
  * alpha can always be chosen so that A* is exactly the set of minimisers of
    alpha(a)+beta(b_a)+gamma(c_a).
We enumerate all such D and analyse how many diagonal triples they use and what
off-diagonal support avoids all of them.
"""
import sys
sys.dont_write_bytecode = True
import os, json
from itertools import combinations, product
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
P = 7
N = {a: [(a - 1) % P, a, (a + 1) % P] for a in range(P)}


def acyclic(edges):
    adj = {i: [] for i in range(P)}
    for u, v in edges:
        adj[u].append(v)
    state = {i: 0 for i in range(P)}

    def dfs(u):
        state[u] = 1
        for v in adj[u]:
            if state[v] == 1:
                return False
            if state[v] == 0 and not dfs(v):
                return False
        state[u] = 2
        return True
    return all(state[i] != 0 or dfs(i) for i in range(P))


def feasible_map(A, choices):
    if len(set(choices)) < len(A):
        return False
    edges = []
    for a, ba in zip(A, choices):
        for b in N[a]:
            if b != ba:
                edges.append((b, ba))   # beta(b) > beta(ba)
    return acyclic(edges)


byA = {}
for A in combinations(range(P), 4):
    maps = []
    for choices in product(*[N[a] for a in A]):
        if feasible_map(A, choices):
            maps.append(choices)
    byA[A] = maps
tot = sum(len(v) ** 2 for v in byA.values())
print("feasible b-maps per A (sum):", sum(len(v) for v in byA.values()))
print("total feasible D:", tot)
# analyse diagonal usage
hist = {}
Ds = set()
for A, maps in byA.items():
    for b in maps:
        for c in maps:
            D = tuple(sorted((a, b[i], c[i]) for i, a in enumerate(A)))
            Ds.add(D)
print("distinct D:", len(Ds))
for D in Ds:
    nd = sum(1 for (a, b, c) in D if a == b == c)
    hist[nd] = hist.get(nd, 0) + 1
print("diagonal-count histogram:", hist)
maxdiag = max(hist)
print("max diagonal triples in a feasible D:", maxdiag)
examples = {}
for D in Ds:
    nd = sum(1 for (a, b, c) in D if a == b == c)
    examples.setdefault(nd, D)
for nd in sorted(examples):
    print("example nd=", nd, examples[nd])

# Save all D (as sorted tuple triples)
out = os.path.join(HERE, "..", "outputs", "p3_degeneration_matchings.json")
with open(out, "w") as f:
    json.dump({"total": len(Ds), "hist": hist,
               "D": [[list(t) for t in D] for D in sorted(Ds)]}, f)
print("wrote", out)
