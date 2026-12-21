"""For every one of the 56 off-diagonal P3-star support triples e, find a feasible
monomial-degeneration matching D_e = {e} union {three diagonal triples} and an
explicit integer weight certificate (alpha,beta,gamma) whose unique minimiser over
the full P3 support is D_e.  This gives an explicit monomial degeneration of EVERY
non-diagonal P3-star-fitting tensor to a tensor GL-equivalent to <4>."""
import sys
sys.dont_write_bytecode = True
import os, json
from itertools import combinations, product
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
P = 7
N = {a: [(a - 1) % P, a, (a + 1) % P] for a in range(P)}


def acyclic_with_order(edges):
    adj = {i: [] for i in range(P)}
    for u, v in edges:
        adj[u].append(v)
    state = {i: 0 for i in range(P)}
    order = []

    def dfs(u):
        state[u] = 1
        for v in adj[u]:
            if state[v] == 1:
                return False
            if state[v] == 0 and not dfs(v):
                return False
        state[u] = 2
        order.append(u)
        return True
    for i in range(P):
        if state[i] == 0 and not dfs(i):
            return None
    return order  # order: vertices appended after successors -> edges u->v means v before u


def feasible_map(A, choices):
    if len(set(choices)) < len(A):
        return None
    edges = []
    for a, ba in zip(A, choices):
        for b in N[a]:
            if b != ba:
                edges.append((b, ba))   # beta(b) > beta(ba)
    order = acyclic_with_order(edges)
    if order is None:
        return None
    # assign beta(ba) < beta(b) for edges (b,ba). order has successors first:
    # topological order: if edge u->v then v appears before u in 'order'.
    # define beta(u) = position of u in order, so v earlier -> smaller.
    pos = {v: i for i, v in enumerate(order)}
    beta = {v: pos[v] for v in range(P)}
    ok = True
    for a, ba in zip(A, choices):
        for b in N[a]:
            if b != ba and not (beta[ba] < beta[b]):
                ok = False
    return beta if ok else None


def build_cert(e):
    a_e, b_e, c_e = e
    # D = {e} union 3 diagonal triples: centers A must include a_e with b_a=b_e,c_a=c_e? 
    # Not necessarily: e could correspond to one selected center a in A.  We need
    # e = (a, b_a, c_a) for some a in A.
    # Try all A containing a_e of size 4 and b-maps with b_{a_e}=b_e,
    # c-maps with c_{a_e}=c_e.
    for A in combinations(range(P), 4):
        if a_e not in A:
            continue
        Av = list(A)
        idx = Av.index(a_e)
        bmaps = []
        for choices in product(*[N[a] for a in A]):
            if choices[idx] != b_e:
                continue
            beta = feasible_map(A, choices)
            if beta is not None:
                bmaps.append((choices, beta))
        cmaps = []
        for choices in product(*[N[a] for a in A]):
            if choices[idx] != c_e:
                continue
            gamma = feasible_map(A, choices)
            if gamma is not None:
                cmaps.append((choices, gamma))
        for bch, beta in bmaps:
            for cch, gamma in cmaps:
                # alpha so that A is the exact set of minimisers of
                # w(a)=alpha(a)+beta(b_a)+gamma(c_a)
                w = {a: beta[bch[i]] + gamma[cch[i]] for i, a in enumerate(Av)}
                wmin = min(w.values())
                alpha = {}
                for a in range(P):
                    if a in w:
                        alpha[a] = wmin - w[a]
                    else:
                        alpha[a] = wmin + 5 - (min(beta[b] for b in N[a]) + min(gamma[c] for c in N[a]))
                # verify minimisers over all P3 support
                mins = []
                for a in range(P):
                    for b in N[a]:
                        for c in N[a]:
                            ee = alpha[a] + beta[b] + gamma[c]
                            if ee < 0:
                                return None
                            if ee == 0:
                                mins.append((a, b, c))
                D = set((a, bch[i], cch[i]) for i, a in enumerate(Av))
                if set(mins) == D and len(D) == 4:
                    return {"e": list(e), "A": Av,
                            "b": list(bch), "c": list(cch),
                            "alpha": {str(k): alpha[k] for k in range(P)},
                            "beta": {str(k): beta[k] for k in range(P)},
                            "gamma": {str(k): gamma[k] for k in range(P)},
                            "D": [list(t) for t in sorted(D)]}
    return None


offdiag = []
for a in range(P):
    for b in [(a - 1) % P, a, (a + 1) % P]:
        for c in [(a - 1) % P, a, (a + 1) % P]:
            if not (a == b == c):
                offdiag.append((a, b, c))
offdiag = sorted(set(offdiag))
certs = {}
missing = []
for e in offdiag:
    cert = build_cert(e)
    if cert is None:
        missing.append(e)
    else:
        certs[str(e)] = cert
print("offdiag entries:", len(offdiag), "certificates found:", len(certs), "missing:", missing)
# Summarise: for each certificate D consists of e plus how many diagonal triples
hist = {}
for k, cert in certs.items():
    nd = sum(1 for t in cert["D"] if t[0] == t[1] == t[2])
    hist[nd] = hist.get(nd, 0) + 1
print("diagonal triple counts in witness D:", hist)
out = os.path.join(HERE, "..", "outputs", "p3_universal_witness.json")
with open(out, "w") as f:
    json.dump({"certs": certs, "missing": missing, "hist": hist}, f, indent=1)
print("wrote", out)
