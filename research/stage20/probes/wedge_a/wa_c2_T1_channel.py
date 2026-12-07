"""A-C2.2 toy kill-switch T1: information-spectrum / epsilon-error converse barrier.
For a graph G, every channel W whose confusability graph is contained in G has zero-error capacity
>= Theta(G), so any converse proved via a compatible channel is >= min_W C(W) >= min_W I(U;W).
Outputs WLOG = maximal cliques (and sub-cliques) of G; we minimise the convex function I(U;W) over all W
(not only symmetric ones) and compare with log of the fractional clique cover chi_bar_f(G) = |V|/omega(G)
(VT graphs).  Prediction: C_5 -> 2.5, C_7 -> 3.5, C_7^c -> 7/3, all >= Lovasz theta (dead for UB<theta)."""
import itertools, json, os
import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))


def cliques(n, conn):
    adj = lambda a, b: ((a - b) % n) in conn or ((b - a) % n) in conn
    cl = []
    for k in range(1, 4):
        for c in itertools.combinations(range(n), k):
            if all(adj(a, b) for a, b in itertools.combinations(c, 2)):
                cl.append(c)
    # WLOG maximal cliques: mapping an output to a containing maximal clique is a deterministic
    # post-processing (data processing => I does not increase) and keeps confusability inside G.
    return [c for c in cl if not any(set(c) < set(d) for d in cl)]


def min_I(n, conn, seed=0):
    cl = cliques(n, conn)
    inc = [[j for j, c in enumerate(cl) if x in c] for x in range(n)]
    sizes = [len(i) for i in inc]
    off = np.cumsum([0] + sizes)

    def unpack(z):
        W = np.zeros((n, len(cl)))
        for x in range(n):
            e = np.exp(z[off[x]:off[x + 1]] - z[off[x]:off[x + 1]].max())
            W[x, inc[x]] = e / e.sum()
        return W

    def I(z):
        W = unpack(z)
        py = W.mean(0)
        with np.errstate(divide='ignore', invalid='ignore'):
            t = np.where(W > 0, W * np.log2(W / py[None, :]), 0.0)
        return t.sum() / n

    rng = np.random.default_rng(seed)
    best = None
    for r in range(20):
        z0 = rng.normal(size=off[-1]) * 3
        res = minimize(I, z0, method='L-BFGS-B')
        if best is None or res.fun < best:
            best = res.fun
    return 2 ** best


out = {}
for name, n, conn, theta in (('C5', 5, {1}, np.sqrt(5)), ('C7', 7, {1}, 3.3176672073940956),
                             ('C7c', 7, {2, 3}, 2.1099162641747427)):
    v = min_I(n, conn)
    out[name] = dict(min_W_2powI_uniform=float(v), lovasz_theta=float(theta), dead=bool(v >= theta - 1e-9))
    print(name, out[name])
json.dump(out, open(os.path.join(HERE, 'out', 'c2_T1_channel_barrier.json'), 'w'), indent=1)
