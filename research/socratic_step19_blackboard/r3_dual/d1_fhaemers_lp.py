"""d1: subspace-dimension LP lower bound on the fractional Haemers number H_f^F(G[q])
(G[q] = blow-up of G by independent sets of sizes q_v), valid over EVERY field F.

Lemma (proved in r3_dual_prover.md, Sec. 2). In any (s,d)-representation of G[q], put
W_v = sum of the column spaces of the copies of v (dim s*q_v). Then
  (i)  {W_v : v in I} is a direct sum for every independent I;
  (ii) for u not in I, W_u cap (+)_{I} W_v  is contained in  W_u cap (+)_{I cap N(u)} W_v.
Normalise by s: x_{u,J} := dim(W_u cap (+)_J W_v)/s for independent J subset N(u).
Valid constraints:
  t >= q_u + q(I) - x_{u, I cap N(u)}          (all u, independent I not containing u)
  t >= q(I)                                     (independent I)
  x_{u,J} <= q_u,  x_{u,J} <= q(J),  x monotone in J,
  x_{u,J} >= sum_{w in J} x_{u,{w}}             (the pieces W_u cap W_w, w in J, are independent)
  x_{u,{w}} = x_{w,{u}}                          (symmetric)
  sum_{u in K} x_{w,{u}} <= q_w  for independent K subset N(w)   (follows from the above)
Minimum t is a lower bound for H_f^F(G[q]) for every field F.
"""
import itertools, sys
import numpy as np
from scipy.optimize import linprog


def indep_sets(nv, adj):
    out = []
    for r in range(1, nv + 1):
        for S in itertools.combinations(range(nv), r):
            if all(not adj[a][b] for a, b in itertools.combinations(S, 2)):
                out.append(frozenset(S))
    return out


def lp_bound(names, edges, q, verbose=True):
    nv = len(names)
    adj = [[False] * nv for _ in range(nv)]
    for a, b in edges:
        adj[a][b] = adj[b][a] = True
    IS = indep_sets(nv, adj)
    N = [frozenset(j for j in range(nv) if adj[u][j]) for u in range(nv)]
    # variables: t, then x_{u,J} for J nonempty independent subset of N(u)
    var = {"t": 0}
    for u in range(nv):
        for J in IS:
            if J <= N[u]:
                var[(u, J)] = len(var)
    nvar = len(var)
    A, b = [], []

    def row(coefs, rhs):  # sum coefs*var <= rhs
        r = np.zeros(nvar)
        for k, c in coefs:
            r[var[k]] += c
        A.append(r); b.append(rhs)

    for I in IS:
        row([("t", -1.0)], -float(sum(q[v] for v in I)))
        for u in range(nv):
            if u in I:
                continue
            J = I & N[u]
            base = q[u] + sum(q[v] for v in I)
            if J:
                row([("t", -1.0), ((u, J), -1.0)], -float(base))
            else:
                row([("t", -1.0)], -float(base))
    bounds = [(None, None)] * nvar
    for key, i in var.items():
        if key == "t":
            continue
        u, J = key
        bounds[i] = (0.0, float(min(q[u], sum(q[v] for v in J))))
        if len(J) >= 2:
            row([((u, frozenset([w])), 1.0) for w in J] + [((u, J), -1.0)], 0.0)
            for w in J:  # monotone
                row([((u, J - {w}), 1.0), ((u, J), -1.0)], 0.0)
    eq_A, eq_b = [], []
    for u in range(nv):
        for w in N[u]:
            if u < w:
                r = np.zeros(nvar)
                r[var[(u, frozenset([w]))]] = 1
                r[var[(w, frozenset([u]))]] = -1
                eq_A.append(r); eq_b.append(0.0)
    c = np.zeros(nvar); c[0] = 1.0
    res = linprog(c, A_ub=np.array(A), b_ub=np.array(b), A_eq=np.array(eq_A) if eq_A else None,
                  b_eq=np.array(eq_b) if eq_b else None, bounds=bounds, method="highs")
    assert res.status == 0, res.message
    if verbose:
        xs = {f"{names[u]}{names[next(iter(J))]}": round(res.x[i], 6)
              for (key, i) in var.items() if key != "t" for (u, J) in [key] if len(J) == 1 and u < next(iter(J))}
        print("   pairwise intersections x_e =", xs)
    return res.fun


def frac_cover(nv, edges, q):
    # weighted fractional clique cover = max sum q x, x_u + x_v <= 1 on edges, x<=1 (triangle-free graphs here)
    A = []
    for a, b in edges:
        r = np.zeros(nv); r[a] = r[b] = 1; A.append(r)
    res = linprog(-np.array(q, float), A_ub=np.array(A), b_ub=np.ones(len(A)), bounds=[(0, 1)] * nv, method="highs")
    return -res.fun


if __name__ == "__main__":
    pent = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]  # B-A-V-H-D-B
    cases = {
        "C5 (unweighted)": (["B", "A", "V", "H", "D"], pent, [1, 1, 1, 1, 1]),
        "Q  = pent(37,19,8,8,26)": (["B", "A", "V", "H", "D"], pent, [37, 19, 8, 8, 26]),
        "H6 = Q + pendant N=322 (B=359)": (["B", "A", "V", "H", "D", "N"], pent + [(0, 5)], [359, 19, 8, 8, 26, 322]),
        "R  = pent(327,26,8,8,19) + pendant 290": (["B", "A", "V", "H", "D", "N"], pent + [(0, 5)], [327, 26, 8, 8, 19, 290]),
        "merged C5[359,19,8,8,348]": (["B", "A", "V", "H", "D"], pent, [359, 19, 8, 8, 348]),
    }
    for name, (nm, E, q) in cases.items():
        print(name)
        L = lp_bound(nm, E, q)
        print(f"   LP lower bound on H_f^F (every field) = {L:.6f};  fractional clique cover = {frac_cover(len(q), E, q):.6f}")
    sys.stdout.flush()
