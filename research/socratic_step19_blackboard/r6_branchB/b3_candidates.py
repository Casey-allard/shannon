"""Seat B, Task 3 calibrations.

(1) Candidate B3.2 "transplanted G27 mechanism": fitting matrices of C7^{boxtimes n} inside the symmetric
    (D7^n x| S_n)-invariant algebra, M = sum_k c_k e_k(A_1..A_n) (support {0,+-1}^n). Exact minimum rank by
    enumerating every coefficient vector forced by n vanishing conditions (generic zero patterns) and evaluating
    all eigen-types. Compared with theta^n, (7/2)^n and the tensor-power value 5^n.
(2) Candidate B3.3 "clique-complex topology": total Betti numbers (GF(2) and Q) of Cl(G) for
    C5, C7, C7bar, C5xC5, C7xC7 (strong products) - Kunneth multiplicativity check and soundness check vs alpha.
(3) Thm B2.5 boost lemma: explicit Lorentz-boosted orthonormal representation of empty graph K_m-bar in R^{m,1}
    with handle overlap gamma arbitrarily large (any angle-based bound is unsound once a timelike direction exists).
Writes b3_candidates.json.
"""
import itertools
import json
import math
from fractions import Fraction
import numpy as np

out = {}
theta = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))

# ------------------------------------------------------------------ (1) symmetric-algebra Haemers on C7^n
lam = [2.0] + [2 * math.cos(2 * math.pi * j / 7) for j in (1, 2, 3)]
mult1 = [1, 2, 2, 2]

def types(n):
    for k0 in range(n + 1):
        for k1 in range(n + 1 - k0):
            for k2 in range(n + 1 - k0 - k1):
                yield (k0, k1, k2, n - k0 - k1 - k2)

def esym(vals, n):
    # elementary symmetric polynomials e_0..e_n of a multiset
    e = [1.0] + [0.0] * n
    for v in vals:
        for k in range(n, 0, -1):
            e[k] += v * e[k - 1]
    return e

def multiplicity(t):
    n = sum(t)
    m = math.factorial(n)
    for x in t:
        m //= math.factorial(x)
    return m * 2 ** (t[1] + t[2] + t[3])

sym = {}
for n in (1, 2, 3, 4):
    T = list(types(n))
    E = np.array([esym([lam[j] for j in range(4) for _ in range(t[j])], n) for t in T])  # |T| x (n+1)
    mult = np.array([multiplicity(t) for t in T])
    best = None
    for Z in itertools.combinations(range(len(T)), n):
        # solve E[Z] c = 0 with c_0 = 1  ->  E[Z][:,1:] c' = -E[Z][:,0]
        Aeq = E[list(Z), 1:]
        b = -E[list(Z), 0]
        try:
            cp = np.linalg.solve(Aeq, b)
        except np.linalg.LinAlgError:
            continue
        c = np.concatenate([[1.0], cp])
        vals = E @ c
        scale = max(1.0, np.abs(vals).max())
        rank = int(mult[np.abs(vals) > 1e-9 * scale].sum())
        if best is None or rank < best[0]:
            best = (rank, Z)
    sym[n] = {"min_rank_symmetric_algebra": best[0], "per_letter": best[0] ** (1 / n),
              "theta^n": theta ** n, "3.5^n": 3.5 ** n, "5^n(tensor)": 5 ** n, "7^n": 7 ** n}
out["B3.2_symmetric_algebra_haemers_C7^n"] = sym

# ------------------------------------------------------------------ (2) clique complex Betti numbers
def circ(n, steps):
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        for s in steps:
            A[i, (i + s) % n] = A[(i + s) % n, i] = 1
    return A

def strong(A, B):
    n, m = len(A), len(B)
    I1, I2 = np.eye(n, dtype=int), np.eye(m, dtype=int)
    C = np.kron(A + I1, B + I2)
    C = (C > 0).astype(int)
    np.fill_diagonal(C, 0)
    return C

def cliques(A):
    n = len(A)
    nbr = [set(np.nonzero(A[i])[0]) for i in range(n)]
    simplices = {0: [(i,) for i in range(n)]}
    d = 0
    while simplices[d]:
        nxt = []
        for s in simplices[d]:
            common = set.intersection(*(nbr[v] for v in s))
            for v in common:
                if v > s[-1]:
                    nxt.append(s + (v,))
        d += 1
        simplices[d] = nxt
    return {k: v for k, v in simplices.items() if v}

def rank_mod2(M):
    M = M.copy() % 2
    r = 0
    rows, cols = M.shape
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i, c]:
                piv = i; break
        if piv is None:
            continue
        M[[r, piv]] = M[[piv, r]]
        for i in range(rows):
            if i != r and M[i, c]:
                M[i] ^= M[r]
        r += 1
        if r == rows:
            break
    return r

def betti(A):
    S = cliques(A)
    dims = sorted(S)
    idx = {d: {s: i for i, s in enumerate(S[d])} for d in dims}
    ranks2, ranksQ = {}, {}
    for d in dims:
        if d == 0:
            continue
        D = np.zeros((len(S[d - 1]), len(S[d])), dtype=np.int64)
        for j, s in enumerate(S[d]):
            for k in range(len(s)):
                face = s[:k] + s[k + 1:]
                D[idx[d - 1][face], j] = (-1) ** k
        ranks2[d] = rank_mod2(D.astype(np.uint8))
        ranksQ[d] = int(np.linalg.matrix_rank(D.astype(float)))
    b2, bQ = [], []
    for d in dims:
        b2.append(len(S[d]) - ranks2.get(d, 0) - ranks2.get(d + 1, 0))
        bQ.append(len(S[d]) - ranksQ.get(d, 0) - ranksQ.get(d + 1, 0))
    return {"f_vector": [len(S[d]) for d in dims], "betti_GF2": b2, "betti_Q": bQ,
            "total_GF2": sum(b2), "euler": sum((-1) ** d * len(S[d]) for d in dims)}

C5, C7, C7b = circ(5, [1]), circ(7, [1]), circ(7, [2, 3])
alpha = {"C5": 2, "C7": 3, "C7bar": 2, "C5xC5": 5, "C7xC7": 10}
topo = {}
for nm, A in [("C5", C5), ("C7", C7), ("C7bar", C7b), ("C5xC5", strong(C5, C5)), ("C7xC7", strong(C7, C7)),
              ("C7xC7bar", strong(C7, C7b))]:
    b = betti(A)
    b["alpha"] = alpha.get(nm)
    b["sound(total>=alpha)"] = None if b["alpha"] is None else b["total_GF2"] >= b["alpha"]
    topo[nm] = b
out["B3.3_clique_complex_topology"] = topo

# ------------------------------------------------------------------ (3) boost lemma for Thm B2.5
def boost_check(m, t):
    # R^{m,1}: coordinates (x_1..x_m, tau), form diag(1,..,1,-1)
    eta = np.diag([1.0] * m + [-1.0])
    u = np.zeros(m + 1); u[:m] = 1 / math.sqrt(m)
    tau = np.zeros(m + 1); tau[m] = 1.0
    def B(v):
        # boost of rapidity t in the plane (u, tau); identity on the orthogonal complement
        a = v @ eta @ u; b = -(v @ eta @ tau)
        rest = v - a * u - b * tau
        return rest + (a * math.cosh(t) + b * math.sinh(t)) * u + (a * math.sinh(t) + b * math.cosh(t)) * tau
    P = [B(np.eye(m + 1)[i]) for i in range(m)]
    G = np.array([[p @ eta @ q for q in P] for p in P])
    c = u  # spacelike unit handle
    overlaps = [(c @ eta @ p) ** 2 for p in P]
    return {"m": m, "t": t, "gram_is_identity": bool(np.allclose(G, np.eye(m))), "handle_norm": float(c @ eta @ c),
            "min_overlap_gamma": float(min(overlaps)), "lovasz_style_value_1/gamma": float(1 / min(overlaps)),
            "alpha(K_m-bar)": m}
out["B2.5_boost_lemma"] = [boost_check(5, t) for t in (0.0, 1.0, 2.0, 3.0)]
with open(__file__.replace(".py", ".json"), "w") as fh:
    json.dump(out, fh, indent=1, default=str)
print(json.dumps(out, indent=1, default=str))
