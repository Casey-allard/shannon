#!/usr/bin/env python3
"""Audit w4's degeneration matching enumeration / hitting set and the symmetric
(D7-circulant) escape supports.  Exact integer/modular arithmetic; the complex
least-squares subrank search is explicitly numerical."""
import sys
sys.dont_write_bytecode = True
import os, json, itertools
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
sys.path.insert(0, HERE)
import numpy as np
from scipy.optimize import milp, linprog, LinearConstraint, Bounds, least_squares
from lib_exact import cycle_adj, is_clique, rank_mod_p, rank_Q, flatten_matrix

A7 = cycle_adj(7)
def adj(u, v):
    return bool(u == v or A7[u, v])
def P3(t):
    return adj(t[0], t[1]) and adj(t[0], t[2])
sup = [t for t in itertools.product(range(7), repeat=3) if P3(t)]
offdiag = [t for t in sup if not (t[0] == t[1] == t[2])]
W4 = os.path.normpath(os.path.join(HERE, "..", "..", "c7-t-w4", "outputs"))
R = {}
with open(os.path.join(W4, "p3_degeneration_matchings.json")) as f:
    data = json.load(f)
Ds = [tuple(tuple(int(x) for x in t) for t in D) for D in data["D"]]
R["w4_matchings"] = {
    "count": len(Ds), "unique": len(set(Ds)),
    "structural_bad": sum(1 for D in Ds if len(set(D)) != 4 or
                          any(t not in sup for t in D) or
                          len({t[0] for t in D}) != 4 or
                          len({t[1] for t in D}) != 4 or
                          len({t[2] for t in D}) != 4),
    "hist_true_diagonals": dict(),
}
from collections import Counter
R["w4_matchings"]["hist_true_diagonals"] = dict(Counter(sum(1 for t in D if t[0] == t[1] == t[2]) for D in Ds))

# relayed weight certificate
al = {i: v for i, v in enumerate([0, -2, -4, -6, 2, 10, 10])}
be = {6: 0, 0: 1, 1: 2, 2: 3, 3: 4, 4: 4, 5: 5}
exps = {t: al[t[0]] + be[t[1]] + be[t[2]] for t in sup}
mins = [t for t, e in exps.items() if e == min(exps.values())]
Dstar = tuple(sorted(((0, 6, 6), (1, 0, 0), (2, 1, 1), (3, 2, 2))))
R["w4_weight_certificate"] = {
    "exponent_min": min(exps.values()), "all_nonnegative": min(exps.values()) >= 0,
    "number_of_zero_exponents": sum(1 for e in exps.values() if e == 0),
    "minimizers": [list(t) for t in sorted(mins)],
    "matches_relayed_D": set(mins) == set(Dstar),
    "D_in_w4_list": Dstar in set(Ds),
    "lead_certificate_D_in_w4_list": tuple(sorted(((2, 2, 1), (3, 4, 2), (6, 6, 0), (4, 5, 5)))) in set(Ds),
}

# hyperedges and minimum hitting set
edges = [frozenset(t for t in D if not (t[0] == t[1] == t[2])) for D in Ds]
edges = [e for e in edges if e]
uniq = sorted(set(edges), key=lambda e: (len(e), sorted(e)))
idx = {t: i for i, t in enumerate(offdiag)}
m = len(offdiag)
M = np.zeros((len(uniq), m))
for r, e in enumerate(uniq):
    for t in e:
        M[r, idx[t]] = 1
res = milp(np.ones(m), constraints=LinearConstraint(M, 1, np.inf), integrality=np.ones(m),
           bounds=Bounds(0, 1), options={"presolve": True})
Z = set(offdiag[i] for i in range(m) if res.x[i] > 0.5)
lp = linprog(np.ones(m), A_ub=-M, b_ub=-np.ones(len(uniq)), bounds=[(0, 1)] * m, method="highs")
O20 = [t for t in offdiag if t not in Z]
R["hitting_set"] = {
    "num_distinct_hyperedges": len(uniq),
    "hyperedge_size_hist": dict(Counter(len(e) for e in uniq)),
    "milp_status": int(res.status), "milp_min_hitting_set_size": int(round(res.fun)),
    "lp_relaxation": float(lp.fun),
    "Z_valid_hits_all_edges": bool(all(e & Z for e in uniq)),
    "complement_O20_contains_no_edge": bool(not any(e <= set(O20) for e in uniq)),
    "Z": [list(t) for t in sorted(Z)],
    "O20": [list(t) for t in O20],
    "w4_p3_hitting_set_json": {},
}
with open(os.path.join(W4, "p3_hitting_set.json")) as f:
    wh = json.load(f)
R["hitting_set"]["w4_p3_hitting_set_json"] = {
    "Z_len": len(wh.get("Z", [])), "O_len": len(wh.get("O", [])),
    "forced_size": wh.get("forced_size"),
    "matches_independent_min_Z": False if len(wh.get("Z", [])) != len(Z) else
                                  set(map(tuple, wh["Z"])) == Z,
    "note": "w4 file is stale/buggy (Z = all 56 offdiagonal entries, O=[]); the relayed 36 is correct",
}

# D7-circulant escape supports
rels = [(a, b) for a in (-1, 0, 1) for b in (-1, 0, 1) if (a, b) != (0, 0)]
def orbit(relv):
    a, b = relv
    return frozenset((x, (x + a) % 7, (x + b) % 7) for x in range(7))
orb = {r: orbit(r) for r in rels}
escape = []
for bits in itertools.product((0, 1), repeat=8):
    O = set()
    for bit, r in zip(bits, rels):
        if bit:
            O |= orb[r]
    if not any(e <= O for e in uniq):
        escape.append((bits, O))
R["circulant_escape"] = {
    "count": len(escape), "of": 2 ** 8,
    "rel_sets": [[list(r) for b, r in zip(bits, rels) if b] for bits, O in escape],
    "sizes": dict(Counter(len(O) for bits, O in escape)),
}

# rank / subrank diagnostics on the symmetric escape tensors
def rel_tensor(relset):
    T = np.zeros((7, 7, 7), dtype=np.int64)
    for x in range(7):
        T[(x, x, x)] = 1
    for a, b in relset:
        for x in range(7):
            T[(x, (x + a) % 7, (x + b) % 7)] = 1
    return T

def ranks_mod(T, primes=(2, 3, 5, 7, 11, 13, 1000003)):
    out = {}
    for m_ in range(3):
        M_ = np.moveaxis(T, m_, 0).reshape(7, -1)
        out[str(m_)] = {"Q": rank_Q(M_), "mod": {str(p): rank_mod_p(M_, p) for p in primes}}
    return out

def hill_sub4(T, p, trials=5, iters=2000, seed=0):
    rng = np.random.default_rng(seed); m_, n = 4, 7
    target = np.zeros((4, 4, 4), dtype=np.int64)
    for k in range(4):
        target[(k, k, k)] = 1
    def dims(A, B):
        Vv = np.einsum('xyz,ix,jy->zij', T, A, B) % p
        vecs = [Vv[z].ravel() for z in range(n)]
        r0 = rank_mod_p(np.array(vecs) % p, p)
        dvecs = []
        for k in range(m_):
            d = np.zeros((m_, m_), dtype=np.int64); d[k, k] = 1; dvecs.append(d.ravel())
        r1 = rank_mod_p(np.array(vecs + dvecs) % p, p)
        return r1 - r0, Vv
    for tr in range(trials):
        A = rng.integers(0, p, size=(m_, n)).astype(np.int64)
        B = rng.integers(0, p, size=(m_, n)).astype(np.int64)
        obj, Vv = dims(A, B)
        for it in range(iters):
            if obj == 0:
                C = np.zeros((m_, n), dtype=np.int64)
                cols = np.array([Vv[z].ravel() for z in range(n)], dtype=np.int64).T % p
                ok = True
                for k in range(m_):
                    d = np.zeros(m_ * m_, dtype=np.int64); d[k * m_ + k] = 1
                    aug = np.concatenate([cols % p, d.reshape(-1, 1) % p], axis=1) % p
                    rr = 0; piv = []; nrows, ncols = aug.shape
                    for cc in range(n):
                        pr = next((ii for ii in range(rr, nrows) if aug[ii, cc] % p), None)
                        if pr is None:
                            continue
                        aug[[rr, pr]] = aug[[pr, rr]]
                        inv = pow(int(aug[rr, cc]), p - 2, p)
                        aug[rr] = (aug[rr] * inv) % p
                        for ii in range(nrows):
                            if ii != rr and aug[ii, cc] % p:
                                aug[ii] = (aug[ii] - aug[ii, cc] * aug[rr]) % p
                        piv.append(cc); rr += 1
                    if any(aug[ii, n] % p for ii in range(rr, nrows)):
                        ok = False; break
                    sol = np.zeros(n, dtype=np.int64)
                    for ii, cc in enumerate(piv):
                        sol[cc] = int(aug[ii, n]) % p
                    C[k] = sol
                if ok:
                    Vc = np.einsum('xyz,ix,jy,kz->ijk', T, A, B, C) % p
                    if np.array_equal(Vc, target % p):
                        return A, B, C
            which = int(rng.integers(0, 2)); ii = int(rng.integers(0, m_)); c = int(rng.integers(0, n))
            old = (A if which == 0 else B)[ii, c]; new = int(rng.integers(0, p))
            if new == old:
                continue
            (A if which == 0 else B)[ii, c] = new
            o2, V2 = dims(A, B)
            if o2 <= obj:
                obj, Vv = o2, V2
            else:
                (A if which == 0 else B)[ii, c] = old
    return None

esc_records = []
for bits, O in escape:
    relset = [r for b, r in zip(bits, rels) if b]
    T = rel_tensor(relset)
    # verify P3-fitting
    fit_ok = bool(all(T[(x, x, x)] != 0 for x in range(7)) and
                  all(T[t] == 0 for t in itertools.product(range(7), repeat=3) if not P3(t)))
    rec = {"rels": [list(r) for r in relset], "offdiag_nonzero": len(O),
           "P3_fitting": fit_ok, "ranks": ranks_mod(T)}
    if len(O) in (7, 14):
        for p in (2, 3):
            ans = hill_sub4(T, p, trials=3, iters=800, seed=1)
            rec[f"subrank4_cert_F{p}"] = "found" if ans is not None else "not_found"
    esc_records.append(rec)
R["circulant_escape_tensors"] = esc_records

with open(os.path.join(OUT, "audit_w4_escapes.json"), "w") as f:
    json.dump(R, f, indent=1)
print("== audit w4 / escapes ==")
print("w4 matchings:", R["w4_matchings"])
print("weight cert:", R["w4_weight_certificate"])
print("hitting set:", {k: v for k, v in R["hitting_set"].items() if k not in ("Z", "O20")})
print("circulant escapes:", R["circulant_escape"]["count"], R["circulant_escape"]["sizes"])
print("escape rel sets:", R["circulant_escape"]["rel_sets"])
for rec in esc_records:
    print(rec["rels"], "ranks Q", [rec["ranks"][str(m)]["Q"] for m in range(3)],
          "sub4", {k: v for k, v in rec.items() if k.startswith("subrank4")})
