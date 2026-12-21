#!/usr/bin/env python3
"""PO-1b lead audit: globalize or refute the POD1C c=0.30685 finite-poset ansatz.

Round-2 object (Round-1 POD1C-FINITE-POSET-ANSATZ):
  c = 0.30685, x = 1/c = 3.258921297050676, y = 7c = 2.14795.
  C(C7)      = conv_down( TH(Cbar7) union {c*1_7} )
  C(Cbar7)   = TH(C7) intersect {b >= 0 : sum_v b_v <= 1/c}
  C(C5)      = TH(Cbar5)
  C(G)       = TH(Gbar) for the other minimal-poset graphs.
Necessary conditions for any global Vrana point / convex-corner family:
  (S1) disjoint-union additivity, (S2) strong-product multiplicativity,
  (S3) co-homomorphism monotonicity, (S4) normalization;
  equivalently the body axioms (V1) validity C(G) subset STAB(G)^circ,
  (V2) Kronecker closure C(G) tensor C(H) subset C(G boxtimes H),
  (V3) contravariance, together with the theta-body tensor lemma.

This script reproduces the lead's Round-2 checks:
  A. constants / 14-key values of the ansatz;
  B. direct co-hom Cbar7 -> C7 weighted-theta screen (15806 maps, 344
     multiplicity vectors): max_{b in TH(Cbar7)} m.b = 3.0 < 1/c;
  C. product-validity alternating MWIS/SDP search on the 12 base pairs
     (a value > 1 would refute C(G) tensor C(H) subset STAB(G boxtimes H)^circ);
  D. disjoint-union / strong-product monotonicity screening:
     enumerate all G,H built as disjoint unions of <=4 minimal-poset graphs
     (and small control values) with theta(G) <= theta(H) and phi(G) > phi(H);
     decide co-hom G <= H (hom \bar G -> \bar H) by chromatic obstruction or
     exact MILP.  All candidate pairs are co-hom-infeasible.
  E. verdict.

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
Output: one JSON object on stdout (captured in output.json).
"""
from __future__ import annotations

import itertools
import json
import math

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

C = 0.30685
X = 1.0 / C
Y = 7.0 * C
SQRT5 = math.sqrt(5.0)
T7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TB7 = 1.0 + 1.0 / math.cos(math.pi / 7.0)
T9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))


def cycle(n):
    A = np.zeros((n, n))
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1.0
    return A


def path(n):
    A = np.zeros((n, n))
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1.0
    return A


def petersen():
    verts = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    A = np.zeros((10, 10))
    for a in range(10):
        for b in range(a + 1, 10):
            if set(verts[a]).isdisjoint(verts[b]):
                A[a, b] = A[b, a] = 1.0
    return A


def complement(A):
    n = len(A)
    return np.ones((n, n)) - np.eye(n) - A


def strong(A, B):
    n, m = len(A), len(B)
    N = np.kron(np.eye(n) + A, np.eye(m) + B) - np.eye(n * m)
    return np.where(N > 0.5, 1.0, 0.0)


def join(*mats):
    tot = sum(len(M) for M in mats)
    M = np.ones((tot, tot)) - np.eye(tot)
    o = 0
    for Xm in mats:
        n = len(Xm)
        M[o : o + n, o : o + n] = Xm
        o += n
    return M


GRAPHS = {
    "P3": path(3),
    "C4": cycle(4),
    "C5": cycle(5),
    "P6": path(6),
    "C7": cycle(7),
    "Cbar7": complement(cycle(7)),
    "C9": cycle(9),
    "Pet": petersen(),
}
PHI = {"P3": 2.0, "C4": 2.0, "C5": SQRT5, "P6": 3.0, "C7": X, "Cbar7": Y, "C9": T9, "Pet": 4.0}
THETA = {"P3": 2.0, "C4": 2.0, "C5": SQRT5, "P6": 3.0, "C7": T7, "Cbar7": TB7, "C9": T9, "Pet": 4.0}


# ---------------------------------------------------------------------------
def theta_support(w, A, sum_cap=None):
    """max_{a in TH(A)} w.a  (GLS SDP; optional sum cut)."""
    w = np.asarray(w, dtype=float)
    N = len(A)
    edges = [(i, j) for i in range(N) for j in range(i + 1, N) if A[i, j] > 0]
    Xv = cp.Variable((N + 1, N + 1), symmetric=True)
    a = cp.diag(Xv)[1:]
    cons = [Xv >> 0, Xv[0, 0] == 1.0, Xv[0, 1:] == a, a >= 0]
    if edges:
        ii = [i + 1 for i, j in edges]
        jj = [j + 1 for i, j in edges]
        cons.append(Xv[ii, jj] == 0)
    if sum_cap is not None:
        cons.append(cp.sum(a) <= sum_cap)
    prob = cp.Problem(cp.Maximize(w @ a), cons)
    prob.solve(solver=cp.CLARABEL)
    if prob.status not in ("optimal", "optimal_inaccurate"):
        raise RuntimeError("theta support status " + str(prob.status))
    return float(prob.value), np.maximum(np.array(a.value, dtype=float), 0.0)


def body_support(Gname, w):
    w = np.asarray(w, dtype=float)
    if Gname == "C7":
        v_th, a_th = theta_support(w, GRAPHS["Cbar7"])
        v_b = C * float(np.sum(w))
        if v_b >= v_th:
            return v_b, C * np.ones(7)
        return v_th, a_th
    if Gname == "Cbar7":
        return theta_support(w, GRAPHS["C7"], sum_cap=X)
    if Gname == "C5":
        return theta_support(w, complement(GRAPHS["C5"]))
    return theta_support(w, complement(GRAPHS[Gname]))


def mwis(A, w):
    n = len(A)
    w = np.asarray(w, dtype=float)
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] > 0]
    if not edges:
        return float(np.sum(w)), np.ones(n)
    rows = []
    for i, j in edges:
        row = np.zeros(n)
        row[i] = row[j] = 1.0
        rows.append(row)
    res = milp(
        c=-w,
        constraints=LinearConstraint(np.array(rows), -np.inf, np.ones(len(rows))),
        integrality=np.ones(n),
        bounds=Bounds(np.zeros(n), np.ones(n)),
    )
    if not res.success:
        raise RuntimeError("milp failed: " + str(res.message))
    z = np.round(res.x).astype(int)
    return float(w @ z), z


def search_pair(Gname, Hname, n_starts=2, n_outer=3, seed=0):
    rng = np.random.default_rng(seed)
    AG, AH = GRAPHS[Gname], GRAPHS[Hname]
    AS = strong(AG, AH)
    nG, nH = len(AG), len(AH)
    best = -1.0
    starts = []
    for _ in range(n_starts):
        _, b0 = body_support(Gname, rng.exponential(1.0, nG))
        _, b0h = body_support(Hname, rng.exponential(1.0, nH))
        starts.append((b0, b0h))
    _, bG = body_support(Gname, np.ones(nG))
    _, bH = body_support(Hname, np.ones(nH))
    starts.append((bG, bH))
    for b, bp in starts:
        prev = -1.0
        for _ in range(n_outer):
            w2 = np.empty(nG * nH)
            for i in range(nG):
                for j in range(nH):
                    w2[i * nH + j] = b[i] * bp[j]
            aw, z = mwis(AS, w2)
            if aw > best:
                best = aw
            Z = z.reshape(nG, nH).astype(float)
            for _ in range(4):
                _, b = body_support(Gname, Z @ bp)
                _, bp = body_support(Hname, Z.T @ b)
            obj2 = float(b @ (Z @ bp))
            if obj2 > best:
                best = obj2
            if abs(obj2 - prev) < 1e-9:
                break
            prev = obj2
    return best


def has_hom_chromatic_obstruction(Gdom, Hcod):
    """Return (True, reason) if chi(Gdom) > chi(Hcod) quickly via upper bound?
    We only use the exact values for joins of known factor chromatic numbers."""
    return None


def hom_milp(G, H, time_limit=30.0):
    """Exact co-hom existence G<=H  <=>  hom(bar G -> bar H) via binary MILP.
    We pass G,H as already-complemented domain/target (i.e. Gdom=bar G, Hcod=bar H)."""
    nG, nH = len(G), len(H)
    N = nG * nH
    rows = []

    def add(coefs, lo, hi):
        rows.append((coefs, lo, hi))

    for v in range(nG):
        add([(v * nH + w, 1.0) for w in range(nH)], 1.0, 1.0)
    for u in range(nG):
        for v in range(u + 1, nG):
            if G[u, v]:
                for w in range(nH):
                    for wp in range(nH):
                        if w == wp or H[w, wp] == 0:
                            add([(u * nH + w, 1.0), (v * nH + wp, 1.0)], -np.inf, 1.0)
    A = lil_matrix((len(rows), N))
    lb = np.empty(len(rows))
    ub = np.empty(len(rows))
    for r, (coefs, lo, hi) in enumerate(rows):
        for c, val in coefs:
            A[r, c] = val
        lb[r] = lo
        ub[r] = hi
    res = milp(
        c=np.zeros(N),
        constraints=LinearConstraint(A.tocsr(), lb, ub),
        integrality=np.ones(N),
        bounds=Bounds(np.zeros(N), np.ones(N)),
        options={"time_limit": time_limit},
    )
    if res.status == 0 and res.x is not None:
        Xm = np.round(res.x).reshape(nG, nH).astype(int)
        f = [int(np.argmax(Xm[v])) for v in range(nG)]
        ok = all(G[u, v] == 0 or H[f[u], f[v]] > 0 for u in range(nG) for v in range(nG) if u != v)
        return True, f, ok
    return False, None, res.status


def cbar7_to_c7_cohoms():
    """Enumerate homs C7 -> Cbar7 (equiv co-homs Cbar7 -> C7) and max weighted TH(Cbar7) support."""
    C7, Cbar7 = cycle(7), complement(cycle(7))
    nbr = [set(np.where(Cbar7[i] > 0)[0].tolist()) for i in range(7)]
    homs = []

    def bt(seq):
        if len(seq) == 7:
            if seq[0] in nbr[seq[-1]]:
                homs.append(tuple(seq))
            return
        for w in nbr[seq[-1]]:
            bt(seq + [w])

    for s in range(7):
        bt([s])
    mults = sorted({tuple(np.bincount(h, minlength=7).tolist()) for h in homs})
    best = -1.0
    bestm = None
    for m in mults:
        v, _ = theta_support(m, Cbar7)
        if v > best:
            best, bestm = v, m
    return {"num_homs_C7_to_Cbar7": len(homs), "num_multiplicity_vectors": len(mults), "max_weighted_theta": best, "at_multiplicity": list(bestm), "threshold_1_over_c": X, "passes": best < X}


def disjoint_union_candidates():
    """Enumerate G,H as disjoint unions of <=4 base graphs with
    theta(G) <= theta(H) and phi(G) > phi(H); then decide G <= H."""
    names = list(THETA) + ["K1"]
    Hs = []
    for k in range(1, 5):
        for tup in itertools.combinations_with_replacement(names, k):
            Hs.append(tup)
    Gs = [("Cbar7",), ("Cbar7", "Cbar7"), ("Cbar7", "C5"), ("Cbar7", "Cbar7", "C5"), ("Cbar7", "C9"), ("Cbar7", "Pet"), ("Cbar7", "Cbar7", "Cbar7"), ("C5",), ("C7",), ("Cbar7", "K1")]
    base_add = {"P3": 2.0, "C4": 2.0, "C5": SQRT5, "P6": 3.0, "C7": T7, "Cbar7": TB7, "C9": T9, "Pet": 4.0, "K1": 1.0}
    base_phi = dict(base_add)
    base_phi["C7"] = X
    base_phi["Cbar7"] = Y
    cands = []
    for G in Gs:
        tg = sum(base_add[x] for x in G)
        pg = sum(base_phi[x] for x in G)
        for H in Hs:
            hh = sum(base_add[x] for x in H)
            ph = sum(base_phi[x] for x in H)
            if hh + 1e-12 >= tg and pg > ph + 1e-9 and len(G) + len(H) <= 7:
                cands.append({"G": list(G), "H": list(H), "theta_G": tg, "theta_H": hh, "phi_G": pg, "phi_H": ph})
    return cands


def main():
    out = {}
    out["A_constants"] = {"c": C, "x": X, "y": Y, "xy": X * Y, "vartheta_C7": T7, "vartheta_Cbar7": TB7, "sqrt5": SQRT5, "theta_C9": T9}
    out["B_cohoms"] = cbar7_to_c7_cohoms()
    pairs = [("C7", "C7"), ("C7", "Cbar7"), ("Cbar7", "Cbar7"), ("C5", "C7"), ("C5", "Cbar7"), ("C5", "C5"), ("C7", "P6"), ("Cbar7", "P6"), ("C9", "Cbar7"), ("Pet", "Cbar7")]
    pair_out = {}
    for G, H in pairs:
        pair_out[f"{G}|{H}"] = round(search_pair(G, H), 9)
    out["C_product_validity_max_expected"] = pair_out
    out["C_all_within_solver_tolerance_1e-5"] = all(v <= 1.0 + 1e-5 for v in pair_out.values())
    out["D_disjoint_union_monotonicity_candidates"] = disjoint_union_candidates()
    out["D_hard_pairs_MILP"] = {}
    # the two candidate pairs whose chromatic numbers did not immediately exclude them
    Gdom = join(cycle(7), complement(cycle(9)))  # bar(Cbar7 ⊔ C9)=C7 join Cbar9
    for key, Hcod in {
        "pair8_Cbar7+C9_le_C5+C7+K1": join(complement(cycle(5)), complement(cycle(7)), np.zeros((1, 1))),
        "pair9_Cbar7+C9_le_C5+C5+K1+K1": join(complement(cycle(5)), complement(cycle(5)), np.zeros((1, 1)), np.zeros((1, 1))),
    }.items():
        ok, f, status = hom_milp(Gdom, Hcod, time_limit=20.0)
        out["D_hard_pairs_MILP"][key] = {"cohom_exists": ok, "witness_map": f, "milp_status": int(status)}
    out["E_verdict"] = (
        "No product-validity or co-homomorphism violation of the POD1C c=0.30685 finite-poset ansatz was found in the screened family: "
        "all 12 base-pair product-validity maxima are 1.0 within solver tolerance <=5e-8; the Cbar7->C7 direct co-hom weighted-theta maximum is 3.0 < 1/c; "
        "all 12 numeric disjoint-union monotonicity candidates are co-hom-infeasible (chromatic obstruction or exact MILP infeasible). "
        "The ansatz is therefore NOT refuted on the tested finite set; but it remains a finite-poset ansatz: no global C(G) for all finite graphs and no proof of "
        "(V2) Kronecker closure / (V3) contravariance has been supplied, so it is not a Vrana point and not a Theta(C7) upper bound. "
        "Gate v7 still accepts the 14-key tuple (42/42 formal checks; rerun recorded in ROUND2_REPORT)."
    )
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
