#!/usr/bin/env python3
"""p2-w03 (subteam antiblocking_cuts): anti-blocking cone cuts for Species-2 Vrana corner.

Deliverable research script.  Recomputes:
  * all 14 gate-graph values for five candidate cut families,
  * the local v5 gate check for each candidate (same formulas as checks/verify_candidate.py),
  * the exact lambda window of the theta-geometric uniform cut family,
  * explicit tensor-closure counterexamples for BASE-STAB and THETA-GEOM-CAP,
  * exact C5^2 vertex closure test for CLIQUE-OH-CUTS,
  * the co-homomorphism poset on {K2,P6,C5,C7,Cbar7,C9,Pet} and the smallest
    contravariance counterexample K2 <= Cbar7 for both gate-passing candidates.

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

STRICT_MARGIN = 1e-9
THETA_LOWER_LEAN = 3.258840066218353
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
SQRT5 = math.sqrt(5.0)
ALPHA_LB = {"P3": 2.0, "C4": 2.0, "P6": 3.0, "C9": 4.0, "Pet": 4.0,
            "C5_sq": 5.0, "C7_sq": 10.0, "C7_x_Cbar7": 7.0}


# ----------------------------- graphs --------------------------------------
def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True
        A[i, (i - 1) % n] = True
    return A


def path(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def complement(A):
    n = A.shape[0]
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def empty_graph(m):
    return np.zeros((m, m), dtype=bool)


def clique_graph(m):
    A = np.ones((m, m), dtype=bool)
    np.fill_diagonal(A, False)
    return A


def petersen():
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A


def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    Aa = A | np.eye(n, dtype=bool)
    Bb = B | np.eye(m, dtype=bool)
    M = np.kron(Aa, Bb)
    np.fill_diagonal(M, False)
    return M


def edge_list(A):
    n = A.shape[0]
    return [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]


def all_gate_graphs():
    C5 = cycle(5)
    C7 = cycle(7)
    C7b = complement(C7)
    return {
        "Kbar_2": empty_graph(2), "Kbar_3": empty_graph(3), "Kbar_4": empty_graph(4),
        "P3": path(3), "C4": cycle(4), "P6": path(6), "C9": cycle(9), "Pet": petersen(),
        "C5": C5, "C7": C7, "Cbar7": C7b,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, C7b),
    }


def alpha_milp(A):
    n = A.shape[0]
    edges = edge_list(A)
    if not edges:
        return int(n)
    M = lil_matrix((len(edges), n))
    for k, (i, j) in enumerate(edges):
        M[k, i] = 1.0
        M[k, j] = 1.0
    res = milp(-np.ones(n), integrality=np.ones(n), bounds=Bounds(0.0, 1.0),
               constraints=LinearConstraint(M.tocsr(), -np.inf, 1.0))
    if res.status != 0:
        raise RuntimeError(f"alpha MILP failed: {res.status} {res.message}")
    return int(round(float(-res.fun)))


def frac_clique_cover_lp(A):
    n = A.shape[0]
    cliques = []
    for r in range(1, n + 1):
        for S in itertools.combinations(range(n), r):
            if all(A[S[a], S[b]] for a in range(len(S)) for b in range(a + 1, len(S))):
                cliques.append(S)
    cover = np.zeros((n, len(cliques)))
    for k, K in enumerate(cliques):
        for v in K:
            cover[v, k] = 1.0
    res = linprog(np.ones(len(cliques)), A_ub=-cover, b_ub=-np.ones(n), bounds=(0, None), method="highs")
    if not res.success:
        raise RuntimeError(f"fractional clique cover LP failed: {res.message}")
    return float(res.fun)


def theta7_exact():
    return 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def theta_c9_exact():
    return 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))


def exact_theta(name):
    th7 = theta7_exact()
    table = {
        "K2": 1.0, "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0, "C9": theta_c9_exact(), "Pet": 4.0,
        "C5": SQRT5, "C7": th7, "Cbar7": 7.0 / th7,
        "C5_sq": 5.0, "C7_sq": th7 * th7, "C7_x_Cbar7": 7.0,
    }
    return table[name]


# ----------------------------- candidate values ----------------------------
def candidate_values(lam_geo=0.0395267644, lam_coh=0.02):
    graphs = all_gate_graphs()
    alpha = {k: alpha_milp(A) for k, A in graphs.items()}
    out = {cid: {} for cid in ("P2-W03-BASE-STAB", "P2-W03-THETA-CORNER",
                               "P2-W03-FRAC-CLIQUE", "P2-W03-THETA-GEOM-CAP",
                               "P2-W03-CLIQUE-OH-CUTS")}
    for k, A in graphs.items():
        n = A.shape[0]
        al = float(alpha[k])
        th = exact_theta(k)
        out["P2-W03-BASE-STAB"][k] = al
        out["P2-W03-THETA-CORNER"][k] = th
        if k in ("P3", "P6"):
            fc = frac_clique_cover_lp(A)
        else:
            fc = n / alpha_milp(complement(A))
        out["P2-W03-FRAC-CLIQUE"][k] = fc
        for cid, lam in (("P2-W03-THETA-GEOM-CAP", lam_geo), ("P2-W03-CLIQUE-OH-CUTS", lam_coh)):
            out[cid][k] = max(al, th ** (1.0 - 2.0 * lam) * (n ** lam))
    return out, alpha


def gate_v5_check(v):
    """Mirror the Species-2 checks of checks/verify_candidate.py (v5)."""
    failed = []
    for key, lb in ALPHA_LB.items():
        if not (v[key] >= lb - 1e-12):
            failed.append(f"gate0.known_lower_bound.{key}")
    if not (v["C7"] >= THETA_LOWER_LEAN - 1e-12):
        failed.append("gate0.known_lower_bound.C7")
    for m in (2, 3, 4):
        if not (v[f"Kbar_{m}"] >= m - 1e-12):
            failed.append(f"gate1.validity.Kbar_{m}")
    for lhs, a, b in (("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"),
                      ("C7_x_Cbar7", "C7", "Cbar7")):
        if not (v[lhs] <= v[a] * v[b] + 1e-12):
            failed.append(f"gate1.submultiplicative.{lhs}")
    if not (v["C5"] >= SQRT5 - 1e-12):
        failed.append("gate2.C5")
    if not (v["C7"] < VARTHETA_C7 - STRICT_MARGIN):
        failed.append("gate3.C7_below_vartheta")
    if not (v["Cbar7"] > VARTHETA_C7_COMP + STRICT_MARGIN):
        failed.append("gate3.Cbar7_above_vartheta")
    if not (v["C7"] * v["Cbar7"] >= 7.0 - 1e-9):
        failed.append("complement_duality.C7_Cbar7")
    return {"passed": len(failed) == 0, "failed_checks": failed}


# ----------------------------- closure witnesses ---------------------------
def independent_property_witness():
    """BASE-STAB: b=c=1/2*1 on C5; tensor product weight on an independent 5-set of C5^2 is 5/4."""
    C5 = cycle(5)
    C5sq = strong_product(C5, C5)
    I = [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]
    assert all(not C5sq[5 * a + b, 5 * c + d] for (a, b), (c, d) in itertools.combinations(I, 2))
    assert len(I) == 5
    weight = sum(0.5 * 0.5 for _ in I)
    return {"graph": "C5 x C5", "b": "0.5*1_5", "c": "0.5*1_5",
            "independent_set": [5 * a + b for a, b in I],
            "weight_in_C5_sq": weight, "threshold": 1.0, "violates": bool(weight > 1.0)}


def geocap_witness():
    """THETA-GEOM-CAP: v=(3-sqrt5,3-sqrt5,sqrt5-2,sqrt5-2,sqrt5-2) in C(C5);
    product v tensor v has weight 10-4*sqrt5 = 1.055728... > 1 on I5 in C5^2."""
    C5 = cycle(5)
    C5sq = strong_product(C5, C5)
    a = 3.0 - SQRT5
    b = SQRT5 - 2.0
    v = [a, a, b, b, b]
    # STAB(C5)^circ constraints: independent pairs (i,i+2 mod 5)
    stab_ok = all(v[i] + v[(i + 2) % 5] <= 1.0 + 1e-12 for i in range(5))
    cap_ok = sum(v) <= SQRT5 + 1e-12
    I = [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]
    weight = sum(v[i] * v[j] for (i, j) in I)
    exact_weight = 10.0 - 4.0 * SQRT5
    return {"graph": "C5 x C5", "v": v, "v_in_C_C5_stab": stab_ok,
            "v_in_C_C5_cap": cap_ok, "sum_v": sum(v),
            "independent_set": [5 * a_ + b_ for a_, b_ in I],
            "weight_in_C5_sq": weight, "exact_weight": exact_weight,
            "threshold": 1.0, "violates": bool(weight > 1.0 and stab_ok and cap_ok)}


def c5_cone_vertices_clique_oh(lam=0.02):
    """All vertices of CLIQUE-OH-CUTS cone C(C5) for lambda=0.02 via active-set enumeration."""
    A = cycle(5)
    r = 1.0 / max(2.0, exact_theta("C5") ** (1 - 2 * lam) * 5.0 ** lam)
    cons, rhs = [], []
    for i in range(5):  # STAB(C5)^circ independent pairs
        row = np.zeros(5); row[i] = 1; row[(i + 2) % 5] = 1
        cons.append(row); rhs.append(1.0)
    for i in range(5):  # maximal cliques (edges): sum <= 2r
        row = np.zeros(5); row[i] = 1; row[(i + 1) % 5] = 1
        cons.append(row); rhs.append(2.0 * r)
    row = np.ones(5); cons.append(row); rhs.append(5.0 * r)  # odd hole C5
    cons = np.array(cons); rhs = np.array(rhs); m = len(cons)
    verts = []
    for comb in itertools.combinations(range(m + 5), 5):
        M = np.zeros((5, 5)); bb = np.zeros(5)
        for rowi, c in enumerate(comb):
            if c < m:
                M[rowi] = cons[c]; bb[rowi] = rhs[c]
            else:
                M[rowi, c - m] = -1.0
        try:
            x = np.linalg.solve(M, bb)
        except np.linalg.LinAlgError:
            continue
        if np.any(x < -1e-9) or np.any(cons @ x > rhs + 1e-8):
            continue
        if not any(np.allclose(x, y, atol=1e-7) for y in verts):
            verts.append(x)
    verts = np.array(verts)
    # exact closure test on C5^2: max weight over all vertices x vertices and all independent 5-sets
    C5sq = strong_product(A, A)
    # enumerate independent sets of size 5 in C5^2 by backtracking
    isets = []
    def rec(cand, cur):
        if len(cur) == 5:
            isets.append(tuple(cur)); return
        if len(cur) + len(cand) < 5:
            return
        for idx, v in enumerate(cand):
            rec([u for u in cand[idx + 1:] if not C5sq[v, u]], cur + [v])
    rec(list(range(25)), [])
    worst = 0.0; best = None
    for I in isets:
        for vi in range(len(verts)):
            for vj in range(len(verts)):
                s = 0.0
                for vtx in I:
                    i, j = vtx // 5, vtx % 5
                    s += verts[vi, i] * verts[vj, j]
                if s > worst:
                    worst = s; best = I
    return {"num_vertices": int(len(verts)), "num_independent_5sets": len(isets),
            "max_product_weight_C5_sq": float(worst),
            "tensor_closed_on_C5_sq_tolerance_1e-7": bool(worst <= 1.0 + 1e-7)}


# ----------------------------- contravariance ------------------------------
def hom_exists(A, B):
    """Existence of a graph homomorphism A -> B (backtracking)."""
    n, m = A.shape[0], B.shape[0]
    order = sorted(range(n), key=lambda i: -int(A[i].sum()))
    assign = [-1] * n
    def rec(k):
        if k == n:
            return True
        v = order[k]
        cand = list(range(m))
        for u in range(n):
            if A[v, u] and assign[u] >= 0:
                cand = [w for w in cand if B[w, assign[u]]]
                if not cand:
                    return False
        for w in cand:
            assign[v] = w
            if rec(k + 1):
                return True
            assign[v] = -1
        return False
    return rec(0)


def cohom_poset():
    G = {"K2": clique_graph(2), "P6": path(6), "C5": cycle(5), "C7": cycle(7),
         "Cbar7": complement(cycle(7)), "C9": cycle(9), "Pet": petersen()}
    comps = {k: complement(v) for k, v in G.items()}
    pairs = []
    for T in G:
        for H in G:
            if T == H:
                continue
            # T <= H  iff  hom(bar T -> bar H)   (Vrana P4 direction)
            if hom_exists(comps[T], comps[H]):
                pairs.append([T, H])
    return pairs


def contravariance_witness():
    """Both gate-passing candidates fail Vrana C3 on the co-hom relation K2 <= Cbar7.

    The constant map psi: bar K2 (empty on 2) -> bar Cbar7 = C7 sends both vertices
    to 0.  Take a=e0 in C(Cbar7) (feasible for both families).  Contravariance would
    require b=(a_{psi(0)},a_{psi(1)})=(1,1) in C(K2), but both uniform caps exclude it.
    """
    out = {}
    for cid, lam in (("P2-W03-THETA-GEOM-CAP", 0.0395267644), ("P2-W03-CLIQUE-OH-CUTS", 0.02)):
        nK2 = 2
        phi_k2 = max(1.0, exact_theta("K2") ** (1 - 2 * lam) * nK2 ** lam)
        cap_k2 = nK2 / phi_k2
        out[cid] = {"cohom_relation": "K2 <= Cbar7 via hom(bar K2 -> bar Cbar7) = constant map",
                    "a": "e_0 in C(Cbar7)", "pullback": [1.0, 1.0],
                    "C_K2_uniform_cap_sum": cap_k2,
                    "pullback_sum": 2.0,
                    "violates": bool(2.0 > cap_k2 + 1e-12)}
    return out


def lambda_window():
    """Exact lambda interval where the theta-geometric uniform-cap family passes gate v5."""
    th7 = theta7_exact()
    c7 = lambda lam: th7 ** (1 - 2 * lam) * 7.0 ** lam
    # gate0 known lower: phi(C7) >= THETA_LOWER_LEAN; phi decreases with lambda.
    lo, hi = 1e-12, 0.2
    for _ in range(200):
        mid = (lo + hi) / 2
        if c7(mid) >= THETA_LOWER_LEAN:
            lo = mid
        else:
            hi = mid
    lam_max = lo
    lam_min = 1e-9 / (th7 * math.log(th7 * th7 / 7.0)) if False else 0.0
    # Strict margins require phi(C7) < VARTHETA_C7-1e-9 and phi(Cbar7)>VARTHETA_C7_COMP+1e-9.
    # Both reduce to lambda > ~1e-9 / |d phi/d lambda|.
    slope = th7 * math.log(7.0 / (th7 * th7))  # negative
    lam_strict_min = 1e-9 / abs(slope)
    return {"phi7_at_lambda0": th7, "lambda_max_from_gate0_C7_lower": lam_max,
            "lambda_min_for_strict_1e-9_margin": lam_strict_min,
            "phi7_at_lambda_max": c7(lam_max),
            "phi7_at_lambda_0.02": c7(0.02),
            "phi7_at_lambda_0.0395267644": c7(0.0395267644),
            "c7_at_lambda_0.02": 1.0 / c7(0.02),
            "cbar7_at_lambda_0.02": c7(0.02) / 7.0,
            "c7_at_lambda_0.0395267644": 1.0 / c7(0.0395267644),
            "cbar7_at_lambda_0.0395267644": c7(0.0395267644) / 7.0}


def main():
    vals, alpha = candidate_values()
    cand_report = {}
    for cid, v in vals.items():
        cand_report[cid] = {"values": v, "local_gate_v5": gate_v5_check(v)}
    out = {
        "agent": "p2-w03", "pod": "pod2_vrana", "subteam": "antiblocking_cuts",
        "gate_version_checked_locally": "2026-12-20-v5",
        "alpha_values": alpha,
        "candidates": cand_report,
        "lambda_window": lambda_window(),
        "kills": {
            "BASE_STAB_tensor_closure": independent_property_witness(),
            "THETA_GEOM_CAP_tensor_closure": geocap_witness(),
            "CLIQUE_OH_CUTS_C5_sq_vertex_check": c5_cone_vertices_clique_oh(),
        },
        "contravariance_witness": contravariance_witness(),
        "cohom_poset_T_le_H_iff_hom_barT_to_barH": cohom_poset(),
        "obstruction_theorem": (
            "Any cone family with C(G) subset STAB(G)^circ and C(G) tensor C(H) subset C(G boxtimes H) "
            "has uniform radii satisfying c(G)^n <= 1/alpha(G^n) for all n, hence phi(G)=1/c(G) >= Theta(G). "
            "Therefore a genuine tensor-closed valid family with c(C7) > 1/vartheta(C7) would prove "
            "Theta(C7) < vartheta(C7). Both gate-passing candidates fail a global axiom."
        ),
    }
    print(json.dumps(out, indent=2, sort_keys=True))

if __name__ == "__main__":
    main()
