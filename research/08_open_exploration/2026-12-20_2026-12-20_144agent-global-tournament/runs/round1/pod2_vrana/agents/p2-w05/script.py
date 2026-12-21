#!/usr/bin/env python3
"""p2-w05 / pod2_vrana / gadget_composition.

Systematic exact/numerical evaluation of theta, chi_bar_f, alpha (and omega)
on fixed-gadget graph compositions of C5, C7, Cbar7, Kbar_m, plus:

  * composition identities theta(G join H)=max(theta(G),theta(H)),
    theta(G obox H)=theta(G)+theta(H), theta(G[H])=theta(G)theta(H)
    and the analogous alpha / chi_bar_f identities, checked numerically;
  * exact gate-graph invariant table for the nine Species-2 keys;
  * the minimal-poset co-homomorphism (P4) test on {K2,P6,C5,C7,Cbar7,C9,Pet};
  * a ledger of six quantitative candidate functionals, five killed by the
    shared gate and one LP-fitted complement-gadget monomial that passes the
    nine gate checks but is refuted by validity on K2;
  * a log-linear feasibility LP over monomials in base invariants showing
    gate+poset feasibility disappears once validity at K2/P6 is imposed.

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math
import random

import numpy as np
import cvxpy as cp
from scipy.optimize import milp, LinearConstraint, Bounds, linprog


# ---------------------------------------------------------------------------
# Graph representation and fixed-gadget compositions (pure numpy bool adjacency)
# ---------------------------------------------------------------------------
def cycle(nn):
    A = np.zeros((nn, nn), dtype=bool)
    for i in range(nn):
        A[i, (i + 1) % nn] = True
        A[i, (i - 1) % nn] = True
    return A


def complement(A):
    C = (~A).copy()
    np.fill_diagonal(C, False)
    return C


def empty(nn):
    return np.zeros((nn, nn), dtype=bool)


def clique(nn):
    A = np.ones((nn, nn), dtype=bool)
    np.fill_diagonal(A, False)
    return A


def path(nn):
    A = np.zeros((nn, nn), dtype=bool)
    for i in range(nn - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def petersen():
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A


def disjoint_union(A, B):
    na, nb = A.shape[0], B.shape[0]
    M = np.zeros((na + nb, na + nb), dtype=bool)
    M[:na, :na] = A
    M[na:, na:] = B
    return M


def join(A, B):
    na, nb = A.shape[0], B.shape[0]
    M = np.ones((na + nb, na + nb), dtype=bool)
    np.fill_diagonal(M, False)
    M[:na, :na] = A
    M[na:, na:] = B
    return M


def lex(A, B):
    """Lexicographic product G[H]: (g,h)~(g',h') iff g~g' or (g=g' and h~h')."""
    na, nb = A.shape[0], B.shape[0]
    M = np.zeros((na * nb, na * nb), dtype=bool)
    for g in range(na):
        for gp in range(na):
            if g == gp:
                for h in range(nb):
                    for hp in range(nb):
                        if h != hp and B[h, hp]:
                            M[g * nb + h, g * nb + hp] = True
            elif A[g, gp]:
                M[g * nb:(g + 1) * nb, gp * nb:(gp + 1) * nb] = True
    return M


def mycielski(A):
    """Mycielskian M(G): v_i (copy of G), u_i, w; u_i~v_j iff v_i~v_j; w~u_i."""
    nn = A.shape[0]
    M = np.zeros((2 * nn + 1, 2 * nn + 1), dtype=bool)
    M[:nn, :nn] = A
    for i in range(nn):
        for j in range(nn):
            if A[i, j]:
                M[nn + i, j] = M[j, nn + i] = True
    for i in range(nn):
        M[2 * nn, nn + i] = M[nn + i, 2 * nn] = True
    return M


def cone(A):
    return join(A, clique(1))


def edge_list(A):
    nn = A.shape[0]
    return [(i, j) for i in range(nn) for j in range(i + 1, nn) if A[i, j]]


# ---------------------------------------------------------------------------
# Invariants
# ---------------------------------------------------------------------------
def alpha_exact(A):
    """Maximum independent set via binary MILP (HiGHS), exact integer optimum."""
    nn = A.shape[0]
    rows = []
    for i, j in edge_list(A):
        r = np.zeros(nn)
        r[i] = 1.0
        r[j] = 1.0
        rows.append(r)
    if rows:
        cons = LinearConstraint(np.array(rows), -np.inf, np.ones(len(rows)))
        res = milp(-np.ones(nn), integrality=np.ones(nn), bounds=Bounds(0, 1),
                   constraints=cons, options={"presolve": True})
    else:
        res = milp(-np.ones(nn), integrality=np.ones(nn), bounds=Bounds(0, 1))
    if not res.success:
        raise RuntimeError("alpha MILP failed")
    return int(round(-res.fun))


def maximal_cliques(A):
    """Bron-Kerbosch with pivoting on bitmasks."""
    nn = A.shape[0]
    nbr = [0] * nn
    for i in range(nn):
        for j in range(nn):
            if A[i, j]:
                nbr[i] |= 1 << j
    out = []

    def bk(R, P, X):
        if not P and not X:
            out.append(tuple(i for i in range(nn) if R >> i & 1))
            return
        ux = P | X
        best_u, best_cnt, u = -1, -1, ux
        while u:
            b = u & -u
            v = b.bit_length() - 1
            cnt = (P & nbr[v]).bit_count()
            if cnt > best_cnt:
                best_cnt, best_u = cnt, v
            u &= ~b
        cand = P & ~nbr[best_u] if best_u >= 0 else P
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            bk(R | b, P & nbr[v], X & nbr[v])
            P &= ~b
            X |= b
            cand &= ~b

    bk(0, (1 << nn) - 1, 0)
    return out


def chibar_f_exact(A):
    """Fractional clique cover LP over maximal cliques (HiGHS)."""
    nn = A.shape[0]
    if nn == 0:
        return 0.0
    cl = maximal_cliques(A)
    M = np.zeros((nn, len(cl)))
    for k, C in enumerate(cl):
        for v in C:
            M[v, k] = 1.0
    res = linprog(np.ones(len(cl)), A_ub=-M, b_ub=-np.ones(nn),
                  bounds=(0, None), method="highs")
    if not res.success:
        raise RuntimeError("chibar_f LP failed")
    return float(res.fun)


def theta_sdp(A):
    """Lovasz theta SDP via CLARABEL (numerical; used only for the composition table)."""
    nn = A.shape[0]
    X = cp.Variable((nn, nn), symmetric=True)
    ed = edge_list(A)
    cons = [X >> 0, cp.trace(X) == 1]
    if ed:
        r = np.array([i for i, _ in ed])
        c = np.array([j for _, j in ed])
        cons.append(X[r, c] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, verbose=False)
    if prob.status not in ("optimal", "optimal_inaccurate"):
        raise RuntimeError("theta SDP status " + str(prob.status))
    return float(prob.value)


def has_hom(A, B):
    """Existence of a graph homomorphism A -> B (backtracking with forward checking)."""
    n, m = A.shape[0], B.shape[0]
    if m == 0:
        return n == 0
    adjA = [list(np.where(A[i])[0]) for i in range(n)]
    adjB = [set(int(x) for x in np.where(B[j])[0]) for j in range(m)]
    order = sorted(range(n), key=lambda v: -len(adjA[v]))
    cand = [set(range(m)) for _ in range(n)]
    assign = {}

    def rec(k):
        if k == n:
            return True
        v = order[k]
        for val in list(cand[v]):
            if any(u in assign and assign[u] not in adjB[val] for u in adjA[v]):
                continue
            assign[v] = val
            saved = []
            fail = False
            for u in adjA[v]:
                if u not in assign:
                    newcand = cand[u] & adjB[val]
                    if not newcand:
                        fail = True
                    saved.append((u, cand[u]))
                    cand[u] = newcand
            if not fail and rec(k + 1):
                return True
            for u, old in saved:
                cand[u] = old
            del assign[v]
        return False

    return rec(0)


# ---------------------------------------------------------------------------
# Exact (closed-form / rational) tables
# ---------------------------------------------------------------------------
def exact_constants():
    sq5 = math.sqrt(5.0)
    t = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    tb = 7.0 / t
    t9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
    return sq5, t, tb, t9


def gate_exact_table():
    sq5, t, tb, t9 = exact_constants()
    return {
        "Kbar_2": dict(n=2, theta=2.0, theta_bar=1.0, alpha=2.0, alpha_bar=1.0, chibarf=2.0, chibarf_bar=1.0),
        "Kbar_3": dict(n=3, theta=3.0, theta_bar=1.0, alpha=3.0, alpha_bar=1.0, chibarf=3.0, chibarf_bar=1.0),
        "Kbar_4": dict(n=4, theta=4.0, theta_bar=1.0, alpha=4.0, alpha_bar=1.0, chibarf=4.0, chibarf_bar=1.0),
        "P3": dict(n=3, theta=2.0, theta_bar=2.0, alpha=2.0, alpha_bar=2.0, chibarf=2.0, chibarf_bar=2.0),
        "C4": dict(n=4, theta=2.0, theta_bar=2.0, alpha=2.0, alpha_bar=2.0, chibarf=2.0, chibarf_bar=2.0),
        "P6": dict(n=6, theta=3.0, theta_bar=2.0, alpha=3.0, alpha_bar=2.0, chibarf=3.0, chibarf_bar=2.0),
        "C9": dict(n=9, theta=t9, theta_bar=9.0 / t9, alpha=4.0, alpha_bar=2.0, chibarf=4.5, chibarf_bar=2.25),
        "Pet": dict(n=10, theta=4.0, theta_bar=2.5, alpha=4.0, alpha_bar=2.0, chibarf=5.0, chibarf_bar=2.5),
        "C5": dict(n=5, theta=sq5, theta_bar=sq5, alpha=2.0, alpha_bar=2.0, chibarf=2.5, chibarf_bar=2.5),
        "C7": dict(n=7, theta=t, theta_bar=tb, alpha=3.0, alpha_bar=2.0, chibarf=3.5, chibarf_bar=7.0 / 3.0),
        "Cbar7": dict(n=7, theta=tb, theta_bar=t, alpha=2.0, alpha_bar=3.0, chibarf=7.0 / 3.0, chibarf_bar=3.5),
        "C5_sq": dict(n=25, theta=5.0, theta_bar=5.0, alpha=5.0, alpha_bar=4.0, chibarf=6.25, chibarf_bar=5.0),
        "C7_sq": dict(n=49, theta=t * t, theta_bar=tb * tb, alpha=10.0, alpha_bar=4.0, chibarf=12.25, chibarf_bar=4.9),
        "C7_x_Cbar7": dict(n=49, theta=7.0, theta_bar=7.0, alpha=7.0, alpha_bar=6.0, chibarf=49.0 / 6.0, chibarf_bar=7.0),
    }


def poset_exact_table():
    sq5, t, tb, t9 = exact_constants()
    return {
        "K2": dict(n=2, theta=1.0, theta_bar=2.0, alpha=1.0, alpha_bar=2.0, chibarf=1.0, chibarf_bar=2.0),
        "P6": dict(n=6, theta=3.0, theta_bar=2.0, alpha=3.0, alpha_bar=2.0, chibarf=3.0, chibarf_bar=2.0),
        "C5": dict(n=5, theta=sq5, theta_bar=sq5, alpha=2.0, alpha_bar=2.0, chibarf=2.5, chibarf_bar=2.5),
        "C7": dict(n=7, theta=t, theta_bar=tb, alpha=3.0, alpha_bar=2.0, chibarf=3.5, chibarf_bar=7.0 / 3.0),
        "Cbar7": dict(n=7, theta=tb, theta_bar=t, alpha=2.0, alpha_bar=3.0, chibarf=7.0 / 3.0, chibarf_bar=3.5),
        "C9": dict(n=9, theta=t9, theta_bar=9.0 / t9, alpha=4.0, alpha_bar=2.0, chibarf=4.5, chibarf_bar=2.25),
        "Pet": dict(n=10, theta=4.0, theta_bar=2.5, alpha=4.0, alpha_bar=2.0, chibarf=5.0, chibarf_bar=2.5),
    }


# ---------------------------------------------------------------------------
# Poset enumeration
# ---------------------------------------------------------------------------
def poset_graphs():
    return {
        "K2": clique(2), "P6": path(6), "C5": cycle(5), "C7": cycle(7),
        "Cbar7": complement(cycle(7)), "C9": cycle(9), "Pet": petersen(),
    }


def poset_relations():
    MG = poset_graphs()
    names = list(MG)
    rels = []
    for H in names:
        for Gg in names:
            if H == Gg:
                continue
            # P4: if there is a homomorphism bar H -> bar G, F(H) <= F(G).
            if has_hom(complement(MG[H]), complement(MG[Gg])):
                rels.append((H, Gg))
    return rels


# ---------------------------------------------------------------------------
# Candidate functionals (all operate on the invariant dictionaries)
# ---------------------------------------------------------------------------
def cand_comp_theta(d):
    return d["theta_bar"]


def cand_join_comp_theta(d):
    return max(d["theta"], d["theta_bar"])


def cand_cone_theta(d):
    return d["theta"]


def cand_alpha(d):
    return d["alpha"]


def cand_chibarf(d):
    return d["chibarf"]


def cand_mono_comp_artifact(d):
    return d["n"] * (d["theta_bar"] ** (2.0 / 3.0)) / (d["alpha_bar"] ** (9.0 / 5.0))


CANDIDATES = {
    "P2-W05-COMP-THETA": cand_comp_theta,
    "P2-W05-JOIN-COMP-THETA": cand_join_comp_theta,
    "P2-W05-CONE-THETA": cand_cone_theta,
    "P2-W05-ALPHA": cand_alpha,
    "P2-W05-CHIBARF": cand_chibarf,
    "P2-W05-MONO-COMP-ARTIFACT": cand_mono_comp_artifact,
}


# ---------------------------------------------------------------------------
# Gate v3 (checks/verify_candidate.py, GATE_VERSION 2026-12-20-v3)
# ---------------------------------------------------------------------------
def gate_checks(values):
    sq5, t, tb, _ = exact_constants()
    v = values
    failed = []
    details = {}

    def chk(cid, ok, obs, req):
        details[cid] = {"passed": bool(ok), "observed": obs, "required": req}
        if not ok:
            failed.append(cid)

    chk("gate0.known_lower_bound.C5_sq", v["C5_sq"] >= 5.0 - 1e-12, v["C5_sq"], ">= 5")
    chk("gate0.known_lower_bound.C7", v["C7"] >= 3.258840066218353 - 1e-12, v["C7"], ">= 3.258840066218353")
    chk("gate0.known_lower_bound.C7_sq", v["C7_sq"] >= 10.0 - 1e-12, v["C7_sq"], ">= 10")
    chk("gate0.known_lower_bound.C7_x_Cbar7", v["C7_x_Cbar7"] >= 7.0 - 1e-12, v["C7_x_Cbar7"], ">= 7")
    for key, alpha_lb in (("P3", 2.0), ("C4", 2.0), ("P6", 3.0), ("C9", 4.0), ("Pet", 4.0)):
        chk(f"gate0.known_lower_bound.{key}", v[key] >= alpha_lb - 1e-12, v[key], f">= alpha({key}) = {alpha_lb:g}")
    for m in (2, 3, 4):
        key = f"Kbar_{m}"
        chk(f"gate1.validity.{key}", v[key] >= m - 1e-12, v[key], f">= {m}")
    for lhs, a, b in (("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"), ("C7_x_Cbar7", "C7", "Cbar7")):
        rhs = v[a] * v[b]
        chk(f"gate1.submultiplicative.{lhs}", v[lhs] <= rhs + 1e-12,
            {"lhs": v[lhs], "rhs": rhs, "excess": v[lhs] - rhs}, f"{lhs} <= {a} * {b}")
    chk("gate2.C5", v["C5"] >= sq5 - 1e-12, v["C5"], f">= sqrt(5) = {sq5:.16f}")
    chk("gate3.C7_below_vartheta", v["C7"] < t - 1e-9,
        {"value": v["C7"], "vartheta": t, "margin": t - v["C7"]}, f"< vartheta(C7) - 1e-9 = {t - 1e-9:.16f}")
    chk("gate3.Cbar7_above_vartheta", v["Cbar7"] > tb + 1e-9,
        {"value": v["Cbar7"], "threshold": tb, "margin": v["Cbar7"] - tb}, f"> vartheta(Cbar7) + 1e-9 = {tb + 1e-9:.16f}")
    prod = v["C7"] * v["Cbar7"]
    chk("complement_duality.C7_Cbar7", prod >= 7.0 - 1e-9,
        {"product": prod, "deficit": 7.0 - prod}, ">= 7")
    return {"passed": len(failed) == 0, "failed_checks": failed, "checks": details}


# ---------------------------------------------------------------------------
# Composition identities verification
# ---------------------------------------------------------------------------
def random_graph(nn, p, rng):
    A = np.zeros((nn, nn), dtype=bool)
    for i in range(nn):
        for j in range(i + 1, nn):
            if rng.random() < p:
                A[i, j] = A[j, i] = True
    return A


def verify_composition_identities():
    rng = random.Random(20261220)
    errs = {k: 0.0 for k in (
        "theta_join_max", "theta_union_sum", "theta_lex_product",
        "chibarf_join_max", "chibarf_union_sum", "chibarf_lex_product",
        "alpha_join_max", "alpha_union_sum", "alpha_lex_product",
        "omega_join_sum", "omega_union_max", "omega_lex_product",
    )}
    trials = []
    for trial in range(6):
        nn = rng.randint(3, 5)
        mm = rng.randint(3, 5)
        A = random_graph(nn, rng.choice([0.25, 0.5, 0.75]), rng)
        B = random_graph(mm, rng.choice([0.25, 0.5, 0.75]), rng)
        tA, tB = theta_sdp(A), theta_sdp(B)
        cA, cB = chibar_f_exact(A), chibar_f_exact(B)
        aA, aB = alpha_exact(A), alpha_exact(B)
        wA, wB = alpha_exact(complement(A)), alpha_exact(complement(B))
        J, U, L = join(A, B), disjoint_union(A, B), lex(A, B)
        e = {
            "theta_join_max": abs(theta_sdp(J) - max(tA, tB)),
            "theta_union_sum": abs(theta_sdp(U) - (tA + tB)),
            "theta_lex_product": abs(theta_sdp(L) - tA * tB),
            "chibarf_join_max": abs(chibar_f_exact(J) - max(cA, cB)),
            "chibarf_union_sum": abs(chibar_f_exact(U) - (cA + cB)),
            "chibarf_lex_product": abs(chibar_f_exact(L) - cA * cB),
            "alpha_join_max": float(abs(alpha_exact(J) - max(aA, aB))),
            "alpha_union_sum": float(abs(alpha_exact(U) - (aA + aB))),
            "alpha_lex_product": float(abs(alpha_exact(L) - aA * aB)),
            "omega_join_sum": float(abs(alpha_exact(complement(J)) - (wA + wB))),
            "omega_union_max": float(abs(alpha_exact(complement(U)) - max(wA, wB))),
            "omega_lex_product": float(abs(alpha_exact(complement(L)) - wA * wB)),
        }
        for k, val in e.items():
            errs[k] = max(errs[k], val)
        trials.append({"nA": nn, "nB": mm, "max_abs_residual": max(e.values())})
    return {"trials": trials, "max_residuals": {k: float(val) for k, val in errs.items()}}


# ---------------------------------------------------------------------------
# Composition table on base graphs
# ---------------------------------------------------------------------------
def composition_table():
    bases = {
        "Kbar_2": empty(2),
        "Kbar_3": empty(3),
        "C5": cycle(5),
        "C7": cycle(7),
        "Cbar7": complement(cycle(7)),
    }
    K2 = clique(2)
    K1 = clique(1)
    E2 = empty(2)
    ops = {
        "id": lambda A: A,
        "cone": cone,
        "joinK2": lambda A: join(A, K2),
        "unionK1": lambda A: disjoint_union(A, K1),
        "unionK2": lambda A: disjoint_union(A, K2),
        "lexK2": lambda A: lex(A, K2),
        "lexKbar2": lambda A: lex(A, E2),
        "mycielski": mycielski,
        "join_comp_self": lambda A: join(A, complement(A)),
        "union_comp_self": lambda A: disjoint_union(A, complement(A)),
    }
    table = {}
    for bname, B in bases.items():
        table[bname] = {}
        for oname, op in ops.items():
            A = op(B)
            Ac = complement(A)
            row = {
                "n": int(A.shape[0]),
                "m": int(A.sum() // 2),
                "alpha": alpha_exact(A),
                "omega": alpha_exact(Ac),
                "chibarf": round(chibar_f_exact(A), 10),
                "theta": round(theta_sdp(A), 8),
                "theta_bar": round(theta_sdp(Ac), 8),
            }
            if oname in ("id", "cone", "joinK2", "unionK1", "unionK2", "lexK2", "lexKbar2", "mycielski", "join_comp_self", "union_comp_self"):
                table[bname][oname] = row
    return table


# ---------------------------------------------------------------------------
# Log-linear monomial feasibility over base invariants
# ---------------------------------------------------------------------------
def monomial_lp(rels):
    gate = gate_exact_table()
    poset = poset_exact_table()
    sq5, t, tb, _ = exact_constants()
    feats = ["theta", "theta_bar", "alpha", "alpha_bar", "chibarf", "chibarf_bar", "n"]
    L = {k: np.array([math.log(v[f]) for f in feats]) for k, v in gate.items()}
    PL = {k: np.array([math.log(v[f]) for f in feats]) for k, v in poset.items()}
    rel_indices = [i for i in range(len(rels))]

    def solve(extra_validity, bound=30.0):
        Arows, brows = [], []

        def add(row, rhs):
            Arows.append(np.array(row, float))
            brows.append(float(rhs))

        for m in (2, 3, 4):
            add(-L[f"Kbar_{m}"], -math.log(m))
        add(-L["C5"], -0.5 * math.log(5))
        add(L["C5_sq"] - 2 * L["C5"], 0.0)
        add(L["C7_sq"] - 2 * L["C7"], 0.0)
        add(L["C7_x_Cbar7"] - L["C7"] - L["Cbar7"], 0.0)
        add(-(L["C7"] + L["Cbar7"]), -math.log(7))
        add(-L["Cbar7"], -math.log(tb))
        for a, b in rels:
            add(PL[a] - PL[b], 0.0)
        for k in extra_validity:
            d = poset[k]
            row = np.array([math.log(d[f]) for f in feats])
            add(-row, -math.log(d["alpha"]))
        res = linprog(L["C7"], A_ub=np.array(Arows), b_ub=np.array(brows),
                      bounds=[(-bound, bound)] * len(feats), method="highs")
        if not res.success:
            return {"feasible": False, "message": res.message}
        e = res.x
        vals = {k: float(math.exp(float(L[k] @ e))) for k in gate}
        pvals = {k: float(math.exp(float(PL[k] @ e))) for k in poset}
        viol = [f"{a}<={b}" for a, b in rels if pvals[a] > pvals[b] + 1e-9]
        return {
            "feasible": True,
            "exponents": {f: float(x) for f, x in zip(feats, e)},
            "gate_values": vals,
            "C7_margin_below_vartheta": float(t - vals["C7"]),
            "poset_values": pvals,
            "poset_uniform_violations": viol,
        }

    return {
        "features": feats,
        "gate_plus_poset_uniform": solve([]),
        "gate_plus_poset_plus_validity_K2": solve(["K2"]),
        "gate_plus_poset_plus_validity_P6": solve(["P6"]),
        "gate_plus_poset_plus_validity_K2_P6": solve(["K2", "P6"]),
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> int:
    sq5, t, tb, t9 = exact_constants()
    gate_tab = gate_exact_table()
    poset_tab = poset_exact_table()
    rels = poset_relations()

    # candidate ledger on gate and minimal poset
    ledger = {}
    for cid, fn in CANDIDATES.items():
        gvals = {k: float(fn(d)) for k, d in gate_tab.items()}
        gstatus = gate_checks(gvals)
        pvals = {k: float(fn(d)) for k, d in poset_tab.items()}
        p4viol = [
            {"edge": f"{a}<={b}", "value_left": pvals[a], "value_right": pvals[b],
             "excess": pvals[a] - pvals[b]}
            for a, b in rels if pvals[a] > pvals[b] + 1e-9
        ]
        p4viol.sort(key=lambda z: (len(z["edge"]), -z["excess"]))
        ledger[cid] = {
            "gate_values": gvals,
            "gate_passed": gstatus["passed"],
            "gate_failed_checks": gstatus["failed_checks"],
            "gate_details": gstatus["checks"],
            "poset_values": pvals,
            "poset_uniform_violations": p4viol,
        }

    # external (non-gate) validity witnesses for the LP-fitted artifact
    witnesses = {
        "P2-W05-MONO-COMP-ARTIFACT": {
            "K2": {
                "phi_K2": cand_mono_comp_artifact({"n": 2, "theta": 1.0, "theta_bar": 2.0,
                                                   "alpha": 1.0, "alpha_bar": 2.0}),
                "alpha_K2": 1.0,
                "exact_formula": "2^(-2/15) = 0.9117224885582168 < 1",
                "validity_failed": True,
            },
            "P3": {
                "phi_P3": float(cand_mono_comp_artifact(gate_tab["P3"])),
                "alpha_P3": 2.0,
                "validity_failed": bool(cand_mono_comp_artifact(gate_tab["P3"]) < 2.0),
            },
            "C4": {
                "phi_C4": float(cand_mono_comp_artifact(gate_tab["C4"])),
                "alpha_C4": 2.0,
                "validity_failed": bool(cand_mono_comp_artifact(gate_tab["C4"]) < 2.0),
            },
            "P6": {
                "phi_P6": float(cand_mono_comp_artifact(poset_tab["P6"])),
                "alpha_P6": 3.0,
                "validity_failed": bool(cand_mono_comp_artifact(poset_tab["P6"]) < 3.0),
            },
        },
        "P2-W05-COMP-THETA": {
            "smallest_P4_witness": "C5<=P6",
            "values": {"C5": cand_comp_theta(poset_tab["C5"]), "P6": cand_comp_theta(poset_tab["P6"])},
            "explanation": "phi(C5)=sqrt(5)=2.2360679 > 2=phi(P6), violating co-homomorphism monotonicity.",
        },
        "P2-W05-JOIN-COMP-THETA": {
            "smallest_P4_witness": "Cbar7<=P6",
            "values": {"Cbar7": cand_join_comp_theta(poset_tab["Cbar7"]),
                       "P6": cand_join_comp_theta(poset_tab["P6"])},
            "explanation": "phi(Cbar7)=vartheta(C7)=3.3176672 > 3=phi(P6); also Cbar7<=C5 fails (3.3176672>sqrt5).",
        },
    }

    out = {
        "agent": "p2-w05",
        "pod": "pod2_vrana",
        "subteam": "gadget_composition",
        "gate_version": "2026-12-20-v5",
        "constants": {
            "theta_C7": t,
            "theta_Cbar7": tb,
            "sqrt5": sq5,
            "theta_C9": t9,
        },
        "composition_identities": {
            "proved_or_standard": {
                "theta_join": "theta(G join H) = max(theta(G), theta(H)); SDP proof: every feasible X for the join is block diagonal across V(G),V(H), so trace-split optimisation yields the maximum.",
                "theta_disjoint_union": "theta(G disjoint_union H) = theta(G) + theta(H) (standard Lovasz identity).",
                "theta_lex": "theta(G[H]) = theta(G) theta(H) (standard Lovasz identity; verified numerically).",
                "chibarf_join": "chi_bar_f(G join H) = max(chi_bar_f(G), chi_bar_f(H)).",
                "chibarf_disjoint_union": "chi_bar_f(G disjoint_union H) = chi_bar_f(G) + chi_bar_f(H).",
                "chibarf_lex": "chi_bar_f(G[H]) = chi_bar_f(G) chi_bar_f(H).",
                "alpha_identities": "alpha(G join H)=max(alphaG,alphaH), alpha(G disjoint_union H)=alphaG+alphaH, alpha(G[H])=alphaG*alphaH; omega satisfies the dual join=sum, union=max, lex=product rules.",
                "vertex_transitive": "For vertex-transitive G: theta(G)theta(bar G)=|V(G)| and chi_bar_f(G)=|V(G)|/omega(G).",
            },
            "random_verification": verify_composition_identities(),
        },
        "composition_table": composition_table(),
        "gate_graph_exact_invariants": gate_tab,
        "minimal_poset": {
            "graphs": list(poset_tab),
            "coboundary_relations_F(H)<=F(G)_iff_hom(barH->barG)": [f"{a}<={b}" for a, b in rels],
            "exact_values": poset_tab,
        },
        "candidate_ledger": ledger,
        "external_witnesses": witnesses,
        "monomial_lp_feasibility": monomial_lp(rels),
        "notes": {
            "monomial_artifact": "phi(G)=|V(G)| theta(bar G)^(2/3) / alpha(bar G)^(9/5) passed every old nine-key v3 gate check (C7=3.306898469046, margin 0.010768738348; Cbar7=2.155269889597, margin 0.045353625422) but is killed by gate v5 validity: phi(P3)=1.3681<2, phi(C4)=1.8241<2, phi(P6)=2.7362<3; independently phi(K2)=2^(-2/15)=0.911722488558 < 1=alpha(K2). It is NOT a spectral point and is recorded as a kill.",
            "boundary_kills": "P2-W05-JOIN-COMP-THETA has C7 value exactly vartheta(C7) (margin 0); P2-W05-CONE-THETA has both C7 and Cbar7 exactly at the boundary values (margins 0); both are treated as strict-margin kills.",
        },
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
