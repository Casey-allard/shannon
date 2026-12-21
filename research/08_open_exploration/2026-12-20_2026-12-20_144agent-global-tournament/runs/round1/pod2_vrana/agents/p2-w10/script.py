#!/usr/bin/env python3
"""P2-W10 (weighted_clique_cover): weighted fractional clique-cover / odd-hole LPs.

Computes:
  * the exact gate-v5 values of the four P2-W10 candidates;
  * the uniform-point no-go theorem for every STAB-valid weighted clique+odd-hole LP;
  * the smallest falsifying witnesses for the killed candidates;
  * the parameter window of the power-weighted clique-cover family.

Run from this directory with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
Writes output.json next to this script.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

HERE = Path(__file__).resolve().parent

# ----------------------------------------------------------------------------
# Gate constants (gate 2026-12-20-v5)
# ----------------------------------------------------------------------------
SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
THETA_LOWER_LEAN = 3.258840066218353
STRICT_MARGIN = 1e-9
ALPHA_KEYS = {
    "C5_sq": 5.0, "C7": THETA_LOWER_LEAN, "C7_sq": 10.0, "C7_x_Cbar7": 7.0,
    "P3": 2.0, "C4": 2.0, "P6": 3.0, "C9": 4.0, "Pet": 4.0,
}
SPECIES2_KEYS = ("Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C9", "Pet",
                 "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7")

# ----------------------------------------------------------------------------
# Small graph utilities (self-contained)
# ----------------------------------------------------------------------------
def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True
        A[i, (i - 1) % n] = True
    return A


def complement(A):
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def empty_graph(m):
    return np.zeros((m, m), dtype=bool)


def clique_graph(m):
    A = np.ones((m, m), dtype=bool)
    np.fill_diagonal(A, False)
    return A


def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    Aa = A | np.eye(n, dtype=bool)
    Bb = B | np.eye(m, dtype=bool)
    M = np.kron(Aa, Bb)
    np.fill_diagonal(M, False)
    return M


def disjoint_union(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.zeros((n + m, n + m), dtype=bool)
    M[:n, :n] = A
    M[n:, n:] = B
    return M


def path(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def petersen():
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A


def gate_graphs():
    C5 = cycle(5)
    C7 = cycle(7)
    C7b = complement(C7)
    return {
        "Kbar_2": empty_graph(2), "Kbar_3": empty_graph(3), "Kbar_4": empty_graph(4),
        "P3": path(3), "C4": cycle(4), "P6": path(6), "C9": cycle(9), "Pet": petersen(),
        "C5": C5, "C7": C7, "Cbar7": C7b,
        "C5_sq": strong_product(C5, C5), "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, C7b),
    }


def maximal_cliques(A):
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    out = []

    def bk(R, P, X):
        if not P and not X:
            out.append(tuple(i for i in range(n) if R >> i & 1))
            return
        ux = P | X
        best_u, best_cnt = -1, -1
        u = ux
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

    bk(0, (1 << n) - 1, 0)
    return out


def enumerate_induced_cycles(A, L):
    """All induced cycles of length L (canonical tuple: min vertex first, one orientation)."""
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    cycles = []
    seen = set()
    allmask = (1 << n) - 1
    for start in range(n):
        higher = allmask & ~((1 << (start + 1)) - 1)
        nonnbr = higher & ~nbr[start]
        first = nbr[start] & higher
        while first:
            b = first & -first
            v = b.bit_length() - 1
            first ^= b
            pth = [start, v]

            def dfs(avail):
                last = pth[-1]
                if len(pth) == L - 1:
                    pmask = 0
                    for u in pth:
                        pmask |= 1 << u
                    cand = nbr[last] & nbr[start] & higher & ~pmask
                    for u in pth[1:-1]:
                        cand &= ~nbr[u]
                    while cand:
                        bb = cand & -cand
                        w = bb.bit_length() - 1
                        cand ^= bb
                        t = tuple(pth + [w])
                        rt = tuple([start] + list(reversed(pth[1:] + [w])))
                        key = min(t, rt)
                        if key not in seen:
                            seen.add(key)
                            cycles.append(key)
                    return
                cand = nbr[last] & avail
                for u in pth[:-1]:
                    cand &= ~nbr[u]
                while cand:
                    bb = cand & -cand
                    w = bb.bit_length() - 1
                    cand ^= bb
                    pth.append(w)
                    dfs(avail & ~bb)
                    pth.pop()

            dfs(nonnbr & ~b)
    return cycles


def alpha_exact(A):
    n = A.shape[0]
    edges = np.argwhere(np.triu(A, 1))
    m = len(edges)
    if m == 0:
        return n
    M = coo_matrix((np.ones(2 * m), (np.repeat(np.arange(m), 2), edges.ravel())),
                   shape=(m, n)).tocsr()
    res = milp(-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(M, -np.inf * np.ones(m), np.ones(m)))
    if not res.success:
        raise RuntimeError("alpha MILP failed: " + str(res.message))
    return int(round(-res.fun))


# ----------------------------------------------------------------------------
# Cached LP constraint systems and weighted clique + odd-hole LP solver
# ----------------------------------------------------------------------------
class LPModel:
    """LP: max sum_v x_v, x>=0, sum_{v in C} x_v <= w_C for all maximal cliques and
    all induced C5/C7 holes C.  Constraint matrix is built once per graph."""

    def __init__(self, A, enumerate_holes=True):
        self.A = A
        self.n = A.shape[0]
        self.cliques = maximal_cliques(A)
        self.omega = max(len(C) for C in self.cliques)
        self.alpha = alpha_exact(A)
        cons = list(self.cliques)
        kinds = [("K", len(C)) for C in self.cliques]
        self.holes = {}
        if enumerate_holes:
            for L in (5, 7):
                if self.n >= L:
                    hs = enumerate_induced_cycles(A, L)
                    self.holes[L] = hs
                    cons.extend(hs)
                    kinds.extend([("H", L)] * len(hs))
        self.kinds = kinds
        rows = []
        cols = []
        for r, C in enumerate(cons):
            rows.extend([r] * len(C))
            cols.extend(C)
        self.M = coo_matrix((np.ones(len(rows)), (rows, cols)),
                            shape=(len(cons), self.n)).tocsr()
        self.nconstraints = len(cons)

    def stats(self):
        return {"n": self.n, "omega": self.omega, "alpha": self.alpha}

    def solve(self, clique_weight, hole_weight):
        st = self.stats()
        rhs = np.empty(self.nconstraints, dtype=float)
        for r, (kind, k) in enumerate(self.kinds):
            rhs[r] = float(clique_weight(k, st)) if kind == "K" else float(hole_weight(k, st))
        res = linprog(-np.ones(self.n), A_ub=self.M, b_ub=rhs,
                      bounds=[(0, None)] * self.n, method="highs")
        if not res.success:
            raise RuntimeError("weighted clique/hole LP failed: " + str(res.message))
        return float(-res.fun)


# ----------------------------------------------------------------------------
# Candidate definitions
# ----------------------------------------------------------------------------
def cw_unit(k, st):
    return 1.0


def cand001_cw(k, st):
    return 1.0


def cand001_hw(L, st):
    return 2.5 if L == 5 else 3.3


def cand002_cw(k, st):
    return 1.0


def cand002_hw(L, st):
    q = (st["alpha"] / st["n"]) / (3.0 / 7.0)
    return ((L - 1) / 2.0) * ((7.0 / 5.0) if L == 5 else (109.0 / 100.0)) * q


POWER_S = -2.0 / 25.0
POWER_MU = 7.0 / 5.0


def cand003_cw(k, st):
    return float(k) ** POWER_S


def cand003_hw(L, st):
    return POWER_MU * ((L - 1) / 2.0) * (float(L) ** POWER_S)


OMEGA_P = 11.0 / 10.0
NU5 = 13.0 / 10.0
NU7 = 109.0 / 100.0
C0 = (3.0 / 7.0) * NU7


def cand004_cw(k, st):
    return 1.0


def cand004_hw(L, st):
    q = max((2.0 / st["omega"]) ** OMEGA_P, (st["alpha"] / st["n"]) / C0)
    return ((L - 1) / 2.0) * (NU5 if L == 5 else NU7) * q


CANDIDATES = {
    "P2-W10-001": {"name": "weighted_oh_length_multiplier", "cw": cand001_cw, "hw": cand001_hw,
                   "params": {"clique_rhs": 1.0, "d5": 2.5, "d7": 3.3}},
    "P2-W10-002": {"name": "graphdep_alpha_hole_multiplier", "cw": cand002_cw, "hw": cand002_hw,
                   "params": {"clique_rhs": 1.0, "nu5": 7.0 / 5.0, "nu7": 109.0 / 100.0,
                              "q": "(alpha(G)/n(G))/(3/7)"}},
    "P2-W10-003": {"name": "weighted_clique_power_cover", "cw": cand003_cw, "hw": cand003_hw,
                   "params": {"s": POWER_S, "mu": POWER_MU}},
    "P2-W10-004": {"name": "graphdep_omega_power_hole_lp", "cw": cand004_cw, "hw": cand004_hw,
                   "params": {"p": OMEGA_P, "nu5": NU5, "nu7": NU7,
                              "q": "max((2/omega(G))^(11/10), (alpha(G)/n(G))/((3/7)(109/100)))"}},
}


def gate_v5_checks(v):
    """Replicate the shared gate v5 Species-2 numerical checks with margins."""
    checks = {}
    for key, lb in ALPHA_KEYS.items():
        checks[f"gate0.known_lower_bound.{key}"] = {
            "passed": v[key] >= lb - 1e-12, "value": v[key], "required": lb,
            "margin": v[key] - lb}
    for m in (2, 3, 4):
        key = f"Kbar_{m}"
        checks[f"gate1.validity.{key}"] = {
            "passed": v[key] >= m - 1e-12, "value": v[key], "required": m,
            "margin": v[key] - m}
    for lhs, a, b in (("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"),
                      ("C7_x_Cbar7", "C7", "Cbar7")):
        rhs = v[a] * v[b]
        checks[f"gate1.submultiplicative.{lhs}"] = {
            "passed": v[lhs] <= rhs + 1e-12, "lhs": v[lhs], "rhs": rhs,
            "excess": v[lhs] - rhs}
    checks["gate2.C5"] = {"passed": v["C5"] >= SQRT5 - 1e-12, "value": v["C5"],
                          "required": SQRT5, "margin": v["C5"] - SQRT5}
    checks["gate3.C7_below_vartheta"] = {
        "passed": v["C7"] < VARTHETA_C7 - STRICT_MARGIN, "value": v["C7"],
        "threshold": VARTHETA_C7, "margin": VARTHETA_C7 - v["C7"]}
    checks["gate3.Cbar7_above_vartheta"] = {
        "passed": v["Cbar7"] > VARTHETA_C7_COMP + STRICT_MARGIN, "value": v["Cbar7"],
        "threshold": VARTHETA_C7_COMP, "margin": v["Cbar7"] - VARTHETA_C7_COMP}
    prod = v["C7"] * v["Cbar7"]
    checks["complement_duality.C7_Cbar7"] = {
        "passed": prod >= 7.0 - 1e-9, "product": prod, "margin": prod - 7.0}
    return checks


def failed_checks(checks):
    return sorted(k for k, c in checks.items() if not c["passed"])


def main():
    graphs = gate_graphs()
    models = {}
    for name in SPECIES2_KEYS:
        models[name] = LPModel(graphs[name], enumerate_holes=True)

    out = {
        "agent": "p2-w10", "pod": "pod2_vrana", "subteam": "weighted_clique_cover",
        "gate_version_target": "2026-12-20-v5",
        "constants": {
            "sqrt5": SQRT5, "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_C7_COMP, "theta_lower_lean": THETA_LOWER_LEAN,
            "vartheta_C7_squared": VARTHETA_C7 ** 2,
        },
    }

    # ------------------------------------------------------------------
    # 1. Structural theorem: universal uniform-point floor on C7^2
    # ------------------------------------------------------------------
    structural = {
        "statement": ("Every weighted clique + induced-odd-hole LP phi(G)=max{sum_v x_v: x>=0, "
                      "c_j.x<=b_j} whose inequalities are valid on STAB(G) (b_j >= max_{I independent} c_j(I), "
                      "constraints supported on cliques or odd holes) satisfies phi(C7^2) >= |V(C7^2)|/omega(C7^2) "
                      "= 49/4 = 12.25. Proof: for every valid constraint on C7^2 (omega=4), the uniform point "
                      "x_v=1/4 is feasible, since for clique-supported c, b>=max_I c(I)>=c(K)/|K|>=c(K)/4 and for "
                      "odd-hole-supported c on a hole of length L>=5, b>=max_I c(I)>=c(H)/chi_f(C_L)>=c(H)/(5/2)>c(H)/4. "
                      "Hence phi(C7^2)>=12.25, while submultiplicativity and phi(C7)<vartheta(C7) require "
                      "phi(C7^2)<=phi(C7)^2<vartheta(C7)^2=11.006916...; contradiction with gap 1.24308."),
        "uniform_floor_values": {},
        "minimal_valid_phi_OH": {},
        "gap": 12.25 - VARTHETA_C7 ** 2,
    }
    for name, m in models.items():
        st = m.stats()
        floor = m.n / st["omega"]
        structural["uniform_floor_values"][name] = {
            "n": m.n, "omega": st["omega"], "alpha": st["alpha"],
            "n_over_omega": floor, "alpha_over_omega": st["alpha"] / st["omega"],
        }
    # minimal STAB-valid weighted LP: clique RHS 1, hole RHS (L-1)/2
    for name in ("C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7", "Pet"):
        m = models[name]
        val = m.solve(lambda k, st: 1.0, lambda L, st: (L - 1) / 2.0)
        structural["minimal_valid_phi_OH"][name] = {
            "value": val, "n": m.n, "omega": m.omega, "alpha": m.alpha,
            "n_over_omega": m.n / m.omega}
    out["structural_theorem"] = structural

    # ------------------------------------------------------------------
    # 2. Candidates: values, gate-v5 checks, witnesses
    # ------------------------------------------------------------------
    cand_results = {}
    for cid, spec in CANDIDATES.items():
        values = {}
        for name in SPECIES2_KEYS:
            values[name] = models[name].solve(spec["cw"], spec["hw"])
        checks = gate_v5_checks(values)
        failed = failed_checks(checks)
        entry = {
            "name": spec["name"], "params": spec["params"], "values": values,
            "gate_v5_passed": len(failed) == 0, "failed_checks": failed,
            "margins": {
                "C7_below_vartheta": VARTHETA_C7 - values["C7"],
                "Cbar7_above_vartheta_comp": values["Cbar7"] - VARTHETA_C7_COMP,
                "C5_minus_sqrt5": values["C5"] - SQRT5,
                "C5_sq_slack": values["C5"] ** 2 - values["C5_sq"],
                "C7_sq_slack": values["C7"] ** 2 - values["C7_sq"],
                "cross_slack": values["C7"] * values["Cbar7"] - values["C7_x_Cbar7"],
                "duality_slack": values["C7"] * values["Cbar7"] - 7.0,
            },
        }
        cand_results[cid] = entry

    # Witness for P2-W10-001: C7 x Cbar7 smallest excess
    v1 = cand_results["P2-W10-001"]["values"]
    cand_results["P2-W10-001"]["smallest_falsifying_witness"] = {
        "graph": "C7 x Cbar7", "lhs": v1["C7_x_Cbar7"], "rhs": v1["C7"] * v1["Cbar7"],
        "excess": v1["C7_x_Cbar7"] - v1["C7"] * v1["Cbar7"],
        "also": {"C7_sq": {"lhs": v1["C7_sq"], "rhs": v1["C7"] ** 2,
                           "excess": v1["C7_sq"] - v1["C7"] ** 2}},
    }
    # Witness for P2-W10-002: C7^2 excess
    v2 = cand_results["P2-W10-002"]["values"]
    cand_results["P2-W10-002"]["smallest_falsifying_witness"] = {
        "graph": "C7^2", "lhs": v2["C7_sq"], "rhs": v2["C7"] ** 2,
        "excess": v2["C7_sq"] - v2["C7"] ** 2,
    }
    # Witness for P2-W10-003: gate0 deficits + K2 validity failure
    v3 = cand_results["P2-W10-003"]["values"]
    K2 = LPModel(clique_graph(2), enumerate_holes=False)
    k2val = K2.solve(cand003_cw, cand003_hw)
    cand_results["P2-W10-003"]["smallest_falsifying_witness"] = {
        "gate_v5_witnesses": {
            "P3": {"value": v3["P3"], "alpha": 2.0, "deficit": 2.0 - v3["P3"]},
            "C4": {"value": v3["C4"], "alpha": 2.0, "deficit": 2.0 - v3["C4"]},
            "P6": {"value": v3["P6"], "alpha": 3.0, "deficit": 3.0 - v3["P6"]},
        },
        "validity_witness": {"graph": "K2", "phi": k2val, "alpha": 1.0,
                             "deficit": 1.0 - k2val,
                             "note": "2^s = 2^(-2/25) < 1 = alpha(K_2)"},
    }
    # Witness for P2-W10-004: validity on K4 disjoint C5 (and K3 disjoint C7)
    v4 = cand_results["P2-W10-004"]["values"]
    G_w = disjoint_union(clique_graph(4), cycle(5))
    mw = LPModel(G_w, enumerate_holes=True)
    w_val = mw.solve(cand004_cw, cand004_hw)
    G_w2 = disjoint_union(clique_graph(3), cycle(7))
    mw2 = LPModel(G_w2, enumerate_holes=True)
    w_val2 = mw2.solve(cand004_cw, cand004_hw)
    cand_results["P2-W10-004"]["smallest_falsifying_witness"] = {
        "graph": "K4 disjoint_union C5", "n": mw.n, "omega": mw.omega, "alpha": mw.alpha,
        "phi": w_val, "deficit": mw.alpha - w_val,
        "also": {"graph": "K3 disjoint_union C7", "n": mw2.n, "omega": mw2.omega,
                 "alpha": mw2.alpha, "phi": w_val2, "deficit": mw2.alpha - w_val2},
    }
    # All candidates also satisfy phi(K_2)>=1 except 003; record explicit check for 004
    K2_004 = LPModel(clique_graph(2), enumerate_holes=False)
    cand_results["P2-W10-004"]["extra_check_K2"] = {
        "phi_K2": K2_004.solve(cand004_cw, cand004_hw),
        "alpha_K2": 1.0,
    }
    out["candidates"] = cand_results

    # ------------------------------------------------------------------
    # 3. Power-family parameter window and v5 versus v3 behaviour
    # ------------------------------------------------------------------
    s_lo = 1.0 - math.log(7.0) / math.log(6.0)
    s_hi = 1.0 + math.log(VARTHETA_C7 / 7.0) / math.log(2.0)
    window = {"s_interval_for_9key_gate": [s_lo, s_hi],
              "s_interval_for_9key_gate_exact": "[1 - ln 7/ln 6, 1 + log2(vartheta7/7))",
              "chosen_s": POWER_S,
              "note": ("For s in this interval, c_k=k^s with nonbinding hole weights passes the original "
                       "nine-key gate (with exact equalities on C5^2, C7^2, C7 x Cbar7).  The hardened v5 "
                       "gate adds gate0 lower bounds P3>=2, C4>=2, P6>=3, C9>=4, Pet>=4; the power weight "
                       "gives P3=C4=2^(1+s)<2 and P6=3*2^s<3, so P2-W10-003 fails v5.")}
    out["power_family"] = window

    out["gate_v5_rule_summary"] = {
        "keys": list(SPECIES2_KEYS),
        "strict_margin": STRICT_MARGIN,
        "products": ["C5_sq<=C5^2", "C7_sq<=C7^2", "C7_x_Cbar7<=C7*Cbar7"],
        "duality": "C7*Cbar7>=7",
        "targets": "C5>=sqrt5; C7<vartheta7-1e-9; Cbar7>vartheta(Cbar7)+1e-9",
    }

    with open(HERE / "output.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)
        f.write("\n")

    # concise stdout summary
    for cid in sorted(cand_results):
        e = cand_results[cid]
        print(cid, e["name"], "gate_v5_passed=", e["gate_v5_passed"],
              "failed=", e["failed_checks"])
        print("   values:", {k: round(e["values"][k], 10) for k in SPECIES2_KEYS})
    print("structural gap 12.25 - vartheta7^2 =", 12.25 - VARTHETA_C7 ** 2)
    print("power window s in", (s_lo, s_hi))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
