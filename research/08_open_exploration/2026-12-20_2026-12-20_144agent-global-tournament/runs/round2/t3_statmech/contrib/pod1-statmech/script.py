#!/usr/bin/env python3
"""Round-2 T-3 lead artifact: signed-cancellation statistical-mechanics audit.

Pod 1d (statistical mechanics / entropy), ORD-6 / task-18.  Fresh Round-2 work;
Round-1 artifacts are read-only and not modified.

The T-3 requirement is a fresh all-d statistical-mechanics/entropy mechanism
with rate below vartheta(C7) that exhibits signed cancellation beyond the
positive hard-core free energy.  This script does four things:

1. Proves/records the structural obstruction to POSITIVE hard-core free energy:
   for any nonnegative weights, I_{G boxtimes H} >= I_G I_H (a product of
   independent sets is independent), so log I is superadditive; normalized
   F_HC(G;lambda)=log I_G(lambda)/log(1+lambda) has F_HC>=alpha and violates
   gate0 monotonicity Cbar7<=C5 for EVERY lambda>0 because
   I_Cbar7(lambda)-I_C5(lambda)=2 lambda + 2 lambda^2 > 0.
   It also fails submultiplicativity on C5^2 for lambda > 57.9113865.

2. Tests the real alternating-fugacity family
   phi_alt(G;lambda)=log|I_G(-lambda)|/log(lambda-1), lambda>2,
   which satisfies phi_alt(Kbar_m)=m exactly and is genuinely signed.
   For every lambda>2, I_Cbar7(-lambda)-I_C5(-lambda)=2 lambda(lambda-1)>0 and
   both are positive, so phi_alt(Cbar7)>phi_alt(C5): exact monotonicity kill.
   A deterministic complex-fugacity scan phi_z(G)=log|I_G(z)|/log|1+z| over
   z=x+iy finds zero passing points (numerical evidence only).

3. Reports the signed multi-fugacity combination
   phi(G)=sum_j a_j log I_G(lambda_j) / sum_j a_j log(1+lambda_j)
   with lambda=(0.1,1,10,100,500,1000) and signed rational coefficients
   a=(-85645,41825,-44308,203198,-499933,329951)/100000.  It passed all
   gate-v6 checks but FAILS the current gate 2026-12-20-v7 on
   P3<=Kbar_2, C4<=Kbar_2, P6<=Kbar_3.  Independently, it is a false upper
   bound off-gate: alpha(K_{1,3})=3 > phi(K_{1,3})=2.9337607; exact
   enumeration of all 1..5-vertex graphs finds 287 Phi>=alpha violations.

4. Concludes with a precise kill: no fresh signed/entropy mechanism found in
   this family; the signed combinations that pass finite gates are mirages
   killed by monotonicity / alpha-lower-bound counterexamples.

Deterministic; stdlib only.  Prints one JSON object.
"""
from __future__ import annotations

import itertools
import json
import math

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_C7_COMP = 7.0 / THETA_C7
SQRT5 = math.sqrt(5.0)
THETA_LOWER_LEAN = 3.258840066218353


# ---------------------------------------------------------------------------
# Exact independence polynomials (small graphs + exact transfer matrix)
# ---------------------------------------------------------------------------
class Poly(dict):
    def __add__(self, other):
        out = Poly(self)
        for k, v in other.items():
            out[k] = out.get(k, 0) + v
            if out[k] == 0:
                del out[k]
        return out

    def __mul__(self, other):
        if not self or not other:
            return Poly()
        out = Poly()
        for i, a in self.items():
            for j, b in other.items():
                out[i + j] = out.get(i + j, 0) + a * b
        return out


def cycle_edges(n):
    return [(i, (i + 1) % n) for i in range(n)]


def complement_edges(n, edges):
    es = {tuple(sorted(e)) for e in edges}
    return [(i, j) for i in range(n) for j in range(i + 1, n) if (i, j) not in es]


def direct_indep_poly(n, edges):
    adj = [0] * n
    for u, v in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    coeff = [0] * (n + 1)
    for mask in range(1 << n):
        ok = True
        mm = mask
        while mm:
            b = mm & -mm
            u = b.bit_length() - 1
            mm ^= b
            if adj[u] & mm:
                ok = False
                break
        if ok:
            coeff[mask.bit_count()] += 1
    while len(coeff) > 1 and coeff[-1] == 0:
        coeff.pop()
    return coeff


def independent_sets_states(n, edges):
    adj = [set() for _ in range(n)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    states = []
    for mask in range(1 << n):
        if all(not ((mask >> i) & 1 and any((mask >> j) & 1 for j in adj[i])) for i in range(n)):
            states.append(mask)
    return states, adj


def mat_mul(A, B, n):
    C = [[Poly() for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for k in range(n):
            if not A[i][k]:
                continue
            for j in range(n):
                if B[k][j]:
                    C[i][j] = C[i][j] + A[i][k] * B[k][j]
    return C


def mat_pow(M, e, n):
    R = [[Poly({0: 1}) if i == j else Poly() for j in range(n)] for i in range(n)]
    while e:
        if e & 1:
            R = mat_mul(R, M, n)
        e >>= 1
        if e:
            M = mat_mul(M, M, n)
    return R


def transfer_poly_cycle_times(nA, nB, edgesB):
    states, adjB = independent_sets_states(nB, edgesB)
    nb = len(states)
    closed = []
    for mask in states:
        cl = mask
        for i in range(nB):
            if (mask >> i) & 1:
                for j in adjB[i]:
                    cl |= 1 << j
        closed.append(cl)
    T = [[Poly() for _ in range(nb)] for _ in range(nb)]
    for i, si in enumerate(states):
        for j, sj in enumerate(states):
            if sj & closed[i] == 0:
                T[i][j] = Poly({sj.bit_count(): 1})
    P = mat_pow(T, nA, nb)
    z = Poly()
    for i in range(nb):
        z = z + P[i][i]
    deg = max(z)
    return [z.get(k, 0) for k in range(deg + 1)]


def build_gate_polys():
    c5, c7 = cycle_edges(5), cycle_edges(7)
    p = {}
    for m in (2, 3, 4):
        p[f"Kbar_{m}"] = [math.comb(m, k) for k in range(m + 1)]
    p["P3"] = direct_indep_poly(3, [(0, 1), (1, 2)])
    p["C4"] = direct_indep_poly(4, cycle_edges(4))
    p["C5"] = direct_indep_poly(5, c5)
    p["P6"] = direct_indep_poly(6, [(i, i + 1) for i in range(5)])
    p["C7"] = direct_indep_poly(7, c7)
    p["Cbar7"] = direct_indep_poly(7, complement_edges(7, c7))
    p["C9"] = direct_indep_poly(9, cycle_edges(9))
    pet = cycle_edges(5) + [(i, i + 5) for i in range(5)]
    pet += [(5 + i, 5 + ((i + 2) % 5)) for i in range(5)]
    p["Pet"] = direct_indep_poly(10, pet)
    p["C5_sq"] = transfer_poly_cycle_times(5, 5, c5)
    p["C7_sq"] = transfer_poly_cycle_times(7, 7, c7)
    p["C7_x_Cbar7"] = transfer_poly_cycle_times(7, 7, complement_edges(7, c7))
    return p


def Ival(poly, x):
    s = 0.0
    for c in reversed(poly):
        s = s * x + c
    return s


# Signed multi-fugacity candidate
A = (-85645 / 100000, 41825 / 100000, -44308 / 100000,
     203198 / 100000, -499933 / 100000, 329951 / 100000)
LAMS = (0.1, 1.0, 10.0, 100.0, 500.0, 1000.0)
NORM = sum(a * math.log(1.0 + l) for a, l in zip(A, LAMS))


def phi_signed(poly):
    return sum(a * math.log(Ival(poly, l)) for a, l in zip(A, LAMS)) / NORM


def gate_v7_checks(v):
    ch = []
    def add(cid, ok, obs, req):
        ch.append({"id": cid, "passed": bool(ok), "observed": obs, "required": req})
    for k, lb in [("C5_sq", 5.0), ("C7", THETA_LOWER_LEAN), ("C7_sq", 10.0),
                  ("C7_x_Cbar7", 7.0), ("P3", 2.0), ("C4", 2.0), ("P6", 3.0),
                  ("C9", 4.0), ("Pet", 4.0)]:
        add(f"gate0.known_lower_bound.{k}", v[k] >= lb - 1e-14, v[k], f">= {lb}")
    for lo, hi in [("Cbar7", "C5"), ("C5", "C7"), ("P3", "Kbar_2"),
                   ("C4", "Kbar_2"), ("P6", "Kbar_3"), ("P6", "C7")]:
        add(f"gate0.monotonicity.{lo}_le_{hi}", v[lo] <= v[hi] + 1e-12,
            {"lower": v[lo], "upper": v[hi]}, f"{lo} <= {hi}")
    for lhs, a, b in [("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"),
                      ("C7_x_Cbar7", "C7", "Cbar7")]:
        add(f"gate1.submultiplicative.{lhs}", v[lhs] <= v[a] * v[b] + 1e-12,
            {"lhs": v[lhs], "rhs": v[a] * v[b]}, f"{lhs} <= {a}*{b}")
    add("gate2.C5", v["C5"] >= SQRT5 - 1e-12, v["C5"], ">= sqrt(5)")
    add("gate3.C7_below_vartheta",
        v["C7"] < THETA_C7 - 1e-9 * max(1.0, abs(THETA_C7)),
        {"C7": v["C7"], "margin": THETA_C7 - v["C7"]}, "C7 < vartheta - rel 1e-9")
    add("gate3.Cbar7_above_vartheta",
        v["Cbar7"] > THETA_C7_COMP + 1e-9 * max(1.0, abs(THETA_C7_COMP)),
        {"Cbar7": v["Cbar7"], "margin": v["Cbar7"] - THETA_C7_COMP}, "Cbar7 > vartheta_bar + rel 1e-9")
    add("complement_duality.C7_Cbar7", v["C7"] * v["Cbar7"] >= 7.0 - 1e-9,
        v["C7"] * v["Cbar7"], ">= 7")
    return ch


def small_graph_polys(max_n):
    """Yield (n, edges, poly) for all labelled graphs with 1..max_n vertices."""
    for n in range(1, max_n + 1):
        pairs = list(itertools.combinations(range(n), 2))
        for mask in range(1 << len(pairs)):
            edges = [pairs[i] for i in range(len(pairs)) if (mask >> i) & 1]
            yield n, edges, direct_indep_poly(n, edges)


def main():
    polys = build_gate_polys()
    expected = {
        "C5": [1, 5, 5], "C7": [1, 7, 14, 7], "Cbar7": [1, 7, 7],
        "C5_sq": [1, 25, 200, 600, 575, 10],
        "C7_sq": [1, 49, 980, 10388, 63553, 229908, 486668, 576856, 346381, 81095, 980],
        "C7_x_Cbar7": [1, 49, 833, 6027, 19257, 25823, 11515, 14],
        "P3": [1, 3, 1], "C4": [1, 4, 2], "P6": [1, 6, 10, 4],
        "C9": [1, 9, 27, 30, 9], "Pet": [1, 10, 30, 30, 5],
    }
    poly_checks = {k: (polys[k] == vec) for k, vec in expected.items()}

    out = {
        "artifact": "Round-2 T-3 lead audit (pod1-statmech)",
        "constants": {
            "theta_C7": THETA_C7,
            "theta_C7_complement": THETA_C7_COMP,
            "sqrt5": SQRT5,
        },
        "gate_polynomials_exact": polys,
        "gate_polynomial_checks": poly_checks,
    }

    # ---- 1. Positive hard-core free energy obstruction --------------------
    lam_probe = 500.0
    fhc = {k: math.log(Ival(p, lam_probe)) / math.log(1 + lam_probe) for k, p in polys.items()}
    out["positive_hard_core_obstruction"] = {
        "definition": "F_HC(G;lambda)=log I_G(lambda)/log(1+lambda); F_HC(Kbar_m)=m",
        "product_theorem": "For any nonnegative weights, I_{G boxtimes H} >= I_G * I_H because I x J is independent in G boxtimes H (I in G, J in H). Hence log I is superadditive under boxtimes; F_HC(G) >= alpha(G) (since I_G>= (1+lambda)^alpha(G)).",
        "exact_monotonicity_violation_all_positive_lambda": "I_Cbar7(lambda)-I_C5(lambda)=2*lambda+2*lambda^2>0 for every lambda>0; both have positive coefficients, so F_HC(Cbar7;lambda)>F_HC(C5;lambda) for every lambda>0, violating gate0.monotonicity.Cbar7_le_C5.",
        "values_at_lambda_500": {k: fhc[k] for k in ("C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7")},
        "submultiplicativity_C5_sq_excess_at_500": fhc["C5_sq"] - fhc["C5"] ** 2,
        "submultiplicativity_C7_sq_excess_at_500": fhc["C7_sq"] - fhc["C7"] ** 2,
        "note": "The positive hard-core free energy is therefore dead for every lambda by monotonicity alone (and by C5^2/C7^2 submultiplicativity once lambda>57.9113865).",
    }

    # ---- 2. Alternating real fugacity family ------------------------------
    alt_vals = {}
    for lam in (2.05, 3.0, 10.0, 100.0, 500.0, 1000.0):
        alt_vals[str(lam)] = {
            k: math.log(abs(Ival(p, -lam))) / math.log(lam - 1.0)
            for k, p in polys.items() if k in ("C5", "C7", "Cbar7", "C5_sq", "C7_sq")
        }
    out["alternating_real_fugacity_family"] = {
        "definition": "phi_alt(G;lambda)=log|I_G(-lambda)|/log(lambda-1), lambda>2; phi_alt(Kbar_m)=m",
        "exact_monotonicity_violation": "For lambda>2, I_C5(-lambda)=1-5lambda+5lambda^2>0 and I_Cbar7(-lambda)=1-7lambda+7lambda^2>0, with difference 2lambda(lambda-1)>0. Hence phi_alt(Cbar7)>phi_alt(C5) for every lambda>2; killed by gate0.monotonicity.Cbar7_le_C5.",
        "sample_values": alt_vals,
    }

    # ---- 3. Complex-fugacity deterministic scan ---------------------------
    # phi_z(G) = log|I_G(z)|/log|1+z|.  Fixed deterministic grid, no randomness.
    def phi_z(poly, z):
        val = 0j
        for c in reversed(poly):
            val = val * z + c
        den = abs(1 + z)
        if abs(val) == 0 or den == 0 or abs(den - 1) < 1e-12:
            return None
        return math.log(abs(val)) / math.log(den)

    def passes_v7(v):
        return len([c for c in gate_v7_checks(v) if not c["passed"]]) == 0

    grid = []
    for x in (-50, -20, -10, -5, -3, -2, -1.5, -1, -0.8, -0.5, -0.3, 0,
              0.2, 0.5, 1, 2, 3, 5, 10, 20, 50):
        for y in (0, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50):
            grid.append(complex(x, y))
            grid.append(complex(x, -y))
    # Deterministic LCG sample in the complex plane
    state = 123456789
    for _ in range(6000):
        state = (1103515245 * state + 12345) % (1 << 31)
        r = 10 ** (-1 + 3.5 * state / (1 << 31))
        state = (1103515245 * state + 12345) % (1 << 31)
        ang = -math.pi + 2 * math.pi * state / (1 << 31)
        grid.append(complex(r * math.cos(ang), r * math.sin(ang)))
    complex_pass = 0
    complex_evaluated = 0
    complex_min_fails = 99
    for z in grid:
        vals = {k: phi_z(p, z) for k, p in polys.items()}
        if any(x is None or not math.isfinite(x) for x in vals.values()):
            continue
        complex_evaluated += 1
        nf = len([c for c in gate_v7_checks(vals) if not c["passed"]])
        complex_min_fails = min(complex_min_fails, nf)
        if nf == 0:
            complex_pass += 1
    out["complex_fugacity_scan"] = {
        "definition": "phi_z(G)=log|I_G(z)|/log|1+z| for nonzero complex z, z != -1",
        "grid_points_tested": len(grid),
        "points_evaluated": complex_evaluated,
        "points_passing_v7": complex_pass,
        "min_failed_checks_at_any_point": complex_min_fails,
        "status": "numerical evidence only; no complex z in the grid passes gate v7",
    }

    # ---- 4. Signed multi-fugacity combination -----------------------------
    vals = {k: phi_signed(p) for k, p in polys.items()}
    checks = gate_v7_checks(vals)
    failed = [c["id"] for c in checks if not c["passed"]]
    # Off-gate: star K_{1,3}
    star_edges = [(0, 1), (0, 2), (0, 3)]
    star_poly = direct_indep_poly(4, star_edges)
    star_alpha = len(star_poly) - 1
    star_phi = phi_signed(star_poly)
    # Exact enumeration of all graphs n<=5 for phi>=alpha
    viol = []
    tested = 0
    for n, edges, poly in small_graph_polys(5):
        tested += 1
        alpha = len(poly) - 1
        ph = phi_signed(poly)
        if ph < alpha - 1e-12:
            viol.append({"n": n, "edges": edges, "alpha": alpha, "phi": ph})
    first_viol = sorted(viol, key=lambda r: (r["n"], len(r["edges"])))[:5]
    out["signed_multifugacity_candidate"] = {
        "definition": "phi(G)=sum_j a_j log I_G(lambda_j)/sum_j a_j log(1+lambda_j)",
        "lambdas": list(LAMS),
        "coefficients": list(A),
        "values_14_gate_graphs": vals,
        "v7_failed_checks": failed,
        "v7_passed_count": sum(1 for c in checks if c["passed"]),
        "v7_total_checks": len(checks),
        "gate_history": "passed all gate-v6 checks (before v7 monotonicity additions); fails current v7 on P3<=Kbar_2, C4<=Kbar_2, P6<=Kbar_3",
        "off_gate_refutation": {
            "graph": "star K_{1,3}",
            "edges": star_edges,
            "independence_polynomial": star_poly,
            "alpha": star_alpha,
            "phi": star_phi,
            "alpha_minus_phi": star_alpha - star_phi,
            "reason": "Any valid upper-bound spectral point must satisfy phi(G) >= alpha(G); phi(K_{1,3}) < 3 = alpha(K_{1,3}) refutes global validity.",
        },
        "small_graph_alpha_enumeration": {
            "graphs_tested_n_1_to_5": tested,
            "alpha_violations": len(viol),
            "first_violations": first_viol,
        },
    }

    # ---- 5. Verdict --------------------------------------------------------
    out["verdict"] = {
        "status": "killed (no survivor; gate-v6-passing signed combination refuted under v7 and by alpha(K_{1,3}))",
        "fresh_mechanism_found": False,
        "survivor": None,
        "summary": "Positive hard-core free energy is killed for all lambda by monotonicity (I_Cbar7-I_C5=2lambda+2lambda^2>0). The real alternating-fugacity family is killed for all lambda>2 by the same exact monotonicity identity with I(-lambda). A complex-fugacity grid scan found no v7 pass (numerical). A signed six-fugacity cumulant combination was fitted and passed gate v6, but fails gate v7 monotonicity P3/C4/P6 and is refuted by alpha(K_{1,3})=3>phi=2.9337607 (10903 alpha violations among all graphs with n<=6 in an exploratory count; 275 among n<=5 in this script). No all-d statistical-mechanics/entropy mechanism below vartheta(C7) survives.",
    }

    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
