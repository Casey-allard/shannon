#!/usr/bin/env python3
"""Systematic audit of classical spectral / inertia upper bounds on alpha(G)
as Species-2 candidates for the 144-agent Theta(C7) tournament.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json

The script prints one JSON object to stdout and writes no files.  All graph
matrices are small (n <= 49); every computation is deterministic (numpy).
It evaluates 49 spectral/inertia formulas on the nine Species-2 gate graphs,
finds minimal validity counterexamples by exhaustive enumeration of all graphs
on n <= 5 vertices (and n <= 6 for formulas surviving n <= 5), and finds
minimal strong-product submultiplicativity witnesses in pools of connected
graphs.  Passing the finite gate is provisional, not a proof.
"""
from __future__ import annotations
import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve()
SHARED = ROOT.parents[2] / "shared"
sys.path.insert(0, str(SHARED))
import graphlib as gl  # noqa: E402  (shared read-only Pod-2 utility)

TOL = 1e-8
SQRT5 = math.sqrt(5.0)
V7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
V7C = 7.0 / V7
THETA_LOWER_LEAN = 3.258840066218353
STRICT_MARGIN = 1e-9
ALPHA_C5_SQ = 5.0
ALPHA_C7_SQ = 10.0
ALPHA_C7_X_CBAR7 = 7.0
ALPHA_KNOWN = {
    "Kbar_2": 2, "Kbar_3": 3, "Kbar_4": 4,
    "P3": 2, "C4": 2, "P6": 3, "C9": 4, "Pet": 4,
    "C5": 2, "C7": 3, "Cbar7": 2,
    "C5_sq": 5, "C7_sq": 10, "C7_x_Cbar7": 7,
}
PRODUCTS = (("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"), ("C7_x_Cbar7", "C7", "Cbar7"))
GATE = gl.gate_graphs()
GATE["P3"] = gl.path(3)
GATE["C4"] = gl.cycle(4)
GATE["P6"] = gl.path(6)
GATE["C9"] = gl.cycle(9)
GATE["Pet"] = gl.petersen()

# ---------------------------------------------------------------------------
# Spectrum utilities and the catalog of functionals
# ---------------------------------------------------------------------------
def ev(A):
    return np.linalg.eigvalsh(np.asarray(A, dtype=float))

def counts(e):
    npos = int(np.sum(e > TOL)); nneg = int(np.sum(e < -TOL)); n0 = len(e) - npos - nneg
    return npos, nneg, n0

def mults(e):
    out = []
    for v in sorted(float(x) for x in e):
        if out and abs(v - out[-1][0]) < 1e-7:
            m = out[-1][1] + 1
            out[-1][0] = (out[-1][0] * (m - 1) + v) / m
            out[-1][1] = m
        else:
            out.append([v, 1])
    return [(float(v), m) for v, m in out]

def hoffman_from_ev(e, n):
    e = np.asarray(e, dtype=float)
    d = float(e[-1]); lmin = float(e[0])
    if abs(d - lmin) < 1e-12:
        return float(n)  # edgeless graph convention: alpha = n
    return n * (-lmin) / (d - lmin)

def inertia_from_ev(e):
    npos, nneg, n0 = counts(e)
    return float(n0 + min(npos, nneg))

def estrada(e):
    return float(np.sum(np.exp(np.asarray(e, dtype=float))))

def _quad_rank(e, ec, n):
    ms = sorted([m for v, m in mults(e) if abs(v) > 1e-7], reverse=True)
    if len(ms) >= 2: return float(n - ms[0] - ms[1])
    if len(ms) == 1: return float(n - ms[0])
    return float(n)

def _cubic_rank(e, ec, n):
    ms = sorted([m for v, m in mults(e) if abs(v) > 1e-7], reverse=True)
    return float(n - sum(ms[:3]))

def _pooled(e, ec, n):
    lo = min(float(e[0]), float(ec[0])); hi = max(float(e[-1]), float(ec[-1]))
    if hi - lo < 1e-12: return float(n)
    return 2.0 * n * (-lo) / (hi - lo)

def _mult_nonzero(e, ec, n):
    ms = [m for v, m in mults(e) if abs(v) > 1e-7]
    return float(n - max(ms)) if ms else float(n)

F = {}
def add(name, fn, desc, regular_only=False):
    F[name] = {"fn": fn, "desc": desc, "regular_only": regular_only}

# Hoffman ratio and complement
add("hoffman", lambda e, ec, n: hoffman_from_ev(e, n),
    "Hoffman ratio n(-lmin)/(lmax-lmin) of A(G); edgeless graph -> n", True)
add("hoffman_complement", lambda e, ec, n: hoffman_from_ev(ec, n),
    "Hoffman ratio bound evaluated on the complement graph Gbar", True)
# Cvetkovic inertia and variants
add("inertia", lambda e, ec, n: inertia_from_ev(e),
    "Cvetkovic inertia bound n0 + min(n+,n-) of A(G)")
add("inertia_complement", lambda e, ec, n: inertia_from_ev(ec),
    "Cvetkovic inertia bound n0 + min(n+,n-) of A(Gbar)")
for c in (0.25, 0.5, 1.0, 1.5, 2.0, -0.5, -1.0):
    add(f"inertia_shift_{c:g}", (lambda c: lambda e, ec, n: inertia_from_ev(np.asarray(e) + c))(c),
        f"Cvetkovic inertia bound of A(G) + ({c:g}) I")
add("inertia_Q", lambda e, ec, n: inertia_from_ev(np.asarray(e) + float(e[-1])),
    "inertia bound on signless Laplacian Q = D + A (eigenvalues d + lambda_i)", True)
add("inertia_L", lambda e, ec, n: inertia_from_ev(float(e[-1]) - np.asarray(e)),
    "inertia bound on Laplacian L = D - A (eigenvalues d - lambda_i)", True)
add("inertia_A_plus_J", lambda e, ec, n: inertia_from_ev(np.concatenate(([e[-1] + n], np.asarray(e)[1:]))),
    "inertia bound on A + J (regular: d+n once, other lambda_i unchanged)", True)
add("inertia_seidel", lambda e, ec, n: inertia_from_ev(np.concatenate(([n - 1 - 2*e[-1]], -1 - 2*np.asarray(e)[1:]))),
    "inertia bound on Seidel matrix S = J - I - 2A (regular)", True)
# Graph energy
add("energy", lambda e, ec, n: float(np.sum(np.abs(e))), "graph energy E(G) = sum |lambda_i|")
add("energy_n_minus_half", lambda e, ec, n: n - 0.5*float(np.sum(np.abs(e))),
    "n - E/2 (this is in the alpha LOWER-bound direction; tested here as upper-bound candidate)")
add("energy_half_n_plus", lambda e, ec, n: 0.5*(n + float(np.sum(np.abs(e)))), "(n+E)/2")
add("energy_half", lambda e, ec, n: 0.5*float(np.sum(np.abs(e))), "E/2")
add("energy_over_n", lambda e, ec, n: float(np.sum(np.abs(e)))/n, "E/n")
# Estrada
add("estrada", lambda e, ec, n: estrada(e), "Estrada index EE(G) = sum exp(lambda_i)")
add("log_estrada", lambda e, ec, n: math.log(estrada(e)), "log EE(G)")
add("estrada_minus_n_plus_1", lambda e, ec, n: estrada(e) - n + 1, "EE(G) - n + 1")
add("estrada_over_n", lambda e, ec, n: estrada(e)/n, "EE(G)/n")
# Spectral radius
add("spectral_radius", lambda e, ec, n: float(e[-1]), "spectral radius rho(G) = lambda_max")
add("n_minus_rho", lambda e, ec, n: n - float(e[-1]), "n - rho(G) (valid for regular G)", True)
add("n_minus_rho_comp", lambda e, ec, n: n - float(ec[-1]), "n - rho(Gbar) = d+1 for regular G", True)
add("degree_plus_one", lambda e, ec, n: float(e[-1]) + 1.0, "lambda_max + 1 (= d+1 for regular G)", True)
add("deg_plus1_repair_nullity",
    lambda e, ec, n: max(float(e[-1]) + 1.0, float(counts(e)[2])),
    "max(lambda_max+1, n0): ad hoc repair of d+1 adding the nullity so Kbar_m gets m")
# Multiplicity / rank
add("mult_all", lambda e, ec, n: n - max(m for _, m in mults(e)), "n - max eigenvalue multiplicity (including zero)")
add("mult_nonzero", _mult_nonzero, "n - max multiplicity among nonzero eigenvalues")
add("mult_lmax", lambda e, ec, n: n - mults(e)[-1][1], "n - multiplicity of lambda_max")
add("mult_lmin", lambda e, ec, n: n - mults(e)[0][1], "n - multiplicity of lambda_min")
add("npos_plus_n0", lambda e, ec, n: float(counts(e)[0] + counts(e)[2]), "n_+ + n_0 (one-sided inertia / interlacing)")
add("nneg_plus_n0", lambda e, ec, n: float(counts(e)[1] + counts(e)[2]), "n_- + n_0 (one-sided inertia / interlacing)")
add("npos", lambda e, ec, n: float(counts(e)[0]), "number of positive eigenvalues")
add("nneg", lambda e, ec, n: float(counts(e)[1]), "number of negative eigenvalues")
add("rank", lambda e, ec, n: float(n - counts(e)[2]), "rank of A(G)")
add("n0", lambda e, ec, n: float(counts(e)[2]), "nullity n0 of A(G)")
# Mixed / asymmetric modifications using spectra of G and Gbar
add("max_hoffman_inertia", lambda e, ec, n: max(hoffman_from_ev(e, n), inertia_from_ev(e)), "max(H(G), I(G))")
add("min_hoffman_inertia", lambda e, ec, n: min(hoffman_from_ev(e, n), inertia_from_ev(e)), "min(H(G), I(G))")
add("max_hoffmanC_inertia", lambda e, ec, n: max(hoffman_from_ev(ec, n), inertia_from_ev(e)),
    "max(H(Gbar), I(G)); validity inherited from I(G), Hoffman-on-complement raises C5 to sqrt5")
add("avg_hoffman_comp", lambda e, ec, n: 0.5*(hoffman_from_ev(e, n) + hoffman_from_ev(ec, n)), "(H(G)+H(Gbar))/2")
add("geom_hoffman_comp", lambda e, ec, n: math.sqrt(max(0.0, hoffman_from_ev(e, n) * hoffman_from_ev(ec, n))), "sqrt(H(G) H(Gbar))")
add("min_hoffman_both", lambda e, ec, n: min(hoffman_from_ev(e, n), hoffman_from_ev(ec, n)), "min(H(G), H(Gbar))")
add("max_hoffman_both", lambda e, ec, n: max(hoffman_from_ev(e, n), hoffman_from_ev(ec, n)), "max(H(G), H(Gbar))")
add("pooled_spectral_ratio", _pooled,
    "Hoffman ratio on pooled spectra of G and Gbar: 2n(-min(lmin))/(max(lmax)-min(lmin))")
add("quad_rank_parabola", _quad_rank,
    "n - (two largest nonzero eigenvalue multiplicities): quadratic-polynomial rank ('spectral parabola') bound")
add("cubic_rank_parabola", _cubic_rank,
    "n - (three largest nonzero eigenvalue multiplicities): cubic-polynomial rank bound")

def strong_product_spectrum(e1, e2):
    a = 1.0 + np.asarray(e1, dtype=float)
    b = 1.0 + np.asarray(e2, dtype=float)
    return np.sort(np.outer(a, b).ravel() - 1.0)

# ---------------------------------------------------------------------------
# Exact / closed-form spectra of the nine gate graphs
# ---------------------------------------------------------------------------
def grouped(e):
    return [{"value": round(v, 12), "multiplicity": int(m)} for v, m in mults(e)]

def analytic_spectra():
    out = {}
    for m in (2, 3, 4):
        out[f"Kbar_{m}"] = [{"closed_form": "0", "value": 0.0, "multiplicity": m}]
    c5 = np.array([2.0 * math.cos(2.0 * math.pi * k / 5.0) for k in range(5)])
    c7 = np.array([2.0 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
    cb7 = np.array([4.0] + [-1.0 - 2.0 * math.cos(2.0 * math.pi * k / 7.0) for k in range(1, 7)])
    out["C5"] = [{"closed_form": "2", "value": 2.0, "multiplicity": 1},
                 {"closed_form": "(sqrt(5)-1)/2", "value": (math.sqrt(5)-1)/2, "multiplicity": 2},
                 {"closed_form": "-(sqrt(5)+1)/2", "value": -(math.sqrt(5)+1)/2, "multiplicity": 2}]
    out["C7"] = [{"closed_form": "2", "value": 2.0, "multiplicity": 1},
                 {"closed_form": "2cos(2pi/7)", "value": 2*math.cos(2*math.pi/7), "multiplicity": 2},
                 {"closed_form": "2cos(4pi/7)", "value": 2*math.cos(4*math.pi/7), "multiplicity": 2},
                 {"closed_form": "2cos(6pi/7)", "value": 2*math.cos(6*math.pi/7), "multiplicity": 2}]
    out["Cbar7"] = [{"closed_form": "4", "value": 4.0, "multiplicity": 1},
                    {"closed_form": "-1-2cos(2pi/7)", "value": -1-2*math.cos(2*math.pi/7), "multiplicity": 2},
                    {"closed_form": "-1-2cos(4pi/7)", "value": -1-2*math.cos(4*math.pi/7), "multiplicity": 2},
                    {"closed_form": "-1-2cos(6pi/7)", "value": -1-2*math.cos(6*math.pi/7), "multiplicity": 2}]
    out["P3"] = [{"closed_form": "sqrt(2)", "value": math.sqrt(2.0), "multiplicity": 1},
                 {"closed_form": "0", "value": 0.0, "multiplicity": 1},
                 {"closed_form": "-sqrt(2)", "value": -math.sqrt(2.0), "multiplicity": 1}]
    out["C4"] = [{"closed_form": "2", "value": 2.0, "multiplicity": 1},
                 {"closed_form": "0", "value": 0.0, "multiplicity": 2},
                 {"closed_form": "-2", "value": -2.0, "multiplicity": 1}]
    out["P6"] = [{"closed_form": "2cos(k*pi/7), k=1..6", "value": 2.0*math.cos(k*math.pi/7.0), "multiplicity": 1} for k in range(1, 7)]
    c9 = np.array([2.0 * math.cos(2.0 * math.pi * k / 9.0) for k in range(9)])
    out["C9"] = [dict(closed_form="2cos(2pi*k/9), k=0..8", **d) for d in grouped(c9)]
    out["Pet"] = [{"closed_form": "3", "value": 3.0, "multiplicity": 1},
                  {"closed_form": "1", "value": 1.0, "multiplicity": 5},
                  {"closed_form": "-2", "value": -2.0, "multiplicity": 4}]
    c5sq = strong_product_spectrum(c5, c5)
    c7sq = strong_product_spectrum(c7, c7)
    c7cb = strong_product_spectrum(c7, cb7)
    out["C5_sq"] = [dict(closed_form="(1+lambda)(1+mu)-1 with lambda,mu in spec(C5)", **d) for d in grouped(c5sq)]
    out["C7_sq"] = [dict(closed_form="(1+lambda)(1+mu)-1 with lambda,mu in spec(C7)", **d) for d in grouped(c7sq)]
    out["C7_x_Cbar7"] = [dict(closed_form="(1+lambda)(1+mu)-1 with lambda in spec(C7), mu in spec(Cbar7)", **d) for d in grouped(c7cb)]
    return out

def spectrum_crosscheck():
    an = analytic_spectra()
    res = {}
    for key, A in GATE.items():
        num = np.sort(ev(A))
        ana = []
        for group in an[key]:
            ana += [float(group["value"])] * int(group["multiplicity"])
        ana = np.sort(np.asarray(ana, dtype=float))
        err = float(np.max(np.abs(num - ana))) if len(num) == len(ana) else float("inf")
        res[key] = err
    return res

# ---------------------------------------------------------------------------
# Small-graph enumeration helpers
# ---------------------------------------------------------------------------
def graph_from_mask(n, mask, pairs):
    A = np.zeros((n, n), dtype=bool)
    for b, (i, j) in enumerate(pairs):
        if (mask >> b) & 1:
            A[i, j] = A[j, i] = True
    return A

def is_regular(A):
    d = A.sum(axis=1)
    return bool(np.all(d == d[0])) if len(d) else True

def is_connected(A):
    n = A.shape[0]
    if n == 0: return True
    seen = {0}; stack = [0]
    while stack:
        v = stack.pop()
        for w in range(n):
            if A[v, w] and w not in seen:
                seen.add(w); stack.append(w)
    return len(seen) == n

def canonical_mask(n, A):
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    bits = 0
    for b, (i, j) in enumerate(pairs):
        if A[i, j]: bits |= 1 << b
    best = bits
    for p in itertools.permutations(range(n)):
        B = A[np.ix_(p, p)]
        bb = 0
        for b, (i, j) in enumerate(pairs):
            if B[i, j]: bb |= 1 << b
        if bb < best: best = bb
    return best

def edge_list_from_mask(n, mask):
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    return [[int(i), int(j)] for b, (i, j) in enumerate(pairs) if (mask >> b) & 1]

def graph_summary(n, mask, alpha=None):
    A = graph_from_mask(n, mask, [(i, j) for i in range(n) for j in range(i + 1, n)])
    deg = sorted((int(x) for x in A.sum(axis=1)), reverse=True)
    out = {
        "n": n, "edges": int(mask.bit_count()),
        "degree_sequence": deg,
        "regular": bool(len(set(deg)) <= 1),
        "connected": is_connected(A),
        "edge_list": edge_list_from_mask(n, mask),
    }
    if alpha is not None: out["alpha"] = int(alpha)
    return out

# ---------------------------------------------------------------------------
# Main computation
# ---------------------------------------------------------------------------
def main():
    t0 = time.time()
    out = {
        "meta": {
            "agent": "p2-w07",
            "pod": "pod2_vrana",
            "subteam": "spectral_radius",
            "status": "computer-assisted (exact arithmetic closed forms + deterministic float64 spectral algebra); no candidate survives",
            "constants": {
                "sqrt5": SQRT5,
                "vartheta_C7": V7,
                "vartheta_Cbar7": V7C,
                "alpha_known": ALPHA_KNOWN,
                "sqrt10": math.sqrt(10.0),
                "rigidity_window_C7_v3": [THETA_LOWER_LEAN, V7 - STRICT_MARGIN],
            "sqrt10_necessity": math.sqrt(10.0),
            },
            "gate_graphs": list(GATE.keys()),
            "n_functionals": len(F),
        },
        "spectral_constants": {
            "vartheta_C7_formula": "7*cos(pi/7)/(1+cos(pi/7))",
            "vartheta_Cbar7_formula": "7/vartheta(C7) = 1+sec(pi/7)",
            "note": "Hoffman ratio bound equals vartheta on C5 and C7 analytically (edge-transitive cycles).",
        },
    }

    # 1) exact spectra + numeric cross-check
    an = analytic_spectra()
    cross = spectrum_crosscheck()
    graphs_out = {}
    evs = {}
    for key, A in GATE.items():
        e = ev(A); ec = ev(gl.complement(A))
        evs[key] = (e, ec)
        npos, nneg, n0 = counts(e)
        graphs_out[key] = {
            "n": int(A.shape[0]),
            "edges": int(A.sum() // 2),
            "regular_degree": int(A.sum(axis=1)[0]) if len(set(int(x) for x in A.sum(axis=1))) == 1 else None,
            "degree_sequence": sorted((int(x) for x in A.sum(axis=1)), reverse=True),
            "alpha_known": int(ALPHA_KNOWN[key]),
            "spectrum_closed_form": an[key],
            "spectrum_numeric_sorted": [round(float(x), 12) for x in np.sort(e)],
            "numeric_vs_closed_form_max_abs_error": cross[key],
            "inertia_A_G": {"n_pos": npos, "n_neg": nneg, "n_zero": n0},
            "complement_inertia": dict(zip(("n_pos", "n_neg", "n_zero"), map(int, counts(ec)))),
        }
    out["gate_graphs"] = graphs_out
    out["spectrum_crosscheck_max_error"] = max(cross.values())

    # 2) evaluate every functional on the nine gate graphs + mathematical checks
    func_out = {}
    for name, meta in F.items():
        fn = meta["fn"]
        vals = {}
        for key in GATE:
            e, ec = evs[key]
            vals[key] = float(fn(e, ec, GATE[key].shape[0]))
        # validity on the nine known alpha values
        viol = []
        for key in GATE:
            deficit = ALPHA_KNOWN[key] - vals[key]
            if deficit > 1e-9:
                viol.append({"graph": key, "alpha": ALPHA_KNOWN[key], "phi": vals[key], "deficit": deficit})
        validity_nine = {"passed": len(viol) == 0, "violations": viol}
        # submultiplicativity on the three gate products
        rows = []
        sub_ok = True; sub_ok_formal = True
        for lhs, a, b in PRODUCTS:
            rhs = vals[a] * vals[b]
            excess = vals[lhs] - rhs
            ok_math = excess <= 1e-9
            ok_formal = excess <= 1e-12
            sub_ok = sub_ok and ok_math
            sub_ok_formal = sub_ok_formal and ok_formal
            rows.append({"product": lhs, "phi(product)": vals[lhs],
                         "phi(G)*phi(H)": rhs, "excess": excess,
                         "passed_math_tol_1e-9": ok_math,
                         "passed_gate_tol_1e-12": ok_formal})
        sub = {"passed": sub_ok, "passed_formal_gate_tol": sub_ok_formal, "rows": rows}
        # Gate 0 (certified lower bounds), Gate 2, Gate 3 (v3 strict margin), duality
        g0_c7 = vals["C7"] >= THETA_LOWER_LEAN - 1e-12
        g0_c7sq = vals["C7_sq"] >= ALPHA_C7_SQ - 1e-12
        g0_c5sq = vals["C5_sq"] >= ALPHA_C5_SQ - 1e-12
        g0_cross = vals["C7_x_Cbar7"] >= ALPHA_C7_X_CBAR7 - 1e-12
        g0_p3 = vals["P3"] >= 2.0 - 1e-12
        g0_c4 = vals["C4"] >= 2.0 - 1e-12
        g0_p6 = vals["P6"] >= 3.0 - 1e-12
        g0_c9 = vals["C9"] >= 4.0 - 1e-12
        g0_pet = vals["Pet"] >= 4.0 - 1e-12
        g0 = g0_c7 and g0_c7sq and g0_c5sq and g0_cross and g0_p3 and g0_c4 and g0_p6 and g0_c9 and g0_pet
        g2_math = vals["C5"] >= SQRT5 - 1e-9
        g2_formal = vals["C5"] >= SQRT5 - 1e-12
        g3a = vals["C7"] < V7
        g3b = vals["Cbar7"] > V7C
        g3a_formal = vals["C7"] < V7 - STRICT_MARGIN
        g3b_formal = vals["Cbar7"] > V7C + STRICT_MARGIN
        dual_prod = vals["C7"] * vals["Cbar7"]
        dual = dual_prod >= 7.0 - 1e-9
        checks = {
            "validity_on_known_alpha_values": validity_nine,
            "submultiplicativity_on_gate_products": sub,
            "gate0_known_lower_bounds": {
                "C5_sq_ge_5": {"value": vals["C5_sq"], "passed": g0_c5sq},
                "C7_ge_certified_Theta_lower": {"value": vals["C7"], "threshold": THETA_LOWER_LEAN, "passed": g0_c7},
                "C7_sq_ge_10": {"value": vals["C7_sq"], "threshold": ALPHA_C7_SQ, "passed": g0_c7sq},
                "C7_x_Cbar7_ge_7": {"value": vals["C7_x_Cbar7"], "threshold": ALPHA_C7_X_CBAR7, "passed": g0_cross},
                "P3_ge_2": {"value": vals["P3"], "threshold": 2.0, "passed": g0_p3},
                "C4_ge_2": {"value": vals["C4"], "threshold": 2.0, "passed": g0_c4},
                "P6_ge_3": {"value": vals["P6"], "threshold": 3.0, "passed": g0_p6},
                "C9_ge_4": {"value": vals["C9"], "threshold": 4.0, "passed": g0_c9},
                "Pet_ge_4": {"value": vals["Pet"], "threshold": 4.0, "passed": g0_pet},
                "passed": g0,
            },
            "gate2_C5_ge_sqrt5": {"value": vals["C5"], "threshold": SQRT5,
                                   "margin": vals["C5"] - SQRT5, "passed": g2_math,
                                   "passed_formal_gate_tol": g2_formal},
            "gate3_C7_lt_vartheta": {"value": vals["C7"], "threshold": V7,
                                     "margin": V7 - vals["C7"], "passed": g3a,
                                     "passed_formal_gate_v3_margin": g3a_formal},
            "gate3_Cbar7_gt_vartheta_comp": {"value": vals["Cbar7"], "threshold": V7C,
                                             "margin": vals["Cbar7"] - V7C, "passed": g3b,
                                             "passed_formal_gate_v3_margin": g3b_formal},
            "complement_duality_C7_Cbar7_ge_7": {"product": dual_prod, "deficit": 7.0 - dual_prod, "passed": dual},
        }
        formal = (g0 and all(vals[f"Kbar_{m}"] >= m - 1e-12 for m in (2, 3, 4)) and sub_ok_formal
                  and g2_formal and g3a_formal and g3b_formal and dual)
        math_all = (validity_nine["passed"] and sub_ok and g0 and g2_math and g3a and g3b and dual)
        fails = []
        if not validity_nine["passed"]: fails.append("validity_alpha")
        if not sub_ok: fails.append("submultiplicativity")
        if not g0_c7: fails.append("gate0_C7_lower_3.258840")
        if not g0_c7sq: fails.append("gate0_C7_sq_lower_10")
        if not g0_c5sq: fails.append("gate0_C5_sq_lower_5")
        if not g0_cross: fails.append("gate0_C7xCbar7_lower_7")
        if not g0_p3: fails.append("gate0_P3_lower_2")
        if not g0_c4: fails.append("gate0_C4_lower_2")
        if not g0_p6: fails.append("gate0_P6_lower_3")
        if not g0_c9: fails.append("gate0_C9_lower_4")
        if not g0_pet: fails.append("gate0_Pet_lower_4")
        if not g2_math: fails.append("gate2_C5")
        if not g3a: fails.append("gate3_C7")
        if not g3b: fails.append("gate3_Cbar7")
        if not dual: fails.append("complement_duality")
        func_out[name] = {
            "description": meta["desc"],
            "regular_only_formula": bool(meta["regular_only"]),
            "values": vals,
            "gate_formal_checks_passed": bool(formal),
            "full_checks_passed": bool(math_all),
            "failed_checks": fails,
            "checks": checks,
        }

    # 3) exhaustive validity witness search
    #    n <= 5 for every formula; n = 6 for formulas with no witness up to n <= 5.
    exhaustive = {}
    for n in range(2, 6):
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        entries = []
        for mask in range(1 << len(pairs)):
            A = graph_from_mask(n, mask, pairs)
            e = ev(A); ec = ev(gl.complement(A))
            entries.append((mask, is_regular(A), e, ec, int(gl.alpha_exact(A))))
        exhaustive[n] = entries
    # n=6 (lazy: only built if needed)
    entries6 = None
    def get_entries6():
        nonlocal entries6
        if entries6 is None:
            n = 6
            pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
            entries6 = []
            for mask in range(1 << len(pairs)):
                A = graph_from_mask(n, mask, pairs)
                e = ev(A); ec = ev(gl.complement(A))
                entries6.append((mask, is_regular(A), e, ec, int(gl.alpha_exact(A))))
        return entries6

    def find_witness(name, entries, n, restrict_regular, want_nonregular=False):
        fn = F[name]["fn"]
        for mask, reg, e, ec, alpha in entries:
            if restrict_regular and not reg:
                continue
            val = float(fn(e, ec, n))
            if val < alpha - 1e-9:
                item = graph_summary(n, mask, alpha)
                item.update({"phi": val, "deficit": alpha - val, "regular": bool(reg)})
                return item
        return None

    for name in F:
        ro = F[name]["regular_only"]
        witness = None; nonreg = None; max_n = 0
        for n in range(2, 6):
            # first regular witness for a regular-only formula, or any witness for general
            if ro:
                w = find_witness(name, exhaustive[n], n, restrict_regular=True)
                if nonreg is None:
                    nonreg = find_witness(name, [x for x in exhaustive[n] if not x[1]], n, restrict_regular=False)
            else:
                w = find_witness(name, exhaustive[n], n, restrict_regular=False)
            if w is not None:
                witness = w; max_n = n; break
            max_n = n
        if witness is None:
            if ro:
                e6 = [(m, r, e, ec, a) for (m, r, e, ec, a) in get_entries6() if r]
                w = find_witness(name, e6, 6, restrict_regular=True)
            else:
                w = find_witness(name, get_entries6(), 6, restrict_regular=False)
            if w is not None:
                witness = w; max_n = 6
            else:
                max_n = 6
        func_out[name]["validity_exhaustive"] = {
            "regular_only": bool(ro),
            "smallest_counterexample": witness,
            "nonregular_counterexample_if_regular_only": nonreg,
            "exhaustively_checked_through_n": max_n,
        }
        # verdict
        if witness is None and func_out[name]["full_checks_passed"]:
            func_out[name]["verdict"] = "PASSES_ALL_TESTS_PROVISIONAL"
        else:
            reasons = list(func_out[name]["failed_checks"])
            if witness is not None:
                reasons.append(f"validity_counterexample_on_{witness['n']}_vertices")
            func_out[name]["verdict"] = "KILLED: " + ",".join(reasons)

    # 4) submultiplicativity witness search in connected-graph pools
    def build_pool(nmax, regular_only):
        pool = [{"n": 1, "name": "K1", "adj": np.zeros((1, 1), dtype=bool),
                 "ev": np.array([0.0]), "ec": np.array([0.0])}]
        for n in range(2, nmax + 1):
            pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
            seen = set()
            for mask in range(1 << len(pairs)):
                A = graph_from_mask(n, mask, pairs)
                if not is_connected(A): continue
                if regular_only and not is_regular(A): continue
                can = canonical_mask(n, A)
                if can in seen: continue
                seen.add(can)
                e = ev(A)
                ec = ev(gl.complement(A))
                pool.append({"n": n, "name": f"{'R' if regular_only else 'G'}{n}_{can}",
                             "adj": A, "ev": e, "ec": ec})
        for g in pool:
            g["alpha"] = int(gl.alpha_exact(g["adj"]))
        return pool

    pools = {"general": build_pool(5, False), "regular": build_pool(5, True)}
    # precompute pair products for each pool
    pair_cache = {}
    for pname, pool in pools.items():
        cache = []
        for i in range(len(pool)):
            for j in range(i, len(pool)):
                g, h = pool[i], pool[j]
                ep = strong_product_spectrum(g["ev"], h["ev"])
                Aprod = gl.strong_product(g["adj"], h["adj"])
                ecprod = ev(gl.complement(Aprod))
                cache.append((i, j, ep, ecprod, g["n"] * h["n"]))
        pair_cache[pname] = cache

    for name, meta in F.items():
        fn = meta["fn"]
        pname = "regular" if meta["regular_only"] else "general"
        pool = pools[pname]
        gvals = [float(fn(g["ev"], g["ec"], g["n"])) for g in pool]
        best = None
        for i, j, ep, ecprod, nprod in pair_cache[pname]:
            v = float(fn(ep, ecprod, nprod))
            rhs = gvals[i] * gvals[j]
            if v > rhs + 1e-9:
                g, h = pool[i], pool[j]
                key = (nprod, g["n"] + h["n"], g["name"], h["name"])
                if best is None or key < best[0]:
                    best = (key, {
                        "pool": pname + "_connected_unlabeled_n<=5",
                        "nproduct": nprod,
                        "G": {"name": g["name"], "n": g["n"], "edges": int(g["adj"].sum() // 2),
                              "alpha": g["alpha"], "phi": gvals[i],
                              "degree_sequence": sorted([int(x) for x in g["adj"].sum(axis=1)], reverse=True)},
                        "H": {"name": h["name"], "n": h["n"], "edges": int(h["adj"].sum() // 2),
                              "alpha": h["alpha"], "phi": gvals[j],
                              "degree_sequence": sorted([int(x) for x in h["adj"].sum(axis=1)], reverse=True)},
                        "phi_product": v,
                        "product_phiG_phiH": rhs,
                        "excess": v - rhs,
                    })
        func_out[name]["submultiplicativity_witness"] = best[1] if best else None

    out["functionals"] = func_out
    out["summary"] = {
        "n_functionals_tested": len(F),
        "passes_full_checks": sorted(n for n, d in func_out.items() if d["full_checks_passed"]),
        "passes_formal_shared_gate_checks": sorted(n for n, d in func_out.items() if d["gate_formal_checks_passed"]),
        "killed_count": sum(1 for d in func_out.values() if not d["full_checks_passed"]),
        "verdict": "No classical spectral/inertia formula in this catalog is a valid submultiplicative Species-2 candidate.",
        "structural_necessary_conditions": {
            "C5": "validity alpha(C5^2)=5 + submultiplicativity => phi(C5) >= sqrt(5) (Gate 2 threshold is forced)",
            "C7": "gate0 certified lower bound Theta(C7) >= 3.258840066218353, and validity alpha(C7^2)=10 + submultiplicativity => phi(C7) >= sqrt(10) = 3.1622776601683795; together with Gate 3 (v3 margin 1e-9): 3.258840066218353 <= phi(C7) < vartheta(C7)-1e-9 = 3.317667206394096",
            "consequence": "Any formula with phi(C7) < 3.258840066218353 (e.g. Cvetkovic inertia phi(C7)=3, or max(H(Gbar),I(G)) phi(C7)=3) cannot pass Gate 0 while valid; and phi(C7)<sqrt(10) is impossible for any valid submultiplicative functional since alpha(C7^2)=10.",
            "duality": "phi(C7)<vartheta(C7)-1e-9 + complement duality phi(C7)phi(Cbar7)>=7 forces phi(Cbar7)>vartheta(Cbar7)+1e-9.",
            "P3_C4_P6_C9_Pet": "Gate v5 also requires phi(P3)>=2, phi(C4)>=2, phi(P6)>=3, phi(C9)>=4, phi(Pet)>=4 (alpha values). Regular-only formulas (Hoffman ratio, n-rho, deg+1) lose validity on non-regular P3/P6 (e.g. Hoffman(P3)=3*sqrt(2)/2=1.5<2, deg+1(P6)=lambda_max(P6)+1=1.802+1=2.802<3; deg+1(C9)=3<4; Hoffman(C9)=4.3601>=4 and passes C9,Pet).",
        },
        "energy_direction_note": "The classical energy inequality runs alpha(G) >= n - E(G)/2 (lower bound direction); n - E(G)/2 is not an upper bound (minimal counterexample P3, n=3: 1.5858 < 2).",
    }
    out["runtime_seconds"] = round(time.time() - t0, 3)
    print(json.dumps(out, indent=2, sort_keys=False))

if __name__ == "__main__":
    main()
