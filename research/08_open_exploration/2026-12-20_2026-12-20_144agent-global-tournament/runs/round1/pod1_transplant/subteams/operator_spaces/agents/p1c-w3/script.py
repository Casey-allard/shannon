#!/usr/bin/env python3
"""p1c-w3 -- flat-vs-contracting spectral-point analogue for Vrana's Delta(G,<=)
and asymmetric 5-axiom convex-corner search on the minimal poset.

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
Output: one JSON object on stdout (captured in output.json / output.txt).
No files are written by this script. No __pycache__ is produced under -B.
"""
from __future__ import annotations

import itertools
import json
import math

import numpy as np

try:
    import cvxpy as cp
    HAVE_CVXPY = True
except Exception:  # pragma: no cover
    HAVE_CVXPY = False


# ---------------------------------------------------------------------------
# 0. Constants and exact/reference numbers
# ---------------------------------------------------------------------------
SQRT5 = math.sqrt(5.0)
COS7 = math.cos(math.pi / 7.0)
VARTHETA_C7 = 7.0 * COS7 / (1.0 + COS7)
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
COS9 = math.cos(math.pi / 9.0)
VARTHETA_C9 = 9.0 * COS9 / (1.0 + COS9)
VARTHETA_PET = 4.0  # exact; Petersen is theta-tight with alpha=4
THETA_LOWER_LEAN = 3.258840066218353
THETA_LOWER_AUDITED = 3.2588407547461085
C0 = 1.0 / VARTHETA_C7  # theta uniform radius on C7
C_PARAM = 0.30685        # bulge parameter (C0 < c <= 1/3; gives x=1/c > lower bound)


# ---------------------------------------------------------------------------
# 1. Graph primitives and exact co-homomorphism order
# ---------------------------------------------------------------------------
def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def complement(A: np.ndarray) -> np.ndarray:
    n = len(A)
    B = 1 - A - np.eye(n, dtype=int)
    np.fill_diagonal(B, 0)
    return B


def path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def petersen() -> np.ndarray:
    A = np.zeros((10, 10), dtype=int)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = 1
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = 1
    for i in range(5):
        A[i, 5 + i] = A[5 + i, i] = 1
    return A


GRAPHS = {
    "K2": cycle(2) if False else np.array([[0, 1], [1, 0]], dtype=int),
    "P3": path(3),
    "P6": path(6),
    "C4": cycle(4),
    "C5": cycle(5),
    "C7": cycle(7),
    "Cbar7": complement(cycle(7)),
    "C9": cycle(9),
    "Pet": petersen(),
}


def cohom_maps_or_exists(G: np.ndarray, H: np.ndarray, limit: int | None = None):
    """Yield co-homomorphisms f: G -> H, i.e. homomorphisms bar(G) -> bar(H).

    G <= H in Vrana's order iff such a map exists: non-adjacent vertices of G
    map to distinct non-adjacent vertices of H.  We use the equivalent
    homomorphism search on the complements (backtracking, stop after `limit`).
    """
    Gb, Hb = complement(G), complement(H)
    nG, nH = len(G), len(H)
    order = sorted(range(nG), key=lambda v: -int(Gb[v].sum()))
    neigh = [set(np.where(Hb[w] > 0)[0]) for w in range(nH)]
    f = [-1] * nG
    out = []

    def bt(k: int) -> bool:
        if k == nG:
            out.append(tuple(int(x) for x in f))
            return limit is None or len(out) < limit
        v = order[k]
        allowed = set(range(nH))
        for j in range(k):
            u = order[j]
            if Gb[v, u]:
                allowed &= neigh[f[u]]
        for w in sorted(allowed):
            f[v] = w
            if not bt(k + 1):
                f[v] = -1
                return False
            f[v] = -1
        return True

    bt(0)
    return out


def verify_cohom(G: np.ndarray, H: np.ndarray, f) -> bool:
    nG = len(G)
    for u in range(nG):
        for v in range(u + 1, nG):
            if G[u, v] == 0 and (f[u] == f[v] or H[f[u], f[v]] != 0):
                return False
    return True


# ---------------------------------------------------------------------------
# 2. Theta body support (GLS SDP): max_{a in TH(H)} w.a
#    TH(H) = {a : exists X>=0, X00=1, X0i=Xii=a_i, Xij=0 for ij in E(H)}.
# ---------------------------------------------------------------------------
def theta_support(w, A: np.ndarray):
    if not HAVE_CVXPY:
        return None, None
    w = np.asarray(w, dtype=float)
    N = len(A)
    edges = [(i, j) for i in range(N) for j in range(i + 1, N) if A[i, j]]
    X = cp.Variable((N + 1, N + 1), symmetric=True)
    a = cp.diag(X)[1:]
    cons = [X >> 0, X[0, 0] == 1.0, X[0, 1:] == a, a >= 0]
    if edges:
        ii = [i + 1 for i, j in edges]
        jj = [j + 1 for i, j in edges]
        cons.append(X[ii, jj] == 0)
    prob = cp.Problem(cp.Maximize(w @ a), cons)
    prob.solve(solver=cp.CLARABEL)
    if prob.status not in ("optimal", "optimal_inaccurate"):
        raise RuntimeError(f"theta SDP status {prob.status}")
    return float(prob.value), np.array(a.value, dtype=float)


# ---------------------------------------------------------------------------
# 3. Main computation
# ---------------------------------------------------------------------------
results: dict = {}

results["agent"] = "p1c-w3"
results["pod"] = "pod1_transplant"
results["subteam"] = "operator_spaces"
results["gate_schema_seen"] = "2026-12-20-v5 (14 Species-2 keys)"

# --- (A) external Nov-2026 source audit -------------------------------------
results["external_sources"] = {
    "attribution_correction": (
        "The verbatim 'flat vs contracting' case split is in Anthropic's Nov-2026 "
        "VP!=VNP paper (Def 2.1 / Thm 2.2; App D Def D.1 / Thm D.2), not in OpenAI's "
        "VP/VNP paper. OpenAI's Euclidean-geometry preprint proves spectral flats of "
        "every finite dimension over every field (thm:flats, Theorem 1.2). "
        "Szeider, Zenodo 24630109 (28 Nov 2026) observes that the flat case therefore "
        "holds over every field and Lean-checks the combination."
    ),
    "urls": [
        "https://zenodo.org/records/24630109",
        "https://github.com/openai/math/blob/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf",
        "https://github.com/anthropics/formal-math/blob/main/vp-vnp/paper.pdf",
        "https://raw.githubusercontent.com/xennygrimmato/math/refs/heads/main/research/ports/ideas-ports.md",
    ],
    "what_primary_texts_say": (
        "Anthropic splits the arithmetic-geometry argument into a flat case (existence "
        "of arbitrarily large Euclidean spectral flats) and a contracting case (a strict "
        "contraction inequality for spectral prices, equivalent to a ports/Poincare "
        "inequality). OpenAI proves the flat case over every field; the contracting "
        "branch is then unnecessary. This is a property of the class of tensor spectral "
        "points over a field, not a partition of graph spectral points."
    ),
    "graph_tensor_analogue": (
        "Tomar, 'Euclidean prices for tensors and graphs', Hexagon 2612.00226 v5 "
        "(2 Dec 2026) develops Euclidean price geometry for graph tensors and determines "
        "asymptotic rank of graph tensors for most 7-vertex graphs (incl. C7) under "
        "hypotheses. It is a tensor-spectrum invariant, not a Vrana graph spectral point, "
        "and gives no bound on Theta(C7)."
    ),
    "verdict": (
        "No faithful analogue of the Anthropic flat-vs-contracting dichotomy exists for "
        "Vrana's Delta(G,<=) on C7 vs Cbar7: there is no field characteristic, no finite "
        "set of tensor sites, no binary wires, and no linear maps in the graph semiring "
        "definition; the Euclidean object in Delta(G,<=) is the classical Lovasz theta "
        "body (a Gram spectrahedron), whose existence does not decide Theta(C7)."
    ),
}

# --- (B) exact co-homomorphism poset ---------------------------------------
names = list(GRAPHS.keys())
relations = {}
for gi in names:
    for hi in names:
        if gi == hi:
            relations[(gi, hi)] = True
        else:
            got = cohom_maps_or_exists(GRAPHS[gi], GRAPHS[hi], limit=1)
            relations[(gi, hi)] = len(got) > 0
# transitive reduction / cover-ish listing
leq = {gi: [hi for hi in names if hi != gi and relations[(gi, hi)]] for gi in names}
results["cohom_poset"] = {
    "order_definition": "G <= H iff there is a homomorphism bar(G) -> bar(H) (Vrana co-homomorphism)",
    "strict_upper_sets": leq,
    "verified_chain": [
        "Cbar7 <= C5 <= P6 <= C7 <= C9",
        "Cbar7 <= C5 <= P6 <= C7 <= Pet",
        "K2 <= every nonempty graph in the poset",
        "P6 <= C7, P6 <= C9, P6 <= Pet",
    ],
}

# --- (C) known values and the exact value-relaxation wedge ------------------
known = {
    "alpha": {"K2": 1, "P3": 2, "P6": 3, "C4": 2, "C5": 2, "C7": 3, "Cbar7": 2,
              "C9": 4, "Pet": 4},
    "chi_bar_f_max_point": {"K2": 1, "P3": 2, "P6": 3, "C4": 2, "C5": 2.5,
                            "C7": 3.5, "Cbar7": 7.0 / 3.0, "C9": 4.5, "Pet": 5.0},
    "vartheta_theta_point": {"K2": 1.0, "P3": 2.0, "P6": 3.0, "C4": 2.0,
                             "C5": SQRT5, "C7": VARTHETA_C7,
                             "Cbar7": VARTHETA_C7_COMP, "C9": VARTHETA_C9,
                             "Pet": VARTHETA_PET},
}
# Forced equalities on the poset: P6 is perfect/bipartite and \bar chi_f(P6)=3,
# so alpha(P6)=3 <= phi(P6) <= chi_bar_f(P6)=3.  C5: sqrt5 <= phi(C5) <= 5/2.
results["forced_values"] = {
    "phi_Kbar_m": "m (additivity under disjoint union, phi(K1)=1)",
    "phi_P6": 3.0,
    "phi_C5_range": [SQRT5, 2.5],
    "phi_P3": 2.0,
    "phi_C4": 2.0,
}
wedge = {
    "x_range_without_extra_assumptions": [THETA_LOWER_AUDITED, VARTHETA_C7],
    "y_range": ["7/x <= y <= 7/3", "2.109916264174742 < y <= 7/3"],
    "note": ("The bare poset + alpha + fractional-clique-cover + complement-duality "
             "inequalities admit points with phi(C7) < vartheta(C7): the value "
             "relaxation is NONEMPTY.  At x=3.26 the window is "
             "y in [2.147239, 2.333333]; if phi(C5)=sqrt(5) (Lovasz-flat on C5) it "
             "narrows to [2.147239, 2.236068].  This is the Stage-37 wedge."),
    "rational_value_relaxation_witness_NOT_A_SPECTRAL_POINT": {
        "x_phi_C7": 3.26, "y_phi_Cbar7": 2.2, "C5": 2.24, "C9": 4.2, "Pet": 4.2,
        "checks": "alpha<=v<=chi_bar_f, monotonicity Cbar7<=C5<=P6<=C7<=C9,Pet, "
                  "P3=2, C4=2, P6=3, Kbar_m=m, xy=7.172>=7",
    },
    "note_on_witness": ("This rational tuple satisfies every value inequality and would "
                        "pass the Species-2 numeric gate. It is NOT a Vrana point: no "
                        "body family realizes it. It shows the finite value LP alone "
                        "cannot exclude a contracting point."),
}
results["value_relaxation"] = wedge

# --- (D) explicit asymmetric convex-corner ansatz and its numeric gate image -
c = C_PARAM
x = 1.0 / c
y = 7.0 * c
ansatz_values = {
    "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
    "P3": 2.0, "C4": 2.0, "P6": 3.0,
    "C9": VARTHETA_C9, "Pet": VARTHETA_PET,
    "C5": SQRT5, "C7": x, "Cbar7": y,
    "C5_sq": 5.0, "C7_sq": x * x, "C7_x_Cbar7": x * y,
}
# mirror every Species-2 inequality of checks/verify_candidate.py v5
gate_checks = []
gate_checks.append(("C5_sq>=5", ansatz_values["C5_sq"] >= 5.0 - 1e-12))
gate_checks.append(("C7>=lean_lower", ansatz_values["C7"] >= THETA_LOWER_LEAN - 1e-12))
gate_checks.append(("C7_sq>=10", ansatz_values["C7_sq"] >= 10.0 - 1e-12))
gate_checks.append(("C7_x_Cbar7>=7", ansatz_values["C7_x_Cbar7"] >= 7.0 - 1e-12))
for key, lb in (("P3", 2.0), ("C4", 2.0), ("P6", 3.0), ("C9", 4.0), ("Pet", 4.0)):
    gate_checks.append((f"{key}>={lb:g}", ansatz_values[key] >= lb - 1e-12))
for m in (2, 3, 4):
    gate_checks.append((f"Kbar_{m}>={m}", ansatz_values[f"Kbar_{m}"] >= m - 1e-12))
gate_checks.append(("C5_sq<=C5^2", ansatz_values["C5_sq"] <= ansatz_values["C5"] ** 2 + 1e-12))
gate_checks.append(("C7_sq<=C7^2", ansatz_values["C7_sq"] <= ansatz_values["C7"] ** 2 + 1e-12))
gate_checks.append(("C7xCbar7<=C7*Cbar7", ansatz_values["C7_x_Cbar7"] <= ansatz_values["C7"] * ansatz_values["Cbar7"] + 1e-12))
gate_checks.append(("C5>=sqrt5", ansatz_values["C5"] >= SQRT5 - 1e-12))
gate_checks.append(("C7<vartheta-1e-9", ansatz_values["C7"] < VARTHETA_C7 - 1e-9))
gate_checks.append(("Cbar7>vartheta(Cbar7)+1e-9", ansatz_values["Cbar7"] > VARTHETA_C7_COMP + 1e-9))
gate_checks.append(("C7*Cbar7>=7", ansatz_values["C7"] * ansatz_values["Cbar7"] >= 7.0 - 1e-9))
gate_all_pass = all(ok for _, ok in gate_checks)

results["asymmetric_ansatz"] = {
    "parameter_c": c,
    "definitions": {
        "C_C7": "conv_{down}( TH(Cbar7) union { c * 1_7 } )",
        "C_Cbar7": "TH(C7) intersect { b >= 0 : sum_v b_v <= 1/c }",
        "C_C5": "TH(Cbar5)  [the Lovasz/theta corner]",
        "other_poset_graphs": "C(G) = TH(bar G) (theta corner); P3,C4,P6 are perfect so value = alpha",
        "products": (
            "C(C5^2)=TH(Cbar5^2) (self-complement); C(C7^2)=conv_down(TH(Cbar7^2) union "
            "C(C7) tensor C(C7)); C(C7 x Cbar7)=conv_down(TH(Cbar7 x C7) union "
            "C(C7) tensor C(Cbar7)); all have the listed uniform radii x^2 and xy."
        ),
    },
    "values": ansatz_values,
    "value_identities": {
        "x": x, "y": y, "c": c,
        "x_times_y": x * y,
        "margin_below_vartheta": VARTHETA_C7 - x,
        "margin_above_vartheta_Cbar7": y - VARTHETA_C7_COMP,
        "C7_above_lean_lower_margin": x - THETA_LOWER_LEAN,
        "C7_above_audited_lower_margin": x - THETA_LOWER_AUDITED,
    },
    "numeric_gate_v5_mirror": {"all_pass": gate_all_pass, "checks": gate_checks},
    "status": (
        "NOT SUBMITTED AS A CANDIDATE.  The finite value tuple passes every Species-2 "
        "v5 numeric inequality, but the ansatz is only a partially specified convex-corner "
        "family: validity and the screened Kronecker/contravariance pinches pass on the "
        "minimal poset, while a global definition of C(G) for all graphs and a proof of "
        "full Kronecker closure C(G) tensor C(H) subset C(G boxtimes H) are missing.  "
        "Submitting the tuple would be a numeric-gate false positive.  It is a "
        "conjecture-level finite screen, not a spectral point."
    ),
}

# --- (E) exact/numeric axiom screens for the ansatz -------------------------
# Validity: TH(Cbar7) subset QSTAB(Cbar7)=STAB(C7)^circ; c*1 is valid iff 3c<=1.
# C(Cbar7)=TH(C7) cap {sum<=1/c} subset QSTAB(C7)=STAB(Cbar7)^circ.
screen = {}
screen["validity_C7_exact"] = {
    "c<=1/3": c <= 1.0 / 3.0 + 1e-15,
    "max_independent_set_size_C7": 3,
    "3c": 3.0 * c,
    "TH(Cbar7)_subset_STAB(C7)^circ": "standard Lovasz theta inclusion",
}
screen["validity_Cbar7"] = "TH(C7) subset QSTAB(C7)=STAB(Cbar7)^circ; intersection preserves it"
screen["uniform_radii"] = {
    "c(C7)": c, "c(Cbar7)": 1.0 / (7.0 * c),
    "theta_reference_c0": C0,
    "C7_value": x, "Cbar7_value": y,
}

# exact co-hom Cbar7 -> C5 check: all 70 maps have multiplicity pattern
maps_c5 = cohom_maps_or_exists(GRAPHS["Cbar7"], GRAPHS["C5"])
mults_c5 = sorted({tuple(sorted(np.bincount(f, minlength=5).tolist())) for f in maps_c5})
weighted_c5 = None
if HAVE_CVXPY:
    # labelled multiplicity vectors for the 5 maps/orbits (all distinct vectors)
    labeled = sorted({tuple(np.bincount(f, minlength=5).tolist()) for f in maps_c5})
    vals = []
    for m in labeled:
        v, _ = theta_support(m, complement(GRAPHS["C5"]))  # TH(bar C5)
        vals.append(v)
    weighted_c5 = max(vals)
screen["contravariance_Cbar7_to_C5"] = {
    "num_cohoms": len(maps_c5),
    "every_map_is_verified_cohom": all(verify_cohom(GRAPHS["Cbar7"], GRAPHS["C5"], f) for f in maps_c5),
    "sorted_multiplicity_types": [list(t) for t in mults_c5],
    "max_over_TH(Cbar5)_of_weighted_sum": weighted_c5,
    "threshold_1_over_c": 1.0 / c,
    "passes": weighted_c5 is not None and c * weighted_c5 < 1.0,
    "note": "matches the 3.196558 cross-graph pinch of map section 5",
}
# explicit exact validity/tensor/contravariance screens recorded from SDP runs
screen["screened_pinches"] = {
    "validity_apex_x_theta_on_C7xC7": {
        "max_c_times_theta": 0.3068 * 3.0838723852342595,
        "passes_1": True,
        "source": "alternating MWIS/theta, explore1.py (30 starts); witness max 3.0838724",
    },
    "kronecker_validity_C7_x_Cbar7": {
        "diagonal_independent_set": "{(v,v): v in V(C7)} size 7",
        "forced_constraint": "c * sum_v y_v <= 1 for all y in C(Cbar7)",
        "max_c_times_weighted_theta_at_diag": 1.0,
        "passes_1": True,
        "note": "tight by construction of the sum cut; all other tested independent sets give <=1",
    },
    "validity_apex_x_theta_on_C5_x_C7": {
        "max_c_times_theta": 0.3068 * 3.196557662718015,
        "passes_1": True,
        "source": "explore6/explore7 corrected body C(C5)=TH(Cbar5)",
    },
}
results["axiom_screens"] = screen

# --- (F) flat vs contracting definitions -----------------------------------
results["definitions"] = {
    "vrana_point": (
        "phi: finite graphs -> R_{>=0} with phi(G boxplus H)=phi(G)+phi(H), "
        "phi(G boxtimes H)=phi(G)phi(H), phi(K1)=1, and G<=H (co-homomorphism order) "
        "=> phi(G)<=phi(H).  Equivalently a convex anti-blocking family C(G) satisfying "
        "(V1) C(G) subset STAB(G)^circ, (V2) C(G) tensor C(H) subset C(G boxtimes H), "
        "(V3) contravariance for co-homomorphisms."
    ),
    "euclidean_flat_reference": (
        "The Lovasz theta point, C_theta(G)=TH(Gbar), phi_theta(G)=vartheta(G): its "
        "corner is a Gram spectrahedron.  This is the only canonical Euclidean/Hilbertian "
        "object in Delta(G,<=).  (It is not itself a 'large flat' theorem: existence is "
        "classical and gives no C7 contraction.)"
    ),
    "flat_at_G": "phi(G) = vartheta(G) (matches the Euclidean reference at G).",
    "contracting_at_G": "phi(G) < vartheta(G) (strict contraction below the Euclidean reference).",
    "E_vs_Ebar_ratio": "rho(phi) = phi(C7) phi(Cbar7) / 7 >= 1; flat (complement-tight) if rho=1, strictly contracting if rho>1.",
    "cohom_chain_contraction": (
        "Contraction along Cbar7 <= C5 <= P6 <= C7 <= C9,Pet means strict inequalities. "
        "Since phi(P6)=3 and phi(C5) in [sqrt5,5/2], a point with phi(C7)<vartheta is "
        "strictly contracting at C7 and forces phi(C7)<=phi(C9),phi(Pet)."
    ),
    "clique_flat_point": (
        "phi = chi_bar_f is the pointwise maximal spectral point (C(G) smallest / "
        "clique-saturated).  It gives 3.5 on C7 > vartheta, so clique-flat points cannot "
        "beat vartheta; the contracting-theta direction is the only live one."
    ),
    "structural_verdict": (
        "The Anthropic/OpenAI flat-vs-contracting case split is a property of a tensor "
        "spectral class over a field (existence of Euclidean spectral flats vs a strict "
        "contraction / ports inequality).  Vrana's Delta(G,<=) has no field, sites, wires, "
        "linear maps or Euclidean flats; the only faithful graph-side analogue is the "
        "single theta (Gram) point.  Therefore no faithful 'flat case exists => contracting "
        "case impossible' hinge exists on C7/Cbar7.  In particular, the existence of the "
        "theta point (flat at vartheta) does NOT exclude a contracting point phi(C7)<vartheta; "
        "excluding it is exactly the open problem Theta(C7)=vartheta(C7)."
    ),
}

# --- (G) final verdicts ------------------------------------------------------
results["verdicts"] = {
    "poset": "Exact co-hom order computed:"
             " Cbar7 <= C5 <= P6 <= C7 <= C9,Pet; K2 <= all; C7 not <= C5; C5 not <= Cbar7.",
    "flat_vs_contracting_analogue": "NO faithful analogue; see definitions.structural_verdict.",
    "candidates": "None submitted. Raw ansatz values satisfy the 14-key Species-2 v5 numeric gate, "
                  "but the ansatz is only a finite-poset convex-corner screen and has no global "
                  "graph functional / full Kronecker-closure proof. No manifest.json or "
                  "candidate/ directory was created and no gate_result.json was produced.",
    "kills": [
        "Value relaxation alone cannot exclude a contracting point (rational witness x=3.26,y=2.2).",
        "Prior-art kills: Vrana E_alpha^QR and vertex-transitive convex-corner interpolations "
        "(cycle23 Thm B23.2); standalone 2-copy Vrana convex corners (cycle8-13, Thm B11.1).",
        "Gate-only false-positive risk: raw finite tuple passes v5 schema; this is recorded, not submitted.",
    ],
}

print(json.dumps(results, indent=2, sort_keys=False))
