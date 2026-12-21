#!/usr/bin/env python3
"""p2-w01 / subteam twisted_tensor: non-standard tensor/algebraic composition rules
on anti-blocking convex corners C(G) subset R_+^{V(G)}.

All computations are deterministic and self-contained (numpy/scipy only for the
exact matching-style integer programs used as alpha / weighted-alpha oracles).
The script prints one JSON object with the exact reported output; capture via

  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json

Conventions
-----------
* A convex corner is a compact convex down-closed set A subset R_+^V with
  nonempty interior; its antiblocker is A^* = {y >= 0 : <x,y> <= 1 for all x in A}.
* Vrana's tensor product A (x) B is the smallest convex corner on V x W
  containing {a (x) b : a in A, b in B}, where (a (x) b)_{(i,j)} = a_i b_j.
* The functional attached to a corner A on a vertex-transitive graph is
  phi(A) = 1 / max_{x in A} (prod_v x_v)^{1/|V|}.
* The Vrana (C1)-(C4) corner axioms are quoted with the map:
  (C1) C(K1)=[0,1];
  (C2) C(G)(x)C(H) subset C(G boxtimes H) subset (C(G)^* (x) C(H)^*)^*;
  (C3) C(G sqcup H)=C(G) (+) C(H);
  (C4) phi: Hbar -> Gbar homomorphism => phi^*(C(G)) subset C(H).
"""
from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

HERE = Path(__file__).resolve().parent

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------
SQRT5 = math.sqrt(5.0)
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_CBAR7 = 7.0 / THETA_C7
THETA_C9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
THETA_LOWER_LEAN = 3.258840066218353
ALPHA_C5_SQ = 5.0
ALPHA_C7_SQ = 10.0
ALPHA_C7_X_CBAR7 = 7.0
ALPHA_NEW_GRAPHS = {"P3": 2.0, "C4": 2.0, "P6": 3.0, "C9": 4.0, "Pet": 4.0}
STRICT_MARGIN = 1e-9

# theta-budget uniform-ray radii
C5_T = 1.0 / SQRT5
C7_T = 1.0 / THETA_C7
CB7_T = 1.0 / THETA_CBAR7

# rational window radii used by DIAGTWIST / BUDGETRAY
PHI5_W = 56.0 / 25.0       # 2.24
PHI7_W = 33.0 / 10.0       # 3.30
PHIB_W = 213.0 / 100.0     # 2.13
C5_W = 1.0 / PHI5_W        # 25/56
C7_W = 1.0 / PHI7_W        # 10/33
CB7_W = 1.0 / PHIB_W       # 100/213


# ---------------------------------------------------------------------------
# Self-contained graph utilities (copied from the read-only shared graphlib)
# ---------------------------------------------------------------------------
def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True
        A[i, (i - 1) % n] = True
    return A


def complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def empty_graph(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=bool)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    Aa = A | np.eye(n, dtype=bool)
    Bb = B | np.eye(m, dtype=bool)
    M = np.kron(Aa, Bb)
    np.fill_diagonal(M, False)
    return M


def path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def petersen() -> np.ndarray:
    """Petersen graph: outer 5-cycle a_i, inner star b_i, spokes a_i~b_i."""
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A


def edge_list(A: np.ndarray) -> list[tuple[int, int]]:
    n = A.shape[0]
    return [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]


def gate_graphs() -> dict[str, np.ndarray]:
    C5 = cycle(5)
    C7 = cycle(7)
    C7b = complement(C7)
    return {
        "Kbar_2": empty_graph(2),
        "Kbar_3": empty_graph(3),
        "Kbar_4": empty_graph(4),
        "C5": C5,
        "C7": C7,
        "Cbar7": C7b,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, C7b),
        "P3": path(3),
        "C4": cycle(4),
        "P6": path(6),
        "C9": cycle(9),
        "Pet": petersen(),
    }


def is_independent(A: np.ndarray, verts: list[int]) -> bool:
    for a in range(len(verts)):
        for b in range(a + 1, len(verts)):
            if A[verts[a], verts[b]]:
                return False
    return True


def is_clique(A: np.ndarray, verts: list[int]) -> bool:
    for a in range(len(verts)):
        for b in range(a + 1, len(verts)):
            if not A[verts[a], verts[b]]:
                return False
    return True


def _independent_constraints(A: np.ndarray):
    edges = edge_list(A)
    n = A.shape[0]
    if edges:
        rows = np.zeros((len(edges), n), dtype=float)
        for r, (i, j) in enumerate(edges):
            rows[r, i] = 1.0
            rows[r, j] = 1.0
        return LinearConstraint(rows, -np.inf, 1.0)
    return None


def alpha_milp(A: np.ndarray) -> int:
    n = A.shape[0]
    cons = _independent_constraints(A)
    constraints = [cons] if cons is not None else []
    res = milp(
        c=-np.ones(n),
        constraints=constraints,
        integrality=np.ones(n),
        bounds=Bounds(0.0, 1.0),
    )
    if not res.success:
        raise RuntimeError(f"alpha MILP failed: {res.message}")
    return int(round(-res.fun))


def max_weight_independent_milp(A: np.ndarray, w: np.ndarray) -> tuple[float, list[int]]:
    n = A.shape[0]
    cons = _independent_constraints(A)
    constraints = [cons] if cons is not None else []
    res = milp(
        c=-np.asarray(w, dtype=float),
        constraints=constraints,
        integrality=np.ones(n),
        bounds=Bounds(0.0, 1.0),
    )
    if not res.success:
        raise RuntimeError(f"weighted MIS MILP failed: {res.message}")
    x = [int(round(v)) for v in res.x]
    return float(-res.fun), [i for i, v in enumerate(x) if v]


# ---------------------------------------------------------------------------
# Local Species-2 gate replica (same thresholds as checks/verify_candidate.py)
# ---------------------------------------------------------------------------
def local_gate(values: dict[str, float]) -> dict:
    checks: list[tuple[str, bool]] = []
    # gate v5: known lower bounds
    checks.append(("gate0.known_lower_bound.C5_sq", values["C5_sq"] >= ALPHA_C5_SQ - 1e-12))
    checks.append(("gate0.known_lower_bound.C7", values["C7"] >= THETA_LOWER_LEAN - 1e-12))
    checks.append(("gate0.known_lower_bound.C7_sq", values["C7_sq"] >= ALPHA_C7_SQ - 1e-12))
    checks.append(("gate0.known_lower_bound.C7_x_Cbar7", values["C7_x_Cbar7"] >= ALPHA_C7_X_CBAR7 - 1e-12))
    for key, alpha_lb in (
        ("P3", ALPHA_NEW_GRAPHS["P3"]),
        ("C4", ALPHA_NEW_GRAPHS["C4"]),
        ("P6", ALPHA_NEW_GRAPHS["P6"]),
        ("C9", ALPHA_NEW_GRAPHS["C9"]),
        ("Pet", ALPHA_NEW_GRAPHS["Pet"]),
    ):
        checks.append((f"gate0.known_lower_bound.{key}", values[key] >= alpha_lb - 1e-12))
    for m in (2, 3, 4):
        checks.append((f"gate1.validity.Kbar_{m}", values[f"Kbar_{m}"] >= m - 1e-12))
    for lhs, a, b in (
        ("C5_sq", "C5", "C5"),
        ("C7_sq", "C7", "C7"),
        ("C7_x_Cbar7", "C7", "Cbar7"),
    ):
        checks.append((f"gate1.submultiplicative.{lhs}", values[lhs] <= values[a] * values[b] + 1e-12))
    checks.append(("gate2.C5", values["C5"] >= SQRT5 - 1e-12))
    checks.append(("gate3.C7_below_vartheta", values["C7"] < THETA_C7 - STRICT_MARGIN))
    checks.append(("gate3.Cbar7_above_vartheta", values["Cbar7"] > THETA_CBAR7 + STRICT_MARGIN))
    checks.append(("complement_duality.C7_Cbar7", values["C7"] * values["Cbar7"] >= 7.0 - 1e-9))
    return {
        "passed": all(ok for _, ok in checks),
        "failed_checks": [name for name, ok in checks if not ok],
        "gate_version_target": "2026-12-20-v5",
    }


# ---------------------------------------------------------------------------
# Exact rational helper
# ---------------------------------------------------------------------------
def F(*pairs):
    """F(3,10, 1,5) -> [3/10, 1/5] as exact Fractions."""
    return [Fraction(pairs[i], pairs[i + 1]) for i in range(0, len(pairs), 2)]


def fstr(xs):
    return [str(x) for x in xs]


# ---------------------------------------------------------------------------
# Gate graph invariants and explicit maximum independent sets
# ---------------------------------------------------------------------------
def invariants_section() -> dict:
    G = gate_graphs()
    # explicit independent sets found by exact search and re-verified here
    C5, C7 = cycle(5), cycle(7)
    C5sq = strong_product(C5, C5)
    C7sq = strong_product(C7, C7)
    C7b = complement(C7)
    C7xCb = strong_product(C7, C7b)

    c5sq_set_pairs = [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]
    c7sq_set_pairs = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
    c7xcb_set_pairs = [(i, i) for i in range(7)]

    sets = {
        "C5_sq": [5 * i + j for i, j in c5sq_set_pairs],
        "C7_sq": [7 * i + j for i, j in c7sq_set_pairs],
        "C7_x_Cbar7": [7 * i + j for i, j in c7xcb_set_pairs],
    }
    assert is_independent(C5sq, sets["C5_sq"])
    assert is_independent(C7sq, sets["C7_sq"])
    assert is_independent(C7xCb, sets["C7_x_Cbar7"])

    info = {}
    for name, A in G.items():
        info[name] = {
            "n": int(A.shape[0]),
            "edges": int(A.sum() // 2),
            "alpha": alpha_milp(A),
        }
    assert info["C5_sq"]["alpha"] == 5 and len(sets["C5_sq"]) == 5
    assert info["C7_sq"]["alpha"] == 10 and len(sets["C7_sq"]) == 10
    assert info["C7_x_Cbar7"]["alpha"] == 7 and len(sets["C7_x_Cbar7"]) == 7
    assert info["P3"]["alpha"] == 2
    assert info["C4"]["alpha"] == 2
    assert info["P6"]["alpha"] == 3
    assert info["C9"]["alpha"] == 4
    assert info["Pet"]["alpha"] == 4

    return {
        "graphs": info,
        "theta_reference_values": {
            "C7": THETA_C7,
            "Cbar7": THETA_CBAR7,
            "C9": THETA_C9,
            "Pet": 4.0,
            "Pet_eigenvalues": [-2.0, 1.0, 3.0],
            "Pet_hoffman_theta": 10.0 * 2.0 / (3.0 + 2.0),
        },
        "explicit_max_independent_sets": {
            "C5_sq": {
                "pairs": [list(p) for p in c5sq_set_pairs],
                "flat_indices": sets["C5_sq"],
            },
            "C7_sq": {
                "pairs": [list(p) for p in c7sq_set_pairs],
                "flat_indices": sets["C7_sq"],
            },
            "C7_x_Cbar7": {
                "pairs": [list(p) for p in c7xcb_set_pairs],
                "flat_indices": sets["C7_x_Cbar7"],
            },
        },
    }


# ---------------------------------------------------------------------------
# Theta-budget model: values and product validity masses
# ---------------------------------------------------------------------------
def theta_budget_section() -> dict:
    G = gate_graphs()
    inv = invariants_section()
    masses = {
        "C5_sq": inv["graphs"]["C5_sq"]["alpha"] * C5_T * C5_T,
        "C7_sq": inv["graphs"]["C7_sq"]["alpha"] * C7_T * C7_T,
        "C7_x_Cbar7": inv["graphs"]["C7_x_Cbar7"]["alpha"] * C7_T * CB7_T,
    }
    return {
        "radii": {"C5": C5_T, "C7": C7_T, "Cbar7": CB7_T},
        "base_values": {
            "Kbar_2": 2.0,
            "Kbar_3": 3.0,
            "Kbar_4": 4.0,
            "C5": SQRT5,
            "C7": THETA_C7,
            "Cbar7": THETA_CBAR7,
        },
        "kronecker_uniform_mass_on_max_independent_set": masses,
        "kronecker_valid_on_products": all(v <= 1.0 + 1e-12 for v in masses.values()),
        "note": (
            "Kronecker images of theta-budget rays are exactly the theta-corner "
            "products; all three masses are <= 1 (C5^2 and C7 x Cbar7 saturate at 1)."
        ),
    }


# ---------------------------------------------------------------------------
# Rule checks and structural witnesses
# ---------------------------------------------------------------------------
def rule_checks_section() -> dict:
    checks: dict[str, dict] = {}

    # ---------------- Kronecker ----------------
    checks["kronecker"] = {
        "formula": "(b (x) c)_{(i,j)} = b_i c_j",
        "positive_orthant_closed": True,
        "bilinear": True,
        "homogeneous_degree_1": True,
        "commutative": True,
        "associative": True,
        "pinned_perfect_corner_compatible": True,
        "pinned_argument": (
            "Delta_n (x) Delta_m = Delta_nm = C(Kbar_n boxtimes Kbar_m); "
            "e_(i,j) = e_i (x) e_j, so every extreme point of the pinned simplex is generated."
        ),
        "theta_budget_tensor_closed_on_gate_products": True,
        "stable_set_corner_failure": {
            "graph": "C5 boxtimes C5",
            "base_corner": "C(C5)=STAB(C5)deg (the alpha corner, largest valid corner)",
            "b": ["1/2", "1/2", "1/2", "1/2", "1/2"],
            "c": ["1/2", "1/2", "1/2", "1/2", "1/2"],
            "Kronecker_image": "uniform 1/4 on 25 vertices",
            "mass_on_independent_5_set": 1.25,
            "reason": "1.25 > 1 violates STAB(C5^2)deg; the largest valid corner is not tensor-closed",
        },
        "verdict": (
            "The standard Vrana tensor product. It is the unique rule in this sweep that is "
            "positive, bilinear, associative, commutative and compatible with the pinned "
            "perfect-graph simplices. It yields exact multiplicativity phi(G boxtimes H)="
            "phi(G)phi(H); with theta corners it reproduces vartheta (Gate 3 strictness fails, "
            "no asymmetry); with stable-set corners it violates validity on C5^2; with uniform-ray "
            "theta-budget corners it passes the nine numeric checks only because C3/P3 is ignored."
        ),
    }

    # ---------------- Diagonal / Hadamard ----------------
    checks["diagonal_hadamard"] = {
        "formula": (
            "T_diag(b,c)_{(i,j)} = b_i c_i if i = j (same indexed vertex set Z_n), "
            "and 0 for i != j; equivalently the diagonal embedding delta: V -> V x V."
        ),
        "positive_orthant_closed": True,
        "bilinear": True,
        "homogeneous_degree_1": True,
        "commutative": True,
        "associative": "coassociative as a diagonal map, but not composable as a corner rule on triples",
        "pinned_perfect_corner_compatible": False,
        "smallest_falsifying_witness": {
            "graph": "Kbar_2 boxtimes Kbar_2 = Kbar_4 (perfect, so C(Kbar_4)=Delta_4 is pinned)",
            "b": ["1", "0"],
            "c": ["0", "1"],
            "T_diag(b,c)": "0 (the support is only the diagonal)",
            "missing_forced_extreme_point": "e_(0,1) = (0,1,0,0) in Delta_4",
            "reason": (
                "All generated vectors are supported on {(0,0),(1,1)}, so their convex hull is "
                "not Delta_4 and has empty interior in R^4; phi on products is +infinity "
                "(max geometric mean is 0), so no finite corner functional exists."
            ),
        },
        "verdict": "killed: non-surjective, no interior, violates the pinned simplex on Kbar_4.",
    }

    # ---------------- Symmetric lift ----------------
    checks["symmetric_lift"] = {
        "formula": (
            "T_sym(b,c)_{(i,j)} = (b_i c_j + b_j c_i)/2 for V(G)=V(H)=Z_n "
            "(symmetric average of b (x) c and c (x) b)."
        ),
        "positive_orthant_closed": True,
        "bilinear": True,
        "homogeneous_degree_1": True,
        "commutative": True,
        "associative": False,
        "associativity_note": (
            "Iteration T_sym(T_sym(b,c),d) is not defined: the first argument is indexed by "
            "Z_n x Z_n and the second by Z_n; there is no canonical identification of V x V with V."
        ),
        "pinned_perfect_corner_compatible": False,
        "smallest_falsifying_witness": {
            "graph": "Kbar_2 boxtimes Kbar_2 = Kbar_4",
            "fact": (
                "Every vector in the convex hull of {T_sym(b,c): b,c in Delta_2} satisfies "
                "v_(0,1)=v_(1,0); hence e_(0,1) is not in the generated corner."
            ),
            "entropy_consequence": {
                "distribution": "delta on a single vertex (0,1)",
                "F_from_generated_corner_bits": 1.0,
                "F_required_by_support_localisation_and_perfectness_bits": 0.0,
                "max_coordinate_generated": "1/2",
                "gap_bits": 1.0,
            },
        },
        "theta_budget_rays": (
            "On equal uniform rays T_sym(c1,c1)=c^2 1 = T_kron(c1,c1); on the cross product "
            "T_sym(c7 1, cb7 1) = c7 cb7 1. Hence on the theta-budget ray model it numerically "
            "reproduces Kronecker (same nine values), while failing pinned perfect corners and "
            "triple composability."
        ),
        "verdict": "killed: not composable on triples and misses pinned extreme points of Kbar_4.",
    }

    # ---------------- Exterior / skew ----------------
    b = F(3, 10, 3, 10, 1, 5, 1, 10, 1, 10)
    c = F(1, 10, 3, 10, 3, 10, 1, 5, 1, 10)
    assert sum(b) == 1 and sum(c) == 1 and all(x >= 0 for x in b + c)
    ext10 = (b[1] * c[0] - b[0] * c[1]) / 2
    assert ext10 == Fraction(-3, 100)
    checks["exterior_skew_lift"] = {
        "formula": "(b wedge c)_{(i,j)} = (b_i c_j - b_j c_i)/2 for V(G)=V(H)=Z_n",
        "positive_orthant_closed": False,
        "bilinear": True,
        "homogeneous_degree_1": True,
        "commutative": False,
        "associativity_note": (
            "The exterior algebra product is associative on Lambda^*, but b wedge c is a "
            "bivector in Lambda^2, not a vector in R_+^{V x V}; iteration produces Lambda^3 "
            "and loses the vertex-indexed corner type."
        ),
        "smallest_falsifying_witness": {
            "graph": "C5 boxtimes C5 (b,c in Delta_5, interior-ish full support)",
            "b": fstr(b),
            "c": fstr(c),
            "entry_(1,0)": str(ext10),
            "reason": "strictly negative coordinate; the image leaves the nonnegative orthant",
        },
        "verdict": "killed by positivity on the first interior pair; also not an associative corner rule.",
    }

    # ---------------- Z2 super / Koszul sign ----------------
    checks["z2_super_sign"] = {
        "formula": (
            "T(b,c)_{(i,j)} = (-1)^{p_i q_j} b_i c_j with arbitrary parity labels p_i,q_j in {0,1} "
            "(Koszul/super sign rule for concentrated odd elements)."
        ),
        "positive_orthant_closed": False,
        "bilinear": True,
        "homogeneous_degree_1": True,
        "commutative": "graded-commutative (ordinary commutativity fails when a sign -1 appears)",
        "associative": "yes as a Z2-graded tensor product on homogeneous parity classes",
        "smallest_falsifying_witness": {
            "graph": "C5 boxtimes C5",
            "parities": "p = q = (0,1,0,1,0)",
            "b": ["1/5", "1/5", "1/5", "1/5", "1/5"],
            "c": ["1/5", "1/5", "1/5", "1/5", "1/5"],
            "entry_(1,1)": "-1/25",
            "reason": (
                "Every corner has an interior full-support point; the Koszul sign on two odd "
                "vertices produces a negative coordinate. Restricting to parity-0 vectors kills "
                "the twist and returns the plain Kronecker product."
            ),
        },
        "verdict": "killed: a signed super tensor product cannot land in R_+^{V x V} for full-support corners.",
    }

    # ---------------- Cocycle twists ----------------
    checks["cocycle_twist"] = {
        "positive_real_cocycles": {
            "formula": "omega(i,j) b_i c_j with omega(i,j) > 0",
            "fact": (
                "R_{>0} is uniquely divisible (a Q-vector space), so H^2(G, R_{>0}) = 0 for every "
                "finite group G: every positive 2-cocycle is a coboundary omega(i,j)=g(i+j)/(g(i)g(j))."
            ),
            "gauge_equivalence": (
                "For rank-one omega(i,j)=u_i v_j, T_omega(b,c)=(u o b) (x) (v o c). A consistent "
                "gauge rescaling of the whole corner family is an isomorphism of the tensor-corner "
                "structure; on a vertex-transitive graph Aut-invariance (C4) forces u to be constant, "
                "so the twist is trivial. Non-constant gauges shift phi(G) only by 1/geom(u)."
            ),
            "verdict": "positive twists are pure gauge and cannot create a new spectral point.",
        },
        "cyclic_phase_cocycle": {
            "formula": "omega(i,j) = zeta^{ij}, zeta = exp(2 pi i / n), on Z_n",
            "positive_orthant_closed": False,
            "real_valued": False,
            "smallest_falsifying_witness": {
                "graph": "C7 boxtimes C7",
                "entry_(2,2)": "zeta^4 / 49 = (cos(8 pi/7) + i sin(8 pi/7))/49",
                "cos_8pi_over_7": math.cos(8.0 * math.pi / 7.0),
                "reason": "Re(entry) < 0 and Im(entry) != 0; the image is neither real nor nonnegative.",
            },
            "verdict": "killed by positivity/realness; a sign cocycle is also killed by the Z2 witness above.",
        },
        "verdict": (
            "No positive cocycle twist breaks symmetry beyond a gauge rescaling; signed/phase "
            "cocycles leave the positive orthant."
        ),
    }

    # ---------------- Homogeneous means ----------------
    def mean_entry(
        formula: str,
        commutative,
        associative,
        assoc_witness: dict,
        extra=None,
        equal_input_factor: float = 1.0,
    ) -> dict:
        f = float(equal_input_factor)
        pinned_entry = 0.5 * f
        d = {
            "formula": formula,
            "positive_orthant_closed": True,
            "bilinear": False,
            "homogeneous_degree_1": True,
            "commutative": commutative,
            "associative": associative,
            "associativity_witness": assoc_witness,
            "pinned_perfect_corner_compatible": False,
            "pinned_smallest_falsifying_witness": {
                "graph": "Kbar_2 boxtimes Kbar_2 = Kbar_4",
                "b": ["1/2", "1/2"],
                "c": ["1/2", "1/2"],
                "T(b,c)": [repr(pinned_entry)] * 4,
                "independent_set": "all four vertices (Kbar_4 is edgeless)",
                "mass": 4.0 * pinned_entry,
                "required": "<= 1 for membership in Delta_4",
            },
            "theta_budget_validity_kill": {
                "C5_sq": {
                    "mass_on_explicit_independent_5_set": 5.0 * f * C5_T,
                    "limit": 1.0,
                },
                "C7_sq": {
                    "mass_on_explicit_independent_10_set": 10.0 * f * C7_T,
                    "limit": 1.0,
                },
                "C7_x_Cbar7": {
                    "mass_on_explicit_independent_7_set": 7.0 * f * math.sqrt(C7_T * CB7_T),
                    "limit": 1.0,
                },
            },
            "general_validity_kill": (
                "For any spectral corner on C7, Aut-invariance and concavity of the geometric mean "
                "give c*1 in C(C7) with c = 1/phi(C7). Gate 3 needs phi(C7) < vartheta(C7), hence "
                "c > 1/vartheta(C7) = 0.301417...; a homogeneous mean rule has T(c1,c1)=c1_{49}, "
                "whose mass on an independent 10-set of C7^2 is 10c > 3.014 > 1. So validity on "
                "C7^2 is impossible."
            ),
            "verdict": (
                "killed by validity on Kbar_4 and on C7^2 (exact witnesses); the nine-graph "
                "submultiplicativity checks alone pass because the rule makes products too small "
                "(phi(C7^2)=phi(C7)<phi(C7)^2)."
            ),
        }
        if extra:
            d.update(extra)
        return d

    checks["geometric_mean"] = mean_entry(
        "T_alpha(b,c)_{(i,j)} = b_i^alpha c_j^(1-alpha), 0<alpha<1; gate instance alpha=1/2",
        commutative="only at alpha=1/2",
        associative=False,
        assoc_witness={
            "alpha": "1/2",
            "scalars_b_c_d": [4, 2, 1],
            "T_alpha(T_alpha(4,2),1)": "2^(3/4) = 1.681792830507429",
            "T_alpha(4,T_alpha(2,1))": "2^(5/4) = 2.378414230005442",
            "explanation": "exponents are (alpha^2, alpha(1-alpha), 1-alpha) vs (alpha, alpha(1-alpha), (1-alpha)^2)",
        },
        extra={
            "gate_instance_values": {
                "C5_sq": SQRT5,
                "C7_sq": THETA_C7,
                "C7_x_Cbar7": math.sqrt(THETA_C7 * THETA_CBAR7),
            },
            "gate_instance_failed_checks": [
                "gate3.C7_below_vartheta",
                "gate3.Cbar7_above_vartheta",
            ],
        },
    )

    checks["power_mean"] = mean_entry(
        "T_{p,alpha}(b,c)_{(i,j)} = (alpha b_i^p + (1-alpha) c_j^p)^(1/p), p>0, 0<=alpha<=1; gate instance p=2, alpha=1/2",
        commutative="only at alpha=1/2",
        associative=False,
        assoc_witness={
            "p": 2,
            "alpha": "1/2",
            "scalars_b_c_d": [4, 2, 1],
            "left": "sqrt((10+1)/2) = sqrt(11/2) = 2.345207879911715",
            "right": "sqrt((16+5/2)/2) = sqrt(37/4) = 3.0413812651491097",
        },
    )

    checks["min_plus"] = mean_entry(
        "T(b,c)_{(i,j)} = min(b_i, c_j)",
        commutative=True,
        associative=True,
        assoc_witness={"note": "min(min(b_i,c_j),d_k)=min(b_i,c_j,d_k) under the canonical flattening"},
    )
    checks["max_plus"] = mean_entry(
        "T(b,c)_{(i,j)} = max(b_i, c_j)",
        commutative=True,
        associative=True,
        assoc_witness={"note": "max(max(b_i,c_j),d_k)=max(b_i,c_j,d_k) under the canonical flattening"},
    )
    checks["harmonic_mean"] = mean_entry(
        "T(b,c)_{(i,j)} = 2 b_i c_j / (b_i + c_j)",
        commutative=True,
        associative=False,
        assoc_witness={
            "scalars_b_c_d": [4, 2, 1],
            "left": "H(H(4,2),1) = H(8/3,1) = 16/11 = 1.4545454545454546",
            "right": "H(4,H(2,1)) = H(4,4/3) = 2",
        },
    )
    checks["arithmetic_sum"] = mean_entry(
        "T(b,c)_{(i,j)} = b_i + c_j",
        commutative=True,
        associative=True,
        assoc_witness={
            "note": "(b_i+c_j)+d_k = b_i+(c_j+d_k)",
            "homogeneous_degree_1": False,
            "extra_witness": "T(c1,c1)=2c1; on Kbar_2 with c=1/2 this gives the all-ones vector of mass 4 > 1",
        },
        equal_input_factor=2.0,
    )
    checks["arithmetic_sum"]["homogeneous_degree_1"] = False

    # ---------------- Positive diagonal twists ----------------
    checks["positive_diagonal_twist"] = {
        "formula": "T_omega(b,c)_{(i,j)} = omega_{ij} b_i c_j with omega_{ij} > 0",
        "positive_orthant_closed": True,
        "bilinear": True,
        "homogeneous_degree_1": True,
        "commutative": "iff omega_{ij}=omega_{ji}",
        "associative": (
            "iff (i,j) indices form a group grading and omega satisfies the 2-cocycle identity "
            "omega(i,j)omega(i+j,k)=omega(j,k)omega(i,j+k); for a general matrix omega it fails."
        ),
        "pinned_perfect_corner_condition": (
            "For Kbar_n boxtimes Kbar_m = Kbar_nm the corner is pinned to Delta_nm. A bilinear "
            "diagonal twist maps Delta_n x Delta_m into Delta_nm iff max_{i,j} omega_{ij} <= 1: "
            "sum_{ij} omega_{ij} b_i c_j <= 1 for all probability b,c iff max omega <= 1."
        ),
        "uniform_ray_model_formula": (
            "On uniform rays c_G 1, c_H 1 the rule corner is conv(0, c_G c_H omega) so "
            "phi_twisted(G boxtimes H) = phi(G)phi(H)/geom(omega). With max omega <= 1, "
            "submultiplicativity (phi_twisted <= phi(G)phi(H)) forces geom(omega) >= 1, hence "
            "omega == 1 identically in the uniform-ray model."
        ),
        "general_monotonicity": (
            "If 0 < omega <= 1 coordinatewise then omega o (b (x) c) <= b (x) c and, the untwisted "
            "tensor corner being anti-blocking, the twisted rule corner is contained in C(G)(x)C(H). "
            "Hence phi_twisted(G boxtimes H) >= phi(G)phi(H); Gate 1 can only hold with equality."
        ),
        "clique_weight_gate_instance": {
            "description": (
                "omega = rho > 1 on Q(G) x Q(H), 1 elsewhere, Q = maximum clique; an independent "
                "set meets a clique in at most one vertex, so weighted alpha = alpha - 1 + rho and "
                "validity can still hold."
            ),
            "selectors": {"C5": [0, 1], "C7": [0, 1], "Cbar7": [0, 2, 4]},
            "weights": {
                "C5_sq": {"rho": "203/200", "clique_size": 4, "max_weighted_independent": 5.015},
                "C7_sq": {"rho": "9/5", "clique_size": 4, "max_weighted_independent": 10.8},
                "C7_x_Cbar7": {"rho": "257/250", "clique_size": 6, "max_weighted_independent": 7.028},
            },
            "validity_products_with_window_radii": {
                "C5_sq": {"mass": 5.015 * C5_W * C5_W, "limit": 1.0},
                "C7_sq": {"mass": 10.8 * C7_W * C7_W, "limit": 1.0},
                "C7_x_Cbar7": {"mass": 7.028 * C7_W * CB7_W, "limit": 1.0},
            },
            "status": (
                "This instance (candidate P2-W01-DIAGTWIST) passes all fourteen v5 shared-gate checks "
                "with safe margins, yet is non-associative and not Aut-invariant (killed as a "
                "spectral point below)."
            ),
        },
        "verdict": (
            "killed as a symmetry-breaking mechanism: omega <= 1 nonconstant cannot improve "
            "submultiplicativity; omega > 1 at an entry fails the pinned simplex if applied to "
            "all graphs; only clique-supported weights can pass the finite gate, and they fail "
            "associativity and C4."
        ),
    }

    return checks


# ---------------------------------------------------------------------------
# Candidate summary / gate results
# ---------------------------------------------------------------------------
CANDIDATES = {
    "P2-W01-GEOMEAN": {
        "kind": "non-bilinear geometric-mean lift (alpha=1/2) on theta-budget rays",
        "values": {
            "Kbar_2": 2.0,
            "Kbar_3": 3.0,
            "Kbar_4": 4.0,
            "C5": SQRT5,
            "C7": THETA_C7,
            "Cbar7": THETA_CBAR7,
            "C5_sq": SQRT5,
            "C7_sq": THETA_C7,
            "C7_x_Cbar7": math.sqrt(THETA_C7 * THETA_CBAR7),
        },
        "outcome": "killed",
        "reason": (
            "Gate 3 strictness fails at C7 and Cbar7 (values equal vartheta); independently "
            "validity fails on Kbar_4 (mass 2 > 1) and on C7^2 (mass 10/vartheta = 3.014 > 1)."
        ),
    },
    "P2-W01-MIXDIAG": {
        "kind": "lambda=1/2 diagonal/Hadamard + Kronecker mixture on theta-budget rays",
        "values": {
            "Kbar_2": 2.0,
            "Kbar_3": 3.0,
            "Kbar_4": 4.0,
            "C5": SQRT5,
            "C7": THETA_C7,
            "Cbar7": THETA_CBAR7,
            "C5_sq": 5.0 * 0.5 ** (-24.0 / 25.0),
            "C7_sq": THETA_C7 * THETA_C7 * 0.5 ** (-48.0 / 49.0),
            "C7_x_Cbar7": 7.0 * 0.5 ** (-48.0 / 49.0),
        },
        "outcome": "killed",
        "reason": (
            "All three Gate-1 submultiplicativity checks fail (product values inflated by "
            "2^{(n-1)/n}); Gate 3 strictness fails at C7/Cbar7; pinned Kbar_4 corner is missed."
        ),
    },
    "P2-W01-DIAGTWIST": {
        "kind": "positive clique-weighted diagonal twist with window uniform-ray base corners",
        "values": {
            "Kbar_2": 2.0,
            "Kbar_3": 3.0,
            "Kbar_4": 4.0,
            "C5": PHI5_W,
            "C7": PHI7_W,
            "Cbar7": PHIB_W,
            "C5_sq": PHI5_W * PHI5_W * (203.0 / 200.0) ** (-4.0 / 25.0),
            "C7_sq": PHI7_W * PHI7_W * (9.0 / 5.0) ** (-4.0 / 49.0),
            "C7_x_Cbar7": PHI7_W * PHIB_W * (257.0 / 250.0) ** (-6.0 / 49.0),
        },
        "outcome": "gate_passed_but_refuted_as_spectral_point",
        "reason": (
            "Passes all fourteen v5 shared-gate checks with C7 margin 0.0176672 (not a rounding artefact), "
            "but T is not associative (C7^3 witness: left exponent 1, right exponent 0 at "
            "(0,0,2)) and C(C7^2)=conv(0,c7^2 omega) is not invariant under diagonal rotations "
            "of Aut(C7^2), contradicting C4."
        ),
    },
    "P2-W01-BUDGETRAY": {
        "kind": "standard Kronecker on window uniform-ray corners (gate-feasibility control)",
        "values": {
            "Kbar_2": 2.0,
            "Kbar_3": 3.0,
            "Kbar_4": 4.0,
            "C5": PHI5_W,
            "C7": PHI7_W,
            "Cbar7": PHIB_W,
            "C5_sq": PHI5_W * PHI5_W,
            "C7_sq": PHI7_W * PHI7_W,
            "C7_x_Cbar7": PHI7_W * PHIB_W,
        },
        "outcome": "gate_passed_but_refuted_as_spectral_point",
        "reason": (
            "Passes all fourteen v5 shared-gate checks; the uniform-ray assignment cannot satisfy "
            "disjoint-union additivity C3/P3: on C5 sqcup K1 the P3 predicted entropy exceeds "
            "the constant ray entropy by 0.45610596626787436 bits."
        ),
    },
}


# Gate-v5 extension values for the five additional required graphs.  They are
# computed from the same base-corner functional: P3/C4/P6 are perfect graphs
# (pinned values alpha=2,2,3), C9 uses the theta-budget odd-cycle ray
# (phi=vartheta(C9)), and Pet is the Petersen graph with theta(Pet)=4=alpha(Pet).
for _cid, _data in CANDIDATES.items():
    _data["values"].update(
        {"P3": 2.0, "C4": 2.0, "P6": 3.0, "C9": THETA_C9, "Pet": 4.0}
    )


def candidate_summary_section() -> dict:
    out = {}
    for cid, data in CANDIDATES.items():
        values = dict(data["values"])
        local = local_gate(values)
        gr_path = HERE / "candidates" / cid / "gate_result.json"
        shared = None
        if gr_path.is_file():
            gr = json.loads(gr_path.read_text(encoding="utf-8"))
            shared = {
                "gate_version": gr.get("gate_version"),
                "passed": bool(gr.get("passed")),
                "failed_checks": gr.get("failed_checks", []),
                "runtime_seconds": gr.get("run", {}).get("runtime_seconds"),
                "exit_code": gr.get("run", {}).get("exit_code"),
            }
            assert shared["passed"] == local["passed"], (cid, shared, local)
            assert shared["failed_checks"] == local["failed_checks"], (cid, shared, local)
        out[cid] = {
            "kind": data["kind"],
            "values": values,
            "local_gate": local,
            "shared_gate_result": shared,
            "outcome": data["outcome"],
            "reason": data["reason"],
        }
    return out


# ---------------------------------------------------------------------------
# Structural lemmas
# ---------------------------------------------------------------------------
def structural_lemmas_section() -> dict:
    # P3 mismatch for ray corner on C5 sqcup K1, p = 5/6
    p = 5.0 / 6.0
    h = -p * math.log2(p) - (1.0 - p) * math.log2(1.0 - p)
    log_r5 = math.log2(PHI5_W)
    ray_constant = log_r5
    p3_rhs = p * log_r5 + h
    mismatch = p3_rhs - ray_constant
    # equivalent: h(p) - (1-p) log2(1/r5)
    mismatch2 = h - (1.0 - p) * log_r5
    assert abs(mismatch - mismatch2) < 1e-12

    # weighted independent-set optima for the clique twist (MILP)
    C5, C7 = cycle(5), cycle(7)
    C5sq = strong_product(C5, C5)
    C7sq = strong_product(C7, C7)
    C7xCb = strong_product(C7, complement(C7))

    def clique_weighted_A(A, n1, Q1, n2, Q2, rho):
        w = np.ones(A.shape[0])
        for a in Q1:
            for b in Q2:
                w[a * n2 + b] = rho
        return max_weight_independent_milp(A, w)

    mw5, set5 = clique_weighted_A(C5sq, 5, [0, 1], 5, [0, 1], 1.015)
    mw7, set7 = clique_weighted_A(C7sq, 7, [0, 1], 7, [0, 1], 1.80)
    mwx, setx = clique_weighted_A(C7xCb, 7, [0, 1], 7, [0, 2, 4], 1.028)

    return {
        "L1_pinned_perfect_corners": {
            "statement": (
                "For every m>=1 and every spectral point f, C_f(Kbar_m)=Delta_m={b>=0: sum_i b_i<=1}. "
                "Indeed Kbar_m is perfect so all spectral points agree on it (Vrana Prop. 5.11), and "
                "the point chi_bar_f has corner VP(complement Kbar_m)=VP(K_m)=Delta_m. The entropy of "
                "Delta_m is the Shannon entropy h(P), so any rule used to generate C(Kbar_n boxtimes "
                "Kbar_m)=C(Kbar_nm) must generate exactly Delta_nm."
            ),
            "status": "proved (written proof, quoting Vrana 2019 Prop. 5.11 and C_f for chi_bar_f)",
        },
        "L2_signed_lifts_leave_positive_orthant": {
            "statement": (
                "Every convex corner has a full-support interior point (e.g. the geometric-mean "
                "maximiser for a spectral corner). Exterior/skew-symmetric and Z2/Koszul sign lifts "
                "vanish or become negative on some coordinate of any full-support pair; hence they "
                "cannot define a corner family C(G boxtimes H) subset R_+^{V(G) x V(H)}."
            ),
            "smallest_witnesses": {
                "exterior_C5": "entry_(1,0) = -3/100 for b=(3/10,3/10,1/5,1/10,1/10), c=(1/10,3/10,3/10,1/5,1/10)",
                "z2_C5": "entry_(1,1) = -1/25 for uniform b=c and parities (0,1,0,1,0)",
            },
            "status": "proved (exact arithmetic)",
        },
        "L3_positive_cocycles_are_gauge": {
            "statement": (
                "R_{>0} is uniquely divisible, so every positive 2-cocycle of a finite group is a "
                "coboundary. In particular a twisted bilinear rule omega(i,j)b_i c_j with positive "
                "omega is gauge-equivalent to the Kronecker rule after the rescaling b -> u o b, "
                "c -> v o c. On a vertex-transitive graph, C4/Aut-invariance forces the gauge "
                "vector to be constant, so no asymmetry survives. Nontrivial non-coboundary twists "
                "must be signed/complex and are killed by positivity."
            ),
            "status": "proved (written proof + exact sign witness)",
            "witness": "cyclic phase zeta^{ij} on Z7 has Re(zeta^4)/49 = "
                       + str(math.cos(8.0 * math.pi / 7.0) / 49.0)
                       + " < 0 at (2,2).",
        },
        "L4_homogeneous_mean_validity_kill": {
            "statement": (
                "Let T be any homogeneous degree-1 symmetric mean rule with T(c1,c1)=c1. "
                "For an Aut-invariant spectral corner on C7, concavity of the geometric mean gives "
                "c1 in C(C7) with c=1/phi(C7). Gate 3 demands c>1/vartheta(C7)=0.301417..., while "
                "validity on C7^2 with the explicit independent 10-set demands 10c<=1, i.e. c<=0.1. "
                "Contradiction."
            ),
            "numbers": {
                "c_gate3_lower_bound": "1/vartheta(C7) = " + repr(1.0 / THETA_C7),
                "c_validity_upper_bound": "1/10 = 0.1",
                "theta_budget_mass_C7_sq": 10.0 * C7_T,
                "theta_budget_mass_C5_sq": 5.0 * C5_T,
                "theta_budget_mass_C7_x_Cbar7": 7.0 * math.sqrt(C7_T * CB7_T),
            },
            "status": "proved (written proof + exact rational/float witnesses)",
        },
        "L5_diagonal_twist_dichotomy": {
            "statement": (
                "(i) For Kbar_n boxtimes Kbar_m=Kbar_nm, max omega<=1 is necessary for validity of "
                "T_omega on the pinned simplices. (ii) If 0<omega<=1 coordinatewise, then the twisted "
                "rule corner is contained in the untwisted tensor corner, so phi_twisted(G boxtimes H)"
                ">=phi(G)phi(H); Gate 1 can only hold with equality. In the uniform-ray model, "
                "phi_twisted=phi(G)phi(H)/geom(omega), so equality holds iff geom(omega)=1; together "
                "with omega<=1 this forces omega==1. (iii) Some entry omega>1 can only survive on "
                "coordinates forming a clique of the product (any independent set meets a clique in "
                "at most one vertex); the resulting clique-weighted twist can pass the nine-point "
                "gate, and does so in P2-W01-DIAGTWIST, but is non-associative and non-Aut-invariant."
            ),
            "clique_weight_MILP_check": {
                "C5_sq_rho_1.015": {"max_weighted_independent": mw5, "support": set5},
                "C7_sq_rho_1.8": {"max_weighted_independent": mw7, "support": set7},
                "C7_x_Cbar7_rho_1.028": {"max_weighted_independent": mwx, "support": setx},
                "masses_with_window_radii": {
                    "C5_sq": mw5 * C5_W * C5_W,
                    "C7_sq": mw7 * C7_W * C7_W,
                    "C7_x_Cbar7": mwx * C7_W * CB7_W,
                },
            },
            "status": "proved (written proof + MILP-certified weighted independent-set optima)",
        },
        "L6_uniform_ray_nonfunctoriality": {
            "statement": (
                "A uniform-ray corner C_ray(G)=conv(0,r_G 1) has constant concave-corner entropy "
                "H(P)=log2(1/r_G) for every full-support P. C3 requires C(G sqcup H)=C(G)(+)C(H), "
                "whose entropy is p log2(1/r_G)+(1-p)log2(1/r_H)+h(p). A constant function cannot "
                "equal this nonconstant concave function for all p, so no uniform-ray assignment "
                "on connected graphs extends to a spectral point."
            ),
            "explicit_mismatch": {
                "G": "C5 sqcup K1",
                "p": "5/6",
                "r_C5": "25/56 (phi=56/25)",
                "h(5/6)_bits": h,
                "log2(1/r_C5)_bits": log_r5,
                "P3_predicted_entropy_bits": p3_rhs,
                "ray_entropy_bits": ray_constant,
                "mismatch_bits": mismatch,
            },
            "status": "proved (written proof + exact numeric mismatch)",
        },
        "L7_gate_feasibility_is_not_spectrality": {
            "statement": (
                "The nine Species-2 scalar checks are satisfiable by a non-functorial assignment: "
                "P2-W01-BUDGETRAY (standard Kronecker on uniform-ray corners with radii 25/56, "
                "10/33, 100/213) passes every gate check but fails P3/C3 with mismatch "
                + repr(mismatch)
                + " bits on C5 sqcup K1. Hence a gate pass is only provisional; the missing axioms "
                "are C3/P3 (disjoint union) and C4/P4 (non-injective co-homomorphisms)."
            ),
            "status": "proved (exact witness + shared gate run)",
        },
    }


# ---------------------------------------------------------------------------
# Kill ledger
# ---------------------------------------------------------------------------
def kill_ledger_section() -> list[dict]:
    return [
        {
            "id": "K1-exterior-skew",
            "mechanism": "exterior / skew-symmetric tensor lift on cone generators",
            "status": "killed",
            "failed": "positivity / R_+ closure",
            "smallest_witness": "C5 x C5: entry_(1,0) = -3/100 for b=(3/10,3/10,1/5,1/10,1/10), c=(1/10,3/10,3/10,1/5,1/10)",
        },
        {
            "id": "K2-z2-super-sign",
            "mechanism": "Z2-graded / Koszul super sign twist",
            "status": "killed",
            "failed": "positivity / R_+ closure",
            "smallest_witness": "C5 x C5: parities (0,1,0,1,0), uniform b=c -> entry_(1,1) = -1/25",
        },
        {
            "id": "K3-cocycle-phase",
            "mechanism": "cyclic cocycle twist omega(i,j)=zeta^{ij}",
            "status": "killed",
            "failed": "reality and positivity",
            "smallest_witness": "Z7: Re(zeta^4)/49 = cos(8 pi/7)/49 < 0 at (2,2)",
        },
        {
            "id": "K4-diagonal-hadamard",
            "mechanism": "Hadamard/diagonal embedding lift T(b,c)=b o c on diagonal",
            "status": "killed",
            "failed": "pinned perfect corner C(Kbar_4)=Delta_4; empty interior; phi=+infinity",
            "smallest_witness": "Kbar_2 x Kbar_2 = Kbar_4: T(e_0,e_1)=0, e_(0,1) not generated",
        },
        {
            "id": "K5-symmetric-lift",
            "mechanism": "symmetric averaged tensor lift (b (x) c + c (x) b)/2",
            "status": "killed",
            "failed": "pinned perfect corner / triple composability",
            "smallest_witness": "Kbar_4: generated vectors have v_01=v_10; entropy at delta_(0,1) is 1 bit instead of 0",
        },
        {
            "id": "K6-geometric-mean",
            "mechanism": "non-bilinear geometric-mean rule b_i^alpha c_j^(1-alpha)",
            "status": "killed",
            "failed": "validity on Kbar_4 and C7^2; non-associative",
            "smallest_witness": "Kbar_4 with b=c=(1/2,1/2): T=(1/2,1/2,1/2,1/2), mass 2>1; C7^2: 10/vartheta=3.014>1",
        },
        {
            "id": "K7-power-mean",
            "mechanism": "power-mean rule (alpha b_i^p+(1-alpha)c_j^p)^(1/p)",
            "status": "killed",
            "failed": "validity on Kbar_4 and C7^2; non-associative",
            "smallest_witness": "same Kbar_4 mass 2>1; associativity scalars 4,2,1: sqrt(11/2) vs sqrt(37/4)",
        },
        {
            "id": "K8-min-max-harmonic-sum",
            "mechanism": "min-plus / max-plus / harmonic / arithmetic-sum rules",
            "status": "killed",
            "failed": "validity on Kbar_4 and C7^2 (T(c1,c1) >= c1 for all of them)",
            "smallest_witness": "Kbar_4 mass >= 2 > 1",
        },
        {
            "id": "K9-diagonal-twist",
            "mechanism": "positive diagonal weight twist omega_{ij}b_i c_j",
            "status": "killed",
            "failed": "pinned simplex (max omega<=1) + submultiplicativity (geom omega>=1); only omega=1 survives uniformly",
            "smallest_witness": "Kbar_4 with omega>1 entry gives mass>1; if omega<=1 nonconstant, product phi>=phi(G)phi(H)",
        },
        {
            "id": "K10-uniform-ray-control",
            "mechanism": "uniform-ray theta-budget corner with Kronecker rule (P2-W01-BUDGETRAY)",
            "status": "refuted as a spectral point (passes the fourteen v5 scalar gate checks)",
            "failed": "C3/P3 disjoint union; C4 for non-injective co-homomorphisms",
            "smallest_witness": "C5 sqcup K1 at p=5/6: P3 predicted entropy exceeds ray entropy by 0.45610596626787436 bits",
        },
        {
            "id": "K11-clique-diagtwist",
            "mechanism": "positive clique-weighted diagonal twist (P2-W01-DIAGTWIST)",
            "status": "refuted as a spectral point (passes the fourteen v5 scalar gate checks)",
            "failed": "associativity of rule; C4/Aut-invariance of generated corner on C7^2",
            "smallest_witness": "C7^3 coordinate (0,0,2): T(T(b,c),d) has factor rho=9/5, T(b,T(c,d)) has factor 1; rotation (i,j)->(i+1,j+1) maps support {0,1}^2 to {1,2}^2, not proportional",
        },
        {
            "id": "K12-gate-kills",
            "mechanism": "two natural quantitative candidates on theta-budget rays",
            "status": "killed by shared gate",
            "failed": "GEOMEAN: gate3.C7_below_vartheta, gate3.Cbar7_above_vartheta; MIXDIAG: all three Gate-1 submultiplicativity checks + both Gate-3 strict checks",
            "smallest_witness": "candidates/P2-W01-GEOMEAN/gate_result.json; candidates/P2-W01-MIXDIAG/gate_result.json",
        },
    ]


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> int:
    inv = invariants_section()
    tb = theta_budget_section()
    rules = rule_checks_section()
    lemmas = structural_lemmas_section()
    cands = candidate_summary_section()
    ledger = kill_ledger_section()

    # sanity assertions on the headline numbers
    assert abs(THETA_C7 * THETA_CBAR7 - 7.0) < 1e-12
    assert inv["graphs"]["C7"]["alpha"] == 3
    assert inv["graphs"]["Cbar7"]["alpha"] == 2
    assert inv["graphs"]["C7_sq"]["alpha"] == 10
    assert inv["graphs"]["C5_sq"]["alpha"] == 5
    assert inv["graphs"]["C7_x_Cbar7"]["alpha"] == 7
    assert cands["P2-W01-DIAGTWIST"]["local_gate"]["passed"] is True
    assert cands["P2-W01-BUDGETRAY"]["local_gate"]["passed"] is True
    assert cands["P2-W01-GEOMEAN"]["local_gate"]["failed_checks"] == [
        "gate0.known_lower_bound.C5_sq",
        "gate0.known_lower_bound.C7_sq",
        "gate0.known_lower_bound.C7_x_Cbar7",
        "gate3.C7_below_vartheta",
        "gate3.Cbar7_above_vartheta",
    ]
    assert cands["P2-W01-MIXDIAG"]["local_gate"]["failed_checks"] == [
        "gate1.submultiplicative.C5_sq",
        "gate1.submultiplicative.C7_sq",
        "gate1.submultiplicative.C7_x_Cbar7",
        "gate3.C7_below_vartheta",
        "gate3.Cbar7_above_vartheta",
    ]

    out = {
        "agent": "p2-w01",
        "pod": "pod2_vrana",
        "subteam": "twisted_tensor",
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": THETA_C7,
            "vartheta_Cbar7": THETA_CBAR7,
            "vartheta_C9": THETA_C9,
            "pet_theta_equals_alpha": 4.0,
            "gate_version_target": "2026-12-20-v5",
            "species2_gate_keys_v5": [
                "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C9", "Pet",
                "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7",
            ],
            "one_over_vartheta_C7": C7_T,
            "theta_budget_radii": {"C5": C5_T, "C7": C7_T, "Cbar7": CB7_T},
            "window_rational_radii": {
                "C5": "25/56",
                "C7": "10/33",
                "Cbar7": "100/213",
                "phi_C5": "56/25",
                "phi_C7": "33/10",
                "phi_Cbar7": "213/100",
            },
        },
        "gate_graph_invariants": inv,
        "theta_budget_model": tb,
        "rule_checks": rules,
        "structural_lemmas": lemmas,
        "candidates": cands,
        "kill_ledger": ledger,
        "conclusions": [
            "No non-standard composition rule in the tested sweep produces a spectral point below vartheta(C7).",
            "Kronecker is the unique rule in the sweep that is positive, bilinear, associative, commutative and compatible with pinned perfect-graph simplices.",
            "Exterior/skew and Z2-graded/sign lifts leave R_+; positive cocycles are pure gauge; non-bilinear homogeneous means violate validity already on Kbar_2 boxtimes Kbar_2 = Kbar_4 (mass 2 > 1).",
            "For any spectral corner on C7, Gate 3 forces c=1/phi(C7)>1/vartheta(C7)>0.3014, so homogeneous mean rules give mass > 3.014 on an independent 10-set of C7^2, contradicting validity.",
            "Positive diagonal twists with omega<=1 cannot break symmetry: they shrink the corner and raise product values; omega>1 fails the pinned Kbar_4 simplex unless confined to cliques, and then the rule is non-associative/non-Aut-invariant.",
            "The Species-2 scalar gate checks (v5: fourteen keys including P3/C4/P6/C9/Pet) are satisfiable by a non-functorial uniform-ray assignment (BUDGETRAY) and by a non-associative clique-weighted twist (DIAGTWIST); both are refuted by C3/P3 or associativity/C4. Gate passes must therefore be treated as provisional.",
        ],
    }
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
