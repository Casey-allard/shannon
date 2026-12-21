#!/usr/bin/env python3
"""Reusable calibration & validity-gate harness for Pod-4 upper-bound mechanisms.

Self-contained: exact graph constructors, exact finite-field / rational linear
algebra, verified co-homomorphisms, Lovasz theta / Schrijver theta' SDPs, the
calibration quartet (C5, W32.3 complement-sacrifice window, Haemers G27 positive
control, K2 / null / random controls), high-precision baseline anchors, and a
mechanism-agnostic validity-axiom battery.

No repo files outside the caller's own output directory are touched; prior
campaign files are only read if a caller explicitly points at them.

Run as:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error ...
"""
from __future__ import annotations

import itertools
import math
import random
import warnings
from decimal import Decimal, ROUND_FLOOR, getcontext

import numpy as np

# ---------------------------------------------------------------------------
# Certified / canonical float constants
# ---------------------------------------------------------------------------
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_C7_COMP = 7.0 / THETA_C7          # == 1 + sec(pi/7) = 2.109916264174742...
THETA_C5 = math.sqrt(5.0)
CERT_LOWER = 3.2588407547461085         # audited d=700 C23 checkpoint
LEAN_LOWER = 3.258840066218353          # pure-kernel Lean lower bound
HAEMERS_G27_UB = 7.0
VARTHETA_G27 = 9.0
STRICT_MARGIN = 1e-9
SDP_TOL = 1e-7
LOWER_EPS = 1e-9

# Single-copy independence-number lower bounds (validity gate for any
# upper bound on alpha(G), hence necessary for any spectral point).
ALPHA_LOWER = {
    "K2": 1.0,
    "Kbar2": 2.0, "Kbar3": 3.0, "Kbar4": 4.0,
    "P3": 2.0, "C4": 2.0, "P6": 3.0,
    "C5": 2.0, "C7": 3.0, "Cbar7": 2.0,
    "C5_sq": 5.0, "C7_sq": 10.0, "C7_cube": 33.0,
    "C7_x_Cbar7": 7.0,
    "C9": 4.0, "Cbar9": 2.0, "Pet": 4.0, "Petbar": 2.0,
}

# Lower bounds that hold for any upper bound on the asymptotic capacity Theta
# (i.e. for spectral points / submultiplicative upper bounds).
THETA_LOWER = {
    "K2": 1.0,
    "Kbar2": 2.0, "Kbar3": 3.0, "Kbar4": 4.0,
    "P3": 2.0, "C4": 2.0, "P6": 3.0,
    "C5": THETA_C5,
    "C7": CERT_LOWER,
    "C7_sq": CERT_LOWER ** 2,
    "C7_cube": CERT_LOWER ** 3,
    "C7_x_Cbar7": 7.0,
    "C9": math.sqrt(18.0), "Cbar9": 2.0, "Pet": 4.0, "Petbar": 2.0,
}

THEORY_KEYS = ("K2", "Kbar2", "Kbar3", "Kbar4", "P3", "C4", "P6",
               "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_cube",
               "C7_x_Cbar7", "C9", "Cbar9", "Pet", "Petbar")

# Verified co-homomorphism pairs (G <= H  <=> exists f:V(G)->V(H) with
# adj_H(f(u),f(v)) => adj_G(u,v) for u != v).
COHOM_PAIRS = (
    ("Cbar7", "C5"), ("C5", "C7"),
    ("K2", "Cbar9"), ("Cbar9", "Cbar7"),
    ("C7", "C9"), ("C7", "Pet"),
    ("P3", "Kbar2"), ("C4", "Kbar2"),
    ("P6", "Kbar3"), ("P6", "C7"),
)

# Strong-product submultiplicativity triples: lhs <= a * b
SUBMULT_TRIPLES = (
    ("C5_sq", "C5", "C5"),
    ("C7_sq", "C7", "C7"),
    ("C9_sq", "C9", "C9"),
    ("C7_x_Cbar7", "C7", "Cbar7"),
    ("C7_cube", "C7_sq", "C7"),
)

# Complement-duality pairs: phi(G) * phi(Gbar) >= |V(G)|
DUALITY_PAIRS = (("C7", "Cbar7", 7.0), ("C9", "Cbar9", 9.0))


# ---------------------------------------------------------------------------
# Graph constructors (0/1 symmetric adjacency matrices, zero diagonal)
# ---------------------------------------------------------------------------
def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def complete(n: int) -> np.ndarray:
    return (np.ones((n, n), dtype=np.int8) - np.eye(n, dtype=np.int8)).astype(np.int8)


def edgeless(n: int) -> np.ndarray:
    return np.zeros((n, n), dtype=np.int8)


def complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A.astype(np.int16) - np.eye(n, dtype=np.int16)).astype(np.int8)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    nA, nB = A.shape[0], B.shape[0]
    IA = np.eye(nA, dtype=np.int16)
    IB = np.eye(nB, dtype=np.int16)
    P = np.kron(A.astype(np.int16) + IA, B.astype(np.int16) + IB) - np.eye(nA * nB, dtype=np.int16)
    return (P > 0).astype(np.int8)


def petersen() -> np.ndarray:
    verts = list(itertools.combinations(range(5), 2))
    n = len(verts)
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(n):
            if i != j and not (set(verts[i]) & set(verts[j])):
                A[i, j] = 1
    return A


def g27() -> np.ndarray:
    """Haemers G_27 = complement of Schlafli = SRG(27,10,1,5); same as calibration_suite."""
    verts = ([("a", i) for i in range(6)] + [("b", i) for i in range(6)]
             + [("c", i, j) for i in range(6) for j in range(i + 1, 6)])
    assert len(verts) == 27

    def intersect(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"):
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = np.zeros((27, 27), dtype=np.int8)
    for i in range(27):
        for j in range(27):
            if intersect(verts[i], verts[j]):
                A[i, j] = 1
    return A


# ---------------------------------------------------------------------------
# Exact linear algebra (small matrices)
# ---------------------------------------------------------------------------
def rank_mod_p(M, p: int) -> int:
    """Exact rank of an integer matrix over F_p (Gaussian elimination)."""
    rows = [[int(x) % p for x in row] for row in np.asarray(M, dtype=np.int64).tolist()]
    m, n = len(rows), len(rows[0])
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if rows[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][c], p - 2, p) if p > 1 else 1
        if p == 2:
            inv = 1
        rows[r] = [(v * inv) % p for v in rows[r]]
        for i in range(m):
            if i != r and rows[i][c] % p:
                fac = rows[i][c]
                rows[i] = [(a - fac * b) % p for a, b in zip(rows[i], rows[r])]
        r += 1
        if r == m:
            break
    return r


def rank_over_Q(M) -> int:
    """Exact rank over Q via fractions (small matrices only)."""
    from fractions import Fraction
    rows = [[Fraction(int(x)) for x in row] for row in np.asarray(M, dtype=np.int64).tolist()]
    m, n = len(rows), len(rows[0])
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if rows[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        pv = rows[r][c]
        rows[r] = [v / pv for v in rows[r]]
        for i in range(m):
            if i != r and rows[i][c] != 0:
                fac = rows[i][c]
                rows[i] = [a - fac * b for a, b in zip(rows[i], rows[r])]
        r += 1
        if r == m:
            break
    return r


def independence_number(A: np.ndarray) -> int:
    """Exact alpha(G) by bitset branch-and-bound (use for |V| <= ~16)."""
    n = A.shape[0]
    adj = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if A[i, j]:
                m |= 1 << j
        adj[i] = m
    best = [0]

    def rec(cand: int, size: int) -> None:
        if size + cand.bit_count() <= best[0]:
            return
        if cand == 0:
            best[0] = max(best[0], size)
            return
        # pick the candidate with maximum degree inside cand (branch on it)
        vbit = cand & -cand
        v = vbit.bit_length() - 1
        rest = cand & ~vbit
        rec(rest & ~adj[v], size + 1)
        rec(rest, size)

    rec((1 << n) - 1, 0)
    return best[0]


def verify_independent_set(A: np.ndarray, vertices) -> tuple[bool, int]:
    idx = np.asarray(vertices, dtype=int)
    if len(set(int(v) for v in vertices)) != len(vertices):
        return False, -1
    sub = A[np.ix_(idx, idx)]
    conflicts = int(np.triu(sub, k=1).sum())
    return conflicts == 0, conflicts


# ---------------------------------------------------------------------------
# Co-homomorphism verification + search
# ---------------------------------------------------------------------------
def verify_cohom(G: np.ndarray, H: np.ndarray, f) -> bool:
    """True iff f: V(G)->V(H) is a Vrana co-homomorphism G <= H.

    Condition: for distinct u,v in V(G), f(u)~_H f(v) implies u~_G v.
    (Equivalently, in the strong-product order, phi(G) <= phi(H).)
    """
    nG, nH = G.shape[0], H.shape[0]
    if len(f) != nG or any(not (0 <= int(x) < nH) for x in f):
        return False
    for u in range(nG):
        for v in range(u + 1, nG):
            if H[int(f[u]), int(f[v])] and not G[u, v]:
                return False
    return True


def find_cohom(G: np.ndarray, H: np.ndarray, node_cap: int = 3_000_000):
    """Backtracking search for a co-homomorphism f: V(G)->V(H); returns list or None."""
    nG, nH = G.shape[0], H.shape[0]
    # order G vertices by descending degree (and descending |V| failure pressure)
    order = sorted(range(nG), key=lambda u: -int(G[u].sum()))
    # precompute for each H-vertex its closed non-neighbourhood? adjacency lists only
    adjH = [[int(v) for v in range(nH) if H[w, v]] for w in range(nH)]
    adjG = [[int(v) for v in range(nG) if G[w, v]] for w in range(nG)]

    f = [-1] * nG
    nodes = [0]

    def consistent(u: int, img: int) -> bool:
        for w in range(nG):
            if f[w] != -1 and w != u:
                if H[img, f[w]] and not G[u, w]:
                    return False
        return True

    def rec(k: int) -> bool:
        if k == nG:
            return True
        nodes[0] += 1
        if nodes[0] > node_cap:
            return False
        u = order[k]
        # H-neighbours of already-assigned images must be G-neighbours of u
        # also: any vertex w already assigned with f[w] ~_H img needs u ~_G w.
        for img in range(nH):
            if consistent(u, img):
                f[u] = img
                if rec(k + 1):
                    return True
                f[u] = -1
        return False

    ok = rec(0)
    return list(f) if ok else None


# ---------------------------------------------------------------------------
# SDPs: Lovasz theta and Schrijver theta'
# ---------------------------------------------------------------------------
def theta_sdp(A: np.ndarray, solver: str = "CLARABEL", nonneg: bool = False) -> dict:
    """Lovasz theta (nonneg=False) or Schrijver theta' (nonneg=True)."""
    import cvxpy as cp

    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    if nonneg:
        cons.append(X >= 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            prob.solve(solver=solver)
        except Exception as exc:  # solver failure is recorded, not fabricated
            return {"status": "exception", "error": repr(exc), "value": None,
                    "solver": solver, "nonneg": nonneg}
    val = None if prob.value is None else float(prob.value)
    min_eig = None
    if X.value is not None:
        try:
            min_eig = float(np.linalg.eigvalsh(np.asarray(X.value, dtype=float))[0])
        except Exception:
            min_eig = None
    return {"status": str(prob.status), "value": val, "min_eig_X": min_eig,
            "solver": solver, "nonneg": nonneg, "shape": [n, n]}


# ---------------------------------------------------------------------------
# High-precision baseline anchors (Decimal)
# ---------------------------------------------------------------------------
def decimal_anchors(prec: int = 260) -> dict:
    """Compute theta(C7) and derived anchors to `prec` significant digits.

    r = 2 cos(pi/7) is the unique root of r^3 - r^2 - 2r + 1 = 0 in (1.8,1.82);
    theta(C7) = 7 cos(pi/7) / (1 + cos(pi/7)) = 7 r / (2 + r).
    """
    getcontext().prec = prec
    r = Decimal("1.8019377358048382")
    for _ in range(40):
        f = r ** 3 - r ** 2 - 2 * r + 1
        fp = 3 * r ** 2 - 2 * r - 2
        r = r - f / fp
    theta = 7 * r / (2 + r)
    theta2 = theta * theta
    theta3 = theta2 * theta
    theta_c = 7 / theta  # == (2+r)/r == 1 + sec(pi/7)
    lower = Decimal("3.2588407547461085")
    lean = Decimal("3.258840066218353")

    def fmt(x: Decimal, digits: int = 30) -> str:
        return format(x, f".{digits}g")

    return {
        "prec": prec,
        "r_2cos_pi_7": fmt(r, 40),
        "theta_C7": fmt(theta, 30),
        "theta_C7_float_check": float(theta),
        "theta_C7_vs_float": abs(theta - Decimal(str(THETA_C7))) < Decimal("1e-15"),
        "theta_C7_squared": fmt(theta2, 30),
        "theta_C7_cubed": fmt(theta3, 30),
        "theta_C7_complement": fmt(theta_c, 30),
        "theta_product_C7_C7bar": fmt(theta * theta_c, 30),
        "C5_sqrt5": fmt(Decimal(5).sqrt(), 30),
        "certified_lower": str(lower),
        "lean_lower": str(lean),
        "lower_lt_theta": bool(lower < theta),
        "lean_lt_lower": bool(lean < lower),
        "lower_phi7_str": [fmt(lower ** k, 20) for k in range(1, 8)],
        "floor_theta_powers": [int((theta ** k).to_integral_value(rounding=ROUND_FLOOR)) for k in range(1, 8)],
        "threshold_M_d7_to_d12": {
            str(d): int((lower ** d).to_integral_value(rounding=ROUND_FLOOR)) + 1 for d in range(7, 13)
        },
        "w32_lower_at_certified_lower": fmt(7 / lower, 20),
        "w32_lower_at_3p29": fmt(Decimal(7) / Decimal("3.29"), 20),
        "w32_lower_at_3p30": fmt(Decimal(7) / Decimal("3.30"), 20),
        "w32_upper_sqrt5": fmt(Decimal(5).sqrt(), 20),
        "theta_cube_vs_prompt_value_36p517666": fmt(theta3 - Decimal("36.517666"), 20),
        "theta_cube_minus_theta3_bucket27": fmt(theta3 - Decimal("35.127881"), 20),
        "theta_cube_minus_theta3_clarabel_rerun": fmt(theta3 - Decimal("35.127306891554696"), 20),
        "theta3_bucket27_ratio": fmt(Decimal("35.127881") / theta3, 20),
        "theta3_clarabel_rerun_ratio": fmt(Decimal("35.127306891554696") / theta3, 20),
        "theta3_bucket27_lt_theta3": bool(Decimal("35.127881") < theta3),
        "bucket27_E1_lower_d3": fmt((Decimal("1") - (Decimal(3) / Decimal(7)) ** 3) * theta3, 20),
        "theta3_ge_E1_lower_d3": bool(Decimal("35.127306891554696") >= (Decimal("1") - (Decimal(3) / Decimal(7)) ** 3) * theta3),
    }


# ---------------------------------------------------------------------------
# W32.3 complement-sacrifice window
# ---------------------------------------------------------------------------
def w32_window(phi_c7: float, phi_c7c: float, phi_c5: float = THETA_C5) -> dict:
    """W32.3: phi(C7)<theta(C7) forces 7/phi(C7) <= phi(Cbar7) <= phi(C5); with
    phi(C5)=sqrt5 this is the interval (2.109916..., 2.236067...]."""
    lower = 7.0 / phi_c7
    in_window = (phi_c7c >= lower - 1e-9) and (phi_c7c <= phi_c5 + 1e-9)
    return {
        "phi_C7": phi_c7,
        "phi_Cbar7": phi_c7c,
        "phi_C5": phi_c5,
        "beats_theta": bool(phi_c7 < THETA_C7 - STRICT_MARGIN),
        "window_lower_7_over_phiC7": lower,
        "window_upper_phiC5": phi_c5,
        "window_theta_lower": THETA_C7_COMP,
        "in_window": bool(in_window),
        "product_C7_Cbar7": phi_c7 * phi_c7c,
        "product_ge_7": bool(phi_c7 * phi_c7c >= 7.0 - 1e-9),
        "excess_of_Cbar7_over_theta_complement": phi_c7c - THETA_C7_COMP,
    }


# ---------------------------------------------------------------------------
# Mechanism-agnostic validity-axiom battery
# ---------------------------------------------------------------------------
def audit_mechanism(name: str, kind: str, values: dict, provenance: str = "") -> dict:
    """Run the full validity-axiom battery on a mechanism's reported values.

    kind = "spectral_point": claims a submultiplicative upper bound on Theta
             valid for all strong powers -> alpha/theta lower bounds, co-hom
             monotonicity, strong-product submultiplicativity, complement
             duality, C5 gate and the target beat gate are all required.
    kind = "finite_d_relaxation": single-graph upper bound on alpha(G) at a
             finite d -> only single-copy validity is required; monotonicity /
             submultiplicativity / W32.3 are reported as structural diagnostics.
    """
    v = {k: float(x) for k, x in values.items() if x is not None}
    checks = []

    def add(cid, passed, observed, required, required_check=True):
        checks.append({"id": cid, "passed": bool(passed), "observed": observed,
                       "required": required, "required_check": bool(required_check)})

    # --- validity / normalization: phi >= alpha and (spectral) phi >= Theta-lower
    for key in THEORY_KEYS:
        if key not in v:
            continue
        if key in ALPHA_LOWER:
            add(f"validity.alpha.{key}", v[key] >= ALPHA_LOWER[key] - LOWER_EPS,
                v[key], f">= alpha lower {ALPHA_LOWER[key]:.16g}")
        if kind == "spectral_point" and key in THETA_LOWER:
            add(f"validity.theta.{key}", v[key] >= THETA_LOWER[key] - LOWER_EPS,
                v[key], f">= Theta lower {THETA_LOWER[key]:.16g}")
    for m in (2, 3, 4):
        key = f"Kbar{m}"
        if key in v:
            add(f"normalization.{key}_ge_{m}", v[key] >= float(m) - 1e-12,
                v[key], f">= {m}")

    # --- co-homomorphism monotonicity
    for lo, hi in COHOM_PAIRS:
        if lo in v and hi in v:
            add(f"cohom.{lo}_le_{hi}", v[lo] <= v[hi] + 1e-12,
                {"lower": v[lo], "upper": v[hi], "excess": v[lo] - v[hi]},
                f"phi({lo}) <= phi({hi}) (verified co-homomorphism)",
                required_check=(kind == "spectral_point"))

    # --- strong-product submultiplicativity (and exact-multiplicativity gap)
    for lhs, a, b in SUBMULT_TRIPLES:
        if lhs in v and a in v and b in v:
            rhs = v[a] * v[b]
            add(f"submultiplicative.{lhs}", v[lhs] <= rhs + 1e-12,
                {"lhs": v[lhs], "rhs": rhs, "excess": v[lhs] - rhs},
                f"phi({lhs}) <= phi({a})*phi({b})",
                required_check=(kind == "spectral_point"))
            add(f"multiplicativity_gap.{lhs}", abs(v[lhs] - rhs) <= 1e-12,
                abs(v[lhs] - rhs), f"|phi({lhs}) - phi({a})*phi({b})| (diagnostic)",
                required_check=False)

    # --- complement duality
    for a, b, target in DUALITY_PAIRS:
        if a in v and b in v:
            prod = v[a] * v[b]
            add(f"complement_duality.{a}_{b}", prod >= target - 1e-9,
                {"product": prod, "deficit": target - prod}, f">= {target:g}",
                required_check=(kind == "spectral_point"))

    # --- C5 gate
    if "C5" in v:
        add("gate.C5_ge_sqrt5", v["C5"] >= THETA_C5 - 1e-12, v["C5"],
            f">= sqrt(5) = {THETA_C5:.16f}",
            required_check=(kind == "spectral_point"))

    # --- W32.3 window
    w32 = None
    if all(k in v for k in ("C7", "Cbar7", "C5")):
        w32 = w32_window(v["C7"], v["Cbar7"], v["C5"])
        if kind == "spectral_point":
            add("gate.W32_3_window", w32["in_window"],
                {k: w32[k] for k in ("window_lower_7_over_phiC7", "phi_Cbar7", "window_upper_phiC5")},
                "phi(Cbar7) in [7/phi(C7), phi(C5)]")
    elif all(k in v for k in ("C7", "Cbar7")):
        w32 = w32_window(v["C7"], v["Cbar7"])
        if kind == "spectral_point":
            add("gate.W32_3_window", w32["in_window"],
                {k: w32[k] for k in ("window_lower_7_over_phiC7", "phi_Cbar7", "window_upper_phiC5")},
                "phi(Cbar7) in [7/phi(C7), phi(C5)]")

    # --- target beat gate
    beat = None
    if "C7" in v:
        if kind == "spectral_point":
            beat = bool(v["C7"] < THETA_C7 - STRICT_MARGIN * max(1.0, abs(THETA_C7)))
            add("target.C7_lt_theta", beat,
                {"value": v["C7"], "tau": THETA_C7, "margin": THETA_C7 - v["C7"]},
                f"< vartheta(C7) - relative margin {STRICT_MARGIN:g}")
        else:
            # finite-d: compare C7^d / theta^d if available
            pass

    # --- G27 positive control (if candidate supplies a value)
    g27 = None
    if "G27" in v:
        g27 = {"value": v["G27"], "separates_Theta_from_theta": bool(v["G27"] <= HAEMERS_G27_UB + 1e-9),
               "below_theta_G27": bool(v["G27"] < VARTHETA_G27 - 1e-9)}
        add("positive_control.G27_le_7", v["G27"] <= HAEMERS_G27_UB + 1e-9, v["G27"],
            f"<= {HAEMERS_G27_UB:g} < {VARTHETA_G27:g}=vartheta(G27)",
            required_check=False)

    n_total = len(checks)
    req = [c for c in checks if c["required_check"]]
    n_req = len(req)
    n_req_fail = sum(1 for c in req if not c["passed"])
    n_diag_fail = sum(1 for c in checks if (not c["required_check"]) and (not c["passed"]))
    return {
        "name": name,
        "kind": kind,
        "provenance": provenance,
        "values": {k: v[k] for k in v},
        "w32_window": w32,
        "g27_control": g27,
        "target_beat": beat,
        "n_checks": n_total,
        "n_required": n_req,
        "n_required_failed": n_req_fail,
        "n_diagnostic_failed": n_diag_fail,
        "passed": n_req_fail == 0,
        "failed_checks": [c["id"] for c in req if not c["passed"]],
        "failed_diagnostic_checks": [c["id"] for c in checks if (not c["required_check"]) and (not c["passed"])],
        "checks": checks,
    }


# ---------------------------------------------------------------------------
# Fractional Haemers explicit witnesses (d=2 block-circulant over F_p)
# ---------------------------------------------------------------------------
def _rank_mod_p_small(M, p: int) -> int:
    return rank_mod_p(np.asarray(M, dtype=np.int64), p)


def fractional_haemers_d2_witness(n: int, p: int, max_try_p: int | None = None) -> dict:
    """Search a d=2 block-circulant d-representation of C_n over F_p.

    Block matrix (size 2n x 2n): diagonal blocks I_2, blocks for v->v+1 equal X,
    for v->v-1 equal X^T, and all other off-diagonal blocks zero.  This is a
    valid 2-representation of C_n (nonzero blocks only on edges).  We search
    X in M_2(F_p) for the minimum rank; rank <= n means H_f(C_n;F_p) <= n/2.
    """
    best = None
    best_X = None
    mat = np.zeros((2 * n, 2 * n), dtype=np.int64)
    for i in range(n):
        mat[2 * i, 2 * i] = 1
        mat[2 * i + 1, 2 * i + 1] = 1

    def build(X):
        M = mat.copy()
        # +1 block
        i, j = 0, 1 % n
        M[2 * i:2 * i + 2, 2 * j:2 * j + 2] = X
        # -1 block = X^T
        i, j = 1 % n, 0
        M[2 * i:2 * i + 2, 2 * j:2 * j + 2] = X.T
        for v in range(n):
            w = (v + 1) % n
            M[2 * v:2 * v + 2, 2 * w:2 * w + 2] = X
            M[2 * w:2 * w + 2, 2 * v:2 * v + 2] = X.T
        return M

    entries = [(a, b) for a in range(2) for b in range(2)]
    for vals in itertools.product(range(p), repeat=4):
        X = np.array([[vals[0], vals[1]], [vals[2], vals[3]]], dtype=np.int64)
        r = _rank_mod_p_small(build(X), p)
        if best is None or r < best:
            best, best_X = r, X
            if best == n:
                break
    return {"n": n, "field_p": p, "d": 2, "min_rank_found": int(best),
            "rank_over_d": float(best) / 2.0, "witness_X": None if best_X is None else best_X.tolist(),
            "achieves_n_over_2_lowerbound": bool(best == n)}


def haemers_integer_fit_rank_bruteforce(A: np.ndarray, p: int) -> dict:
    """Exact minimum rank of a fitting matrix of G over F_p by exhaustive
    enumeration of edge entries (only for very small |E|, e.g. C5, C7, P3, C4, P6)."""
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    if len(edges) > 16:
        return {"n": n, "field_p": p, "skipped": f"{len(edges)} edges > 16"}
    best = None
    best_M = None
    for bits in itertools.product(range(p), repeat=len(edges)):
        M = np.eye(n, dtype=np.int64)
        for (i, j), b in zip(edges, bits):
            M[i, j] = b
            M[j, i] = b
        r = _rank_mod_p_small(M, p)
        if best is None or r < best:
            best, best_M = r, M.copy()
    return {"n": n, "field_p": p, "n_edges": len(edges), "min_rank": int(best),
            "witness_matrix": best_M.tolist()}


# ---------------------------------------------------------------------------
# Harness self-test on synthetic bogus mechanisms
# ---------------------------------------------------------------------------
def selftest_battery() -> dict:
    """Confirm the battery catches each designed failure mode."""
    # A hypothetical valid sub-theta spectral point with phi(C5)=sqrt(5):
    # phi(C7)=3.30, phi(Cbar7)=7/3.30 in the W32.3 window, phi(C7^2)=3.30^2.
    good = {"K2": 1.0, "Kbar2": 2.0, "Kbar3": 3.0, "Kbar4": 4.0, "P3": 2.0, "C4": 2.0,
            "P6": 3.0, "C5": THETA_C5, "C7": 3.30, "Cbar7": 7.0 / 3.30,
            "C5_sq": 5.0, "C7_sq": 3.30 ** 2, "C7_x_Cbar7": 7.0}
    r_good = audit_mechanism("selftest_hypothetical_valid_subtheta_point", "spectral_point", good)
    bad_alpha = {"K2": 1.0, "Kbar2": 2.0, "Kbar3": 3.0, "Kbar4": 4.0, "P3": 2.0, "C4": 2.0,
                 "P6": 3.0, "C5": 2.0, "C7": 3.0, "Cbar7": 2.0,
                 "C5_sq": 5.0, "C7_sq": 10.0, "C7_x_Cbar7": 7.0}
    r_bad = audit_mechanism("selftest_alpha_not_spectral", "spectral_point", bad_alpha)
    bad_sub = dict(good)
    bad_sub["C7_sq"] = THETA_C7 ** 2 + 1.0
    r_sub = audit_mechanism("selftest_supermultiplicative", "spectral_point", bad_sub)
    bad_com = dict(good)
    bad_com["C5"] = 2.1  # C5 gate fails
    r_com = audit_mechanism("selftest_C5_gate", "spectral_point", bad_com)
    return {
        "good_theta_passes": r_good["passed"],
        "alpha_as_spectral_fails": (not r_bad["passed"]) and any(
            c.startswith("submultiplicative") or c.startswith("validity.theta") or c.startswith("gate.W32")
            for c in r_bad["failed_checks"]),
        "alpha_failed_ids": r_bad["failed_checks"],
        "supermultiplicative_fails": (not r_sub["passed"]) and "submultiplicative.C7_sq" in r_sub["failed_checks"],
        "c5_gate_fails": (not r_com["passed"]) and "gate.C5_ge_sqrt5" in r_com["failed_checks"],
    }
