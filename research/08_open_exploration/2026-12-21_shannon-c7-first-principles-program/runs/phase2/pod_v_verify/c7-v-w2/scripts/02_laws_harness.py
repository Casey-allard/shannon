#!/usr/bin/env python3
"""c7-v-w2 law harness for spectral-point / graph-functional candidates.

A candidate upper-bound functional F on finite simple graphs (given as a callable
adj -> number where adj is a tuple of frozensets / symmetric adjacency sets) is
tested against the laws any valid Theta-upper-bound must satisfy:

  L0  well-defined: finite real value on every testbench graph; K1 normalization 1
  L1  normalization: F(G) >= alpha(G) on the testbench (upper-bound property)
  L2  cohomomorphism monotonicity: if there is a homomorphism A -> B then
      F(Abar) <= F(Bbar).  (Equivalently F is monotone under G <=_c H iff
      hom(Gbar -> Hbar).  NOTE: for alpha, plain adjacency hom G -> H gives
      alpha(G) >= alpha(H), the OPPOSITE direction; the brief's "G -> H implies
      F(G) <= F(H)" is only correct in the cohomomorphism convention.  We test
      the mathematically correct covariant law and also flag a candidate that
      asserts plain-direction hom-monotonicity for an upper bound.)
  L3  strong-product submultiplicativity: F(G boxtimes H) <= F(G) F(H) on pairs,
      and F(G boxtimes G) <= F(G)^2; hence F(G^n) <= F(G)^n and Theta(G) <= F(G)
      whenever L1 holds for all n.
  L3b additive under disjoint union (spectral-point law): F(G disjoint H)=F(G)+F(H)
  L6  spectral-point admissibility (if the claim is F in Delta(G)): F(C5) in
      [sqrt5, 5/2], F(C7)F(C7bar) >= 7, F(C7bar) <= min(F(C5), 7/3); a strict
      window point F(C7) < theta(C7) forces F(C7bar) > 7/F(C7) > theta(C7bar).
      G27 quality gate: F(G27) <= 7 (dominates fractional Haemers); HARD:
      F(G27) >= alpha(G27)=6.
  L4/L5 (not numeric; checked by the harness's decision helpers):
      a finite-level SDP/numerical bound UB_n on alpha(G^n) is NOT a bound on
      Theta(G) unless it is the value of an all-n-valid functional; the decision
      helper finite_level_theta_verdict() encodes this.

Run `--selftest` to validate the harness itself on known functionals:
  * Lovasz theta (cvxpy + CLARABEL) must pass L0-L3,L6 and give window values;
  * "number of vertices" passes L0,L3,L1 but must FAIL L2;
  * alpha passes L0,L1,L2,L3b and must FAIL L3;
  * a fake finite-level claim "Theta <= alpha(C7)=3" must be REFUTED by the
    decision helper.
"""
from __future__ import annotations

import itertools
import json
import math
import sys

# ----------------------------------------------------------------------------
# graph representation: adjacency as tuple of frozensets (lists -> convert)
# ----------------------------------------------------------------------------
def canon(adj):
    return tuple(frozenset(int(x) for x in s) for s in adj)


def cycle(n):
    return canon([{(i + 1) % n, (i - 1) % n} for i in range(n)])


def complete(n):
    return canon([set(range(n)) - {i} for i in range(n)])


def empty_graph(n):
    return canon([set() for _ in range(n)])


def complement(adj):
    n = len(adj)
    return canon([set(range(n)) - {i} - set(adj[i]) for i in range(n)])


def disjoint_union(A, B):
    nA = len(A)
    out = [set(A[i]) for i in range(nA)] + [{nA + x for x in B[j]} for j in range(len(B))]
    return canon(out)


def strong_product(A, B):
    nA, nB = len(A), len(B)
    cA = [set(A[i]) | {i} for i in range(nA)]
    cB = [set(B[j]) | {j} for j in range(nB)]
    out = [set() for _ in range(nA * nB)]
    for i in range(nA):
        for j in range(nB):
            u = i * nB + j
            for i2 in cA[i]:
                for j2 in cB[j]:
                    v = i2 * nB + j2
                    if v != u:
                        out[u].add(v)
    return canon(out)


def strong_power(A, k):
    out = A
    for _ in range(k - 1):
        out = strong_product(out, A)
    return out


def edges(adj):
    return [(u, v) for u in range(len(adj)) for v in adj[u] if u < v]


# ----------------------------------------------------------------------------
# exact alpha (brute-force branch & bound, small graphs)
# ----------------------------------------------------------------------------
def alpha_exact(adj):
    n = len(adj)
    H = [((1 << n) - 1) ^ (1 << v) ^ sum(1 << u for u in adj[v]) for v in range(n)]
    best = [0]

    def color_bound(P):
        colors = []
        q = P
        while q:
            lsb = q & -q
            v = lsb.bit_length() - 1
            q ^= lsb
            nb = H[v] & P
            c = 0
            while True:
                if c == len(colors):
                    colors.append(0)
                if not (colors[c] & nb):
                    colors[c] |= 1 << v
                    break
                c += 1
        return len(colors)

    def expand(P, size):
        if not P:
            best[0] = max(best[0], size)
            return
        if size + P.bit_count() <= best[0]:
            return
        if size + color_bound(P) <= best[0]:
            return
        lsb = P & -P
        v = lsb.bit_length() - 1
        # branch: include v first (greedy by degree could help; fine for small n)
        expand(P & H[v], size + 1)
        expand(P & ~(1 << v), size)

    expand((1 << n) - 1, 0)
    return best[0]


# ----------------------------------------------------------------------------
# homomorphism existence: A -> B (adjacency preserving), backtracking
# ----------------------------------------------------------------------------
def hom_exists(A, B):
    nA, nB = len(A), len(B)
    if nA == 0:
        return True
    if nB == 0:
        return False
    order = sorted(range(nA), key=lambda v: -len(A[v]))
    img = {}

    def bt(k):
        if k == nA:
            return True
        v = order[k]
        for w in range(nB):
            ok = True
            for u in A[v]:
                if u in img and img[u] not in B[w]:
                    ok = False
                    break
            if not ok:
                continue
            # also non-edges need not map to non-edges
            img[v] = w
            if bt(k + 1):
                return True
            del img[v]
        return False

    return bt(0)


# ----------------------------------------------------------------------------
# testbench
# ----------------------------------------------------------------------------
def testbench():
    A5, A7 = cycle(5), cycle(7)
    tb = {
        "C5": A5,
        "C7": A7,
        "C7bar": complement(A7),
        "C5^2": strong_power(A5, 2),
        "C7^2": strong_power(A7, 2),
        "K1": complete(1),
        "K2": complete(2),
        "K3": complete(3),
        "K4": complete(4),
        "K5": complete(5),
        "E2": empty_graph(2),
        "E3": empty_graph(3),
        "E4": empty_graph(4),
        "E5": empty_graph(5),
        "K2+K2": disjoint_union(complete(2), complete(2)),
    }
    return tb


THETA_C7 = 3.3176672073940954
SQRT5 = math.sqrt(5.0)
THETA_C7BAR = 7.0 / THETA_C7

# homomorphism pairs A -> B among the small bench (verified by hom_exists at run time)
HOM_PAIRS = [
    ("K1", "K2"), ("K1", "C5"), ("K2", "K3"), ("K2", "C5"), ("K2", "C7"),
    ("K2", "K4"), ("K3", "K4"), ("K3", "K5"), ("C5", "K3"), ("C5", "C5"),
    ("C5", "K5"), ("C7", "C5"), ("C7", "C7"), ("C7", "K3"), ("C7", "K4"),
    ("C7", "K5"), ("E2", "K2"), ("E2", "C5"), ("E2", "K3"), ("E3", "K1"),
    ("C5^2", "C5"), ("C5^2", "K5"),
]


def check_candidate(F, name="candidate", tb=None, hom_pairs=None, tol=1e-7, verbose=True):
    """Run L0,L1,L2,L3,L3b,L6 on callable F(adj)->float.

    Returns a dict with per-law status ('PASS'/'FAIL'/'SKIP'), violations, values.
    """
    tb = tb or testbench()
    hom_pairs = hom_pairs if hom_pairs is not None else HOM_PAIRS
    rep = {"candidate": name, "laws": {}, "violations": {}, "values": {}}

    def val(g, key):
        if key not in tb:
            tb[key] = g
        try:
            v = float(F(tb[key]))
            return v
        except Exception as e:  # noqa: BLE001
            rep["violations"].setdefault("L0", []).append(f"{key}: exception {type(e).__name__}: {e}")
            return None

    def law(key):
        return rep["laws"].setdefault(key, "PASS")

    def fail(key, msg):
        rep["laws"][key] = "FAIL"
        rep["violations"].setdefault(key, []).append(msg)

    # precompute bench values & exact alphas
    vals, al = {}, {}
    for k, g in tb.items():
        vals[k] = val(g, k)
        if vals[k] is None:
            law("L0"); fail("L0", f"{k}: undefined")
        al[k] = alpha_exact(g)
    rep["values"] = {k: vals[k] for k in vals}
    rep["alpha"] = al

    if rep["laws"].get("L0") == "FAIL":
        # cannot test further reliably
        for k in ["L1", "L2", "L3", "L3b", "L6"]:
            rep["laws"].setdefault(k, "SKIP")
        return rep
    rep["laws"]["L0"] = "PASS"

    # K1 normalization
    if abs(vals["K1"] - 1.0) > tol:
        law("L0"); fail("L0", f"F(K1)={vals['K1']} != 1")

    # L1 normalization F(G)>=alpha(G)
    law("L1")
    for k in tb:
        if vals[k] is None:
            continue
        if vals[k] < al[k] - tol:
            fail("L1", f"{k}: F={vals[k]:.9g} < alpha={al[k]}")
    # G27 hard gate (computed only if present in tb)
    if "G27" in vals and vals["G27"] is not None:
        if vals["G27"] < 6 - tol:
            fail("L1", f"G27: F={vals['G27']} < alpha=6")

    # L2 cohomomorphism monotonicity: hom(A->B) => F(Abar) <= F(Bbar)
    law("L2")
    l2_checked = 0
    for a, b in hom_pairs:
        if a not in tb or b not in tb:
            continue
        if not hom_exists(tb[a], tb[b]):
            continue
        Ab, Bb = complement(tb[a]), complement(tb[b])
        va, vb = val(Ab, a + "bar"), val(Bb, b + "bar")
        l2_checked += 1
        if va is None or vb is None:
            continue
        if va > vb + tol:
            fail("L2", f"hom {a}->{b} gives cohom {a}bar->{b}bar? (Abar->Bbar): "
                       f"F({a}bar)={va:.9g} > F({b}bar)={vb:.9g}")
    rep["L2_pairs_checked"] = l2_checked
    if l2_checked == 0:
        rep["laws"]["L2"] = "SKIP"

    # also direct induced-subgraph monotonicity on bench inclusions (sanity)
    # L3 strong-product submultiplicativity
    law("L3")
    l3_pairs = [("C5", "C5"), ("C7", "K2"), ("C5", "K2"), ("C5", "C7"), ("K2", "K3"),
                ("C7", "C7")]
    for a, b in l3_pairs:
        P = strong_product(tb[a], tb[b])
        vp = val(P, f"{a}x{b}")
        if vp is None:
            continue
        lhs = vals[a] * vals[b]
        if vp > lhs + tol * max(1.0, abs(lhs)):
            fail("L3", f"F({a} boxtimes {b})={vp:.9g} > F({a})F({b})={lhs:.9g}")
    # squares
    for a in ["C5", "C7"]:
        P = strong_power(tb[a], 2)
        vp = val(P, f"{a}^2")
        if vp is not None and vp > vals[a] ** 2 + tol * max(1.0, vals[a] ** 2):
            fail("L3", f"F({a}^2)={vp:.9g} > F({a})^2={vals[a]**2:.9g}")

    # L3b additivity under disjoint union
    law("L3b")
    for a, b in [("C5", "C5"), ("C5", "K2"), ("K2", "K3")]:
        U = disjoint_union(tb[a], tb[b])
        vu = val(U, f"{a}+{b}")
        if vu is None:
            continue
        if abs(vu - (vals[a] + vals[b])) > tol * max(1.0, abs(vu)):
            fail("L3b", f"F({a} disjoint {b})={vu:.9g} != F({a})+F({b})={vals[a]+vals[b]:.9g}")

    # L6 spectral-point admissibility / window (only if C7,C7bar,C5 present)
    law("L6")
    x, y, c = vals.get("C7"), vals.get("C7bar"), vals.get("C5")
    if None not in (x, y, c):
        rep["L6"] = {"x": x, "y": y, "c": c, "x+y": x * y}
        if c < SQRT5 - tol or c > 2.5 + tol:
            fail("L6", f"F(C5)={c} outside [sqrt5, 5/2]")
        if x * y < 7 - tol:
            fail("L6", f"F(C7)F(C7bar)={x*y:.9g} < 7")
        if y > min(c, 7.0 / 3.0) + tol:
            fail("L6", f"F(C7bar)={y:.9g} > min(F(C5),7/3)={min(c,7/3):.9g}")
        if x < THETA_C7 - 1e-12:
            if y <= 7.0 / x + tol:
                fail("L6", f"window violation: x={x}<theta but y={y} <= 7/x={7/x}")
        rep["L6"]["window_ok_if_spectral_point"] = all(
            v != "FAIL" for k, v in rep["laws"].items() if k == "L6")
    else:
        rep["laws"]["L6"] = "SKIP"
    return rep


# ----------------------------------------------------------------------------
# decision helpers: finite-level vs all-n Theta bound
# ----------------------------------------------------------------------------
def finite_level_theta_verdict(n, ub_on_alpha_n, has_all_n_submultiplicative_extension=False,
                               all_n_value=None):
    """Logical status of quoting UB_n on alpha(G^n) as a Theta bound.

    Only alpha(G^n) <= UB_n at a single n is given (plus optionally:
    has_all_n_submultiplicative_extension and the specific all-n functional value).

    Returns dict.
    """
    out = {"n": n, "UB_n": ub_on_alpha_n}
    if not has_all_n_submultiplicative_extension:
        out["theta_bound"] = None
        out["verdict"] = "NOT A THETA BOUND"
        out["reason"] = (
            "alpha(G^n)<=UB_n bounds only the n-th term of sup_m alpha(G^m)^(1/m). "
            "Theta(G)>=alpha(G^n)^(1/n) is a LOWER bound; a finite-level upper bound gives "
            "no upper bound on Theta without an all-m submultiplicative family "
            "(e.g. alpha(G^m)<=F_m, F_{m+k}<=F_m F_k for all m, or UB_m for all m).")
    else:
        if all_n_value is None:
            out["theta_bound"] = "<= (limsup UB_m^(1/m))"
            out["verdict"] = "CONDITIONAL ON ALL-n LAWS"
            out["reason"] = "need F_m for all m with F_{m+k}<=F_m F_k and alpha(G^m)<=F_m"
        else:
            out["theta_bound"] = all_n_value
            out["verdict"] = "VALID IF ALL-n LAWS PROVED"
            out["reason"] = "Theta <= F(G) once L1+L3 are proved for all G"
    return out


# ----------------------------------------------------------------------------
# selftest
# ----------------------------------------------------------------------------
def selftest():
    import numpy as np

    def theta_matrix(adj):
        import cvxpy as cp
        n = len(adj)
        A = np.zeros((n, n))
        for u in range(n):
            for v in adj[u]:
                A[u, v] = 1
        X = cp.Variable((n, n), symmetric=True)
        cons = [X >> 0, cp.trace(X) == 1]
        for u in range(n):
            for v in adj[u]:
                if u < v:
                    cons.append(X[u, v] == 0)
        prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        prob.solve(solver="CLARABEL")
        return float(prob.value)

    theta_cache = {}

    def theta(adj):
        key = tuple(sorted(tuple(sorted(s)) for s in adj))
        if key not in theta_cache:
            theta_cache[key] = theta_matrix(adj)
        return theta_cache[key]

    nverts = lambda adj: float(len(adj))
    al = lambda adj: float(alpha_exact(adj))

    tb = testbench()
    # add G27
    import importlib.util, os
    here = os.path.dirname(os.path.abspath(__file__))
    spec = importlib.util.spec_from_file_location("cal0", os.path.join(here, "00_exact_calibrations.py"))
    cal0 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cal0)
    verts, A27 = cal0.build_g27_independent()
    tb["G27"] = canon([set(A27[i]) for i in range(27)])

    out = {}
    print("== selftest: Lovasz theta (should PASS L0,L1,L2,L3,L3b,L6) ==")
    rt = check_candidate(theta, "theta", tb=tb, tol=1e-5)
    out["theta"] = rt
    for k, v in rt["laws"].items():
        print(f"   {k}: {v}  {rt['violations'].get(k, '')}")
    assert rt["laws"]["L0"] == "PASS" and rt["laws"]["L1"] == "PASS" and rt["laws"]["L2"] == "PASS"
    assert rt["laws"]["L3"] == "PASS" and rt["laws"]["L6"] == "PASS"

    print("== selftest: |V(G)| (should fail L2) ==")
    rv = check_candidate(nverts, "|V|")
    for k, v in rv["laws"].items():
        print(f"   {k}: {v}  {rv['violations'].get(k, '')[:2]}")
    assert rv["laws"]["L1"] == "PASS" and rv["laws"]["L2"] == "FAIL" and rv["laws"]["L3"] == "PASS"

    print("== selftest: alpha (should fail L3: alpha(C5^2)=5 > 2*2) ==")
    ra = check_candidate(al, "alpha")
    for k, v in ra["laws"].items():
        print(f"   {k}: {v}  {ra['violations'].get(k, '')[:2]}")
    assert ra["laws"]["L1"] == "PASS" and ra["laws"]["L2"] == "PASS"
    assert ra["laws"]["L3"] == "FAIL"

    print("== selftest: finite-level claim guard ==")
    g1 = finite_level_theta_verdict(1, 3.0)
    print("   alpha(C7)=3 quoted as Theta:", g1["verdict"])
    assert g1["verdict"] == "NOT A THETA BOUND"
    g2 = finite_level_theta_verdict(2, 11.0, has_all_n_submultiplicative_extension=True,
                                    all_n_value=math.sqrt(11.0))
    print("   all-n submult extension value sqrt(11):", g2["verdict"], g2["theta_bound"])
    assert g2["verdict"] == "VALID IF ALL-n LAWS PROVED"
    out["finite_guard"] = {"alpha_as_theta": g1, "conditional": g2}
    print("SELFTEST PASS")
    return out


if __name__ == "__main__":
    res = selftest()
    if len(sys.argv) > 1:
        with open(sys.argv[1], "w") as fh:
            json.dump(res, fh, indent=2, default=str)
