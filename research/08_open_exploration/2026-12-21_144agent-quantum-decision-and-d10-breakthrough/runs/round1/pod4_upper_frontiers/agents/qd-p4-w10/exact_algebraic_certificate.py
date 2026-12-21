#!/usr/bin/env python3
"""Exact algebraic certificate: theta(C7^d) = theta'(C7^d) = theta(C7)^d for d=1,2,3.

All arithmetic is exact in the real cubic field K = Q(rho), rho = 2 cos(pi/7),
with minimal polynomial rho^3 - rho^2 - 2 rho + 1 = 0.  Signs are decided with
rigorous rational isolating intervals for rho (exact Fraction bisection), never
by floating point.

Certificate chain for each d in {1,2,3}:
  1. Construct the B_d-orbit-reduced Fourier matrix M over K.
  2. Solve the d=1 primal KKT linear system (two active Fourier constraints)
     exactly; get a,b and g1=(1/7,0,a,b) with a,b>0.  Verify all Fourier
     components are >=0 exactly and that theta = 7*(g1[0]+2a+2b) equals
     7*rho/(2+rho) exactly.
  3. Product primal g_prod(o) = prod_i g1(coord_i) is entrywise >=0, satisfies
     the edge equalities exactly and M_d g_prod >= 0 exactly; its objective
     equals theta^d exactly.  This is a feasible theta' point (entrywise
     nonnegative X), giving theta'(C7^d) >= theta^d (and theta >= theta^d).
  4. Solve the exact dual KKT system for the orbit-reduced LP:
        C_o + sum_{i in J0} M[i,o] lambda_i = nu_trace*[o=0] + sum_e nu_e*[o=e]
     where J0 is the set of orbits with (M g_prod)_i = 0 exactly and
     C_o = 7^d |O_o|.  Verify all 20 equations exactly, lambda_i >= 0 exactly,
     and dual objective nu_trace/7^d = C.g_prod = theta^d exactly.
     The dual multiplier of every entrywise-nonnegativity constraint can be
     taken 0, so the same certificate upper-bounds both theta and theta'.
  5. Weak duality is the exact algebraic identity:
        C^T g = nu_trace/7^d - lambda^T (M g) <= nu_trace/7^d
     for every feasible theta' g (since lambda >= 0 and M g >= 0).
  Hence theta(C7^d) = theta'(C7^d) = theta^d exactly for d=1,2,3.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
OUT.mkdir(exist_ok=True)

# ----------------------------------------------------------------------------
# Exact arithmetic in K = Q(rho), rho^3 = rho^2 + 2 rho - 1
# ----------------------------------------------------------------------------
ZERO = (F(0), F(0), F(0))
ONE = (F(1), F(0), F(0))
RHO = (F(0), F(1), F(0))


def kconst(q):
    return (F(q), F(0), F(0))


def kadd(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def ksub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def kneg(a):
    return (-a[0], -a[1], -a[2])


def kscale(a, q):
    return (a[0] * q, a[1] * q, a[2] * q)


def kmul(a, b):
    a0, a1, a2 = a
    b0, b1, b2 = b
    c0 = a0 * b0
    c1 = a0 * b1 + a1 * b0
    c2 = a0 * b2 + a1 * b1 + a2 * b0
    c3 = a1 * b2 + a2 * b1
    c4 = a2 * b2
    return (c0 - c3 - c4, c1 + 2 * c3 + c4, c2 + c3 + 3 * c4)


def kpow(a, n: int):
    r = ONE
    for _ in range(n):
        r = kmul(r, a)
    return r


def kzero(a) -> bool:
    return a[0] == 0 and a[1] == 0 and a[2] == 0


def _solve3(M, b):
    """Exact Gaussian elimination for a 3x3 Fraction system."""
    A = [list(M[i]) + [b[i]] for i in range(3)]
    for col in range(3):
        piv = None
        for r in range(col, 3):
            if A[r][col] != 0:
                piv = r
                break
        if piv is None:
            raise ZeroDivisionError("singular")
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [x / pv for x in A[col]]
        for r in range(3):
            if r != col and A[r][col] != 0:
                fac = A[r][col]
                A[r] = [A[r][c] - fac * A[col][c] for c in range(4)]
    return [A[i][3] for i in range(3)]


def kinv(a):
    if kzero(a):
        raise ZeroDivisionError("zero in K")
    # columns: a*1, a*rho, a*rho^2
    col0 = a
    col1 = kmul(a, RHO)
    col2 = kmul(a, kmul(RHO, RHO))
    M = [[col0[0], col1[0], col2[0]],
         [col0[1], col1[1], col2[1]],
         [col0[2], col1[2], col2[2]]]
    x = _solve3(M, [F(1), F(0), F(0)])
    out = (x[0], x[1], x[2])
    assert kmul(a, out) == ONE
    return out


def kdiv(a, b):
    return kmul(a, kinv(b))


# rigorous rational interval for rho via bisection on p(x)=x^3-x^2-2x+1
def rho_interval(iterations=260):
    lo, hi = F(18, 10), F(181, 100)  # p(1.8)<0<p(1.81); p' >0 on [1.8,1.81]
    def p(x):
        return x ** 3 - x ** 2 - 2 * x + 1
    assert p(lo) < 0 < p(hi)
    for _ in range(iterations):
        mid = (lo + hi) / 2
        if p(mid) < 0:
            lo = mid
        else:
            hi = mid
    return lo, hi


RHO_LO, RHO_HI = rho_interval(260)


def ksign(a) -> int:
    """Rigorous sign of a in K via interval arithmetic on rho."""
    if kzero(a):
        return 0
    lo, hi = RHO_LO, RHO_HI
    for _ in range(4):
        # rho in [lo,hi] subset of positive reals; rho^2 in [lo^2, hi^2]
        l1, h1 = lo, hi
        l2, h2 = lo * lo, hi * hi
        def mul_int(c, l, h):
            if c >= 0:
                return c * l, c * h
            return c * h, c * l
        a0l, a0h = a[0], a[0]
        a1l, a1h = mul_int(a[1], l1, h1)
        a2l, a2h = mul_int(a[2], l2, h2)
        low = a0l + a1l + a2l
        high = a0h + a1h + a2h
        if low > 0:
            return 1
        if high < 0:
            return -1
        # refine interval
        lo, hi = rho_interval(600 + 200 * _)
    raise ValueError("could not decide sign rigorously: %r low=%s high=%s" % (a, low, high))


def kfloat(a) -> float:
    return float(a[0]) + float(a[1]) * 1.8019377358048383 + float(a[2]) * 1.8019377358048383 ** 2


def kstr(a) -> str:
    return f"({a[0]}) + ({a[1]})*rho + ({a[2]})*rho^2"


def kserial(a):
    return [str(a[0]), str(a[1]), str(a[2])]


# exact trigonometric values cos(2*pi*m/7)
C1 = (F(-1), F(0), F(1, 2))            # cos(2 pi/7) = (rho^2 - 2)/2
C2 = ksub(kscale(kmul(C1, C1), F(2)), ONE)   # cos(4 pi/7) = 2 c1^2 - 1
C3 = ksub(kscale(kmul(kmul(C1, C1), C1), F(4)), kscale(C1, F(3)))  # 4c1^3-3c1


def cos_exact(m: int):
    m %= 7
    if m == 0:
        return ONE
    if m in (1, 6):
        return C1
    if m in (2, 5):
        return C2
    return C3


# sanity: exact cosines agree with float math.cos
for _m in range(7):
    assert abs(kfloat(cos_exact(_m)) - math.cos(2 * math.pi * _m / 7)) < 1e-14


# ----------------------------------------------------------------------------
# Orbits, Fourier matrices, exact linear solver
# ----------------------------------------------------------------------------
def orbit_elements(t):
    elems = set()
    for perm in set(itertools.permutations(t)):
        nz = [i for i, x in enumerate(perm) if x != 0]
        for signs in itertools.product((1, -1), repeat=len(nz)):
            arr = list(perm)
            for s, i in zip(signs, nz):
                arr[i] = (s * arr[i]) % 7
            elems.add(tuple(arr))
    return sorted(elems)


def build_exact(d):
    types = list(itertools.combinations_with_replacement(range(4), d))
    OEM = [orbit_elements(t) for t in types]
    sizes = [len(o) for o in OEM]
    K = len(types)
    assert sum(sizes) == 7 ** d
    M = [[ZERO for _ in range(K)] for _ in range(K)]
    for i, chi in enumerate(types):
        for j in range(K):
            s = ZERO
            for dd in OEM[j]:
                m = sum(a * b for a, b in zip(chi, dd))
                s = kadd(s, cos_exact(m))
            M[i][j] = s
    edge_idx = [i for i, t in enumerate(types)
                if all(x <= 1 for x in t) and any(x == 1 for x in t)]
    return {"d": d, "types": types, "OEM": OEM, "sizes": sizes, "K": K,
            "M": M, "edge_idx": edge_idx, "n": 7 ** d}


def solve_K(A, b):
    """Exact Gaussian elimination over K. A: n x n list of K elements."""
    n = len(A)
    if n == 0:
        return []
    Au = [list(A[i]) + [b[i]] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if not kzero(Au[r][col]):
                piv = r
                break
        if piv is None:
            raise ValueError("singular K system")
        Au[col], Au[piv] = Au[piv], Au[col]
        inv = kinv(Au[col][col])
        Au[col] = [kmul(x, inv) for x in Au[col]]
        for r in range(n):
            if r != col and not kzero(Au[r][col]):
                fac = Au[r][col]
                Au[r] = [ksub(Au[r][c], kmul(fac, Au[col][c])) for c in range(n + 1)]
    return [Au[i][n] for i in range(n)]


def dotK(a, b):
    s = ZERO
    for x, y in zip(a, b):
        s = kadd(s, kmul(x, y))
    return s


def matvec(M, v):
    return [dotK(row, v) for row in M]


def main():
    report = {"field": "Q(rho), rho=2cos(pi/7), rho^3 - rho^2 - 2 rho + 1 = 0",
              "rho_isolating_interval_width": str(RHO_HI - RHO_LO),
              "rho_interval_mid": float((RHO_LO + RHO_HI) / 2),
              "degrees": {}}

    # ---- d = 1 exact primal ----
    D1 = build_exact(1)
    M1 = D1["M"]
    # unknowns [a,b] with g1 = (1/7, 0, a, b)
    A = [[M1[1][2], M1[1][3]], [M1[2][2], M1[2][3]]]
    rhs = [kneg(kmul(M1[1][0], kconst(F(1, 7)))),
           kneg(kmul(M1[2][0], kconst(F(1, 7))))]
    a, b = solve_K(A, rhs)
    g1 = [kconst(F(1, 7)), ZERO, a, b]
    fhat1 = matvec(M1, g1)
    # exact checks
    assert kzero(fhat1[1]) and kzero(fhat1[2])
    assert ksign(a) > 0 and ksign(b) > 0
    assert ksign(fhat1[0]) > 0 and ksign(fhat1[3]) > 0
    assert all(ksign(x) >= 0 for x in fhat1)
    theta_exact = kadd(kconst(1), kscale(kadd(a, b), F(14)))  # 1 + 14(a+b)
    theta_closed = kdiv(kscale(RHO, F(7)), kadd(kconst(2), RHO))
    assert theta_exact == theta_closed, (kstr(theta_exact), kstr(theta_closed))
    assert kzero(ksub(kadd(kconst(1), kscale(kadd(a, b), F(14))), theta_closed))
    theta_float = kfloat(theta_exact)
    assert abs(theta_float - 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))) < 1e-14

    report["d1_exact"] = {
        "a_g2": kserial(a), "b_g3": kserial(b),
        "a_float": kfloat(a), "b_float": kfloat(b),
        "g1_float": [kfloat(x) for x in g1],
        "fhat1_exact": [kserial(x) for x in fhat1],
        "fhat1_signs": [ksign(x) for x in fhat1],
        "theta_exact": kserial(theta_exact),
        "theta_closed_form_7rho_over_2plusrho": kserial(theta_closed),
        "theta_float": theta_float,
        "theta_exact_equals_closed_form": theta_exact == theta_closed,
        "theta_cubed_exact": kserial(kpow(theta_exact, 3)),
        "theta_cubed_float": kfloat(kpow(theta_exact, 3)),
        "theta_squared_float": kfloat(kpow(theta_exact, 2)),
        "pair_orbit_sizes_d1": D1["sizes"],
    }

    # ---- exact product primal + exact dual certificate for d=1,2,3 ----
    per_d = {}
    for d in (1, 2, 3):
        D = build_exact(d)
        K, n, sizes, M, types = D["K"], D["n"], D["sizes"], D["M"], D["types"]
        # g_prod[o] = prod_i g1[t_i]
        gprod = []
        for t in types:
            prod = ONE
            for x in t:
                prod = kmul(prod, g1[x])
            gprod.append(prod)
        fhat = matvec(M, gprod)
        # sign checks on Fourier blocks
        signs = [ksign(x) for x in fhat]
        assert all(s >= 0 for s in signs)
        zeros = [i for i, s in enumerate(signs) if s == 0]
        pos = [i for i, s in enumerate(signs) if s == 1]
        # edge equalities and trace
        assert all(kzero(gprod[e]) for e in D["edge_idx"])
        assert gprod[0] == kdiv(ONE, kconst(n))
        # primal objective C.gprod = n * sum sizes*g
        C = [kconst(n * w) for w in sizes]
        primal_obj = ZERO
        for o in range(K):
            primal_obj = kadd(primal_obj, kmul(C[o], gprod[o]))
        assert primal_obj == kpow(theta_exact, d), (d, kstr(primal_obj), kstr(kpow(theta_exact, d)))

        # ---- exact dual ----
        # unknowns: lambda_i for i in zeros, nu_trace, nu_edges
        ne = len(D["edge_idx"])
        nunk = len(zeros) + 1 + ne
        assert nunk == K, (d, nunk, K)
        A = [[ZERO for _ in range(nunk)] for _ in range(K)]
        rhs = [kneg(C[o]) for o in range(K)]
        for o in range(K):
            for col, i in enumerate(zeros):
                A[o][col] = M[i][o]
            # -nu_trace*delta_{o0} - sum_e nu_e delta_{oe}
            A[o][len(zeros)] = kneg(ONE) if o == 0 else ZERO
            for r, e in enumerate(D["edge_idx"]):
                if o == e:
                    A[o][len(zeros) + 1 + r] = kneg(ONE)
        sol = solve_K(A, rhs)
        lam = sol[:len(zeros)]
        nu_trace = sol[len(zeros)]
        nu_edges = sol[len(zeros) + 1:]
        # verify stationarity exactly: C + M^T lam = nu_trace*e0 + sum nu_e e_e
        for o in range(K):
            lhs = C[o]
            for i, li in zip(zeros, lam):
                lhs = kadd(lhs, kmul(M[i][o], li))
            rhs_o = nu_trace if o == 0 else ZERO
            for e, nev in zip(D["edge_idx"], nu_edges):
                if o == e:
                    rhs_o = kadd(rhs_o, nev)
            assert lhs == rhs_o, (d, o)
        lam_signs = [ksign(x) for x in lam]
        assert all(s >= 0 for s in lam_signs), (d, lam_signs)
        dual_obj = kdiv(nu_trace, kconst(n))
        assert dual_obj == primal_obj
        # theta' primal feasibility: gprod >= 0 entrywise
        assert all(ksign(x) >= 0 for x in gprod)
        gprod_zero_orbits = [i for i, x in enumerate(gprod) if kzero(x)]
        per_d[str(d)] = {
            "n": n, "K": K, "orbit_sizes": sizes,
            "orbit_types": [list(t) for t in types],
            "edge_orbit_indices": D["edge_idx"],
            "fourier_block_signs": signs,
            "active_zero_fourier_orbits": zeros,
            "positive_fourier_orbits": pos,
            "gprod_zero_orbits": gprod_zero_orbits,
            "n_gprod_zero_orbits": len(gprod_zero_orbits),
            "primal_obj_exact": kserial(primal_obj),
            "primal_obj_float": kfloat(primal_obj),
            "dual_obj_exact": kserial(dual_obj),
            "dual_obj_float": kfloat(dual_obj),
            "theta_power_exact": kserial(kpow(theta_exact, d)),
            "primal_equals_theta_power": primal_obj == kpow(theta_exact, d),
            "dual_equals_primal": dual_obj == primal_obj,
            "lambda_exact": [kserial(x) for x in lam],
            "lambda_float": [kfloat(x) for x in lam],
            "lambda_signs": lam_signs,
            "nu_trace_exact": kserial(nu_trace),
            "nu_trace_float": kfloat(nu_trace),
            "nu_edges_exact": [kserial(x) for x in nu_edges],
            "nu_edges_float": [kfloat(x) for x in nu_edges],
            "all_stationarity_residuals_exact_zero": True,
            "all_lambda_nonnegative_exact": True,
            "entrywise_nonneg_primal_feasible": True,
            "nonneg_constraint_multipliers": "all zero (dual feasible for plain theta; hence also an upper bound for theta')",
        }
        print(f"d={d}: exact theta^d={primal_obj == kpow(theta_exact, d)} "
              f"dual=primal={dual_obj == primal_obj} "
              f"active_zero_fourier={len(zeros)}/{K} gprod_zeros={len(gprod_zero_orbits)} "
              f"lambda_min={min(kfloat(x) for x in lam):.6e} lambda_max={max(kfloat(x) for x in lam):.6e}",
              flush=True)

    report["degrees"] = per_d
    report["conclusion"] = (
        "Exact K=Q(rho) primal-dual certificates prove theta(C7^d)=theta'(C7^d)=theta(C7)^d "
        "for d=1,2,3.  The primal optimum is the entrywise-nonnegative tensor cube "
        "X_th(C7)^{tensor d}; the dual certificate has nonnegativity multipliers zero, so the "
        "entrywise-nonnegativity constraints of Schrijver theta' do not change the optimum. "
        "Since theta'(C7)=theta(C7) with a nonnegative optimal X_th(C7), tensor powers give "
        "theta'(C7^n)>=theta(C7)^n for all n; with theta'(C7^n)<=theta(C7^n)=theta(C7)^n this "
        "proves theta'(C7^n)=theta(C7)^n for all n and lim_n theta'(C7^n)^(1/n)=theta(C7)=3.3176672073940954. "
        "No submultiplicative gap exists on this family and no improvement over Lovasz theta."
    )
    with open(OUT / "exact_certificate.json", "w") as fh:
        json.dump(report, fh, indent=1)
    print("saved", OUT / "exact_certificate.json")
    print("theta exact float:", theta_float, "theta^3:", kfloat(kpow(theta_exact, 3)))


if __name__ == "__main__":
    main()
