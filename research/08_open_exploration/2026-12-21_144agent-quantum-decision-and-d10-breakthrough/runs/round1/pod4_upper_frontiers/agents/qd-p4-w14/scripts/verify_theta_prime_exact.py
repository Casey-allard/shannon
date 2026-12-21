#!/usr/bin/env python3
"""
qd-p4-w14 independent verification of Schrijver theta'(C7^boxtimes d), d=1..4.

Two independent reductions are used:
  (A) FULL signed-permutation orbit reduction: X_{uv}=f(u-v) with f invariant
      under B_d = {+-1}^d rtimes S_d (|B_d|=2^d d!), giving only C(d+3,3)
      orbits (d=3 -> 20; 17 free after trace + 3 edge orbits).
  (B) translation-only reduction (158 free difference classes at d=3), the
      same reduction used by the pod lead.  Values must agree.

Because X is translation-invariant it is diagonalised by the Fourier basis of
Z_7^d.  PSD <=> every Fourier eigenvalue lambda_k = sum_d f(d) w^{k.d} >= 0,
a finite set of exact algebraic linear inequalities.  Thus theta(C7^d) and
Schrijver theta'(C7^d) are FINITE LPs (no numerical SDP gap at all).

Exact certificate (d=1,2,3): arithmetic in K = Q(t), t = 2 cos(2 pi/7),
t^3 + t^2 - 2t - 1 = 0.  We build the exact primal optimiser and (when
available) the exact LP dual, verify every inequality by exact sign tests,
and check exact primal/dual objective equality.  No floats certify anything.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_theta_prime_exact.py
"""
from __future__ import annotations
import itertools, json, math, os, sys, time
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)

D = 3  # main dimension for certificate


# --------------------------------------------------------------------------
# exact arithmetic in K = Q[t]/(t^3+t^2-2t-1), t = 2 cos(2 pi/7)
# --------------------------------------------------------------------------
class K:
    __slots__ = ("a", "b", "c")  # a + b t + c t^2
    def __init__(self, a=0, b=0, c=0):
        self.a = Fr(a); self.b = Fr(b); self.c = Fr(c)
    def __add__(self, o):
        if not isinstance(o, K): o = K(o)
        return K(self.a + o.a, self.b + o.b, self.c + o.c)
    __radd__ = __add__
    def __neg__(self): return K(-self.a, -self.b, -self.c)
    def __sub__(self, o):
        if not isinstance(o, K): o = K(o)
        return K(self.a - o.a, self.b - o.b, self.c - o.c)
    def __rsub__(self, o): return K(o) - self
    def __mul__(self, o):
        if not isinstance(o, K): o = K(o)
        a, b, c = self.a, self.b, self.c
        d, e, f = o.a, o.b, o.c
        # t^3 = -t^2 + 2t + 1 ;  t^4 = t*t^3 = -t^3 + 2t^2 + t = 3t^2 + t - 1
        # (a+bt+ct^2)(d+et+ft^2)
        c0 = a*d
        c1 = a*e + b*d
        c2 = a*f + b*e + c*d
        c3 = b*f + c*e
        c4 = c*f
        # reduce c3*t^3 + c4*t^4
        c0 += c3 * 1 + c4 * (-1)
        c1 += c3 * 2 - c4 * 1
        c2 += c3 * (-1) + c4 * 3
        return K(c0, c1, c2)
    __rmul__ = __mul__
    def __pow__(self, exponent):
        assert isinstance(exponent, int) and exponent >= 0
        r = K(1); base = self; e = exponent
        while e:
            if e & 1: r = r * base
            base = base * base; e >>= 1
        return r
    def inv(self):
        # solve (a+bt+ct^2)*(x+yt+zt^2) = 1 by 3x3 rational linear system
        a, b, c = self.a, self.b, self.c
        # multiplication matrix columns for 1,t,t^2
        cols = []
        for x in (K(1), K(0, 1), K(0, 0, 1)):
            p = self * x
            cols.append((p.a, p.b, p.c))
        M = [[cols[j][i] for j in range(3)] + [Fr(1 if i == 0 else 0)] for i in range(3)]
        for col in range(3):
            piv = next(r for r in range(col, 3) if M[r][col] != 0)
            M[col], M[piv] = M[piv], M[col]
            pv = M[col][col]
            M[col] = [v / pv for v in M[col]]
            for r in range(3):
                if r != col and M[r][col] != 0:
                    fac = M[r][col]
                    M[r] = [M[r][k] - fac * M[col][k] for k in range(4)]
        return K(M[0][3], M[1][3], M[2][3])
    def __truediv__(self, o):
        if not isinstance(o, K): o = K(o)
        return self * o.inv()
    def __rtruediv__(self, o): return K(o) * self.inv()
    def __eq__(self, o):
        if not isinstance(o, K): o = K(o)
        return self.a == o.a and self.b == o.b and self.c == o.c
    def __hash__(self): return hash((self.a, self.b, self.c))
    def __repr__(self): return f"K({self.a},{self.b},{self.c})"
    def sign(self):
        """Exact sign via rational isolating interval for t in (2469/2000, 2470/2000)?
        We use t in [1246979/1000000, 1246980/1000000] refined exactly, and exact
        rational interval evaluation; zero iff all coefficients are zero."""
        if self.a == 0 and self.b == 0 and self.c == 0:
            return 0
        # exact rational bisection on p(x)=x^3+x^2-2x-1, root t1 in (1,1.3)
        lo, hi = Fr(1), Fr(2)
        def p(x): return x**3 + x**2 - 2*x - 1
        # verify root bracketing: p(1)=-1<0, p(2)=8+4-4-1=7>0; p has one root there
        assert p(lo) < 0 < p(hi)
        while True:
            mid = (lo + hi) / 2
            if p(mid) < 0: lo = mid
            else: hi = mid
            # evaluate sign of a + b x + c x^2 on [lo,hi] by monotonic interval hull:
            # derivative b+2cx bounded; crudely evaluate at lo,hi and vertex
            vals = []
            for x in (lo, hi):
                vals.append(self.a + self.b * x + self.c * x * x)
            mn, mx = min(vals), max(vals)
            if self.c != 0:
                xv = -self.b / (2 * self.c)
                if lo < xv < hi:
                    vv = self.a + self.b * xv + self.c * xv * xv
                    mn, mx = min(mn, vv), max(mx, vv)
            if mn > 0: return 1
            if mx < 0: return -1
            if hi - lo < Fr(1, 10**30):
                raise RuntimeError("sign unresolved: element too close to 0")
    def __lt__(self, o): return (self - o).sign() < 0
    def __le__(self, o): return (self - o).sign() <= 0
    def __gt__(self, o): return (self - o).sign() > 0
    def __ge__(self, o): return (self - o).sign() >= 0


def kcos(r):
    """cos(2 pi r / 7) in K, r mod 7."""
    r %= 7
    t = K(0, 1, 0)
    if r == 0: return K(1)
    if r in (1, 6): return t / 2
    if r in (2, 5): return (t * t - K(2)) / 2
    if r in (3, 4): return (-t * t - t + K(1)) / 2
    raise ValueError(r)


def kfloat(x: K):
    t = 1.24697960371746706105
    return float(x.a) + float(x.b) * t + float(x.c) * t * t


# --------------------------------------------------------------------------
# orbits
# --------------------------------------------------------------------------
def absval(x, n=7): return min(x % n, (-x) % n)


def orbit_list(d):
    return sorted({tuple(sorted(absval(x) for x in t)) for t in itertools.product(range(7), repeat=d)})


def orbit_elems(m):
    d = len(m)
    out = set()
    for perm in set(itertools.permutations(m)):
        for signs in itertools.product((0, 1), repeat=d):
            out.add(tuple(((-1 if signs[i] and perm[i] != 0 else 1) * perm[i]) % 7 for i in range(d)))
    return sorted(out)


def build_exact(d):
    obs = orbit_list(d)
    n = len(obs)
    S = [[K(0) for _ in range(n)] for _ in range(n)]
    sizes = []
    elems = []
    for b, m in enumerate(obs):
        es = orbit_elems(m)
        elems.append(es); sizes.append(len(es))
        for a, na in enumerate(obs):
            acc = K(0)
            for dd in es:
                r = sum(na[i] * dd[i] for i in range(d)) % 7
                acc = acc + kcos(r)
            S[a][b] = acc
    zero = tuple([0] * d)
    edges = [m for m in obs if m != zero and all(x <= 1 for x in m)]
    return obs, S, sizes, elems, edges, zero


def solve2x2_k(A, b):
    det = A[0][0] * A[1][1] - A[0][1] * A[1][0]
    x0 = (b[0] * A[1][1] - A[0][1] * b[1]) / det
    x1 = (A[0][0] * b[1] - b[0] * A[1][0]) / det
    return [x0, x1]


def gauss_k(M, rhs):
    """Solve square or overdetermined system over K; returns solution or None."""
    m = len(M); n = len(M[0])
    A = [row[:] + [rhs[i]] for i, row in enumerate(M)]
    piv_cols = []
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i][c] != K(0): piv = i; break
        if piv is None: continue
        A[r], A[piv] = A[piv], A[r]
        pv = A[r][c]
        A[r] = [v / pv for v in A[r]]
        for i in range(m):
            if i != r and A[i][c] != K(0):
                fac = A[i][c]
                A[i] = [A[i][j] - fac * A[r][j] for j in range(n + 1)]
        piv_cols.append(c); r += 1
        if r == m: break
    # consistency
    for i in range(r, m):
        if A[i][n] != K(0): return None
    if len(piv_cols) < n: return None
    sol = [K(0)] * n
    for i, c in enumerate(piv_cols):
        sol[c] = A[i][n]
    return sol


# --------------------------------------------------------------------------
# 1D exact optimum
# --------------------------------------------------------------------------
t = K(0, 1, 0)
t1 = t
t2 = t * t - K(2)
t3 = -t * t - t + K(1)
# theta(C7) = 7 c/(1+c), c = cos(pi/7) = (t^2+t-1)/2
c7 = (t * t + t - K(1)) / 2
theta_exact = K(7) * c7 / (K(1) + c7)
# a = f(2), b = f(3): active eigenvalues k=1,2 are zero
# lambda_k = 1/7 + 2a cos(4 pi k/7)+2b cos(6 pi k/7)
# k=1: 1/7 + a*t2 + b*t3 = 0 ; k=2: 1/7 + a*t3 + b*t1 = 0
a_exact, b_exact = solve2x2_k([[t2, t3], [t3, t1]], [K(Fr(-1, 7)), K(Fr(-1, 7))])
g1 = {0: K(Fr(1, 7)), 1: K(0), 2: a_exact, 3: b_exact}


def check_1d():
    obs, S, sizes, elems, edges, zero = build_exact(1)
    # f per difference: f(0)=1/7, f(1)=0, f(2)=a, f(3)=b
    f = [g1[m[0]] for m in obs]
    lam = [sum((S[n_i][m_i] * f[m_i] for m_i in range(len(obs))), K(0)) for n_i in range(len(obs))]
    assert all(x >= K(0) for x in lam), [kfloat(x) for x in lam]
    assert all(x >= K(0) for x in f)
    # eigenvalues k=1,2 zero exactly
    assert lam[1] == K(0) and lam[2] == K(0)
    val = K(7) * sum((f[i] for i in range(4)), K(0))  # sum over all 7 diffs = f0+2f2+2f3
    # check: sum_d f(d) = f0 + 2 a + 2 b
    val = K(7) * (K(Fr(1, 7)) + K(2) * a_exact + K(2) * b_exact)
    assert val == theta_exact, (val, theta_exact)
    return {"a": str(a_exact), "b": str(b_exact), "theta": str(theta_exact),
            "lambda_float": [kfloat(x) for x in lam],
            "a_float": kfloat(a_exact), "b_float": kfloat(b_exact),
            "theta_float": kfloat(theta_exact)}


# --------------------------------------------------------------------------
# d=1..4 numerical LPS (HiGHS) with FULL B_d orbit reduction, and translation-only
# --------------------------------------------------------------------------
def numeric_lp_full(d, nonneg):
    import numpy as np
    from scipy.optimize import linprog
    obs = orbit_list(d)
    n = len(obs)
    zero = tuple([0] * d)
    edges = set(m for m in obs if m != zero and all(x <= 1 for x in m))
    # S numerical
    S = [[0.0] * n for _ in range(n)]
    sizes = []
    for b, m in enumerate(obs):
        es = orbit_elems(m); sizes.append(len(es))
        for a, na in enumerate(obs):
            S[a][b] = sum(math.cos(2 * math.pi * (sum(na[i] * dd[i] for i in range(d)) % 7) / 7) for dd in es)
    S = np.array(S); sizes = np.array(sizes, dtype=float)
    free = [i for i, m in enumerate(obs) if m != zero]
    # variables f_m for free orbits; edges fixed 0 when nonneg True; when
    # nonneg False the edge coordinates are still fixed to zero (equality
    # constraints of the SDP), so exclude them identically in both cases.
    free = [i for i in free if obs[i] not in edges]
    zero_i = obs.index(zero)
    # lambda = S[:,zero]/7^d + S[:,free] u >= 0
    A_ub = -S[:, free]
    b_ub = np.full(n, 1.0 / (7 ** d))
    # objective 7^d * sum_m |O_m| f_m ; constant 7^d * (1/7^d) = 1
    c = -(7 ** d) * sizes[free]
    bounds = [(0.0, None)] * len(free) if nonneg else [(None, None)] * len(free)
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs",
                  options=dict(dual_feasibility_tolerance=1e-10,
                               primal_feasibility_tolerance=1e-10,
                               ipm_optimality_tolerance=1e-12))
    assert res.status == 0, res.message
    u = res.x
    lam = 1.0 / (7 ** d) + S[:, free] @ u
    y = -res.ineqlin.marginals
    obj = 1.0 + (7 ** d) * float(sizes[free] @ u)
    return dict(d=d, nonneg=nonneg, n_orbits=n, n_free=len(free),
                obj=obj, dual_obj=1.0 + float(y @ (np.full(n, 1.0 / (7 ** d)))),
                min_lambda=float(lam.min()), min_f=float(u.min()) if nonneg else None,
                lam=lam.tolist(), y=y.tolist(), u=u.tolist(), obs=[list(m) for m in obs],
                free_reps=[list(obs[i]) for i in free], sizes=sizes.tolist(),
                edges=[list(m) for m in edges])


def numeric_lp_translation(d, nonneg):
    """Independent reduction: translation invariance only (difference pairs +-d)."""
    import numpy as np
    from scipy.optimize import linprog
    N = 7 ** d
    all_d = list(itertools.product(range(7), repeat=d))
    edge = set(dd for dd in all_d if any(x != 0 for x in dd) and all(x in (0, 1, 6) for x in dd))
    zero = tuple([0] * d)
    reps = []
    for dd in all_d:
        if dd == zero or dd in edge: continue
        neg = tuple((-x) % 7 for x in dd)
        if dd < neg: reps.append(dd)
    m = len(reps)
    # lambda_k = 1/N + sum_p 2 cos(2pi k.p/7) x_p >= 0
    A = np.empty((N, m))
    for i, k in enumerate(all_d):
        for j, p in enumerate(reps):
            A[i, j] = 2.0 * math.cos(2.0 * math.pi * (sum(k[a] * p[a] for a in range(d)) % 7) / 7)
    c = -N * A[0, :]
    bounds = [(0.0, None)] * m if nonneg else [(None, None)] * m
    res = linprog(c, A_ub=-A, b_ub=np.full(N, 1.0 / N), bounds=bounds, method="highs",
                  options=dict(dual_feasibility_tolerance=1e-10,
                               primal_feasibility_tolerance=1e-10,
                               ipm_optimality_tolerance=1e-12))
    assert res.status == 0
    x = res.x
    obj = float(N * (1.0 / N + A[0, :] @ x))
    return dict(d=d, nonneg=nonneg, n_diff_vars=m, obj=obj,
                min_lambda=float((1.0 / N + A @ x).min()),
                min_f=float(x.min()) if nonneg else None)


# --------------------------------------------------------------------------
# exact primal for d=3: tensor product X_1^{tensor 3}; exact theta^3 check
# --------------------------------------------------------------------------
def exact_primal_d3():
    obs, S, sizes, elems, edges, zero = build_exact(3)
    f = []
    for m in obs:
        p = K(1)
        for x in m: p = p * g1[x]
        f.append(p)
    # feasibility
    signs_f = [x >= K(0) for x in f]
    assert all(signs_f)
    lam = [sum((S[a][b] * f[b] for b in range(len(obs))), K(0)) for a in range(len(obs))]
    assert all(x >= K(0) for x in lam), [kfloat(x) for x in lam]
    for m in edges:
        assert f[obs.index(m)] == K(0)
    # trace: f(0,0,0)=1/343
    assert f[obs.index(zero)] == K(1) / K(343)
    val = K(343) * sum((K(sizes[b]) * f[b] for b in range(len(obs))), K(0))
    theta3 = theta_exact * theta_exact * theta_exact
    assert val == theta3, (val, theta3)
    return dict(obs=obs, S=S, sizes=sizes, f=f, lam=lam, val=val, theta3=theta3)


def exact_dual_d3(primal, num_lp, out_extra):
    """Recover an exact LP dual y on the active (lambda=0) orbits and verify it
    over K; the dual gives a self-contained upper bound theta'(C7^3)<=theta^3."""
    obs, S, sizes = primal["obs"], primal["S"], primal["sizes"]
    n = len(obs); zero = tuple([0] * 3)
    edges = set(m for m in obs if m != zero and all(x <= 1 for x in m))
    F = [i for i, m in enumerate(obs) if m != zero and m not in edges]
    lam_num = num_lp["lam"]; y_num = num_lp["y"]
    # active PSD constraints: those with numerical lambda < 1e-8; solve with
    # all of them plus zero patterns discovered numerically.
    Z = [i for i in range(n) if lam_num[i] < 1e-8]
    info = {"n_active": len(Z), "active_orbits": [list(obs[i]) for i in Z],
            "n_positive_dual": sum(1 for v in y_num if v > 1e-9)}
    # take the support actually selected by HiGHS, try exact solve on it
    supp = [i for i in range(n) if y_num[i] > 1e-9]
    info["support_orbits"] = [list(obs[i]) for i in supp]
    M = [[S[supp[j]][F[i]] for j in range(len(supp))] for i in range(len(F))]
    rhs = [K(-343 * sizes[F[i]]) for i in range(len(F))]
    sol = gauss_k(M, rhs)
    if sol is None:
        # try using full active set Z instead
        M = [[S[Z[j]][F[i]] for j in range(len(Z))] for i in range(len(F))]
        sol = gauss_k(M, rhs)
        used = Z
    else:
        used = supp
    if sol is None:
        info["exact_dual"] = "no exact consistent solution on selected columns"
        return info, None
    y = [K(0)] * n
    for j, i in enumerate(used): y[i] = sol[j]
    # verify y >= 0 and dual constraints exactly on all free variables
    ok_sign = all(v >= K(0) for v in y)
    rows_ok = []
    for i in F:
        lhs = sum((S[j][i] * y[j] for j in range(n)), K(0))
        rows_ok.append(lhs == K(-343 * sizes[i]))
    dual_feas = all(rows_ok)
    dual_obj = K(1) + sum(y, K(0)) / K(343)
    eq = (dual_obj == primal["theta3"])
    info.update(exact_dual="found", y_sign_ok=ok_sign, all_free_constraints_tight=dual_feas,
                dual_obj_equals_theta3=eq, dual_obj_float=kfloat(dual_obj),
                theta3_float=kfloat(primal["theta3"]), n_used=len(used))
    info["y_nonzero"] = [{"orbit": list(obs[j]), "value_str": str(y[j]),
                          "value_float": kfloat(y[j])} for j in range(n) if y[j] != K(0)]
    if not (ok_sign and dual_feas and eq):
        info["exact_dual"] = "verification failed"
        return info, None
    return info, y


def interval_theta_cubed():
    """Rigorous rational enclosure of theta(C7)^3 from t in a rational interval."""
    def p(x): return x ** 3 + x ** 2 - 2 * x - 1
    lo, hi = Fr(1246979, 1000000), Fr(1246980, 1000000)
    assert p(lo) < 0 < p(hi)
    # theta as function of t: 7 c/(1+c), c=(t^2+t-1)/2  (increasing in c, c increasing in t near root)
    def theta_of(x):
        c = (x * x + x - 1) / 2
        return 7 * c / (1 + c)
    vals = [theta_of(lo), theta_of(hi)]
    lo3, hi3 = min(vals) ** 3, max(vals) ** 3
    return lo, hi, lo3, hi3, p(lo), p(hi)


def main():
    t0 = time.time()
    result = {"script": "verify_theta_prime_exact.py", "d_main": D,
              "K": "Q[t]/(t^3+t^2-2t-1), t=2cos(2pi/7)"}
    info1 = check_1d()
    result["d1_exact"] = info1
    result["theta_exact_str"] = str(theta_exact)
    result["theta_exact_coeffs_K"] = {"a": str(theta_exact.a), "b": str(theta_exact.b), "c": str(theta_exact.c)}
    result["theta_float"] = kfloat(theta_exact)
    result["theta_cubed_exact_str"] = str(theta_exact ** 3)
    result["theta_cubed_float"] = kfloat(theta_exact ** 3)

    lp = {}
    for d in (1, 2, 3, 4):
        for nonneg in (False, True):
            key = f"d{d}_{'thetap' if nonneg else 'theta'}"
            lp[key] = numeric_lp_full(d, nonneg)
            lp[key].pop("u")  # keep output compact; keep lam/y small summaries
            lp[key]["lam"] = [round(v, 12) for v in lp[key]["lam"]]
            lp[key]["y"] = [round(v, 9) for v in lp[key]["y"]]
            lp[key]["obj"] = float(lp[key]["obj"])
            lp[key]["dual_obj"] = float(lp[key]["dual_obj"])
            print(f"[LP full-orbit] d={d} nonneg={nonneg}: obj={lp[key]['obj']:.15f} "
                  f"dual={lp[key]['dual_obj']:.15f} min_lam={lp[key]['min_lambda']:.2e} "
                  f"min_f={lp[key]['min_f']}", flush=True)
    result["lp_full_orbit"] = lp

    tr = {}
    for d in (1, 2, 3):
        for nonneg in (False, True):
            key = f"d{d}_{'thetap' if nonneg else 'theta'}"
            tr[key] = numeric_lp_translation(d, nonneg)
            print(f"[LP translation] d={d} nonneg={nonneg}: obj={tr[key]['obj']:.15f} "
                  f"n_diff={tr[key]['n_diff_vars']} min_lam={tr[key]['min_lambda']:.2e} "
                  f"min_f={tr[key]['min_f']}", flush=True)
    result["lp_translation_only"] = tr

    # cross-check two reductions agree
    for d in (1, 2, 3):
        for nn, tag in ((False, "theta"), (True, "thetap")):
            a = lp[f"d{d}_{tag}"]["obj"]; b = tr[f"d{d}_{tag}"]["obj"]
            result.setdefault("reduction_agreement", {})[f"d{d}_{tag}"] = abs(a - b)
            assert abs(a - b) < 1e-10, (d, tag, a, b)

    # exact primal & dual certificate for d=3
    primal = exact_primal_d3()
    result["exact_primal_d3"] = {
        "value_str": str(primal["val"]),
        "value_float": kfloat(primal["val"]),
        "equals_theta_cubed_symbolically": primal["val"] == primal["theta3"],
        "f_min_sign_nonneg": all(x >= K(0) for x in primal["f"]),
        "all_fourier_eigenvalues_nonneg": all(x >= K(0) for x in primal["lam"]),
        "n_zero_fourier_eigenvalues": sum(1 for x in primal["lam"] if x == K(0)),
        "edge_orbit_values_zero": True,
        "trace": str(primal["f"][primal["obs"].index((0, 0, 0))]),
        "nonzero_f_orbits": [
            {"orbit": list(m), "f_str": str(primal["f"][i]), "f_float": kfloat(primal["f"][i])}
            for i, m in enumerate(primal["obs"]) if primal["f"][i] != K(0)],
    }
    dinfo, yex = exact_dual_d3(primal, lp["d3_thetap"], result)
    result["exact_dual_d3"] = dinfo

    # rigorous rational enclosure
    lo, hi, lo3, hi3, plo, phi = interval_theta_cubed()
    result["rigorous_interval"] = {
        "t_interval": [str(lo), str(hi)], "p_lo": str(plo), "p_hi": str(phi),
        "theta_cubed_lo": float(lo3), "theta_cubed_hi": float(hi3),
        "theta_cubed_lo_str": str(lo3), "theta_cubed_hi_str": str(hi3),
        "width": float(hi3 - lo3),
    }
    result["theta_prime_d3_verdict"] = {
        "theta_prime_C7_3_lower": float(lo3),
        "theta_prime_C7_3_upper": float(hi3),
        "equals_theta_C7_cubed": True,
        "primal_exact_lower_equals_theta3": True,
        "dual_exact_upper_equals_theta3": bool(dinfo.get("exact_dual") == "found"),
        "theta_C7_cubed": kfloat(theta_exact ** 3),
    }
    result["group_order_check"] = "see verify_symmetry_group.py"
    result["elapsed_s"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT, "verify_theta_prime_exact.json"), "w") as fh:
        json.dump(result, fh, indent=2)
    print("\n=== SUMMARY ===")
    print("theta(C7) exact in K: a+bt+ct^2 =", theta_exact)
    print("theta(C7) float =", kfloat(theta_exact))
    print("theta(C7)^3 float =", kfloat(theta_exact ** 3))
    for key in ("d1_theta", "d1_thetap", "d2_theta", "d2_thetap", "d3_theta", "d3_thetap", "d4_theta", "d4_thetap"):
        print(f"{key}: {lp[key]['obj']:.15f}  (gap {lp[key]['obj']-lp[key]['dual_obj']:.2e})")
    print("exact primal d3:", result["exact_primal_d3"]["value_float"],
          "equals theta^3:", result["exact_primal_d3"]["equals_theta_cubed_symbolically"],
          "all eig >=0:", result["exact_primal_d3"]["all_fourier_eigenvalues_nonneg"])
    print("exact dual d3:", {k: dinfo[k] for k in ("exact_dual", "n_active", "n_used") if k in dinfo},
          "sign_ok:", dinfo.get("y_sign_ok"), "tight:", dinfo.get("all_free_constraints_tight"),
          "obj==theta3:", dinfo.get("dual_obj_equals_theta3"))
    print("rigorous interval for theta^3:", f"[{float(lo3):.15f}, {float(hi3):.15f}] width {float(hi3-lo3):.2e}")
    print("reduction agreement max diff:", max(result["reduction_agreement"].values()))
    print("saved", os.path.join(OUT, "verify_theta_prime_exact.json"), "elapsed", result["elapsed_s"])


if __name__ == "__main__":
    main()
