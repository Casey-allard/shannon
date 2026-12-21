"""02_weighted_theta.py -- weighted Lovasz theta of the C5 blow-up C5[q].

Definition used (matches Step-19 r3_dual and W-01):
  theta_w(q) = max { <sqrt(q), X sqrt(q)> : X psd, tr X = 1,
                                          X_ij = 0 for every edge ij of C5 }.
  This is theta(C5[q]) for C5[q] with independent vertex classes of sizes q_i
  (equivalently the G-join C5 o (E_{q_i})).

For a spectral point f = theta, Vrana's G-join formula (Prop 3.10) gives
  log theta_w(q) = max_P [ lambda(C5,P) + sum_i P_i log q_i ],
and at a maximizer p* of the weighted SDP:
  p*_i = sqrt(q_i) * (X sqrt(q))_i / theta_w(q),   lambda(C5,p*) = log theta_w(q) - p*.log q.

Run with: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
All warnings from SCS/CLARABEL are caught locally.
"""
import json
import math
import os
import warnings
from fractions import Fraction as F

import numpy as np
import cvxpy as cp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
EDGES = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]
PSTAR_REC = [0.7009033385, 0.0131837240, 0.0102275579, 0.0084503708, 0.2672350087]


def theta_sdp(q, solver="CLARABEL", **kw):
    q = np.asarray(q, dtype=float)
    sq = np.sqrt(q)
    X = cp.Variable((5, 5), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for (i, j) in EDGES:
        cons += [X[i, j] == 0]
    prob = cp.Problem(cp.Maximize(sq @ X @ sq), cons)
    opts = dict(kw)
    if solver == "CLARABEL":
        opts.setdefault("tol_gap_abs", 1e-13)
        opts.setdefault("tol_gap_rel", 1e-13)
        opts.setdefault("tol_feas", 1e-13)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=solver, **opts)
    Xv = X.value
    th = None if Xv is None else float(sq @ Xv @ sq)
    p = None
    if Xv is not None:
        p = [float(sq[i] * (Xv @ sq)[i] / th) for i in range(5)]
    return {
        "status": prob.status,
        "theta": th,
        "p": p,
        "sum_p": None if p is None else sum(p),
        "min_eig_X": None if Xv is None else float(np.linalg.eigvalsh(Xv)[0]),
        "tr_X": None if Xv is None else float(np.trace(Xv)),
        "max_edge": None if Xv is None else max(abs(float(Xv[i, j])) for i, j in EDGES),
        "X": None if Xv is None else [[float(v) for v in row] for row in Xv],
    }


# ---------------------------------------------------------------------------
# Exact rational PD certificates (same construction as Step-19 r3_dual/v2).
# ---------------------------------------------------------------------------
def is_pd_rational(M):
    A = [row[:] for row in M]
    n = len(A)
    for k in range(n):
        if A[k][k] <= 0:
            return False
        for i in range(k + 1, n):
            f = A[i][k] / A[k][k]
            for j in range(k, n):
                A[i][j] -= f * A[k][j]
    return True


def _rat(a, den=10 ** 8):
    return F(int(round(a * den)), den)


def exact_theta_rational_bracket(q, E=EDGES, den=10 ** 8):
    """Return (lo, hi) Fractions with lo <= theta_w(q) <= hi via exact PD checks.

    lower: Y=[[1,x^T],[x,X]] PD, diag X = x, X_uv=0 on edges => theta >= sum q x.
    upper: M=[[t,-(q-l)/2],...] PD with -Diag(l) - sum mu_uv (e_u e_v^T+e_v e_u^T)
           => theta <= t.
    """
    n = len(q)
    qf = [F(v) for v in q]

    # ---- lower certificate ----
    Y = cp.Variable((n + 1, n + 1), symmetric=True)
    cons = [Y >> 0, Y[0, 0] == 1] + [Y[i + 1, i + 1] == Y[0, i + 1] for i in range(n)]
    cons += [Y[a + 1, b + 1] == 0 for a, b in E]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        cp.Problem(cp.Maximize(sum(q[i] * Y[0, i + 1] for i in range(n))), cons).solve(solver=cp.CLARABEL)
    Yn = Y.value
    Yt = [[F(0)] * (n + 1) for _ in range(n + 1)]
    Yt[0][0] = F(1)
    for i in range(n):
        xi = _rat(Yn[0, i + 1], den)
        Yt[0][i + 1] = Yt[i + 1][0] = Yt[i + 1][i + 1] = xi
        for j in range(i + 1, n):
            if (i, j) in E or (j, i) in E:
                continue
            Yt[i + 1][j + 1] = Yt[j + 1][i + 1] = _rat(Yn[i + 1, j + 1], den)
    # PD reference P = [[1, c 1^T],[c 1, c I]]
    c = F(1, n + 1)
    P = [[F(1) if (a == 0 and b == 0) else (c if (a == 0 or b == 0 or a == b) else F(0))
          for b in range(n + 1)] for a in range(n + 1)]
    lo = None
    for k in range(9, 1, -1):
        s_ = F(1, 10 ** k)
        Yr = [[(1 - s_) * Yt[a][b] + s_ * P[a][b] for b in range(n + 1)] for a in range(n + 1)]
        if is_pd_rational(Yr):
            lo = sum(qf[i] * Yr[0][i + 1] for i in range(n))
            break
    if lo is None:
        raise RuntimeError("no rational lower PD certificate found")

    # ---- upper certificate ----
    t = cp.Variable()
    l = cp.Variable(n)
    mu = cp.Variable(len(E))
    M = cp.Variable((n + 1, n + 1), symmetric=True)
    cons = [M >> 0, M[0, 0] == t]
    cons += [M[0, i + 1] == -(q[i] - l[i]) / 2 for i in range(n)]
    for i in range(n):
        for j in range(i, n):
            val = -l[i] if i == j else 0
            for k, (a, b) in enumerate(E):
                if {a, b} == {i, j} and i != j:
                    val = -mu[k]
            cons.append(M[i + 1, j + 1] == val)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        cp.Problem(cp.Minimize(t), cons).solve(solver=cp.CLARABEL)
    ln = [_rat(v, den) for v in l.value]
    mun = [_rat(v, den) for v in mu.value]
    tn = _rat(t.value, den)
    hi = None
    for eps in [F(1, 10 ** k) for k in range(7, 0, -1)]:
        L = [li - eps for li in ln]
        T = tn + eps * (1 + sum(abs(F(wi)) for wi in q))
        Mx = [[F(0)] * (n + 1) for _ in range(n + 1)]
        Mx[0][0] = T
        for i in range(n):
            Mx[0][i + 1] = Mx[i + 1][0] = -(qf[i] - L[i]) / 2
            Mx[i + 1][i + 1] = -L[i]
        for k, (a, b) in enumerate(E):
            Mx[a + 1][b + 1] = Mx[b + 1][a + 1] = -mun[k]
        if is_pd_rational(Mx):
            hi = T
            break
    if hi is None:
        raise RuntimeError("no rational upper PD certificate found")
    return lo, hi


def entropy(P):
    return -sum(p * math.log(p) for p in P if p > 0)


def main():
    out = {"theta": {}, "exact_certificates": {}, "anchors": {}}
    cases = {
        "q_Pstar": [359, 19, 8, 8, 348],
        "q_uniform": [1, 1, 1, 1, 1],
        "q_P2_shape": [2, 1, 1, 1, 2],
        "q_Q_core": [37, 19, 8, 8, 26],
    }
    for name, q in cases.items():
        out["theta"][name] = {"q": q, "solvers": {}}
        for s in ["CLARABEL", "SCS"]:
            out["theta"][name]["solvers"][s] = theta_sdp(q, s)
        th = out["theta"][name]["solvers"]["CLARABEL"]["theta"]
        p = out["theta"][name]["solvers"]["CLARABEL"]["p"]
        out["theta"][name]["theta"] = th
        out["theta"][name]["p_record_comparison"] = None
        if name == "q_Pstar":
            out["theta"][name]["p_record_comparison"] = {
                "p_from_SDP": p,
                "p_record": PSTAR_REC,
                "max_abs_diff": max(abs(p[i] - PSTAR_REC[i]) for i in range(5)) if p else None,
            }
            if p:
                lam = math.log(th) - sum(p[i] * math.log(q[i]) for i in range(5))
                out["theta"][name]["lambda_from_p"] = lam
                out["theta"][name]["H_p"] = entropy(p)
                out["theta"][name]["exp_lambda_plus_plogq"] = math.exp(lam + sum(p[i] * math.log(q[i]) for i in range(5)))
                out["theta"][name]["fifth_root"] = th ** 0.2
        print(f"{name}: CLARABEL theta={out['theta'][name]['solvers']['CLARABEL']['theta']:.12f} "
              f"SCS theta={out['theta'][name]['solvers']['SCS']['theta']:.12f}")
        if out["theta"][name].get("lambda_from_p") is not None:
            print("   p=", p)
            print("   lambda=", out["theta"][name]["lambda_from_p"],
                  " 5th root=", out["theta"][name]["fifth_root"])

    # exact rational bracket for P* and uniform
    for name in ["q_Pstar", "q_uniform", "q_Q_core"]:
        q = cases[name]
        lo, hi = exact_theta_rational_bracket(q)
        out["exact_certificates"][name] = {
            "lo_fraction": f"{lo.numerator}/{lo.denominator}",
            "hi_fraction": f"{hi.numerator}/{hi.denominator}",
            "lo_float": float(lo),
            "hi_float": float(hi),
        }
        print(f"exact {name}: {float(lo):.9f} <= theta_w <= {float(hi):.9f}")

    out["anchors"] = {
        "theta_Pstar_record": 367.5885577,
        "theta_Pstar_W01": 367.588557738875,
        "theta_uniform_exact_sqrt5": math.sqrt(5.0),
        "theta_Pstar_step19_exact_bracket": [367.588537328, 367.589300180],
        "pstar_record": PSTAR_REC,
        "lambda_Pstar_record": 0.141752247105,
    }

    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "02_weighted_theta.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("wrote", os.path.join(OUT, "02_weighted_theta.json"))


if __name__ == "__main__":
    main()
