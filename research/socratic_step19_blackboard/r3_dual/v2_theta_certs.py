"""v2: exact-rational theta certificates (theta-body formulation, objective sum w_i x_i is rational).

lower:  Y = [[1, x^T],[x, X]] positive definite (exact), diag X = x, X_uv = 0 on edges  =>  theta_w >= sum w x
upper:  M = [[t, -(w-l)^T/2], [-(w-l)/2, -Diag(l) - sum_{uv in E} mu_uv (e_u e_v^T + e_v e_u^T)]] pos. def.
        =>  theta_w <= t      (Lagrangian dual of the theta-body program)
PD is checked exactly with Fraction Gaussian elimination (all pivots > 0).
Graphs: Q = C5[37,19,8,8,26], H6, P* = C5[359,19,8,8,348] (N merged into D), P_R = C5[327,316,8,8,19].
Consequences printed: alpha_w(Q^4) <= floor(t_Q^4), Z_4 bound for alpha_w(H6^4), margins of P*, P_R.
"""
import math
from fractions import Fraction as F
import numpy as np
import cvxpy as cp

PENT = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]
DEN = 10 ** 8


def rat(a):
    return F(int(round(a * DEN)), DEN)


def is_pd(M):
    A = [row[:] for row in M]; n = len(A)
    for k in range(n):
        if A[k][k] <= 0:
            return False
        for i in range(k + 1, n):
            f = A[i][k] / A[k][k]
            for j in range(k, n):
                A[i][j] -= f * A[k][j]
    return True


def lower_cert(w, E):
    n = len(w)
    Y = cp.Variable((n + 1, n + 1), symmetric=True)
    cons = [Y >> 0, Y[0, 0] == 1] + [Y[i + 1, i + 1] == Y[0, i + 1] for i in range(n)] + [Y[a + 1, b + 1] == 0 for a, b in E]
    cp.Problem(cp.Maximize(sum(w[i] * Y[0, i + 1] for i in range(n))), cons).solve(solver=cp.CLARABEL)
    Yn = Y.value
    c = F(1, n + 1)  # P = [[1, c 1^T],[c 1, c I]] is PD (Schur: c I - c^2 J, c n < 1) and has zero edge entries
    Yt = [[F(0)] * (n + 1) for _ in range(n + 1)]
    Yt[0][0] = F(1)
    for i in range(n):
        xi = rat(Yn[0, i + 1])
        Yt[0][i + 1] = Yt[i + 1][0] = Yt[i + 1][i + 1] = xi
        for j in range(i + 1, n):
            if (i, j) in E or (j, i) in E:
                continue
            Yt[i + 1][j + 1] = Yt[j + 1][i + 1] = rat(Yn[i + 1, j + 1])
    P = [[F(1) if (a == 0 and b == 0) else (c if (a == 0 or b == 0 or a == b) else F(0)) for b in range(n + 1)] for a in range(n + 1)]
    for k in range(9, 1, -1):
        s_ = F(1, 10 ** k)
        Yr = [[(1 - s_) * Yt[a][b] + s_ * P[a][b] for b in range(n + 1)] for a in range(n + 1)]
        if is_pd(Yr):
            return sum(F(w[i]) * Yr[0][i + 1] for i in range(n))
    raise RuntimeError("no PD rounding found")


def upper_cert(w, E):
    n = len(w)
    t = cp.Variable(); l = cp.Variable(n); mu = cp.Variable(len(E))
    M = cp.Variable((n + 1, n + 1), symmetric=True)
    cons = [M >> 0, M[0, 0] == t] + [M[0, i + 1] == -(w[i] - l[i]) / 2 for i in range(n)]
    for i in range(n):
        for j in range(i, n):
            val = -l[i] if i == j else 0
            for k, (a, b) in enumerate(E):
                if {a, b} == {i, j} and i != j:
                    val = -mu[k]
            cons.append(M[i + 1, j + 1] == val)
    cp.Problem(cp.Minimize(t), cons).solve(solver=cp.CLARABEL)
    ln = [rat(v) for v in l.value]; mun = [rat(v) for v in mu.value]; tn = rat(t.value)
    for eps in [F(1, 10 ** k) for k in range(7, 0, -1)]:
        L = [li - eps for li in ln]; T = tn + eps * (1 + sum(abs(F(wi)) for wi in w))
        Mx = [[F(0)] * (n + 1) for _ in range(n + 1)]
        Mx[0][0] = T
        for i in range(n):
            Mx[0][i + 1] = Mx[i + 1][0] = -(F(w[i]) - L[i]) / 2
            Mx[i + 1][i + 1] = -L[i]
        for k, (a, b) in enumerate(E):
            Mx[a + 1][b + 1] = Mx[b + 1][a + 1] = -mun[k]
        if is_pd(Mx):
            return T
    raise RuntimeError("no PD dual rounding found")


cases = {
    "Q": ([37, 19, 8, 8, 26], PENT),
    "H6": ([359, 19, 8, 8, 26, 322], PENT + [(0, 5)]),
    "P* = C5[359,19,8,8,348]": ([359, 19, 8, 8, 348], PENT),
    "P_R = C5[327,316,8,8,19]": ([327, 316, 8, 8, 19], PENT),
}
res = {}
for name, (w, E) in cases.items():
    lo = lower_cert(w, E); hi = upper_cert(w, E)
    res[name] = (lo, hi)
    print(f"{name:26s}: {float(lo):.9f} <= theta_w <= {float(hi):.9f}   (exact rational certificates)")
loQ, hiQ = res["Q"]
a4 = math.floor(hiQ ** 4)
print(f"alpha_w(Q^4) <= theta_w(Q)^4 <= {a4}   (lower bound 2089^2 = {2089**2})")
aQ = {0: 1, 1: 45, 2: 2089, 3: 94453}
Z4 = sum(math.comb(4, j) * 322 ** (4 - j) * aQ[j] for j in range(4)) + a4
print(f"alpha_w(H6^4) <= Z_4 <= {Z4}   -> rate <= {Z4 ** 0.25:.6f}; lower bound 18185404993 -> {18185404993 ** 0.25:.6f}")
thr = F(3675493800, 10 ** 7)  # 367.549380 (C23 threshold per letter-block, 6 decimals as used on the board)
loP = res["P* = C5[359,19,8,8,348]"][0]
print(f"P*: certified theta_w(P*) - 367.549380 >= {float(loP - thr):.6f}")
loR = res["P_R = C5[327,316,8,8,19]"][0]
print(f"P_R: certified theta_w(P_R) - 335.549380 >= {float(loR - F(3355493800, 10**7)):.6f}")
for nm, val in [("P*", float(loP)), ("32+P_R", 32 + float(loR))]:
    print(f"conditional (weighted-pentagon Theta = theta at {nm}): Theta(C7) >= {val ** 0.2:.10f}  vs C23 3.2588407547")
