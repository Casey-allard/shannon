"""Seat Delta, round 7 -- script d2 (shared helpers + single-gadget checks).

Claims checked (numerically; exact certificates in d4):
  G1 = bicirculant(Sa={+-1}, Sb={+-1,+-3}, T={0}):  theta = 7 - t^2/7,  y = (t/7 | (49-7t-t^2)/49)
  G2 = bicirculant(Sa={+-1}, Sb=K7,       T={0}):  theta = 1 + t,       y = (t/7 | 1/7)
  G3 = bicirculant(Sa={+-1}, Sb=K7,  T={0,1,4}):   theta = 2 + t^2/7,   y = ((7+t^2)/49 | 1/7)
  (t = theta(C7)), and the optimal face of each is a single point (span of random functionals over the
  delta-optimal face scales like sqrt(delta)).
"""
import math, sys, time
import numpy as np
import cvxpy as cp

T7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
# the three real roots of m(y) = y^3 + 7y^2 - 49y + 49
ROOTS = sorted(np.roots([1, 7, -49, 49]).real)
R1, R2, R3 = ROOTS  # r1 = -11.59, r2 = 1.274, r3 = theta
assert abs(R3 - T7) < 1e-12
SOLVER_KW = dict(solver="CLARABEL", tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)


def bicirculant(Sa, Sb, T):
    n = 14
    A = np.zeros((n, n), dtype=int)
    for i in range(7):
        for j in range(7):
            if (j - i) % 7 in Sa and i != j:
                A[i, j] = A[j, i] = 1
            if (j - i) % 7 in Sb and i != j:
                A[7 + i, 7 + j] = A[7 + j, 7 + i] = 1
            if (j - i) % 7 in T:
                A[i, 7 + j] = A[7 + j, i] = 1
    return A


GADGETS = {
    "G1": (frozenset({1, 6}), frozenset({1, 3, 4, 6}), {0}),
    "G2": (frozenset({1, 6}), frozenset(range(1, 7)), {0}),
    "G3": (frozenset({1, 6}), frozenset(range(1, 7)), {0, 1, 4}),
}


def exact_y(name, t):
    """closed forms (as functions of t, to be evaluated at any root of m)."""
    if name == "G1":
        return 7 - t * t / 7, t / 7, (49 - 7 * t - t * t) / 49
    if name == "G2":
        return 1 + t, t / 7, 1 / 7
    if name == "G3":
        return 2 + t * t / 7, (7 + t * t) / 49, 1 / 7
    raise KeyError(name)


def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    IA, IB = np.eye(n, dtype=int), np.eye(m, dtype=int)
    C = np.kron(A + IA, B + IB) - np.eye(n * m, dtype=int)
    return (C > 0).astype(int)


def th_problem(A, sense_vec=None, sumlb=None):
    n = A.shape[0]
    Y = cp.Variable((n + 1, n + 1), symmetric=True)
    cons = [Y >> 0, Y[0, 0] == 1]
    d = cp.diag(Y)
    cons += [d[1:] == Y[0, 1:]]
    I, J = np.nonzero(np.triu(A, 1))
    if len(I):
        cons += [Y[I + 1, J + 1] == 0]
    x = d[1:]
    if sumlb is not None:
        cons += [cp.sum(x) >= sumlb]
    obj = cp.sum(x) if sense_vec is None else sense_vec @ x
    return cp.Problem(cp.Maximize(obj), cons), x


def theta(A):
    p, x = th_problem(A)
    p.solve(**SOLVER_KW)
    return p.value, np.array(x.value).ravel()


FACE_KW = dict(solver="CLARABEL", tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)


def solve_quiet(p, kw):
    """solve; downgrade cvxpy 'inaccurate' warnings to a flag (status reported)."""
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        p.solve(**kw)
    return p.status


def face_range(A, th, f, delta):
    out, st = [], []
    for s in (1.0, -1.0):
        p, x = th_problem(A, sense_vec=s * f, sumlb=th - delta)
        st.append(solve_quiet(p, FACE_KW))
        out.append(s * p.value)
    return out[0] - out[1], out, st


def main():
    rng = np.random.default_rng(7)
    for name, (Sa, Sb, T) in GADGETS.items():
        A = bicirculant(Sa, Sb, T)
        th, x = theta(A)
        thx, ya, yb = exact_y(name, T7)
        print(f"{name}: theta={th:.10f} exact={thx:.10f} diff={th-thx:.1e}; ya={x[:7].mean():.10f} "
              f"(exact {ya:.10f}), yb={x[7:].mean():.10f} (exact {yb:.10f})")
        print(f"   coordinate spread within layers: {np.ptp(x[:7]):.1e}, {np.ptp(x[7:]):.1e}")
        for delta in (1e-5, 1e-7):
            res = [face_range(A, thx, rng.standard_normal(14), delta) for _ in range(3)]
            print(f"   delta={delta:.0e}: random-functional spans {[f'{r[0]:.2e}' for r in res]} "
                  f"status {[r[2] for r in res]}")
        for lab, r in (("sigma (t->r2)", R2), ("sigma^-1 (t->r1)", R1)):
            g, a, b = exact_y(name, r)
            print(f"   {lab}: theta={g:.6f}, y_a={a:.6f}, y_b={b:.6f}")


if __name__ == "__main__":
    main()
