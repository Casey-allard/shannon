"""Seat Delta d4: high-precision solution of theta(Gmix), Gmix = Cay(Z7,+-1) [layer a] and
Cay(Z7,+-2) [layer b] joined by the matching (i,a)~(i,b).

Claims checked:
 (1) theta(Gmix) and the orbit values (y_a, y_b) of an optimal weighting, to 40 digits, via the
     Z7-reduced dual  theta = min_{alpha,beta,gamma} max_k lambda_max(B_k)  (A = J + edge-supported Z),
     with primal recovered from the KKT multipliers (the primal is then checked against the dual value).
 (2) minimal polynomials of theta, y_a, y_b (PSLQ, degree <= 12), hence their real conjugates and the
     Galois data needed for rho = y / sigma(y).
Dual blocks (c_j = cos(2 pi j/7)):
  k=0 : [[5+2a, 6+g],[6+g, 5+2b]]
  k   : [[2(a-1)c_k, g-1],[g-1, 2(b-1)c_{2k}]]   (k = 1, 2, 3; k and 7-k coincide)
"""
import itertools
import mpmath as mp
import numpy as np
from scipy.optimize import minimize

mp.mp.dps = 60


def blocks(a, b, g, lib=mp):
    c = [lib.cos(2 * lib.pi * j / 7) for j in range(7)]
    out = [lib.matrix([[5 + 2 * a, 6 + g], [6 + g, 5 + 2 * b]])]
    for k in (1, 2, 3):
        out.append(lib.matrix([[2 * (a - 1) * c[k], g - 1], [g - 1, 2 * (b - 1) * c[(2 * k) % 7]]]))
    return out


def lmax(M):
    p, r, q = M[0, 0], M[0, 1], M[1, 1]
    return (p + q) / 2 + mp.sqrt(((p - q) / 2) ** 2 + r * r)


def lmax_np(p, r, q):
    return (p + q) / 2 + np.sqrt(((p - q) / 2) ** 2 + r * r)


def f_np(v):
    a, b, g = v
    c = [np.cos(2 * np.pi * j / 7) for j in range(7)]
    vals = [lmax_np(5 + 2 * a, 6 + g, 5 + 2 * b)]
    for k in (1, 2, 3):
        vals.append(lmax_np(2 * (a - 1) * c[k], g - 1, 2 * (b - 1) * c[(2 * k) % 7]))
    return vals


def main():
    best = None
    rng = np.random.default_rng(3)
    for _ in range(40):
        v0 = rng.normal(0, 3, 3)
        r = minimize(lambda v: max(f_np(v)), v0, method="Nelder-Mead",
                     options=dict(xatol=1e-12, fatol=1e-13, maxiter=20000, maxfev=40000))
        if best is None or r.fun < best.fun:
            best = r
    v = best.x
    vals = f_np(v)
    print("float optimum", best.fun, "at", v, "block lmax", vals)
    active = [i for i, s in enumerate(vals) if s > best.fun - 1e-6]
    print("active blocks", active)
    # equalisation system: lmax_i = L for i in active, unknowns (a,b,g,L); need len(active)=4 for square
    a0, b0, g0 = [mp.mpf(t) for t in v]
    L0 = mp.mpf(best.fun)
    if len(active) == 4:
        def F(a, b, g, L):
            B = blocks(a, b, g)
            return [lmax(B[i]) - L for i in active]
        sol = mp.findroot(F, (a0, b0, g0, L0))
        a, b, g, L = sol
    elif len(active) == 3:
        # 3 active blocks, 3 parameters: equalise and require the 3 gradients to be dependent
        def grad(i, a, b, g):
            B = blocks(a, b, g)[i]
            E, V = mp.eigsy(B)
            j = 1 if E[1] >= E[0] else 0
            u = V[:, j]
            c = [mp.cos(2 * mp.pi * jj / 7) for jj in range(7)]
            if i == 0:
                return [2 * u[0] ** 2, 2 * u[1] ** 2, 2 * u[0] * u[1]]
            return [2 * c[i] * u[0] ** 2, 2 * c[(2 * i) % 7] * u[1] ** 2, 2 * u[0] * u[1]]
        def F(a, b, g):
            B = blocks(a, b, g)
            l = [lmax(B[i]) for i in active]
            G = mp.matrix([grad(i, a, b, g) for i in active])
            return [l[0] - l[1], l[0] - l[2], mp.det(G)]
        a, b, g = mp.findroot(F, (a0, b0, g0))
        L = lmax(blocks(a, b, g)[active[0]])
    else:
        raise SystemExit(f"active set size {len(active)} -- handle separately")
    print("theta(Gmix) =", mp.nstr(L, 45))
    # KKT multipliers: sum mu_i grad lmax_i = 0, sum mu_i = 1 (weights per block incl. multiplicity)
    B = blocks(a, b, g)
    grads = []
    vecs = []
    for i in active:
        M = B[i]
        E, V = mp.eigsy(M)
        j = 1 if E[1] >= E[0] else 0
        u = V[:, j]
        # d lmax / d(param) = u^T (dM/dparam) u
        c = [mp.cos(2 * mp.pi * jj / 7) for jj in range(7)]
        if i == 0:
            dA = mp.matrix([[2, 0], [0, 0]]); dB = mp.matrix([[0, 0], [0, 2]]); dG = mp.matrix([[0, 1], [1, 0]])
        else:
            k = i
            dA = mp.matrix([[2 * c[k], 0], [0, 0]]); dB = mp.matrix([[0, 0], [0, 2 * c[(2 * k) % 7]]])
            dG = mp.matrix([[0, 1], [1, 0]])
        gr = [(u.T * D * u)[0] for D in (dA, dB, dG)]
        grads.append(gr)
        vecs.append(u)
    # multiplicity: block 0 occurs once, blocks k=1,2,3 occur twice (k and 7-k) in the full matrix;
    # the KKT weights below are total weights per active block.
    na = len(active)
    M = mp.matrix([[grads[j][r] for j in range(na)] for r in range(3)] + [[1] * na])
    rhs = mp.matrix([0, 0, 0, 1])
    mu = mp.lu_solve(M.T * M, M.T * rhs)  # least squares (consistent system)
    print("KKT residual", mp.nstr(mp.norm(M * mu - rhs), 5))
    print("KKT weights", [mp.nstr(m, 20) for m in mu])
    # primal B (trace 1): sum_i mu_i * (Fourier mode projector of u_i); diagonal orbit values:
    # each block mode spreads uniformly over 7 vertices per layer -> diag value (1/7) * sum mu_i u_i(layer)^2
    da = sum(mu[j] * vecs[j][0] ** 2 for j in range(len(active))) / 7
    db = sum(mu[j] * vecs[j][1] ** 2 for j in range(len(active))) / 7
    ya, yb = L * da, L * db
    print("trace check 7(da+db) =", mp.nstr(7 * (da + db), 30))
    print("y_a =", mp.nstr(ya, 45))
    print("y_b =", mp.nstr(yb, 45))
    print("sum check 7(ya+yb) - theta =", mp.nstr(7 * (ya + yb) - L, 10))
    for lab, val in (("theta", L), ("y_a", ya), ("y_b", yb)):
        for deg in range(1, 13):
            rel = mp.pslq([val ** i for i in range(deg + 1)], maxcoeff=10**7, maxsteps=10**6)
            if rel is not None:
                print(f"minpoly({lab}) deg {deg}: {rel}")
                rts = np.roots([float(cf) for cf in rel[::-1]])
                print("   roots:", np.sort_complex(rts))
                break


if __name__ == "__main__":
    main()
