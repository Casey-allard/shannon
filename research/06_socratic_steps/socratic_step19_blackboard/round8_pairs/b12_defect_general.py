"""Seat beta b12 (generalised copy of b10; graph chosen on the command line).
Original b10 docstring follows.
Seat beta b10.  Idea tested: does a Galois-twisted excess face (a J-defect, Delta-2c) actually occur for a
NON-rigid gadget pair?  Toy case with exact data: the theta graph T = Theta(3,3,2) (7 vertices, |Aut| = 4,
invariant primal rank 2).  theta(T) is a cubic irrationality with a second positive conjugate, so the whole
Delta machinery (J, admissibility, Leibniz test) applies to T in its own field Q(theta(T)).
[This field is linearly disjoint from Q(cos 2pi/7): T is NOT a door gadget for C7 (Lemma beta-6); it is the
calibration case showing whether the mechanism exists at all.]

Steps: (1) 60-digit primal-dual optimum by Gauss-Newton on X Z = 0;  (2) minimal polynomial of theta and
expression of every entry of X in Q(theta) (PSLQ), validated by sigma(X) sigma(Z) = 0;  (3) sigma-data: sigma(y),
rho = y/sigma(y), twist;  (4) sigma(L) for T x T from the linear formula (Theorem beta-3);  (5) Delta-2c test:
projection of rho(x)rho on sigma(L);  (6) J(T x T) by a convex program versus the Leibniz value 2 theta J(T)."""
import itertools, math, sys, time, warnings
import numpy as np
import mpmath as mp
import cvxpy as cp
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/round8_pairs")
from b3_excess_formula import th_prob, strong
from b8_linear_formula import from_edges

mp.mp.dps = 60
GRAPHS = {
    "theta332": (7, [(0, 2), (0, 3), (1, 2), (1, 4), (2, 5), (3, 6), (4, 6), (5, 6)]),
    # G9 = C7 (vertices 0..6) + v=8 (twin of 0: adjacent to 1 and 6) + u=7 (adjacent to 0 and v)
    "g9": (9, [(i, (i + 1) % 7) for i in range(7)] + [(7, 0), (8, 1), (8, 6), (7, 8)]),
}
n, EDGES = GRAPHS[sys.argv[1]]
EDGES = [tuple(sorted(e)) for e in EDGES]
A = from_edges(n, EDGES)


def polish():
    th, Y, st = th_prob(A)
    X0 = Y[1:, 1:] / np.trace(Y[1:, 1:])
    free = [(i, j) for i in range(n) for j in range(i, n) if i == j or not A[i, j]]
    # initial dual: least squares for edge multipliers from X Z = 0
    t0 = th
    ne = len(EDGES)
    M = np.zeros((n * n, ne))
    for k, (i, j) in enumerate(EDGES):
        E = np.zeros((n, n)); E[i, j] = E[j, i] = 1
        M[:, k] = (X0 @ E).ravel()
    rhs = -(X0 @ (t0 * np.eye(n) - np.ones((n, n)))).ravel()
    a0 = np.linalg.lstsq(M, rhs, rcond=None)[0]
    v = [mp.mpf(float(X0[i, j])) for (i, j) in free] + [mp.mpf(float(a)) for a in a0] + [mp.mpf(float(t0))]
    nf = len(free)

    def unpack(v):
        X = mp.zeros(n, n)
        for k, (i, j) in enumerate(free):
            X[i, j] = v[k]; X[j, i] = v[k]
        Z = mp.zeros(n, n)
        t = v[-1]
        for i in range(n):
            for j in range(n):
                Z[i, j] = (t if i == j else 0) - 1
        for k, (i, j) in enumerate(EDGES):
            Z[i, j] += v[nf + k]; Z[j, i] += v[nf + k]
        return X, Z

    def F(v):
        X, Z = unpack(v)
        P = X * Z
        out = [P[i, j] for i in range(n) for j in range(n)]
        out.append(sum(X[i, i] for i in range(n)) - 1)
        return mp.matrix(out)

    nv = len(v)
    for it in range(40):
        f = F(v)
        Jm = mp.zeros(len(f), nv)
        X, Z = unpack(v)
        for k in range(nv):
            dv = [mp.mpf(0)] * nv; dv[k] = mp.mpf(1)
            # F is bilinear in (X; Z) -> exact directional derivative
            dX = mp.zeros(n, n); dZ = mp.zeros(n, n)
            if k < nf:
                i, j = free[k]; dX[i, j] = 1; dX[j, i] = 1
            elif k < nf + len(EDGES):
                i, j = EDGES[k - nf]; dZ[i, j] = 1; dZ[j, i] = 1
            else:
                for i in range(n):
                    dZ[i, i] = 1
            dP = dX * Z + X * dZ
            col = [dP[i, j] for i in range(n) for j in range(n)]
            col.append(sum(dX[i, i] for i in range(n)))
            for r in range(len(col)):
                Jm[r, k] = col[r]
        step = mp.lu_solve(Jm.T * Jm + mp.mpf(10) ** (-40) * mp.eye(nv), -(Jm.T * f))
        v = [v[k] + step[k] for k in range(nv)]
        res = mp.norm(F(v))
        if res < mp.mpf(10) ** (-52):
            break
    X, Z = unpack(v)
    return X, Z, v[-1], res


def in_field(val, th, maxc=10**6):
    if abs(val) < mp.mpf(10) ** (-45):
        return [mp.mpf(0)] * 3, [1, 0, 0, 0]
    rel = mp.pslq([val, 1, th, th * th], maxcoeff=maxc, maxsteps=10**6)
    if rel is None or rel[0] == 0:
        return None
    return [mp.mpf(-rel[k]) / rel[0] for k in (1, 2, 3)], rel


def main():
    t_start = time.time()
    X, Z, th, res = polish()
    print(f"(1) polished optimum: theta = {mp.nstr(th, 40)}   KKT residual {mp.nstr(res, 3)}")
    Xn = np.array(X.tolist(), dtype=float); Zn = np.array(Z.tolist(), dtype=float)
    print("    min eig X, Z (float):", np.linalg.eigvalsh(Xn)[0], np.linalg.eigvalsh(Zn)[0],
          " ranks:", int((np.linalg.eigvalsh(Xn) > 1e-12).sum()), int((np.linalg.eigvalsh(Zn) > 1e-12).sum()))
    rel = mp.pslq([th ** k for k in range(4)], maxcoeff=10**6, maxsteps=10**6)
    print("(2) minimal polynomial relation [c0,c1,c2,c3]:", rel)
    roots = sorted(np.roots([float(c) for c in rel[::-1]]).real)
    print("    conjugates of theta:", roots)
    conj = [mp.findroot(lambda x: sum(rel[k] * x ** k for k in range(4)), r) for r in roots]
    # express X and Z entries in Q(theta)
    coefX = {}
    ok = True
    for i in range(n):
        for j in range(i, n):
            for name, Mx, store in (("X", X, coefX),):
                if abs(Mx[i, j]) < mp.mpf(10) ** (-45):
                    store[(i, j)] = [mp.mpf(0)] * 3; continue
                r = in_field(Mx[i, j], th)
                if r is None:
                    ok = False; print("    no Q(theta) relation for", name, i, j); continue
                store[(i, j)] = r[0]
    print("    all entries of X in Q(theta):", ok)
    hts = max(max(abs(int(mp.nint(c * 1))) for c in v) for v in coefX.values())
    edge_mult = {}
    dual_ok = True
    for (i, j) in EDGES:
        rr_ = in_field(Z[i, j] + 1, th)
        if rr_ is None:
            dual_ok = False; edge_mult[(i, j)] = [mp.mpf(0)] * 3
        else:
            edge_mult[(i, j)] = rr_[0]
    print("    dual multipliers in Q(theta):", dual_ok, "(False = the optimal dual is not unique; only X is used below)")

    def conjugate(thc):
        Xs = np.zeros((n, n)); Zs = np.zeros((n, n))
        for (i, j), c in coefX.items():
            val = float(c[0] + c[1] * thc + c[2] * thc * thc)
            Xs[i, j] = Xs[j, i] = val
        Zs = float(thc) * np.eye(n) - np.ones((n, n))
        for (i, j), c in edge_mult.items():
            val = float(c[0] + c[1] * thc + c[2] * thc * thc)
            Zs[i, j] += val; Zs[j, i] += val
        return Xs, Zs

    X0, Z0 = conjugate(th)
    print(f"    identity embedding reproduces X, Z: {np.abs(X0 - Xn).max():.1e}, {np.abs(Z0 - Zn).max():.1e}")
    y = Xn.sum(1) * float(th) / 1.0
    y = float(th) * np.diag(Xn)
    print("    y =", np.round(y, 10), " sum =", y.sum())
    rX = int((np.linalg.eigvalsh(Xn) > 1e-12).sum())
    others = [k for k in range(3) if abs(roots[k] - float(th)) > 1e-9]
    for lab, thc in [("sigma (theta -> %.6f)" % roots[k], conj[k]) for k in others]:
        Xs, Zs = conjugate(thc)
        print(f"(3) {lab}: |sigma(X) sigma(Z)|_max = {np.abs(Xs @ Zs).max():.1e}  trace sigma(X) = {np.trace(Xs):.12f}")
        ys = float(thc) * np.diag(Xs)
        print("    sigma(y) =", np.round(ys, 10), " sum =", ys.sum(), " (should be sigma(theta))")
        if ys.min() <= 0:
            print("    sigma(y) not positive: inadmissible embedding"); continue
        rho = y / ys
        print("    rho = y/sigma(y) =", np.round(rho, 8))
        JT = float(np.sum(y * np.log(rho)))
        print(f"    J(T) = D(y||sigma y) = {JT:.10f};  Galois value theta ln(theta/sigma theta) = {float(th)*math.log(float(th)/float(thc)):.10f}")
        # sigma(N) = range sigma(X) = ker sigma(Z); twist = projection of rho on sigma(N) cap 1perp
        ev, U = np.linalg.eigh(Xs)
        order = np.argsort(-np.abs(ev)); R = U[:, order[:rX]]
        print("    eigenvalues of sigma(X):", np.round(ev, 8))
        Pp = np.eye(n) - R @ R.T
        Mm = np.vstack([Pp, np.ones((1, n))]); u, s, vt = np.linalg.svd(Mm)
        N0s = vt[(s > 1e-9).sum():].T
        tw = N0s.T @ rho
        print("    primal twist vector <sigma(n_i), rho> =", np.round(tw, 8), "(zero iff rho perp sigma(ker K))")
        # (4) sigma(L) for T x T by the linear formula
        N = n * n; Jn = np.ones((n, n))
        Q = np.kron(Pp, Pp) + np.kron(Pp, Jn) + np.kron(Jn, Pp)
        evq, Uq = np.linalg.eigh(Q); d = int((evq < 1e-9).sum()); B = Uq[:, :d]
        A2 = strong(A, A)
        edges = [(u_, v_) for u_ in range(N) for v_ in range(u_ + 1, N) if A2[u_, v_]]
        idx = [(a, b) for a in range(d) for b in range(a, d)]
        C = np.zeros((len(edges) + 1, len(idx)))
        for c, (a, b) in enumerate(idx):
            col = np.outer(B[:, a], B[:, b]); col = col + col.T if a != b else col
            C[: len(edges), c] = [col[u_, v_] for (u_, v_) in edges]
            C[len(edges), c] = 1.0 if a == b else 0.0
        u, s, vt = np.linalg.svd(C); NS = vt[(s > 1e-9 * s[0]).sum():].T
        b1 = B.T @ np.ones(N)
        img = np.zeros((N, NS.shape[1]))
        for k in range(NS.shape[1]):
            S = np.zeros((d, d))
            for c, (a, b) in enumerate(idx):
                S[a, b] = S[b, a] = NS[c, k]
            img[:, k] = B @ (S @ b1)
        uL, sL, _ = np.linalg.svd(img, full_matrices=False); dimL = int((sL > 1e-8).sum()); Ls = uL[:, :dimL]
        rr = np.kron(rho, rho)
        proj = Ls.T @ rr
        print(f"(4) dim sigma(N_x) = {d}; dim sigma(L) = {dimL} (linear formula)")
        print(f"(5) Delta-2c test: |P_sigma(L) (rho x rho)| = {np.linalg.norm(proj):.8f}   (|rho x rho| = {np.linalg.norm(rr):.4f})")
        # (6) J(T x T) by convex program
        th2 = float(th) ** 2
        Yv = cp.Variable((N + 1, N + 1), symmetric=True)
        cons = [Yv >> 0, Yv[0, 0] == 1] + [Yv[i + 1, i + 1] == Yv[0, i + 1] for i in range(N)]
        cons += [Yv[u_ + 1, v_ + 1] == 0 for (u_, v_) in edges]
        x = cp.diag(Yv)[1:]
        cons += [cp.sum(x) >= th2 - 1e-8]
        cvar = cp.Variable(dimL)
        for mode in ("product z (control: must equal Leibniz)", "z in sigma(aff face)"):
            z = np.kron(ys, ys) + (Ls @ cvar if mode.startswith("z in") else 0 * (Ls @ cvar))
            extra = [z >= 1e-9] if mode.startswith("z in") else [cvar == 0]
            pr = cp.Problem(cp.Minimize(cp.sum(cp.rel_entr(x, z))), cons + extra)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                pr.solve(solver="CLARABEL", tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10, max_iter=400)
            print(f"(6) J(TxT) program [{mode}]: value = {pr.value:.9f}   Leibniz 2*theta*J(T) = {2*float(th)*JT:.9f}"
                  f"   defect = {2*float(th)*JT - pr.value:.3e}  [{pr.status}]", flush=True)
        # (7) solver-free certificate: x = y(x)y (a face point), z(c) = sigma(y)(x)sigma(y) + c * P_sigma(L)(rho(x)rho).
        #     z(c) lies in sigma(aff face) and is positive for small c; D(x||z(c)) < Leibniz proves the defect.
        Edir = Ls @ proj
        xx = np.kron(y, y); z0 = np.kron(ys, ys)
        best = (0.0, 2 * float(th) * JT)
        for cc in np.linspace(0, 0.2, 4001)[1:]:
            zc = z0 + cc * Edir
            if zc.min() <= 0:
                break
            val = float(np.sum(xx * np.log(xx / zc)))
            if val < best[1]:
                best = (cc, val)
        print(f"(7) solver-free pair: x = y(x)y, z = sigma(y)(x)sigma(y) + c*P(rho(x)rho), best c = {best[0]:.5f}: D = {best[1]:.9f}"
              f" < Leibniz {2*float(th)*JT:.9f}  (explicit defect >= {2*float(th)*JT - best[1]:.3e}; sum z - sigma(theta)^2 = {(z0 + best[0]*Edir).sum() - float(thc)**2:.1e})")
    print(f"elapsed {time.time()-t_start:.1f}s")


if __name__ == "__main__":
    main()
