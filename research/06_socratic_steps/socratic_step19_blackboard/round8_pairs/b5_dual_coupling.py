"""Seat beta b5.  Two checks of the dual side.

(A) Gmix x Gmix, invariant dual coupling.  w_s = (1/theta^2)(1 + s*e), e = (y_b,-y_a) x (y_b,-y_a) (layer pattern),
    pairs to 1 with the product point y x y for every s.  w_s lies in the dual face W_{Gmix^2} iff
    theta(Gmix^2, weights 1 + s*e) = theta^2  (weighted theta = support function of TH).  Any dual-feasible A
    gives an upper bound; the product point gives the lower bound theta^2 exactly.  So
        0 <= theta(Gmix^2, 1+s e) - theta^2 <= ub(s) - theta^2 ,
    and the dual coupling exists iff this excess is 0 on an interval of s.  We print ub(s) - theta^2 and
    its ratio to s^2 (a constant ratio = no dual coupling; excess at the solver floor = dual coupling).

(B) Small asymmetric gadget (b3's G(7,1/2) seed 2; rank X = 3): affine dimension of the optimal face of
    G x G (Conjecture beta-C predicted 20 -- KILLED: the face has dimension 12, the linear formula of b8) and of its dual face
    (upper bound ker X (x) ker X = 16; Theorem beta-6 gives the product of the factor dual faces)."""
import itertools, math, sys, time, warnings
import numpy as np
import cvxpy as cp
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/round8_pairs")
from b2_gmix_coupling import layer_disp, product_structure, build, solve, TH_GMIX, YA, YB
from b3_excess_formula import th_prob, strong, KW


def part_A():
    gmix = layer_disp({1, 6}, {2, 5}, {0})
    edges = product_structure(gmix, gmix)
    nv, coefs = build(edges, 4)
    th2 = TH_GMIX ** 2
    yp = np.array([YB, -YA])
    e = np.kron(yp, yp); e = e / np.abs(e).max()
    print("(A) Gmix^2 dual coupling direction e (layer pattern aa,ab,ba,bb) =", np.round(e, 6))
    v0, ub0, st = solve(nv, coefs, np.ones(4), 4, 49)
    print(f"    floor: ub(0) - theta^2 = {ub0 - th2:.3e}")
    for s in (0.3, 0.1, 0.03, 0.01, -0.01, -0.03, -0.1, -0.3):
        v, ub, st = solve(nv, coefs, 1 + s * e, 4, 49)
        print(f"    s={s:+.2f}: ub - theta^2 = {ub - th2:.4e}   (ub - theta^2 - floor)/s^2 = {(ub - th2 - (ub0 - th2)) / s**2:.4f}  [{st}]", flush=True)


def face_points(A, th, dirs, delta, extra_pairs=None):
    pts = []
    for f in dirs:
        def ex(x):
            c = [cp.sum(x) >= th - delta]
            return c
        val, Y, st = th_prob(A, extra=ex, obj=lambda x: f @ x)
        pts.append(np.diag(Y)[1:])
    return np.array(pts)


def part_B():
    r2 = np.random.default_rng(2); n = 7
    U = np.triu((r2.random((n, n)) < 0.5).astype(int), 1); A = U + U.T
    th, Y, st = th_prob(A)
    y = np.diag(Y)[1:]
    A2 = strong(A, A); N = n * n
    rng = np.random.default_rng(11)
    P1 = np.eye(n) - np.ones((n, n)) / n
    dirs = [np.kron(P1, P1) @ rng.normal(size=N) for _ in range(45)]
    pts = face_points(A2, th * th, dirs, 1e-9)
    d = pts - np.kron(y, y)
    sv = np.linalg.svd(d, compute_uv=False)
    print("(B) primal face of G x G: singular values of (face points - y x y):")
    print("    ", np.array2string(sv[:26], precision=3, suppress_small=False))
    print(f"    count > 1e-2: {(sv > 1e-2).sum()}   count > 1e-3: {(sv > 1e-3).sum()}   (beta-C predicted 20; linear formula b8: 12)")
    # dual face: w in TH(complement of G x G) with <p,w> >= 1 - delta for the sampled face points and y x y
    Ac = 1 - A2 - np.eye(N, dtype=int)
    allp = np.vstack([pts, np.kron(y, y)[None, :]])
    pbar = allp.mean(0)                                   # a relative-interior-ish point of the face
    wpts = []
    for k in range(24):
        f = rng.normal(size=N)
        try:
            val, Yw, st = th_prob(Ac, extra=lambda w: [pbar @ w >= 1 - 1e-7], obj=lambda w: f @ w)
        except Exception:
            continue
        wpts.append(np.diag(Yw)[1:])
    if len(wpts) < 2:
        print("    dual-face sampling: CLARABEL failed on every sample for this graph; superseded by b14 (linear formula) and b16 (G9 x G9)")
        return
    wpts = np.array(wpts)
    dw = wpts - 1.0 / (th * th)
    svw = np.linalg.svd(dw, compute_uv=False)
    print("    dual face: singular values of (w - 1/theta^2):")
    print("    ", np.array2string(svw[:22], precision=3))
    print(f"    count > 1e-2: {(svw > 1e-2).sum()}   count > 1e-3: {(svw > 1e-3).sum()}   (Theorem beta-6: W_G trivial here? see b14; kerX(x)kerX is only an upper bound)")
    # containment checks: face directions inside Lpred; dual directions inside ker X (x) ker X
    X = Y[1:, 1:]; ev, Uv = np.linalg.eigh(X); r = int((ev > 1e-6).sum())
    R = Uv[:, -r:]; Kx = Uv[:, : n - r]
    M = np.vstack([np.eye(n) - R @ R.T, np.ones((1, n))]); u, s, vt = np.linalg.svd(M)
    N0 = vt[(s > 1e-6).sum():].T
    B1 = np.linalg.svd(P1)[0][:, : n - 1]
    Lp = np.linalg.svd(np.hstack([np.kron(N0, B1), np.kron(B1, N0)]), full_matrices=False)
    Lp = Lp[0][:, : (Lp[1] > 1e-9).sum()]
    res = d - (d @ Lp) @ Lp.T
    KK = np.kron(Kx, Kx)
    resw = dw - (dw @ KK) @ KK.T
    print(f"    max distance of primal face directions from Lpred: {np.abs(res).max():.2e};"
          f" of dual face directions from kerX(x)kerX: {np.abs(resw).max():.2e}")


if __name__ == "__main__":
    t0 = time.time()
    part_A()
    print(f"  elapsed {time.time()-t0:.1f}s", flush=True)
    part_B()
    print(f"  elapsed {time.time()-t0:.1f}s")
