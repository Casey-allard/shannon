"""Seat beta b3.  Idea tested: Conjecture beta-C (excess-face formula).  For graphs G, H with single-point
optimal faces {y}, {x} and N0_G := ker K_G = range(X_G) cap 1^perp (X_G a max-rank optimal primal),
Lemma beta-1 proves   L_{GxH} subset  N0_G (x) 1^perp + 1^perp (x) N0_H  =: Lpred.
Conjecture beta-C says equality.  Test on small asymmetric graphs: measure the span of the delta-optimal
face of G x G along (a) random unit directions inside Lpred, (b) random unit directions in the orthogonal
complement of Lpred inside the zero-marginal space.  Equality predicts: (a) spans stay O(1) as delta -> 0,
(b) spans shrink like sqrt(delta).  Lemma beta-1 alone predicts (b)."""
import itertools, math, sys, time, warnings
import numpy as np
import cvxpy as cp

KW = dict(solver="CLARABEL", tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11, max_iter=400)


def th_prob(A, extra=None, obj=None):
    n = A.shape[0]
    Y = cp.Variable((n + 1, n + 1), symmetric=True)
    cons = [Y >> 0, Y[0, 0] == 1] + [Y[i + 1, i + 1] == Y[0, i + 1] for i in range(n)]
    cons += [Y[i + 1, j + 1] == 0 for i in range(n) for j in range(i + 1, n) if A[i, j]]
    x = cp.diag(Y)[1:]
    if extra is not None:
        cons += extra(x)
    pr = cp.Problem(cp.Maximize(cp.sum(x) if obj is None else obj(x)), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        pr.solve(**KW)
    return pr.value, np.array(Y.value), pr.status


def span(A, th, f, delta):
    hi, _, s1 = th_prob(A, extra=lambda x: [cp.sum(x) >= th - delta], obj=lambda x: f @ x)
    lo, _, s2 = th_prob(A, extra=lambda x: [cp.sum(x) >= th - delta], obj=lambda x: -(f @ x))
    return hi + lo, (s1, s2)


def strong(A, B):
    n, m = A.shape[0], B.shape[0]
    return np.kron(A + np.eye(n, dtype=int), B + np.eye(m, dtype=int)) - np.eye(n * m, dtype=int)


def analyse(name, A, rng):
    n = A.shape[0]
    th, Y, st = th_prob(A)
    x = np.diag(Y)[1:]
    X = Y[1:, 1:]                       # X 1 ~ theta * x ; range(X) = N_G under strict complementarity
    ev, U = np.linalg.eigh(X)
    r = int((ev > 1e-6).sum())
    gap = (ev[-r], ev[-r - 1] if r < n else 0.0)
    N = U[:, -r:]
    P1 = np.eye(n) - np.ones((n, n)) / n
    # N0 = range(X) cap 1^perp
    M = np.vstack([np.eye(n) - N @ N.T, np.ones((1, n))])
    u, s, vt = np.linalg.svd(M)
    N0 = vt[(s > 1e-6).sum():].T if (s > 1e-6).sum() < n else np.zeros((n, 0))
    fs = [span(A, th, rng.normal(size=n), 1e-8)[0] for _ in range(2)]
    print(f"{name}: n={n} theta={th:.9f} rank X={r} (eig gap {gap[0]:.2e} / {gap[1]:.2e}) dim N0={N0.shape[1]} "
          f"single-letter face spans(delta=1e-8)={['%.1e' % v for v in fs]}", flush=True)
    if N0.shape[1] == 0:
        print("   rank-1 primal: no excess predicted (proportional, theta = alpha)")
        return
    A2 = strong(A, A)
    th2 = th * th
    # Lpred = N0 (x) 1perp + 1perp (x) N0  (as a subspace of R^{n*n})
    B1 = np.linalg.svd(P1)[0][:, : n - 1]
    gens = [np.kron(N0[:, [a]], B1[:, [b]]) for a in range(N0.shape[1]) for b in range(n - 1)]
    gens += [np.kron(B1[:, [b]], N0[:, [a]]) for a in range(N0.shape[1]) for b in range(n - 1)]
    G = np.hstack(gens)
    u, s, vt = np.linalg.svd(G, full_matrices=False)
    Lp = u[:, : (s > 1e-9).sum()]
    Efull = np.kron(B1, B1)             # zero-marginal space
    comp = Efull - Lp @ (Lp.T @ Efull)
    u, s, vt = np.linalg.svd(comp, full_matrices=False)
    Lc = u[:, : (s > 1e-9).sum()]
    print(f"   product: {n*n} vertices; dim Lpred={Lp.shape[1]}, dim complement in zero-marginal space={Lc.shape[1]}")
    for lab, S in (("inside Lpred ", Lp), ("complement   ", Lc)):
        for trial in range(2):
            f = S @ rng.normal(size=S.shape[1]); f /= np.linalg.norm(f)
            out = []
            for delta in (1e-5, 1e-7, 1e-9):
                sp, stt = span(A2, th2, f, delta)
                out.append(sp)
            print(f"   {lab} dir {trial}: span at delta=1e-5,1e-7,1e-9: " + ", ".join(f"{v:.3e}" for v in out), flush=True)


def main():
    rng = np.random.default_rng(8)
    t0 = time.time()
    # control: C5 (N0 = modes +-2; Stage-26-type excess known for C5^2)
    C5 = np.zeros((5, 5), int)
    for i in range(5):
        C5[i, (i + 1) % 5] = C5[(i + 1) % 5, i] = 1
    analyse("C5 (control, vertex-transitive)", C5, rng)
    # asymmetric small graphs: C5 with one extra vertex joined to k consecutive cycle vertices, and random graphs
    def c5_plus(nbrs):
        A = np.zeros((6, 6), int); A[:5, :5] = C5
        for v in nbrs:
            A[5, v] = A[v, 5] = 1
        return A
    analyse("C5 + vertex ~ {0,1,2}", c5_plus([0, 1, 2]), rng)
    analyse("C5 + vertex ~ {0,1,2,3}", c5_plus([0, 1, 2, 3]), rng)
    done = 0
    seed = 0
    while done < 3 and seed < 200:
        r2 = np.random.default_rng(seed); seed += 1
        n = 7
        U = np.triu((r2.random((n, n)) < 0.5).astype(int), 1); A = U + U.T
        th, Y, st = th_prob(A)
        if abs(th - round(th)) < 1e-4:
            continue
        analyse(f"G(7,1/2) seed {seed-1}", A, rng)
        done += 1
    print(f"elapsed {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
