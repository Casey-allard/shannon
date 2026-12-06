import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
from scipy.optimize import minimize

def test_is_vanishing_slice_rank_fast(n, edges_set, r1, r2, r3, n_trials=8, seed=42):
    rng = np.random.default_rng(seed)
    target = np.zeros((n, n, n))
    mask = np.zeros((n, n, n), dtype=bool)
    for x in range(n):
        target[x, x, x] = 1.0
        mask[x, x, x] = True
    for x in range(n):
        for y in range(n):
            for z in range(n):
                S = list({x, y, z})
                if len(S) >= 2:
                    indep = True
                    for i in range(len(S)):
                        for j in range(i + 1, len(S)):
                            u, v = S[i], S[j]
                            if (u, v) in edges_set or (v, u) in edges_set:
                                indep = False
                                break
                        if not indep:
                            break
                    if indep:
                        mask[x, y, z] = True

    def unpack(theta):
        pos = 0
        A = theta[pos:pos + r1 * n].reshape(r1, n); pos += r1 * n
        M = theta[pos:pos + r1 * n * n].reshape(r1, n, n); pos += r1 * n * n
        B = theta[pos:pos + r2 * n].reshape(r2, n); pos += r2 * n
        N = theta[pos:pos + r2 * n * n].reshape(r2, n, n); pos += r2 * n * n
        C = theta[pos:pos + r3 * n].reshape(r3, n); pos += r3 * n
        P = theta[pos:pos + r3 * n * n].reshape(r3, n, n); pos += r3 * n * n
        return A, M, B, N, C, P

    def loss_and_grad(theta):
        A, M, B, N, C, P = unpack(theta)
        T = np.zeros((n, n, n))
        if r1 > 0:
            T += np.einsum('ix,iyz->xyz', A, M)
        if r2 > 0:
            T += np.einsum('jy,jxz->xyz', B, N)
        if r3 > 0:
            T += np.einsum('kz,kxy->xyz', C, P)
        R = np.where(mask, T - target, 0.0)
        val = float(np.sum(R * R))
        gA = 2.0 * np.einsum('xyz,iyz->ix', R, M) if r1 > 0 else np.empty(0)
        gM = 2.0 * np.einsum('xyz,ix->iyz', R, A) if r1 > 0 else np.empty(0)
        gB = 2.0 * np.einsum('xyz,jxz->jy', R, N) if r2 > 0 else np.empty(0)
        gN = 2.0 * np.einsum('xyz,jy->jxz', R, B) if r2 > 0 else np.empty(0)
        gC = 2.0 * np.einsum('xyz,kxy->kz', R, P) if r3 > 0 else np.empty(0)
        gP = 2.0 * np.einsum('xyz,kz->kxy', R, C) if r3 > 0 else np.empty(0)
        grad = np.concatenate([gA.ravel(), gM.ravel(), gB.ravel(), gN.ravel(), gC.ravel(), gP.ravel()])
        return val, grad

    dim = (r1 + r2 + r3) * (n + n * n)
    best = 1e9
    for _ in range(n_trials):
        x0 = rng.normal(scale=0.5, size=dim)
        res = minimize(loss_and_grad, x0, jac=True, method="L-BFGS-B", options={"maxiter": 600, "ftol": 1e-15, "gtol": 1e-12})
        if res.fun < best:
            best = res.fun
        if best < 1e-12:
            break
    print(f"[n={n}] slices=({r1},{r2},{r3}) sum={r1+r2+r3} best_loss={best:.3e} (#masked={int(mask.sum())})")
    return best

if __name__ == "__main__":
    C5_e = {(i, (i + 1) % 5) for i in range(5)}
    C7_e = {(i, (i + 1) % 7) for i in range(7)}
    C7c_e = {(i, j) for i in range(7) for j in range(7) if (i - j) % 7 in (2, 3, 4, 5)}

    print("=== Testing IS-vanishing 3-tensor slice rank (non-clique!) ===")
    for r1, r2, r3 in [(2, 0, 0), (1, 1, 0), (1, 1, 1)]:
        test_is_vanishing_slice_rank_fast(5, C5_e, r1, r2, r3)
    for r1, r2, r3 in [(3, 0, 0), (2, 1, 0), (1, 1, 1), (2, 1, 1)]:
        test_is_vanishing_slice_rank_fast(7, C7_e, r1, r2, r3)
    for r1, r2, r3 in [(2, 0, 0), (1, 1, 0), (1, 1, 1)]:
        test_is_vanishing_slice_rank_fast(7, C7c_e, r1, r2, r3)
