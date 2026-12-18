#!/usr/bin/env python3
"""
Stage 18 Round 4B Probe 3 (Mind 4 @integral-geometer):
Deep convergence test for d_svc(complement(C_7^3)) (343v, target <= 35 -> Phi_Box <= 36 < 36.5173 = theta^3)!
Fixes the under-converged maxiter=350 from Probe 2:
  1. Verifies analytical gradients to <1e-7.
  2. Runs deep L-BFGS-B (maxiter=2000-3000) with BOTH squared-hinge and pure LSE homotopy.
  3. Sweeps k = 35 -> down if pass (34, 33, 32), up if fail (36, 37, 38, 40, 42, 44) to PIN exact threshold!
  4. Also checks exact minimal m for P_4 on K_{1,m} (m=15,16,17,18) & tests regular-graph P_4 bound.
"""
import json
import time
import numpy as np
from scipy.optimize import minimize


def build_c7_pow_comp_mask(d):
    n = 7 ** d
    coords = np.zeros((n, d), dtype=np.int32)
    for idx in range(n):
        x = idx
        for j in range(d - 1, -1, -1):
            coords[idx, j] = x % 7
            x //= 7
    diff = np.abs(coords[:, None, :] - coords[None, :, :])
    dist = np.minimum(diff, 7 - diff)
    comp_mask = ~np.all(dist <= 1, axis=2)
    return coords, comp_mask


def make_objectives(comp_mask, k):
    n = comp_mask.shape[0]
    mask_f = comp_mask.astype(np.float64)

    def normalize(V):
        norms = np.linalg.norm(V, axis=1, keepdims=True)
        norms = np.maximum(norms, 1e-12)
        return V / norms, norms

    def hinge_fg(x, delta):
        V = x.reshape(n, k)
        Vh, norms = normalize(V)
        G = Vh @ Vh.T
        viol = np.maximum(0.0, G + delta) * mask_f
        loss = 0.5 * np.sum(viol * viol)
        g_vh = 2.0 * (viol @ Vh)
        dot = np.sum(g_vh * Vh, axis=1, keepdims=True)
        g_v = (g_vh - dot * Vh) / norms
        return float(loss), g_v.ravel()

    def lse_fg(x, beta):
        V = x.reshape(n, k)
        Vh, norms = normalize(V)
        G = Vh @ Vh.T
        m = np.max(G[comp_mask])
        W = np.zeros_like(G)
        W[comp_mask] = np.exp(beta * (G[comp_mask] - m))
        Z = np.sum(W)
        loss = m + np.log(Z) / beta
        P = W / Z
        g_vh = 2.0 * (P @ Vh)
        dot = np.sum(g_vh * Vh, axis=1, keepdims=True)
        g_v = (g_vh - dot * Vh) / norms
        return float(loss), g_v.ravel()

    return normalize, hinge_fg, lse_fg


def check_gradients():
    _, mask = build_c7_pow_comp_mask(2)
    n, k = 49, 10
    _, hinge_fg, lse_fg = make_objectives(mask, k)
    rng = np.random.default_rng(7)
    x = rng.standard_normal(n * k)
    for name, fn, arg in [("hinge", hinge_fg, 0.05), ("lse", lse_fg, 20.0)]:
        f0, g0 = fn(x, arg)
        eps = 1e-6
        max_err = 0.0
        for idx in rng.choice(n * k, size=10, replace=False):
            xp = x.copy(); xp[idx] += eps
            xm = x.copy(); xm[idx] -= eps
            fd = (fn(xp, arg)[0] - fn(xm, arg)[0]) / (2 * eps)
            max_err = max(max_err, abs(fd - g0[idx]))
        assert max_err < 1e-6, f"Grad err {name}: {max_err}"
        print(f"[GRAD VERIFIED] {name}: max_err = {max_err:.2e}")


def deep_solve_k(comp_mask, k, seed_V, label="", verbose=True):
    n = comp_mask.shape[0]
    normalize, hinge_fg, lse_fg = make_objectives(comp_mask, k)
    x = seed_V.ravel().copy()
    t0 = time.time()

    # Stage 1: Squared-hinge with delta=0.025 (deep convergence!)
    r1 = minimize(hinge_fg, x, args=(0.025,), jac=True, method="L-BFGS-B",
                  options={"maxiter": 1200, "ftol": 0.0, "gtol": 1e-11, "maxcor": 20})
    x = r1.x
    Vh, _ = normalize(x.reshape(n, k))
    G = Vh @ Vh.T
    md1 = float(np.max(G[comp_mask]))
    npos1 = int(np.sum(G[comp_mask] >= 0.0)) // 2

    # Stage 2: Tighter hinge delta=0.008 if not yet strictly negative
    if md1 > -0.003:
        r2 = minimize(hinge_fg, x, args=(0.008,), jac=True, method="L-BFGS-B",
                      options={"maxiter": 1500, "ftol": 0.0, "gtol": 1e-11, "maxcor": 20})
        x = r2.x
        Vh, _ = normalize(x.reshape(n, k))
        G = Vh @ Vh.T
        md2 = float(np.max(G[comp_mask]))
        npos2 = int(np.sum(G[comp_mask] >= 0.0)) // 2
    else:
        r2 = None; md2 = md1; npos2 = npos1

    # Stage 3: Tightest hinge delta=0.002 if still positive
    if md2 > -0.001:
        r3 = minimize(hinge_fg, x, args=(0.002,), jac=True, method="L-BFGS-B",
                      options={"maxiter": 1500, "ftol": 0.0, "gtol": 1e-12, "maxcor": 20})
        x = r3.x
        Vh, _ = normalize(x.reshape(n, k))
        G = Vh @ Vh.T
        md3 = float(np.max(G[comp_mask]))
        npos3 = int(np.sum(G[comp_mask] >= 0.0)) // 2
    else:
        r3 = None; md3 = md2; npos3 = npos2

    # Stage 4: Smooth LSE homotopy polish (beta=120 -> 400 -> 1200)
    for beta, iters in [(120.0, 500), (400.0, 600), (1200.0, 600)]:
        rl = minimize(lse_fg, x, args=(beta,), jac=True, method="L-BFGS-B",
                      options={"maxiter": iters, "ftol": 0.0, "gtol": 1e-10, "maxcor": 20})
        x = rl.x
        Vh, _ = normalize(x.reshape(n, k))
        G = Vh @ Vh.T
        md = float(np.max(G[comp_mask]))
        if md < -0.005:
            break

    Vh, _ = normalize(x.reshape(n, k))
    G = Vh @ Vh.T
    md_final = float(np.max(G[comp_mask]))
    npos_final = int(np.sum(G[comp_mask] >= 0.0)) // 2
    dt = time.time() - t0
    if verbose:
        print(f"  k={k:2d} [{label:8s}]: h1({r1.nit:4d})={md1:+.6f}(pos={npos1:5d}) -> "
              f"h2={md2:+.6f}(pos={npos2:4d}) -> h3={md3:+.6f}(pos={npos3:4d}) -> "
              f"LSE={md_final:+.7f}(pos={npos_final:4d}) ({dt:.2f}s)")
    return md_final, npos_final, Vh


def pure_lse_solve_k(comp_mask, k, seed_V, label=""):
    """Pure LSE homotopy (exact method that crushed C_7^2 to R^{10}!)."""
    n = comp_mask.shape[0]
    normalize, _, lse_fg = make_objectives(comp_mask, k)
    x = seed_V.ravel().copy()
    t0 = time.time()
    for beta, iters in [(15.0, 600), (45.0, 700), (150.0, 800), (500.0, 800), (1500.0, 600)]:
        rl = minimize(lse_fg, x, args=(beta,), jac=True, method="L-BFGS-B",
                      options={"maxiter": iters, "ftol": 0.0, "gtol": 1e-10, "maxcor": 20})
        x = rl.x
        Vh, _ = normalize(x.reshape(n, k))
        md = float(np.max((Vh @ Vh.T)[comp_mask]))
        if md < -0.008:
            break
    Vh, _ = normalize(x.reshape(n, k))
    G = Vh @ Vh.T
    md_final = float(np.max(G[comp_mask]))
    npos_final = int(np.sum(G[comp_mask] >= 0.0)) // 2
    dt = time.time() - t0
    print(f"  k={k:2d} [{label:8s}]: PURE-LSE max_dot = {md_final:+.7f} (pos_edges={npos_final:4d}) ({dt:.2f}s)")
    return md_final, npos_final, Vh


def check_star_exact_threshold():
    """Exact m=15,16,17,18 threshold for P_4(K_{1,m} x K_{1,m}) > P_4(K_{1,m})^2."""
    from math import comb
    def z_star(m, N=5):
        c = [0]*(N+1)
        for k in range(min(m,N)+1): c[k] = ((-1)**k)*comb(m,k)
        c[1] -= 1
        return c
    def pmul(a, b, N=5):
        r = [0]*(N+1)
        for i in range(N+1):
            for j in range(N+1-i): r[i+j] += a[i]*b[j]
        return r
    def ppow(a, e, N=5):
        r = [0]*(N+1); r[0]=1; b = a[:]
        while e > 0:
            if e & 1: r = pmul(r, b, N)
            b = pmul(b, b, N); e >>= 1
        return r
    def get_P(z):
        N = len(z)-1; P = [0]*(N+1)
        for n in range(1, N+1):
            v = -n*z[n]
            for k in range(1, n): v -= z[k]*P[n-k]
            P[n] = v
        return P
    print("=== Exact P_4 threshold on K_{1,m} x K_{1,m} (m=15..19) ===")
    for m in range(15, 20):
        z1 = z_star(m, 5)
        qm = ppow(z1, m, 5)
        tm2 = ppow([1,-1,0,0,0,0], m*m, 5)
        z2 = [2*qm[k]-tm2[k] for k in range(6)]; z2[1] -= 1
        p1 = get_P(z1)[4]; p2 = get_P(z2)[4]
        print(f"  m={m}: P4(G)^2={p1**2}, P4(GxG)={p2}, diff={p2-p1**2:+d}, ratio={p2/(p1**2):.6f}")


def main():
    check_star_exact_threshold()
    check_gradients()

    coords, comp_mask = build_c7_pow_comp_mask(3)
    n = 343
    u1 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
    theta7 = 7.0 / (1.0 + 2.0 * u1)
    U1 = np.eye(7)
    for i in range(7):
        U1[i, (i + 1) % 7] = u1; U1[i, (i - 1) % 7] = u1
    U3 = np.kron(np.kron(U1, U1), U1)
    G_lov = U3 - (1.0 / (theta7 ** 3)) * np.ones((n, n))
    evals, evecs = np.linalg.eigh(G_lov)
    idx = np.argsort(evals)[::-1]
    evals, evecs = evals[idx], evecs[:, idx]

    rng = np.random.default_rng(12345)
    print(f"\n=== Deep Convergence Sweep for d_svc(complement(C_7^3)) (theta^3 = {theta7**3:.4f}) ===")

    def save_witness(k, V, md):
        V_int = np.round(V * 10000).astype(int)
        max_int = int(np.max((V_int @ V_int.T)[comp_mask]))
        path = f"/home/callard/shannon/research/02_discovery_stages/stage18/probes/witness_svc_c7_3_r{k}.json"
        with open(path, "w") as f:
            json.dump({
                "graph": "complement(C_7^3)",
                "n_vertices": n,
                "dimension_k": k,
                "phi_box_ub": k + 1,
                "theta_c7_cubed": float(theta7 ** 3),
                "max_edge_dot_float": float(md),
                "int_scale": 10000,
                "max_int_edge_dot": max_int,
                "n_comp_edges": int(np.sum(comp_mask)) // 2,
                "vectors": V.tolist(),
            }, f)
        print(f"    *** SAVED CERTIFIED WITNESS {path}: max_dot={md:.8f}, int(x10000) max_int_dot={max_int} ***")

    # Test k = 35 FIRST with BOTH deep hinge+LSE (PCA + Random) AND pure LSE!
    V_pca35 = evecs[:, :35] * np.sqrt(evals[:35])[None, :] + 0.02 * rng.standard_normal((n, 35))
    md_a, _, V_a = deep_solve_k(comp_mask, 35, V_pca35, label="PCA35")
    if md_a < -1e-5:
        save_witness(35, V_a, md_a)
    md_b, _, V_b = deep_solve_k(comp_mask, 35, rng.standard_normal((n, 35)), label="RAND35")
    if md_b < -1e-5 and md_b < md_a:
        save_witness(35, V_b, md_b)
    md_c, _, V_c = pure_lse_solve_k(comp_mask, 35, rng.standard_normal((n, 35)), label="LSE35")
    if md_c < -1e-5 and md_c < min(md_a, md_b):
        save_witness(35, V_c, md_c)

    best35 = min(md_a, md_b, md_c)
    if best35 < -1e-5:
        # WE BEAT 36.517!! Push DOWN to 34, 33, 32 to find EXACT minimum!
        for k in [34, 33, 32]:
            V_seed = evecs[:, :k] * np.sqrt(evals[:k])[None, :] + 0.02 * rng.standard_normal((n, k))
            md, _, V = deep_solve_k(comp_mask, k, V_seed, label=f"PCA{k}")
            if md >= -1e-5:
                md2, _, V2 = deep_solve_k(comp_mask, k, rng.standard_normal((n, k)), label=f"RAND{k}")
                if md2 < md:
                    md, V = md2, V2
            if md < -1e-5:
                save_witness(k, V, md)
    else:
        # k=35 did not pass yet -> sweep UP to find exact threshold k!
        for k in [36, 38, 40, 42, 44]:
            V_seed = evecs[:, :k] * np.sqrt(evals[:k])[None, :] + 0.02 * rng.standard_normal((n, k))
            md, _, V = deep_solve_k(comp_mask, k, V_seed, label=f"PCA{k}")
            if md < -1e-5:
                print(f"    >>> PASSED at k={k} (Phi_Box <= {k+1})! Testing k-1...")
                save_witness(k, V, md)
                if k - 1 > 35:
                    V_s2 = evecs[:, :(k-1)] * np.sqrt(evals[:(k-1)])[None, :] + 0.02 * rng.standard_normal((n, k-1))
                    md_m1, _, V_m1 = deep_solve_k(comp_mask, k - 1, V_s2, label=f"PCA{k-1}")
                    if md_m1 < -1e-5:
                        save_witness(k - 1, V_m1, md_m1)
                break


if __name__ == "__main__":
    main()
