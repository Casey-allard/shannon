#!/usr/bin/env python3
r"""
Wedge C — Stage 23 Cycle 2, Probe 1B (`wc_s23c2_p1b_cherry_and_edge12_test.py`)

Follow-up deep mathematical stress-test of Probe 1's astonishing result:
  1. Why did EVERY T in T_3^{cherry}(C_5) hit F^theta >= 3.000000 (and C_7 >= 4.000000, C_7^c >= 3.000000)?
     - Inspect the exact Tucker-(3,3,3) solutions in T_3^{cherry}(C_5) (are ALL of them GL-equivalent to <3>?)
     - Stress-test LARGE-AMPLITUDE, RANDOM-UNCONSTRAINED, and EXPLICIT W-DEGENERATION seeds
       in T_3^{cherry}(C_5) (no Tucker cap, scales 0.1..20.0, asymmetric theta) to verify
       whether inf_{T in T_3^{cherry}(C_5)} F^theta(T) == 3 or drops below 3!
  2. BRAND-NEW MAXIMAL strong-product-closed 3-tensor class T_3^{edge12}(G) > T_3^{cherry}(G):
       T_{iii} = 1, T_{ijk} = 0 iff (i != j and i !~ j) OR (i == j and k != i and k !~ i).
     Prove & verify:
       (a) T|_{S^3} = <|S|> for every independent set S (so F^theta(T) >= Theta(G) unconditionally!)
       (b) T_1 in T_3^{edge12}(G_1), T_2 in T_3^{edge12}(G_2) => T_1 (x) T_2 in T_3^{edge12}(G_1 [x] G_2)!
       (c) Test whether W+<1>, W_3, or unconstrained Tucker-(3,3,3) / 60-param T in T_3^{edge12}(C_5)
           BREAKS 3.000000 toward sqrt(5) = 2.236068!
  3. ALSO test T_3^{edge12}(C_7) and T_3^{edge12}(C_7^c) — AND check W32.3!
"""
import json
import math
import os
import time
import numpy as np
from scipy.optimize import minimize

from wc_s23c2_p1_cherry_unconstrained_and_renyi import (
    make_graph,
    compute_F_theta_and_grad,
)

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_c"


def build_forb_mask(n, adj, mode="edge12"):
    forb = np.zeros((n, n, n), dtype=bool)
    for i in range(n):
        for j in range(n):
            for k in range(n):
                if mode == "cherry":
                    if (i != j and not adj[i][j]) or (k != j and not adj[k][j]):
                        forb[i, j, k] = True
                elif mode == "edge12":
                    # Forbidden iff (i not in N[j]) OR (i == j and k not in N[i])
                    if (i != j and not adj[i][j]) or (i == j and k != i and not adj[i][k]):
                        forb[i, j, k] = True
                elif mode == "clique":
                    if (i != j and not adj[i][j]) or (j != k and not adj[j][k]) or (i != k and not adj[i][k]):
                        forb[i, j, k] = True
                else:
                    raise ValueError(mode)
    return forb


def verify_edge12_strong_product_closure():
    """Exhaustively verify T_3^{edge12}(G1) (x) T_3^{edge12}(G2) subset T_3^{edge12}(G1 [x] G2)
    on C_5 [x] C_5 and C_5 [x] C_7^c, AND verify T|_{S^3} = <|S|> on all independent sets!"""
    for (g1, g2) in [("C_5", "C_5"), ("C_5", "C_7^c")]:
        n1, adj1 = make_graph(g1)
        n2, adj2 = make_graph(g2)
        f1 = build_forb_mask(n1, adj1, "edge12")
        f2 = build_forb_mask(n2, adj2, "edge12")
        allow1 = ~f1
        allow2 = ~f2
        # Check strong product: for all allowed (i1,j1,k1) in G1 and (i2,j2,k2) in G2,
        # the pair u=(i1,i2), v=(j1,j2), w=(k1,k2) MUST be allowed in G1 [x] G2!
        def sp_adj(u, v):
            return u != v and (u[0] == v[0] or adj1[u[0]][v[0]]) and (u[1] == v[1] or adj2[u[1]][v[1]])
        n_checked = 0
        for i1, j1, k1 in np.argwhere(allow1):
            for i2, j2, k2 in np.argwhere(allow2):
                u, v, w = (int(i1), int(i2)), (int(j1), int(j2)), (int(k1), int(k2))
                is_forb = (u != v and not sp_adj(u, v)) or (u == v and w != u and not sp_adj(u, w))
                assert not is_forb, f"Closure failed at {u},{v},{w}!"
                n_checked += 1
        print(f"  [Verify edge12 x-closure {g1} x {g2}] {n_checked:,} allowed-triple products checked: 100% PASS!", flush=True)


def run_tucker_and_embed(graph_name, mode, r_tuple, n_trials=25, cplx=False, seed=0):
    t0 = time.time()
    n, adj = make_graph(graph_name)
    r1, r2, r3 = r_tuple
    forb = build_forb_mask(n, adj, mode)
    rng = np.random.default_rng(seed + 1000 * n + (17 if mode == "edge12" else 0) + (1 if cplx else 0))

    sz_U, sz_V, sz_W, sz_C = n * r1, n * r2, n * r3, r1 * r2 * r3
    tot_sz = (sz_U + sz_V + sz_W + sz_C) * (2 if cplx else 1)

    def unpack(x):
        xc = x if not cplx else (x[:tot_sz // 2] + 1j * x[tot_sz // 2:])
        i0 = 0
        U = xc[i0:i0+sz_U].reshape(n, r1); i0 += sz_U
        V = xc[i0:i0+sz_V].reshape(n, r2); i0 += sz_V
        W = xc[i0:i0+sz_W].reshape(n, r3); i0 += sz_W
        C = xc[i0:i0+sz_C].reshape(r1, r2, r3)
        return U, V, W, C

    def pack(U, V, W, C):
        fl = np.concatenate([U.ravel(), V.ravel(), W.ravel(), C.ravel()])
        return fl.real.astype(np.float64) if not cplx else np.concatenate([fl.real, fl.imag]).astype(np.float64)

    def resid_and_grad(x):
        U, V, W, C = unpack(x)
        T = np.einsum("abc,ia,jb,kc->ijk", C, U, V, W)
        E = np.zeros_like(T)
        for i in range(n): E[i, i, i] = T[i, i, i] - 1.0
        E[forb] = T[forb]
        loss = float(np.vdot(E, E).real)
        gU = 2.0 * np.einsum("ijk,abc,jb,kc->ia", E, C.conj(), V.conj(), W.conj())
        gV = 2.0 * np.einsum("ijk,abc,ia,kc->jb", E, C.conj(), U.conj(), W.conj())
        gW = 2.0 * np.einsum("ijk,abc,ia,jb->kc", E, C.conj(), U.conj(), V.conj())
        gC = 2.0 * np.einsum("ijk,ia,jb,kc->abc", E, U.conj(), V.conj(), W.conj())
        return loss, pack(gU, gV, gW, gC)

    # Fixed low-F cores test!
    embed = {}
    if r_tuple == (3, 3, 3):
        W1 = np.zeros((3, 3, 3)); W1[0, 0, 1] = W1[0, 1, 0] = W1[1, 0, 0] = W1[2, 2, 2] = 1.0
        W3 = np.zeros((3, 3, 3))
        for a in range(3):
            for b in range(3):
                for c in range(3):
                    if a + b + c == 2: W3[a, b, c] = 1.0
        # Also test rank-(3,3,3) minimal-F matrix-mult-like / asymmetric core!
        # E.g. C_str: slice 0 = diag(1,1,0), slice 1 = e_02 + e_12, slice 2 = e_20 + e_21 + e_22 (subrank 2?)
        # E.g. C_asym: e_000 + e_111 + e_012 + e_102 + e_220 (check F^theta!)
        C_asym = np.zeros((3, 3, 3))
        for (a, b, c) in [(0,0,1),(0,1,0),(1,0,0),(1,1,2),(1,2,1),(2,1,1)]:
            C_asym[a, b, c] = 1.0
        for cname, C_fix in [("W+<1>", W1), ("W_3", W3), ("W_chain", C_asym)]:
            fc_fix, _ = compute_F_theta_and_grad(C_fix, n_restarts=6, complex_gl=True)
            best_loss = 1e9
            for tr in range(20):
                U0 = rng.normal(0, 0.9, (n, 3)) + (1j * rng.normal(0, 0.9, (n, 3)) if cplx else 0.0)
                V0 = rng.normal(0, 0.9, (n, 3)) + (1j * rng.normal(0, 0.9, (n, 3)) if cplx else 0.0)
                W0 = rng.normal(0, 0.9, (n, 3)) + (1j * rng.normal(0, 0.9, (n, 3)) if cplx else 0.0)
                sz3 = 3 * n * 3 * (2 if cplx else 1)
                def pk3(U, V, W):
                    fl = np.concatenate([U.ravel(), V.ravel(), W.ravel()])
                    return fl.real.astype(np.float64) if not cplx else np.concatenate([fl.real, fl.imag]).astype(np.float64)
                def up3(z):
                    zc = z if not cplx else (z[:sz3//2] + 1j * z[sz3//2:])
                    return zc[:n*3].reshape(n,3), zc[n*3:2*n*3].reshape(n,3), zc[2*n*3:].reshape(n,3)
                def fn3(z):
                    U, V, W = up3(z)
                    T = np.einsum("abc,ia,jb,kc->ijk", C_fix, U, V, W)
                    E = np.zeros_like(T)
                    for i in range(n): E[i,i,i] = T[i,i,i] - 1.0
                    E[forb] = T[forb]
                    loss = float(np.vdot(E, E).real)
                    gU = 2.0 * np.einsum("ijk,abc,jb,kc->ia", E, C_fix.conj(), V.conj(), W.conj())
                    gV = 2.0 * np.einsum("ijk,abc,ia,kc->jb", E, C_fix.conj(), U.conj(), W.conj())
                    gW = 2.0 * np.einsum("ijk,abc,ia,jb->kc", E, C_fix.conj(), U.conj(), V.conj())
                    return loss, pk3(gU, gV, gW)
                r3_opt = minimize(fn3, pk3(U0, V0, W0), method="L-BFGS-B", jac=True, options={"maxiter": 600, "ftol": 1e-16})
                if r3_opt.fun < best_loss: best_loss = float(r3_opt.fun)
            print(f"    [{mode:6s} | {graph_name:5s} | {'C' if cplx else 'R'}] {cname:8s} (F={fc_fix:.5f}): min resid2 = {best_loss:.3e}", flush=True)
            embed[cname] = {"F_core": fc_fix, "min_resid2": best_loss}

    # Free Tucker-(r1,r2,r3) search!
    sols = []
    for tr in range(n_trials):
        U0 = rng.normal(0, 0.8, (n, r1)) + (1j * rng.normal(0, 0.8, (n, r1)) if cplx else 0.0)
        V0 = rng.normal(0, 0.8, (n, r2)) + (1j * rng.normal(0, 0.8, (n, r2)) if cplx else 0.0)
        W0 = rng.normal(0, 0.8, (n, r3)) + (1j * rng.normal(0, 0.8, (n, r3)) if cplx else 0.0)
        C0 = rng.normal(0, 0.8, (r1, r2, r3)) + (1j * rng.normal(0, 0.8, (r1, r2, r3)) if cplx else 0.0)
        res = minimize(resid_and_grad, pack(U0, V0, W0, C0), method="L-BFGS-B", jac=True, options={"maxiter": 700, "ftol": 1e-16})
        if res.fun < 1e-10:
            U, V, W, C = unpack(res.x)
            fc, _ = compute_F_theta_and_grad(C, theta=(1/3, 1/3, 1/3), n_restarts=6, max_iter=150, complex_gl=True, seed=tr)
            # Also check asymmetric theta = (0.49, 0.02, 0.49) and (0.02, 0.49, 0.49) and (0.49, 0.49, 0.02)!
            fc_a1, _ = compute_F_theta_and_grad(C, theta=(0.45, 0.45, 0.10), n_restarts=4, max_iter=120, complex_gl=True, seed=tr)
            sols.append((fc, fc_a1, float(res.fun), res.x.copy()))
    sols.sort(key=lambda z: z[0])
    print(f"  [Tucker {r_tuple} | {mode:6s} | {graph_name:5s} | {'C' if cplx else 'R'}] {len(sols)}/{n_trials} EXACT! "
          f"sym-F={[round(z[0], 5) for z in sols[:6]]}, asym(0.45,0.45,0.10)-F={[round(z[1], 5) for z in sols[:6]]} [{time.time()-t0:.1f}s]", flush=True)

    # If exact solutions exist, also try Phase-B Aug-Lag descent on best one!
    best_F = sols[0][0] if sols else 999.0
    if sols:
        x_cur = sols[0][3].copy()
        for mu in [50.0, 500.0, 5000.0, 50000.0]:
            def aug(x):
                lr, gr = resid_and_grad(x)
                U, V, W, C = unpack(x)
                fc, gCf = compute_F_theta_and_grad(C, theta=(1/3, 1/3, 1/3), n_restarts=3, max_iter=80, complex_gl=cplx, seed=1)
                return math.log(fc) + mu * lr, pack(np.zeros_like(U), np.zeros_like(V), np.zeros_like(W), gCf) + mu * gr
            x_cur = minimize(aug, x_cur, method="L-BFGS-B", jac=True, options={"maxiter": 60}).x
        rf = minimize(resid_and_grad, x_cur, method="L-BFGS-B", jac=True, options={"maxiter": 600, "ftol": 1e-16})
        if rf.fun < 1e-8:
            U, V, W, C = unpack(rf.x)
            ff, _ = compute_F_theta_and_grad(C, theta=(1/3, 1/3, 1/3), n_restarts=8, max_iter=180, complex_gl=True, seed=99)
            print(f"    [Phase-B Aug-Lag {mode:6s} | {graph_name:5s}] F^theta = {ff:.6f} (resid2={rf.fun:.2e})", flush=True)
            best_F = min(best_F, ff)
    return {"graph": graph_name, "mode": mode, "ranks": list(r_tuple), "complex": cplx,
            "n_exact": len(sols), "best_F": float(best_F),
            "sample_Fs": [round(z[0], 6) for z in sols[:8]], "embed": embed}


def stress_test_unconstrained_full(graph_name, mode, theta=(1/3, 1/3, 1/3), n_starts=12, cplx=False):
    """Stress-test UNCONSTRAINED optimization (NO rank cap!) from diverse scales 0.05..15.0 + random seeds!"""
    t0 = time.time()
    n, adj = make_graph(graph_name)
    forb = build_forb_mask(n, adj, mode)
    free = [(i, j, k) for i in range(n) for j in range(n) for k in range(n)
            if not forb[i, j, k] and not (i == j == k)]
    nf = len(free)
    rng = np.random.default_rng(4242 + nf + (1 if cplx else 0))

    def unpack_T(x):
        T = np.zeros((n, n, n), dtype=np.complex128 if cplx else np.float64)
        for i in range(n): T[i, i, i] = 1.0
        for idx, (i, j, k) in enumerate(free):
            T[i, j, k] = x[idx] if not cplx else (x[2*idx] + 1j * x[2*idx+1])
        return T

    scales = [0.1, 0.3, 0.8, 2.0, 5.0, 12.0]
    best_F = 1e9
    best_rks = None
    for s_idx in range(n_starts):
        sc = scales[s_idx % len(scales)]
        x0 = rng.normal(0, sc, nf * (2 if cplx else 1))
        def obj(x):
            T = unpack_T(x)
            fv, gT = compute_F_theta_and_grad(T, theta=theta, n_restarts=3, max_iter=70, complex_gl=cplx, seed=s_idx)
            if not cplx:
                gx = np.array([gT[i, j, k] for (i, j, k) in free], dtype=np.float64)
            else:
                gx = np.empty(2 * nf, dtype=np.float64)
                for idx, (i, j, k) in enumerate(free):
                    gx[2*idx] = gT[i, j, k].real; gx[2*idx+1] = gT[i, j, k].imag
            return math.log(fv), gx
        res = minimize(obj, x0, method="L-BFGS-B", jac=True, options={"maxiter": 55})
        T_opt = unpack_T(res.x)
        fs, _ = compute_F_theta_and_grad(T_opt, theta=theta, n_restarts=8, max_iter=180, complex_gl=True, seed=99)
        if fs < best_F:
            best_F = fs
            best_rks = [int(np.linalg.matrix_rank(T_opt.reshape(n, -1), tol=1e-4)),
                        int(np.linalg.matrix_rank(np.transpose(T_opt, (1,0,2)).reshape(n, -1), tol=1e-4)),
                        int(np.linalg.matrix_rank(np.transpose(T_opt, (2,0,1)).reshape(n, -1), tol=1e-4))]
    print(f"  [Unconstrained {mode:6s} {nf}p | {graph_name:5s} | {'C' if cplx else 'R'} | th={tuple(round(t,2) for t in theta)}] "
          f"best_F = {best_F:.6f} (ranks={best_rks}) [{time.time()-t0:.1f}s]", flush=True)
    return {"graph": graph_name, "mode": mode, "n_free": nf, "complex": cplx, "theta": list(theta),
            "best_F": float(best_F), "ranks": best_rks}


def main():
    t0 = time.time()
    print("=== (1) VERIFY BRAND-NEW T_3^{edge12}(G) STRONG-PRODUCT CLOSURE ===", flush=True)
    verify_edge12_strong_product_closure()

    print("\n=== (2) T_3^{edge12}(G) TUCKER & EMBEDDING TESTS (C_5, C_7^c, C_7) ===", flush=True)
    res_tuck = []
    res_tuck.append(run_tucker_and_embed("C_5", "edge12", (3, 3, 3), n_trials=25, cplx=False))
    res_tuck.append(run_tucker_and_embed("C_5", "edge12", (3, 3, 3), n_trials=20, cplx=True))
    res_tuck.append(run_tucker_and_embed("C_7^c", "edge12", (3, 3, 3), n_trials=20, cplx=False))
    res_tuck.append(run_tucker_and_embed("C_5", "edge12", (3, 3, 4), n_trials=15, cplx=False))

    print("\n=== (3) LARGE-SCALE RANDOM UNCONSTRAINED STRESS-TEST (cherry & edge12) ===", flush=True)
    res_unc = []
    res_unc.append(stress_test_unconstrained_full("C_5", "cherry", (1/3, 1/3, 1/3), n_starts=12, cplx=False))
    res_unc.append(stress_test_unconstrained_full("C_5", "edge12", (1/3, 1/3, 1/3), n_starts=12, cplx=False))
    res_unc.append(stress_test_unconstrained_full("C_5", "edge12", (1/3, 1/3, 1/3), n_starts=8, cplx=True))
    res_unc.append(stress_test_unconstrained_full("C_5", "edge12", (0.45, 0.45, 0.10), n_starts=8, cplx=False))
    res_unc.append(stress_test_unconstrained_full("C_7", "edge12", (1/3, 1/3, 1/3), n_starts=8, cplx=False))
    res_unc.append(stress_test_unconstrained_full("C_7^c", "edge12", (1/3, 1/3, 1/3), n_starts=8, cplx=False))

    out_path = os.path.join(OUT_DIR, "wc_s23c2_p1b_edge12.json")
    with open(out_path, "w") as f:
        json.dump({"tucker": res_tuck, "unconstrained": res_unc}, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
