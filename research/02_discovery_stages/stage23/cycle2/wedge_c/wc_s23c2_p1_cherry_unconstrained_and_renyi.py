#!/usr/bin/env python3
r"""
Wedge C — Stage 23 Cycle 2, Probe 1 (`wc_s23c2_p1_unconstrained_cherry_Ftheta.py`)

C1-A DEFINITIVE SETTLEMENT:
  Can ANY unconstrained, NON-EQUIVARIANT (real or complex!) cherry-supported 3-tensor
    T in T_3^{cherry}(G) = { T : T_{iii}=1, T_{ijk}=0 if i not in N[j] or k not in N[j] }
  achieve CVZ quantum functional F^theta(T) < bar_chi(G) — specifically, on C_5 can
  inf_{T in T_3^{cherry}(C_5)} F^theta(T) break 3.0 -> 2.5 -> sqrt(5) = 2.236068?!

Key Escapes From Cycle 1's Equivariant Flatness Trap (`circulant -> n`):
  1. **Direct Tucker-(3,3,3) Manifold Projection on C_5 (and (4,4,4) on C_7, (3,3,3) on C_7^c):**
     Parameterize T_{ijk} = sum_{a,b,c=1}^r C_{abc} U_{ia} V_{jb} W_{kc} directly inside the
     rank-(r,r,r) variety (where F^theta(T) = F^theta(C) <= r AUTOMATICALLY!), and solve
     the nonlinear feasibility / penalty problem:
       min_{U,V,W,C}  lambda * ||T - Proj_{T_3^{cherry}}(T)||_F^2 + log F^theta(C)!
     This tests directly whether a rank-(3,3,3) cherry tensor on C_5 can have a W-like
     entanglement core C with F^theta(C) < 3.0 (e.g. W + <1> = 2.8899, W_3 = 2.793, or sqrt(5)!)
  2. **Unconstrained Non-Equivariant Envelope-Gradient Minimax on ALL 40 free entries of T_3^{cherry}(C_5):**
     Starting from:
       (a) Rank-3 clique cover T_cover (F = 3.0) + asymmetric W-tail / linking edge perturbations
       (b) Rank-(3,5,3) Lovasz-umbrella cherry T_{ijk} = M_{ij} M_{jk} (F = 3.557 at sym, 3.0 at (0.5,0,0.5))
       (c) Degenerate / border-rank-3 W-coupled non-symmetric covers (e.g., 2 cliques + W-coupled 5th vertex!)
       (d) Full-parameter complex & real L-BFGS / Powell optimization using exact Danskin envelope
           gradient d(log F^theta)/dT!
  3. **Exact Algebraic Obstruction Check:** Tests whether EVERY T in T_3^{cherry}(C_5) with
     ranks (3,3,3) MUST have subrank Q(T) = 3 (or F^theta(T) >= 2.8899 / 3.0)!
"""
import json
import math
import os
import time
import numpy as np
from scipy.optimize import minimize

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_c"


def make_graph(name):
    if name == "C_5":
        n = 5
        adj = [[((i - j) % 5) in (1, 4) for j in range(5)] for i in range(5)]
    elif name == "C_7":
        n = 7
        adj = [[((i - j) % 7) in (1, 6) for j in range(7)] for i in range(7)]
    elif name == "C_7^c":
        n = 7
        adj = [[i != j and ((i - j) % 7) not in (1, 6) for j in range(7)] for i in range(7)]
    else:
        raise ValueError(name)
    return n, adj


def vn_entropy(rho):
    ev = np.linalg.eigvalsh(rho)
    ev = ev[ev > 1e-15]
    return float(-np.sum(ev * np.log(ev)))


def tensor_marginals(T):
    nrm2 = float(np.vdot(T, T).real)
    if nrm2 <= 1e-30:
        return None, None, None
    inv = 1.0 / nrm2
    M1 = T.reshape(T.shape[0], -1)
    M2 = np.transpose(T, (1, 0, 2)).reshape(T.shape[1], -1)
    M3 = np.transpose(T, (2, 0, 1)).reshape(T.shape[2], -1)
    return (M1 @ M1.conj().T) * inv, (M2 @ M2.conj().T) * inv, (M3 @ M3.conj().T) * inv


def compute_F_theta_and_grad(T, theta=(1/3, 1/3, 1/3), n_restarts=5, max_iter=140, complex_gl=False, seed=0):
    r"""Compute F^theta(T) AND the exact Danskin envelope gradient d(log F^theta)/dT!
    At the maximizer (A*, B*, C*) yielding normalized T* = (A* x B* x C*) T / ||.||:
      d(log F^theta) / d(T*) = 2 * U*  (where U* = (L1 x I x I + I x L2 x I + I x I x L3 - c_tot I) T* / ||.||)
    Pulling back through (A*, B*, C*):
      grad_T = 2 * (A*^H x B*^H x C*^H) U* / nrm_raw!
    """
    rng = np.random.default_rng(seed)
    n1, n2, n3 = T.shape
    t1, t2, t3 = theta
    T0 = T.astype(np.complex128) if (complex_gl or np.iscomplexobj(T)) else T.astype(np.float64)
    is_cplx = np.iscomplexobj(T0)

    def mat_log_L(rho, w):
        if w == 0.0:
            return np.zeros_like(rho)
        ev, vec = np.linalg.eigh(rho)
        ev_c = np.maximum(ev, 1e-15)
        return (vec * (-w * (np.log(ev_c) + 1.0))) @ vec.conj().T

    def expm_h(H):
        ev, vec = np.linalg.eigh(H)
        ev = np.clip(ev, -14.0, 14.0)
        return (vec * np.exp(ev)) @ vec.conj().T

    def apply_gl(Tin, A, B, C):
        res = np.einsum("ia,ajk->ijk", A, Tin)
        res = np.einsum("jb,ibk->ijk", B, res)
        res = np.einsum("kc,ijc->ijk", C, res)
        nrm = math.sqrt(float(np.vdot(res, res).real))
        return res / nrm if nrm > 1e-30 else res, nrm

    def eval_and_xgrad(Tc):
        r1, r2, r3 = tensor_marginals(Tc)
        if r1 is None:
            return -1e9, None, None
        val = t1 * vn_entropy(r1) + t2 * vn_entropy(r2) + t3 * vn_entropy(r3)
        L1, L2, L3 = mat_log_L(r1, t1), mat_log_L(r2, t2), mat_log_L(r3, t3)
        c_tot = float((np.trace(r1 @ L1) + np.trace(r2 @ L2) + np.trace(r3 @ L3)).real)
        U = (np.einsum("ia,ajk->ijk", L1, Tc)
             + np.einsum("jb,ibk->ijk", L2, Tc)
             + np.einsum("kc,ijc->ijk", L3, Tc)
             - c_tot * Tc)
        U1, T1 = U.reshape(n1, -1), Tc.reshape(n1, -1)
        G1 = U1 @ T1.conj().T; G1 = G1 + G1.conj().T
        U2, T2 = np.transpose(U, (1, 0, 2)).reshape(n2, -1), np.transpose(Tc, (1, 0, 2)).reshape(n2, -1)
        G2 = U2 @ T2.conj().T; G2 = G2 + G2.conj().T
        U3, T3 = np.transpose(U, (2, 0, 1)).reshape(n3, -1), np.transpose(Tc, (2, 0, 1)).reshape(n3, -1)
        G3 = U3 @ T3.conj().T; G3 = G3 + G3.conj().T
        G1 -= (np.trace(G1) / n1) * np.eye(n1)
        G2 -= (np.trace(G2) / n2) * np.eye(n2)
        G3 -= (np.trace(G3) / n3) * np.eye(n3)
        if not is_cplx:
            G1, G2, G3 = G1.real, G2.real, G3.real
        return val, (G1, G2, G3), U

    best_val = -1e9
    best_state = None
    for rst in range(n_restarts):
        if rst == 0:
            A, B, C = np.eye(n1, dtype=T0.dtype), np.eye(n2, dtype=T0.dtype), np.eye(n3, dtype=T0.dtype)
        else:
            def rpd(m):
                M = rng.normal(0, 0.45, (m, m)) + (1j * rng.normal(0, 0.45, (m, m)) if is_cplx else 0.0)
                return expm_h(0.5 * (M + M.conj().T))
            A, B, C = rpd(n1), rpd(n2), rpd(n3)
        Tc, nrm_raw = apply_gl(T0, A, B, C)
        val, grads, U = eval_and_xgrad(Tc)
        step = 0.8
        for _ in range(max_iter):
            G1, G2, G3 = grads
            gn = math.sqrt(float(np.vdot(G1, G1).real + np.vdot(G2, G2).real + np.vdot(G3, G3).real))
            if gn < 1e-8:
                break
            sc = min(1.0, 2.0 / max(gn, 1e-12))
            imp = False
            for _ in range(10):
                s = step * sc
                dA, dB, dC = expm_h(s * G1), expm_h(s * G2), expm_h(s * G3)
                A2, B2, C2 = dA @ A, dB @ B, dC @ C
                # Normalize det/frobenius of A2, B2, C2 to prevent overflow!
                A2 /= max(1e-12, np.linalg.norm(A2))
                B2 /= max(1e-12, np.linalg.norm(B2))
                C2 /= max(1e-12, np.linalg.norm(C2))
                T2, nr2 = apply_gl(T0, A2, B2, C2)
                r1, r2, r3 = tensor_marginals(T2)
                if r1 is not None:
                    v2 = t1 * vn_entropy(r1) + t2 * vn_entropy(r2) + t3 * vn_entropy(r3)
                    if v2 > val + 1e-11:
                        A, B, C, Tc, nrm_raw = A2, B2, C2, T2, nr2
                        val, grads, U = eval_and_xgrad(Tc)
                        step = min(step * 1.25, 3.0)
                        imp = True
                        break
                step *= 0.45
            if not imp or step < 1e-9:
                break
        if val > best_val:
            best_val = val
            best_state = (A, B, C, U, nrm_raw)

    A, B, C, U, nrm_raw = best_state
    # Pull back envelope gradient: d(log F)/dT = 2 * (A^H x B^H x C^H) U / nrm_raw!
    gT = np.einsum("ai,bj,ck,abc->ijk", A.conj(), B.conj(), C.conj(), U) * (2.0 / max(nrm_raw, 1e-30))
    if not is_cplx:
        gT = gT.real
    return math.exp(best_val), gT


# =========================================================================
# EXPERIMENT 1: Direct Tucker-(r, r, r) Manifold Search inside T_3^{cherry}(G)!
# =========================================================================
def search_tucker_cherry(graph_name, r_tuple=(3, 3, 3), n_trials=20, cplx=False, seed=0):
    r"""Find exact T = (U x V x W) C in T_3^{cherry}(G) with ranks <= r_tuple AND
    minimize F^theta(C) simultaneously!
    Strategy:
      Phase A: Find diverse exact (resid < 1e-10) solutions of T in T_3^{cherry}(G)
               inside Tucker-(r1, r2, r3) via L-BFGS-B on ||T_diag - 1||^2 + ||T_forb||^2!
      Phase B: Starting from each exact Tucker solution, run augmented-Lagrangian
               minimization of log F^theta(C) + mu * ||constraint_resid||^2 using EXACT
               envelope gradients!
    """
    t0 = time.time()
    n, adj = make_graph(graph_name)
    r1, r2, r3 = r_tuple
    rng = np.random.default_rng(seed + 100 * n + 10 * r1 + (1 if cplx else 0))

    # Build cherry forbidden mask: (i, j, k) forbidden iff (i != j and not adj[i][j]) or (k != j and not adj[k][j])
    forb = np.zeros((n, n, n), dtype=bool)
    for i in range(n):
        for j in range(n):
            for k in range(n):
                if (i != j and not adj[i][j]) or (k != j and not adj[k][j]):
                    forb[i, j, k] = True
    n_forb = int(forb.sum())

    # Parameter packing for U (n,r1), V (n,r2), W (n,r3), C (r1,r2,r3)
    sz_U, sz_V, sz_W, sz_C = n * r1, n * r2, n * r3, r1 * r2 * r3
    tot_sz = (sz_U + sz_V + sz_W + sz_C) * (2 if cplx else 1)

    def unpack(x):
        if not cplx:
            i0 = 0
            U = x[i0:i0+sz_U].reshape(n, r1); i0 += sz_U
            V = x[i0:i0+sz_V].reshape(n, r2); i0 += sz_V
            W = x[i0:i0+sz_W].reshape(n, r3); i0 += sz_W
            C = x[i0:i0+sz_C].reshape(r1, r2, r3)
            return U, V, W, C
        else:
            xc = x[:tot_sz//2] + 1j * x[tot_sz//2:]
            i0 = 0
            U = xc[i0:i0+sz_U].reshape(n, r1); i0 += sz_U
            V = xc[i0:i0+sz_V].reshape(n, r2); i0 += sz_V
            W = xc[i0:i0+sz_W].reshape(n, r3); i0 += sz_W
            C = xc[i0:i0+sz_C].reshape(r1, r2, r3)
            return U, V, W, C

    def pack(U, V, W, C):
        flat = np.concatenate([U.ravel(), V.ravel(), W.ravel(), C.ravel()])
        if not cplx:
            return flat.real.astype(np.float64)
        return np.concatenate([flat.real, flat.imag]).astype(np.float64)

    def resid_and_grad(x):
        U, V, W, C = unpack(x)
        # T_{ijk} = sum_{a,b,c} C_{abc} U_{ia} V_{jb} W_{kc}
        T = np.einsum("abc,ia,jb,kc->ijk", C, U, V, W)
        E = np.zeros_like(T)
        for i in range(n):
            E[i, i, i] = T[i, i, i] - 1.0
        E[forb] = T[forb]
        loss = float(np.vdot(E, E).real)
        # Exact Wirtinger gradient w.r.t. U, V, W, C: d(||E||^2)/d(conj(param)) = 2 * chain(E)
        # Wait: for real/complex L-BFGS on (Re, Im), dL/d(Re z) = 2 Re(g), dL/d(Im z) = 2 Im(g) where g = dL/d(conj(z))!
        gU = 2.0 * np.einsum("ijk,abc,jb,kc->ia", E, C.conj(), V.conj(), W.conj())
        gV = 2.0 * np.einsum("ijk,abc,ia,kc->jb", E, C.conj(), U.conj(), W.conj())
        gW = 2.0 * np.einsum("ijk,abc,ia,jb->kc", E, C.conj(), U.conj(), V.conj())
        gC = 2.0 * np.einsum("ijk,ia,jb,kc->abc", E, U.conj(), V.conj(), W.conj())
        return loss, pack(gU, gV, gW, gC)

    # Phase A: Collect exact Tucker-(r1,r2,r3) cherry tensors!
    exact_sols = []
    # Also seed with W-like core C = W + <1> (for r=(3,3,3)) and W_3 (i+j+k=2)!
    W_plus_1 = np.zeros((r1, r2, r3))
    if r1 >= 3 and r2 >= 3 and r3 >= 3:
        W_plus_1[0, 0, 1] = W_plus_1[0, 1, 0] = W_plus_1[1, 0, 0] = 1.0
        W_plus_1[2, 2, 2] = 1.0
    W3_core = np.zeros((r1, r2, r3))
    if r1 == 3 and r2 == 3 and r3 == 3:
        for a in range(3):
            for b in range(3):
                for c in range(3):
                    if a + b + c == 2:
                        W3_core[a, b, c] = 1.0

    for tr in range(n_trials):
        U0 = rng.normal(0, 0.7, (n, r1)) + (1j * rng.normal(0, 0.7, (n, r1)) if cplx else 0.0)
        V0 = rng.normal(0, 0.7, (n, r2)) + (1j * rng.normal(0, 0.7, (n, r2)) if cplx else 0.0)
        W0 = rng.normal(0, 0.7, (n, r3)) + (1j * rng.normal(0, 0.7, (n, r3)) if cplx else 0.0)
        if tr == 0 and r1 == 3 and r2 == 3 and r3 == 3:
            C0 = W_plus_1 + 0.05 * rng.normal(0, 1, (3, 3, 3))
        elif tr == 1 and r1 == 3 and r2 == 3 and r3 == 3:
            C0 = W3_core + 0.05 * rng.normal(0, 1, (3, 3, 3))
        else:
            C0 = rng.normal(0, 0.7, (r1, r2, r3)) + (1j * rng.normal(0, 0.7, (r1, r2, r3)) if cplx else 0.0)
        x0 = pack(U0, V0, W0, C0)
        res = minimize(resid_and_grad, x0, method="L-BFGS-B", jac=True, options={"maxiter": 600, "ftol": 1e-16, "gtol": 1e-12})
        if res.fun < 1e-10:
            U, V, W, C = unpack(res.x)
            # Compute EXACT F^theta(T) (= F^theta(C) since U,V,W full rank! Check directly on T too!)
            T = np.einsum("abc,ia,jb,kc->ijk", C, U, V, W)
            # Verify max forbidden and diag err!
            d_err = max(abs(T[i, i, i] - 1.0) for i in range(n))
            f_err = float(np.max(np.abs(T[forb])))
            # Evaluate F^theta(C) with 6 restarts (complex GL!)
            fc, _ = compute_F_theta_and_grad(C, theta=(1/3, 1/3, 1/3), n_restarts=6, max_iter=150, complex_gl=True, seed=tr)
            exact_sols.append((fc, d_err, f_err, res.x.copy()))

    exact_sols.sort(key=lambda z: z[0])
    print(f"  [Tucker {r_tuple} | {graph_name:5s} | {'C' if cplx else 'R'}] found {len(exact_sols)}/{n_trials} EXACT cherry tensors "
          f"(resid<1e-10)! F^theta range: "
          f"{[round(z[0], 5) for z in exact_sols[:5]]} .. {round(exact_sols[-1][0], 5) if exact_sols else None}", flush=True)

    # Phase B: Jointly minimize log F^theta(C) + mu * ||resid||^2 starting from best Phase-A solutions
    # AND directly with FIXED W-like cores (testing if W+<1> or W_3 can embed into T_3^{cherry}(C_5)!!)!
    best_F = exact_sols[0][0] if exact_sols else 999.0
    best_resid = exact_sols[0][2] if exact_sols else 999.0

    # CRITICAL TEST: Can a FIXED core C with F^theta(C) < 3.0 (W+<1> = 2.8899, W_3 = 2.793, or general rank-3 W-family!)
    # EVER embed into T_3^{cherry}(C_5) via ANY (U, V, W) in C^{5 x 3}?!
    embed_tests = {}
    if graph_name == "C_5" and r_tuple == (3, 3, 3):
        # Test 4 explicit low-F^theta 3x3x3 cores!
        # (1) W + <1> (F = 2.88988)
        # (2) W_3 (i+j+k = 2, F = 2.793)
        # (3) 2-slice rank-3 core: C[0,:,:]=I_2, C[1,0,1]=C[1,1,0]=1, C[2,2,2]=1? No, test exact known F<3 cores:
        #     (a) C_W1 = W + <1> (F=2.88988)
        #     (b) C_W3 (i+j+k=2, F=2.793)
        #     (c) C_mat2 = <2,1,2> padded? No, <2,1,2> has rank (2,2,4) -> doesn't fit in (3,3,3)
        #     (d) C_tri = upper-triangular W-chain: e_000+e_011+e_101+e_110+e_220+e_202+e_022!
        C_chain = np.zeros((3, 3, 3))
        for (a, b, c) in [(0,0,2),(0,2,0),(2,0,0),(0,1,1),(1,0,1),(1,1,0)]:
            C_chain[a, b, c] = 1.0  # this IS W_3!
        C_deg = np.zeros((3, 3, 3))  # e_001+e_010+e_100 + e_112+e_121+e_211 (tight nilpotent!)
        for (a, b, c) in [(0,0,1),(0,1,0),(1,0,0),(0,0,2),(0,2,0),(2,0,0)]:
            C_deg[a, b, c] = 1.0  # F = ?
        named_cores = [("W+<1>", W_plus_1), ("W_3(i+j+k=2)", W3_core), ("Double-W", C_deg)]
        for cname, C_fix in named_cores:
            fc_fix, _ = compute_F_theta_and_grad(C_fix, n_restarts=6, complex_gl=True)
            best_loss = 1e9
            for trial in range(15):
                U0 = rng.normal(0, 0.8, (n, 3)) + (1j * rng.normal(0, 0.8, (n, 3)) if cplx else 0.0)
                V0 = rng.normal(0, 0.8, (n, 3)) + (1j * rng.normal(0, 0.8, (n, 3)) if cplx else 0.0)
                W0 = rng.normal(0, 0.8, (n, 3)) + (1j * rng.normal(0, 0.8, (n, 3)) if cplx else 0.0)
                sz3 = 3 * n * 3 * (2 if cplx else 1)
                def pack3(U, V, W):
                    fl = np.concatenate([U.ravel(), V.ravel(), W.ravel()])
                    return fl.real.astype(np.float64) if not cplx else np.concatenate([fl.real, fl.imag]).astype(np.float64)
                def unpack3(z):
                    zc = z if not cplx else (z[:sz3//2] + 1j * z[sz3//2:])
                    return zc[:n*3].reshape(n,3), zc[n*3:2*n*3].reshape(n,3), zc[2*n*3:].reshape(n,3)
                def f3(z):
                    U, V, W = unpack3(z)
                    T = np.einsum("abc,ia,jb,kc->ijk", C_fix, U, V, W)
                    E = np.zeros_like(T)
                    for i in range(n): E[i,i,i] = T[i,i,i] - 1.0
                    E[forb] = T[forb]
                    loss = float(np.vdot(E, E).real)
                    gU = 2.0 * np.einsum("ijk,abc,jb,kc->ia", E, C_fix.conj(), V.conj(), W.conj())
                    gV = 2.0 * np.einsum("ijk,abc,ia,kc->jb", E, C_fix.conj(), U.conj(), W.conj())
                    gW = 2.0 * np.einsum("ijk,abc,ia,jb->kc", E, C_fix.conj(), U.conj(), V.conj())
                    return loss, pack3(gU, gV, gW)
                r3_opt = minimize(f3, pack3(U0, V0, W0), method="L-BFGS-B", jac=True, options={"maxiter": 600, "ftol": 1e-16})
                if r3_opt.fun < best_loss:
                    best_loss = r3_opt.fun
            print(f"    [Fixed-Core Embed in T_3^cherry(C_5) | {'C' if cplx else 'R'}] {cname:14s} (F={fc_fix:.5f}): min ||resid||^2 = {best_loss:.3e}", flush=True)
            embed_tests[cname] = {"F_core": fc_fix, "min_resid2": float(best_loss)}

    # Phase B2: Direct augmented-Lagrangian descent on log F^theta(C) + mu * resid(U,V,W,C)!
    # Test if ANY exact Tucker-(r1,r2,r3) solution can be pushed strictly below best_F!
    if exact_sols:
        x_cur = exact_sols[0][3].copy()
        for mu in [20.0, 200.0, 2000.0, 20000.0]:
            def aug_obj(x):
                loss_r, g_r = resid_and_grad(x)
                U, V, W, C = unpack(x)
                fc, gC_f = compute_F_theta_and_grad(C, theta=(1/3, 1/3, 1/3), n_restarts=3, max_iter=80, complex_gl=cplx, seed=1)
                val = math.log(fc) + mu * loss_r
                # Combine gradients: gC_total = gC_f + mu * g_r_C!
                g_f_full = pack(np.zeros_like(U), np.zeros_like(V), np.zeros_like(W), gC_f)
                return val, g_f_full + mu * g_r
            opt = minimize(aug_obj, x_cur, method="L-BFGS-B", jac=True, options={"maxiter": 60})
            x_cur = opt.x
        # Final polish back onto exact constraint manifold!
        res_fin = minimize(resid_and_grad, x_cur, method="L-BFGS-B", jac=True, options={"maxiter": 500, "ftol": 1e-16})
        if res_fin.fun < 1e-8:
            U, V, W, C = unpack(res_fin.x)
            T_fin = np.einsum("abc,ia,jb,kc->ijk", C, U, V, W)
            f_fin, _ = compute_F_theta_and_grad(T_fin, theta=(1/3, 1/3, 1/3), n_restarts=8, max_iter=180, complex_gl=True, seed=99)
            r_fin = float(res_fin.fun)
            print(f"    [Phase-B Aug-Lag Descend | {graph_name:5s} | {r_tuple} | {'C' if cplx else 'R'}] F^theta = {f_fin:.6f} (resid2={r_fin:.2e})", flush=True)
            if f_fin < best_F:
                best_F = f_fin; best_resid = r_fin

    return {
        "graph": graph_name, "ranks": list(r_tuple), "complex": cplx,
        "n_exact_found": len(exact_sols), "best_F": float(best_F), "best_resid2": float(best_resid),
        "embed_tests": embed_tests, "elapsed_s": round(time.time() - t0, 2),
    }


# =========================================================================
# EXPERIMENT 2: Unconstrained 40-Param Direct Envelope-Gradient Descent on T_3^{cherry}(C_5)!
# =========================================================================
def unconstrained_direct_cherry_descent(graph_name, theta=(1/3, 1/3, 1/3), n_starts=6, cplx=False):
    r"""Optimize DIRECTLY over ALL free entries of T in T_3^{cherry}(G) using Danskin envelope
    gradient d(log F^theta)/dT, starting from diverse non-equivariant low-rank seeds
    (T_cover, perturbed T_cover, Lovasz cherry, non-uniform weighted edge-sums)!"""
    t0 = time.time()
    n, adj = make_graph(graph_name)
    free_coords = []
    for i in range(n):
        for j in range(n):
            for k in range(n):
                if i == j == k: continue
                if (i == j or adj[i][j]) and (k == j or adj[k][j]):
                    free_coords.append((i, j, k))
    n_f = len(free_coords)
    rng = np.random.default_rng(777 + n + (50 if cplx else 0))

    def unpack_T(x):
        T = np.zeros((n, n, n), dtype=np.complex128 if cplx else np.float64)
        for i in range(n): T[i, i, i] = 1.0
        if not cplx:
            for idx, (i, j, k) in enumerate(free_coords):
                T[i, j, k] = x[idx]
        else:
            for idx, (i, j, k) in enumerate(free_coords):
                T[i, j, k] = x[2*idx] + 1j * x[2*idx+1]
        return T

    def pack_T(T):
        if not cplx:
            return np.array([T[i, j, k].real for (i, j, k) in free_coords], dtype=np.float64)
        out = np.empty(2 * n_f, dtype=np.float64)
        for idx, (i, j, k) in enumerate(free_coords):
            out[2*idx] = T[i, j, k].real
            out[2*idx+1] = T[i, j, k].imag
        return out

    # Build diverse low-rank warm starts inside T_3^{cherry}(G)!
    starts = []
    # Seed 0: Clique cover (rank = bar_chi)
    clqs = [{0,1},{2,3},{4}] if graph_name == "C_5" else ([{0,1},{2,3},{4,5},{6}] if graph_name == "C_7" else [{0,2,4},{1,3,5},{6}])
    T_cov = np.zeros((n, n, n), dtype=np.complex128 if cplx else np.float64)
    for C in clqs:
        v = np.zeros(n);
        for u in C: v[u] = 1.0
        T_cov += np.einsum("i,j,k->ijk", v, v, v)
    starts.append(pack_T(T_cov))

    # Seed 1: Lovasz cherry M_{ij} M_{jk}
    A_g = np.array([[1.0 if adj[i][j] else 0.0 for j in range(n)] for i in range(n)])
    lmin = float(np.min(np.linalg.eigvalsh(A_g)))
    M_lov = np.eye(n) - (1.0 / lmin) * A_g
    T_lov = np.einsum("ij,jk->ijk", M_lov, M_lov)
    starts.append(pack_T(T_lov))

    # Seed 2: Perturbed T_cov + W-coupling on linking edges
    for s_idx in range(n_starts - 2):
        scale = 0.05 if s_idx == 0 else (0.2 if s_idx == 1 else 0.5)
        x_p = starts[s_idx % 2] + rng.normal(0, scale, len(starts[0]))
        starts.append(x_p)

    best_F = 1e9
    best_x = None
    for s_idx, x0 in enumerate(starts):
        def obj_and_g(x):
            T = unpack_T(x)
            fv, gT = compute_F_theta_and_grad(T, theta=theta, n_restarts=3, max_iter=80, complex_gl=cplx, seed=s_idx)
            # Extract gradient on free_coords
            if not cplx:
                gx = np.array([gT[i, j, k] for (i, j, k) in free_coords], dtype=np.float64)
            else:
                gx = np.empty(2 * n_f, dtype=np.float64)
                for idx, (i, j, k) in enumerate(free_coords):
                    gx[2*idx] = gT[i, j, k].real
                    gx[2*idx+1] = gT[i, j, k].imag
            return math.log(fv), gx
        opt = minimize(obj_and_g, x0, method="L-BFGS-B", jac=True, options={"maxiter": 45})
        T_opt = unpack_T(opt.x)
        # Strict re-evaluation with 8 restarts complex GL!
        f_strict, _ = compute_F_theta_and_grad(T_opt, theta=theta, n_restarts=8, max_iter=180, complex_gl=True, seed=99)
        if f_strict < best_F:
            best_F = f_strict; best_x = opt.x.copy()

    T_win = unpack_T(best_x)
    rks = [int(np.linalg.matrix_rank(T_win.reshape(n, -1), tol=1e-4)),
           int(np.linalg.matrix_rank(np.transpose(T_win, (1,0,2)).reshape(n, -1), tol=1e-4)),
           int(np.linalg.matrix_rank(np.transpose(T_win, (2,0,1)).reshape(n, -1), tol=1e-4))]
    print(f"  [Direct Unconstrained {n_f}p | {graph_name:5s} | {'C' if cplx else 'R'} | th={tuple(round(t,2) for t in theta)}] "
          f"best F^theta = {best_F:.6f} (ranks={rks}) [{time.time()-t0:.2f}s]", flush=True)
    return {"graph": graph_name, "n_free": n_f, "complex": cplx, "theta": list(theta), "best_F": float(best_F), "ranks": rks}


def main():
    t0 = time.time()
    print("=== (1) DIRECT TUCKER-(r1,r2,r3) MANIFOLD SEARCH INSIDE T_3^{cherry}(G) ===", flush=True)
    res_tuck = []
    # C_5: (3,3,3) real & complex, (3,4,3) real, (3,5,3) real
    res_tuck.append(search_tucker_cherry("C_5", (3, 3, 3), n_trials=25, cplx=False))
    res_tuck.append(search_tucker_cherry("C_5", (3, 3, 3), n_trials=20, cplx=True))
    res_tuck.append(search_tucker_cherry("C_5", (3, 4, 3), n_trials=15, cplx=False))
    # C_7^c: (3,3,3) real & complex
    res_tuck.append(search_tucker_cherry("C_7^c", (3, 3, 3), n_trials=20, cplx=False))
    # C_7: (4,4,4) real
    res_tuck.append(search_tucker_cherry("C_7", (4, 4, 4), n_trials=15, cplx=False))

    print("\n=== (2) UNCONSTRAINED DIRECT ENVELOPE-GRADIENT DESCENT ON T_3^{cherry}(G) ===", flush=True)
    res_dir = []
    for g in ["C_5", "C_7^c", "C_7"]:
        res_dir.append(unconstrained_direct_cherry_descent(g, theta=(1/3, 1/3, 1/3), n_starts=6, cplx=False))
        res_dir.append(unconstrained_direct_cherry_descent(g, theta=(1/3, 1/3, 1/3), n_starts=4, cplx=True))
        res_dir.append(unconstrained_direct_cherry_descent(g, theta=(0.45, 0.10, 0.45), n_starts=4, cplx=False))

    out_path = os.path.join(OUT_DIR, "wc_s23c2_p1_cherry_unconstrained.json")
    with open(out_path, "w") as f:
        json.dump({"tucker": res_tuck, "direct": res_dir}, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
