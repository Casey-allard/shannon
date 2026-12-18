#!/usr/bin/env python3
"""
Stage 18 Round 4B Probe 2 (Mind 4 @integral-geometer):
Task 4B-M4a: Pinning d_svc(complement(C_7^3)) (343v, target <= 35 -> Phi_Box(C_7^3) <= 36 < 36.5173 = theta^3)!
1. Anatomy of certified 49x10 C_7^2 witness (circulant vs non-circulant, spectrum).
2. Exact sparse circulant / Fourier pursuit on complement(C_7^2) (exact MILP!) and complement(C_7^3) (reweighted L1).
3. Fast vectorized squared-hinge + log-sum-exp L-BFGS-B spherical minimax on complement(C_7^3)
   across k = 38, 36, 35, 34, 33, 32 (and 37/39..42 if needed).
"""
import json
import time
import numpy as np
from scipy.optimize import minimize, linprog, milp, LinearConstraint, Bounds


def build_c7_pow_comp_mask(d):
    """Build (7^d, 7^d) bool adjacency mask of complement(C_7^d)."""
    n = 7 ** d
    coords = np.zeros((n, d), dtype=np.int32)
    for idx in range(n):
        x = idx
        for j in range(d - 1, -1, -1):
            coords[idx, j] = x % 7
            x //= 7
    # Two vertices are adjacent or equal in C_7^d iff for all j, min(|c1-c2|, 7-|c1-c2|) <= 1
    diff = np.abs(coords[:, None, :] - coords[None, :, :])
    dist = np.minimum(diff, 7 - diff)
    in_c7d_or_eq = np.all(dist <= 1, axis=2)
    comp_mask = ~in_c7d_or_eq
    return coords, comp_mask


def inspect_c72_witness():
    print("=== [2A] Anatomy of Certified 49x10 C_7^2 Witness ===")
    with open("/home/callard/shannon/research/02_discovery_stages/stage18/probes/witness_svc_c7_2_r10.json") as f:
        data = json.load(f)
    V = np.array(data["vectors"], dtype=np.float64)
    V /= np.linalg.norm(V, axis=1, keepdims=True)
    G = V @ V.T
    coords, comp_mask = build_c7_pow_comp_mask(2)
    max_comp = np.max(G[comp_mask])
    min_c7 = np.min(G[~comp_mask & ~np.eye(49, dtype=bool)])
    evals = np.linalg.eigvalsh(G)[::-1]
    print(f"  shape={V.shape}, max_comp_dot={max_comp:.8f}, min_c7_edge_dot={min_c7:.8f}")
    print(f"  top 12 eigenvalues of G: {np.round(evals[:12], 4)}")
    # Check translation invariance: variance of G[x, x+delta] over x in Z_7^2
    max_var = 0.0
    for d0 in range(7):
        for d1 in range(7):
            vals = []
            for x0 in range(7):
                for x1 in range(7):
                    u = x0 * 7 + x1
                    v = ((x0 + d0) % 7) * 7 + ((x1 + d1) % 7)
                    vals.append(G[u, v])
            max_var = max(max_var, float(np.std(vals)))
    print(f"  max translation std(G[x, x+d]): {max_var:.6f} (0 => circulant)")


def sparse_circulant_probe(d, do_milp=False):
    """
    Find minimum-rank translation-invariant strict vector coloring of complement(C_7^d)!
    Gram matrix M(x, y) = sum_{j=1}^P w_j cos(2pi/7 xi_j . (x-y)), w_j >= 0, sum w_j = 1.
    Rank = 2 * nnz(w) (since each nonzero pair {+xi, -xi} contributes 2 real dims).
    """
    print(f"\n=== [2B] Sparse Circulant Fourier SVC Probe on complement(C_7^{d}) ===")
    t0 = time.time()
    n = 7 ** d
    coords, comp_mask = build_c7_pow_comp_mask(d)

    # Collect antipodal pairs {+xi, -xi} for xi in Z_7^d \ {0}
    freq_pairs = []
    seen = set()
    for idx in range(1, n):
        xi = tuple(int(c) for c in coords[idx])
        neg = tuple((7 - c) % 7 for c in xi)
        if xi not in seen and neg not in seen:
            freq_pairs.append(xi)
            seen.add(xi)
            seen.add(neg)
    freq_arr = np.array(freq_pairs, dtype=np.int32)  # (P, d)
    P = len(freq_pairs)

    # Collect antipodal pairs of complement edges (diffs delta not in {-1,0,1}^d)
    diff_pairs = []
    seen_d = set()
    for idx in range(1, n):
        if comp_mask[0, idx]:
            dl = tuple(int(c) for c in coords[idx])
            neg = tuple((7 - c) % 7 for c in dl)
            if dl not in seen_d and neg not in seen_d:
                diff_pairs.append(dl)
                seen_d.add(dl)
                seen_d.add(neg)
    diff_arr = np.array(diff_pairs, dtype=np.int32)  # (Q, d)
    Q = len(diff_pairs)

    # Cosine matrix C[q, p] = cos(2pi/7 * diff_q . freq_p)
    dots = (diff_arr @ freq_arr.T) % 7
    C = np.cos(2.0 * np.pi * dots / 7.0)  # (Q, P)
    print(f"  P={P} frequency pairs (max rank {2*P}), Q={Q} edge-pair constraints")

    # 1. Maximize margin eps (Lovasz baseline): min -eps s.t. C w + eps <= 0, sum w = 1, w >= 0
    c_obj = np.zeros(P + 1); c_obj[-1] = -1.0
    A_ub = np.hstack([C, np.ones((Q, 1))])
    b_ub = np.zeros(Q)
    A_eq = np.ones((1, P + 1)); A_eq[0, -1] = 0.0
    b_eq = np.array([1.0])
    bounds = [(0.0, None)] * P + [(0.0, None)]
    res_lov = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    w_lov = res_lov.x[:P]
    eps_lov = res_lov.x[-1]
    print(f"  Lovasz max margin eps={eps_lov:.8f} (1+1/eps={1+1/eps_lov:.6f} == theta^{d}), nnz={np.sum(w_lov > 1e-8)} (rank {2*np.sum(w_lov > 1e-8)})")

    if do_milp and P <= 30:
        # Exact MILP for minimum nnz(w) with C w <= -1e-4, sum w = 1, 0 <= w_j <= z_j, z_j in {0,1}
        # Vars: w (0..P-1), z (P..2P-1)
        c_m = np.concatenate([np.zeros(P), np.ones(P)])
        integrality = np.concatenate([np.zeros(P), np.ones(P)])
        lb = np.zeros(2 * P)
        ub = np.ones(2 * P)
        # Constraints:
        # 1) C w <= -1e-4
        # 2) w - z <= 0
        # 3) sum w = 1
        A1 = np.hstack([C, np.zeros((Q, P))])
        A2 = np.hstack([np.eye(P), -np.eye(P)])
        A3 = np.hstack([np.ones((1, P)), np.zeros((1, P))])
        A_all = np.vstack([A1, A2, A3])
        l_all = np.concatenate([np.full(Q, -np.inf), np.full(P, -np.inf), [1.0]])
        u_all = np.concatenate([np.full(Q, -1e-4), np.zeros(P), [1.0]])
        res_m = milp(c=c_m, integrality=integrality, bounds=Bounds(lb, ub),
                     constraints=LinearConstraint(A_all, l_all, u_all))
        if res_m.success:
            w_m = res_m.x[:P]
            z_m = np.round(res_m.x[P:]).astype(int)
            supp = [freq_pairs[j] for j in range(P) if z_m[j] == 1]
            # Maximize margin on that exact support
            subC = C[:, z_m == 1]
            k_s = len(supp)
            r2 = linprog(np.concatenate([np.zeros(k_s), [-1.0]]),
                         A_ub=np.hstack([subC, np.ones((Q, 1))]), b_ub=np.zeros(Q),
                         A_eq=np.hstack([np.ones((1, k_s)), [[0.0]]]), b_eq=[1.0],
                         bounds=[(0, None)] * (k_s + 1), method="highs")
            print(f"  [EXACT MILP] min circulant pairs = {k_s} -> EXACT min circulant rank = {2*k_s} (eps={r2.x[-1]:.6f})!")
            print(f"    support pairs: {supp}")

    # Iterative Reweighted L1 + Greedy Support Pruning (works cleanly for d=3 P=171!)
    best_supp = None
    best_w = None
    best_eps = 0.0
    rng = np.random.default_rng(42)
    for trial in range(12):
        # Random or Lovasz-seeded weights for reweighted L1
        if trial == 0:
            weights = 1.0 / (w_lov + 1e-3)
        elif trial == 1:
            weights = np.ones(P)
        else:
            weights = rng.uniform(0.5, 2.0, size=P)
        w_cur = w_lov.copy()
        for it in range(12):
            # min weights . w s.t. C w <= -1e-3, sum w >= 1? Wait: if sum w = 1, rescale eps!
            # Better: fix C w <= -1.0, min weights . w, w >= 0! (Then normalize w / sum(w) -> eps = 1/sum(w)!)
            r = linprog(weights, A_ub=C, b_ub=-np.ones(Q), bounds=[(0.0, None)] * P, method="highs")
            if not r.success:
                break
            w_cur = r.x / np.sum(r.x)
            weights = 1.0 / (w_cur + 1e-4)
        supp = np.where(w_cur > 1e-7)[0].tolist()
        # Greedy backward elimination: try dropping smallest-weight frequency pair one by one
        improved = True
        while improved and len(supp) > 1:
            improved = False
            # Sort current support by weight ascending (try dropping smallest first)
            subC = C[:, supp]
            r_cur = linprog(np.concatenate([np.zeros(len(supp)), [-1.0]]),
                            A_ub=np.hstack([subC, np.ones((Q, 1))]), b_ub=np.zeros(Q),
                            A_eq=np.hstack([np.ones((1, len(supp))), [[0.0]]]), b_eq=[1.0],
                            bounds=[(0, None)] * (len(supp) + 1), method="highs")
            if not r_cur.success or r_cur.x[-1] <= 1e-7:
                break
            w_sub = r_cur.x[:-1]
            order = np.argsort(w_sub)
            for idx_pos in order[:min(len(order), 15)]:
                cand = supp[:idx_pos] + supp[idx_pos + 1:]
                subC2 = C[:, cand]
                r2 = linprog(np.concatenate([np.zeros(len(cand)), [-1.0]]),
                             A_ub=np.hstack([subC2, np.ones((Q, 1))]), b_ub=np.zeros(Q),
                             A_eq=np.hstack([np.ones((1, len(cand))), [[0.0]]]), b_eq=[1.0],
                             bounds=[(0, None)] * (len(cand) + 1), method="highs")
                if r2.success and r2.x[-1] > 1e-6:
                    supp = cand
                    improved = True
                    break
        # Final margin on pruned supp
        subC = C[:, supp]
        rf = linprog(np.concatenate([np.zeros(len(supp)), [-1.0]]),
                     A_ub=np.hstack([subC, np.ones((Q, 1))]), b_ub=np.zeros(Q),
                     A_eq=np.hstack([np.ones((1, len(supp))), [[0.0]]]), b_eq=[1.0],
                     bounds=[(0, None)] * (len(supp) + 1), method="highs")
        if rf.success and rf.x[-1] > 1e-6:
            if best_supp is None or len(supp) < len(best_supp) or (len(supp) == len(best_supp) and rf.x[-1] > best_eps):
                best_supp = supp
                best_w = rf.x[:-1]
                best_eps = rf.x[-1]

    print(f"  [Reweighted-L1 + Greedy] best circulant pairs = {len(best_supp)} -> rank = {2*len(best_supp)}, "
          f"max_dot = {-best_eps:.6f} ({time.time()-t0:.2f}s)")
    # Build explicit (n, 2*len(best_supp)) circulant matrix as a warm-start seed!
    k_circ = 2 * len(best_supp)
    V_circ = np.zeros((n, k_circ), dtype=np.float64)
    for j, p_idx in enumerate(best_supp):
        xi = freq_arr[p_idx]
        ang = 2.0 * np.pi * ((coords @ xi) % 7) / 7.0
        amp = np.sqrt(best_w[j])
        V_circ[:, 2 * j] = amp * np.cos(ang)
        V_circ[:, 2 * j + 1] = amp * np.sin(ang)
    G_chk = V_circ @ V_circ.T
    assert np.max(np.abs(np.diag(G_chk) - 1.0)) < 1e-9
    print(f"  Verified circulant V shape={V_circ.shape}, exact max_edge_dot={np.max(G_chk[comp_mask]):.8f}")
    return V_circ, best_supp, best_eps


def optimize_svc_c73(comp_mask, k, V_init, hinge_delta=0.015, maxiter_hinge=400, maxiter_lse=300):
    """
    Fast vectorized spherical minimax on complement(C_7^3) (343 x k).
    Phase 1: Squared-hinge loss sum_{E} max(0, G_ij + delta)^2 (well-conditioned bulk push).
    Phase 2: Smooth log-sum-exp polish (beta = 40 -> 150 -> 500) to push max_dot strictly < 0.
    """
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
        # grad wrt Vh: 2 * (viol @ Vh)  (since viol is symmetric, factor 2 from both (i,j) and (j,i))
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

    x = V_init.ravel().copy()
    # Phase 1: Squared-hinge
    res1 = minimize(hinge_fg, x, args=(hinge_delta,), jac=True, method="L-BFGS-B",
                    options={"maxiter": maxiter_hinge, "ftol": 1e-14, "gtol": 1e-10})
    x = res1.x
    Vh, _ = normalize(x.reshape(n, k))
    max_d1 = float(np.max((Vh @ Vh.T)[comp_mask]))

    # If hinge already got close or negative, polish with smaller delta then LSE
    if max_d1 > -1e-4:
        res1b = minimize(hinge_fg, x, args=(0.005,), jac=True, method="L-BFGS-B",
                         options={"maxiter": maxiter_hinge, "ftol": 1e-14, "gtol": 1e-10})
        x = res1b.x
        Vh, _ = normalize(x.reshape(n, k))
        max_d1 = float(np.max((Vh @ Vh.T)[comp_mask]))

    # Phase 2: Log-sum-exp homotopy
    for beta, iters in [(40.0, maxiter_lse // 2), (160.0, maxiter_lse // 2), (500.0, maxiter_lse)]:
        res2 = minimize(lse_fg, x, args=(beta,), jac=True, method="L-BFGS-B",
                        options={"maxiter": iters, "ftol": 1e-13, "gtol": 1e-9})
        x = res2.x
        Vh, _ = normalize(x.reshape(n, k))
        md = float(np.max((Vh @ Vh.T)[comp_mask]))
        if md < -0.005:
            break

    Vh, _ = normalize(x.reshape(n, k))
    G = Vh @ Vh.T
    max_dot = float(np.max(G[comp_mask]))
    return max_dot, Vh


def run_c73_sweep():
    coords, comp_mask = build_c7_pow_comp_mask(3)
    n = 343
    print(f"\n=== [2C] Full Unrestricted 343 x k Spherical Minimax on complement(C_7^3) ===")
    print(f"  |V|={n}, |E(comp)|={int(np.sum(comp_mask))//2}, alpha=33, theta^3=36.5173, chi_f^3=42.875")

    # Build exact Lovasz Gram matrix U_7^{x3} - theta^{-3} J for PCA warm-start!
    u1 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
    theta7 = 7.0 / (1.0 + 2.0 * u1)
    U1 = np.eye(7)
    for i in range(7):
        U1[i, (i + 1) % 7] = u1
        U1[i, (i - 1) % 7] = u1
    U3 = np.kron(np.kron(U1, U1), U1)
    G_lov = U3 - (1.0 / (theta7 ** 3)) * np.ones((n, n))
    evals, evecs = np.linalg.eigh(G_lov)
    idx = np.argsort(evals)[::-1]
    evals = evals[idx]
    evecs = evecs[:, idx]
    print(f"  Lovasz Gram rank={np.sum(evals > 1e-9)}, top-40 eigval range: [{evals[0]:.3f} .. {evals[39]:.3f}]")

    V_circ, _, _ = sparse_circulant_probe(3, do_milp=False)
    # Also SVD of V_circ for warm starts
    Uc, Sc, _ = np.linalg.svd(V_circ, full_matrices=False)

    rng = np.random.default_rng(2026)
    results = {}
    # Sweep target dimensions! Start at k=35 right away, then probe up/down!
    for k in [35, 34, 33, 32, 36, 37, 38, 40]:
        t0 = time.time()
        best_md = 1e9
        best_V = None
        # Seed 1: Top-k PCA of Lovasz Gram + tiny symmetry-breaking jitter
        V_pca = evecs[:, :k] * np.sqrt(np.maximum(evals[:k], 1e-6))[None, :]
        V_pca = V_pca + 0.03 * rng.standard_normal((n, k))
        md1, V1 = optimize_svc_c73(comp_mask, k, V_pca, maxiter_hinge=350, maxiter_lse=250)
        if md1 < best_md:
            best_md, best_V = md1, V1
        # Seed 2: Random Gaussian (or SVD-truncated circulant if k <= V_circ.shape[1])
        if best_md >= -0.002:
            if k <= V_circ.shape[1]:
                V_s2 = Uc[:, :k] * Sc[:k][None, :] + 0.04 * rng.standard_normal((n, k))
            else:
                V_s2 = rng.standard_normal((n, k))
            md2, V2 = optimize_svc_c73(comp_mask, k, V_s2, maxiter_hinge=350, maxiter_lse=250)
            if md2 < best_md:
                best_md, best_V = md2, V2
        if best_md >= -0.002 and k in [34, 35, 36]:
            V_s3 = rng.standard_normal((n, k))
            md3, V3 = optimize_svc_c73(comp_mask, k, V_s3, maxiter_hinge=450, maxiter_lse=300)
            if md3 < best_md:
                best_md, best_V = md3, V3

        dt = time.time() - t0
        status = "STRICT SVC BEAT!" if (best_md < 0 and k <= 35) else ("STRICT SVC!" if best_md < 0 else "STALLED")
        print(f"  k={k:2d} (Phi_Box <= {k+1:2d}, {(k+1)**(1/3):.5f}): best max_edge_dot = {best_md:+.8f} [{status}] ({dt:.2f}s)")
        results[k] = (best_md, best_V)
        if best_md < -1e-4 and k <= 35:
            # Save certified witness immediately!
            out_path = f"/home/callard/shannon/research/02_discovery_stages/stage18/probes/witness_svc_c7_3_r{k}.json"
            # Also check integer rounding x 10000
            V_int = np.round(best_V * 10000).astype(int)
            G_int = V_int @ V_int.T
            max_int_dot = int(np.max(G_int[comp_mask]))
            with open(out_path, "w") as f:
                json.dump({
                    "graph": "complement(C_7^3)",
                    "n_vertices": n,
                    "dimension_k": k,
                    "phi_box_ub": k + 1,
                    "theta_c7_cubed": float(theta7 ** 3),
                    "max_edge_dot_float": float(best_md),
                    "int_scale": 10000,
                    "max_int_edge_dot": max_int_dot,
                    "n_comp_edges": int(np.sum(comp_mask)) // 2,
                    "vectors": best_V.tolist(),
                }, f)
            print(f"    -> SAVED {out_path} (int x10000 max_int_dot = {max_int_dot} {'< 0 CERTIFIED!' if max_int_dot < 0 else '>= 0'})")


if __name__ == "__main__":
    inspect_c72_witness()
    sparse_circulant_probe(2, do_milp=True)
    run_c73_sweep()
