#!/usr/bin/env python3
"""
Stage 18 Round 4B Probe 15 (Mind 4 @integral-geometer):
DOUGLAS-RACHFORD NONCONVEX RANK-k GRAM FEASIBILITY ON (A_eps, B_k)!!
  A_eps = {G symmetric : diag(G) = 1, G[comp_mask] <= -eps}
  B_k   = {G PSD : rank(G) <= k}
Projection P_{A_eps} NEVER pushes entries toward -1 (only clamps > -eps to -eps!) ->
100% IMMUNE to the Cross-Polytope Trap!!
Step 1 (<0.5s): Validate on C_7^2 (k=10, 9) and C_5^2 (k=6, 5)!
Step 2 (<40s): Attack C_7^3 (343v, theta^3 = 36.5173) across k = 48, 44, 40, 38, 36, 35, 34, 33, 32!!
"""
import json
import time
import numpy as np
from scipy.linalg import eigh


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


def build_c5_2_comp_mask():
    n = 25
    coords = np.array([(i // 5, i % 5) for i in range(n)])
    diff = np.abs(coords[:, None, :] - coords[None, :, :])
    dist = np.minimum(diff, 5 - diff)
    return ~np.all(dist <= 1, axis=2)


def proj_A(G, comp_mask, eps):
    X = G.copy()
    np.fill_diagonal(X, 1.0)
    X[comp_mask] = np.minimum(X[comp_mask], -eps)
    # Also enforce valid correlation bounds [-1, 1] on non-complement edges!
    X[~comp_mask] = np.clip(X[~comp_mask], -1.0, 1.0)
    np.fill_diagonal(X, 1.0)
    return X


def proj_Bk(G, k):
    """Exact Euclidean projection onto {G PSD, rank(G) <= k} via partial top-k eigendecomposition!"""
    n = G.shape[0]
    G_sym = 0.5 * (G + G.T)
    ev, evec = eigh(G_sym, subset_by_index=[n - k, n - 1])
    ev_pos = np.maximum(ev, 0.0)
    V = evec * np.sqrt(ev_pos)[None, :]
    return V @ V.T, V


def douglas_rachford_svc(comp_mask, k, eps=0.01, max_iter=600, seed=42, G_init=None,
                         relax=1.0, verbose=False):
    """
    Douglas-Rachford / RRR splitting for A_eps cap B_k:
      Y = P_A(X)
      Z = P_Bk(2Y - X)
      X <- X + relax * (Z - Y)
    Every 10 iters, normalize rows of factor V from Z and check EXACT max_dot on comp_mask!
    """
    n = comp_mask.shape[0]
    rng = np.random.default_rng(seed)
    if G_init is None:
        V0 = rng.standard_normal((n, k))
        V0 /= np.linalg.norm(V0, axis=1, keepdims=True)
        X = V0 @ V0.T
    else:
        X = G_init.copy()

    best_md = 1e9
    best_V = None
    best_it = -1
    t0 = time.time()

    for it in range(1, max_iter + 1):
        Y = proj_A(X, comp_mask, eps)
        Z, V = proj_Bk(2.0 * Y - X, k)
        X = X + relax * (Z - Y)

        if it % 10 == 0 or it == max_iter:
            norms = np.linalg.norm(V, axis=1, keepdims=True)
            if np.min(norms) > 1e-8:
                U = V / norms
                G_u = U @ U.T
                md = float(np.max(G_u[comp_mask]))
                if md < best_md:
                    best_md = md
                    best_V = U.copy()
                    best_it = it
                if md < -0.5 * eps:
                    if verbose:
                        print(f"    [DR SOLVED] k={k} eps={eps} at it={it} ({time.time()-t0:.2f}s): md={md:+.7f}")
                    return md, best_V, it, time.time() - t0
    return best_md, best_V, best_it, time.time() - t0


def main():
    # Step 1: Validate DR on C_5^2 (k=6 exact, k=5 impossible!) and C_7^2 (k=10 exact, k=9?)!
    print("=== [15A] Validation of Douglas-Rachford Rank-k Feasibility on C_5^2 & C_7^2 ===")
    mask52 = build_c5_2_comp_mask()
    for k, eps in [(6, 0.08), (5, 0.01)]:
        md, V, it, dt = douglas_rachford_svc(mask52, k, eps=eps, max_iter=500, seed=10)
        mind = float(np.min((V @ V.T)[mask52])) if V is not None else 0.0
        print(f"  C_5^2 k={k} (eps={eps}): best_md={md:+.7f}, min_dot={mind:+.3f} (at it={it}, {dt:.2f}s) {'[PASS!]' if md < 0 else '[NO]'}")

    _, mask72 = build_c7_pow_comp_mask(2)
    for k, eps in [(10, 0.015), (10, 0.008), (9, 0.005)]:
        md, V, it, dt = douglas_rachford_svc(mask72, k, eps=eps, max_iter=800, seed=20)
        mind = float(np.min((V @ V.T)[mask72])) if V is not None else 0.0
        print(f"  C_7^2 k={k} (eps={eps}): best_md={md:+.7f}, min_dot={mind:+.3f} (at it={it}, {dt:.2f}s) {'[PASS!]' if md < 0 else '[NO]'}")

    # Step 2: UNLEASH DOUGLAS-RACHFORD ON C_7^3 (343v, theta^3 = 36.5173)!!
    _, mask73 = build_c7_pow_comp_mask(3)
    u1 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
    theta7 = 7.0 / (1.0 + 2.0 * u1)
    # Build Lovasz Gram matrix as warm-start too!
    U1 = np.eye(7)
    for i in range(7):
        U1[i, (i + 1) % 7] = u1; U1[i, (i - 1) % 7] = u1
    U3 = np.kron(np.kron(U1, U1), U1)
    G_lov3 = (U3 - (1.0 / (theta7 ** 3)) * np.ones((343, 343))) / (1.0 - 1.0 / (theta7 ** 3))

    def save_witness(k, V, md):
        V_int = np.round(V * 10000).astype(int)
        max_int = int(np.max((V_int @ V_int.T)[mask73]))
        path = f"/home/callard/shannon/research/02_discovery_stages/stage18/probes/witness_svc_c7_3_r{k}.json"
        with open(path, "w") as f:
            json.dump({
                "graph": "complement(C_7^3)",
                "n_vertices": 343,
                "dimension_k": k,
                "phi_box_ub": k + 1,
                "theta_c7_cubed": float(theta7 ** 3),
                "max_edge_dot_float": float(md),
                "int_scale": 10000,
                "max_int_edge_dot": max_int,
                "n_comp_edges": int(np.sum(mask73)) // 2,
                "vectors": V.tolist(),
            }, f)
        print(f"    *** CERTIFIED & SAVED {path}: md={md:+.8f}, int(x10000) max_int={max_int} "
              f"{'< 0 LEAN-READY!!' if max_int < 0 else '>= 0'} ***")

    print(f"\n=== [15B] Douglas-Rachford Sweep on complement(C_7^3) (343v, theta^3 = {theta7**3:.4f}, target k <= 35!) ===")
    rng = np.random.default_rng(99)
    for k, eps in [(48, 0.008), (44, 0.008), (40, 0.006), (38, 0.005), (36, 0.004), (35, 0.003), (34, 0.002), (33, 0.002)]:
        # Run DR from Lovasz Gram + tiny symmetry-breaking noise!
        G0 = G_lov3 + 0.02 * (lambda A: 0.5 * (A + A.T))(rng.standard_normal((343, 343)))
        md, V, it, dt = douglas_rachford_svc(mask73, k, eps=eps, max_iter=350, seed=100 + k, G_init=G0)
        # If failed from Lovasz, also try fresh random!
        if md >= -1e-5:
            md2, V2, it2, dt2 = douglas_rachford_svc(mask73, k, eps=eps, max_iter=350, seed=200 + k, G_init=None)
            dt += dt2
            if md2 < md:
                md, V, it = md2, V2, it2
        mind = float(np.min((V @ V.T)[mask73])) if V is not None else 0.0
        npos = int(np.sum((V @ V.T)[mask73] >= 0.0)) // 2 if V is not None else -1
        tag = "WORLD-FIRST C7^3 BEAT!!" if (md < 0 and k <= 35) else ("CERTIFIED!!" if md < 0 else "STALLED")
        print(f"  C_7^3 k={k:2d} (Phi<={k+1:2d}, {(k+1)**(1/3):.5f}, eps={eps}): "
              f"margin=[{mind:+.3f}, {md:+.7f}], pos={npos:4d} (it={it:3d}, {dt:.2f}s) [{tag}]")
        if md < -1e-5 and k <= 44:
            save_witness(k, V, md)


if __name__ == "__main__":
    main()
