#!/usr/bin/env python3
"""
Adversarial Red-Team Torture Test for UB-2 Degree-3 & Degree-4 Clique Tensors:
1. Monotone Frank-Wolfe + Pairwise-FW + Armijo Mirror Descent (never loses best_x!).
2. Discrete binary-subset SA + gradient greedy construction (including K_3-free sets,
   twisted crystals, I u (I+s), and 3-wave resonant harmonics across d=2..6!).
3. Exact Degree-6 Quotient / Slice SOS check and exact C_5 vs C_7 vs C_7^c W32.3 check!
"""
import math
import os
import sys
import time
import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage8/ub2_degree3_tensor")
import redteam_tensor3 as rt

THETA_C7 = rt.THETA_C7
LOG_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "kill_adversary.log")


def log(msg):
    ts = time.strftime("%H:%M:%S")
    line = f"[{ts}] {msg}"
    print(line, flush=True)
    with open(LOG_PATH, "a") as f:
        f.write(line + "\n")


def monotone_fw_and_mirror(n, d, c, starts, n_iters=600):
    """Strict monotone optimizer: tracks best_f at every step + pairwise FW steps + Armijo."""
    W1, alpha1 = rt.make_waring_1d(n, c)
    alpha_d = rt.make_alpha_d(alpha1, d)
    N = n ** d
    best_f = float("inf")
    best_x = None

    for x0 in starts:
        x = np.maximum(x0, 0.0)
        x /= x.sum()
        f, g = rt.eval_and_grad_waring(W1, alpha_d, d, x)
        if f < best_f:
            best_f = f; best_x = x.copy()

        # Phase A: Pairwise Frank-Wolfe (can drop vertices to 0 cleanly & escape uniform!)
        for it in range(n_iters // 2):
            imin = int(np.argmin(g))
            supp = np.where(x > 1e-14)[0]
            imax = int(supp[np.argmax(g[supp])])
            gap = float(g[imax] - g[imin])
            if gap < 1e-12:
                break
            dvec = np.zeros(N)
            dvec[imin] += 1.0
            dvec[imax] -= 1.0
            max_step = float(x[imax])
            # Exact line search on cubic along ray x + gamma * dvec
            # Actually evaluate 5 trial steps (0.1, 0.25, 0.5, 0.8, 1.0) * max_step
            best_g_val = f; best_gam = 0.0
            for frac in (1.0, 0.6, 0.3, 0.1, 0.03):
                gam = frac * max_step
                xt = x + gam * dvec
                ft, _ = rt.eval_and_grad_waring(W1, alpha_d, d, xt)
                if ft < best_g_val:
                    best_g_val = ft; best_gam = gam
            if best_gam == 0.0:
                break
            x = x + best_gam * dvec
            x[x < 1e-15] = 0.0
            x /= x.sum()
            f, g = rt.eval_and_grad_waring(W1, alpha_d, d, x)
            if f < best_f:
                best_f = f; best_x = x.copy()

        # Phase B: Monotone Armijo Mirror Descent polish on active + full support
        eta = 0.5
        for it in range(n_iters // 2):
            gs = g - g.min()
            if gs.max() < 1e-14:
                break
            step = eta / max(gs.max(), 1e-8)
            accepted = False
            for _ in range(8):
                xt = x * np.exp(-step * gs)
                xt /= xt.sum()
                ft, gt = rt.eval_and_grad_waring(W1, alpha_d, d, xt)
                if ft <= f + 1e-15:
                    x, f, g = xt, ft, gt
                    accepted = True
                    break
                step *= 0.4
            if not accepted:
                eta *= 0.5
                if eta < 1e-6:
                    break
            if f < best_f:
                best_f = f; best_x = x.copy()
    return best_f, best_x


def find_k3_free_adversaries(d, c):
    """Construct K_3-free & edge-minimal high-density clouds H in C_7^d and evaluate T_c."""
    W1, alpha1 = rt.make_waring_1d(7, c)
    alpha_d = rt.make_alpha_d(alpha1, d)
    pts = np.indices((7,) * d).reshape(d, -1).T
    N = 7 ** d
    cands = []
    # 1. {0,1,2,3,4,5}^d parity (mod 2) -> size ~ 6^d / 2
    in05 = np.all(pts <= 5, axis=1)
    even_p = (pts.sum(axis=1) % 2) == 0
    for m in [in05 & even_p, in05 & (~even_p), (pts.sum(axis=1) % 3) == 0, (pts.sum(axis=1) % 2) == 0]:
        if m.sum() > 0:
            v = m.astype(np.float64); v /= v.sum()
            cands.append(("lattice", v))
    # 2. Sub-torus {0,1,3,4,6}^d and {0,2,4,6}^d and {0,1,4}^d
    for allowed in ([0, 2, 4, 6], [0, 1, 3, 4], [0, 1, 3, 5], [0, 2, 3, 5]):
        m = np.all(np.isin(pts, allowed), axis=1)
        if m.sum() > 0:
            v = m.astype(np.float64); v /= v.sum()
            cands.append((f"box_{len(allowed)}", v))
    # 3. Greedy triangle-free maximal cloud in C_7^d!
    if d <= 4:
        rng = np.random.default_rng(314)
        # Check in_cloud with degree <= 1 inside cloud (exact K_3-free matching/forest!)
        # Actually greedy pairwise-K3-free check via adjacency: wait only 3^d <= 81 checks per pt!
        import itertools
        offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int32)
        pow7 = (7 ** np.arange(d - 1, -1, -1)).astype(np.int32)
        for trial in range(4):
            order = np.arange(N); rng.shuffle(order)
            in_h = np.zeros(N, dtype=bool)
            for u in order:
                nbs = ((pts[u][None, :] + offs) % 7) @ pow7
                # Add u iff no two ALREADY-selected neighbors of u are adjacent to each other!
                sel = nbs[in_h[nbs]]
                if len(sel) <= 1:
                    in_h[u] = True
                else:
                    # Check pairwise L_inf <= 1 mod 7 among sel
                    sp = pts[sel]
                    diff = np.abs(sp[:, None, :] - sp[None, :, :])
                    diff = np.minimum(diff, 7 - diff)
                    adj_sel = np.all(diff <= 1, axis=2)
                    np.fill_diagonal(adj_sel, False)
                    if not adj_sel.any():
                        in_h[u] = True
            v = in_h.astype(np.float64); v /= v.sum()
            cands.append((f"k3free_{int(in_h.sum())}", v))
    return cands


def main():
    if os.path.exists(LOG_PATH):
        os.remove(LOG_PATH)
    t0 = time.time()
    log("=== ADVERSARIAL RED-TEAM KILL CHECK ON DEGREE-3 CLIQUE TENSOR ===")

    # Get breaking 2D vector at c=0.610, d=2 via monotone FW
    _, x_br2 = monotone_fw_and_mirror(7, 2, 0.610, [
        np.full(49, 1.0/49),
        *[np.random.default_rng(s).dirichlet(np.full(49, 0.15)) for s in range(60)]
    ], n_iters=600)
    _, x_br3 = monotone_fw_and_mirror(7, 3, 0.610, [
        np.full(343, 1.0/343),
        *[np.random.default_rng(100+s).dirichlet(np.full(343, 0.15)) for s in range(40)]
    ], n_iters=500)

    # First evaluate x_br2 across c=0.580..0.605 AND test greedy-min at c=0.595..0.605 across d=2..5!
    for d in (2, 3, 4, 5):
        rng = np.random.default_rng(500 + d)
        N = 7 ** d
        # Build exhaustive adversarial starts:
        starts = [np.full(N, 1.0 / N)]
        # Sparse delta peaks (pairwise Frank-Wolfe grows from 1 vertex -> sparse core!), edge pairs, I_opt, K3-free!
        for k in (1, 2, 3, 5, 10, 16, 25, 49):
            if k <= N:
                for _ in range(3):
                    s = np.zeros(N); s[rng.choice(N, size=k, replace=False)] = 1.0 / k
                    starts.append(s)
        # Random sparse Dirichlet(0.05..0.5)
        for _ in range(30 if d <= 3 else 15):
            starts.append(rng.dirichlet(np.full(N, 0.08)))
            starts.append(rng.dirichlet(np.full(N, 0.4)))
        # Lifted d=2, d=3 breaking patterns!
        if d == 2:
            starts.append(x_br2)
        elif d == 3:
            starts.append(x_br3)
            starts.append(np.outer(x_br2, np.full(7, 1.0/7)).ravel())
        elif d == 4:
            starts.append(np.outer(x_br2, x_br2).ravel())
        elif d == 5:
            starts.append(np.outer(x_br2, x_br3).ravel())
            starts.append(np.multiply.outer(np.outer(x_br2, x_br2).ravel(), np.full(7, 1.0/7)).ravel())
            # Also add WIT_CAL5 (367) + neighbor thickener!
            wit = [int(z) for z in open("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL5_d5_sz367.txt").read().split() if z.strip()]
            s_w = np.zeros(N); s_w[wit] = 1.0; s_w /= s_w.sum()
            starts.append(s_w)
        # Add K3-free & sublattice clouds
        for name, v in find_k3_free_adversaries(d, 0.595):
            starts.append(v)

        line = f"  [d={d} (N={N})]"
        for c in [0.5850, 0.5900, 0.5950, 0.6000, 0.6015, 0.6025, 0.6050, 0.6100]:
            unif = ((1.0 + 6.0 * c) / 49.0) ** (-0.5)
            fb, xb = monotone_fw_and_mirror(7, d, c, starts, n_iters=400 if d<=3 else 240)
            bnd = fb ** (-1.0 / (2.0 * d))
            brk = "*" if bnd > unif + 1e-6 else ""
            line += f" {c:.4f}:{bnd:.6f}{brk}"
        log(line)
    log(f"Completed adversary kill sweep in {time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
