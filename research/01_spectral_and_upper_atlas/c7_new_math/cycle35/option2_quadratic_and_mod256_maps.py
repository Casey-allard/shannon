#!/home/callard/shannon/.venv/bin/python
"""Cycle 35 — Option 2 Track 2B:
Non-Linear Algebraic All-k Mechanisms:
1. Degree-2 Quadratic Maps phi: F_7^m -> F_7^n (graph lift {(x, phi(x))} in C_7^{box (m+n)})
   including critical-slope (m,n) = (2,1), (3,2), (4,2), (5,3) AND all-k banded Toeplitz quadratic maps!
2. Ternary Mod Z/256Z Non-Linear Piecewise Maps (exact integer arithmetic, zero float error)
   both in F_7-quantized torus coordinates and direct integer-torus Z/256Z separation!

Every reported lifted IS {(x, phi(x)) : x in U} is explicitly verified for ZERO edges in C_7^{box (m+n)}.
"""

from __future__ import annotations

import heapq
import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle35")
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
WAV25 = 3.258839180620259


def verify_c7_is_zero_edges(pts: np.ndarray) -> int:
    """Exact verification that `pts` in Z_7^d has 0 edges in C_7^{box d}. Raises if edge exists."""
    n = len(pts)
    if n <= 1:
        return 0
    # Chunked comparison to handle n <= 16807 quickly in RAM
    edges = 0
    bs = 500
    for i in range(0, n, bs):
        blk = pts[i : i + bs]
        # Compare blk against pts[i:]
        rest = pts[i:]
        diff = np.abs(blk[:, None, :] - rest[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        is_e = np.all(diff <= 1, axis=2)
        # Zero lower triangle & diagonal inside self-block [0:len(blk), 0:len(blk)]
        for r in range(len(blk)):
            is_e[r, : r + 1] = False
        c = int(np.sum(is_e))
        edges += c
    assert edges == 0, f"Found {edges} edges in lifted set!"
    return edges


def build_collision_graph_from_map(
    X: np.ndarray,
    Y: np.ndarray,
    return_edges: bool = False,
) -> tuple[list[tuple[int, int]] | int, np.ndarray]:
    """Given X in Z_7^m (N x m) and Y = phi(X) in Z_7^n (N x n), find all pairs (i < j)
    such that L_inf(X[i]-X[j]) <= 1 AND L_inf(Y[i]-Y[j]) <= 1.
    When return_edges=False, returns (n_edges: int, deg) with zero Python tuple overhead.
    """
    N, m = X.shape
    pows = (7 ** np.arange(m - 1, -1, -1)).astype(int)
    shifts = np.array([s for s in itertools.product((6, 0, 1), repeat=m) if any(v != 0 for v in s)], dtype=int)
    deg = np.zeros(N, dtype=int)
    edges_u = [] if return_edges else None
    edges_v = [] if return_edges else None
    n_edges_tot = 0
    idx_all = np.arange(N)

    for s in shifts:
        Xn = (X + s[None, :]) % 7
        nbr_idx = Xn @ pows
        ii = idx_all[idx_all < nbr_idx]
        jj = nbr_idx[ii]
        dy = np.abs(Y[ii] - Y[jj])
        dy = np.minimum(dy, 7 - dy)
        hit = np.all(dy <= 1, axis=1)
        ui = ii[hit]
        vi = jj[hit]
        c_hit = len(ui)
        if c_hit > 0:
            n_edges_tot += c_hit
            np.add.at(deg, ui, 1)
            np.add.at(deg, vi, 1)
            if return_edges:
                edges_u.append(ui)
                edges_v.append(vi)

    if not return_edges:
        return n_edges_tot, deg
    if n_edges_tot == 0:
        return [], deg
    u_arr = np.concatenate(edges_u)
    v_arr = np.concatenate(edges_v)
    return list(zip(u_arr.tolist(), v_arr.tolist())), deg


def solve_mis_of_collision_graph(N: int, edges: list[tuple[int, int]], deg: np.ndarray, exact_milp_max_N: int = 2500) -> tuple[int, np.ndarray, str]:
    """Compute exact (if N <= exact_milp_max_N) or component-exact/greedy-reduced MIS of G_coll."""
    iso = np.where(deg == 0)[0]
    if len(edges) == 0:
        return N, np.arange(N), "exact_zero_edges"

    # Build connected components of non-isolated vertices!
    adj = [[] for _ in range(N)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)

    visited = np.zeros(N, dtype=bool)
    visited[iso] = True
    chosen = list(iso.tolist())

    comps = []
    for start in range(N):
        if not visited[start]:
            stack = [start]
            visited[start] = True
            comp = []
            while stack:
                u = stack.pop()
                comp.append(u)
                for w in adj[u]:
                    if not visited[w]:
                        visited[w] = True
                        stack.append(w)
            comps.append(comp)

    def _greedy_min_deg_mis(comp_nodes: list[int]) -> list[int]:
        rem = set(comp_nodes)
        cur_deg = {v: len(adj[v]) for v in comp_nodes}
        heap = [(cur_deg[v], v) for v in comp_nodes]
        heapq.heapify(heap)
        picked = []
        while rem:
            d_u, v = heapq.heappop(heap)
            if v not in rem or d_u != cur_deg[v]:
                continue
            picked.append(v)
            to_del = {v} | (set(adj[v]) & rem)
            rem -= to_del
            for u in to_del:
                for w in adj[u]:
                    if w in rem:
                        cur_deg[w] -= 1
                        heapq.heappush(heap, (cur_deg[w], w))
        return picked

    method_tag = "exact_component_milp"
    for comp in comps:
        if len(comp) == 2:
            chosen.append(comp[0])
        elif N <= exact_milp_max_N and len(comp) <= 400:
            c_idx = {v: i for i, v in enumerate(comp)}
            c_edges = [(c_idx[u], c_idx[v]) for u in comp for v in adj[u] if u < v]
            if len(c_edges) <= 6000:
                rows = np.zeros((len(c_edges), len(comp)))
                for r, (a, b) in enumerate(c_edges):
                    rows[r, a] = 1.0
                    rows[r, b] = 1.0
                res = milp(
                    c=-np.ones(len(comp)),
                    integrality=np.ones(len(comp)),
                    bounds=Bounds(0, 1),
                    constraints=LinearConstraint(rows, -np.inf, np.ones(len(c_edges))),
                    options={"time_limit": 5.0},
                )
                if res.success:
                    sel = np.where(np.round(res.x) > 0.5)[0]
                    chosen.extend([comp[i] for i in sel])
                    continue
            method_tag = "min_deg_greedy_plus_exact_small"
            chosen.extend(_greedy_min_deg_mis(comp))
        else:
            method_tag = "min_deg_greedy_giant_comp"
            chosen.extend(_greedy_min_deg_mis(comp))

    U = np.array(sorted(chosen), dtype=int)
    return len(U), U, method_tag


def mechanism1_quadratic_maps() -> dict:
    """Evaluate quadratic maps phi: F_7^m -> F_7^n at critical slopes (2,1), (3,2), (4,2), (5,3)
    and all-k banded Toeplitz quadratic maps on Z_L!
    """
    rng = np.random.default_rng(3501)
    results = {}

    for (m, n), n_trials in [((2, 1), 150), ((3, 2), 150), ((4, 2), 120), ((5, 3), 80)]:
        d = m + n
        X = np.array(list(itertools.product(range(7), repeat=m)), dtype=int)
        N = len(X)
        # Precompute quadratic monomial features x_i * x_j for i <= j, plus linear x_i:
        quad_cols = []
        for i in range(m):
            for j in range(i, m):
                quad_cols.append((X[:, i] * X[:, j]) % 7)
        Q_feat = np.column_stack(quad_cols)  # (N, m*(m+1)//2)

        # Evaluate BOTH purely linear baseline (A=0) AND quadratic+linear maps
        best_lin = None
        best_quad = None

        # Candidate linear B and quadratic C matrices:
        for mode in ("linear", "quadratic"):
            trials = min(n_trials, 40) if mode == "linear" else n_trials
            best_rec = None
            for tr in range(trials):
                if mode == "linear":
                    B = rng.integers(0, 7, size=(m, n), dtype=int)
                    # Avoid trivial zero rows/cols
                    Y = (X @ B) % 7
                else:
                    # Mix structured diagonal/banded and full random quadratic forms!
                    if tr == 0:
                        # Pure diagonal quadratic + full-rank linear: y_r = c*x_r^2 + (X@B)_r
                        C = np.zeros((Q_feat.shape[1], n), dtype=int)
                        diag_pos = []
                        pos = 0
                        for i in range(m):
                            diag_pos.append(pos)
                            pos += (m - i)
                        for r in range(n):
                            C[diag_pos[r % m], r] = 1
                            C[diag_pos[(r + 1) % m], r] = 3
                        B = rng.integers(0, 7, size=(m, n), dtype=int)
                    elif tr < 15:
                        # Toeplitz / nearest-neighbor quadratic
                        C = np.zeros((Q_feat.shape[1], n), dtype=int)
                        for r in range(n):
                            C[:, r] = rng.choice([0, 1, 2, 3, 4, 5, 6], size=Q_feat.shape[1], p=[0.5] + [0.5 / 6] * 6)
                        B = rng.integers(0, 7, size=(m, n), dtype=int)
                    else:
                        C = rng.integers(0, 7, size=(Q_feat.shape[1], n), dtype=int)
                        B = rng.integers(0, 7, size=(m, n), dtype=int)
                    Y = (Q_feat @ C + X @ B) % 7

                n_edges, deg = build_collision_graph_from_map(X, Y, return_edges=False)
                n_iso = int(np.sum(deg == 0))
                max_deg = int(np.max(deg))
                key = (n_iso, -n_edges, -max_deg)
                if best_rec is None or key > best_rec["key"]:
                    best_rec = {
                        "key": key,
                        "tr": tr,
                        "Y": Y,
                        "deg": deg,
                        "n_edges": n_edges,
                        "n_iso": n_iso,
                        "mean_deg": float(np.mean(deg)),
                        "max_deg": max_deg,
                    }

            best_edges, best_deg = build_collision_graph_from_map(X, best_rec["Y"], return_edges=True)
            alpha_U, U_idx, tag = solve_mis_of_collision_graph(N, best_edges, best_deg)
            lifted = np.hstack([X[U_idx], best_rec["Y"][U_idx]])
            verify_c7_is_zero_edges(lifted)
            rate_U = float(alpha_U) ** (1.0 / d)
            rate_iso = float(best_rec["n_iso"]) ** (1.0 / d) if best_rec["n_iso"] > 0 else 0.0
            summary = {
                "m": m,
                "n": n,
                "d": d,
                "domain_N": N,
                "ceiling_rate_7pow_m_d": float(N) ** (1.0 / d),
                "n_edges": best_rec["n_edges"],
                "mean_deg": best_rec["mean_deg"],
                "max_deg": best_rec["max_deg"],
                "n_iso": best_rec["n_iso"],
                "surv_frac_iso": best_rec["n_iso"] / float(N),
                "rate_iso": rate_iso,
                "alpha_U": alpha_U,
                "rate_U": rate_U,
                "mis_method": tag,
            }
            if mode == "linear":
                best_lin = summary
            else:
                best_quad = summary

        print(
            f"[Quad (m={m},n={n}) ceil={float(N)**(1/d):.4f}] "
            f"LIN: edges={best_lin['n_edges']} <deg>={best_lin['mean_deg']:.2f} alpha={best_lin['alpha_U']} rate={best_lin['rate_U']:.5f} | "
            f"QUAD: edges={best_quad['n_edges']} <deg>={best_quad['mean_deg']:.2f} iso={best_quad['n_iso']} alpha={best_quad['alpha_U']} rate={best_quad['rate_U']:.5f}"
        )
        results[f"m{m}_n{n}"] = {"linear_best": best_lin, "quadratic_best": best_quad}

    # Banded All-k Periodic Quadratic Encoder on rate 2/3 (m=2L, n=L -> k=3L for L=1, 2, 3, i.e. k=3,6,9):
    # Define periodic rule per block r in Z_L:
    # y_r = (a*x_{2r}^2 + b*x_{2r+1}^2 + c*x_{2r}*x_{2r+1} + d*x_{2r-1}*x_{2r} + l0*x_{2r} + l1*x_{2r+1} + l2*x_{2r+2}) mod 7!
    # Pick coefficients (a,b,c,d,l0,l1,l2) minimizing edges at L=1, 2 (m=2, 4 -> N=49, 2401), then scale to L=3 (m=6 -> N=117,649? Too large for full enumeration? Test L=1,2 exact, and L=3 edge-density sample!).
    best_rule = None
    X2 = np.array(list(itertools.product(range(7), repeat=4)), dtype=int)
    for _ in range(120):
        coef = rng.integers(0, 7, size=7, dtype=int)
        # Apply cyclic rule for L=2 (m=4 -> n=2)
        Y2 = np.zeros((len(X2), 2), dtype=int)
        for r in range(2):
            xm1 = X2[:, (2 * r - 1) % 4]
            x0 = X2[:, (2 * r) % 4]
            x1 = X2[:, (2 * r + 1) % 4]
            x2 = X2[:, (2 * r + 2) % 4]
            Y2[:, r] = (
                coef[0] * x0 * x0 + coef[1] * x1 * x1 + coef[2] * x0 * x1
                + coef[3] * xm1 * x0 + coef[4] * x0 + coef[5] * x1 + coef[6] * x2
            ) % 7
        n_e2, deg2 = build_collision_graph_from_map(X2, Y2, return_edges=False)
        sc = (int(np.sum(deg2 == 0)), -n_e2)
        if best_rule is None or sc > best_rule[0]:
            best_rule = (sc, coef.tolist())

    coef_b = best_rule[1]
    banded_rows = []
    for L in (1, 2, 3):
        m_L = 2 * L
        if m_L <= 4:
            XL = np.array(list(itertools.product(range(7), repeat=m_L)), dtype=int)
            YL = np.zeros((len(XL), L), dtype=int)
            for r in range(L):
                xm1 = XL[:, (2 * r - 1) % m_L]
                x0 = XL[:, (2 * r) % m_L]
                x1 = XL[:, (2 * r + 1) % m_L]
                x2 = XL[:, (2 * r + 2) % m_L]
                YL[:, r] = (
                    coef_b[0] * x0 * x0 + coef_b[1] * x1 * x1 + coef_b[2] * x0 * x1
                    + coef_b[3] * xm1 * x0 + coef_b[4] * x0 + coef_b[5] * x1 + coef_b[6] * x2
                ) % 7
            edgesL, degL = build_collision_graph_from_map(XL, YL, return_edges=True)
            aL, uL, tagL = solve_mis_of_collision_graph(len(XL), edgesL, degL)
            verify_c7_is_zero_edges(np.hstack([XL[uL], YL[uL]]))
            banded_rows.append({
                "L": L,
                "k": 3 * L,
                "N": len(XL),
                "mean_deg": float(np.mean(degL)),
                "iso": int(np.sum(degL == 0)),
                "alpha": aL,
                "rate": float(aL) ** (1.0 / (3 * L)),
                "method": tagL,
            })
        else:
            # L=3 (m=6, N=117,649): exact sample of 5,000 random points checking all 3^6-1 = 728 neighbors!
            rng_s = np.random.default_rng(77)
            Xs = rng_s.integers(0, 7, size=(3000, m_L), dtype=int)
            def eval_rule(Xarr):
                Yarr = np.zeros((len(Xarr), L), dtype=int)
                for r in range(L):
                    xm1 = Xarr[:, (2 * r - 1) % m_L]
                    x0 = Xarr[:, (2 * r) % m_L]
                    x1 = Xarr[:, (2 * r + 1) % m_L]
                    x2 = Xarr[:, (2 * r + 2) % m_L]
                    Yarr[:, r] = (
                        coef_b[0] * x0 * x0 + coef_b[1] * x1 * x1 + coef_b[2] * x0 * x1
                        + coef_b[3] * xm1 * x0 + coef_b[4] * x0 + coef_b[5] * x1 + coef_b[6] * x2
                    ) % 7
                return Yarr
            Ys = eval_rule(Xs)
            shifts6 = np.array([s for s in itertools.product((6, 0, 1), repeat=m_L) if any(v != 0 for v in s)], dtype=int)
            degs_s = np.zeros(len(Xs), dtype=int)
            for s in shifts6:
                Yn = eval_rule((Xs + s[None, :]) % 7)
                dy = np.minimum(np.abs(Ys - Yn), 7 - np.abs(Ys - Yn))
                degs_s += np.all(dy <= 1, axis=1).astype(int)
            banded_rows.append({
                "L": L,
                "k": 3 * L,
                "N": 7 ** m_L,
                "sampled_pts": len(Xs),
                "mean_deg_est": float(np.mean(degs_s)),
                "iso_frac_est": float(np.mean(degs_s == 0)),
                "turan_rate_lb_est": (float(7 ** m_L) / (1.0 + float(np.mean(degs_s)))) ** (1.0 / (3 * L)),
            })
    for r in banded_rows:
        print(f"[Banded All-k Quad L={r['L']} k={r['k']}] {r}")
    results["banded_allk_rate_2_3"] = {"coef": coef_b, "scaling": banded_rows}
    return results


def mechanism2_ternary_mod256_maps() -> dict:
    """Evaluate exact integer-arithmetic ternary mod Z/256Z non-linear maps at (2,1), (4,2), (5,3)
    plus two-layer ternary composition W2 * ((W1 * x_tilde + c1) mod 256) mod 256
    and banded all-k periodic ternary mod-256 encoders!
    """
    rng = np.random.default_rng(25635)
    # Exact centered representatives of Z_7 inside Z/256Z: x_tilde[a] = (256*a + 128) // 7 (or round(256*a/7))
    # [0, 37, 73, 110, 146, 183, 219] -> spacing 36..37, minimal edge diff 36..37, non-edge >= 73!
    x_map = np.array([round(256 * a / 7.0) % 256 for a in range(7)], dtype=int)
    # Quantizer back Z/256Z -> Z_7: q(z) = (7 * z) // 256 in {0..6} (verified uniform 36-37 bucket widths!)
    results = {}

    for (m, n), n_trials in [((2, 1), 150), ((4, 2), 150), ((5, 3), 100)]:
        d = m + n
        X = np.array(list(itertools.product(range(7), repeat=m)), dtype=int)
        X_tilde = x_map[X]  # exact integer coords in Z/256Z
        N = len(X)

        best_1layer = None
        best_2layer = None

        for arch in ("1layer_ternary", "2layer_ternary"):
            best_rec = None
            h_dim = max(4, 2 * n)
            for tr in range(n_trials):
                c1 = rng.integers(0, 256, size=1, dtype=int)
                if arch == "1layer_ternary":
                    W = rng.choice([-1, 0, 1], size=(m, n))
                    # Non-constant rows check
                    if not np.all(np.any(W != 0, axis=0)):
                        continue
                    Z = (X_tilde @ W + rng.integers(0, 256, size=(1, n))) % 256
                    Y = (7 * Z) // 256
                else:
                    W1 = rng.choice([-1, 0, 1], size=(m, h_dim))
                    W2 = rng.choice([-1, 0, 1], size=(h_dim, n))
                    b1 = rng.integers(0, 256, size=(1, h_dim))
                    b2 = rng.integers(0, 256, size=(1, n))
                    H = (X_tilde @ W1 + b1) % 256
                    # Also test scaled feedback: exact integer shift (H ^ (H >> 4)) or ((H * 3) mod 256)? Wait: keep pure ternary W2 @ H mod 256!
                    Z = (H @ W2 + b2) % 256
                    Y = (7 * Z) // 256

                n_edges, deg = build_collision_graph_from_map(X, Y, return_edges=False)
                n_iso = int(np.sum(deg == 0))
                max_deg = int(np.max(deg))
                key = (n_iso, -n_edges, -max_deg)
                if best_rec is None or key > best_rec["key"]:
                    best_rec = {
                        "key": key,
                        "Y": Y,
                        "deg": deg,
                        "n_edges": n_edges,
                        "n_iso": n_iso,
                        "mean_deg": float(np.mean(deg)),
                        "max_deg": max_deg,
                    }

            best_edges, best_deg = build_collision_graph_from_map(X, best_rec["Y"], return_edges=True)
            alpha_U, U_idx, tag = solve_mis_of_collision_graph(N, best_edges, best_deg)
            verify_c7_is_zero_edges(np.hstack([X[U_idx], best_rec["Y"][U_idx]]))
            summary = {
                "m": m,
                "n": n,
                "d": d,
                "N": N,
                "n_edges": best_rec["n_edges"],
                "mean_deg": best_rec["mean_deg"],
                "max_deg": best_rec["max_deg"],
                "n_iso": best_rec["n_iso"],
                "alpha_U": alpha_U,
                "rate_U": float(alpha_U) ** (1.0 / d),
                "mis_method": tag,
            }
            if arch == "1layer_ternary":
                best_1layer = summary
            else:
                best_2layer = summary
            print(f"  [Mod256 m={m},n={n} {arch}] edges={summary['n_edges']} <deg>={summary['mean_deg']:.2f} alpha={summary['alpha_U']} rate={summary['rate_U']:.5f}")

        print(
            f"[Mod256 (m={m},n={n}) ceil={float(N)**(1/d):.4f}] "
            f"1L: edges={best_1layer['n_edges']} <deg>={best_1layer['mean_deg']:.2f} alpha={best_1layer['alpha_U']} rate={best_1layer['rate_U']:.5f} | "
            f"2L: edges={best_2layer['n_edges']} <deg>={best_2layer['mean_deg']:.2f} alpha={best_2layer['alpha_U']} rate={best_2layer['rate_U']:.5f}"
        )
        results[f"m{m}_n{n}"] = {"1layer_ternary": best_1layer, "2layer_ternary": best_2layer}

    # Bonus: Direct Integer-Torus Z/256Z (non-quantized continuous-proxy torus G_{256, 74} with exact threshold 74/256 >= 2/7 = 73.14)!
    # Check m=4, n=2 with 2-layer ternary mod 256 outputting integer coords in Z/256Z with min cyclic dist >= 74?
    # Note: 74 / 256 = 0.28906 > 2/7 = 0.28571 -> STRICTLY embeddable into T_{3.5}^d, AND we can map Z/256Z^d directly into C_7^d ONLY via quantizer (7*z)//256 IF |z1 - z2|_{256} >= 74 guarantees |(7*z1)//256 - (7*z2)//256|_7 >= 2!
    # Wait: check! In Z/256Z, 2/7 of 256 is 73.14, so |z1 - z2|_{256} >= 74 does NOT mean |(7*z1)//256 - ...|_7 >= 2 on ALL bins because bin rounding shifts by < 1! In fact bin diff <= 1 iff |z1 - z2|_{256} <= 73 (since max width of two adjacent bins = 37+37=74, wait: min of bin a is ceil(256*a/7), max of bin a+1 is ceil(256*(a+2)/7)-1 -> max span is ceil(512/7)-1 = 74-1 = 73!).
    # Wait: check exact integer proof! Let q(z) = (7*z)//256 in 0..6. Then 256*q(z) <= 7*z <= 256*q(z) + 255.
    # For q(z1) - q(z2) in {-1, 0, 1} mod 7, |q(z1)-q(z2)| <= 1 (or >= 6), so |7*(z1-z2)| <= 511 => |z1-z2|_{256} <= 73!
    # THEREFORE |z1 - z2|_{256} >= 74 UNCONDITIONALLY IMPLIES |q(z1) - q(z2)|_7 >= 2!!
    # Let's double check that in Python over all 256*256 pairs!
    z_all = np.arange(256)
    q_all = (7 * z_all) // 256
    dz = np.minimum(np.abs(z_all[:, None] - z_all[None, :]), 256 - np.abs(z_all[:, None] - z_all[None, :]))
    dq = np.minimum(np.abs(q_all[:, None] - q_all[None, :]), 7 - np.abs(q_all[:, None] - q_all[None, :]))
    assert np.all(dq[dz >= 74] >= 2), "Integer Z/256Z quantizer Lemma failed!"
    results["z256_quantizer_lemma_verified"] = True
    print("[Verified Exact Z/256Z Quantizer Lemma] |z1 - z2|_256 >= 74 ==> |(7*z1)//256 - (7*z2)//256|_7 >= 2 for ALL 65,536 pairs!")

    return results


def main():
    t0 = time.time()
    m1 = mechanism1_quadratic_maps()
    m2 = mechanism2_ternary_mod256_maps()
    out = {
        "cycle": 35,
        "track": "Option 2 Track 2B — Non-Linear Quadratic F_7 & Ternary Mod-256 All-k Mechanisms",
        "elapsed_s": time.time() - t0,
        "mechanism1_quadratic_f7": m1,
        "mechanism2_ternary_mod256": m2,
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_path = OUT_DIR / "option2_quadratic_and_mod256_maps_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Saved {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
