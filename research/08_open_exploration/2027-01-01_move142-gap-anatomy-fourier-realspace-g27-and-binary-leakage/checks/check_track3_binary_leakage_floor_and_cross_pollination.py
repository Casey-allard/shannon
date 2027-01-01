#!/usr/bin/env python3
r"""Move 142 Track 3 — Pure {0, 1} Fourier Leakage Floor V_d^{free}(M) at M = floor(vartheta^d)
& Automated Cross-Pollination Synthesis across C_5, C_9, C_7, C_11, C_13, P*/P_R, and G_27.

For any {0, 1}-set S of size M (no independence constraint!):
  V_d^{free}(S) := (vartheta^d / M^2) * (1_S^T L_{u_1}^{\otimes d} 1_S) - 1
                 = sum_{xi != 0} (|F_S(xi)| / M)^2 * prod_j w_p(xi_j) >= 0.
When S is independent, 1_S^T L_{u_1}^{\otimes d} 1_S == M so V_d(S) == vartheta^d / M - 1.
Minimizing V_d^{free}(S) over ALL |S| = floor(vartheta^d) separates:
  - pure {0, 1} Fourier/discreteness leakage, from
  - strict edge-freeness frustration!
"""
from __future__ import annotations

import itertools
import json
import math
import random
import sys
import time
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import calibration_suite as cs  # noqa: E402
from check_track1_c7_gap_spectral_and_realspace_anatomy import load_c7_witnesses, u1_cycle, vt_cycle  # noqa: E402

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track3_results.json"
TRACK1_JSON = CAMPAIGN_DIR / "data" / "track1_results.json"
TRACK2_JSON = CAMPAIGN_DIR / "data" / "track2_results.json"


def build_cycle_lu1_nb(p: int, d: int) -> tuple[list[list[int]], list[list[float]], list[tuple[int, ...]]]:
    """Sparse neighbor list and exact L_{u_1}^{otimes d} off-diagonal entries for C_p^d."""
    u1 = u1_cycle(p)
    pts = list(itertools.product(range(p), repeat=d))
    p_pow = np.array([p ** (d - 1 - i) for i in range(d)], dtype=np.int32)
    coords = np.array(pts, dtype=np.int16)
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int16)
    offs = offs[np.any(offs != 0, axis=1)]
    off_w = np.array([u1 ** int(np.sum(o != 0)) for o in offs], dtype=np.float64)
    nb_arr = (((coords[:, None, :] + offs[None, :, :]) % p) @ p_pow).astype(np.int32)
    nb = [row.tolist() for row in nb_arr]
    w_row = off_w.tolist()
    wts = [w_row for _ in range(len(pts))]
    return nb, wts, pts


def build_g27_lu1_nb(d: int) -> tuple[list[list[int]], list[list[float]], np.ndarray]:
    _, A27 = cs.build_g27()
    u1 = 0.2  # 1/5
    N = 27 ** d
    if d == 1:
        nb = [np.where(A27[i] == 1)[0].tolist() for i in range(27)]
        wts = [[u1] * len(row) for row in nb]
        return nb, wts, A27
    # d == 2 (729v, degree 120)
    closed = (A27 + np.eye(27, dtype=np.int8)) > 0
    nb = []
    wts = []
    for a in range(27):
        ca = np.where(closed[a])[0]
        for b in range(27):
            cb = np.where(closed[b])[0]
            u = a * 27 + b
            nl, wl = [], []
            for c in ca:
                da = 1 if c != a else 0
                for dd in cb:
                    v = int(c * 27 + dd)
                    if v == u:
                        continue
                    db = 1 if dd != b else 0
                    nl.append(v)
                    wl.append(u1 ** (da + db))
            nb.append(nl)
            wts.append(wl)
    return nb, wts, A27


def min_lu1_quad_sa(
    nb: list[list[int]],
    wts: list[list[float]],
    M: int,
    vt_pow: float,
    time_limit: float = 4.0,
    n_restarts: int = 3,
    seed: int = 14231,
    init_base: list[int] | None = None,
) -> tuple[list[int], float, int]:
    """Fast incremental 1-swap SA minimizing 1_S^T L_{u_1}^{otimes d} 1_S at fixed |S| = M."""
    nv = len(nb)
    rng = random.Random(seed)
    t_all = time.perf_counter()
    per_r = time_limit / n_restarts

    global_best_S: list[int] = []
    global_best_Q = 1e30

    for ri in range(n_restarts):
        t0 = time.perf_counter()
        in_S = [False] * nv
        # field[v] = sum_{u in S, u != v} L(u, v)
        field = [0.0] * nv
        S: list[int] = []
        # Restart 0: warm-start from I_max + greedy min-field (if provided); Restart 1: cold greedy; others: random
        if ri == 0 and init_base is not None:
            for v in init_base[:M]:
                in_S[v] = True
                S.append(v)
                for u, w in zip(nb[v], wts[v]):
                    field[u] += w
            while len(S) < M:
                best_f = 1e30
                best_v = -1
                for v in range(nv):
                    if not in_S[v] and field[v] < best_f:
                        best_f = field[v]
                        best_v = v
                in_S[best_v] = True
                S.append(best_v)
                for u, w in zip(nb[best_v], wts[best_v]):
                    field[u] += w
        elif ri == 0 or (ri == 1 and init_base is not None):
            first = rng.randrange(nv)
            in_S[first] = True
            S.append(first)
            for u, w in zip(nb[first], wts[first]):
                field[u] += w
            while len(S) < M:
                best_f = 1e30
                best_v = -1
                # Sample all if nv <= 350 else 300
                pool = range(nv) if nv <= 400 else rng.sample(range(nv), 300)
                for v in pool:
                    if not in_S[v] and field[v] < best_f:
                        best_f = field[v]
                        best_v = v
                in_S[best_v] = True
                S.append(best_v)
                for u, w in zip(nb[best_v], wts[best_v]):
                    field[u] += w
        else:
            S = rng.sample(range(nv), M)
            for v in S:
                in_S[v] = True
                for u, w in zip(nb[v], wts[v]):
                    field[u] += w

        Q = float(M) + sum(field[v] for v in S)
        cur_best_Q = Q
        cur_best_S = list(S)
        step = 0
        # Build quick neighbor-weight lookup only for small degree? Keep dict on demand? Direct list check on swap:
        # Note: dQ(rem a, add b) = 2 * (field[b] - field[a] - L(a, b))!
        nb_map_cache: dict[int, dict[int, float]] = {}

        def get_l(a: int, b: int) -> float:
            d_a = nb_map_cache.get(a)
            if d_a is None:
                d_a = dict(zip(nb[a], wts[a]))
                nb_map_cache[a] = d_a
            return d_a.get(b, 0.0)

        T0 = 0.25
        Tend = 0.002
        while (time.perf_counter() - t0 < per_r) and (time.perf_counter() - t_all < time_limit):
            step += 1
            frac = min(1.0, (time.perf_counter() - t0) / max(1e-6, per_r))
            temp = T0 * ((Tend / T0) ** frac)
            pos_a = rng.randrange(M)
            a = S[pos_a]
            # Pick candidate b biased toward small field (50% random, 50% best of 6)
            if step & 1:
                b = rng.randrange(nv)
                while in_S[b]:
                    b = rng.randrange(nv)
            else:
                b = -1
                bf = 1e30
                for _ in range(6):
                    c = rng.randrange(nv)
                    if not in_S[c] and field[c] < bf:
                        bf = field[c]
                        b = c
                if b == -1:
                    continue
            dQ = 2.0 * (field[b] - field[a] - get_l(a, b))
            if dQ <= 1e-12 or rng.random() < math.exp(-dQ / temp):
                # Apply swap
                in_S[a] = False
                in_S[b] = True
                S[pos_a] = b
                for u, w in zip(nb[a], wts[a]):
                    field[u] -= w
                for u, w in zip(nb[b], wts[b]):
                    field[u] += w
                Q += dQ
                if Q < cur_best_Q - 1e-12:
                    cur_best_Q = Q
                    cur_best_S = list(S)

        # Final deterministic steepest-descent polish (up to 40 passes over worst elements of S)
        # Recompute exact field on cur_best_S
        S = list(cur_best_S)
        in_S = [False] * nv
        field = [0.0] * nv
        for v in S:
            in_S[v] = True
            for u, w in zip(nb[v], wts[v]):
                field[u] += w
        for _ in range(200):
            # Find highest-field element in S
            pos_a = max(range(M), key=lambda idx: field[S[idx]])
            a = S[pos_a]
            fa = field[a]
            best_dQ = -1e-11
            best_b = -1
            pool = range(nv) if nv <= 400 else rng.sample(range(nv), 250)
            for b in pool:
                if in_S[b]:
                    continue
                dQ = 2.0 * (field[b] - fa - get_l(a, b))
                if dQ < best_dQ:
                    best_dQ = dQ
                    best_b = b
            if best_b == -1:
                break
            in_S[a] = False
            in_S[best_b] = True
            S[pos_a] = best_b
            for u, w in zip(nb[a], wts[a]):
                field[u] -= w
            for u, w in zip(nb[best_b], wts[best_b]):
                field[u] += w

        Q_exact = float(M) + sum(field[v] for v in S)
        if Q_exact < global_best_Q:
            global_best_Q = Q_exact
            global_best_S = list(S)

    # Count internal edges on global_best_S
    s_set = set(global_best_S)
    n_edges = sum(1 for a in global_best_S for b in nb[a] if b in s_set) // 2
    return global_best_S, global_best_Q, n_edges


def audit_cycle_free_set(p: int, d: int, S_idx: list[int], Q_sa: float, n_edges: int) -> dict[str, object]:
    M = len(S_idx)
    N = p ** d
    u1 = u1_cycle(p)
    vt = vt_cycle(p)
    H = np.zeros((p,) * d, dtype=np.float64)
    p_pow = [p ** (d - 1 - i) for i in range(d)]
    for idx in S_idx:
        tmp = idx
        tup = [0] * d
        for j in range(d - 1, -1, -1):
            tup[j] = tmp % p
            tmp //= p
        H[tuple(tup)] = 1.0

    freqs = np.arange(p, dtype=np.float64)
    lam_1d = np.maximum(0.0, 1.0 + 2.0 * u1 * np.cos(2.0 * math.pi * freqs / p))
    w_1d = lam_1d / (1.0 + 2.0 * u1)
    half = (p - 1) // 2
    lam_1d[half] = 0.0
    lam_1d[p - half] = 0.0
    w_1d[half] = 0.0
    w_1d[p - half] = 0.0

    F = np.fft.fftn(H)
    absF2 = F.real ** 2 + F.imag ** 2
    W = np.ones((p,) * d, dtype=np.float64)
    wt_grid = np.zeros((p,) * d, dtype=np.int16)
    idx_1d = np.minimum(np.arange(p), p - np.arange(p))
    for ax in range(d):
        sh = [1] * d
        sh[ax] = p
        W = W * w_1d.reshape(sh)
        wt_grid += (idx_1d != 0).astype(np.int16).reshape(sh)

    G = (absF2 / (M * M)) * W
    V_free = float(np.sum(G.ravel()[1:]))
    Q_fft = (V_free + 1.0) * (M * M) / (vt ** d)
    assert abs(Q_fft - Q_sa) < 1e-8, f"C_{p}^{d} M={M}: Q mismatch {Q_fft} vs {Q_sa}"

    # Pure rounding gap (if S were independent) vs actual edge-penalty surplus!
    V_round = (vt ** d) / float(M) - 1.0
    edge_penalty = V_free - V_round
    mean_wt = sum(k * float(np.sum(G[wt_grid == k])) for k in range(1, d + 1)) / V_free if V_free > 1e-12 else 0.0
    return {
        "graph": f"C_{p}",
        "d": d,
        "M": M,
        "N": N,
        "Q_exact": Q_fft,
        "V_free": V_free,
        "V_round": V_round,
        "edge_penalty_in_V": edge_penalty,
        "n_internal_edges": n_edges,
        "mean_wt_over_d": (mean_wt / d) if V_free > 1e-12 else 0.0,
    }


def audit_g27_free_set(A27: np.ndarray, d: int, S_idx: list[int], Q_sa: float, n_edges: int) -> dict[str, object]:
    M = len(S_idx)
    N = 27 ** d
    ev_raw, U_raw = np.linalg.eigh(A27.astype(np.float64))
    order = np.argsort(-ev_raw)
    evals27 = ev_raw[order]
    U27 = U_raw[:, order]
    if U27[0, 0] < 0:
        U27[:, 0] = -U27[:, 0]
    lam_1d = np.maximum(0.0, 1.0 + evals27 / 5.0)
    lam_1d[evals27 < -4.0] = 0.0
    w_1d = lam_1d / 3.0

    H = np.zeros((27,) * d, dtype=np.float64)
    for idx in S_idx:
        if d == 1:
            H[idx] = 1.0
        else:
            H[idx // 27, idx % 27] = 1.0
    F = H.copy()
    for ax in range(d):
        F = np.moveaxis(np.tensordot(U27.T, F, axes=([1], [ax])), 0, ax)
    F2 = F * F
    W = np.ones((27,) * d, dtype=np.float64)
    wt_grid = np.zeros((27,) * d, dtype=np.int16)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = 27
        W = W * w_1d.reshape(sh)
        wt_grid += (np.arange(27) != 0).astype(np.int16).reshape(sh)
    G = (float(N) / float(M * M)) * F2 * W
    V_free = float(np.sum(G.ravel()[1:]))
    Q_spec = (V_free + 1.0) * (M * M) / (9.0 ** d)
    assert abs(Q_spec - Q_sa) < 1e-8, f"G27^{d} M={M}: Q mismatch {Q_spec} vs {Q_sa}"
    V_round = (9.0 ** d) / float(M) - 1.0
    mean_wt = sum(k * float(np.sum(G[wt_grid == k])) for k in range(1, d + 1)) / V_free if V_free > 1e-12 else 0.0
    return {
        "graph": "G_27",
        "d": d,
        "M": M,
        "N": N,
        "Q_exact": Q_spec,
        "V_free": V_free,
        "V_round": V_round,
        "edge_penalty_in_V": V_free - V_round,
        "n_internal_edges": n_edges,
        "mean_wt_over_d": mean_wt / d,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== Move 142 Track 3: Pure {0,1} Fourier Leakage Floor V_d^{free}(floor(vt^d)) & Synthesis ===")

    # Part 3A: Minimum {0,1} leakage at M = floor(vartheta^d) (ALWAYS seeded with I_max + greedy min-field!)
    free_rows = []
    c7_suite = {nm: pts for nm, _, _, pts in load_c7_witnesses()}
    c7_seeds = {1: "C7_I3", 2: "C7_I10", 3: "C7_I33", 4: "C7_I108", 5: "C7_I367"}
    # C_7 (d = 1..5)
    for d, M, tl in [(1, 3, 0.5), (2, 11, 1.5), (3, 36, 3.0), (4, 121, 5.0), (5, 401, 8.0)]:
        nb, wts, _ = build_cycle_lu1_nb(7, d)
        p_pow = [7 ** (d - 1 - i) for i in range(d)]
        base_idx = [sum(c * pw for c, pw in zip(pt, p_pow)) for pt in c7_suite[c7_seeds[d]]]
        S, Q, ne = min_lu1_quad_sa(nb, wts, M, vt_cycle(7) ** d, time_limit=tl, n_restarts=3, seed=14240 + d, init_base=base_idx)
        r = audit_cycle_free_set(7, d, S, Q, ne)
        free_rows.append(r)
        print(f"  C_7 d={d} M={M:3d}: Q={r['Q_exact']:10.5f} V_free={r['V_free']:.5f} (round={r['V_round']:.5f} + edge={r['edge_penalty_in_V']:.5f}) "
              f"edges={ne:3d} wt/d={r['mean_wt_over_d']:.3f}", flush=True)

    # C_9 (d = 1..3) — include exact linear 81-IS at d=3!
    c9_81 = None
    for w1 in range(1, 9):
        for w2 in range(1, 9):
            cand = [(a, b, c) for a in range(9) for b in range(9) for c in range(9) if (a + w1 * b + w2 * c) % 9 == 0]
            if len(cand) == 81 and all(max(min(abs(cand[0][k] - p[k]), 9 - abs(cand[0][k] - p[k])) for k in range(3)) >= 2 for p in cand[1:]):
                c9_81 = cand
                break
        if c9_81 is not None:
            break
    assert c9_81 is not None
    c9_bases = {1: [(0,), (2,), (4,), (6,)], 2: None, 3: c9_81}
    for d, M, tl in [(1, 4, 0.5), (2, 19, 1.5), (3, 82, 4.0)]:
        nb, wts, _ = build_cycle_lu1_nb(9, d)
        p_pow = [9 ** (d - 1 - i) for i in range(d)]
        base_idx = [sum(c * pw for c, pw in zip(pt, p_pow)) for pt in c9_bases[d]] if c9_bases[d] is not None else None
        S, Q, ne = min_lu1_quad_sa(nb, wts, M, vt_cycle(9) ** d, time_limit=tl, n_restarts=3, seed=14250 + d, init_base=base_idx)
        r = audit_cycle_free_set(9, d, S, Q, ne)
        free_rows.append(r)
        print(f"  C_9 d={d} M={M:3d}: Q={r['Q_exact']:10.5f} V_free={r['V_free']:.5f} (round={r['V_round']:.5f} + edge={r['edge_penalty_in_V']:.5f}) "
              f"edges={ne:3d} wt/d={r['mean_wt_over_d']:.3f}", flush=True)

    # G_27 (d = 1, 2)
    for d, M, tl in [(1, 9, 1.0), (2, 81, 6.0)]:
        nb, wts, A27 = build_g27_lu1_nb(d)
        S, Q, ne = min_lu1_quad_sa(nb, wts, M, 9.0 ** d, time_limit=tl, n_restarts=3, seed=14260 + d)
        r = audit_g27_free_set(A27, d, S, Q, ne)
        free_rows.append(r)
        print(f"  G27 d={d} M={M:3d}: Q={r['Q_exact']:10.5f} V_free={r['V_free']:.5f} (round={r['V_round']:.5f} + edge={r['edge_penalty_in_V']:.5f}) "
              f"edges={ne:3d} wt/d={r['mean_wt_over_d']:.3f}", flush=True)

    # Part 3B: Cross-Pollination Synthesis Matrix
    synth = []
    t1_map = {}
    t2_map = {}
    if TRACK1_JSON.exists():
        with TRACK1_JSON.open() as f:
            for w in json.load(f)["witnesses"]:
                t1_map[(f"C_{w['p']}", w["d"], w["name"])] = w
    if TRACK2_JSON.exists():
        with TRACK2_JSON.open() as f:
            t2 = json.load(f)
            for w in t2["cycles"]:
                t2_map[(f"C_{w['p']}", w["d"])] = w
            for w in t2["g27"]:
                t2_map[("G_27", w["d"])] = w

    for fr in free_rows:
        g, d = fr["graph"], fr["d"]
        w_is = t2_map.get((g, d))
        if g == "C_7":
            cand = [v for (gg, dd, nm), v in t1_map.items() if gg == "C_7" and dd == d]
            if cand:
                w_is = max(cand, key=lambda x: x["M"])
        if w_is:
            v_is = w_is["V_d"]
            synth.append({
                "graph": g,
                "d": d,
                "M_IS": w_is["M"],
                "V_IS": v_is,
                "M_free": fr["M"],
                "V_free": fr["V_free"],
                "ratio_Vfree_over_VIS": (fr["V_free"] / v_is) if v_is > 1e-12 else None,
                "R2_mult_Ic": w_is["realspace"]["R2_mult_Ic"],
                "wt_over_d_IS": w_is["spectral"]["mean_wt_over_d"],
                "wt_over_d_free": fr["mean_wt_over_d"],
                "zero_cone_excess_IS": w_is["spectral"]["zero_cone_excess"],
            })

    print("\nPart 3B: Cross-Pollination Summary (V_free at floor(vt^d) vs V_IS):")
    for s in synth:
        print(f"  {s['graph']:4s} d={s['d']}: V_IS={s['V_IS']:.5f} vs V_free={s['V_free']:.5f} (ratio={s['ratio_Vfree_over_VIS']:.3f}) "
              f"| R2_m={s['R2_mult_Ic']:.3f} | wt/d IS={s['wt_over_d_IS']:.3f} free={s['wt_over_d_free']:.3f}")

    out = {
        "total_s": time.perf_counter() - t0,
        "free_leakage": free_rows,
        "cross_pollination": synth,
    }
    with OUT_JSON.open("w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"\nTrack 3 DONE in {out['total_s']:.2f}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()
