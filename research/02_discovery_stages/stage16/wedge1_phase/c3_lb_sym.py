"""
Cycle 3 LB Mutation v2: Symmetric Anti-{0,2,4} Spectral + Isotropic Slice-Flattening SA -> d = 6, 7, 8.
Fixes Cycle 2's {0,2,4} bias (maxF/M = 0.726-0.749) AND Cycle 3 v1's ov2/slice over-penalty:
1. Audits @brick-forge Cycle 2 GPU packs (c2_out_d6_best/iso, c2_out_d7_best/iso).
2. Runs isotropic 0-edge slice-flattening SA + M-fixed edge-minimizing swap SA AND
   gentle symmetric spectral continuation (maxF/M <= 0.50, min B_d^T S >= 5, no roll(+-2) bias):
   - d=6: < 10 edges at M >= 1,115 (maxF/M <= 0.50, min B_d^T S >= 5) + 0-edge >= 1,107 non-baseR5
   - d=7: < 50 edges at M >= 3,700 (maxF/M <= 0.50, min B_d^T S >= 5) + 0-edge chase >= 3,687
   - d=8: twisted 367x33 + slice-flattened isotropic lift -> < 2,000 edges at M >= 12,135 + 0-edge > 11,500
Exports /home/callard/shannon/research/02_discovery_stages/stage16/shared_handoffs/phase_c3_seeds.json.
"""
import json
import math
import struct
import time
from pathlib import Path

import numpy as np

HANDOFF_DIR = Path("/home/callard/shannon/research/02_discovery_stages/stage16/shared_handoffs")
SEEDS_DIR = Path("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds")
GPU_DIR = Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu")

PHI_1 = np.array([
    1.0,
    (1.0 + math.cos(2 * math.pi / 7.0) / math.cos(math.pi / 7.0)) / (1.0 + 1.0 / math.cos(math.pi / 7.0)),
    (1.0 + math.cos(4 * math.pi / 7.0) / math.cos(math.pi / 7.0)) / (1.0 + 1.0 / math.cos(math.pi / 7.0)),
    0.0,
    0.0,
    (1.0 + math.cos(4 * math.pi / 7.0) / math.cos(math.pi / 7.0)) / (1.0 + 1.0 / math.cos(math.pi / 7.0)),
    (1.0 + math.cos(2 * math.pi / 7.0) / math.cos(math.pi / 7.0)) / (1.0 + 1.0 / math.cos(math.pi / 7.0)),
], dtype=np.float64)
B1_HAT = np.array([1.0 + np.exp(-2j * np.pi * k / 7.0) for k in range(7)], dtype=np.complex128)
K3_1 = np.array([1.0 + 2.0 * math.cos(2 * math.pi * k / 7.0) for k in range(7)], dtype=np.float64)


def read_bin_pack_all(path: Path, d: int) -> list[np.ndarray]:
    data = path.read_bytes()
    n = struct.unpack_from("<i", data, 0)[0]
    offset = 4
    out = []
    for _ in range(n):
        l = struct.unpack_from("<i", data, offset)[0]
        offset += 4
        ids = np.array(struct.unpack_from(f"<{l}i", data, offset), dtype=np.int64)
        offset += 4 * l
        pts = np.empty((l, d), dtype=np.int64)
        tmp = ids.copy()
        for k in range(d - 1, -1, -1):
            pts[:, k] = tmp % 7
            tmp //= 7
        out.append(pts)
    return out


def build_grids(d: int) -> dict:
    hat_b = B1_HAT.copy()
    phi = PHI_1.copy()
    k3 = K3_1.copy()
    c0_1d = np.array([1, 0, 0, 0, 0, 0, 0], dtype=np.int32)
    c0 = c0_1d.copy()
    for _ in range(d - 1):
        hat_b = np.multiply.outer(hat_b, B1_HAT)
        phi = np.multiply.outer(phi, PHI_1)
        k3 = np.multiply.outer(k3, K3_1)
        c0 = np.add.outer(c0, c0_1d)

    hat_b_r = hat_b[..., :4].copy()
    phi_r = phi[..., :4].copy()
    adj_r = (k3[..., :4] - 1.0).copy()
    c0_r = c0[..., :4].copy()
    mult_r = np.ones_like(phi_r, dtype=np.float64)
    mult_r[..., 1:] = 2.0

    deltas = np.array(np.meshgrid(*([[-1, 0, 1]] * d), indexing="ij")).reshape(d, -1).T
    nbr_deltas = deltas[np.any(deltas != 0, axis=1)]
    powers = 7 ** np.arange(d - 1, -1, -1)

    return {
        "d": d,
        "N": 7 ** d,
        "shape": (7,) * d,
        "hat_b_r": hat_b_r,
        "b2_r": np.abs(hat_b_r) ** 2,
        "phi_r": phi_r,
        "adj_r": adj_r,
        "c0_r": c0_r,
        "mult_r": mult_r,
        "nbr_deltas": nbr_deltas,
        "powers": powers,
    }


def proj_capped_simplex_batch(x: np.ndarray, m_sum: float) -> np.ndarray:
    b = x.shape[0]
    flat = x.reshape(b, -1)
    lo = np.min(flat, axis=1, keepdims=True) - 1.0
    hi = np.max(flat, axis=1, keepdims=True)
    for _ in range(20):
        mid = 0.5 * (lo + hi)
        s = np.sum(np.clip(flat - mid, 0.0, 1.0), axis=1, keepdims=True)
        lo = np.where(s > m_sum, mid, lo)
        hi = np.where(s <= m_sum, mid, hi)
    return np.clip(flat - 0.5 * (lo + hi), 0.0, 1.0).reshape(x.shape)


def topk_binary_batch(arr: np.ndarray, k: int) -> np.ndarray:
    b = arr.shape[0]
    flat = arr.reshape(b, -1)
    out = np.zeros_like(flat)
    idx = np.argpartition(flat, -k, axis=1)[:, -k:]
    rows = np.arange(b)[:, None]
    out[rows, idx] = 1.0
    return out.reshape(arr.shape)


def count_edges_and_deg(sig01: np.ndarray, d: int) -> tuple[int, np.ndarray]:
    deg = sig01.astype(np.int32)
    for ax in range(d):
        deg = np.roll(deg, -1, axis=ax) + deg + np.roll(deg, 1, axis=ax)
    deg -= sig01.astype(np.int32)
    edges = int(np.sum(deg[sig01 > 0.5])) // 2
    return edges, deg


def get_nbr_flat(flat_idx: int, g: dict) -> np.ndarray:
    coord = np.unravel_index(flat_idx, g["shape"])
    nbr_coords = (np.array(coord)[None, :] + g["nbr_deltas"]) % 7
    return nbr_coords @ g["powers"]


def eval_set_metrics(sig01: np.ndarray, g: dict) -> dict:
    d = g["d"]
    sz = int(np.sum(sig01))
    edges, _ = count_edges_and_deg(sig01, d)
    axes_1 = tuple(range(d))
    ac_mask = np.ones_like(g["phi_r"], dtype=bool)
    ac_mask[(0,) * d] = False
    phi_mult_ac = g["phi_r"] * g["mult_r"] * ac_mask

    arr = sig01.astype(np.float64)
    hs = np.fft.rfftn(arr, axes=axes_1)
    max_f_over_m = float(np.max(np.abs(hs)[ac_mask])) / max(sz, 1)
    e_lov = float(np.sum((np.abs(hs) ** 2) * phi_mult_ac)) / max(sz ** 2, 1)
    bt_s = np.fft.irfftn(hs * g["hat_b_r"] * np.conj(g["hat_b_r"]), s=g["shape"], axes=axes_1)
    min_bts = int(np.rint(np.min(bt_s)))

    ov2_per_ax = [int(np.sum(sig01 * np.roll(sig01, -2, axis=ax))) for ax in range(d)]
    slice_max = max(
        int(np.max(np.sum(sig01, axis=tuple(i for i in range(d) if i != ax))))
        for ax in range(d)
    )
    slice_min = min(
        int(np.min(np.sum(sig01, axis=tuple(i for i in range(d) if i != ax))))
        for ax in range(d)
    )
    return {
        "M": sz,
        "edges": edges,
        "maxF_over_M": round(max_f_over_m, 5),
        "E_Lov": round(e_lov, 5),
        "min_BdTS": min_bts,
        "ov2_max": max(ov2_per_ax),
        "ov2_mean": round(float(np.mean(ov2_per_ax)), 1),
        "slice_max": slice_max,
        "slice_min": slice_min,
        "slice_max_frac": round(slice_max / max(sz, 1), 4),
    }


def min_edge_sa_m_fixed(
    init01: np.ndarray, score: np.ndarray | None, g: dict, rng: np.random.Generator,
    n_swaps: int = 3500, t_start: float = 0.25, t_end: float = 0.01
) -> tuple[np.ndarray, int]:
    """
    Fast M-fixed edge-minimizing SA: keeps |I| == M exact while driving edge count down
    AND gently flattening 1D slice sums so maxF/M stays <= 0.50.
    """
    d = g["d"]
    cur = init01.astype(np.int32).copy()
    cur_flat = cur.ravel()
    score_flat = score.ravel() if score is not None else np.zeros_like(cur_flat, dtype=np.float64)
    edges, deg = count_edges_and_deg(cur, d)
    deg_flat = deg.ravel()
    sz = int(np.sum(cur_flat))
    target_sl = sz / 7.0
    slice_sums = [
        np.sum(cur, axis=tuple(i for i in range(d) if i != ax)).astype(np.int32)
        for ax in range(d)
    ]
    strides = g["powers"]

    best = cur.copy()
    best_edges = edges

    in_conf = np.flatnonzero((cur_flat == 1) & (deg_flat >= 1))
    out_low = np.flatnonzero((cur_flat == 0) & (deg_flat <= 1))

    for sw in range(n_swaps):
        if edges == 0:
            break
        if sw % 80 == 0 or len(in_conf) == 0 or len(out_low) == 0:
            in_conf = np.flatnonzero((cur_flat == 1) & (deg_flat >= 1))
            out_low = np.flatnonzero((cur_flat == 0) & (deg_flat <= 1))
            if len(out_low) == 0:
                out_low = np.flatnonzero((cur_flat == 0) & (deg_flat <= 2))
        if len(in_conf) == 0 or len(out_low) == 0:
            break

        frac = sw / max(n_swaps - 1, 1)
        temp = t_start * ((t_end / t_start) ** frac)

        # Pick v_in among highest-conflict or random conflicted vertex
        live_in = in_conf[(cur_flat[in_conf] == 1) & (deg_flat[in_conf] >= 1)]
        if len(live_in) == 0:
            in_conf = np.flatnonzero((cur_flat == 1) & (deg_flat >= 1))
            if len(in_conf) == 0:
                break
            live_in = in_conf
        if len(live_in) > 32:
            sub_in = live_in[rng.choice(len(live_in), size=32, replace=False)]
        else:
            sub_in = live_in
        v_in = int(sub_in[int(np.argmax(deg_flat[sub_in] - 0.1 * score_flat[sub_in]))])

        # Pick v_out from low-degree empty vertices
        live_out = out_low[(cur_flat[out_low] == 0) & (deg_flat[out_low] <= 2)]
        if len(live_out) == 0:
            continue
        if len(live_out) > 128:
            sub_out = live_out[rng.choice(len(live_out), size=128, replace=False)]
        else:
            sub_out = live_out

        sub_coords = (sub_out[:, None] // strides[None, :]) % 7
        sl_cost = np.zeros(len(sub_out), dtype=np.float64)
        for ax in range(d):
            sl_cost += (slice_sums[ax][sub_coords[:, ax]] - target_sl) / max(target_sl, 1.0)
        cand_rank = -10.0 * deg_flat[sub_out] - 0.35 * sl_cost + 0.1 * score_flat[sub_out]
        v_out = int(sub_out[int(np.argmax(cand_rank))])

        v_in_nbrs = get_nbr_flat(v_in, g)
        are_nbrs = bool(np.any(v_in_nbrs == v_out))
        deg_out_after = int(deg_flat[v_out]) - (1 if are_nbrs else 0)
        delta_e = deg_out_after - int(deg_flat[v_in])

        c_in = np.unravel_index(v_in, g["shape"])
        c_out = np.unravel_index(v_out, g["shape"])
        sl_delta = 0.0
        for ax in range(d):
            if c_in[ax] != c_out[ax]:
                s1 = slice_sums[ax][c_in[ax]] - target_sl
                s2 = slice_sums[ax][c_out[ax]] - target_sl
                sl_delta += ((s1 - 1) ** 2 + (s2 + 1) ** 2 - s1 ** 2 - s2 ** 2) / max(target_sl ** 2, 1.0)

        cost = delta_e + 0.15 * sl_delta
        if cost <= 0 or rng.random() < math.exp(-cost / temp):
            cur_flat[v_in] = 0
            deg_flat[v_in_nbrs] -= 1
            cur_flat[v_out] = 1
            deg_flat[get_nbr_flat(v_out, g)] += 1
            edges += delta_e
            for ax in range(d):
                slice_sums[ax][c_in[ax]] -= 1
                slice_sums[ax][c_out[ax]] += 1
            if edges < best_edges:
                best_edges = edges
                best = cur.copy()

    edges_chk, _ = count_edges_and_deg(best, d)
    return best, edges_chk


def expand_and_min_edge_sa(
    base01: np.ndarray, score: np.ndarray | None, g: dict, target_m: int, rng: np.random.Generator, sa_swaps: int = 3500
) -> tuple[np.ndarray, int]:
    """
    Start from a 0-edge packing base01 (size <= target_m), greedily insert minimum-degree
    empty vertices up to target_m, then run min_edge_sa_m_fixed!
    """
    d = g["d"]
    cur = base01.astype(np.int32).copy()
    cur_flat = cur.ravel()
    edges, deg = count_edges_and_deg(cur, d)
    deg_flat = deg.ravel()
    cur_sz = int(np.sum(cur_flat))
    target_sl = target_m / 7.0
    slice_sums = [
        np.sum(cur, axis=tuple(i for i in range(d) if i != ax)).astype(np.int32)
        for ax in range(d)
    ]
    strides = g["powers"]
    score_flat = score.ravel() if score is not None else np.zeros_like(cur_flat, dtype=np.float64)

    while cur_sz < target_m:
        empties = np.flatnonzero(cur_flat == 0)
        d_emp = deg_flat[empties]
        min_d = int(np.min(d_emp))
        cands = empties[d_emp == min_d]
        if len(cands) > 256:
            cands = cands[rng.choice(len(cands), size=256, replace=False)]
        coords = (cands[:, None] // strides[None, :]) % 7
        sl_pen = np.zeros(len(cands), dtype=np.float64)
        for ax in range(d):
            sl_pen += slice_sums[ax][coords[:, ax]] / max(target_sl, 1.0)
        v = int(cands[int(np.argmax(score_flat[cands] - 0.15 * sl_pen + 1e-4 * rng.random(len(cands))))])
        cur_flat[v] = 1
        deg_flat[get_nbr_flat(v, g)] += 1
        c_v = np.unravel_index(v, g["shape"])
        for ax in range(d):
            slice_sums[ax][c_v[ax]] += 1
        cur_sz += 1

    return min_edge_sa_m_fixed(cur, score, g, rng, n_swaps=sa_swaps)


def iso_0edge_slice_sa(
    init01: np.ndarray, g: dict, rng: np.random.Generator, n_steps: int = 15000
) -> tuple[np.ndarray, int]:
    """
    Zero-edge (1,1)+(1,2) SA maximizing |I| while actively flattening 1D slice counts
    on equal-size moves so maxF/M drops below 0.50!
    """
    d = g["d"]
    cur = init01.astype(np.int32).copy()
    cur_flat = cur.ravel()
    edges, deg = count_edges_and_deg(cur, d)
    assert edges == 0
    deg_flat = deg.ravel()
    strides = g["powers"]

    while True:
        av = np.flatnonzero((cur_flat == 0) & (deg_flat == 0))
        if len(av) == 0:
            break
        w = int(av[int(rng.integers(len(av)))])
        cur_flat[w] = 1
        deg_flat[get_nbr_flat(w, g)] += 1

    cur_sz = int(np.sum(cur_flat))
    slice_sums = [
        np.sum(cur, axis=tuple(i for i in range(d) if i != ax)).astype(np.int32)
        for ax in range(d)
    ]
    def sl_var(sls, m_val):
        t = m_val / 7.0
        return sum(float(np.sum((s - t) ** 2)) for s in sls) / max(t ** 2, 1.0)

    cur_slv = sl_var(slice_sums, cur_sz)
    best = cur.copy()
    best_sz = cur_sz
    best_slv = cur_slv

    c1_pool = np.flatnonzero((cur_flat == 0) & (deg_flat == 1))
    c2_pool = np.flatnonzero((cur_flat == 0) & (deg_flat == 2))

    for step in range(n_steps):
        if step % 250 == 0 or len(c1_pool) == 0:
            c1_pool = np.flatnonzero((cur_flat == 0) & (deg_flat == 1))
            c2_pool = np.flatnonzero((cur_flat == 0) & (deg_flat == 2))
        if len(c1_pool) == 0 and len(c2_pool) == 0:
            break

        frac = step / max(n_steps - 1, 1)
        temp = 0.35 * ((0.03 / 0.35) ** frac)

        if len(c1_pool) > 0 and (rng.random() < 0.80 or len(c2_pool) == 0):
            u = int(c1_pool[int(rng.integers(len(c1_pool)))])
            if cur_flat[u] != 0 or deg_flat[u] != 1:
                continue
            u_nbrs = get_nbr_flat(u, g)
            v = int(u_nbrs[cur_flat[u_nbrs] == 1][0])

            # Check slice balance improvement for (1,1) swap
            cu = (u // strides) % 7
            cv = (v // strides) % 7
            dsl = 0.0
            t = cur_sz / 7.0
            for ax in range(d):
                if cu[ax] != cv[ax]:
                    s_u = slice_sums[ax][cu[ax]] - t
                    s_v = slice_sums[ax][cv[ax]] - t
                    dsl += ((s_u + 1) ** 2 + (s_v - 1) ** 2 - s_u ** 2 - s_v ** 2) / max(t ** 2, 1.0)

            cur_flat[v] = 0
            v_nbrs = get_nbr_flat(v, g)
            deg_flat[v_nbrs] -= 1
            cur_flat[u] = 1
            deg_flat[u_nbrs] += 1

            freed = v_nbrs[(cur_flat[v_nbrs] == 0) & (deg_flat[v_nbrs] == 0)]
            added = []
            for w in freed:
                if cur_flat[w] == 0 and deg_flat[w] == 0:
                    cur_flat[w] = 1
                    deg_flat[get_nbr_flat(int(w), g)] += 1
                    added.append(int(w))

            if len(added) > 0 or dsl <= 0.05 or rng.random() < 0.15:
                cur_sz += len(added)
                for ax in range(d):
                    slice_sums[ax][cv[ax]] -= 1
                    slice_sums[ax][cu[ax]] += 1
                    for w in added:
                        slice_sums[ax][int((w // strides[ax]) % 7)] += 1
                cur_slv = sl_var(slice_sums, cur_sz)
                if cur_sz > best_sz or (cur_sz == best_sz and cur_slv < best_slv):
                    best_sz = cur_sz
                    best_slv = cur_slv
                    best = cur.copy()
            else:
                for w in added:
                    cur_flat[w] = 0
                    deg_flat[get_nbr_flat(w, g)] -= 1
                cur_flat[u] = 0
                deg_flat[u_nbrs] -= 1
                cur_flat[v] = 1
                deg_flat[v_nbrs] += 1
        else:
            u = int(c2_pool[int(rng.integers(len(c2_pool)))])
            if cur_flat[u] != 0 or deg_flat[u] != 2:
                continue
            u_nbrs = get_nbr_flat(u, g)
            vs = u_nbrs[cur_flat[u_nbrs] == 1]
            if len(vs) != 2:
                continue
            v1, v2 = int(vs[0]), int(vs[1])
            cur_flat[v1] = 0
            v1_nbrs = get_nbr_flat(v1, g)
            deg_flat[v1_nbrs] -= 1
            cur_flat[v2] = 0
            v2_nbrs = get_nbr_flat(v2, g)
            deg_flat[v2_nbrs] -= 1
            cur_flat[u] = 1
            deg_flat[u_nbrs] += 1
            cand_freed = np.unique(np.concatenate([
                v1_nbrs[(cur_flat[v1_nbrs] == 0) & (deg_flat[v1_nbrs] == 0)],
                v2_nbrs[(cur_flat[v2_nbrs] == 0) & (deg_flat[v2_nbrs] == 0)],
            ]))
            added = []
            for w in cand_freed:
                if cur_flat[w] == 0 and deg_flat[w] == 0:
                    cur_flat[w] = 1
                    deg_flat[get_nbr_flat(int(w), g)] += 1
                    added.append(int(w))
            delta = 1 + len(added) - 2
            if delta >= 0 or rng.random() < math.exp(delta / temp):
                cur_sz += delta
                for x_rm in (v1, v2):
                    cx = (x_rm // strides) % 7
                    for ax in range(d):
                        slice_sums[ax][cx[ax]] -= 1
                for x_ad in [u] + added:
                    cx = (x_ad // strides) % 7
                    for ax in range(d):
                        slice_sums[ax][cx[ax]] += 1
                cur_slv = sl_var(slice_sums, cur_sz)
                if cur_sz > best_sz or (cur_sz == best_sz and cur_slv < best_slv):
                    best_sz = cur_sz
                    best_slv = cur_slv
                    best = cur.copy()
            else:
                for w in added:
                    cur_flat[w] = 0
                    deg_flat[get_nbr_flat(w, g)] -= 1
                cur_flat[u] = 0
                deg_flat[u_nbrs] -= 1
                cur_flat[v1] = 1
                deg_flat[v1_nbrs] += 1
                cur_flat[v2] = 1
                deg_flat[v2_nbrs] += 1

    e_chk, _ = count_edges_and_deg(best, d)
    assert e_chk == 0
    return best, best_sz


def greedy_purify_and_refill(score: np.ndarray, g: dict, target_k: int, rng: np.random.Generator) -> tuple[np.ndarray, int]:
    d = g["d"]
    flat = score.ravel()
    idx = np.argpartition(flat, -target_k)[-target_k:]
    cur = np.zeros(g["shape"], dtype=np.int32)
    cur_flat = cur.ravel()
    cur_flat[idx] = 1
    edges, deg = count_edges_and_deg(cur, d)
    deg_flat = deg.ravel()

    while edges > 40:
        in_coords = np.flatnonzero(cur_flat == 1)
        conf = deg_flat[in_coords]
        max_c = int(np.max(conf))
        cand = in_coords[conf == max_c]
        if len(cand) > 2 and max_c >= 2:
            drop_n = max(1, min(len(cand) // 2, edges // max_c))
            if drop_n > 1:
                worst = cand[np.argpartition(flat[cand], drop_n - 1)[:drop_n]]
                cur_flat[worst] = 0
                edges, deg = count_edges_and_deg(cur, d)
                deg_flat = deg.ravel()
                continue
        worst_v = int(cand[int(np.argmin(flat[cand]))])
        edges -= int(deg_flat[worst_v])
        cur_flat[worst_v] = 0
        deg_flat[get_nbr_flat(worst_v, g)] -= 1

    while edges > 0:
        in_coords = np.flatnonzero(cur_flat == 1)
        conf = deg_flat[in_coords]
        max_c = int(np.max(conf))
        cand = in_coords[conf == max_c]
        worst_v = int(cand[int(np.argmin(flat[cand]))])
        edges -= int(deg_flat[worst_v])
        cur_flat[worst_v] = 0
        deg_flat[get_nbr_flat(worst_v, g)] -= 1

    while True:
        avail = np.flatnonzero((cur_flat == 0) & (deg_flat == 0))
        if len(avail) == 0:
            break
        v = int(avail[int(np.argmax(flat[avail] + 1e-4 * rng.random(len(avail))))])
        cur_flat[v] = 1
        deg_flat[get_nbr_flat(v, g)] += 1

    return cur, int(np.sum(cur_flat))


def build_blended_drifted_lift(pts_prev: np.ndarray, d: int, rng: np.random.Generator) -> np.ndarray:
    """
    Cycle 2 drifted lift with softer {0,2,4}/{1,3,5,6} contrast (0.65 / 0.35) AND diagonal shift,
    avoiding inter-slice 367 collisions while reducing {0,2,4} bias.
    """
    base = np.zeros((7,) * (d - 1), dtype=np.float64)
    base[tuple(pts_prev.T)] = 1.0
    out = np.zeros((7,) * d, dtype=np.float64)
    drift = rng.integers(1, 7, size=d - 1)
    target_ax = int(rng.integers(d))
    for s in range(7):
        sl = base.copy()
        for ax in range(d - 1):
            sl = np.roll(sl, int((s * drift[ax]) % 7), axis=ax)
        if s % 2 == 1 and d - 1 >= 2:
            sl = np.swapaxes(sl, 0, s % (d - 1))
        w = 0.65 if s in (0, 2, 4) else 0.35
        idx = [slice(None)] * d
        idx[target_ax] = s
        out[tuple(idx)] = w * sl + 0.06 * rng.random(base.shape)
    return out


def build_twisted_bundle_d8(pts_a: np.ndarray, pts_b: np.ndarray, g8: dict, rng: np.random.Generator, n_trials: int = 8) -> np.ndarray:
    da, db = pts_a.shape[1], pts_b.shape[1]
    assert da + db == 8
    na, nb = len(pts_a), len(pts_b)
    best_grid = None
    best_score = 1e9
    perms3 = [[0, 1, 2], [1, 2, 0], [2, 0, 1], [0, 2, 1], [2, 1, 0], [1, 0, 2]]
    for _ in range(n_trials):
        all_pts = []
        for i in range(na):
            b_mod = pts_b.copy()
            p = perms3[int(rng.integers(len(perms3)))] if db == 3 else rng.permutation(db)
            b_mod = b_mod[:, p]
            flips = rng.choice([-1, 1], size=db)
            shifts = rng.integers(0, 7, size=db)
            b_mod = (b_mod * flips[None, :] + shifts[None, :]) % 7
            blk = np.empty((nb, 8), dtype=np.int64)
            blk[:, :da] = pts_a[i][None, :]
            blk[:, da:] = b_mod
            all_pts.append(blk)
        cur = np.zeros((7,) * 8, dtype=np.int32)
        cur[tuple(np.vstack(all_pts).T)] = 1
        m = eval_set_metrics(cur, g8)
        assert m["edges"] == 0
        sc = m["maxF_over_M"] + 0.0001 * m["ov2_max"]
        if sc < best_score:
            best_score = sc
            best_grid = cur
    return best_grid


def build_c7_3_33(rng: np.random.Generator) -> np.ndarray:
    g3 = build_grids(3)
    axes = (1, 2, 3)
    for trial in range(10):
        r = np.random.default_rng(3300 + trial)
        x = proj_capped_simplex_batch(r.uniform(0.0, 0.25, size=(4, 7, 7, 7)), 33.0)
        for _ in range(40):
            hx = np.fft.rfftn(x, axes=axes)
            ax_f = np.fft.irfftn(hx * g3["adj_r"][None, ...], s=(7, 7, 7), axes=axes)
            x = proj_capped_simplex_batch(x - 0.08 * (ax_f + 0.3 * (1.0 - 2.0 * x)), 33.0)
        for b in range(4):
            pur, psz = greedy_purify_and_refill(x[b], g3, 33, r)
            if psz < 33:
                pur, psz = iso_0edge_slice_sa(pur, g3, r, n_steps=5000)
            if psz == 33:
                return np.argwhere(pur > 0.5)
    raise RuntimeError("Failed to construct 33-pt set in C_7^3")


def run_gentle_sym_spectral(
    g: dict, init_batch: np.ndarray, m_target: int,
    max_ac_ratio: float = 0.47, e_lov_cap: float = 0.22,
    n_steps: int = 80, repair_swaps: int = 2500, seed: int = 900
) -> tuple[np.ndarray, dict, np.ndarray]:
    """
    Gentle symmetric spectral continuation: caps |hat_x|_ac <= 0.47 M, nudges 1D slice sums
    toward M/7 without killing ov2 or 2D+ waves, then runs M-fixed min-edge SA!
    """
    d = g["d"]
    batch = init_batch.shape[0]
    axes = tuple(range(1, d + 1))
    hat_b_r = g["hat_b_r"]
    adj_r = g["adj_r"]
    phi_r = g["phi_r"]
    c0_r = g["c0_r"]
    mult_r = g["mult_r"]
    ac_mask = np.ones_like(phi_r, dtype=bool)
    ac_mask[(0,) * d] = False
    phi_mult_ac = phi_r * mult_r * ac_mask
    crystal_1d_mask = (c0_r == (d - 1)) & ac_mask
    peak_cap = max_ac_ratio * m_target
    cap_lov_pow = e_lov_cap * (m_target ** 2)
    target_slice = m_target / 7.0

    rng = np.random.default_rng(seed)
    x = proj_capped_simplex_batch(init_batch.copy(), float(m_target))
    m_adam = np.zeros_like(x)
    v_adam = np.zeros_like(x)
    beta1, beta2, eps = 0.9, 0.999, 1e-8

    best_rep = None
    best_rep_met = None
    best_sc = -1e9
    best_x = x[0].copy()

    for step in range(1, n_steps + 1):
        frac = step / n_steps
        w_bin = 0.05 + 0.55 * (frac ** 1.4)
        w_box = 0.35 / (2 ** d)

        hx = np.fft.rfftn(x, axes=axes)
        ax_fld = np.fft.irfftn(hx * adj_r[None, ...], s=g["shape"], axes=axes)
        hs = hx * hat_b_r[None, ...]
        s_fld = np.fft.irfftn(hs, s=g["shape"], axes=axes)
        bt_s = np.fft.irfftn(hs * np.conj(hat_b_r)[None, ...], s=g["shape"], axes=axes)

        s_over = np.maximum(0.0, s_fld - 1.0)
        g_box = np.fft.irfftn(np.fft.rfftn(s_over, axes=axes) * np.conj(hat_b_r)[None, ...], s=g["shape"], axes=axes)

        bts_def = np.minimum(0.0, bt_s - 5.0)
        g_bts = np.fft.irfftn(
            np.fft.rfftn(bts_def, axes=axes) * (hat_b_r * np.conj(hat_b_r))[None, ...],
            s=g["shape"], axes=axes
        ) / (4 ** d)

        p_lov = np.sum((np.abs(hx) ** 2) * phi_mult_ac[None, ...], axis=axes)
        exc = np.maximum(0.0, p_lov - cap_lov_pow) / max(m_target ** 2, 1.0)
        g_lov = np.fft.irfftn(
            25.0 * exc.reshape((batch,) + (1,) * d) * phi_r[None, ...] * hx * ac_mask[None, ...],
            s=g["shape"], axes=axes
        )

        # Gentle Fourier peak cap + 1D slice balance gradient
        mags = np.abs(hx)
        over_pk = np.maximum(0.0, mags - peak_cap) * ac_mask[None, ...]
        g_pk_h = np.where(over_pk > 0, (over_pk / np.maximum(mags, 1e-12)) * hx, 0.0)
        g_crys_h = np.where(crystal_1d_mask[None, ...], hx, 0.0)
        g_pk = np.fft.irfftn(8.0 * g_pk_h + 1.5 * g_crys_h, s=g["shape"], axes=axes) / max(m_target, 1.0)

        g_slice = np.zeros_like(x)
        for ax_idx in range(1, d + 1):
            red_axes = tuple(i for i in range(1, d + 1) if i != ax_idx)
            sl_sum = np.sum(x, axis=red_axes, keepdims=True)
            g_slice += (0.35 / max(m_target, 1.0)) * (sl_sum - target_slice)

        g_bin = w_bin * (1.0 - 2.0 * x)
        grad = ax_fld + w_box * g_box + 2.0 * g_bts + g_lov + g_pk + g_slice + g_bin

        m_adam = beta1 * m_adam + (1 - beta1) * grad
        v_adam = beta2 * v_adam + (1 - beta2) * (grad ** 2)
        m_hat = m_adam / (1 - beta1 ** step)
        v_hat = v_adam / (1 - beta2 ** step)
        x = proj_capped_simplex_batch(x - 0.045 * m_hat / (np.sqrt(v_hat) + eps), float(m_target))

        if step >= max(1, n_steps // 2) and (step % max(1, n_steps // 2) == 0 or step == n_steps):
            cand01 = topk_binary_batch(x, m_target)
            for b in range(batch):
                rep_b, _ = min_edge_sa_m_fixed(cand01[b], x[b], g, rng, n_swaps=repair_swaps)
                met_b = eval_set_metrics(rep_b, g)
                sc = -met_b["edges"] - 120.0 * max(0.0, met_b["maxF_over_M"] - 0.50) - 2.0 * max(0, 5 - met_b["min_BdTS"])
                if sc > best_sc:
                    best_sc = sc
                    best_rep = rep_b
                    best_rep_met = met_b
                    best_x = x[b].copy()

    return best_rep, best_rep_met, best_x


def pts_to_grid(pts: np.ndarray, g: dict) -> np.ndarray:
    grid = np.zeros(g["shape"], dtype=np.int32)
    grid[tuple(pts.T)] = 1
    return grid


def main():
    t0 = time.time()
    rng = np.random.default_rng(2026032)

    g6 = build_grids(6)
    g7 = build_grids(7)
    g8 = build_grids(8)

    # 1. Load & audit GPU packs
    gpu_c2 = {}
    for fname, d_pack, g_pack, m_floor in [
        ("c2_out_d6_best.bin", 6, g6, 1100),
        ("c2_out_d6_iso.bin", 6, g6, 990),
        ("c2_out_d7_best.bin", 7, g7, 3580),
        ("c2_out_d7_iso.bin", 7, g7, 3550),
    ]:
        packs = read_bin_pack_all(GPU_DIR / fname, d_pack)
        best_iso_m, best_non5_pts, m0 = None, packs[0], None
        for idx, pk in enumerate(packs):
            met = eval_set_metrics(pts_to_grid(pk, g_pack), g_pack)
            if idx == 0:
                m0 = met
            if met["M"] >= m_floor and (best_iso_m is None or met["maxF_over_M"] < best_iso_m["maxF_over_M"]):
                best_iso_m = met
                best_non5_pts = pk
        gpu_c2[fname] = {"n_packs": len(packs), "pack0": m0, "most_iso_dense": best_iso_m,
                         "pack0_pts": packs[0], "iso_pts": best_non5_pts}

    pts3 = build_c7_3_33(rng)
    pts4 = np.loadtxt(SEEDS_DIR / "seed_d4_108.txt", dtype=np.int64)
    pts5 = np.loadtxt(SEEDS_DIR / "seed_d5_367.txt", dtype=np.int64)
    g6_iso0 = pts_to_grid(gpu_c2["c2_out_d6_best.bin"]["iso_pts"], g6)    # 1102
    g6_p0 = pts_to_grid(gpu_c2["c2_out_d6_best.bin"]["pack0_pts"], g6)    # 1109
    g7_iso0 = pts_to_grid(gpu_c2["c2_out_d7_iso.bin"]["pack0_pts"], g7)   # 3633
    g7_b_iso = pts_to_grid(gpu_c2["c2_out_d7_best.bin"]["iso_pts"], g7)   # 3588
    g7_p0 = pts_to_grid(gpu_c2["c2_out_d7_best.bin"]["pack0_pts"], g7)    # 3670

    out = {"gpu_c2_audit": {k: {kk: vv for kk, vv in v.items() if not kk.endswith("_pts")} for k, v in gpu_c2.items()},
           "d6": [], "d7": [], "d8": []}

    # --- d = 6 ---
    print("=== CYCLE 3 LB v2: d = 6 ===", flush=True)
    # Path A: Flatten 0-edge 1109 & 1102 to maxF/M <= 0.50 -> expand to M=1115 with <10 edges!
    pol6_a, sz6_a = iso_0edge_slice_sa(g6_p0, g6, rng, n_steps=35000)
    pol6_b, sz6_b = iso_0edge_slice_sa(g6_iso0, g6, rng, n_steps=35000)
    best_pol6 = pol6_a if sz6_a >= sz6_b else pol6_b
    met_pol6 = eval_set_metrics(best_pol6, g6)
    exp6, e6 = expand_and_min_edge_sa(best_pol6, None, g6, target_m=1115, rng=rng, sa_swaps=5000)
    met_exp6 = eval_set_metrics(exp6, g6)
    print(f"  [d6 Iso-SA + Expand M=1115] raw={met_exp6} | pur0={met_pol6}", flush=True)
    out["d6"].append({
        "tag": "d6_iso_sa_expand_M1115",
        "d": 6, "M_target": 1115,
        "raw_repaired_metrics": met_exp6,
        "purified_metrics": met_pol6,
        "raw_pts": np.argwhere(exp6 > 0.5).tolist(),
        "purified_pts": np.argwhere(best_pol6 > 0.5).tolist(),
    })

    # Path B: Pure d=5->6 gentle spectral continuation at M=1115 (no d=6 leakage)
    init6_pure = np.stack([build_blended_drifted_lift(pts5, 6, rng) for _ in range(4)])
    spec6_raw, spec6_met, spec6_x = run_gentle_sym_spectral(
        g6, init6_pure, m_target=1115, max_ac_ratio=0.47, n_steps=90, repair_swaps=4500, seed=621
    )
    pur6_s, _ = greedy_purify_and_refill(spec6_x, g6, 1115, rng)
    pol6_s, _ = iso_0edge_slice_sa(pur6_s, g6, rng, n_steps=40000)
    met_pol6_s = eval_set_metrics(pol6_s, g6)
    print(f"  [d6 Pure d5->6 SymSpectral M=1115] raw={spec6_met} | pur0={met_pol6_s}", flush=True)
    out["d6"].append({
        "tag": "d6_pure_sym_spectral_M1115",
        "d": 6, "M_target": 1115,
        "raw_repaired_metrics": spec6_met,
        "purified_metrics": met_pol6_s,
        "raw_pts": np.argwhere(spec6_raw > 0.5).tolist(),
        "purified_pts": np.argwhere(pol6_s > 0.5).tolist(),
    })

    # --- d = 7 ---
    print("\n=== CYCLE 3 LB v2: d = 7 ===", flush=True)
    pol7_a, sz7_a = iso_0edge_slice_sa(g7_iso0, g7, rng, n_steps=25000)
    pol7_b, sz7_b = iso_0edge_slice_sa(g7_b_iso, g7, rng, n_steps=25000)
    pol7_c, sz7_c = iso_0edge_slice_sa(g7_p0, g7, rng, n_steps=25000)
    best_pol7 = max([(sz7_a, pol7_a), (sz7_b, pol7_b), (sz7_c, pol7_c)], key=lambda t: t[0])[1]
    met_pol7 = eval_set_metrics(best_pol7, g7)
    exp7, _ = expand_and_min_edge_sa(best_pol7, None, g7, target_m=3700, rng=rng, sa_swaps=5000)
    met_exp7 = eval_set_metrics(exp7, g7)
    print(f"  [d7 Iso-SA + Expand M=3700] raw={met_exp7} | pur0={met_pol7}", flush=True)
    out["d7"].append({
        "tag": "d7_iso_sa_expand_M3700",
        "d": 7, "M_target": 3700,
        "raw_repaired_metrics": met_exp7,
        "purified_metrics": met_pol7,
        "raw_pts": np.argwhere(exp7 > 0.5).tolist(),
        "purified_pts": np.argwhere(best_pol7 > 0.5).tolist(),
    })

    # Also pure d6->d7 gentle spectral lift from 1102_iso
    pts6_iso_arr = np.argwhere(best_pol6 > 0.5)
    init7_pure = np.stack([build_blended_drifted_lift(pts6_iso_arr, 7, rng) for _ in range(2)])
    spec7_raw, spec7_met, spec7_x = run_gentle_sym_spectral(
        g7, init7_pure, m_target=3700, max_ac_ratio=0.47, n_steps=60, repair_swaps=5000, seed=721
    )
    pur7_s, _ = greedy_purify_and_refill(spec7_x, g7, 3700, rng)
    pol7_s, _ = iso_0edge_slice_sa(pur7_s, g7, rng, n_steps=20000)
    met_pol7_s = eval_set_metrics(pol7_s, g7)
    print(f"  [d7 Pure d6->7 SymSpectral M=3700] raw={spec7_met} | pur0={met_pol7_s}", flush=True)
    out["d7"].append({
        "tag": "d7_pure_sym_spectral_M3700",
        "d": 7, "M_target": 3700,
        "raw_repaired_metrics": spec7_met,
        "purified_metrics": met_pol7_s,
        "raw_pts": np.argwhere(spec7_raw > 0.5).tolist(),
        "purified_pts": np.argwhere(pol7_s > 0.5).tolist(),
    })

    # --- d = 8 ---
    print("\n=== CYCLE 3 LB v2: d = 8 ===", flush=True)
    tw_11664 = build_twisted_bundle_d8(pts4, pts4, g8, rng, n_trials=6)
    tw_12111 = build_twisted_bundle_d8(pts5, pts3, g8, rng, n_trials=6)
    pol8_tw, _ = iso_0edge_slice_sa(tw_12111, g8, rng, n_steps=8000)
    met_pol8_tw = eval_set_metrics(pol8_tw, g8)
    exp8_tw, _ = expand_and_min_edge_sa(pol8_tw, None, g8, target_m=12135, rng=rng, sa_swaps=2500)
    met_exp8_tw = eval_set_metrics(exp8_tw, g8)
    print(f"  [d8 Twisted 367x33 Iso-SA + Expand M=12135] raw={met_exp8_tw} | pur0={met_pol8_tw}", flush=True)
    out["d8"].append({
        "tag": "d8_twisted_367x33_iso_M12135",
        "d": 8, "M_target": 12135,
        "raw_repaired_metrics": met_exp8_tw,
        "purified_metrics": met_pol8_tw,
        "raw_pts": np.argwhere(exp8_tw > 0.5).tolist(),
        "purified_pts": np.argwhere(pol8_tw > 0.5).tolist(),
    })

    # Gentle spectral M=12135 seeded from lifted 3633_iso + blended 3670
    pts7_iso_arr = np.argwhere(best_pol7 > 0.5)
    init8_sym = np.stack([
        build_blended_drifted_lift(pts7_iso_arr, 8, rng),
        0.50 * pol8_tw.astype(np.float64) + 0.50 * build_blended_drifted_lift(pts7_iso_arr, 8, rng),
    ])
    spec8_raw, spec8_met, spec8_x = run_gentle_sym_spectral(
        g8, init8_sym, m_target=12135, max_ac_ratio=0.47, n_steps=20, repair_swaps=2500, seed=821
    )
    pur8_s, _ = greedy_purify_and_refill(spec8_x, g8, 12135, rng)
    pol8_s, _ = iso_0edge_slice_sa(pur8_s, g8, rng, n_steps=5000)
    met_pol8_s = eval_set_metrics(pol8_s, g8)
    print(f"  [d8 SymSpectral M=12135] raw={spec8_met} | pur0={met_pol8_s}", flush=True)
    out["d8"].append({
        "tag": "d8_sym_spectral_M12135",
        "d": 8, "M_target": 12135,
        "raw_repaired_metrics": spec8_met,
        "purified_metrics": met_pol8_s,
        "raw_pts": np.argwhere(spec8_raw > 0.5).tolist(),
        "purified_pts": np.argwhere(pol8_s > 0.5).tolist(),
    })

    out_path = HANDOFF_DIR / "phase_c3_seeds.json"
    out_path.write_text(json.dumps(out))
    print(f"\nSaved {out_path} in {time.time() - t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
