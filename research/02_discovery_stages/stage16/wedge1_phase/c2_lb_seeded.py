"""
Cycle 2 LB Mutation: Seeded Spectral Continuation (108/367/1107/1109/3670/3686) -> d = 6, 7, 8.
Uses:
  - Cross-dimension mod-7 drifting spectral lifts (d=5->6, d=6->7, d=7->8) + direct non-baseR5 continuation
  - Capped-Simplex spectral phase retrieval enforcing E_Lov <= 0.22, maxF/M <= 0.55,
    B_d^T S >= 5 anti-empty-void barrier, and anti-Period-2 (1,3,3,3) damping
  - Fast O(3^d) CPU SA (1,1)+(1,2)+(2,1) polish -> verified 0-edge sets & low-defect dense sets.
Exports shared_handoffs/phase_c2_seeds.json for @brick-forge.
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

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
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


def read_bin_pack_first(path: Path, d: int) -> np.ndarray:
    data = path.read_bytes()
    n = struct.unpack_from("<i", data, 0)[0]
    assert n >= 1
    l = struct.unpack_from("<i", data, 4)[0]
    ids = np.array(struct.unpack_from(f"<{l}i", data, 8), dtype=np.int64)
    pts = np.empty((l, d), dtype=np.int64)
    for k in range(d - 1, -1, -1):
        pts[:, k] = ids % 7
        ids //= 7
    return pts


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


def fast_cpu_sa_polish(init_cur: np.ndarray, g: dict, rng: np.random.Generator,
                       n_steps: int = 35000, t_start: float = 0.42, t_end: float = 0.04) -> tuple[np.ndarray, int]:
    d = g["d"]
    cur = init_cur.copy().astype(np.int32)
    cur_flat = cur.ravel()
    edges, deg = count_edges_and_deg(cur, d)
    assert edges == 0
    deg_flat = deg.ravel()

    while True:
        avail0 = np.flatnonzero((cur_flat == 0) & (deg_flat == 0))
        if len(avail0) == 0:
            break
        v = int(avail0[int(rng.integers(len(avail0)))])
        cur_flat[v] = 1
        deg_flat[get_nbr_flat(v, g)] += 1

    cur_sz = int(np.sum(cur_flat))
    best = cur.copy()
    best_sz = cur_sz
    c1_pool = np.flatnonzero((cur_flat == 0) & (deg_flat == 1))
    c2_pool = np.flatnonzero((cur_flat == 0) & (deg_flat == 2))

    for step in range(n_steps):
        if step % 200 == 0 or len(c1_pool) == 0:
            c1_pool = np.flatnonzero((cur_flat == 0) & (deg_flat == 1))
            c2_pool = np.flatnonzero((cur_flat == 0) & (deg_flat == 2))
        if len(c1_pool) == 0 and len(c2_pool) == 0:
            break

        frac = step / max(n_steps - 1, 1)
        temp = t_start * ((t_end / t_start) ** frac)

        if len(c1_pool) > 0 and (rng.random() < 0.85 or len(c2_pool) == 0):
            u = int(c1_pool[int(rng.integers(len(c1_pool)))])
            if cur_flat[u] != 0 or deg_flat[u] != 1:
                continue
            u_nbrs = get_nbr_flat(u, g)
            v = int(u_nbrs[cur_flat[u_nbrs] == 1][0])
            cur_flat[v] = 0
            v_nbrs = get_nbr_flat(v, g)
            deg_flat[v_nbrs] -= 1
            cur_flat[u] = 1
            deg_flat[u_nbrs] += 1
            freed = v_nbrs[(cur_flat[v_nbrs] == 0) & (deg_flat[v_nbrs] == 0)]
            if len(freed) > 0:
                for w in freed:
                    if cur_flat[w] == 0 and deg_flat[w] == 0:
                        cur_flat[w] = 1
                        deg_flat[get_nbr_flat(int(w), g)] += 1
                        cur_sz += 1
                if cur_sz > best_sz:
                    best_sz = cur_sz
                    best = cur.copy()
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
            added_list = []
            for w in cand_freed:
                if cur_flat[w] == 0 and deg_flat[w] == 0:
                    cur_flat[w] = 1
                    deg_flat[get_nbr_flat(int(w), g)] += 1
                    added_list.append(int(w))
            delta = 1 + len(added_list) - 2
            if delta >= 0 or rng.random() < math.exp(delta / temp):
                cur_sz += delta
                if cur_sz > best_sz:
                    best_sz = cur_sz
                    best = cur.copy()
            else:
                for w in added_list:
                    cur_flat[w] = 0
                    deg_flat[get_nbr_flat(w, g)] -= 1
                cur_flat[u] = 0
                deg_flat[u_nbrs] -= 1
                cur_flat[v1] = 1
                deg_flat[v1_nbrs] += 1
                cur_flat[v2] = 1
                deg_flat[v2_nbrs] += 1

    best_flat = best.ravel()
    edges_f, deg_f = count_edges_and_deg(best, d)
    assert edges_f == 0
    deg_f_flat = deg_f.ravel()
    while True:
        av = np.flatnonzero((best_flat == 0) & (deg_f_flat == 0))
        if len(av) == 0:
            break
        w = int(av[0])
        best_flat[w] = 1
        deg_f_flat[get_nbr_flat(w, g)] += 1
    edges_chk, _ = count_edges_and_deg(best, d)
    assert edges_chk == 0
    return best, int(np.sum(best_flat))


def build_drifted_lift(pts_prev: np.ndarray, d: int, rng: np.random.Generator,
                       drift_vec: np.ndarray | None = None, perm_axes: bool = True) -> np.ndarray:
    """
    Lift a (d-1)-dim seed into d-dim using mod-7 drifting shifts across slices x_d in {0, 2, 4}
    plus soft weight on {1, 3, 5, 6}, breaking static Period-1 / Period-2 alignment!
    """
    base_grid = np.zeros((7,) * (d - 1), dtype=np.float64)
    base_grid[tuple(pts_prev.T)] = 1.0
    out = np.zeros((7,) * d, dtype=np.float64)
    if drift_vec is None:
        drift_vec = rng.integers(0, 7, size=d - 1)

    for s in range(7):
        sl = base_grid.copy()
        if s > 0:
            for ax in range(d - 1):
                sl = np.roll(sl, int((s * drift_vec[ax]) % 7), axis=ax)
            if perm_axes and (s % 2 == 1):
                sl = np.swapaxes(sl, 0, (s % (d - 1)))
        if s in (0, 2, 4):
            out[..., s] = 0.85 * sl + 0.05 * rng.random(base_grid.shape)
        else:
            out[..., s] = 0.25 * sl + 0.05 * rng.random(base_grid.shape)
    return out


def build_shattered_seed(pts: np.ndarray, d: int, rng: np.random.Generator, perturb: float = 0.30) -> np.ndarray:
    """Start from a d-dim seed, shatter fraction `perturb` via mod-7 slice shifts + spectral noise."""
    grid = np.zeros((7,) * d, dtype=np.float64)
    grid[tuple(pts.T)] = 1.0
    # Mod-7 cyclic rotation on 2/7 slices along a random axis
    ax = int(rng.integers(d))
    s_pick = rng.choice(7, size=2, replace=False)
    for s in s_pick:
        sl = np.take(grid, int(s), axis=ax)
        shift_ax = int(rng.integers(d - 1))
        sl = np.roll(sl, int(rng.integers(1, 7)), axis=shift_ax)
        idx = [slice(None)] * d
        idx[ax] = int(s)
        grid[tuple(idx)] = sl
    # Blend with uniform + noise
    return (1.0 - perturb) * grid + perturb * rng.uniform(0.0, 2.0 * len(pts) / (7 ** d), size=grid.shape)


def run_seeded_spectral_continuation(g: dict, init_batch: np.ndarray, m_target: int,
                                     max_ac_ratio: float = 0.55, e_lov_cap: float = 0.22,
                                     n_steps: int = 80, sa_steps: int = 35000, seed: int = 800) -> dict:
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
    crystal_mask = (c0_r == (d - 1)) & ac_mask
    peak_cap = max_ac_ratio * m_target
    cap_lov_pow = e_lov_cap * (m_target ** 2)

    rng = np.random.default_rng(seed)
    x = proj_capped_simplex_batch(init_batch.copy(), float(m_target))

    m_adam = np.zeros_like(x)
    v_adam = np.zeros_like(x)
    beta1, beta2, eps = 0.9, 0.999, 1e-8

    best_raw = None
    best_raw_edges = 10**9
    best_raw_score = -1e9
    best_x_snap = None

    for step in range(1, n_steps + 1):
        frac = step / n_steps
        w_bin = 0.05 + 0.55 * (frac ** 1.4)
        w_box = 0.4 / (2 ** d)

        hx = np.fft.rfftn(x, axes=axes)
        ax_fld = np.fft.irfftn(hx * adj_r[None, ...], s=g["shape"], axes=axes)
        hs = hx * hat_b_r[None, ...]
        s_fld = np.fft.irfftn(hs, s=g["shape"], axes=axes)
        bt_s = np.fft.irfftn(hs * np.conj(hat_b_r)[None, ...], s=g["shape"], axes=axes)

        s_over = np.maximum(0.0, s_fld - 1.0)
        g_box = np.fft.irfftn(np.fft.rfftn(s_over, axes=axes) * np.conj(hat_b_r)[None, ...], s=g["shape"], axes=axes)

        # Anti-empty-void encouragement B_d^T S >= 5
        bts_def = np.minimum(0.0, bt_s - 5.0)
        g_bts = np.fft.irfftn(
            np.fft.rfftn(bts_def, axes=axes) * (hat_b_r * np.conj(hat_b_r))[None, ...],
            s=g["shape"], axes=axes
        ) / (4 ** d)

        # Lovasz budget
        p_lov = np.sum((np.abs(hx) ** 2) * phi_mult_ac[None, ...], axis=axes)
        exc = np.maximum(0.0, p_lov - cap_lov_pow) / max(m_target ** 2, 1.0)
        g_lov = np.fft.irfftn(
            30.0 * exc.reshape((batch,) + (1,) * d) * phi_r[None, ...] * hx * ac_mask[None, ...],
            s=g["shape"], axes=axes
        )
        # Anti-baseR5 Fourier peak cap & crystal damping
        mags = np.abs(hx)
        over_pk = np.maximum(0.0, mags - peak_cap) * ac_mask[None, ...]
        g_pk_h = np.where(over_pk > 0, (over_pk / np.maximum(mags, 1e-12)) * hx, 0.0)
        g_crys_h = np.where(crystal_mask[None, ...], hx, 0.0)
        g_pk = np.fft.irfftn(20.0 * g_pk_h + 4.0 * g_crys_h, s=g["shape"], axes=axes) / max(m_target, 1.0)

        g_bin = w_bin * (1.0 - 2.0 * x)
        grad = ax_fld + w_box * g_box + 2.0 * g_bts + g_lov + g_pk + g_bin

        m_adam = beta1 * m_adam + (1 - beta1) * grad
        v_adam = beta2 * v_adam + (1 - beta2) * (grad ** 2)
        m_hat = m_adam / (1 - beta1 ** step)
        v_hat = v_adam / (1 - beta2 ** step)
        x = proj_capped_simplex_batch(x - 0.045 * m_hat / (np.sqrt(v_hat) + eps), float(m_target))

        if step >= max(1, n_steps // 2) and (step % max(1, n_steps // 4) == 0 or step == n_steps):
            cand01 = topk_binary_batch(x, m_target)
            for b in range(batch):
                edges, _ = count_edges_and_deg(cand01[b], d)
                sc = m_target - 0.5 * edges
                if sc > best_raw_score:
                    best_raw_score = sc
                    best_raw = cand01[b].astype(np.int32)
                    best_raw_edges = edges
                    best_x_snap = x[b].copy()

    pur_cands = []
    cands = [x[b] for b in range(batch)]
    if best_x_snap is not None:
        cands.append(best_x_snap)
    for sc_arr in cands:
        pur, psz = greedy_purify_and_refill(sc_arr, g, m_target, rng)
        pur_cands.append((psz, pur))
    pur_cands.sort(key=lambda t: -t[0])
    init_pur_sz = pur_cands[0][0]

    best_pol = None
    best_pol_sz = 0
    for _, pur_init in pur_cands[:min(2, len(pur_cands))]:
        pol, psz = fast_cpu_sa_polish(pur_init, g, rng, n_steps=sa_steps)
        if psz > best_pol_sz:
            best_pol_sz = psz
            best_pol = pol

    edges_chk, _ = count_edges_and_deg(best_pol, d)
    assert edges_chk == 0
    axes_1 = tuple(range(d))
    hs_pur = np.fft.rfftn(best_pol.astype(np.float64), axes=axes_1)
    max_f_over_m = float(np.max(np.abs(hs_pur)[ac_mask])) / best_pol_sz
    e_lov_pur = float(np.sum(((np.abs(hs_pur) ** 2) * phi_mult_ac))) / (best_pol_sz ** 2)

    s_pur = np.fft.irfftn(hs_pur * hat_b_r, s=g["shape"], axes=axes_1)
    bt_s_pur = np.fft.irfftn(hs_pur * hat_b_r * np.conj(hat_b_r), s=g["shape"], axes=axes_1)
    min_bts = float(np.rint(np.min(bt_s_pur)))

    return {
        "d": d,
        "M_target": m_target,
        "best_raw_edges": best_raw_edges,
        "init_purified_size": init_pur_sz,
        "best_purified_size": best_pol_sz,
        "purified_maxF_over_M": round(max_f_over_m, 5),
        "purified_E_Lov": round(e_lov_pur, 5),
        "purified_min_BdTS": min_bts,
        "raw_pts": np.argwhere(best_raw > 0.5).tolist() if best_raw is not None else [],
        "purified_pts": np.argwhere(best_pol > 0.5).tolist() if best_pol is not None else [],
    }


def main():
    t0 = time.time()
    rng = np.random.default_rng(2026)

    pts5 = np.loadtxt(SEEDS_DIR / "seed_d5_367.txt", dtype=np.int64)
    pts6_gpu = read_bin_pack_first(GPU_DIR / "c1_out_d6_best.bin", 6)
    pts7_gpu = read_bin_pack_first(GPU_DIR / "c1_out_d7_best.bin", 7)

    out = {"d6": [], "d7": [], "d8": []}

    # --- d = 6 ---
    print("=== CYCLE 2 LB SEEDED SPECTRAL CONTINUATION: d = 6 ===", flush=True)
    g6 = build_grids(6)
    # Batch 1: 367 (d=5) mod-7 drifted lift + 1107 shattered
    init_d6_lift = np.stack([
        build_drifted_lift(pts5, 6, rng, perm_axes=True),
        build_drifted_lift(pts5, 6, rng, perm_axes=False),
        build_shattered_seed(pts6_gpu, 6, rng, perturb=0.25),
        build_shattered_seed(pts6_gpu, 6, rng, perturb=0.35),
    ])
    res6_a = run_seeded_spectral_continuation(
        g6, init_d6_lift, m_target=1115, max_ac_ratio=0.55, e_lov_cap=0.22,
        n_steps=80, sa_steps=40000, seed=601
    )
    res6_a["tag"] = "d6_lift367_shatter1107_M1115"
    out["d6"].append(res6_a)
    print(f"[{res6_a['tag']}] raw_edges={res6_a['best_raw_edges']} init_pur={res6_a['init_purified_size']} -> "
          f"polished={res6_a['best_purified_size']} maxF/M={res6_a['purified_maxF_over_M']:.4f} "
          f"E_Lov={res6_a['purified_E_Lov']:.4f} minBdTS={res6_a['purified_min_BdTS']}", flush=True)

    # Batch 2: Pure d=5->6 drifted lift only (no 1107 leakage!)
    init_d6_pure = np.stack([build_drifted_lift(pts5, 6, rng, perm_axes=(i % 2 == 0)) for i in range(4)])
    res6_b = run_seeded_spectral_continuation(
        g6, init_d6_pure, m_target=1118, max_ac_ratio=0.52, e_lov_cap=0.22,
        n_steps=90, sa_steps=45000, seed=602
    )
    res6_b["tag"] = "d6_pure_lift367_M1118"
    out["d6"].append(res6_b)
    print(f"[{res6_b['tag']}] raw_edges={res6_b['best_raw_edges']} init_pur={res6_b['init_purified_size']} -> "
          f"polished={res6_b['best_purified_size']} maxF/M={res6_b['purified_maxF_over_M']:.4f} "
          f"E_Lov={res6_b['purified_E_Lov']:.4f} minBdTS={res6_b['purified_min_BdTS']}", flush=True)

    # --- d = 7 ---
    print("\n=== CYCLE 2 LB SEEDED SPECTRAL CONTINUATION: d = 7 ===", flush=True)
    g7 = build_grids(7)
    init_d7_a = np.stack([
        build_drifted_lift(pts6_gpu, 7, rng, perm_axes=True),
        build_shattered_seed(pts7_gpu, 7, rng, perturb=0.25),
        build_shattered_seed(pts7_gpu, 7, rng, perturb=0.35),
    ])
    res7_a = run_seeded_spectral_continuation(
        g7, init_d7_a, m_target=3700, max_ac_ratio=0.55, e_lov_cap=0.22,
        n_steps=60, sa_steps=30000, seed=701
    )
    res7_a["tag"] = "d7_lift1107_shatter3670_M3700"
    out["d7"].append(res7_a)
    print(f"[{res7_a['tag']}] raw_edges={res7_a['best_raw_edges']} init_pur={res7_a['init_purified_size']} -> "
          f"polished={res7_a['best_purified_size']} maxF/M={res7_a['purified_maxF_over_M']:.4f} "
          f"E_Lov={res7_a['purified_E_Lov']:.4f} minBdTS={res7_a['purified_min_BdTS']}", flush=True)

    init_d7_b = np.stack([build_drifted_lift(pts6_gpu, 7, rng, perm_axes=(i % 2 == 0)) for i in range(2)])
    res7_b = run_seeded_spectral_continuation(
        g7, init_d7_b, m_target=3710, max_ac_ratio=0.52, e_lov_cap=0.22,
        n_steps=60, sa_steps=30000, seed=702
    )
    res7_b["tag"] = "d7_pure_lift1107_M3710"
    out["d7"].append(res7_b)
    print(f"[{res7_b['tag']}] raw_edges={res7_b['best_raw_edges']} init_pur={res7_b['init_purified_size']} -> "
          f"polished={res7_b['best_purified_size']} maxF/M={res7_b['purified_maxF_over_M']:.4f} "
          f"E_Lov={res7_b['purified_E_Lov']:.4f} minBdTS={res7_b['purified_min_BdTS']}", flush=True)

    # --- d = 8 ---
    print("\n=== CYCLE 2 LB SEEDED SPECTRAL CONTINUATION: d = 8 (First d=8 Seeds!) ===", flush=True)
    g8 = build_grids(8)
    init_d8 = build_drifted_lift(pts7_gpu, 8, rng, perm_axes=True)[None, ...]
    res8 = run_seeded_spectral_continuation(
        g8, init_d8, m_target=12140, max_ac_ratio=0.55, e_lov_cap=0.22,
        n_steps=20, sa_steps=10000, seed=801
    )
    res8["tag"] = "d8_lift3670_M12140"
    out["d8"].append(res8)
    print(f"[{res8['tag']}] raw_edges={res8['best_raw_edges']} init_pur={res8['init_purified_size']} -> "
          f"polished={res8['best_purified_size']} maxF/M={res8['purified_maxF_over_M']:.4f} "
          f"E_Lov={res8['purified_E_Lov']:.4f} minBdTS={res8['purified_min_BdTS']}", flush=True)

    seed_path = HANDOFF_DIR / "phase_c2_seeds.json"
    seed_path.write_text(json.dumps(out))
    print(f"Saved {seed_path} in {time.time() - t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
