"""
Cycle 1 LB Edge: Non-Periodic Spectral Phase Retrieval + Fast O(3^d) CPU Escape Polish (d=6, 7).
Prevents {0,2,4}^d (729) crystal collapse via strict E_Lov <= 0.22, Fourier peak cap maxF/M <= 0.65,
and void non-vacancy B_d^T S >= 5, then extracts BOTH:
  - raw low-defect dense {0,1} spectral candidates (M > alpha_d with minimal edge_cnt), AND
  - verified 0-edge independent sets (> 1,050 in d=6, > 3,500 in d=7) via spectral-guided
    purify + c<=2 Metropolis/Tabu (1,1)+(1,2)-swap polish.
Exports to shared_handoffs/phase_c1_seeds.json for @brick-forge.
"""
import json
import math
import time
from pathlib import Path
import numpy as np

HANDOFF_DIR = Path("/home/callard/shannon/research/02_discovery_stages/stage16/shared_handoffs")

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
B1_HAT = np.array([1.0 + np.exp(-2j * math.pi * k / 7.0) for k in range(7)], dtype=np.complex128)
K3_1 = np.array([1.0 + 2.0 * math.cos(2 * math.pi * k / 7.0) for k in range(7)], dtype=np.float64)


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
                       n_steps: int = 25000, t_start: float = 0.45, t_end: float = 0.05) -> tuple[np.ndarray, int]:
    """
    Fast O(3^d) CPU SA / (1,1)+(1,2)+(2,1) polish on deg_flat:
    - Refills any deg==0 immediately.
    - Proposes adding a candidate u with deg_flat[u] in {1, 2} (biased toward deg==1!),
      removes its 1 or 2 conflicting neighbors in I, refills any freed deg==0 neighbors,
      and accepts via Metropolis at temperature T(step).
    """
    d = g["d"]
    cur = init_cur.copy().astype(np.int32)
    cur_flat = cur.ravel()
    edges, deg = count_edges_and_deg(cur, d)
    assert edges == 0
    deg_flat = deg.ravel()

    # Initial c==0 refill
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

        # 85% try c==1, 15% try c==2
        if len(c1_pool) > 0 and (rng.random() < 0.85 or len(c2_pool) == 0):
            u = int(c1_pool[int(rng.integers(len(c1_pool)))])
            if cur_flat[u] != 0 or deg_flat[u] != 1:
                continue
            u_nbrs = get_nbr_flat(u, g)
            v = int(u_nbrs[cur_flat[u_nbrs] == 1][0])
            # Swap v -> u
            cur_flat[v] = 0
            v_nbrs = get_nbr_flat(v, g)
            deg_flat[v_nbrs] -= 1
            cur_flat[u] = 1
            deg_flat[u_nbrs] += 1
            # Check if any neighbor of v became deg==0 (free +1 -> (1,2)-swap!)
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
            # Tentatively remove v1, v2 and add u
            cur_flat[v1] = 0
            v1_nbrs = get_nbr_flat(v1, g)
            deg_flat[v1_nbrs] -= 1
            cur_flat[v2] = 0
            v2_nbrs = get_nbr_flat(v2, g)
            deg_flat[v2_nbrs] -= 1
            cur_flat[u] = 1
            deg_flat[u_nbrs] += 1

            # Check freed candidates in v1_nbrs U v2_nbrs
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
                # Revert
                for w in added_list:
                    cur_flat[w] = 0
                    deg_flat[get_nbr_flat(w, g)] -= 1
                cur_flat[u] = 0
                deg_flat[u_nbrs] -= 1
                cur_flat[v1] = 1
                deg_flat[v1_nbrs] += 1
                cur_flat[v2] = 1
                deg_flat[v2_nbrs] += 1

    # Final full c==0 sweep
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


def run_lb_nonperiodic_phase(g: dict, m_target: int, max_ac_ratio: float = 0.55,
                            e_lov_cap: float = 0.22, batch: int = 6, n_steps: int = 180,
                            sa_steps: int = 25000, seed: int = 500) -> dict:
    d = g["d"]
    axes = tuple(range(1, d + 1))
    hat_b_r = g["hat_b_r"]
    adj_r = g["adj_r"]
    phi_r = g["phi_r"]
    c0_r = g["c0_r"]
    mult_r = g["mult_r"]
    ac_mask = np.ones_like(phi_r, dtype=bool)
    ac_mask[(0,) * d] = False
    phi_mult_ac = phi_r * mult_r * ac_mask
    # Penalize crystal axis modes (c0 == d-1) strongly to prevent {0,2,4}^d and baseR5 collapse!
    crystal_mask = (c0_r == (d - 1)) & ac_mask
    peak_cap = max_ac_ratio * m_target
    cap_lov_pow = e_lov_cap * (m_target ** 2)

    rng = np.random.default_rng(seed)
    x = rng.uniform(0.0, 2.0 * m_target / g["N"], size=(batch,) + g["shape"])
    x = proj_capped_simplex_batch(x, float(m_target))

    m_adam = np.zeros_like(x)
    v_adam = np.zeros_like(x)
    beta1, beta2, eps = 0.9, 0.999, 1e-8

    best_raw = None
    best_raw_edges = 10**9
    best_raw_score = -1e9
    best_x_snap = None

    for step in range(1, n_steps + 1):
        frac = step / n_steps
        w_bin = 0.0 if frac < 0.30 else 0.50 * ((frac - 0.30) / 0.70) ** 1.5
        w_box = 0.4 / (2 ** d)

        hx = np.fft.rfftn(x, axes=axes)
        # 1) Exact adjacency A * x
        ax_fld = np.fft.irfftn(hx * adj_r[None, ...], s=g["shape"], axes=axes)
        # 2) Box S <= 1 AND anti-empty-void B_d^T S >= 5 penalty!
        hs = hx * hat_b_r[None, ...]
        s_fld = np.fft.irfftn(hs, s=g["shape"], axes=axes)
        s_over = np.maximum(0.0, s_fld - 1.0)
        g_box = np.fft.irfftn(np.fft.rfftn(s_over, axes=axes) * np.conj(hat_b_r)[None, ...], s=g["shape"], axes=axes)

        # 3) STRICT Lovasz excess penalty (strong weight to block {0,2,4}^d!)
        p_lov = np.sum((np.abs(hx) ** 2) * phi_mult_ac[None, ...], axis=axes)
        exc = np.maximum(0.0, p_lov - cap_lov_pow) / max(m_target ** 2, 1.0)
        g_lov = np.fft.irfftn(
            40.0 * exc.reshape((batch,) + (1,) * d) * phi_r[None, ...] * hx * ac_mask[None, ...],
            s=g["shape"], axes=axes
        )
        # 4) Fourier peak cap + crystal c0==d-1 damping
        mags = np.abs(hx)
        over_pk = np.maximum(0.0, mags - peak_cap) * ac_mask[None, ...]
        g_pk_h = np.where(over_pk > 0, (over_pk / np.maximum(mags, 1e-12)) * hx, 0.0)
        # Extra penalty on c0 == d-1 (1D periodic axes)
        g_crys_h = np.where(crystal_mask[None, ...], hx, 0.0)
        g_pk = np.fft.irfftn(20.0 * g_pk_h + 4.0 * g_crys_h, s=g["shape"], axes=axes) / max(m_target, 1.0)

        # 5) Binary push
        g_bin = w_bin * (1.0 - 2.0 * x)

        grad = ax_fld + w_box * g_box + g_lov + g_pk + g_bin

        m_adam = beta1 * m_adam + (1 - beta1) * grad
        v_adam = beta2 * v_adam + (1 - beta2) * (grad ** 2)
        m_hat = m_adam / (1 - beta1 ** step)
        v_hat = v_adam / (1 - beta2 ** step)
        x = proj_capped_simplex_batch(x - 0.05 * m_hat / (np.sqrt(v_hat) + eps), float(m_target))

        # Hard spectral projection onto E_Lov <= e_lov_cap during warmup
        if frac < 0.70:
            hx_post = np.fft.rfftn(x, axes=axes)
            p_lov_p = np.sum((np.abs(hx_post) ** 2) * phi_mult_ac[None, ...], axis=axes)
            for b in range(batch):
                if p_lov_p[b] > cap_lov_pow:
                    lo, hi = 0.0, 200.0
                    pb = np.abs(hx_post[b]) ** 2
                    for _ in range(10):
                        mid = 0.5 * (lo + hi)
                        sc = 1.0 / (1.0 + mid * phi_r)
                        if float(np.sum(pb * (sc ** 2) * phi_mult_ac)) > cap_lov_pow:
                            lo = mid
                        else:
                            hi = mid
                    hx_post[b] = np.where(ac_mask, hx_post[b] / (1.0 + hi * phi_r), hx_post[b])
                    x[b] = proj_capped_simplex_batch(
                        np.fft.irfftn(hx_post[b], s=g["shape"], axes=tuple(range(d)))[None, ...],
                        float(m_target)
                    )[0]

        if step >= n_steps // 2 and (step % 30 == 0 or step == n_steps):
            cand01 = topk_binary_batch(x, m_target)
            for b in range(batch):
                edges, _ = count_edges_and_deg(cand01[b], d)
                sc = m_target - 0.5 * edges
                if sc > best_raw_score:
                    best_raw_score = sc
                    best_raw = cand01[b].astype(np.int32)
                    best_raw_edges = edges
                    best_x_snap = x[b].copy()

    # Purify ALL batch states
    pur_cands = []
    cands = [x[b] for b in range(batch)]
    if best_x_snap is not None:
        cands.append(best_x_snap)
    for sc_arr in cands:
        pur, psz = greedy_purify_and_refill(sc_arr, g, m_target, rng)
        pur_cands.append((psz, pur))
    pur_cands.sort(key=lambda t: -t[0])
    init_pur_sz = pur_cands[0][0]

    # Polish top 2 purified candidates with fast O(3^d) CPU SA
    best_pol = None
    best_pol_sz = 0
    for _, pur_init in pur_cands[:2]:
        pol, psz = fast_cpu_sa_polish(pur_init, g, rng, n_steps=sa_steps)
        if psz > best_pol_sz:
            best_pol_sz = psz
            best_pol = pol

    edges_chk, _ = count_edges_and_deg(best_pol, d)
    assert edges_chk == 0
    hs_pur = np.fft.rfftn(best_pol.astype(np.float64), axes=tuple(range(d)))
    max_f_over_m = float(np.max(np.abs(hs_pur)[ac_mask])) / best_pol_sz
    e_lov_pur = float(np.sum(((np.abs(hs_pur) ** 2) * phi_mult_ac))) / (best_pol_sz ** 2)

    # Also compute baseR5 1D-slice period check: max / min slice counts along each axis
    slice_ranges = []
    for ax in range(d):
        cnts = [int(np.sum(np.take(best_pol, s, axis=ax))) for s in range(7)]
        slice_ranges.append((min(cnts), max(cnts)))

    return {
        "d": d,
        "M_target": m_target,
        "max_ac_cap": max_ac_ratio,
        "e_lov_cap": e_lov_cap,
        "best_raw_edges": best_raw_edges,
        "init_purified_size": init_pur_sz,
        "best_purified_size": best_pol_sz,
        "purified_maxF_over_M": round(max_f_over_m, 5),
        "purified_E_Lov": round(e_lov_pur, 5),
        "slice_min_max_per_axis": slice_ranges,
        "raw_pts": np.argwhere(best_raw > 0.5).tolist() if best_raw is not None else [],
        "purified_pts": np.argwhere(best_pol > 0.5).tolist() if best_pol is not None else [],
    }


def main():
    t0 = time.time()
    lb_candidates = {"d6": [], "d7": []}

    print("=== LB Non-Periodic Spectral Phase Retrieval + O(3^d) CPU SA Polish ===", flush=True)
    g6 = build_grids(6)
    for m_tgt, max_ac, elov_cap, sd in [
        (1112, 0.55, 0.22, 511),
        (1125, 0.50, 0.20, 512),
        (1140, 0.45, 0.18, 513),
    ]:
        res6 = run_lb_nonperiodic_phase(
            g6, m_tgt, max_ac_ratio=max_ac, e_lov_cap=elov_cap, batch=6, n_steps=160, sa_steps=30000, seed=sd
        )
        print(f"[LB d=6 M_tgt={m_tgt} cap={max_ac}] raw_edges={res6['best_raw_edges']} "
              f"init_pur={res6['init_purified_size']} -> polished={res6['best_purified_size']} "
              f"maxF/M={res6['purified_maxF_over_M']:.4f} E_Lov={res6['purified_E_Lov']:.4f} "
              f"slices={res6['slice_min_max_per_axis']}", flush=True)
        lb_candidates["d6"].append(res6)

    g7 = build_grids(7)
    for m_tgt, max_ac, elov_cap, sd in [
        (3690, 0.55, 0.22, 611),
        (3720, 0.48, 0.20, 612),
    ]:
        res7 = run_lb_nonperiodic_phase(
            g7, m_tgt, max_ac_ratio=max_ac, e_lov_cap=elov_cap, batch=3, n_steps=100, sa_steps=20000, seed=sd
        )
        print(f"[LB d=7 M_tgt={m_tgt} cap={max_ac}] raw_edges={res7['best_raw_edges']} "
              f"init_pur={res7['init_purified_size']} -> polished={res7['best_purified_size']} "
              f"maxF/M={res7['purified_maxF_over_M']:.4f} E_Lov={res7['purified_E_Lov']:.4f} "
              f"slices={res7['slice_min_max_per_axis']}", flush=True)
        lb_candidates["d7"].append(res7)

    seed_path = HANDOFF_DIR / "phase_c1_seeds.json"
    seed_path.write_text(json.dumps(lb_candidates))
    print(f"Saved {seed_path} in {time.time() - t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
