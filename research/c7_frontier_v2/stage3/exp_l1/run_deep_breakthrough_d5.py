"""
run_deep_breakthrough_d5.py — Adaptive Deep Topological-Tunneling Strike on d=5, N=368 (3.259641 > 3.258839).

Two coupled mechanisms attacking the exact (7, 25) -> 0.980000 and (25, 92) -> 0.951087 holonomy walls:
  1. Continuous Multi-Temp Basin-Hopping Gyroscopic Tunneling (uncapped excursions down to r_min >= 0.88
     with defect-localized cyclotron amplitudes v_core = 0.14..0.32 on the (7,25) cycle vertices so
     multi-step color-flip dislocation cascades can complete before snapping into a new basin!).
  2. Coupled Discrete-Continuous Kempe-Holonomy Tunneling from ref_exact_d5_N367:
     - Explores distinct 367-IS crystals via exact 1-swap / 2-swap Kempe moves in C_7^5
     - Checks exact 2-for-1 and 3-for-2 hole augmentations at every visited crystal (instant N=368 witness if found!)
     - Relaxes distinct 367 + 1 (degree-1 hole) states continuously in T_{3.5}^5 to map whether the
       (7, 25) -> 0.980000 ceiling can be pushed higher (e.g. (9,32)->0.9844 or 1.0000)!
"""

from __future__ import annotations

import ctypes
import json
import time
from pathlib import Path
from typing import Dict, List, Set, Tuple

import numpy as np

from exp_l1_engine import (
    CORE_DIR,
    ExpL1Engine,
    Logger,
    PERIOD,
    save_witness,
)

SEEDS_DIR = CORE_DIR / "seeds"
OUT_JSON = CORE_DIR / "deep_breakthrough_d5_summary.json"


def check_and_save_witness(eng: ExpL1Engine, verts: np.ndarray, meta: Dict, tag: str) -> bool:
    verts = np.ascontiguousarray(verts, dtype=np.int32) % 7
    N, d = verts.shape
    edges = eng.verify_discrete(verts)
    uniq = len(set(map(tuple, verts.tolist())))
    if edges == 0 and uniq == N:
        wpath = CORE_DIR / f"WITNESS_d{d}_N{N}_{tag}.json"
        save_witness(wpath, verts, meta)
        eng.logger.log(
            f"*** BREAKTHROUGH ZERO-EDGE WITNESS VERIFIED *** d={d} N={N} rate={N**(1.0/d):.8f} "
            f"edges=0 uniq={uniq}/{N} saved -> {wpath}"
        )
        return True
    return False


# ------------------------------------------------------------------
# MECHANISM 1: Continuous Basin-Hopping Gyroscopic Tunneling
# ------------------------------------------------------------------
def run_basin_hop_gyro_tunneling(
    eng: ExpL1Engine,
    x_start: np.ndarray,
    tag: str,
    n_hops: int = 40,
    walk_len: int = 4,
    v_core_range: Tuple[float, float] = (0.14, 0.30),
    v_bulk: float = 0.006,
    gamma_B: float = 2.0,
    rng_seed: int = 9001,
) -> Dict:
    rng = np.random.default_rng(rng_seed)
    N, d = x_start.shape
    pairs = eng.get_all_pairs(N)

    x_best = np.ascontiguousarray(np.mod(x_start.copy(), PERIOD), dtype=np.float64)
    best_r, _ = eng.exact_rmin(x_best)
    best_snap = eng.quantization_snap(x_best, pairs=pairs, n_restarts=32, rng_seed=rng_seed, micro_repair=True)
    _, p_hol = eng.build_neighbors(x_best, cutoff=1.10)
    best_hol = eng.detect_holonomy(x_best, p_hol, s_band=min(1.03, best_r + 0.03), s_test=1.0, gamma_B=1.0)
    hol_spectrum: Dict[str, int] = {}

    eng.logger.log(
        f"\n[BasinHop-Gyro {tag}] start r={best_r:.6f} edges={best_snap['final_edges']} "
        f"hol=({best_hol['worst_w']},{best_hol['worst_m']})->{best_hol['worst_rhol']:.4f}[{best_hol['n_cycles']}c]"
    )

    witness_found = False
    for hop in range(n_hops):
        if witness_found or best_r >= 1.000001:
            break
        # Start each multi-step topological excursion from best_x
        x = x_best.copy()
        v_core = float(rng.uniform(v_core_range[0], v_core_range[1]))
        gB = float(gamma_B * rng.uniform(0.7, 1.5))

        for step in range(walk_len):
            r_now, _ = eng.exact_rmin(x)
            s_cur = min(1.004, max(r_now + 0.025, 0.94))
            hol = eng.detect_holonomy(x, pairs, s_band=min(1.03, max(r_now + 0.035, 0.96)), s_test=1.0, gamma_B=gB)
            if hol["n_cycles"] > 0:
                key = f"({hol['worst_w']},{hol['worst_m']})->{hol['worst_rhol']:.4f}"
                hol_spectrum[key] = hol_spectrum.get(key, 0) + 1

            # Target ONLY the forbidden-cycle vertices (plus tightest gradient nodes) with large finite dipole kicks!
            p = rng.normal(0.0, v_bulk, size=(N, d))
            _, g_now, _, _ = eng.potential_and_grad(x, pairs, s_target=s_cur, alpha_pow=6.0, p_pow=2.0)
            active_b = np.nonzero(hol["B_omega"] != 0.0)[0]
            if len(active_b) > 0:
                # Pick 1-3 focused clusters or all active cycle vertices
                if len(active_b) > 40 and rng.random() < 0.5:
                    sub = rng.choice(active_b, size=25, replace=False)
                else:
                    sub = active_b
                for a in sub:
                    j_ax = int(hol["B_j"][a])
                    jp_ax = int(hol["B_jp"][a])
                    gj = float(g_now[a, j_ax])
                    sgn_j = -1.0 if gj > 1e-12 else (1.0 if gj < -1e-12 else (1.0 if rng.random() < 0.5 else -1.0))
                    p[a, j_ax] += sgn_j * v_core
                    p[a, jp_ax] += rng.normal(0.0, 0.40 * v_core)
            else:
                gnorm = np.linalg.norm(g_now, axis=1)
                top_k = np.argsort(-gnorm)[:24]
                p[top_k] += rng.normal(0.0, v_core, size=(len(top_k), d))
            p -= p.mean(axis=0, keepdims=True)

            E_kin = ctypes.c_double(0.0); rmin_p = ctypes.c_double(0.0)
            n_act = ctypes.c_int64(0); max_gdK = ctypes.c_double(0.0)
            # Conservative cyclotron glide + damped settle
            eng.lib.boris_gyroscopic_integrate(
                eng._dptr(x), eng._dptr(p), N, d, eng._i32ptr(pairs), len(pairs),
                float(s_cur), 6.0, 2.0, 0.012, 140,
                eng._i32ptr(hol["B_j"]), eng._i32ptr(hol["B_jp"]), eng._dptr(hol["B_omega"]),
                1.0, ctypes.byref(E_kin), ctypes.byref(rmin_p), ctypes.byref(n_act), ctypes.byref(max_gdK),
            )
            eng.lib.boris_gyroscopic_integrate(
                eng._dptr(x), eng._dptr(p), N, d, eng._i32ptr(pairs), len(pairs),
                float(s_cur), 8.0, 2.0, 0.012, 70,
                eng._i32ptr(hol["B_j"]), eng._i32ptr(hol["B_jp"]), eng._dptr(hol["B_omega"]),
                0.93, ctypes.byref(E_kin), ctypes.byref(rmin_p), ctypes.byref(n_act), ctypes.byref(max_gdK),
            )

            # Quench: broad p=2 -> minimax p=6!
            x_q, r_q, _ = eng.lbfgs_quench(x, s_target=1.004, alpha_pow=6.0, p_pow=2.0, max_outer=2, lbfgs_iter=45)
            if r_q >= 0.90:
                x_q2, r_q2, _ = eng.lbfgs_quench(x_q, s_target=1.004, alpha_pow=12.0, p_pow=6.0, max_outer=2, lbfgs_iter=45)
                if r_q2 > r_q:
                    x_q, r_q = x_q2, r_q2

            # Accept excursions down to r_q >= 0.88 during the multi-step cascade!
            if r_q >= 0.88:
                x = x_q.copy()
                if r_q > best_r + 1e-6:
                    best_r = r_q
                    x_best = x_q.copy()
                if r_q >= 0.94 or step == walk_len - 1:
                    sn = eng.quantization_snap(x_q, pairs=pairs, n_restarts=20, rng_seed=rng_seed + hop * 37 + step, micro_repair=True)
                    if sn["final_edges"] < best_snap["final_edges"]:
                        best_snap = sn
                    if sn["final_edges"] == 0:
                        witness_found = check_and_save_witness(eng, sn["verts"], {"method": "basin_hop_gyro", "tag": tag, "r_min": r_q}, f"bh_{tag}")
                        break
            else:
                break

        if (hop + 1) % 8 == 0 or hop == n_hops - 1 or witness_found:
            hol_b = eng.detect_holonomy(x_best, pairs, s_band=min(1.03, best_r + 0.03), s_test=1.0, gamma_B=1.0)
            eng.logger.log(
                f"  [BasinHop-Gyro {tag}] hop={hop+1}/{n_hops} best_r={best_r:.6f} best_edges={best_snap['final_edges']} "
                f"hol=({hol_b['worst_w']},{hol_b['worst_m']})->{hol_b['worst_rhol']:.4f}[{hol_b['n_cycles']}c]"
            )

    hol_fin = eng.detect_holonomy(x_best, pairs, s_band=min(1.03, best_r + 0.03), s_test=1.0, gamma_B=1.0)
    return {
        "tag": tag,
        "best_rmin": float(best_r),
        "best_edges": int(best_snap["final_edges"]),
        "hol_final": {"w": hol_fin["worst_w"], "m": hol_fin["worst_m"], "rhol": hol_fin["worst_rhol"], "n_cycles": hol_fin["n_cycles"]},
        "hol_spectrum": hol_spectrum,
        "witness_found": witness_found,
    }


# ------------------------------------------------------------------
# MECHANISM 2: Coupled Discrete-Continuous Kempe-Holonomy Tunneling on C_7^5
# ------------------------------------------------------------------
def run_kempe_holonomy_tunneling(
    eng: ExpL1Engine,
    ref367: np.ndarray,
    n_walk_steps: int = 8000,
    n_relax_probes: int = 16,
    rng_seed: int = 9500,
) -> Dict:
    t0 = time.time()
    rng = np.random.default_rng(rng_seed)
    d = 5
    V_all = 7 ** d  # 16807
    powers = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int32)

    # Precompute C_7^5 closed neighborhood (243 neighbors per vertex) in compact int32 table (16807 x 243 ~ 16 MB!)
    coords = np.indices((7, 7, 7, 7, 7)).reshape(5, -1).T.astype(np.int32)
    offsets = np.indices((3, 3, 3, 3, 3)).reshape(5, -1).T.astype(np.int32) - 1  # 243 x 5
    nb_coords = (coords[:, None, :] + offsets[None, :, :]) % 7  # 16807 x 243 x 5
    adj_table = np.sum(nb_coords * powers[None, None, :], axis=2, dtype=np.int32)  # 16807 x 243
    eng.logger.log(f"\n[Kempe-Holonomy d=5] Built exact C_7^5 adjacency table {adj_table.shape} in {time.time()-t0:.2f}s")

    v367 = np.rint(2.0 * ref367).astype(np.int32) % 7
    S_ids = np.sum(v367 * powers[None, :], axis=1).astype(np.int32)
    in_S = np.zeros(V_all, dtype=np.bool_)
    in_S[S_ids] = True
    deg = np.zeros(V_all, dtype=np.int16)
    for u in S_ids:
        deg[adj_table[u]] += 1

    # Verify exact 0 edges (for u in S, deg[u] == 1, i.e., only itself!)
    assert np.all(deg[in_S] == 1), "Initial ref367 not independent!"

    # Fast exact 2-for-1 and 3-for-2 augmentation checker on current 367-IS:
    # A 1-swap moves (out u, in w) where deg[w] == 1 and w in adj_table[u].
    # Even better: if removing u opens >= 2 deg==0 vertices outside S that are non-adjacent -> INSTANT 368!!
    def try_augment_from_S(in_S_arr: np.ndarray, deg_arr: np.ndarray) -> np.ndarray | None:
        # 1. Check direct deg == 0 hole (instant 368!)
        holes0 = np.nonzero((~in_S_arr) & (deg_arr == 0))[0]
        if len(holes0) > 0:
            new_ids = np.append(np.nonzero(in_S_arr)[0], holes0[0])
            return coords[new_ids]
        # 2. Check 2-for-1: remove u in S -> all w in adj_table[u] with deg==1 (and w != u) become deg==0!
        # If any TWO such w1, w2 are non-adjacent in C_7^5 -> INSTANT 368!!
        cur_S = np.nonzero(in_S_arr)[0]
        for u in cur_S:
            nbs = adj_table[u]
            cands = nbs[(~in_S_arr[nbs]) & (deg_arr[nbs] == 1)]
            if len(cands) >= 2:
                # Check if any pair in cands is non-adjacent
                c_coords = coords[cands]
                for i in range(len(cands)):
                    diff = np.abs(c_coords[i+1:] - c_coords[i])
                    cd = np.minimum(diff, 7 - diff)
                    non_adj = np.nonzero(cd.max(axis=1) >= 2)[0]
                    if len(non_adj) > 0:
                        j = i + 1 + int(non_adj[0])
                        rem = cur_S[cur_S != u]
                        new_ids = np.append(rem, [cands[i], cands[j]])
                        return coords[new_ids]
        return None

    # Check initial 367 for 2-for-1 right away
    aug = try_augment_from_S(in_S, deg)
    if aug is not None:
        if check_and_save_witness(eng, aug, {"method": "kempe_2for1_init"}, "kempe_init"):
            return {"witness_found": True, "steps": 0}

    # Tabu 1-swap + occasional 2-for-2 plateau walk exploring distinct 367-IS crystals!
    # Also check 3-for-2 (pair-drop) on promising high-deg1 crystals!
    tabu_until = np.zeros(V_all, dtype=np.int32)
    distinct_S_hashes: Set[int] = set()
    probe_snapshots: List[Tuple[int, np.ndarray, np.ndarray]] = []  # (step, S_ids, deg1_outside)
    n_1swaps = 0
    n_2swaps = 0
    max_deg1_seen = int(np.sum((~in_S) & (deg == 1)))
    witness_found = False

    for step in range(1, n_walk_steps + 1):
        # Find all degree-1 outside vertices w
        deg1_out = np.nonzero((~in_S) & (deg == 1))[0]
        nd1 = len(deg1_out)
        if nd1 > max_deg1_seen:
            max_deg1_seen = nd1

        # Instant check for deg == 0
        holes0 = np.nonzero((~in_S) & (deg == 0))[0]
        if len(holes0) > 0:
            new_ids = np.append(np.nonzero(in_S)[0], holes0[0])
            witness_found = check_and_save_witness(eng, coords[new_ids], {"method": "kempe_walk_hole0", "step": step}, f"kempe_s{step}")
            if witness_found:
                break

        # Periodic 2-for-1 exact augmentation scan every 25 steps
        if step % 25 == 0:
            aug = try_augment_from_S(in_S, deg)
            if aug is not None:
                witness_found = check_and_save_witness(eng, aug, {"method": "kempe_2for1", "step": step}, f"kempe21_s{step}")
                if witness_found:
                    break

        # Save snapshots for continuous holonomy spectroscopy
        if step % max(1, n_walk_steps // n_relax_probes) == 0 and nd1 > 0:
            cur_S = np.nonzero(in_S)[0].copy()
            probe_snapshots.append((step, cur_S, deg1_out.copy()))

        # Choose move: 1-swap if available (preferring non-tabu w!), otherwise 2-for-2 (drop 2 adjacent-free via deg==2!)
        moved = False
        if nd1 > 0 and rng.random() < 0.85:
            non_tabu = deg1_out[tabu_until[deg1_out] <= step]
            pool = non_tabu if len(non_tabu) > 0 else deg1_out
            w = int(rng.choice(pool))
            # Find unique u in S adjacent to w
            nbs_w = adj_table[w]
            u_arr = nbs_w[in_S[nbs_w]]
            if len(u_arr) == 1:
                u = int(u_arr[0])
                # Execute exact 1-swap: remove u, add w
                in_S[u] = False
                deg[adj_table[u]] -= 1
                in_S[w] = True
                deg[adj_table[w]] += 1
                tabu_until[u] = step + int(rng.integers(15, 60))
                n_1swaps += 1
                moved = True

        if not moved:
            # 2-for-2 Kempe kick: pick a degree-2 outside vertex w (preferring non-tabu), remove its 2 neighbors u1, u2 in S,
            # add w (now |S|=366), then check if ANY two non-adjacent deg==0 holes exist (instant 368!), else add best deg==0 hole (back to 367!)
            deg2_out = np.nonzero((~in_S) & (deg == 2))[0]
            if len(deg2_out) > 0:
                non_tabu2 = deg2_out[tabu_until[deg2_out] <= step]
                pool2 = non_tabu2 if len(non_tabu2) > 0 else deg2_out
                w = int(rng.choice(pool2))
                nbs_w = adj_table[w]
                u_arr = nbs_w[in_S[nbs_w]]
                if len(u_arr) == 2:
                    u1, u2 = int(u_arr[0]), int(u_arr[1])
                    in_S[u1] = False; deg[adj_table[u1]] -= 1
                    in_S[u2] = False; deg[adj_table[u2]] -= 1
                    in_S[w] = True;   deg[adj_table[w]] += 1
                    # Now |S| == 366! Check ALL deg==0 holes outside S!
                    h0 = np.nonzero((~in_S) & (deg == 0))[0]
                    # Check if ANY pair of holes in h0 is non-adjacent -> INSTANT 3-for-2 -> N=368!!
                    if len(h0) >= 2:
                        hc = coords[h0]
                        found_pair = None
                        for i in range(len(h0)):
                            diff = np.abs(hc[i+1:] - hc[i])
                            cd = np.minimum(diff, 7 - diff)
                            na = np.nonzero(cd.max(axis=1) >= 2)[0]
                            if len(na) > 0:
                                found_pair = (int(h0[i]), int(h0[i + 1 + int(na[0])]))
                                break
                        if found_pair is not None:
                            in_S[found_pair[0]] = True; deg[adj_table[found_pair[0]]] += 1
                            in_S[found_pair[1]] = True; deg[adj_table[found_pair[1]]] += 1
                            witness_found = check_and_save_witness(
                                eng, coords[np.nonzero(in_S)[0]],
                                {"method": "kempe_3for2_exact", "step": step}, f"kempe32_s{step}"
                            )
                            if witness_found:
                                break
                    if len(h0) >= 1:
                        # Prefer a hole different from u1, u2 to actually move!
                        fresh_h0 = h0[(h0 != u1) & (h0 != u2)]
                        w2 = int(rng.choice(fresh_h0 if len(fresh_h0) > 0 else h0))
                        in_S[w2] = True; deg[adj_table[w2]] += 1
                        tabu_until[u1] = step + int(rng.integers(20, 70))
                        tabu_until[u2] = step + int(rng.integers(20, 70))
                        n_2swaps += 1
                    else:
                        # Rollback (should never happen since u1, u2 are available unless adj to w — which they are!)
                        in_S[w] = False;  deg[adj_table[w]] -= 1
                        in_S[u1] = True;  deg[adj_table[u1]] += 1
                        in_S[u2] = True;  deg[adj_table[u2]] += 1

        if step % 200 == 0:
            cur_S = np.nonzero(in_S)[0]
            distinct_S_hashes.add(hash(cur_S.tobytes()))

    walk_s = time.time() - t0
    eng.logger.log(
        f"[Kempe-Holonomy d=5] Walk done ({walk_s:.1f}s): steps={n_walk_steps} 1swaps={n_1swaps} 2swaps={n_2swaps} "
        f"max_deg1={max_deg1_seen} distinct_sampled={len(distinct_S_hashes)} witness={witness_found} | "
        f"Running continuous holonomy spectroscopy on {len(probe_snapshots)} visited 367+1 crystals..."
    )

    # Continuous Holonomy Spectroscopy on visited distinct 367 + 1 crystals!
    spectro = []
    best_r_spectro = 0.0
    if not witness_found:
        for pidx, (st, S_ids_snap, deg1_snap) in enumerate(probe_snapshots[:n_relax_probes]):
            w_pick = int(deg1_snap[0])
            ids368 = np.append(S_ids_snap, w_pick)
            x368 = coords[ids368].astype(np.float64) * 0.5
            xq, rq, _ = eng.lbfgs_quench(x368, s_target=1.005, alpha_pow=6.0, p_pow=2.0, max_outer=3, lbfgs_iter=70)
            xq2, rq2, _ = eng.lbfgs_quench(xq, s_target=1.004, alpha_pow=12.0, p_pow=6.0, max_outer=3, lbfgs_iter=70)
            if rq2 > rq:
                xq, rq = xq2, rq2
            _, pq = eng.build_neighbors(xq, cutoff=1.10)
            hol = eng.detect_holonomy(xq, pq, s_band=min(1.03, rq + 0.03), s_test=1.0, gamma_B=1.0)
            sn = eng.quantization_snap(xq, pairs=pq, n_restarts=16, rng_seed=rng_seed + pidx, micro_repair=True)
            best_r_spectro = max(best_r_spectro, rq)
            rec = {
                "step": int(st),
                "n_deg1": int(len(deg1_snap)),
                "r_quench": float(rq),
                "edges": int(sn["final_edges"]),
                "hol": {"w": hol["worst_w"], "m": hol["worst_m"], "rhol": hol["worst_rhol"], "n_cycles": hol["n_cycles"]},
            }
            spectro.append(rec)
            if sn["final_edges"] == 0:
                witness_found = check_and_save_witness(eng, sn["verts"], {"method": "kempe_cont_relax", "step": st, "r_min": rq}, f"kempe_cont_s{st}")
                if witness_found:
                    break
            if pidx % 4 == 0 or pidx == len(probe_snapshots) - 1 or rq > 0.979:
                eng.logger.log(
                    f"  [Kempe-Spectro #{pidx+1}] step={st} n_deg1={len(deg1_snap)} r_q={rq:.6f} edges={sn['final_edges']} "
                    f"hol=({hol['worst_w']},{hol['worst_m']})->{hol['worst_rhol']:.4f}[{hol['n_cycles']}c]"
                )

    return {
        "walk_steps": n_walk_steps,
        "n_1swaps": n_1swaps,
        "n_2swaps": n_2swaps,
        "max_deg1_seen": max_deg1_seen,
        "best_r_spectro": float(best_r_spectro),
        "spectroscopy": spectro,
        "witness_found": witness_found,
    }


def main():
    logger = Logger()
    eng = ExpL1Engine(n_threads=6, logger=logger)
    logger.log("====================================================================")
    logger.log("EXP L1 DEEP BREAKTHROUGH STRIKE (d=5, N=368: Tunneling Past (7,25)->0.9800)")
    logger.log("====================================================================")

    out = {}

    # 1. Continuous Basin-Hopping Gyroscopic Tunneling on best_d5_ref367_plus_h1 (r=0.978700, hol=(7,25)->0.9800)
    bpath = CORE_DIR / "best_d5_ref367_plus_h1.npz"
    if bpath.exists():
        x_h1 = np.load(bpath)["X"]
        out["basin_hop_ref367_h1"] = run_basin_hop_gyro_tunneling(
            eng, x_h1, tag="ref367_h1", n_hops=40, walk_len=4,
            v_core_range=(0.14, 0.30), v_bulk=0.006, gamma_B=2.0, rng_seed=9001,
        )

    # 2. Continuous Basin-Hopping Gyroscopic Tunneling on S1_abelian_d5_N368_Z2xZ184 (hol=(25,92)->0.9511)
    x_z2 = np.load(SEEDS_DIR / "S1_abelian_d5_N368_Z2xZ184.npz")["X"]
    out["basin_hop_Z2xZ184"] = run_basin_hop_gyro_tunneling(
        eng, x_z2, tag="Z2xZ184", n_hops=32, walk_len=4,
        v_core_range=(0.16, 0.34), v_bulk=0.008, gamma_B=2.0, rng_seed=9100,
    )

    # 3. Coupled Discrete-Continuous Kempe-Holonomy Tunneling from ref_exact_d5_N367
    ref367 = np.load(SEEDS_DIR / "ref_exact_d5_N367.npz")["X"]
    out["kempe_holonomy_d5"] = run_kempe_holonomy_tunneling(
        eng, ref367, n_walk_steps=12000, n_relax_probes=16, rng_seed=9500,
    )

    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    logger.log(f"\n=== Deep Breakthrough Strike (d=5, N=368) COMPLETE -> saved {OUT_JSON} ===")


if __name__ == "__main__":
    main()
