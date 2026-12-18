#!/usr/bin/env python3
"""
b5_kne1_sizing.py — Exact B_5-Symmetric Pure k_ne = 1 Unrestricted C_7^{box 5} (16,807 verts, 56 orbits)
                    & C_5^{box 5} (3,125 verts, 21 orbits) Sizing & Architecture Blueprint!

Computes EXACT (zero-approximation!) B_5 orbit counts, K_1 pair counts, canonical pair orbits n_cp,
exact non-zero 4-point table counts nnz_p4, exact commuting-involution block dimensions across ALL
56 (C_7^5) and 21 (C_5^5) B_5 character orbits, and exact deterministic working-set sizing (MiB)
comparing:
  (A) Dense Fourier matrix (E_tr, E_ti) layout, vs
  (B) Zero-table 5D Radix-p FFT (fftn on (cnt, p, p, p, p, p)) layout!

Explicitly honors C5-POW5-ODD-GUARD (Theta(C_5)^5 = 5^{5/2} = 55.901699 vs integer alpha(C_5^5) <= 55),
FIXED-ITER-W5 (zero volatile keys), UNRESTRICTED-SCOPE, single-threaded, < 2 GiB RAM, -W error clean.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import itertools
import math
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np

W4_P2_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane2")
W5_REF_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/referee")
for _d in (str(W4_P2_DIR), str(W5_REF_DIR)):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import referee_audit_kit_w5 as rak5  # noqa: E402
from b4_las2_engine import build_involution_blocks  # noqa: E402


def compute_exact_b5_kne1_sizing(p: int) -> Dict[str, Any]:
    """
    Compute exact B_5-symmetric pure k_ne = 1 Las_2^+ orbit counts, block dimensions across ALL
    B_5 character orbits, and exact deterministic working-set sizing (dense-Fourier vs 5D Radix-p FFT)
    for unrestricted C_p^{box 5} (p in {5, 7}).
    """
    assert p in (5, 7)
    d = 5
    N = p ** d
    b5_ref = rak5.exact_bd_char_orbits_zpd(p, d)

    strides = np.array([p ** 4, p ** 3, p ** 2, p, 1], dtype=np.int32)
    coords = np.array(list(itertools.product(range(p), repeat=d)), dtype=np.int16)
    lee = np.minimum(coords, p - coords)
    k_ne = np.sum(lee >= 2, axis=1).astype(np.int32)
    is_edge = np.all(lee <= 1, axis=1)
    is_edge[0] = False
    not_edge = ~is_edge
    deg = int(np.sum(is_edge))
    assert deg == (3 ** d) - 1  # 242

    neg_idx = (((-coords) % p) @ strides).astype(np.int32)
    all_ne = np.where((~is_edge) & (np.arange(N) != 0))[0].astype(np.int32)
    all_ne_reps = all_ne[all_ne < neg_idx[all_ne]].astype(np.int32)
    K_full = len(all_ne_reps)
    assert K_full == b5_ref["K_total_half_pairs"]

    reps = all_ne_reps[k_ne[all_ne_reps] == 1].astype(np.int32)
    K_1 = len(reps)
    assert K_1 == b5_ref["K_1_kne1_half_pairs"]
    reps_coords = coords[reps]

    v_to_rep = np.full(N, -1, dtype=np.int32)
    v_to_rep[reps] = np.arange(K_1, dtype=np.int32)
    v_to_rep[neg_idx[reps]] = np.arange(K_1, dtype=np.int32)

    # Exact 2-point orbits (full non-edges and pure k_ne = 1 shell)
    lee_all_sorted = np.sort(lee[all_ne_reps], axis=1)
    u2_rows = np.unique(lee_all_sorted, axis=0)
    n_orb_2 = int(len(u2_rows))
    lee_k1_sorted = np.sort(lee[reps], axis=1)
    u2_k1 = np.unique(lee_k1_sorted, axis=0)
    n_k1_o2 = int(len(u2_k1))

    # Exact B_5 group action (|B_5| = 3,840) on K_1 pair reps
    perms5 = list(itertools.permutations(range(5)))
    signs5 = list(itertools.product((1, -1), repeat=5))
    b5_order = len(perms5) * len(signs5)
    assert b5_order == 3840
    g_rep = np.empty((b5_order, K_1), dtype=np.int16)
    g_key_map: Dict[Tuple[Tuple[int, ...], Tuple[int, ...]], int] = {}
    gi = 0
    for pm in perms5:
        rc_p = reps_coords[:, pm]
        for sg in signs5:
            g_key_map[(pm, sg)] = gi
            v_img = ((rc_p * np.array(sg, dtype=np.int16)[None, :]) % p) @ strides
            mapped = v_to_rep[v_img]
            assert int(np.min(mapped)) >= 0
            g_rep[gi] = mapped
            gi += 1

    # Exact B_5 canonical pair orbits n_cp on K_1 x K_1
    pair_i, pair_j = np.triu_indices(K_1)
    pair_i = pair_i.astype(np.int32)
    pair_j = pair_j.astype(np.int32)
    n_raw_pairs = len(pair_i)
    sym_mult = np.where(pair_i == pair_j, 1.0, 2.0)

    tri_lookup = np.full((K_1, K_1), -1, dtype=np.int32)
    tri_lookup[pair_i, pair_j] = np.arange(n_raw_pairs, dtype=np.int32)
    tri_lookup[pair_j, pair_i] = np.arange(n_raw_pairs, dtype=np.int32)

    raw_to_cp = np.full(n_raw_pairs, -1, dtype=np.int32)
    cp_a: List[int] = []
    cp_b: List[int] = []
    cp_w: List[float] = []
    for idx_p in range(n_raw_pairs):
        if raw_to_cp[idx_p] != -1:
            continue
        cp_id = len(cp_a)
        a0 = int(pair_i[idx_p])
        b0 = int(pair_j[idx_p])
        cp_a.append(a0)
        cp_b.append(b0)
        img_raw = tri_lookup[g_rep[:, a0], g_rep[:, b0]]
        uniq_r = np.unique(img_raw)
        raw_to_cp[uniq_r] = cp_id
        cp_w.append(float(np.sum(sym_mult[uniq_r])))
    del tri_lookup, raw_to_cp
    n_cp = len(cp_a)
    assert abs(sum(cp_w) - float(K_1 * K_1)) < 1e-9

    # Exact streaming count of valid 4-point table entries nnz_p4 (exact card=2/3/4 counts!)
    nnz_p4 = 0
    cnt_c2 = 0
    cnt_c3 = 0
    cnt_c4 = 0
    for cp_id in range(n_cp):
        ra_vid = int(reps[cp_a[cp_id]])
        rb_vid = int(reps[cp_b[cp_id]])
        ra_c = coords[ra_vid]
        rb_c = coords[rb_vid]
        w_idx = ((coords + rb_c[None, :]) % p) @ strides
        t_m_ra = ((coords - ra_c[None, :]) % p) @ strides
        w_m_ra = ((coords + rb_c[None, :] - ra_c[None, :]) % p) @ strides
        ok = not_edge & not_edge[w_idx] & not_edge[t_m_ra] & not_edge[w_m_ra]
        ts = np.where(ok)[0].astype(np.int32)
        ws = w_idx[ts].astype(np.int32)
        m_t = len(ts)
        nnz_p4 += m_t
        if m_t > 0:
            n_hits = (
                ((ts == 0) | (ts == ra_vid)).astype(np.int8)
                + ((ws == 0) | (ws == ra_vid)).astype(np.int8)
            )
            cards = 4 - n_hits
            cnt_c2 += int(np.sum(cards == 2))
            cnt_c3 += int(np.sum(cards == 3))
            cnt_c4 += int(np.sum(cards == 4))

    # Exact commuting-involution block dimensions across ALL B_5 character orbits!
    orbit_block_info: List[Dict[str, Any]] = []
    for c_id, orb in enumerate(b5_ref["orbits"]):
        ch0 = list(orb["lee_rep"])
        M_dim = (K_1 + 2) if c_id == 0 else (K_1 + 1)
        off = 2 if c_id == 0 else 1

        def make_perm(pm: Tuple[int, ...], sg: Tuple[int, ...]) -> np.ndarray:
            gi_m = g_key_map[(pm, sg)]
            p_arr = np.arange(M_dim, dtype=np.int32)
            p_arr[off:] = off + g_rep[gi_m]
            return p_arr

        invs: List[np.ndarray] = []
        zero_axes = [ax for ax in range(5) if ch0[ax] == 0]
        # Up to 4 commuting sign-flip involutions on zero axes (keeps block count <= 16..32 cleanly)
        for ax in zero_axes[:4]:
            sg = [1, 1, 1, 1, 1]
            sg[ax] = -1
            invs.append(make_perm((0, 1, 2, 3, 4), tuple(sg)))
        used_ax = set(zero_axes)
        ax = 0
        while ax < 4:
            if ax not in used_ax and (ax + 1) not in used_ax and ch0[ax] == ch0[ax + 1]:
                pm = [0, 1, 2, 3, 4]
                pm[ax], pm[ax + 1] = pm[ax + 1], pm[ax]
                invs.append(make_perm(tuple(pm), (1, 1, 1, 1, 1)))
                used_ax.add(ax)
                used_ax.add(ax + 1)
                ax += 2
            else:
                ax += 1
        # Extra commuting swap of two equal pairs if 4 equal nonzero coords exist
        nz_vals = [ch0[i] for i in range(5) if ch0[i] > 0]
        if len(nz_vals) >= 4:
            # Find any 4 equal nonzero positions
            for val in set(nz_vals):
                pos = [i for i in range(5) if ch0[i] == val]
                if len(pos) >= 4:
                    pm = [0, 1, 2, 3, 4]
                    pm[pos[0]], pm[pos[2]] = pos[2], pos[0]
                    pm[pos[1]], pm[pos[3]] = pos[3], pos[1]
                    cand = make_perm(tuple(pm), (1, 1, 1, 1, 1))
                    if all(np.array_equal(cand[p_old], p_old[cand]) for p_old in invs):
                        invs.append(cand)
                    break

        q_list = build_involution_blocks(invs, M_dim)
        dims = [int(q.shape[1]) for q in q_list]
        assert sum(dims) == M_dim
        orbit_block_info.append({
            "orbit_id": int(c_id),
            "lee_rep": ch0,
            "mult": int(orb["mult"]),
            "wt5": int(orb["wt"]),
            "n2": int(orb["n2"]),
            "n3": int(sum(1 for v in ch0 if v == 3)),
            "sector": str(orb["sector"]),
            "n_involutions": len(invs),
            "n_blocks": len(dims),
            "block_dims": dims,
            "max_block_dim": max(dims),
            "sum_d2": int(sum(x * x for x in dims)),
            "sum_d3": int(sum(x * x * x for x in dims)),
        })

    # Exact deterministic working-set sizing for each active_mode (Dense Fourier vs 5D Radix-p FFT!)
    modes_spec = (
        [("full", lambda o: True)]
        if p == 5
        else [
            ("active_n2_le_2", lambda o: o["sector"] == "DC" or (o["sector"] == "Active_A5" and o["n2"] <= 2)),
            ("active_all", lambda o: o["sector"] in ("DC", "Active_A5")),
            ("active_plus_zgal_n3_le_1", lambda o: o["n3"] <= 1),
            ("active_plus_zgal_n3_le_2", lambda o: o["n3"] <= 2),
            ("full", lambda o: True),
        ]
    )

    mode_blueprints: Dict[str, Any] = {}
    # Estimated distinct 4-point variable count upper bound <= cnt_c4 (exact upper bound; usually ~cnt_c4 / 2..4)
    # Use conservative worst-case n_vars_upper = 1 + n_orb_2 + min(cnt_c3, n_k1_o2 * N) + cnt_c4 for RAM budgeting!
    n_vars_upper = 1 + n_orb_2 + min(cnt_c3, n_k1_o2 * N) + cnt_c4
    p4_table_bytes = nnz_p4 * (2 + 2 + 4)  # uint16 p, uint16 t, int32 o = 8 bytes/entry
    chunk_cp_fft = min(64, n_cp)

    for m_name, pred in modes_spec:
        act = [o for o in orbit_block_info if pred(o)]
        n_act_orbs = len(act)
        n_act_chars = sum(o["mult"] for o in act)
        n_w = 1 + (n_act_chars - 1) // 2
        blk_bytes_one = sum(o["sum_d2"] * 8 for o in act)
        blk_bytes_3 = 3 * blk_bytes_one  # A_b / X_b / U_b
        max_blk = max(o["max_block_dim"] for o in act)
        tot_d3 = sum(o["sum_d3"] for o in act)
        raw_map_bytes = n_act_orbs * n_raw_pairs * 4 * 2  # raw_to_flat4 + raw_to_local4 (int32)
        d_diag_and_y_bytes = n_vars_upper * 8 * 4  # D_diag, y, adj, m_comb_4

        # Layout A: Dense Fourier matrices (E_tr, E_ti, E_tr_T, E_ti_T + ph4_r, ph4_i + chunk)
        e_dense_bytes = N * n_w * 8 * 4
        ph4_bytes = n_cp * n_w * 8 * 2
        chunk_dense_bytes = chunk_cp_fft * N * 8 * 3
        ws_dense_mib = (
            p4_table_bytes + raw_map_bytes + d_diag_and_y_bytes + blk_bytes_3
            + e_dense_bytes + ph4_bytes + chunk_dense_bytes
        ) / (1024.0 * 1024.0)

        # Layout B: Zero-table 5D Radix-p FFT (fftn on (chunk_cp, p, p, p, p, p)) -> ZERO E_tr/E_ti!
        # Needs only (chunk_cp, N) complex128 scratch buffer + active-char index gather + ph4_r/i!
        fft_scratch_bytes = chunk_cp_fft * N * 16 * 2  # complex128 forward + adjoint scratch
        ws_fft_mib = (
            p4_table_bytes + raw_map_bytes + d_diag_and_y_bytes + blk_bytes_3
            + ph4_bytes + fft_scratch_bytes
        ) / (1024.0 * 1024.0)

        # Deterministic cubic eigh FLOP ratio vs C_7^4 full 35/35 benchmark (sum d^3 = 2.9e7)
        rel_eigh_work = tot_d3 / 2.9e7
        mode_blueprints[m_name] = {
            "n_active_orbits": n_act_orbs,
            "total_orbits": b5_ref["n_bd_char_orbits"],
            "n_active_chars": int(n_act_chars),
            "n_antipodal_w": int(n_w),
            "max_block_dim": int(max_blk),
            "sum_block_d2": int(sum(o["sum_d2"] for o in act)),
            "sum_block_d3": int(tot_d3),
            "block_storage_3x_mib": round(blk_bytes_3 / (1024.0 * 1024.0), 2),
            "p4_table_mib": round(p4_table_bytes / (1024.0 * 1024.0), 2),
            "raw_map_mib": round(raw_map_bytes / (1024.0 * 1024.0), 2),
            "vars_upper_4x_mib": round(d_diag_and_y_bytes / (1024.0 * 1024.0), 2),
            "dense_fourier_E_mib": round(e_dense_bytes / (1024.0 * 1024.0), 2),
            "working_set_dense_fourier_mib": round(ws_dense_mib, 2),
            "working_set_5d_fft_mib": round(ws_fft_mib, 2),
            "dense_fits_under_1200_mib": bool(ws_dense_mib < 1200.0),
            "fft5d_fits_under_1200_mib": bool(ws_fft_mib < 1200.0),
            "fft5d_fits_under_2048_prlimit": bool(ws_fft_mib < 1500.0),
            "relative_eigh_work_vs_c74_full35": round(rel_eigh_work, 2),
        }

    th_p = rak5.SQRT5 if p == 5 else rak5.THETA_C7_EXACT
    th_p5 = th_p ** 5
    res: Dict[str, Any] = {
        "p": p,
        "d": d,
        "N_vertices": N,
        "B_5_order": b5_order,
        "n_b5_char_orbits": b5_ref["n_bd_char_orbits"],
        "n_active_orbits": b5_ref["n_active_orbits"],
        "n_zgal_orbits": b5_ref["n_zgal_orbits"],
        "degree": deg,
        "K_full_half_pairs": K_full,
        "K_1_kne1_half_pairs": K_1,
        "kne1_row_ratio": round(float(K_1 + 1) / float(K_full + 1), 6),
        "n_orb_2_full": n_orb_2,
        "n_orb_2_kne1": n_k1_o2,
        "n_raw_pairs_kne1": n_raw_pairs,
        "n_cp_canonical_pairs": n_cp,
        "nnz_p4_exact": int(nnz_p4),
        "p4_card_counts": {"card_2": cnt_c2, "card_3": cnt_c3, "card_4": cnt_c4},
        "n_vars_conservative_upper": int(n_vars_upper),
        "theta_p_pow5": round(th_p5, 6),
        "mode_blueprints": mode_blueprints,
        "max_block_dim_all_orbits": max(o["max_block_dim"] for o in orbit_block_info),
        "top5_largest_block_orbits": sorted(
            [
                {
                    "orbit_id": o["orbit_id"],
                    "lee_rep": o["lee_rep"],
                    "sector": o["sector"],
                    "mult": o["mult"],
                    "max_block_dim": o["max_block_dim"],
                    "block_dims": o["block_dims"],
                }
                for o in orbit_block_info
            ],
            key=lambda x: -x["max_block_dim"],
        )[:5],
    }
    if p == 5:
        res["c5_pow5_odd_guard"] = {
            "theta_C5_pow5_exact": round(rak5.THETA_C5_POW5, 6),
            "classical_integer_alpha_C5_pow5_known_ub": 55,
            "classical_integer_alpha_C5_pow5_known_lb": 50,
            "note": (
                "C5-POW5-ODD-GUARD: Relaxed Las_2^+(C_5^5) box_las2_ub may exceed 55 (up to Theta(C_5)^5 = 55.901699), "
                "whereas classical integer poly_alpha_ub <= 55.90 -> floor = 55 (strictly < 55.9017!). "
                "NEVER calibrate C_5^5 against 55.0 as a relaxed Las_2^+ target!"
            ),
        }
    return res


def _self_test() -> None:
    print("=" * 80)
    print("b5_kne1_sizing.py — Exact B_5 Pure k_ne = 1 C_5^5 & C_7^5 Architecture Blueprint")
    print("=" * 80)
    for p in (5, 7):
        s = compute_exact_b5_kne1_sizing(p)
        print(
            f"\n[C_{p}^5 B_5 k_ne=1] N={s['N_vertices']:,}, orbs={s['n_b5_char_orbits']}, "
            f"K_1={s['K_1_kne1_half_pairs']}/{s['K_full_half_pairs']}, n_cp={s['n_cp_canonical_pairs']}, "
            f"nnz_p4={s['nnz_p4_exact']:,} (c4={s['p4_card_counts']['card_4']:,}), "
            f"max_blk_all={s['max_block_dim_all_orbits']}"
        )
        for m_name, bp in s["mode_blueprints"].items():
            print(
                f"  mode={m_name:15s} ({bp['n_active_orbits']:2d}/{bp['total_orbits']} orbs, {bp['n_active_chars']:5d} chars): "
                f"max_blk={bp['max_block_dim']:3d}, blk3x={bp['block_storage_3x_mib']:6.1f} MiB, "
                f"dense_ws={bp['working_set_dense_fourier_mib']:7.1f} MiB, "
                f"fft5d_ws={bp['working_set_5d_fft_mib']:6.1f} MiB "
                f"(<1.2GiB={bp['fft5d_fits_under_1200_mib']}, eigh_work={bp['relative_eigh_work_vs_c74_full35']:.2f}x C7^4)"
            )


if __name__ == "__main__":
    _self_test()
