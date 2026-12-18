#!/usr/bin/env python3
"""
b4_kne1_las2_engine.py — Plane 2 Wave 5 (`P2-H2.v5`) Core Engine:
  Exact B_4-Symmetric, Pure k_ne = 1 Pair-Row Truncated, FULL 35/35-Orbit Parseval-ADMM Engine
  for Unrestricted C_7^{box 4} (2,401 verts, K_1 = 216 pairs, < 60 MiB working set!) and
  Unrestricted C_5^{box 4} (625 verts, K_1 = 108 pairs, exact G1 = 25.000000 calibration).

Mathematical Fusion (Plane 2 Wave 4 B_4 Engine + Plane 1 Wave 4 #57 Pure k_ne = 1 Pair Truncation):
  - Retains ALL 30 (10 on C_5^4) 2-point non-edge orbits in the Las_1 [0, 0] Fourier diagonal
    M_c[0, 0] = hat{y_2}(chi_c) across ALL 35/35 (15/15) B_4 character orbits, so full Schrijver
    theta' / Lovasz TH_p^4 is 100% embedded inside every relaxation.
  - Restricts the 2-subset pair rows of M_2(chi_c; y) to the B_4-invariant pure k_ne = 1 shell
    (offsets r with exactly one coordinate of Lee distance >= 2: K_1 = 216 on C_7^4, 108 on C_5^4;
    5.4x row reduction -> 28.7x fewer raw pairs -> exact FULL 35/35-orbit Parseval A^* A == D_diag
    to 1e-15 inside < 60 MiB working set!).
  - Certifies BOTH:
      1. Zero-solver-trust primal feasibility lower bound `primal_lb_las2` (min_eig >= 0 on ALL 35/35 orbits
         and 0 <= y_o <= y_1),
      2. Zero-solver-trust `box_las2_ub` (upper-bounding relaxed Las_2^{+, k_ne=1}(C_p^4) via 0 <= y_o <= y_1)
         AND `poly_alpha_ub` (upper-bounding classical integer alpha(C_p^4) via exact fractional-knapsack
         combinatorial polynomial P_{Z,tau}(s) < 0 on [ceil(poly_ub), floor(TH_p^4)]).

Strictly honors FIXED-ITER-W5 (MS-W4-8: zero wall-clock caps, zero volatile JSON keys), S19-3,
UNRESTRICTED-SCOPE (bounds alpha(C_p^4) ONLY, NEVER Theta(C_p) without all-d G3 proof), zero /tmp,
zero __pycache__, single-threaded, < 2 GiB RAM, -W error clean.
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
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.linalg import eigh as sp_eigh
from scipy.sparse import csc_matrix

W4_P2_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane2")
W5_REF_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/referee")
for _d in (str(W4_P2_DIR), str(W5_REF_DIR)):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import referee_audit_kit_w5 as rak5  # noqa: E402
from b4_las2_engine import (  # noqa: E402
    TH5,
    TH7,
    build_involution_blocks,
    canon_b4_ksets,
)


class UnrestrictedB4Kne1Las2Engine:
    """
    Exact B_4-symmetric, pure k_ne = 1 pair-row truncated Las_2^+ engine on unrestricted C_p^{box 4}
    (p in {5, 7}). Supports active_mode == "full" (ALL 35/35 orbits on C_7^4, 15/15 on C_5^4) with
    EXACT Parseval identity A^* A == diag(D_diag) to machine epsilon (< 60 MiB working set!).
    """

    def __init__(
        self,
        p: int,
        active_mode: str = "full",
        chunk_cp: int = 256,
    ) -> None:
        t0 = time.perf_counter()
        assert p in (5, 7)
        self.p = p
        self.N = p ** 4
        self.inv2 = (p + 1) // 2
        self.active_mode = active_mode
        self.chunk_cp = chunk_cp

        b4_ref = rak5.exact_bd_char_orbits_zpd(p, 4)
        self.b4_ref = b4_ref

        self.strides = np.array([p ** 3, p ** 2, p, 1], dtype=np.int32)
        self.coords = np.array(list(itertools.product(range(p), repeat=4)), dtype=np.int16)
        self.lee = np.minimum(self.coords, p - self.coords)
        self.k_ne_all = np.sum(self.lee >= 2, axis=1).astype(np.int32)
        self.is_edge = np.all(self.lee <= 1, axis=1)
        self.is_edge[0] = False
        self.not_edge = ~self.is_edge
        self.deg = int(np.sum(self.is_edge))
        assert self.deg == 80

        self.neg_idx = (((-self.coords) % p) @ self.strides).astype(np.int32)
        all_ne_idx = np.where((~self.is_edge) & (np.arange(self.N) != 0))[0].astype(np.int32)
        self.all_ne_reps = all_ne_idx[all_ne_idx < self.neg_idx[all_ne_idx]].astype(np.int32)
        self.K_full = len(self.all_ne_reps)

        # Pure k_ne = 1 antipodal pair representatives (B_4-invariant shell: K_1 = 108 on C_5^4, 216 on C_7^4!)
        self.reps = self.all_ne_reps[self.k_ne_all[self.all_ne_reps] == 1].astype(np.int32)
        self.K = len(self.reps)
        assert self.K == (108 if p == 5 else 216), f"Unexpected K_1={self.K}"
        self.reps_coords = self.coords[self.reps]
        self.v_to_rep = np.full(self.N, -1, dtype=np.int32)
        self.v_to_rep[self.reps] = np.arange(self.K, dtype=np.int32)
        self.v_to_rep[self.neg_idx[self.reps]] = np.arange(self.K, dtype=np.int32)

        # Exact B_4 action (|B_4| = 384) on K_1 k_ne = 1 pair reps
        perms4 = list(itertools.permutations(range(4)))
        signs4 = list(itertools.product((1, -1), repeat=4))
        self.b4_perms: List[Tuple[int, ...]] = []
        self.b4_signs: List[Tuple[int, ...]] = []
        g_rep = np.empty((384, self.K), dtype=np.int16)
        gi = 0
        for pm in perms4:
            rc_p = self.reps_coords[:, pm]
            for sg in signs4:
                self.b4_perms.append(pm)
                self.b4_signs.append(sg)
                v_img = ((rc_p * np.array(sg, dtype=np.int16)[None, :]) % p) @ self.strides
                mapped = self.v_to_rep[v_img]
                assert int(np.min(mapped)) >= 0, "k_ne = 1 shell must be B_4-invariant!"
                g_rep[gi] = mapped
                gi += 1
        self.g_rep = g_rep  # (384, K_1)

        # 1. Exact FULL 2-point orbits across ALL non-edges (10 on C_5^4, 30 on C_7^4) -> exact full Las_1!
        self.oid_1 = 0
        lee_all_sorted = np.sort(self.lee[self.all_ne_reps], axis=1)
        u2_rows, inv_all2, cnt_all2 = np.unique(lee_all_sorted, axis=0, return_inverse=True, return_counts=True)
        self.n_orb_2 = len(u2_rows)
        self.base_oid2 = 1
        self.u2_lee_reps = u2_rows.astype(np.int16)
        self.full_o2_rep_counts = cnt_all2.astype(np.int32)  # sums to K_full

        self.grid2 = np.full(self.N, -1, dtype=np.int32)
        self.grid2[0] = self.oid_1
        self.grid2[self.all_ne_reps] = self.base_oid2 + inv_all2.astype(np.int32)
        self.grid2[self.neg_idx[self.all_ne_reps]] = self.base_oid2 + inv_all2.astype(np.int32)
        self.g2_valid = np.where(self.grid2 >= 0)[0].astype(np.int32)
        self.g2_oids = self.grid2[self.g2_valid].copy()
        self.oid_2_by_rep = self.grid2[self.reps].copy()  # (K_1,)

        # Distinct 2-point orbits inside the k_ne = 1 shell (4 on C_5^4, 8 on C_7^4)
        uniq_k1_o2, inv_k1_o2, cnt_k1_o2 = np.unique(
            self.oid_2_by_rep - self.base_oid2, return_inverse=True, return_counts=True
        )
        self.n_k1_o2 = len(uniq_k1_o2)
        self.k1_o2_global = uniq_k1_o2.astype(np.int32)  # indices in 0..n_orb_2-1
        self.rep_to_k1o2 = inv_k1_o2.astype(np.int32)  # (K_1,) in 0..n_k1_o2-1
        self.k1_o2_counts = cnt_k1_o2.astype(np.int32)  # sums to K_1
        self.k1_o2_canon_rep_id = np.array(
            [int(np.where(inv_k1_o2 == o)[0][0]) for o in range(self.n_k1_o2)], dtype=np.int32
        )

        # 2. Exact B_4 Character Orbits (15 on C_5^4, 35 on C_7^4)
        self.C = b4_ref["n_bd_char_orbits"]
        self.chi_reps_coords = np.array([o["lee_rep"] for o in b4_ref["orbits"]], dtype=np.int16)
        self.chi_reps_vid = (self.chi_reps_coords @ self.strides).astype(np.int32)
        self.mult_c = np.array([float(o["mult"]) for o in b4_ref["orbits"]], dtype=np.float64)
        self.chi_wt4 = np.array([int(o["wt"]) for o in b4_ref["orbits"]], dtype=np.int32)
        self.chi_n2 = np.array([int(o["n2"]) for o in b4_ref["orbits"]], dtype=np.int32)
        self.chi_sector = [str(o["sector"]) for o in b4_ref["orbits"]]

        if active_mode == "full":
            self.active_c = np.ones(self.C, dtype=bool)
        elif active_mode == "active_all":
            self.active_c = np.array([(s == "DC") or (s == "Active_A4") for s in self.chi_sector], dtype=bool)
        elif active_mode == "active_n2_le_2":
            self.active_c = np.array(
                [(s == "DC") or (s == "Active_A4" and n2 <= 2) for s, n2 in zip(self.chi_sector, self.chi_n2)],
                dtype=bool,
            )
        else:
            raise ValueError(f"Unknown active_mode: {active_mode}")
        assert bool(self.active_c[0])
        self.active_orb_ids = np.where(self.active_c)[0].astype(np.int32)
        self.n_active = len(self.active_orb_ids)

        # Disjoint per-orbit antipodal character pair slices
        self.antipodal_v = np.minimum(np.arange(self.N, dtype=np.int32), self.neg_idx)
        act_chi_list: List[int] = []
        self.w_start = np.zeros(self.n_active, dtype=np.int32)
        self.w_len = np.zeros(self.n_active, dtype=np.int32)
        for c_loc, c_id in enumerate(self.active_orb_ids.tolist()):
            self.w_start[c_loc] = len(act_chi_list)
            ch0 = self.chi_reps_coords[c_id]
            orb_ws = set()
            for pm, sg in zip(self.b4_perms, self.b4_signs):
                ch_img = (ch0[list(pm)] * np.array(sg, dtype=np.int16)) % p
                vid = int(ch_img @ self.strides)
                orb_ws.add(int(self.antipodal_v[vid]))
            orb_ws_sorted = sorted(orb_ws)
            act_chi_list.extend(orb_ws_sorted)
            self.w_len[c_loc] = len(orb_ws_sorted)
        self.act_chi_vids = np.array(act_chi_list, dtype=np.int32)
        assert int(self.act_chi_vids[0]) == 0 and len(set(act_chi_list)) == len(act_chi_list)
        self.n_w = len(self.act_chi_vids)
        self.act_chi_coords = self.coords[self.act_chi_vids]
        self.vid_to_w = np.full(self.N, -1, dtype=np.int32)
        self.vid_to_w[self.act_chi_vids] = np.arange(self.n_w, dtype=np.int32)
        self.vid_to_w[self.neg_idx[self.act_chi_vids]] = np.arange(self.n_w, dtype=np.int32)

        # 3. Exact B_4 Canonical Pair-Orbit Compression on K_1 x K_1 (ultra-tiny: ~90 on C_5^4, ~250 on C_7^4!)
        self.pair_i, self.pair_j = np.triu_indices(self.K)
        self.pair_i = self.pair_i.astype(np.int32)
        self.pair_j = self.pair_j.astype(np.int32)
        self.n_raw_pairs = len(self.pair_i)
        self.sym_mult = np.where(self.pair_i == self.pair_j, 1.0, 2.0)

        tri_lookup = np.full((self.K, self.K), -1, dtype=np.int32)
        tri_lookup[self.pair_i, self.pair_j] = np.arange(self.n_raw_pairs, dtype=np.int32)
        tri_lookup[self.pair_j, self.pair_i] = np.arange(self.n_raw_pairs, dtype=np.int32)

        g_key_map = {(pm, sg): idx for idx, (pm, sg) in enumerate(zip(self.b4_perms, self.b4_signs))}
        b4_inv = np.empty(384, dtype=np.int16)
        for idx, (pm, sg) in enumerate(zip(self.b4_perms, self.b4_signs)):
            inv_pm = [0, 0, 0, 0]
            inv_sg = [0, 0, 0, 0]
            for j in range(4):
                inv_pm[pm[j]] = j
                inv_sg[pm[j]] = sg[j]
            b4_inv[idx] = g_key_map[(tuple(inv_pm), tuple(inv_sg))]

        raw_to_cp = np.full(self.n_raw_pairs, -1, dtype=np.int32)
        raw_to_g = np.full(self.n_raw_pairs, -1, dtype=np.int16)
        cp_a_list: List[int] = []
        cp_b_list: List[int] = []
        cp_weight_list: List[float] = []
        for idx_p in range(self.n_raw_pairs):
            if raw_to_cp[idx_p] != -1:
                continue
            cp_id = len(cp_a_list)
            a0 = int(self.pair_i[idx_p])
            b0 = int(self.pair_j[idx_p])
            cp_a_list.append(a0)
            cp_b_list.append(b0)
            img_a = self.g_rep[:, a0]
            img_b = self.g_rep[:, b0]
            img_raw = tri_lookup[img_a, img_b]
            uniq_r, first_pos = np.unique(img_raw, return_index=True)
            raw_to_cp[uniq_r] = cp_id
            raw_to_g[uniq_r] = b4_inv[first_pos]
            cp_weight_list.append(float(np.sum(self.sym_mult[uniq_r])))

        self.n_cp = len(cp_a_list)
        self.cp_a = np.array(cp_a_list, dtype=np.int32)
        self.cp_b = np.array(cp_b_list, dtype=np.int32)
        self.cp_weight = np.array(cp_weight_list, dtype=np.float64)
        assert abs(float(np.sum(self.cp_weight)) - float(self.K * self.K)) < 1e-9

        g_chi_w = np.empty((self.n_active, 384), dtype=np.int32)
        for c_loc, c_id in enumerate(self.active_orb_ids.tolist()):
            ch0 = self.chi_reps_coords[c_id]
            for gi, (pm, sg) in enumerate(zip(self.b4_perms, self.b4_signs)):
                ch_img = (ch0[list(pm)] * np.array(sg, dtype=np.int16)) % p
                vid = int(ch_img @ self.strides)
                g_chi_w[c_loc, gi] = int(self.vid_to_w[vid])

        self.raw_to_flat4 = np.empty((self.n_active, self.n_raw_pairs), dtype=np.int32)
        self.raw_to_local4: List[np.ndarray] = []
        for c_loc in range(self.n_active):
            w_ids = g_chi_w[c_loc, raw_to_g].astype(np.int32)
            self.raw_to_flat4[c_loc] = raw_to_cp.astype(np.int32) * self.n_w + w_ids
            w0_l = int(self.w_start[c_loc])
            wl_l = int(self.w_len[c_loc])
            self.raw_to_local4.append((raw_to_cp.astype(np.int32) * wl_l + (w_ids - w0_l)).astype(np.int32))
        del raw_to_g, tri_lookup

        rep_to_g = np.full(self.K, -1, dtype=np.int16)
        for k1_o in range(self.n_k1_o2):
            a0 = int(self.k1_o2_canon_rep_id[k1_o])
            imgs = self.g_rep[:, a0]
            rep_to_g[imgs] = b4_inv
        assert int(np.min(rep_to_g)) >= 0
        self.rep_to_flat3 = np.empty((self.n_active, self.K), dtype=np.int32)
        self.rep_to_local3: List[np.ndarray] = []
        for c_loc in range(self.n_active):
            w_ids3 = g_chi_w[c_loc, rep_to_g].astype(np.int32)
            self.rep_to_flat3[c_loc] = self.rep_to_k1o2 * self.n_w + w_ids3
            w0_l = int(self.w_start[c_loc])
            wl_l = int(self.w_len[c_loc])
            self.rep_to_local3.append((self.rep_to_k1o2 * wl_l + (w_ids3 - w0_l)).astype(np.int32))
        del rep_to_g

        # 4. Exact Canonical 3-Point & 4-Point Orbit Enumeration (Streaming Over k_ne = 1 Canonical Pairs!)
        g3_o2_l, g3_t_l, g3_card_l, g3_oid2_l, g3_s3_coords = [], [], [], [], []
        for k1_o in range(self.n_k1_o2):
            rb_c = self.reps_coords[self.k1_o2_canon_rep_id[k1_o]]
            w_idx = ((self.coords + rb_c[None, :]) % p) @ self.strides
            t_ok = np.where(self.not_edge & self.not_edge[w_idx])[0].astype(np.int32)
            w_ok = w_idx[t_ok].astype(np.int32)
            is_deg = (t_ok == 0) | (w_ok == 0)
            if np.any(is_deg):
                td = t_ok[is_deg]
                g3_o2_l.append(np.full(len(td), k1_o, dtype=np.int32))
                g3_t_l.append(td)
                g3_card_l.append(np.full(len(td), 2, dtype=np.int8))
                g3_oid2_l.append(np.full(len(td), self.base_oid2 + int(self.k1_o2_global[k1_o]), dtype=np.int32))
            if np.any(~is_deg):
                ts = t_ok[~is_deg]
                ws = w_ok[~is_deg]
                g3_o2_l.append(np.full(len(ts), k1_o, dtype=np.int32))
                g3_t_l.append(ts)
                g3_card_l.append(np.full(len(ts), 3, dtype=np.int8))
                arr3 = np.empty((len(ts), 3, 4), dtype=np.int16)
                arr3[:, 0, :] = 0
                arr3[:, 1, :] = self.coords[ts]
                arr3[:, 2, :] = self.coords[ws]
                g3_s3_coords.append(arr3)

        g3_s3_all = np.concatenate(g3_s3_coords, axis=0)
        g3_k3 = canon_b4_ksets(g3_s3_all, p)
        del g3_s3_coords, g3_s3_all

        p4_p_l: List[np.ndarray] = []
        p4_t_l: List[np.ndarray] = []
        p4_card_l: List[np.ndarray] = []
        p4_k2_l: List[np.ndarray] = []
        p4_k3_l: List[np.ndarray] = []
        p4_k4_l: List[np.ndarray] = []
        buf_c3: List[np.ndarray] = []
        buf_c4: List[np.ndarray] = []
        n_b3 = n_b4 = 0

        def flush_c3() -> None:
            nonlocal n_b3
            if buf_c3:
                p4_k3_l.append(canon_b4_ksets(np.concatenate(buf_c3, axis=0), p))
                buf_c3.clear()
                n_b3 = 0

        def flush_c4() -> None:
            nonlocal n_b4
            if buf_c4:
                p4_k4_l.append(canon_b4_ksets(np.concatenate(buf_c4, axis=0), p))
                buf_c4.clear()
                n_b4 = 0

        for cp_id in range(self.n_cp):
            ra_vid = int(self.reps[self.cp_a[cp_id]])
            rb_vid = int(self.reps[self.cp_b[cp_id]])
            ra_c = self.coords[ra_vid]
            rb_c = self.coords[rb_vid]
            w_idx = ((self.coords + rb_c[None, :]) % p) @ self.strides
            t_m_ra = ((self.coords - ra_c[None, :]) % p) @ self.strides
            w_m_ra = ((self.coords + rb_c[None, :] - ra_c[None, :]) % p) @ self.strides
            ok = self.not_edge & self.not_edge[w_idx] & self.not_edge[t_m_ra] & self.not_edge[w_m_ra]
            ts = np.where(ok)[0].astype(np.int32)
            ws = w_idx[ts].astype(np.int32)
            m_t = len(ts)
            if m_t == 0:
                continue
            p4_p_l.append(np.full(m_t, cp_id, dtype=np.uint16))
            p4_t_l.append(ts.astype(np.uint16))

            n_hits = (
                ((ts == 0) | (ts == ra_vid)).astype(np.int8)
                + ((ws == 0) | (ws == ra_vid)).astype(np.int8)
            )
            cards = (4 - n_hits).astype(np.int8)
            p4_card_l.append(cards)

            m2 = (cards == 2)
            if np.any(m2):
                p4_k2_l.append(np.full(int(np.sum(m2)), self.grid2[ra_vid], dtype=np.int32))
            m3 = (cards == 3)
            if np.any(m3):
                t3 = ts[m3]
                w3 = ws[m3]
                third = np.where((t3 == 0) | (t3 == ra_vid), w3, t3)
                a3 = np.empty((len(third), 3, 4), dtype=np.int16)
                a3[:, 0, :] = 0
                a3[:, 1, :] = ra_c
                a3[:, 2, :] = self.coords[third]
                buf_c3.append(a3)
                n_b3 += len(third)
                if n_b3 >= 150000:
                    flush_c3()
            m4 = (cards == 4)
            if np.any(m4):
                t4 = ts[m4]
                w4 = ws[m4]
                a4 = np.empty((len(t4), 4, 4), dtype=np.int16)
                a4[:, 0, :] = 0
                a4[:, 1, :] = ra_c
                a4[:, 2, :] = self.coords[t4]
                a4[:, 3, :] = self.coords[w4]
                buf_c4.append(a4)
                n_b4 += len(t4)
                if n_b4 >= 200000:
                    flush_c4()

        flush_c3()
        flush_c4()

        self.p4_p = np.concatenate(p4_p_l)
        self.p4_t = np.concatenate(p4_t_l)
        p4_cards = np.concatenate(p4_card_l)
        del p4_p_l, p4_t_l, p4_card_l

        p4_k3_all = np.concatenate(p4_k3_l) if p4_k3_l else np.zeros(0, dtype=np.int64)
        all_k3 = np.concatenate([g3_k3, p4_k3_all])
        u3_keys, inv3_all = np.unique(all_k3, return_inverse=True)
        self.n_orb_3 = len(u3_keys)
        self.base_oid3 = self.base_oid2 + self.n_orb_2
        self.u3_keys = u3_keys
        n_g3_s3 = len(g3_k3)
        del all_k3, g3_k3, p4_k3_l, p4_k3_all

        self.g3_o2 = np.concatenate(g3_o2_l).astype(np.int32)
        self.g3_t = np.concatenate(g3_t_l).astype(np.int32)
        g3_cards = np.concatenate(g3_card_l)
        self.g3_o = np.empty(len(self.g3_o2), dtype=np.int32)
        self.g3_o[g3_cards == 2] = np.concatenate(g3_oid2_l)
        self.g3_o[g3_cards == 3] = self.base_oid3 + inv3_all[:n_g3_s3]
        del g3_o2_l, g3_t_l, g3_card_l, g3_oid2_l

        p4_k4_all = np.concatenate(p4_k4_l) if p4_k4_l else np.zeros(0, dtype=np.int64)
        u4_keys, inv4 = np.unique(p4_k4_all, return_inverse=True)
        self.n_orb_4 = len(u4_keys)
        self.base_oid4 = self.base_oid3 + self.n_orb_3
        self.n_vars = self.base_oid4 + self.n_orb_4
        self.u4_keys = u4_keys
        del p4_k4_l, p4_k4_all

        self.p4_o = np.empty(len(self.p4_p), dtype=np.int32)
        self.p4_o[p4_cards == 2] = np.concatenate(p4_k2_l) if p4_k2_l else np.zeros(0, dtype=np.int32)
        self.p4_o[p4_cards == 3] = self.base_oid3 + inv3_all[n_g3_s3:]
        self.p4_o[p4_cards == 4] = self.base_oid4 + inv4.astype(np.int32)
        del p4_cards, p4_k2_l, inv3_all, inv4
        self.cp_ptr = np.searchsorted(self.p4_p, np.arange(self.n_cp + 1, dtype=np.int32))

        # 5. Exact Full-Space Parseval Diagonal D_diag[oid] = <A_full(e_oid), A_full(e_oid)>_W
        self.D_diag = np.zeros(self.n_vars, dtype=np.float64)
        self.D_diag[self.oid_1] += 2.0 * float(self.N)
        np.add.at(self.D_diag, self.oid_2_by_rep, 2.0 * float(self.N))
        np.add.at(self.D_diag, self.g2_oids, float(self.N))
        np.add.at(self.D_diag, self.g3_o, 2.0 * float(self.N) * self.k1_o2_counts[self.g3_o2].astype(np.float64))
        self.D_diag += np.bincount(
            self.p4_o, weights=float(self.N) * self.cp_weight[self.p4_p], minlength=self.n_vars
        )
        assert float(np.min(self.D_diag)) > 0.0

        # 6. Precompute Fourier Tables & Combinatorial Multiplicities
        ang_t = -2.0 * math.pi * (self.coords.astype(np.float64) @ self.act_chi_coords.astype(np.float64).T) / float(p)
        self.E_tr = np.ascontiguousarray(np.cos(ang_t), dtype=np.float64)
        self.E_ti = np.ascontiguousarray(np.sin(ang_t), dtype=np.float64)
        self.E_tr_T = np.ascontiguousarray(self.E_tr.T, dtype=np.float64)
        self.E_ti_T = np.ascontiguousarray(self.E_ti.T, dtype=np.float64)
        del ang_t

        self.inact_orb_ids = np.where(~self.active_c)[0].astype(np.int32)
        self.n_inact = len(self.inact_orb_ids)
        if self.n_inact > 0:
            ang_inact = -2.0 * math.pi * (
                self.coords.astype(np.float64) @ self.chi_reps_coords[self.inact_orb_ids].astype(np.float64).T
            ) / float(p)
            self.E_tr_inact = np.ascontiguousarray(np.cos(ang_inact), dtype=np.float64)
            del ang_inact
        else:
            self.E_tr_inact = np.zeros((self.N, 0), dtype=np.float64)

        # Combinatorial multiplicities:
        #   sum_{o in 2pt} m_comb_2[o] y_o == s(s-1)/N (EXACT)
        #   sum_{o in 3pt(k_ne=1)} m_comb_3[o] y_o <= s(s-1)(s-2)/(2N) (VALID UB for tau_3 >= 0)
        #   sum_{o in 4pt(k_ne=1)} m_comb_4[o] y_o <= s(s-1)(s-2)(s-3)/(4N) (VALID UB for tau_4 >= 0)
        self.m_comb_2 = 2.0 * self.full_o2_rep_counts.astype(np.float64)
        m3_all = np.bincount(self.g3_o, weights=self.k1_o2_counts[self.g3_o2].astype(np.float64), minlength=self.n_vars)
        self.m_comb_3 = m3_all[self.base_oid3 : self.base_oid4].copy()
        m4_all = np.bincount(self.p4_o, weights=self.cp_weight[self.p4_p], minlength=self.n_vars)
        self.m_comb_4 = m4_all[self.base_oid4 :].copy()
        assert float(np.min(self.m_comb_2)) > 0 and float(np.min(self.m_comb_3)) > 0 and float(np.min(self.m_comb_4)) > 0

        o2_reps_c = self.reps_coords[self.k1_o2_canon_rep_id].astype(np.float64)
        ang3 = -2.0 * math.pi * self.inv2 * (o2_reps_c @ self.act_chi_coords.astype(np.float64).T) / float(p)
        self.ph3_r = np.ascontiguousarray(np.cos(ang3), dtype=np.float64)
        self.ph3_i = np.ascontiguousarray(np.sin(ang3), dtype=np.float64)
        del ang3

        cp_diff = (self.reps_coords[self.cp_a] - self.reps_coords[self.cp_b]).astype(np.float64)
        ang4 = 2.0 * math.pi * self.inv2 * (cp_diff @ self.act_chi_coords.astype(np.float64).T) / float(p)
        self.ph4_r = np.ascontiguousarray(np.cos(ang4), dtype=np.float64)
        self.ph4_i = np.ascontiguousarray(np.sin(ang4), dtype=np.float64)
        del ang4, cp_diff

        # 7. Exact Commuting Involution Sparse Orthogonal Block-Diagonalization for EVERY Active Orbit!
        self.Q_blocks: List[List[csc_matrix]] = []
        self.Q_blocks_T: List[List[csc_matrix]] = []
        self.block_dims: List[List[int]] = []
        for c_loc, c_id in enumerate(self.active_orb_ids.tolist()):
            ch0 = self.chi_reps_coords[c_id].tolist()
            M_dim = (self.K + 2) if c_id == 0 else (self.K + 1)
            off = 2 if c_id == 0 else 1

            def make_perm(pm: Tuple[int, ...], sg: Tuple[int, ...]) -> np.ndarray:
                gi_m = g_key_map[(pm, sg)]
                p_arr = np.arange(M_dim, dtype=np.int32)
                p_arr[off:] = off + self.g_rep[gi_m]
                return p_arr

            invs: List[np.ndarray] = []
            zero_axes = [ax for ax in range(4) if ch0[ax] == 0]
            for ax in zero_axes[:3]:
                sg = [1, 1, 1, 1]
                sg[ax] = -1
                invs.append(make_perm((0, 1, 2, 3), tuple(sg)))
            used_ax = set(zero_axes)
            ax = 0
            while ax < 3:
                if ax not in used_ax and (ax + 1) not in used_ax and ch0[ax] == ch0[ax + 1]:
                    pm = [0, 1, 2, 3]
                    pm[ax], pm[ax + 1] = pm[ax + 1], pm[ax]
                    invs.append(make_perm(tuple(pm), (1, 1, 1, 1)))
                    used_ax.add(ax)
                    used_ax.add(ax + 1)
                    ax += 2
                else:
                    ax += 1
            if ch0[0] > 0 and ch0[0] == ch0[1] == ch0[2] == ch0[3]:
                cand = make_perm((2, 3, 0, 1), (1, 1, 1, 1))
                if all(np.array_equal(cand[p_old], p_old[cand]) for p_old in invs):
                    invs.append(cand)

            q_list = build_involution_blocks(invs, M_dim)
            self.Q_blocks.append(q_list)
            self.Q_blocks_T.append([q.T.tocsc() for q in q_list])
            self.block_dims.append([int(q.shape[1]) for q in q_list])

        ch_n = min(self.chunk_cp, self.n_cp)
        self._Y2_buf = np.zeros(self.N, dtype=np.float64)
        self._Y3_buf = np.zeros((self.n_k1_o2, self.N), dtype=np.float64)
        self._Y4_chunk = np.zeros((ch_n, self.N), dtype=np.float64)
        self._W4_chunk = np.zeros((ch_n, self.N), dtype=np.float64)
        self._W4_tmp = np.zeros((ch_n, self.N), dtype=np.float64)
        self.rtN = math.sqrt(float(self.N))

        # 8. Mandatory Verification Probes: S19-3 Reality + Block-Diag + Adjoint + Exact FULL Parseval!
        rng_v = np.random.default_rng(5026 + 10 * p)
        yv1 = rng_v.uniform(0.1, 1.0, size=self.n_vars)
        yv2 = rng_v.uniform(0.1, 1.0, size=self.n_vars)
        self.max_imag_err = self._check_reality_probe(yv1)
        assert self.max_imag_err < 1e-11, f"S19-3 non-real block: {self.max_imag_err}"

        B1 = self.forward_A_blocks(yv1, add_C0=False)
        B2 = self.forward_A_blocks(yv2, add_C0=False)
        self.block_diag_err = self._check_block_diag_exactness(yv1, B1)
        assert self.block_diag_err < 1e-11, f"Block-diag err {self.block_diag_err}"

        ip_mat = 0.0
        for c_loc, c_id in enumerate(self.active_orb_ids.tolist()):
            mc = self.mult_c[c_id]
            for b_i in range(len(B1[c_loc])):
                ip_mat += mc * float(np.sum(B1[c_loc][b_i] * B2[c_loc][b_i]))
        adj_b2 = self.adjoint_A_blocks(B2)
        ip_vec = float(np.dot(yv1, adj_b2))
        self.adjoint_err = abs(ip_mat - ip_vec) / max(1.0, abs(ip_mat))
        assert self.adjoint_err < 1e-11, f"Adjoint err {self.adjoint_err}"

        if active_mode == "full":
            ip_diag = float(np.sum(self.D_diag * yv1 * yv2))
            self.parseval_err = abs(ip_mat - ip_diag) / max(1.0, abs(ip_diag))
            assert self.parseval_err < 1e-11, f"Parseval err {self.parseval_err}"
            self.parseval_vec_err = float(np.max(np.abs(adj_b2 - self.D_diag * yv2)) / np.max(self.D_diag * yv2))
            assert self.parseval_vec_err < 1e-11, f"Parseval vec err {self.parseval_vec_err}"
        else:
            self.parseval_err = 0.0
            self.parseval_vec_err = 0.0

        blk_bytes = sum(sum(d * d * 8 for d in dims) for dims in self.block_dims)
        arr_bytes = (
            self.p4_p.nbytes + self.p4_t.nbytes + self.p4_o.nbytes
            + self.raw_to_flat4.nbytes + self.rep_to_flat3.nbytes
            + self.E_tr.nbytes + self.E_ti.nbytes
            + self.ph4_r.nbytes + self.ph4_i.nbytes
            + self._Y4_chunk.nbytes + self._W4_chunk.nbytes
            + self.D_diag.nbytes * 4
            + 3 * blk_bytes
            + 2 * (self.K + 2) * (self.K + 2) * 8
        )
        self.working_set_mib = round(arr_bytes / (1024.0 * 1024.0), 2)
        self.block_storage_mib = round(3 * blk_bytes / (1024.0 * 1024.0), 2)
        self.setup_s = round(time.perf_counter() - t0, 3)

    def _check_reality_probe(self, y: np.ndarray) -> float:
        self._Y2_buf.fill(0.0)
        self._Y2_buf[self.g2_valid] = y[self.g2_oids]
        max_im = float(np.max(np.abs(self._Y2_buf @ self.E_ti)))
        self._Y3_buf.fill(0.0)
        self._Y3_buf[self.g3_o2, self.g3_t] = y[self.g3_o]
        s3_r = self._Y3_buf @ self.E_tr
        s3_i = self._Y3_buf @ self.E_ti
        max_im = max(max_im, float(np.max(np.abs(s3_r * self.ph3_i + s3_i * self.ph3_r))))
        for p0 in range(0, self.n_cp, self.chunk_cp):
            p1 = min(self.n_cp, p0 + self.chunk_cp)
            cnt = p1 - p0
            buf = self._Y4_chunk[:cnt]
            buf.fill(0.0)
            e0, e1 = int(self.cp_ptr[p0]), int(self.cp_ptr[p1])
            if e0 < e1:
                buf[self.p4_p[e0:e1].astype(np.int32) - p0, self.p4_t[e0:e1].astype(np.int32)] = y[self.p4_o[e0:e1]]
            sr = buf @ self.E_tr
            si = buf @ self.E_ti
            im4 = sr * self.ph4_i[p0:p1] + si * self.ph4_r[p0:p1]
            max_im = max(max_im, float(np.max(np.abs(im4))))
        return max_im

    def _compute_fourier_tables(self, y: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        self._Y2_buf.fill(0.0)
        self._Y2_buf[self.g2_valid] = y[self.g2_oids]
        f2 = self._Y2_buf @ self.E_tr

        self._Y3_buf.fill(0.0)
        self._Y3_buf[self.g3_o2, self.g3_t] = y[self.g3_o]
        s3_r = self._Y3_buf @ self.E_tr
        s3_i = self._Y3_buf @ self.E_ti
        f3 = (s3_r * self.ph3_r - s3_i * self.ph3_i).ravel()

        f4 = np.empty((self.n_cp, self.n_w), dtype=np.float64)
        for p0 in range(0, self.n_cp, self.chunk_cp):
            p1 = min(self.n_cp, p0 + self.chunk_cp)
            cnt = p1 - p0
            buf = self._Y4_chunk[:cnt]
            buf.fill(0.0)
            e0, e1 = int(self.cp_ptr[p0]), int(self.cp_ptr[p1])
            if e0 < e1:
                buf[self.p4_p[e0:e1].astype(np.int32) - p0, self.p4_t[e0:e1].astype(np.int32)] = y[self.p4_o[e0:e1]]
            sr = buf @ self.E_tr
            si = buf @ self.E_ti
            f4[p0:p1] = sr * self.ph4_r[p0:p1] - si * self.ph4_i[p0:p1]
        return f2, f3, f4.ravel()

    def _assemble_dense_orbit(
        self, c_loc: int, y: np.ndarray, f2: np.ndarray, f3: np.ndarray, f4: np.ndarray, add_C0: bool
    ) -> np.ndarray:
        c_id = int(self.active_orb_ids[c_loc])
        w0 = int(self.vid_to_w[int(self.chi_reps_vid[c_id])])
        m3 = f3[self.rep_to_flat3[c_loc]]
        m4 = f4[self.raw_to_flat4[c_loc]]
        if c_id == 0:
            M = np.zeros((self.K + 2, self.K + 2), dtype=np.float64)
            if add_C0:
                M[0, 0] = 1.0
            M[0, 1] = M[1, 0] = self.rtN * y[self.oid_1]
            M[0, 2:] = M[2:, 0] = self.rtN * y[self.oid_2_by_rep]
            M[1, 1] = f2[w0]
            M[1, 2:] = M[2:, 1] = m3
            M[2 + self.pair_i, 2 + self.pair_j] = m4
            M[2 + self.pair_j, 2 + self.pair_i] = m4
            return M
        M = np.zeros((self.K + 1, self.K + 1), dtype=np.float64)
        M[0, 0] = f2[w0]
        M[0, 1:] = M[1:, 0] = m3
        M[1 + self.pair_i, 1 + self.pair_j] = m4
        M[1 + self.pair_j, 1 + self.pair_i] = m4
        return M

    def _check_block_diag_exactness(self, y: np.ndarray, blocks: List[List[np.ndarray]]) -> float:
        f2, f3, f4 = self._compute_fourier_tables(y)
        max_err = 0.0
        for c_loc in range(self.n_active):
            M_full = self._assemble_dense_orbit(c_loc, y, f2, f3, f4, add_C0=False)
            M_rec = np.zeros_like(M_full)
            for Q_s, B_s in zip(self.Q_blocks[c_loc], blocks[c_loc]):
                M_rec += (Q_s @ B_s) @ Q_s.T
            err = float(np.max(np.abs(M_full - M_rec))) / max(1.0, float(np.max(np.abs(M_full))))
            if err > max_err:
                max_err = err
        return max_err

    def forward_A_blocks(self, y: np.ndarray, add_C0: bool = True) -> List[List[np.ndarray]]:
        f2, f3, f4 = self._compute_fourier_tables(y)
        out: List[List[np.ndarray]] = []
        for c_loc in range(self.n_active):
            M = self._assemble_dense_orbit(c_loc, y, f2, f3, f4, add_C0=add_C0)
            out.append([(Q_T @ M) @ Q for Q_T, Q in zip(self.Q_blocks_T[c_loc], self.Q_blocks[c_loc])])
        return out

    def adjoint_A_blocks(self, Z_blocks: List[List[np.ndarray]]) -> np.ndarray:
        adj = np.zeros(self.n_vars, dtype=np.float64)
        g2_w = np.zeros(self.n_w, dtype=np.float64)
        g3_mat = np.zeros((self.n_k1_o2, self.n_w), dtype=np.float64)
        g4_mat = np.zeros((self.n_cp, self.n_w), dtype=np.float64)

        for c_loc, c_id in enumerate(self.active_orb_ids.tolist()):
            mc = self.mult_c[c_id]
            w0 = int(self.vid_to_w[int(self.chi_reps_vid[c_id])])
            ws = int(self.w_start[c_loc])
            wl = int(self.w_len[c_loc])
            M_dim = (self.K + 2) if c_id == 0 else (self.K + 1)
            Zc = np.zeros((M_dim, M_dim), dtype=np.float64)
            for Q_s, Z_s in zip(self.Q_blocks[c_loc], Z_blocks[c_loc]):
                Zc += (Q_s @ Z_s) @ Q_s.T

            if c_id == 0:
                adj[self.oid_1] += 2.0 * mc * self.rtN * Zc[0, 1]
                np.add.at(adj, self.oid_2_by_rep, 2.0 * mc * self.rtN * Zc[0, 2:])
                g2_w[w0] += mc * Zc[1, 1]
                g3_mat[:, ws : ws + wl] = np.bincount(
                    self.rep_to_local3[c_loc], weights=2.0 * mc * Zc[1, 2:], minlength=self.n_k1_o2 * wl
                ).reshape((self.n_k1_o2, wl))
                z4_vals = mc * self.sym_mult * Zc[2 + self.pair_i, 2 + self.pair_j]
                g4_mat[:, ws : ws + wl] = np.bincount(
                    self.raw_to_local4[c_loc], weights=z4_vals, minlength=self.n_cp * wl
                ).reshape((self.n_cp, wl))
            else:
                g2_w[w0] += mc * Zc[0, 0]
                g3_mat[:, ws : ws + wl] = np.bincount(
                    self.rep_to_local3[c_loc], weights=2.0 * mc * Zc[0, 1:], minlength=self.n_k1_o2 * wl
                ).reshape((self.n_k1_o2, wl))
                z4_vals = mc * self.sym_mult * Zc[1 + self.pair_i, 1 + self.pair_j]
                g4_mat[:, ws : ws + wl] = np.bincount(
                    self.raw_to_local4[c_loc], weights=z4_vals, minlength=self.n_cp * wl
                ).reshape((self.n_cp, wl))

        w2_t = self.E_tr @ g2_w
        np.add.at(adj, self.g2_oids, w2_t[self.g2_valid])

        w3_mat = (g3_mat * self.ph3_r) @ self.E_tr_T - (g3_mat * self.ph3_i) @ self.E_ti_T
        np.add.at(adj, self.g3_o, w3_mat[self.g3_o2, self.g3_t])

        for p0 in range(0, self.n_cp, self.chunk_cp):
            p1 = min(self.n_cp, p0 + self.chunk_cp)
            cnt = p1 - p0
            e0, e1 = int(self.cp_ptr[p0]), int(self.cp_ptr[p1])
            if e0 == e1:
                continue
            wbuf = self._W4_chunk[:cnt]
            wtmp = self._W4_tmp[:cnt]
            np.matmul(g4_mat[p0:p1] * self.ph4_r[p0:p1], self.E_tr_T, out=wbuf)
            np.matmul(g4_mat[p0:p1] * self.ph4_i[p0:p1], self.E_ti_T, out=wtmp)
            wbuf -= wtmp
            wts = wbuf[self.p4_p[e0:e1].astype(np.int32) - p0, self.p4_t[e0:e1].astype(np.int32)]
            adj += np.bincount(self.p4_o[e0:e1], weights=wts, minlength=self.n_vars)
        return adj

    def forward_inact_las1(self, y: np.ndarray) -> np.ndarray:
        if self.n_inact == 0:
            return np.zeros(0, dtype=np.float64)
        self._Y2_buf.fill(0.0)
        self._Y2_buf[self.g2_valid] = y[self.g2_oids]
        return self._Y2_buf @ self.E_tr_inact

    def adjoint_inact_las1(self, z_inact: np.ndarray) -> np.ndarray:
        adj = np.zeros(self.n_vars, dtype=np.float64)
        if self.n_inact == 0:
            return adj
        w2 = self.E_tr_inact @ (self.mult_c[self.inact_orb_ids] * z_inact)
        np.add.at(adj, self.g2_oids, w2[self.g2_valid])
        return adj

    def empirical_y_from_words(self, words: np.ndarray) -> np.ndarray:
        """
        Compute exact B_4-symmetrized empirical k_ne = 1 Las_2 moment vector y_emp(I) in R^{n_vars}
        directly from an integer independent set I in C_p^{box 4} (zero approximation!).
        """
        W = np.asarray(words, dtype=np.int64) % self.p
        m_I = len(W)
        diff = np.abs(W[:, None, :] - W[None, :, :])
        lee_d = np.minimum(diff, self.p - diff)
        adj_m = np.all(lee_d <= 1, axis=2)
        np.fill_diagonal(adj_m, False)
        assert not bool(np.any(adj_m)), "Words are NOT an independent set!"

        w_vids = (W @ self.strides).astype(np.int32)
        in_I = np.zeros(self.N, dtype=bool)
        in_I[w_vids] = True
        assert int(np.sum(in_I)) == m_I

        y_sum = np.zeros(self.n_vars, dtype=np.float64)
        w_plus_g2 = (((W[:, None, :] + self.coords[self.g2_valid][None, :, :]) % self.p) @ self.strides).astype(np.int32)
        g2_hits = np.sum(in_I[w_plus_g2], axis=0).astype(np.float64) / float(self.N)
        np.add.at(y_sum, self.g2_oids, g2_hits)
        assert abs(y_sum[self.oid_1] - float(m_I) / float(self.N)) < 1e-14

        # Ordered k_ne = 1 edges inside I (each pair {x, x+r_b} with r_b in reps_k1)
        w_plus_r_vid = (((W[None, :, :] + self.reps_coords[:, None, :]) % self.p) @ self.strides).astype(np.int32)
        hit_mask = in_I[w_plus_r_vid]  # (K_1, m_I)
        b_idx, i_idx = np.where(hit_mask)
        n_edges_k1 = len(b_idx)
        e_x = W[i_idx]
        e_x_vid = w_vids[i_idx]
        e_y_vid = w_plus_r_vid[b_idx, i_idx]

        # 3-sets containing at least one k_ne = 1 edge: (e_x, e_y, z) with z in I \ {e_x, e_y}
        k3_list: List[np.ndarray] = []
        for e_start in range(0, n_edges_k1, 512):
            e_end = min(n_edges_k1, e_start + 512)
            ex = e_x[e_start:e_end]
            ex_v = e_x_vid[e_start:e_end]
            ey_v = e_y_vid[e_start:e_end]
            rb_c = self.reps_coords[b_idx[e_start:e_end]]
            valid_z = (w_vids[None, :] != ex_v[:, None]) & (w_vids[None, :] != ey_v[:, None])
            bi_l, zi_l = np.where(valid_z)
            if len(bi_l) == 0:
                continue
            a3 = np.empty((len(bi_l), 3, 4), dtype=np.int16)
            a3[:, 0, :] = 0
            a3[:, 1, :] = rb_c[bi_l]
            a3[:, 2, :] = ((W[zi_l] - ex[bi_l]) % self.p).astype(np.int16)
            k3_list.append(canon_b4_ksets(a3, self.p))
        if k3_list:
            k3_all = np.concatenate(k3_list)
            pos3 = np.searchsorted(self.u3_keys, k3_all)
            assert np.all(self.u3_keys[pos3] == k3_all), "Unmapped 3-set orbit!"
            y_sum[self.base_oid3 : self.base_oid4] = np.bincount(pos3, minlength=self.n_orb_3).astype(np.float64) / float(self.N)

        # 4-sets formed by ordered pairs of disjoint k_ne = 1 edges (e1, e2) in I!
        # Wait: n_edges_k1 <= ~1,200 on I_108 (only ~1.4M pairs -> < 0.4s vectorized!)
        cnt4 = np.zeros(self.n_orb_4, dtype=np.float64)
        e_y_coords = (e_x + self.reps_coords[b_idx]) % self.p
        buf4_l: List[np.ndarray] = []
        n_buf4 = 0

        def flush_emp4() -> None:
            nonlocal n_buf4
            if buf4_l:
                k4_c = canon_b4_ksets(np.concatenate(buf4_l, axis=0), self.p)
                pos4 = np.searchsorted(self.u4_keys, k4_c)
                assert np.all(self.u4_keys[pos4] == k4_c), "Unmapped 4-set orbit!"
                cnt4[:] += np.bincount(pos4, minlength=self.n_orb_4).astype(np.float64)
                buf4_l.clear()
                n_buf4 = 0

        for e1 in range(n_edges_k1):
            x1_v = e_x_vid[e1]
            y1_v = e_y_vid[e1]
            disj = (e_x_vid != x1_v) & (e_x_vid != y1_v) & (e_y_vid != x1_v) & (e_y_vid != y1_v)
            e2s = np.where(disj)[0]
            n_q = len(e2s)
            if n_q == 0:
                continue
            wx1 = e_x[e1]
            a4 = np.empty((n_q, 4, 4), dtype=np.int16)
            a4[:, 0, :] = 0
            a4[:, 1, :] = self.reps_coords[b_idx[e1]]
            a4[:, 2, :] = ((e_x[e2s] - wx1) % self.p).astype(np.int16)
            a4[:, 3, :] = ((e_y_coords[e2s] - wx1) % self.p).astype(np.int16)
            buf4_l.append(a4)
            n_buf4 += n_q
            if n_buf4 >= 150000:
                flush_emp4()
        flush_emp4()
        y_sum[self.base_oid4 :] = cnt4 / float(self.N)

        y_emp = np.zeros(self.n_vars, dtype=np.float64)
        y_emp[self.oid_1] = y_sum[self.oid_1]
        y_emp[self.base_oid2 : self.base_oid3] = y_sum[self.base_oid2 : self.base_oid3] / self.m_comb_2
        y_emp[self.base_oid3 : self.base_oid4] = y_sum[self.base_oid3 : self.base_oid4] / self.m_comb_3
        y_emp[self.base_oid4 :] = y_sum[self.base_oid4 :] / self.m_comb_4

        # Verify exact 2-pt identity and valid <= 3-pt / 4-pt combinatorial bounds!
        s = float(m_I)
        assert abs(float(np.dot(self.m_comb_2, y_emp[self.base_oid2 : self.base_oid3])) - s * (s - 1.0) / self.N) < 1e-11
        assert float(np.dot(self.m_comb_3, y_emp[self.base_oid3 : self.base_oid4])) <= s * (s - 1.0) * (s - 2.0) / (2.0 * self.N) + 1e-9
        assert float(np.dot(self.m_comb_4, y_emp[self.base_oid4 :])) <= s * (s - 1.0) * (s - 2.0) * (s - 3.0) / (4.0 * self.N) + 1e-8
        return y_emp

    def verify_dual_on_words(
        self,
        Z_blocks: List[List[np.ndarray]],
        words: np.ndarray,
        z_inact: Optional[np.ndarray] = None,
    ) -> Dict[str, Any]:
        W = np.asarray(words, dtype=np.int64) % self.p
        m_I = len(W)
        diff = np.abs(W[:, None, :] - W[None, :, :])
        lee_d = np.minimum(diff, self.p - diff)
        adj_m = np.all(lee_d <= 1, axis=2)
        np.fill_diagonal(adj_m, False)
        assert not bool(np.any(adj_m)), "Words are NOT an independent set!"

        w_vids = (W @ self.strides).astype(np.int32)
        in_I = np.zeros(self.N, dtype=bool)
        in_I[w_vids] = True
        assert int(np.sum(in_I)) == m_I

        w_plus_r_vid = (((W[None, :, :] + self.reps_coords[:, None, :]) % self.p) @ self.strides).astype(np.int32)
        hit_mask = in_I[w_plus_r_vid]
        com_coords = ((W[None, :, :] + self.inv2 * self.reps_coords[:, None, :]) % self.p).astype(np.float64)

        tot_eval = 0.0
        by_sector = {"DC": 0.0, "Active_A4": 0.0, "Z_Gal": 0.0, "inact_Las1": 0.0}
        for c_loc, c_id in enumerate(self.active_orb_ids.tolist()):
            mc = self.mult_c[c_id]
            ch_c = self.chi_reps_coords[c_id].astype(np.float64)
            ang0 = -2.0 * math.pi * (W.astype(np.float64) @ ch_c) / float(self.p)
            v0 = complex(float(np.sum(np.cos(ang0))), float(np.sum(np.sin(ang0))))
            ang_b = -2.0 * math.pi * np.einsum("kij,j->ki", com_coords, ch_c) / float(self.p)
            vb = np.sum(np.where(hit_mask, np.cos(ang_b), 0.0), axis=1) + 1j * np.sum(
                np.where(hit_mask, np.sin(ang_b), 0.0), axis=1
            )
            v_full = np.concatenate([[complex(self.rtN, 0.0), v0], vb]) if c_id == 0 else np.concatenate([[v0], vb])
            val_c = 0.0
            for Q_s, Z_s in zip(self.Q_blocks[c_loc], Z_blocks[c_loc]):
                qv = Q_s.T @ v_full
                val_c += float(np.real(np.vdot(qv, Z_s @ qv)))
            val_c = mc * val_c / float(self.N)
            tot_eval += val_c
            by_sector[self.chi_sector[c_id]] += val_c

        if z_inact is not None and len(z_inact) > 0:
            for k_i, c_id in enumerate(self.inact_orb_ids.tolist()):
                mc = self.mult_c[c_id]
                ch_c = self.chi_reps_coords[c_id].astype(np.float64)
                ang0 = -2.0 * math.pi * (W.astype(np.float64) @ ch_c) / float(self.p)
                v0_sq = float(np.sum(np.cos(ang0))) ** 2 + float(np.sum(np.sin(ang0))) ** 2
                val_in = mc * float(z_inact[k_i]) * v0_sq / float(self.N)
                tot_eval += val_in
                by_sector["inact_Las1"] += val_in

        assert tot_eval >= -1e-7, f"Negative dual evaluation on valid witness: {tot_eval}"
        return {
            "n_words": int(m_I),
            "zero_float_valid": True,
            "total_dual_eval": round(float(tot_eval), 6),
            "by_sector": {k: round(float(v), 6) for k, v in by_sector.items()},
        }

    def extract_dc_00(self, Z_blocks: List[List[np.ndarray]]) -> float:
        val = 0.0
        for Q_s, Z_s in zip(self.Q_blocks[0], Z_blocks[0]):
            row0 = Q_s.getrow(0).toarray().ravel()
            if np.any(row0 != 0.0):
                val += float(row0 @ (Z_s @ row0))
        return val

    @staticmethod
    def _psd_proj(M: np.ndarray, floor: float = 0.0) -> np.ndarray:
        Ms = 0.5 * (M + M.T)
        ev, vec = sp_eigh(Ms, driver="evd", check_finite=False)
        return (vec * np.maximum(ev, floor)[None, :]) @ vec.T

    def build_interior_classical_y(self) -> np.ndarray:
        """
        Strictly PD classical distribution concentrated on pure k_ne = 1 non-edge pairs:
        5% empty + 5% singletons + 85% uniform k_ne = 1 pairs + 5% uniform remaining non-edge pairs!
        Gives ~8x larger minimum eigenvalue on the K_1 x K_1 pair blocks than uniform K_full!
        """
        y_int = np.zeros(self.n_vars, dtype=np.float64)
        y_int[self.oid_1] = 0.05 / float(self.N) + 0.90 * (2.0 / float(self.N))
        y_int[self.base_oid2 : self.base_oid3] = 0.05 / float(self.N * self.K_full)
        y_int[self.base_oid2 + self.k1_o2_global] += 0.85 / float(self.N * self.K)
        return y_int

    def build_lovasz_polisher_basis(self) -> Optional[Dict[str, Any]]:
        """
        Exact Zero-Solver-Trust Lovasz-Rank-2 PSD Dual Polisher Basis (Z_lov2, Z_lov4, Z_lov34 >= 0):
          - Supported ONLY on non-DC orbits with exact 1D-product Lovasz Fourier weight dhat(chi) > 0
            (hence 100% supported on Active_A4 for C_7^4 and active_mode in {"full", "active_all"}!).
          - z00 == 0.0 IDENTICALLY on all three basis duals (zero DC cost!).
          - Z_lov2  >= 0: (A* Z_lov2)[2pt]  == -dhat(0) * m_comb_2 < 0, zero on 3pt & 4pt.
          - Z_lov4  >= 0: (A* Z_lov4)[4pt]  == -dhat(0) * m_comb_4 < 0 (exact phase cancellation!).
          - Z_lov34 >= 0: (A* Z_lov34)[3pt] < 0 and (A* Z_lov34)[4pt] == -dhat(0) * m_comb_4 < 0.
        Adding eps_4 * Z_lov4 + eps_3 * Z_lov34 + eps_2 * Z_lov2 (with eps_k >= 0) to ANY PSD dual Z >= 0
        yields an EXPLICIT PSD dual Z_pol >= 0 inside the exact B_4 k_ne=1 cone that eliminates positive
        residual leakage across all 2pt/3pt/4pt variables -> tightening box_las2_ub (relaxed Las_2^+)!
        """
        th_p = TH5 if self.p == 5 else TH7
        th4 = th_p ** 4
        c0 = 1.0 / (2.0 * math.cos(math.pi / float(self.p)))
        cos_p = np.cos(2.0 * math.pi * np.arange(self.p) / float(self.p))
        dhat_1d = 1.0 + 2.0 * c0 * cos_p
        dhat_1d[self.p // 2] = 0.0
        dhat_1d[self.p - (self.p // 2)] = 0.0

        # Requires every non-DC orbit with dhat_c > 0 to be active!
        for c_id in self.inact_orb_ids.tolist():
            dh_in = float(np.prod(dhat_1d[self.chi_reps_coords[c_id]]))
            if dh_in > 1e-12:
                return None

        dhat_0 = float(self.N) / th4

        # Pass 1: Build exact Z_lov2 and Z_lov4 first, then compute calculus-optimal beta3 = 2 * beta_min!
        Z_lov2: List[List[np.ndarray]] = []
        Z_lov4: List[List[np.ndarray]] = []
        vc4_by_loc: List[Optional[np.ndarray]] = []
        dh_by_loc: List[float] = []

        for c_loc, c_id in enumerate(self.active_orb_ids.tolist()):
            dims_c = self.block_dims[c_loc]
            if c_id == 0:
                Z_lov2.append([np.zeros((d, d), dtype=np.float64) for d in dims_c])
                Z_lov4.append([np.zeros((d, d), dtype=np.float64) for d in dims_c])
                vc4_by_loc.append(None)
                dh_by_loc.append(0.0)
                continue

            ch = self.chi_reps_coords[c_id].astype(np.float64)
            dh_c = float(np.prod(dhat_1d[self.chi_reps_coords[c_id]]))
            dh_by_loc.append(dh_c)
            if dh_c <= 1e-15:
                Z_lov2.append([np.zeros((d, d), dtype=np.float64) for d in dims_c])
                Z_lov4.append([np.zeros((d, d), dtype=np.float64) for d in dims_c])
                vc4_by_loc.append(None)
                continue

            # Exact B_4-invariant real rank-1 cosine vector:
            #   v_cos[0] = beta,  v_cos[1+b] = cos(2*pi * inv2 * (r_b . chi) / p)
            # Invariant under r_b -> -r_b and chi -> -chi; all 4 cross-distance phases
            # {t, t+r_b, t-r_a, t+r_b-r_a} vanish on edges and collapse to <=3-sets at 0!
            ang_r = 2.0 * math.pi * float(self.inv2) * (self.reps_coords.astype(np.float64) @ ch) / float(self.p)
            vc_4 = np.zeros(self.K + 1, dtype=np.float64)
            vc_4[1:] = np.cos(ang_r)
            vc4_by_loc.append(vc_4)

            e0 = np.zeros(self.K + 1, dtype=np.float64)
            e0[0] = 1.0

            b2_list: List[np.ndarray] = []
            b4_list: List[np.ndarray] = []
            for Q_T in self.Q_blocks_T[c_loc]:
                q0 = Q_T @ e0
                b2_list.append(dh_c * np.outer(q0, q0))
                q4 = Q_T @ vc_4
                b4_list.append(dh_c * np.outer(q4, q4))

            Z_lov2.append(b2_list)
            Z_lov4.append(b4_list)

        az_lov2 = self.adjoint_A_blocks(Z_lov2)
        az_lov4 = self.adjoint_A_blocks(Z_lov4)

        # Exact calculus-optimal beta3 = argmin_{beta > beta_min} beta^2 / (beta - beta_min) = 2 * beta_min!
        beta_min_3 = float(np.max(az_lov4[self.base_oid3 : self.base_oid4] / (2.0 * dhat_0 * self.m_comb_3)))
        beta3 = max(1.0, 2.0 * beta_min_3)

        Z_lov34: List[List[np.ndarray]] = []
        for c_loc, c_id in enumerate(self.active_orb_ids.tolist()):
            dims_c = self.block_dims[c_loc]
            vc_4 = vc4_by_loc[c_loc]
            dh_c = dh_by_loc[c_loc]
            if vc_4 is None or dh_c <= 1e-15:
                Z_lov34.append([np.zeros((d, d), dtype=np.float64) for d in dims_c])
                continue
            vc_34 = vc_4.copy()
            vc_34[0] = beta3
            Z_lov34.append([dh_c * np.outer(Q_T @ vc_34, Q_T @ vc_34) for Q_T in self.Q_blocks_T[c_loc]])

        az_lov34 = self.adjoint_A_blocks(Z_lov34)

        # Exact mathematical sanity assertions (machine precision!)
        assert abs(self.extract_dc_00(Z_lov2)) < 1e-14
        assert abs(self.extract_dc_00(Z_lov4)) < 1e-14
        assert abs(self.extract_dc_00(Z_lov34)) < 1e-14
        assert float(np.max(np.abs(az_lov2[self.base_oid2 : self.base_oid3] + dhat_0 * self.m_comb_2))) < 1e-9
        assert float(np.max(np.abs(az_lov2[self.base_oid3 :]))) < 1e-9
        assert float(np.max(np.abs(az_lov4[self.base_oid4 :] + dhat_0 * self.m_comb_4))) < 1e-8
        assert float(np.max(az_lov34[self.base_oid3 : self.base_oid4])) < -1e-6, (
            f"Z_lov34 not strictly negative on 3pt: max={float(np.max(az_lov34[self.base_oid3 : self.base_oid4]))}"
        )
        assert float(np.max(az_lov34[self.base_oid4 :])) < -1e-6

        return {
            "Z_lov2": Z_lov2,
            "Z_lov4": Z_lov4,
            "Z_lov34": Z_lov34,
            "az_lov2": az_lov2,
            "az_lov4": az_lov4,
            "az_lov34": az_lov34,
            "beta_min_3": beta_min_3,
            "beta3": beta3,
            "dhat_0": dhat_0,
        }

    def polish_dual_for_box_ub(
        self,
        Z_b: List[List[np.ndarray]],
        z_inact: np.ndarray,
        pol_basis: Optional[Dict[str, Any]],
        build_explicit_Z: bool = True,
    ) -> Dict[str, Any]:
        """
        Given PSD dual (Z_b >= 0, z_inact >= 0), find nonnegative weights (e4, e3, e2) >= 0 on the
        exact Lovasz-Rank-2 PSD basis (Z_lov4, Z_lov34, Z_lov2) minimizing box_las2_ub, AND also evaluate
        the 100% strict zero-leakage conic dual (pos_sum == 0.0!).
        When build_explicit_Z=True, explicitly forms Z_pol = Z_b + e4*Z_lov4 + e3*Z_lov34 + e2*Z_lov2,
        re-verifies min_eig(Z_pol) >= 0 via eigvalsh, and re-runs eval_dual_certificate from scratch!
        """
        base_ev = self.eval_dual_certificate(Z_b, z_inact)
        if pol_basis is None:
            return {
                "best_eval": base_ev,
                "strict_zero_leak_box_ub": None,
                "eps_best": [0.0, 0.0, 0.0],
                "eps_strict": [0.0, 0.0, 0.0],
                "Z_pol": (Z_b, z_inact),
                "min_eig_Z_pol": None,
            }

        AZ0 = self.adjoint_A_blocks(Z_b)
        if self.n_inact > 0:
            AZ0 += self.adjoint_inact_las1(z_inact)
        z00 = base_ev["z00"]
        az4_b = pol_basis["az_lov4"]
        az34_b = pol_basis["az_lov34"]
        az2_b = pol_basis["az_lov2"]

        def box_from_eps(e4: float, e3: float, e2: float) -> float:
            az = AZ0 + e4 * az4_b + e3 * az34_b + e2 * az2_b
            denom = -float(az[self.oid_1]) - float(np.sum(np.maximum(0.0, az[1:])))
            return (float(self.N) * z00 / denom) if denom > 1e-12 else float("inf")

        # 1. Exact 100% strict zero-leakage conic dual (pos_sum == 0.000000!)
        neg4 = -az4_b[self.base_oid4 :]
        pos4_r = np.maximum(0.0, AZ0[self.base_oid4 :]) / neg4
        e4_strict = float(np.max(pos4_r)) * (1.0 + 1e-10)
        az_after4 = AZ0 + e4_strict * az4_b
        neg3 = -az34_b[self.base_oid3 : self.base_oid4]
        e3_strict = float(np.max(np.maximum(0.0, az_after4[self.base_oid3 : self.base_oid4]) / neg3)) * (1.0 + 1e-10)
        az_after3 = az_after4 + e3_strict * az34_b
        neg2 = -az2_b[self.base_oid2 : self.base_oid3]
        e2_strict = float(np.max(np.maximum(0.0, az_after3[self.base_oid2 : self.base_oid3]) / neg2)) * (1.0 + 1e-10)
        ub_strict = box_from_eps(e4_strict, e3_strict, e2_strict)

        # 2. Quantile-swept + coordinate-refined optimal (e4, e3, e2) >= 0 minimizing exact box_las2_ub!
        best_ub = base_ev["box_las2_ub"]
        best_eps = (0.0, 0.0, 0.0)
        if ub_strict < best_ub:
            best_ub = ub_strict
            best_eps = (e4_strict, e3_strict, e2_strict)

        # Test exact optimal 1D breakpoints for e4 on positive ratios, then optimal e3, e2 for each!
        pos_only4 = pos4_r[pos4_r > 0.0]
        cand_e4 = [0.0, e4_strict]
        if len(pos_only4) > 0:
            qs = np.quantile(pos_only4, [0.50, 0.75, 0.90, 0.95, 0.98, 0.99, 0.995, 0.999, 0.9995, 1.0])
            cand_e4.extend([float(x) for x in qs])

        for e4 in cand_e4:
            az_t4 = AZ0 + e4 * az4_b
            r3 = np.maximum(0.0, az_t4[self.base_oid3 : self.base_oid4]) / neg3
            r3_pos = r3[r3 > 0.0]
            cand_e3 = [0.0]
            if len(r3_pos) > 0:
                cand_e3.extend([float(x) for x in np.quantile(r3_pos, [0.5, 0.8, 0.95, 0.99, 1.0])])
            for e3 in cand_e3:
                az_t3 = az_t4 + e3 * az34_b
                # Optimal e2 for fixed (e4, e3): check 0 and all <= 30 positive 2-pt ratios!
                r2 = np.maximum(0.0, az_t3[self.base_oid2 : self.base_oid3]) / neg2
                cand_e2 = [0.0] + [float(x) for x in np.unique(r2[r2 > 0.0])]
                # Evaluate best e2 directly on the 2-pt slice + fixed 3pt/4pt/oid1 sums (O(1)!)
                base_other_pos = float(np.sum(np.maximum(0.0, az_t3[self.base_oid3 :])))
                a0_t3 = float(az_t3[self.oid_1])
                a0_lov2 = float(az2_b[self.oid_1])
                az2_t3 = az_t3[self.base_oid2 : self.base_oid3]
                for e2 in cand_e2:
                    p2 = float(np.sum(np.maximum(0.0, az2_t3 - e2 * neg2)))
                    denom = -(a0_t3 + e2 * a0_lov2) - base_other_pos - p2
                    if denom > 1e-12:
                        ub = float(self.N) * z00 / denom
                        if ub < best_ub:
                            best_ub = ub
                            best_eps = (e4, e3, e2)

        if not build_explicit_Z:
            return {
                "best_box_ub_est": best_ub,
                "strict_zero_leak_box_ub": ub_strict,
                "eps_best": list(best_eps),
                "eps_strict": [e4_strict, e3_strict, e2_strict],
                "base_eval": base_ev,
            }

        e4_b, e3_b, e2_b = best_eps
        Z_l4, Z_l34, Z_l2 = pol_basis["Z_lov4"], pol_basis["Z_lov34"], pol_basis["Z_lov2"]
        Z_pol = [
            [
                Z_b[c][b] + e4_b * Z_l4[c][b] + e3_b * Z_l34[c][b] + e2_b * Z_l2[c][b]
                for b in range(len(Z_b[c]))
            ]
            for c in range(self.n_active)
        ]
        min_ev_pol = min(float(np.linalg.eigvalsh(0.5 * (Zm + Zm.T))[0]) for orb in Z_pol for Zm in orb)
        if len(z_inact) > 0:
            min_ev_pol = min(min_ev_pol, float(np.min(z_inact)))
        assert min_ev_pol >= -1e-11, f"Polished dual lost PSDness: {min_ev_pol}"
        if min_ev_pol < 0.0:
            sh = -min_ev_pol + 1e-13
            for orb in Z_pol:
                for Zm in orb:
                    Zm[np.diag_indices_from(Zm)] += sh
            min_ev_pol = min(float(np.linalg.eigvalsh(0.5 * (Zm + Zm.T))[0]) for orb in Z_pol for Zm in orb)
            if len(z_inact) > 0:
                min_ev_pol = min(min_ev_pol, float(np.min(z_inact)))
        pol_ev = self.eval_dual_certificate(Z_pol, z_inact)
        return {
            "best_eval": pol_ev,
            "base_eval": base_ev,
            "strict_zero_leak_box_ub": round(ub_strict, 6) if math.isfinite(ub_strict) else None,
            "eps_best": [float(f"{x:.4e}") for x in best_eps],
            "eps_strict": [float(f"{x:.4e}") for x in (e4_strict, e3_strict, e2_strict)],
            "Z_pol": (Z_pol, z_inact),
            "min_eig_Z_pol": float(min_ev_pol),
        }

    def export_orbit_dual_decomposition(
        self,
        Z_blocks: List[List[np.ndarray]],
        z_inact: np.ndarray,
        words: Optional[np.ndarray] = None,
    ) -> Dict[str, Any]:
        """
        Export complete per-orbit & per-sector dual spectrum / trace / Frobenius^2 / rank breakdown
        across ALL C B_4 character orbits (35 on C_7^4, 15 on C_5^4) for Plane 1 & Plane 4 handoff!
        """
        inact_map = {int(c_id): int(k_i) for k_i, c_id in enumerate(self.inact_orb_ids.tolist())}
        act_map = {int(c_id): int(c_loc) for c_loc, c_id in enumerate(self.active_orb_ids.tolist())}

        per_orbit: List[Dict[str, Any]] = []
        tot_tr = 0.0
        tot_f2 = 0.0
        tot_las1_tr = 0.0
        sec_tr: Dict[str, float] = {"DC": 0.0, "Active_A4": 0.0, "Z_Gal": 0.0}
        sec_f2: Dict[str, float] = {"DC": 0.0, "Active_A4": 0.0, "Z_Gal": 0.0}
        wt_tr: Dict[str, float] = {}
        wt_f2: Dict[str, float] = {}
        n2_tr: Dict[str, float] = {}
        n2_f2: Dict[str, float] = {}

        for c_id in range(self.C):
            mc = float(self.mult_c[c_id])
            sec = self.chi_sector[c_id]
            w4 = int(self.chi_wt4[c_id])
            n2 = int(self.chi_n2[c_id])
            if c_id in act_map:
                c_loc = act_map[c_id]
                eigs_all = np.concatenate([
                    np.linalg.eigvalsh(0.5 * (Zm + Zm.T)) for Zm in Z_blocks[c_loc]
                ])
                tr_c = float(np.sum(np.maximum(0.0, eigs_all)))
                f2_c = float(np.sum(eigs_all * eigs_all))
                top_ev = float(np.max(eigs_all))
                rank_1e6 = int(np.sum(eigs_all > 1e-6 * max(1.0, top_ev)))
                # Exact Las_1 [0,0] / [1,1] entry of Z_c
                las1_row = 1 if c_id == 0 else 0
                z_las1 = 0.0
                for Q_s, Z_s in zip(self.Q_blocks[c_loc], Z_blocks[c_loc]):
                    rv = Q_s.getrow(las1_row).toarray().ravel()
                    if np.any(rv != 0.0):
                        z_las1 += float(rv @ (Z_s @ rv))
                mode_c = "Las2_kne1"
            else:
                k_i = inact_map[c_id]
                zv = float(z_inact[k_i])
                tr_c = zv
                f2_c = zv * zv
                top_ev = zv
                rank_1e6 = 1 if zv > 1e-9 else 0
                z_las1 = zv
                mode_c = "Las1_scalar"

            w_tr = mc * tr_c
            w_f2 = mc * f2_c
            w_l1 = mc * z_las1
            tot_tr += w_tr
            tot_f2 += w_f2
            tot_las1_tr += w_l1
            sec_tr[sec] = sec_tr.get(sec, 0.0) + w_tr
            sec_f2[sec] = sec_f2.get(sec, 0.0) + w_f2
            wt_tr[f"wt_{w4}"] = wt_tr.get(f"wt_{w4}", 0.0) + w_tr
            wt_f2[f"wt_{w4}"] = wt_f2.get(f"wt_{w4}", 0.0) + w_f2
            n2_tr[f"n2_{n2}"] = n2_tr.get(f"n2_{n2}", 0.0) + w_tr
            n2_f2[f"n2_{n2}"] = n2_f2.get(f"n2_{n2}", 0.0) + w_f2

            per_orbit.append({
                "orbit_id": int(c_id),
                "lee_rep": self.chi_reps_coords[c_id].tolist(),
                "mult": int(round(mc)),
                "sector": sec,
                "wt4": w4,
                "n2": n2,
                "mode": mode_c,
                "z_las1_diag": round(z_las1, 6),
                "trace_single": round(tr_c, 6),
                "trace_weighted": round(w_tr, 6),
                "frob2_weighted": round(w_f2, 6),
                "top_eig": round(top_ev, 6),
                "rank_rel_1e6": rank_1e6,
            })

        for rec in per_orbit:
            rec["trace_share_pct"] = round(100.0 * rec["trace_weighted"] / max(tot_tr, 1e-12), 4)
            rec["frob2_share_pct"] = round(100.0 * rec["frob2_weighted"] / max(tot_f2, 1e-12), 4)

        out = {
            "total_weighted_trace": round(tot_tr, 6),
            "total_weighted_frob2": round(tot_f2, 6),
            "total_weighted_las1_diag_trace": round(tot_las1_tr, 6),
            "non_las1_pair_trace_share_pct": round(100.0 * max(0.0, tot_tr - tot_las1_tr) / max(tot_tr, 1e-12), 4),
            "by_sector_trace_share_pct": {k: round(100.0 * v / max(tot_tr, 1e-12), 4) for k, v in sec_tr.items()},
            "by_sector_frob2_share_pct": {k: round(100.0 * v / max(tot_f2, 1e-12), 4) for k, v in sec_f2.items()},
            "by_wt4_trace_share_pct": {k: round(100.0 * v / max(tot_tr, 1e-12), 4) for k, v in sorted(wt_tr.items())},
            "by_wt4_frob2_share_pct": {k: round(100.0 * v / max(tot_f2, 1e-12), 4) for k, v in sorted(wt_f2.items())},
            "by_n2_trace_share_pct": {k: round(100.0 * v / max(tot_tr, 1e-12), 4) for k, v in sorted(n2_tr.items())},
            "by_n2_frob2_share_pct": {k: round(100.0 * v / max(tot_f2, 1e-12), 4) for k, v in sorted(n2_f2.items())},
            "per_orbit": per_orbit,
        }
        if words is not None:
            out["witness_eval"] = self.verify_dual_on_words(Z_blocks, words, z_inact=z_inact)
        return out

    def build_lovasz_dual_blocks(self) -> Tuple[List[List[np.ndarray]], np.ndarray]:
        th_p = TH5 if self.p == 5 else TH7
        th4 = th_p ** 4
        c0 = 1.0 / (2.0 * math.cos(math.pi / float(self.p)))
        cos_p = np.cos(2.0 * math.pi * np.arange(self.p) / float(self.p))
        dhat_1d = 1.0 + 2.0 * c0 * cos_p
        dhat_1d[self.p // 2] = 0.0
        dhat_1d[self.p - (self.p // 2)] = 0.0

        Z_lov_blocks: List[List[np.ndarray]] = []
        for c_loc, c_id in enumerate(self.active_orb_ids.tolist()):
            ch = self.chi_reps_coords[c_id]
            dh_c = float(np.prod(dhat_1d[ch]))
            M_dim = (self.K + 2) if c_id == 0 else (self.K + 1)
            Zc = np.zeros((M_dim, M_dim), dtype=np.float64)
            if c_id == 0:
                Zc[0, 0] = th4
                Zc[0, 1] = Zc[1, 0] = -self.rtN
                Zc[1, 1] = float(self.N) / th4
            else:
                Zc[0, 0] = dh_c
            Z_lov_blocks.append([(Q_T @ Zc) @ Q for Q_T, Q in zip(self.Q_blocks_T[c_loc], self.Q_blocks[c_loc])])

        Z_lov_inact = np.zeros(self.n_inact, dtype=np.float64)
        for k_i, c_id in enumerate(self.inact_orb_ids.tolist()):
            Z_lov_inact[k_i] = float(np.prod(dhat_1d[self.chi_reps_coords[c_id]]))
        return Z_lov_blocks, Z_lov_inact

    def eval_dual_certificate(
        self,
        Z_b: List[List[np.ndarray]],
        z_inact: np.ndarray,
        s_max_known: Optional[float] = None,
    ) -> Dict[str, Any]:
        """
        Zero-solver-trust evaluation of PSD dual (Z_b >= 0, z_inact >= 0).
        Explicitly separates:
          1. box_las2_ub: rigorous UB on relaxed Las_2^{+, k_ne=1}(C_p^4) via 0 <= y_o <= y_1;
          2. poly_alpha_ub: rigorous UB on classical integer alpha(C_p^4) via exact fractional-knapsack
             combinatorial polynomial P_{Z,tau}(s) < 0 on [ceil(poly_ub), floor(TH_p^4)]!
        """
        th_p = TH5 if self.p == 5 else TH7
        s_cap = (th_p ** 4 + 0.05) if s_max_known is None else float(s_max_known)
        AZ = self.adjoint_A_blocks(Z_b)
        if self.n_inact > 0:
            AZ += self.adjoint_inact_las1(z_inact)
        z00 = self.extract_dc_00(Z_b)
        az0 = float(AZ[self.oid_1])

        pos_sum = float(np.sum(np.maximum(0.0, AZ[1:])))
        denom_box = -az0 - pos_sum
        box_ub = (float(self.N) * z00 / denom_box) if denom_box > 1e-12 else float("inf")

        az2 = AZ[self.base_oid2 : self.base_oid3]
        az3 = AZ[self.base_oid3 : self.base_oid4]
        az4 = AZ[self.base_oid4 :]

        def opt_tau_delta(az_k: np.ndarray, m_k: np.ndarray, cap_m: float) -> Tuple[float, float]:
            pos = az_k > 0.0
            if not bool(np.any(pos)):
                return 0.0, 0.0
            a_p = az_k[pos]
            m_p = m_k[pos]
            if float(np.sum(m_p)) <= cap_m:
                return 0.0, float(np.sum(a_p)) * (1.0 + 1e-12)
            ratios = a_p / m_p
            ord_r = np.argsort(-ratios)
            cum_m = np.cumsum(m_p[ord_r])
            idx = min(int(np.searchsorted(cum_m, cap_m)), len(ord_r) - 1)
            tau_v = float(ratios[ord_r[idx]])
            excess = np.maximum(0.0, az_k - tau_v * m_k)
            delta_v = float(np.sum(excess)) * (1.0 + 1e-12)
            return tau_v, delta_v

        s_ref = float(int(math.floor(th_p ** 4)))
        tau2, del2 = opt_tau_delta(az2, self.m_comb_2, s_ref - 1.0)
        tau3, del3 = opt_tau_delta(az3, self.m_comb_3, 0.5 * (s_ref - 1.0) * (s_ref - 2.0))
        tau4, del4 = opt_tau_delta(az4, self.m_comb_4, 0.25 * (s_ref - 1.0) * (s_ref - 2.0) * (s_ref - 3.0))
        az0_eff = az0 + del2 + del3 + del4

        def P(s: float) -> float:
            return (
                z00
                + az0_eff * (s / float(self.N))
                + tau2 * (s * (s - 1.0) / float(self.N))
                + tau3 * (s * (s - 1.0) * (s - 2.0) / (2.0 * float(self.N)))
                + tau4 * (s * (s - 1.0) * (s - 2.0) * (s - 3.0) / (4.0 * float(self.N)))
            )

        grid = np.linspace(1.0, s_cap, 4000)
        vals = np.array([P(float(sv)) for sv in grid], dtype=np.float64)
        if float(vals[-1]) >= 0.0:
            poly_ub = float("inf")
        else:
            pos_idx = np.where(vals >= 0.0)[0]
            if len(pos_idx) == 0:
                poly_ub = 1.0
            else:
                lo = float(grid[int(pos_idx[-1])])
                hi = float(grid[int(pos_idx[-1]) + 1])
                for _ in range(44):
                    mid = 0.5 * (lo + hi)
                    if P(mid) >= 0.0:
                        lo = mid
                    else:
                        hi = mid
                poly_ub = hi
                for s_int in range(int(math.ceil(poly_ub)), int(math.floor(s_cap)) + 1):
                    if P(float(s_int)) >= 0.0:
                        poly_ub = float("inf")
                        break

        return {
            "box_las2_ub": box_ub,
            "poly_alpha_ub": poly_ub,
            "pos_sum_AZ": pos_sum,
            "P_at_th4": float(P(th_p ** 4)),
            "tau_234": [tau2, tau3, tau4],
            "delta_234": [del2, del3, del4],
            "z00": z00,
            "neg_az0": -az0,
        }

    def solve_fixed_iter_admm(
        self,
        opt_iters: int = 1200,
        feas_iters: int = 200,
        rho_init: float = 4.0,
        alpha_relax: float = 1.65,
        check_every: int = 200,
        y_anchor_witness: Optional[np.ndarray] = None,
        known_primal_lb: float = 0.0,
        verbose: bool = True,
    ) -> Dict[str, Any]:
        """
        100% FIXED-ITERATION exact FULL-Parseval ADMM for k_ne = 1 Las_2^+(C_p^{box 4}).
        Certifies BOTH:
          - Zero-solver-trust primal feasibility lower bound `primal_lb_las2` (min_eig >= 0 on ALL orbits!),
          - Zero-solver-trust dual UBs:
              1. `box_las2_ub` (relaxed Las_2^{+, k_ne=1}, tightened via explicit PSD Lovasz-Rank-2 polisher!),
              2. `poly_alpha_ub` (classical integer alpha(C_p^4) via exact fractional-knapsack polynomial!).
        """
        t0 = time.perf_counter()
        pol_basis = self.build_lovasz_polisher_basis()
        y_int = self.build_interior_classical_y()
        if y_anchor_witness is not None:
            y_anchor = y_int
            Bi = self.forward_A_blocks(y_anchor, add_C0=True)
            min_ev_int = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for orb in Bi for M in orb)
            for w_int in (0.01, 0.05, 0.10, 0.25, 1.0):
                y_try = (1.0 - w_int) * y_anchor_witness + w_int * y_int
                Bi_try = self.forward_A_blocks(y_try, add_C0=True)
                ev_try = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for orb in Bi_try for M in orb)
                if ev_try > 1e-8:
                    y_anchor, Bi, min_ev_int = y_try, Bi_try, ev_try
                    break
        else:
            y_anchor = y_int
            Bi = self.forward_A_blocks(y_anchor, add_C0=True)
            min_ev_int = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for orb in Bi for M in orb)
        assert min_ev_int > 1e-8, f"Interior anchor not PD: {min_ev_int}"

        y = y_anchor.copy()
        A_b = self.forward_A_blocks(y, add_C0=True)
        X_b = [[self._psd_proj(M, 0.0) for M in orb] for orb in A_b]
        U_b = [[np.zeros_like(M) for M in orb] for orb in X_b]
        a_in = self.forward_inact_las1(y) if self.n_inact > 0 else np.zeros(0, dtype=np.float64)
        x_in = np.maximum(0.0, a_in)
        u_in = np.zeros_like(x_in)
        rho = float(rho_init)

        best_raw_box_ub = float("inf")
        best_box_ub = float("inf")
        best_strict_box_ub = float("inf")
        best_poly_ub = float("inf")
        best_z_ev_box = 0.0
        best_z_ev_poly = 0.0
        best_Z_box_raw: Optional[Tuple[List[List[np.ndarray]], np.ndarray]] = None
        best_Z_poly: Optional[Tuple[List[List[np.ndarray]], np.ndarray]] = None
        best_meta_poly: Dict[str, Any] = {}
        history: List[Dict[str, Any]] = []

        def eval_dual_now(U_cur: List[List[np.ndarray]], u_in_cur: np.ndarray, rho_v: float):
            Z_b = [[self._psd_proj(-rho_v * U_m, 0.0) for U_m in orb] for orb in U_cur]
            z_in = np.maximum(0.0, -rho_v * u_in_cur) if len(u_in_cur) > 0 else np.zeros(0, dtype=np.float64)
            z_ev = min(float(np.linalg.eigvalsh(0.5 * (Zm + Zm.T))[0]) for orb in Z_b for Zm in orb)
            if len(z_in) > 0:
                z_ev = min(z_ev, float(np.min(z_in)))
            if z_ev < -1e-11:
                return None, None, z_ev, None
            if z_ev < 0.0:
                sh = -z_ev + 1e-13
                for orb in Z_b:
                    for Zm in orb:
                        Zm[np.diag_indices_from(Zm)] += sh
                z_ev = min(float(np.linalg.eigvalsh(0.5 * (Zm + Zm.T))[0]) for orb in Z_b for Zm in orb)
                if len(z_in) > 0:
                    z_ev = min(z_ev, float(np.min(z_in)))
                if z_ev < 0.0:
                    return None, None, z_ev, None
            pol_est = self.polish_dual_for_box_ub(Z_b, z_in, pol_basis, build_explicit_Z=False)
            ev_d = pol_est["base_eval"] if pol_basis is not None else pol_est["best_eval"]
            return ev_d, pol_est, z_ev, (Z_b, z_in)

        for it in range(1, opt_iters + 1):
            dZ_b = [
                [X_b[c][b] - A_b[c][b] - U_b[c][b] for b in range(len(X_b[c]))]
                for c in range(self.n_active)
            ]
            rhs = self.D_diag * y + self.adjoint_A_blocks(dZ_b)
            if self.n_inact > 0:
                rhs += self.adjoint_inact_las1(x_in - a_in - u_in)
            rhs[self.oid_1] += float(self.N) / rho
            y = np.maximum(0.0, rhs / self.D_diag)
            y[1:] = np.minimum(y[1:], float(y[self.oid_1]))

            A_b = self.forward_A_blocks(y, add_C0=True)
            r_sq = 0.0
            s_sq = 0.0
            for c_loc, c_id in enumerate(self.active_orb_ids.tolist()):
                mc = self.mult_c[c_id]
                for b_i in range(len(A_b[c_loc])):
                    Mh = alpha_relax * A_b[c_loc][b_i] + (1.0 - alpha_relax) * X_b[c_loc][b_i]
                    Xn = self._psd_proj(Mh + U_b[c_loc][b_i], 0.0)
                    dX = Xn - X_b[c_loc][b_i]
                    R = A_b[c_loc][b_i] - Xn
                    U_b[c_loc][b_i] += Mh - Xn
                    X_b[c_loc][b_i] = Xn
                    r_sq += mc * float(np.sum(R * R))
                    s_sq += mc * float(np.sum(dX * dX))
            if self.n_inact > 0:
                a_in = self.forward_inact_las1(y)
                mh_in = alpha_relax * a_in + (1.0 - alpha_relax) * x_in
                xn_in = np.maximum(0.0, mh_in + u_in)
                dx_in = xn_in - x_in
                r_in = a_in - xn_in
                u_in += mh_in - xn_in
                x_in = xn_in
                mc_in = self.mult_c[self.inact_orb_ids]
                r_sq += float(np.sum(mc_in * r_in * r_in))
                s_sq += float(np.sum(mc_in * dx_in * dx_in))

            p_res = math.sqrt(r_sq)
            d_res = rho * math.sqrt(s_sq)
            if it % 20 == 0 and it < opt_iters - 80:
                if p_res > 2.0 * d_res:
                    rho *= 1.25
                    for orb in U_b:
                        for Um in orb:
                            Um /= 1.25
                    if len(u_in) > 0:
                        u_in /= 1.25
                elif d_res > 2.0 * p_res:
                    rho /= 1.25
                    for orb in U_b:
                        for Um in orb:
                            Um *= 1.25
                    if len(u_in) > 0:
                        u_in *= 1.25

            if it % check_every == 0 or it == opt_iters:
                ev_d, pol_est, z_ev, Z_now = eval_dual_now(U_b, u_in, rho)
                raw_bub = ev_d["box_las2_ub"] if ev_d is not None else float("inf")
                pol_bub = (
                    pol_est["best_box_ub_est"]
                    if (pol_est is not None and pol_basis is not None)
                    else raw_bub
                )
                str_bub = (
                    pol_est["strict_zero_leak_box_ub"]
                    if (pol_est is not None and pol_basis is not None and pol_est["strict_zero_leak_box_ub"] is not None)
                    else float("inf")
                )
                pub_now = ev_d["poly_alpha_ub"] if ev_d is not None else float("inf")

                if raw_bub < best_raw_box_ub:
                    best_raw_box_ub = raw_bub
                if str_bub < best_strict_box_ub:
                    best_strict_box_ub = str_bub
                if pol_bub < best_box_ub and Z_now is not None:
                    best_box_ub = pol_bub
                    best_z_ev_box = z_ev
                    best_Z_box_raw = Z_now
                if pub_now < best_poly_ub and Z_now is not None:
                    best_poly_ub = pub_now
                    best_z_ev_poly = z_ev
                    best_Z_poly = Z_now
                    best_meta_poly = ev_d if ev_d is not None else {}

                obj_now = float(self.N * y[self.oid_1])
                r0_now = (
                    float(self.N) * ev_d["z00"] / ev_d["neg_az0"]
                    if (ev_d is not None and ev_d["neg_az0"] > 1e-12)
                    else float("inf")
                )
                history.append({
                    "iter": int(it),
                    "rho": round(rho, 4),
                    "primal_raw": round(obj_now, 6),
                    "dual_r0_raw": round(r0_now, 6) if math.isfinite(r0_now) else None,
                    "p_res": float(f"{p_res:.3e}"),
                    "d_res": float(f"{d_res:.3e}"),
                    "raw_box_ub_now": round(raw_bub, 6) if math.isfinite(raw_bub) else None,
                    "pol_box_ub_now": round(pol_bub, 6) if math.isfinite(pol_bub) else None,
                    "strict_box_ub_now": round(str_bub, 6) if math.isfinite(str_bub) else None,
                    "poly_alpha_ub_now": round(pub_now, 6) if math.isfinite(pub_now) else None,
                    "best_box_las2_ub": round(best_box_ub, 6) if math.isfinite(best_box_ub) else None,
                    "best_poly_alpha_ub": round(best_poly_ub, 6) if math.isfinite(best_poly_ub) else None,
                })
                if verbose:
                    rbs = f"{raw_bub:.6f}" if math.isfinite(raw_bub) else "n/a"
                    pbs = f"{pol_bub:.6f}" if math.isfinite(pol_bub) else "n/a"
                    sbs = f"{str_bub:.6f}" if math.isfinite(str_bub) else "n/a"
                    ps = f"{pub_now:.6f}" if math.isfinite(pub_now) else "n/a"
                    print(
                        f"    [k_ne=1 C_{self.p}^4 ({self.active_mode}) it={it:4d} {time.perf_counter()-t0:5.1f}s rho={rho:5.2f}] "
                        f"obj={obj_now:.5f} r0={r0_now:.5f} | p={p_res:.2e} d={d_res:.2e} | "
                        f"box_raw={rbs} box_pol={pbs} strict0={sbs} | poly={ps}"
                    )

        # Explicitly construct & zero-solver-trust verify the Lovasz-polished PSD dual Z_pol >= 0!
        best_Z_box_pol: Optional[Tuple[List[List[np.ndarray]], np.ndarray]] = best_Z_box_raw
        best_meta_box: Dict[str, Any] = {}
        pol_eps_best = [0.0, 0.0, 0.0]
        pol_eps_strict = [0.0, 0.0, 0.0]
        strict_box_cert: Optional[float] = None
        if best_Z_box_raw is not None:
            pol_res = self.polish_dual_for_box_ub(
                best_Z_box_raw[0], best_Z_box_raw[1], pol_basis, build_explicit_Z=True
            )
            best_meta_box = pol_res["best_eval"]
            best_box_ub = float(best_meta_box["box_las2_ub"])
            if pol_res["min_eig_Z_pol"] is not None:
                best_z_ev_box = float(pol_res["min_eig_Z_pol"])
            best_Z_box_pol = pol_res["Z_pol"]
            pol_eps_best = pol_res["eps_best"]
            pol_eps_strict = pol_res["eps_strict"]
            strict_box_cert = pol_res["strict_zero_leak_box_ub"]
            # Check if polished dual ALSO improves poly_alpha_ub!
            if float(best_meta_box["poly_alpha_ub"]) < best_poly_ub:
                best_poly_ub = float(best_meta_box["poly_alpha_ub"])
                best_z_ev_poly = best_z_ev_box
                best_Z_poly = best_Z_box_pol
                best_meta_poly = best_meta_box

        # Fixed-iter primal feasibility polish + exact interior blend against y_anchor -> zero-solver-trust primal LB!
        obj_cap = min(float(self.N * y[self.oid_1]), best_box_ub) if math.isfinite(best_box_ub) else float(self.N * y[self.oid_1])

        def exact_interior_blend(y_cand: np.ndarray) -> Tuple[np.ndarray, float, float, float]:
            Ac = self.forward_A_blocks(y_cand, add_C0=True)
            ev_c = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for orb in Ac for M in orb)
            ev_in_c = float(np.min(self.forward_inact_las1(y_cand))) if self.n_inact > 0 else 1.0
            if ev_c >= 1e-10 and ev_in_c >= 1e-10:
                lam = 0.0
            else:
                lo_l, hi_l = 0.0, 1.0
                a_in_cand = self.forward_inact_las1(y_cand) if self.n_inact > 0 else np.zeros(0)
                a_in_anc = self.forward_inact_las1(y_anchor) if self.n_inact > 0 else np.zeros(0)
                for _ in range(44):
                    mid = 0.5 * (lo_l + hi_l)
                    ok_m = True
                    if self.n_inact > 0 and float(np.min((1.0 - mid) * a_in_cand + mid * a_in_anc)) < 1e-10:
                        ok_m = False
                    if ok_m:
                        for c_loc in range(self.n_active):
                            for b_i in range(len(Ac[c_loc])):
                                Bm = (1.0 - mid) * Ac[c_loc][b_i] + mid * Bi[c_loc][b_i]
                                if float(np.linalg.eigvalsh(0.5 * (Bm + Bm.T))[0]) < 1e-10:
                                    ok_m = False
                                    break
                            if not ok_m:
                                break
                    if ok_m:
                        hi_l = mid
                    else:
                        lo_l = mid
                lam = hi_l
            y_b = (1.0 - lam) * y_cand + lam * y_anchor
            Ab = self.forward_A_blocks(y_b, add_C0=True)
            mev = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for orb in Ab for M in orb)
            min_in = float(np.min(self.forward_inact_las1(y_b))) if self.n_inact > 0 else 0.0
            assert mev >= 0.0 and min_in >= -1e-12 and float(np.min(y_b)) >= 0.0
            return y_b, lam, mev, float(self.N * y_b[self.oid_1])

        # Candidate 1: direct blend of final ADMM iterate y
        y_c1, lam1, mev1, obj1 = exact_interior_blend(y)

        # Candidate 2: feasibility-polished yf (pure feasibility projection with gentle 2e-7 floor, no upward push!)
        feas_floor = 2e-7
        yf = 0.998 * y + 0.002 * y_anchor
        Af_b = self.forward_A_blocks(yf, add_C0=True)
        Xf_b = [[self._psd_proj(M, feas_floor) for M in orb] for orb in Af_b]
        Uf_b = [[np.zeros_like(M) for M in orb] for orb in Xf_b]
        af_in = self.forward_inact_las1(yf) if self.n_inact > 0 else np.zeros(0, dtype=np.float64)
        xf_in = np.maximum(feas_floor, af_in)
        uf_in = np.zeros_like(xf_in)
        for _ in range(feas_iters):
            dZf = [[Xf_b[c][b] - Af_b[c][b] - Uf_b[c][b] for b in range(len(Xf_b[c]))] for c in range(self.n_active)]
            rhs_f = self.D_diag * yf + self.adjoint_A_blocks(dZf)
            if self.n_inact > 0:
                rhs_f += self.adjoint_inact_las1(xf_in - af_in - uf_in)
            yf = np.maximum(0.0, rhs_f / self.D_diag)
            if float(self.N * yf[self.oid_1]) > obj_cap:
                yf[self.oid_1] = obj_cap / float(self.N)
            yf[1:] = np.minimum(yf[1:], float(yf[self.oid_1]))
            Af_b = self.forward_A_blocks(yf, add_C0=True)
            for c_loc in range(self.n_active):
                for b_i in range(len(Af_b[c_loc])):
                    Mh = alpha_relax * Af_b[c_loc][b_i] + (1.0 - alpha_relax) * Xf_b[c_loc][b_i]
                    Xn = self._psd_proj(Mh + Uf_b[c_loc][b_i], feas_floor)
                    Uf_b[c_loc][b_i] += Mh - Xn
                    Xf_b[c_loc][b_i] = Xn
            if self.n_inact > 0:
                af_in = self.forward_inact_las1(yf)
                mh_in = alpha_relax * af_in + (1.0 - alpha_relax) * xf_in
                xn_in = np.maximum(feas_floor, mh_in + uf_in)
                uf_in += mh_in - xn_in
                xf_in = xn_in

        # Also test direct blend against deep interior y_int (in case y_int has larger min_eig than y_anchor!)
        B_deep = self.forward_A_blocks(y_int, add_C0=True)
        a_in_deep = self.forward_inact_las1(y_int) if self.n_inact > 0 else np.zeros(0)

        def exact_blend_pair(y_cand: np.ndarray, y_ref: np.ndarray, B_ref: List[List[np.ndarray]], a_in_ref: np.ndarray):
            Ac = self.forward_A_blocks(y_cand, add_C0=True)
            ev_c = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for orb in Ac for M in orb)
            ev_in_c = float(np.min(self.forward_inact_las1(y_cand))) if self.n_inact > 0 else 1.0
            if ev_c >= 1e-10 and ev_in_c >= 1e-10:
                lam = 0.0
            else:
                lo_l, hi_l = 0.0, 1.0
                a_in_cand = self.forward_inact_las1(y_cand) if self.n_inact > 0 else np.zeros(0)
                for _ in range(44):
                    mid = 0.5 * (lo_l + hi_l)
                    ok_m = True
                    if self.n_inact > 0 and float(np.min((1.0 - mid) * a_in_cand + mid * a_in_ref)) < 1e-10:
                        ok_m = False
                    if ok_m:
                        for c_loc in range(self.n_active):
                            for b_i in range(len(Ac[c_loc])):
                                Bm = (1.0 - mid) * Ac[c_loc][b_i] + mid * B_ref[c_loc][b_i]
                                if float(np.linalg.eigvalsh(0.5 * (Bm + Bm.T))[0]) < 1e-10:
                                    ok_m = False
                                    break
                            if not ok_m:
                                break
                    if ok_m:
                        hi_l = mid
                    else:
                        lo_l = mid
                lam = hi_l
            y_b = (1.0 - lam) * y_cand + lam * y_ref
            Ab = self.forward_A_blocks(y_b, add_C0=True)
            mev = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for orb in Ab for M in orb)
            min_in = float(np.min(self.forward_inact_las1(y_b))) if self.n_inact > 0 else 0.0
            assert mev >= 0.0 and min_in >= -1e-12 and float(np.min(y_b)) >= 0.0
            return y_b, lam, mev, float(self.N * y_b[self.oid_1])

        y_c2, lam2, mev2, obj2 = exact_interior_blend(yf)
        y_c3, lam3, mev3, obj3 = exact_blend_pair(yf, y_int, B_deep, a_in_deep)
        y_c4, lam4, mev4, obj4 = exact_blend_pair(y, y_int, B_deep, a_in_deep)
        best_primal_cand = max(
            [(obj1, y_c1, lam1, mev1), (obj2, y_c2, lam2, mev2), (obj3, y_c3, lam3, mev3), (obj4, y_c4, lam4, mev4)],
            key=lambda t: t[0],
        )
        primal_lb_las2, y_cert, lam_b, min_ev_c = best_primal_cand

        box_viol_cert = float(np.max(y_cert[1:] - y_cert[self.oid_1]))
        assert box_viol_cert <= 1e-15

        primal_lb_total = max(primal_lb_las2, float(known_primal_lb))
        best_cert_ub = min(best_poly_ub, best_box_ub)
        min_z_ev_both = min(best_z_ev_box, best_z_ev_poly)
        rak5_cert = rak5.verify_unrestricted_bd_las2_certificate(
            p=self.p,
            d=4,
            primal_lb=primal_lb_total,
            poly_alpha_ub=best_poly_ub if math.isfinite(best_poly_ub) else None,
            box_las2_ub=best_box_ub if math.isfinite(best_box_ub) else None,
            min_eig_Z=min_z_ev_both,
            s19_3_imag_err=self.max_imag_err,
            box_bound_viol=max(0.0, box_viol_cert),
            working_set_mib=self.working_set_mib,
            is_kne1_truncated=True,
            claims_theta_without_g3=False,
        )

        return {
            "p": self.p,
            "d": 4,
            "N": self.N,
            "pair_truncation": "pure_k_ne_eq_1",
            "K_1_pairs": self.K,
            "K_full_pairs": self.K_full,
            "active_mode": self.active_mode,
            "n_active_orbits": self.n_active,
            "n_active_chars": int(round(float(np.sum(self.mult_c[self.active_c])))),
            "opt_iters": int(opt_iters),
            "feas_iters": int(feas_iters),
            "primal_lb_las2_certified": round(primal_lb_las2, 6),
            "primal_lb_las2_root4": round(primal_lb_las2 ** 0.25, 6),
            "primal_blend_lambda": round(lam_b, 6),
            "primal_min_eig_all_orbits": float(min_ev_c),
            "known_classical_lb": round(float(known_primal_lb), 6),
            "certified_raw_box_las2_ub": round(best_raw_box_ub, 6) if math.isfinite(best_raw_box_ub) else None,
            "certified_box_las2_ub": round(best_box_ub, 6) if math.isfinite(best_box_ub) else None,
            "root4_box_las2_ub": round(best_box_ub ** 0.25, 6) if math.isfinite(best_box_ub) else None,
            "certified_strict_zero_leak_box_ub": strict_box_cert,
            "lovasz_polisher_eps_best": pol_eps_best,
            "lovasz_polisher_eps_strict": pol_eps_strict,
            "certified_poly_alpha_ub": round(best_poly_ub, 6) if math.isfinite(best_poly_ub) else None,
            "root4_poly_alpha_ub": round(best_poly_ub ** 0.25, 6) if math.isfinite(best_poly_ub) else None,
            "certified_dual_ub": round(best_cert_ub, 6) if math.isfinite(best_cert_ub) else None,
            "dual_min_eig_Z_box": float(best_z_ev_box),
            "dual_min_eig_Z_poly": float(best_z_ev_poly),
            "dual_pos_sum_AZ_box_pol": round(float(best_meta_box.get("pos_sum_AZ", 0.0)), 6),
            "dual_tau_234_poly": [float(f"{x:.3e}") for x in best_meta_poly.get("tau_234", [0.0, 0.0, 0.0])],
            "dual_delta_234_poly": [round(float(x), 6) for x in best_meta_poly.get("delta_234", [0.0, 0.0, 0.0])],
            "box_bound_viol": float(max(0.0, box_viol_cert)),
            "history": history,
            "rak5_certificate": rak5_cert,
            "_Z_box_pol": best_Z_box_pol,
            "_Z_poly": best_Z_poly,
            "_y_cert": y_cert,
            "_y_final": y,
        }


def _self_test() -> None:
    import json

    print("=" * 80)
    print("b4_kne1_las2_engine.py Self-Test (v2: rak5 + Lovasz-Rank-2 PSD Dual Polisher!)")
    print("=" * 80)

    eng5 = UnrestrictedB4Kne1Las2Engine(p=5, active_mode="full", chunk_cp=128)
    w25 = np.array([[a, b, (2 * a) % 5, (2 * b) % 5] for a in range(5) for b in range(5)], dtype=np.int64)
    y25 = eng5.empirical_y_from_words(w25)
    B25 = eng5.forward_A_blocks(y25, add_C0=True)
    ev25 = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for o in B25 for M in o)
    print(
        f"[C_5^4 k_ne=1 FULL 15/15] setup={eng5.setup_s:.2f}s | K1={eng5.K}/{eng5.K_full}, n_cp={eng5.n_cp}, "
        f"vars={eng5.n_vars:,}, ws={eng5.working_set_mib} MiB | pars={eng5.parseval_err:.1e} | y25_ev={ev25:.2e}"
    )
    r5 = eng5.solve_fixed_iter_admm(
        opt_iters=1000, feas_iters=120, rho_init=2.0, check_every=200,
        y_anchor_witness=y25, known_primal_lb=25.0, verbose=True
    )
    print(
        f"  C_5^4 FULL 15/15 SANDWICH: primal={r5['primal_lb_las2_certified']:.6f}, "
        f"box_raw={r5['certified_raw_box_las2_ub']:.6f}, box_pol={r5['certified_box_las2_ub']:.6f}, "
        f"strict0={r5['certified_strict_zero_leak_box_ub']}, poly={r5['certified_poly_alpha_ub']:.6f} | "
        f"rak5_valid={r5['rak5_certificate']['valid']}, g1_pass={r5['rak5_certificate']['g1_calibration_pass']}"
    )

    eng7 = UnrestrictedB4Kne1Las2Engine(p=7, active_mode="full", chunk_cp=256)
    with open("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k4_108.json", "r", encoding="utf-8") as fh:
        w108 = np.array(json.load(fh)["words"], dtype=np.int64)
    y108 = eng7.empirical_y_from_words(w108)
    print(
        f"\n[C_7^4 k_ne=1 FULL 35/35] setup={eng7.setup_s:.2f}s | K1={eng7.K}/{eng7.K_full}, n_cp={eng7.n_cp}, "
        f"vars={eng7.n_vars:,}, ws={eng7.working_set_mib} MiB | pars={eng7.parseval_err:.1e}"
    )
    r7 = eng7.solve_fixed_iter_admm(
        opt_iters=600, feas_iters=100, rho_init=3.0, check_every=200,
        y_anchor_witness=y108, known_primal_lb=108.0, verbose=True
    )
    print(
        f"  C_7^4 FULL 35/35 (600 iters) SANDWICH: primal={r7['primal_lb_las2_certified']:.6f}, "
        f"box_raw={r7['certified_raw_box_las2_ub']:.6f}, box_pol={r7['certified_box_las2_ub']:.6f}, "
        f"strict0={r7['certified_strict_zero_leak_box_ub']}, poly={r7['certified_poly_alpha_ub']:.6f} | "
        f"rak5_valid={r7['rak5_certificate']['valid']}"
    )


if __name__ == "__main__":
    _self_test()
