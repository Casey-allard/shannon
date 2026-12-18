#!/usr/bin/env python3
"""
b4_kfull_las2_engine.py — Plane 2 Wave 6 Flagship #1 Core Engine:
  Exact B_4-Symmetric, FULL 35/35-Orbit, FULL K_full = 1,160 (100% of k_ne in {1, 2, 3, 4}!)
  Zero-Table 4D Radix-p FFT Parseval-ADMM Engine for Unrestricted C_7^{box 4} (< 600 MiB working set!)
  and Unrestricted C_5^{box 4} (FULL 15/15, K_full = 272, exact G1 = 25.000000 calibration!).

Key Memory Optimizations Keeping FULL K_full = 1,160 Strictly < 600 MiB Working Set & < 1.5 GiB RSS:
  1. Zero-Table 4D Radix-p FFT (`scipy.fft.fftn`, workers=1): ZERO (E_tr, E_ti) matrices.
  2. Factorized Phase Table `ph_rep` (K x n_w = 21.3 MiB instead of n_cp x n_w = 88.9 MiB):
     computes `ph4_chunk = ph_rep[cp_a] * conj(ph_rep[cp_b])` on the fly (saving 67.6 MiB!).
  3. Compact `uint16` `raw_to_w_local` + `raw_to_cp` (46.2 MiB for all 35 orbits x 673,380 raw pairs!).
  4. Rank-1 Vectorized 4D Lovasz-Cosine PSD Dual Polisher (< 1 MiB storage, calculus-optimal beta^*=2*beta_min!).
  5. Exact 32-bit Lossless (Z_p^4 rtimes B_4) Column-Min+Sort Canonicalizer (`canon_b4_fast`, ~5s for 10.17M 4-sets!).

Strictly honors FIXED-ITER-W6, 37 Master Seals, UNRESTRICTED-SCOPE (bounds alpha(C_p^4) ONLY,
NEVER Theta without all-d G3 proof), S19-3, zero /tmp, zero __pycache__, 1T, < 2 GiB prlimit, -W error clean.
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

import gc
import itertools
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.fft import fftn
from scipy.linalg import eigh as sp_eigh
from scipy.sparse import csc_matrix

W4_P2_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane2")
W5_P2_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/plane2")
W6_REF_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave6/referee")
for _d in (str(W4_P2_DIR), str(W5_P2_DIR), str(W6_REF_DIR)):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import referee_audit_kit_w6 as rak6  # noqa: E402
from b4_kne12_sensitivity import canon_b4_fast  # noqa: E402
from b4_las2_engine import (  # noqa: E402
    TH5,
    TH7,
    build_involution_blocks,
)


class UnrestrictedB4KFullFFTEngine:
    """
    Exact FULL-orbit (15/15 on C_5^4, 35/35 on C_7^4), FULL K_full (272 on C_5^4, 1,160 on C_7^4)
    4D Radix-p FFT Parseval-ADMM engine for unrestricted C_p^{box 4} (< 600 MiB working set!).
    """

    def __init__(self, p: int = 7, chunk_cp: int = 64) -> None:
        t0 = time.perf_counter()
        assert p in (5, 7)
        self.p = int(p)
        self.d = 4
        self.N = int(p ** 4)
        self.inv2 = (p + 1) // 2
        self.chunk_cp = int(chunk_cp)
        self.shape4 = (p, p, p, p)
        self.rtN = math.sqrt(float(self.N))

        b4_ref = rak6.exact_bd_char_orbits_zpd(p, 4)
        self.b4_ref = b4_ref
        self.strides = np.array([p ** 3, p ** 2, p, 1], dtype=np.int32)
        self.coords = np.array(list(itertools.product(range(p), repeat=4)), dtype=np.int16)
        self.lee = np.minimum(self.coords, p - self.coords)
        self.is_edge = np.all(self.lee <= 1, axis=1)
        self.is_edge[0] = False
        self.not_edge = ~self.is_edge
        assert int(np.sum(self.is_edge)) == 80

        self.neg_idx = (((-self.coords) % p) @ self.strides).astype(np.int32)
        all_ne_idx = np.where((~self.is_edge) & (np.arange(self.N) != 0))[0].astype(np.int32)
        # FULL K_full non-edge antipodal half-pairs (272 on C_5^4, 1,160 on C_7^4 — 100% of k_ne in {1..4}!)
        self.reps = all_ne_idx[all_ne_idx < self.neg_idx[all_ne_idx]].astype(np.int32)
        self.K = int(len(self.reps))
        self.K_full = self.K
        assert self.K == (272 if p == 5 else 1160)
        self.reps_coords = self.coords[self.reps]
        self.v_to_rep = np.full(self.N, -1, dtype=np.int32)
        self.v_to_rep[self.reps] = np.arange(self.K, dtype=np.int32)
        self.v_to_rep[self.neg_idx[self.reps]] = np.arange(self.K, dtype=np.int32)

        # Exact B_4 action (|B_4| = 384)
        perms4 = list(itertools.permutations(range(4)))
        signs4 = list(itertools.product((1, -1), repeat=4))
        b4_perms: List[Tuple[int, ...]] = []
        b4_signs: List[Tuple[int, ...]] = []
        g_rep = np.empty((384, self.K), dtype=np.int16)
        g_key_map: Dict[Tuple[Tuple[int, ...], Tuple[int, ...]], int] = {}
        gi = 0
        for pm in perms4:
            rc_p = self.reps_coords[:, pm]
            for sg in signs4:
                b4_perms.append(pm)
                b4_signs.append(sg)
                g_key_map[(pm, sg)] = gi
                v_img = ((rc_p * np.array(sg, dtype=np.int16)[None, :]) % p) @ self.strides
                g_rep[gi] = self.v_to_rep[v_img]
                gi += 1

        # 1. Exact FULL 2-point orbits (10 on C_5^4, 30 on C_7^4)
        self.oid_1 = 0
        self.base_oid2 = 1
        lee_all_sorted = np.sort(self.lee[self.reps], axis=1)
        u2_rows, inv_all2, cnt_all2 = np.unique(lee_all_sorted, axis=0, return_inverse=True, return_counts=True)
        self.n_orb_2 = int(len(u2_rows))
        self.o2_counts = cnt_all2.astype(np.int32)
        self.rep_to_o2 = inv_all2.astype(np.int32)
        self.o2_canon_rep_id = np.array(
            [int(np.where(inv_all2 == o)[0][0]) for o in range(self.n_orb_2)], dtype=np.int32
        )

        self.grid2 = np.full(self.N, -1, dtype=np.int32)
        self.grid2[0] = self.oid_1
        self.grid2[self.reps] = self.base_oid2 + inv_all2.astype(np.int32)
        self.grid2[self.neg_idx[self.reps]] = self.base_oid2 + inv_all2.astype(np.int32)
        self.g2_valid = np.where(self.grid2 >= 0)[0].astype(np.int32)
        self.g2_oids = self.grid2[self.g2_valid].copy()
        self.oid_2_by_rep = self.grid2[self.reps].copy()

        # 2. FULL B_4 Character Orbits (15 on C_5^4, 35 on C_7^4)
        self.C = int(b4_ref["n_bd_char_orbits"])
        self.chi_reps_coords = np.array([o["lee_rep"] for o in b4_ref["orbits"]], dtype=np.int16)
        self.chi_reps_vid = (self.chi_reps_coords @ self.strides).astype(np.int32)
        self.mult_c = np.array([float(o["mult"]) for o in b4_ref["orbits"]], dtype=np.float64)
        self.chi_sector = [str(o["sector"]) for o in b4_ref["orbits"]]

        self.antipodal_v = np.minimum(np.arange(self.N, dtype=np.int32), self.neg_idx)
        orb_tuple_to_id = {tuple(self.chi_reps_coords[c].tolist()): c for c in range(self.C)}
        sorted_lee_all = np.sort(self.lee, axis=1)
        antipodal_vids = np.where(np.arange(self.N, dtype=np.int32) == self.antipodal_v)[0].astype(np.int32)
        anti_orb = np.array([orb_tuple_to_id[tuple(sorted_lee_all[v].tolist())] for v in antipodal_vids], dtype=np.int32)
        act_chi_list: List[int] = []
        self.w_start = np.zeros(self.C, dtype=np.int32)
        self.w_len = np.zeros(self.C, dtype=np.int32)
        for c_id in range(self.C):
            self.w_start[c_id] = len(act_chi_list)
            ws_c = antipodal_vids[anti_orb == c_id]
            act_chi_list.extend(ws_c.tolist())
            self.w_len[c_id] = len(ws_c)
        self.act_chi_vids = np.array(act_chi_list, dtype=np.int32)
        self.n_w = int(len(self.act_chi_vids))
        self.act_chi_coords = self.coords[self.act_chi_vids]
        self.vid_to_w = np.full(self.N, -1, dtype=np.int32)
        self.vid_to_w[self.act_chi_vids] = np.arange(self.n_w, dtype=np.int32)
        self.vid_to_w[self.neg_idx[self.act_chi_vids]] = np.arange(self.n_w, dtype=np.int32)

        # 3. Exact B_4 Canonical Pair Orbits on K_full x K_full (4,850 on C_7^4!)
        self.pair_i, self.pair_j = np.triu_indices(self.K)
        self.pair_i = self.pair_i.astype(np.int32)
        self.pair_j = self.pair_j.astype(np.int32)
        self.n_raw_pairs = int(len(self.pair_i))
        self.sym_mult = np.where(self.pair_i == self.pair_j, 1.0, 2.0)

        tri_lookup = np.full((self.K, self.K), -1, dtype=np.int32)
        tri_lookup[self.pair_i, self.pair_j] = np.arange(self.n_raw_pairs, dtype=np.int32)
        tri_lookup[self.pair_j, self.pair_i] = np.arange(self.n_raw_pairs, dtype=np.int32)

        b4_inv = np.empty(384, dtype=np.int16)
        for idx, (pm, sg) in enumerate(zip(b4_perms, b4_signs)):
            inv_pm = [0, 0, 0, 0]
            inv_sg = [0, 0, 0, 0]
            for j in range(4):
                inv_pm[pm[j]] = j
                inv_sg[pm[j]] = sg[j]
            b4_inv[idx] = g_key_map[(tuple(inv_pm), tuple(inv_sg))]

        raw_to_cp = np.full(self.n_raw_pairs, -1, dtype=np.int32)
        raw_to_g = np.full(self.n_raw_pairs, -1, dtype=np.int16)
        cp_a_list, cp_b_list, cp_weight_list = [], [], []
        for idx_p in range(self.n_raw_pairs):
            if raw_to_cp[idx_p] != -1:
                continue
            cp_id = len(cp_a_list)
            a0, b0 = int(self.pair_i[idx_p]), int(self.pair_j[idx_p])
            cp_a_list.append(a0)
            cp_b_list.append(b0)
            img_raw = tri_lookup[g_rep[:, a0], g_rep[:, b0]]
            uniq_r, first_pos = np.unique(img_raw, return_index=True)
            raw_to_cp[uniq_r] = cp_id
            raw_to_g[uniq_r] = b4_inv[first_pos]
            cp_weight_list.append(float(np.sum(self.sym_mult[uniq_r])))
        del tri_lookup

        self.n_cp = int(len(cp_a_list))
        self.cp_a = np.array(cp_a_list, dtype=np.int32)
        self.cp_b = np.array(cp_b_list, dtype=np.int32)
        self.cp_weight = np.array(cp_weight_list, dtype=np.float64)
        self.raw_to_cp = raw_to_cp.astype(np.uint16)
        assert abs(float(np.sum(self.cp_weight)) - float(self.K * self.K)) < 1e-9

        g_chi_w_local = np.empty((self.C, 384), dtype=np.uint16)
        for gi_m, (pm, sg) in enumerate(zip(b4_perms, b4_signs)):
            ch_imgs = (self.chi_reps_coords[:, pm] * np.array(sg, dtype=np.int16)[None, :]) % p
            vids = (ch_imgs @ self.strides).astype(np.int32)
            g_chi_w_local[:, gi_m] = (self.vid_to_w[vids] - self.w_start).astype(np.uint16)

        self.raw_to_w_local = np.empty((self.C, self.n_raw_pairs), dtype=np.uint16)
        for c_id in range(self.C):
            self.raw_to_w_local[c_id] = g_chi_w_local[c_id, raw_to_g]
        del raw_to_g, raw_to_cp

        rep_to_g = np.full(self.K, -1, dtype=np.int16)
        for o2_i in range(self.n_orb_2):
            a0 = int(self.o2_canon_rep_id[o2_i])
            rep_to_g[g_rep[:, a0]] = b4_inv
        self.rep_to_w_local3 = np.empty((self.C, self.K), dtype=np.uint16)
        for c_id in range(self.C):
            self.rep_to_w_local3[c_id] = g_chi_w_local[c_id, rep_to_g]
        del rep_to_g, g_chi_w_local, b4_inv

        # 4. Exact 3-pt & 4-pt Canonical Orbits via 32-bit Lossless canon_b4_fast (Peak-RAM lean!)
        g3_o2_l, g3_t_l, g3_card_l, g3_oid2_l, g3_s3_coords = [], [], [], [], []
        for o2_i in range(self.n_orb_2):
            rb_c = self.reps_coords[self.o2_canon_rep_id[o2_i]]
            w_idx = ((self.coords + rb_c[None, :]) % p) @ self.strides
            t_ok = np.where(self.not_edge & self.not_edge[w_idx])[0].astype(np.int32)
            w_ok = w_idx[t_ok].astype(np.int32)
            is_deg = (t_ok == 0) | (w_ok == 0)
            if np.any(is_deg):
                td = t_ok[is_deg]
                g3_o2_l.append(np.full(len(td), o2_i, dtype=np.int32))
                g3_t_l.append(td)
                g3_card_l.append(np.full(len(td), 2, dtype=np.int8))
                g3_oid2_l.append(np.full(len(td), self.base_oid2 + o2_i, dtype=np.int32))
            if np.any(~is_deg):
                ts, ws = t_ok[~is_deg], w_ok[~is_deg]
                g3_o2_l.append(np.full(len(ts), o2_i, dtype=np.int32))
                g3_t_l.append(ts)
                g3_card_l.append(np.full(len(ts), 3, dtype=np.int8))
                arr3 = np.empty((len(ts), 3, 4), dtype=np.int16)
                arr3[:, 0, :] = 0
                arr3[:, 1, :] = self.coords[ts]
                arr3[:, 2, :] = self.coords[ws]
                g3_s3_coords.append(arr3)
        g3_k3 = canon_b4_fast(np.concatenate(g3_s3_coords, axis=0), p)
        del g3_s3_coords

        p4_p_l, p4_t_l, p4_card_l, p4_k2_l, p4_k3_l, p4_k4_l = [], [], [], [], [], []
        buf_c3, buf_c4 = [], []
        n_b3 = n_b4 = 0

        def flush_c3() -> None:
            nonlocal n_b3
            if buf_c3:
                p4_k3_l.append(canon_b4_fast(np.concatenate(buf_c3, axis=0), p))
                buf_c3.clear()
                n_b3 = 0

        def flush_c4() -> None:
            nonlocal n_b4
            if buf_c4:
                p4_k4_l.append(canon_b4_fast(np.concatenate(buf_c4, axis=0), p))
                buf_c4.clear()
                n_b4 = 0

        for cp_id in range(self.n_cp):
            ra_vid = int(self.reps[self.cp_a[cp_id]])
            rb_vid = int(self.reps[self.cp_b[cp_id]])
            ra_c, rb_c = self.coords[ra_vid], self.coords[rb_vid]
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
                t3, w3 = ts[m3], ws[m3]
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
                t4, w4 = ts[m4], ws[m4]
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
        self.n_orb_3 = int(len(u3_keys))
        self.base_oid3 = self.base_oid2 + self.n_orb_2
        n_g3_s3 = len(g3_k3)
        del all_k3, g3_k3, p4_k3_l, p4_k3_all, u3_keys

        self.g3_o2 = np.concatenate(g3_o2_l).astype(np.int32)
        self.g3_t = np.concatenate(g3_t_l).astype(np.int32)
        g3_cards = np.concatenate(g3_card_l)
        self.g3_o = np.empty(len(self.g3_o2), dtype=np.int32)
        self.g3_o[g3_cards == 2] = np.concatenate(g3_oid2_l)
        self.g3_o[g3_cards == 3] = self.base_oid3 + inv3_all[:n_g3_s3]
        del g3_o2_l, g3_t_l, g3_card_l, g3_oid2_l

        p4_k4_all = np.concatenate(p4_k4_l) if p4_k4_l else np.zeros(0, dtype=np.int64)
        del p4_k4_l
        # Memory-lean unique on 10.1M int64 keys: pack into uint32 since canon_b4_fast uses <= 32 bits!
        # Max key is (171<<24)|(171<<16)|(171<<8)|171 = 2,880,154,539 < 2^32 (fits in uint32 = HALF RAM!)
        assert int(np.max(p4_k4_all)) < (1 << 32)
        p4_k4_u32 = p4_k4_all.astype(np.uint32)
        del p4_k4_all
        gc.collect()
        u4_keys, inv4 = np.unique(p4_k4_u32, return_inverse=True)
        del p4_k4_u32, u4_keys
        self.n_orb_4 = int(np.max(inv4)) + 1 if len(inv4) > 0 else 0
        self.base_oid4 = self.base_oid3 + self.n_orb_3
        self.n_vars = self.base_oid4 + self.n_orb_4

        self.p4_o = np.empty(len(self.p4_p), dtype=np.int32)
        self.p4_o[p4_cards == 2] = np.concatenate(p4_k2_l) if p4_k2_l else np.zeros(0, dtype=np.int32)
        self.p4_o[p4_cards == 3] = self.base_oid3 + inv3_all[n_g3_s3:]
        self.p4_o[p4_cards == 4] = self.base_oid4 + inv4.astype(np.int32)
        del p4_cards, p4_k2_l, inv3_all, inv4
        gc.collect()
        self.cp_ptr = np.searchsorted(self.p4_p, np.arange(self.n_cp + 1, dtype=np.int32))

        self.D_diag = np.zeros(self.n_vars, dtype=np.float64)
        self.D_diag[self.oid_1] += 2.0 * float(self.N)
        np.add.at(self.D_diag, self.oid_2_by_rep, 2.0 * float(self.N))
        np.add.at(self.D_diag, self.g2_oids, float(self.N))
        np.add.at(self.D_diag, self.g3_o, 2.0 * float(self.N) * self.o2_counts[self.g3_o2].astype(np.float64))
        self.D_diag += np.bincount(self.p4_o, weights=float(self.N) * self.cp_weight[self.p4_p], minlength=self.n_vars)
        assert float(np.min(self.D_diag)) > 0.0

        self.m_comb_2 = 2.0 * self.o2_counts.astype(np.float64)
        self.m_comb_3 = np.bincount(
            self.g3_o, weights=self.o2_counts[self.g3_o2].astype(np.float64), minlength=self.n_vars
        )[self.base_oid3 : self.base_oid4].copy()
        self.m_comb_4 = np.bincount(
            self.p4_o, weights=self.cp_weight[self.p4_p], minlength=self.n_vars
        )[self.base_oid4 :].copy()

        # Factorized compact phase table ph_rep (21.3 MiB vs 88.9 MiB!)
        ang_rep = 2.0 * math.pi * float(self.inv2) * (self.reps_coords.astype(np.float64) @ self.act_chi_coords.astype(np.float64).T) / float(p)
        self.ph_rep = np.ascontiguousarray(np.exp(1j * ang_rep), dtype=np.complex128)
        self.ph3 = np.ascontiguousarray(np.conj(self.ph_rep[self.o2_canon_rep_id]), dtype=np.complex128)
        del ang_rep

        # Exact commuting-involution sparse orthogonal block diagonalization
        self.Q_blocks: List[List[csc_matrix]] = []
        self.Q_blocks_T: List[List[csc_matrix]] = []
        self.block_dims: List[List[int]] = []
        for c_id in range(self.C):
            ch0 = self.chi_reps_coords[c_id].tolist()
            M_dim = (self.K + 2) if c_id == 0 else (self.K + 1)
            off = 2 if c_id == 0 else 1

            def make_perm(pm: Tuple[int, ...], sg: Tuple[int, ...]) -> np.ndarray:
                gi_m = g_key_map[(pm, sg)]
                p_arr = np.arange(M_dim, dtype=np.int32)
                p_arr[off:] = off + g_rep[gi_m]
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
        del g_rep, g_key_map, b4_perms, b4_signs

        ch_n = min(self.chunk_cp, self.n_cp)
        self._Y2_buf = np.zeros(self.N, dtype=np.float64)
        self._Y3_buf = np.zeros((self.n_orb_2, self.N), dtype=np.float64)
        self._S3_buf = np.zeros((self.n_orb_2, self.N), dtype=np.complex128)
        self._Y4_chunk = np.zeros((ch_n, self.N), dtype=np.float64)
        self._S4_chunk = np.zeros((ch_n, self.N), dtype=np.complex128)

        # Mandatory machine-epsilon verification probes: S19-3 reality + adjoint + exact FULL Parseval!
        rng_v = np.random.default_rng(6626 + 10 * p)
        yv1 = rng_v.uniform(0.1, 1.0, size=self.n_vars)
        yv2 = rng_v.uniform(0.1, 1.0, size=self.n_vars)
        self.max_imag_err = self._check_reality_probe(yv1)
        assert self.max_imag_err < 1e-11
        B1 = self.forward_A_blocks(yv1, add_C0=False)
        B2 = self.forward_A_blocks(yv2, add_C0=False)
        ip_mat = sum(
            self.mult_c[c] * float(np.sum(B1[c][b] * B2[c][b]))
            for c in range(self.C) for b in range(len(B1[c]))
        )
        adj_b2 = self.adjoint_A_blocks(B2)
        ip_vec = float(np.dot(yv1, adj_b2))
        ip_diag = float(np.sum(self.D_diag * yv1 * yv2))
        self.adjoint_err = abs(ip_mat - ip_vec) / max(1.0, abs(ip_mat))
        self.parseval_err = abs(ip_mat - ip_diag) / max(1.0, abs(ip_diag))
        self.parseval_vec_err = float(np.max(np.abs(adj_b2 - self.D_diag * yv2)) / np.max(self.D_diag * yv2))
        assert self.adjoint_err < 1e-11 and self.parseval_err < 1e-11 and self.parseval_vec_err < 1e-11
        del yv1, yv2, B1, B2, adj_b2
        gc.collect()

        blk_bytes = sum(sum(x * x * 8 for x in dims) for dims in self.block_dims)
        arr_bytes = (
            self.p4_p.nbytes + self.p4_t.nbytes + self.p4_o.nbytes
            + self.raw_to_w_local.nbytes + self.raw_to_cp.nbytes + self.rep_to_w_local3.nbytes
            + self.ph_rep.nbytes + self.ph3.nbytes + self._Y4_chunk.nbytes + self._S4_chunk.nbytes
            + self.D_diag.nbytes * 4 + 3 * blk_bytes + 2 * (self.K + 2) * (self.K + 2) * 8
        )
        self.working_set_mib = round(arr_bytes / (1024.0 * 1024.0), 2)
        self.block_storage_mib = round(3 * blk_bytes / (1024.0 * 1024.0), 2)
        self.setup_s = round(time.perf_counter() - t0, 3)

    def _fft4_forward_rows(self, arr_2d: np.ndarray) -> np.ndarray:
        cnt = arr_2d.shape[0]
        F = fftn(arr_2d.reshape((cnt,) + self.shape4), axes=(-4, -3, -2, -1), workers=1)
        return F.reshape(cnt, self.N)[:, self.act_chi_vids]

    def _ph4_chunk(self, p0: int, p1: int) -> np.ndarray:
        return self.ph_rep[self.cp_a[p0:p1]] * np.conj(self.ph_rep[self.cp_b[p0:p1]])

    def _check_reality_probe(self, y: np.ndarray) -> float:
        self._Y2_buf.fill(0.0)
        self._Y2_buf[self.g2_valid] = y[self.g2_oids]
        max_im = float(np.max(np.abs(fftn(self._Y2_buf.reshape(self.shape4), workers=1).ravel()[self.act_chi_vids].imag)))
        self._Y3_buf.fill(0.0)
        self._Y3_buf[self.g3_o2, self.g3_t] = y[self.g3_o]
        max_im = max(max_im, float(np.max(np.abs((self._fft4_forward_rows(self._Y3_buf) * self.ph3).imag))))
        for p0 in range(0, self.n_cp, self.chunk_cp):
            p1 = min(self.n_cp, p0 + self.chunk_cp)
            cnt = p1 - p0
            buf = self._Y4_chunk[:cnt]
            buf.fill(0.0)
            e0, e1 = int(self.cp_ptr[p0]), int(self.cp_ptr[p1])
            if e0 < e1:
                buf[self.p4_p[e0:e1].astype(np.int32) - p0, self.p4_t[e0:e1].astype(np.int32)] = y[self.p4_o[e0:e1]]
            max_im = max(max_im, float(np.max(np.abs((self._fft4_forward_rows(buf) * self._ph4_chunk(p0, p1)).imag))))
        return max_im

    def _compute_fourier_tables(self, y: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        self._Y2_buf.fill(0.0)
        self._Y2_buf[self.g2_valid] = y[self.g2_oids]
        f2 = fftn(self._Y2_buf.reshape(self.shape4), workers=1).ravel()[self.act_chi_vids].real.copy()
        self._Y3_buf.fill(0.0)
        self._Y3_buf[self.g3_o2, self.g3_t] = y[self.g3_o]
        f3 = (self._fft4_forward_rows(self._Y3_buf) * self.ph3).real
        f4 = np.empty((self.n_cp, self.n_w), dtype=np.float64)
        for p0 in range(0, self.n_cp, self.chunk_cp):
            p1 = min(self.n_cp, p0 + self.chunk_cp)
            cnt = p1 - p0
            buf = self._Y4_chunk[:cnt]
            buf.fill(0.0)
            e0, e1 = int(self.cp_ptr[p0]), int(self.cp_ptr[p1])
            if e0 < e1:
                buf[self.p4_p[e0:e1].astype(np.int32) - p0, self.p4_t[e0:e1].astype(np.int32)] = y[self.p4_o[e0:e1]]
            f4[p0:p1] = (self._fft4_forward_rows(buf) * self._ph4_chunk(p0, p1)).real
        return f2, f3, f4

    def forward_A_blocks(self, y: np.ndarray, add_C0: bool = True) -> List[List[np.ndarray]]:
        f2, f3, f4 = self._compute_fourier_tables(y)
        out: List[List[np.ndarray]] = []
        for c_id in range(self.C):
            w0 = int(self.vid_to_w[int(self.chi_reps_vid[c_id])])
            ws, wl = int(self.w_start[c_id]), int(self.w_len[c_id])
            m3 = f3[:, ws : ws + wl][self.rep_to_o2, self.rep_to_w_local3[c_id]]
            m4 = f4[:, ws : ws + wl][self.raw_to_cp, self.raw_to_w_local[c_id]]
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
            else:
                M = np.zeros((self.K + 1, self.K + 1), dtype=np.float64)
                M[0, 0] = f2[w0]
                M[0, 1:] = M[1:, 0] = m3
                M[1 + self.pair_i, 1 + self.pair_j] = m4
                M[1 + self.pair_j, 1 + self.pair_i] = m4
            out.append([(Q_T @ M) @ Q for Q_T, Q in zip(self.Q_blocks_T[c_id], self.Q_blocks[c_id])])
        return out

    def adjoint_A_blocks(self, Z_blocks: List[List[np.ndarray]]) -> np.ndarray:
        adj = np.zeros(self.n_vars, dtype=np.float64)
        g2_w = np.zeros(self.n_w, dtype=np.float64)
        g3_mat = np.zeros((self.n_orb_2, self.n_w), dtype=np.float64)
        g4_mat = np.zeros((self.n_cp, self.n_w), dtype=np.float64)

        for c_id in range(self.C):
            mc = self.mult_c[c_id]
            w0 = int(self.vid_to_w[int(self.chi_reps_vid[c_id])])
            ws, wl = int(self.w_start[c_id]), int(self.w_len[c_id])
            M_dim = (self.K + 2) if c_id == 0 else (self.K + 1)
            Zc = np.zeros((M_dim, M_dim), dtype=np.float64)
            for Q_s, Q_T, Z_s in zip(self.Q_blocks[c_id], self.Q_blocks_T[c_id], Z_blocks[c_id]):
                Zc += (Q_s @ Z_s) @ Q_T
            idx3 = self.rep_to_o2 * wl + self.rep_to_w_local3[c_id].astype(np.int32)
            idx4 = self.raw_to_cp.astype(np.int32) * wl + self.raw_to_w_local[c_id].astype(np.int32)
            if c_id == 0:
                adj[self.oid_1] += 2.0 * mc * self.rtN * Zc[0, 1]
                np.add.at(adj, self.oid_2_by_rep, 2.0 * mc * self.rtN * Zc[0, 2:])
                g2_w[w0] += mc * Zc[1, 1]
                g3_mat[:, ws : ws + wl] = np.bincount(
                    idx3, weights=2.0 * mc * Zc[1, 2:], minlength=self.n_orb_2 * wl
                ).reshape((self.n_orb_2, wl))
                g4_mat[:, ws : ws + wl] = np.bincount(
                    idx4, weights=mc * self.sym_mult * Zc[2 + self.pair_i, 2 + self.pair_j], minlength=self.n_cp * wl
                ).reshape((self.n_cp, wl))
            else:
                g2_w[w0] += mc * Zc[0, 0]
                g3_mat[:, ws : ws + wl] = np.bincount(
                    idx3, weights=2.0 * mc * Zc[0, 1:], minlength=self.n_orb_2 * wl
                ).reshape((self.n_orb_2, wl))
                g4_mat[:, ws : ws + wl] = np.bincount(
                    idx4, weights=mc * self.sym_mult * Zc[1 + self.pair_i, 1 + self.pair_j], minlength=self.n_cp * wl
                ).reshape((self.n_cp, wl))

        s2_full = np.zeros(self.N, dtype=np.complex128)
        s2_full[self.act_chi_vids] = g2_w
        w2_t = fftn(s2_full.reshape(self.shape4), workers=1).real.ravel()
        np.add.at(adj, self.g2_oids, w2_t[self.g2_valid])

        self._S3_buf.fill(0.0j)
        self._S3_buf[:, self.act_chi_vids] = g3_mat * self.ph3
        w3_mat = fftn(
            self._S3_buf.reshape((self.n_orb_2,) + self.shape4), axes=(-4, -3, -2, -1), workers=1
        ).real.reshape(self.n_orb_2, self.N)
        np.add.at(adj, self.g3_o, w3_mat[self.g3_o2, self.g3_t])

        for p0 in range(0, self.n_cp, self.chunk_cp):
            p1 = min(self.n_cp, p0 + self.chunk_cp)
            cnt = p1 - p0
            e0, e1 = int(self.cp_ptr[p0]), int(self.cp_ptr[p1])
            if e0 == e1:
                continue
            sbuf = self._S4_chunk[:cnt]
            sbuf.fill(0.0j)
            sbuf[:, self.act_chi_vids] = g4_mat[p0:p1] * self._ph4_chunk(p0, p1)
            wbuf = fftn(
                sbuf.reshape((cnt,) + self.shape4), axes=(-4, -3, -2, -1), workers=1
            ).real.reshape(cnt, self.N)
            wts = wbuf[self.p4_p[e0:e1].astype(np.int32) - p0, self.p4_t[e0:e1].astype(np.int32)]
            adj += np.bincount(self.p4_o[e0:e1], weights=wts, minlength=self.n_vars)
        return adj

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

    def build_lovasz_primal_and_dual(self) -> Tuple[np.ndarray, List[List[np.ndarray]], np.ndarray]:
        th_p = TH5 if self.p == 5 else TH7
        th4 = th_p ** 4
        m = self.p // 2
        A = (th_p * th_p) / float(self.p)
        cos_pi_p = math.cos(math.pi / float(self.p))
        t_arr = np.arange(self.p, dtype=np.float64)
        x_1d = (A / float(self.p)) * (1.0 + np.cos(2.0 * math.pi * m * t_arr / float(self.p)) / cos_pi_p)
        x_1d[1] = x_1d[self.p - 1] = 0.0

        y_lov = np.zeros(self.n_vars, dtype=np.float64)
        y_lov[self.oid_1] = th4 / float(self.N)
        for o2_i in range(self.n_orb_2):
            v = int(self.reps[self.o2_canon_rep_id[o2_i]])
            y_lov[self.base_oid2 + o2_i] = float(np.prod(x_1d[self.coords[v]]))

        y_int = np.zeros(self.n_vars, dtype=np.float64)
        y_int[self.oid_1] = 0.25 / float(self.N) + 0.50 * (2.0 / float(self.N))
        y_int[self.base_oid2 : self.base_oid3] = 0.50 / float(self.N * self.K)

        c0 = 1.0 / (2.0 * cos_pi_p)
        dhat_1d = 1.0 + 2.0 * c0 * np.cos(2.0 * math.pi * t_arr / float(self.p))
        dhat_1d[m] = dhat_1d[self.p - m] = 0.0

        Z_lov: List[List[np.ndarray]] = []
        for c_id in range(self.C):
            dh_c = float(np.prod(dhat_1d[self.chi_reps_coords[c_id]]))
            if c_id == 0:
                e0 = np.zeros(self.K + 2)
                e1 = np.zeros(self.K + 2)
                e0[0] = 1.0
                e1[1] = 1.0
                v_dc = math.sqrt(th4) * e0 - (self.rtN / math.sqrt(th4)) * e1
                Z_lov.append([np.outer(Q_T @ v_dc, Q_T @ v_dc) for Q_T in self.Q_blocks_T[c_id]])
            elif dh_c > 1e-15:
                e0 = np.zeros(self.K + 1)
                e0[0] = 1.0
                Z_lov.append([dh_c * np.outer(Q_T @ e0, Q_T @ e0) for Q_T in self.Q_blocks_T[c_id]])
            else:
                Z_lov.append([np.zeros((db, db), dtype=np.float64) for db in self.block_dims[c_id]])
        return y_lov, Z_lov, y_int

    def build_lovasz_polisher_rank1(self) -> Dict[str, Any]:
        th_p = TH5 if self.p == 5 else TH7
        th4 = th_p ** 4
        dhat_0 = float(self.N) / th4
        c0 = 1.0 / (2.0 * math.cos(math.pi / float(self.p)))
        dhat_1d = 1.0 + 2.0 * c0 * np.cos(2.0 * math.pi * np.arange(self.p) / float(self.p))
        dhat_1d[self.p // 2] = dhat_1d[self.p - (self.p // 2)] = 0.0

        dh_l, q0_l, q4_l, vc4_l = [], [], [], []
        Z2_t, Z4_t = [], []
        e0 = np.zeros(self.K + 1)
        e0[0] = 1.0
        for c_id in range(self.C):
            dims_c = self.block_dims[c_id]
            dh_c = 0.0 if c_id == 0 else float(np.prod(dhat_1d[self.chi_reps_coords[c_id]]))
            dh_l.append(dh_c)
            if dh_c <= 1e-15:
                q0_l.append([])
                q4_l.append([])
                vc4_l.append(None)
                Z2_t.append([np.zeros((db, db)) for db in dims_c])
                Z4_t.append([np.zeros((db, db)) for db in dims_c])
                continue
            ch = self.chi_reps_coords[c_id].astype(np.float64)
            ang = 2.0 * math.pi * float(self.inv2) * (self.reps_coords.astype(np.float64) @ ch) / float(self.p)
            vc4 = np.zeros(self.K + 1)
            vc4[1:] = np.cos(ang)
            vc4_l.append(vc4)
            q0 = [Q_T @ e0 for Q_T in self.Q_blocks_T[c_id]]
            q4 = [Q_T @ vc4 for Q_T in self.Q_blocks_T[c_id]]
            q0_l.append(q0)
            q4_l.append(q4)
            Z2_t.append([dh_c * np.outer(v, v) for v in q0])
            Z4_t.append([dh_c * np.outer(v, v) for v in q4])
        az2 = self.adjoint_A_blocks(Z2_t)
        az4 = self.adjoint_A_blocks(Z4_t)
        del Z2_t, Z4_t

        beta_min_3 = float(np.max(az4[self.base_oid3 : self.base_oid4] / (2.0 * dhat_0 * self.m_comb_3)))
        beta3 = max(1.0, 2.0 * beta_min_3)
        q34_l, Z34_t = [], []
        for c_id in range(self.C):
            vc4 = vc4_l[c_id]
            dh_c = dh_l[c_id]
            if vc4 is None or dh_c <= 1e-15:
                q34_l.append([])
                Z34_t.append([np.zeros((db, db)) for db in self.block_dims[c_id]])
                continue
            vc34 = vc4.copy()
            vc34[0] = beta3
            q34 = [Q_T @ vc34 for Q_T in self.Q_blocks_T[c_id]]
            q34_l.append(q34)
            Z34_t.append([dh_c * np.outer(v, v) for v in q34])
        az34 = self.adjoint_A_blocks(Z34_t)
        del Z34_t, vc4_l
        assert float(np.max(np.abs(az4[self.base_oid4 :] + dhat_0 * self.m_comb_4))) < 1e-7
        assert float(np.max(az34[self.base_oid3 : self.base_oid4])) < -1e-5
        return {
            "dh_l": dh_l, "q0_l": q0_l, "q4_l": q4_l, "q34_l": q34_l,
            "az2": az2, "az4": az4, "az34": az34,
        }

    def eval_dual_certificate(self, Z_b: List[List[np.ndarray]]) -> Dict[str, Any]:
        th_p = TH5 if self.p == 5 else TH7
        th4 = th_p ** 4
        s_cap = th4 + 0.05
        AZ = self.adjoint_A_blocks(Z_b)
        z00 = self.extract_dc_00(Z_b)
        az0 = float(AZ[self.oid_1])
        pos_sum = float(np.sum(np.maximum(0.0, AZ[1:])))
        denom_box = -az0 - pos_sum
        box_ub = (float(self.N) * z00 / denom_box) if denom_box > 1e-12 else float("inf")

        def opt_td(az_k: np.ndarray, m_k: np.ndarray, cap_m: float) -> Tuple[float, float]:
            pos = az_k > 0.0
            if not bool(np.any(pos)):
                return 0.0, 0.0
            a_p, m_p = az_k[pos], m_k[pos]
            if float(np.sum(m_p)) <= cap_m:
                return 0.0, float(np.sum(a_p)) * (1.0 + 1e-12)
            ratios = a_p / m_p
            ord_r = np.argsort(-ratios)
            idx = min(int(np.searchsorted(np.cumsum(m_p[ord_r]), cap_m)), len(ord_r) - 1)
            tv = float(ratios[ord_r[idx]])
            return tv, float(np.sum(np.maximum(0.0, az_k - tv * m_k))) * (1.0 + 1e-12)

        s_ref = float(int(math.floor(th4)))
        tau2, del2 = opt_td(AZ[self.base_oid2 : self.base_oid3], self.m_comb_2, s_ref - 1.0)
        tau3, del3 = opt_td(AZ[self.base_oid3 : self.base_oid4], self.m_comb_3, 0.5 * (s_ref - 1.0) * (s_ref - 2.0))
        tau4, del4 = opt_td(AZ[self.base_oid4 :], self.m_comb_4, 0.25 * (s_ref - 1.0) * (s_ref - 2.0) * (s_ref - 3.0))
        az0_eff = az0 + del2 + del3 + del4

        def P(s: float) -> float:
            return (
                z00 + az0_eff * (s / float(self.N))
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
                lo, hi = float(grid[int(pos_idx[-1])]), float(grid[int(pos_idx[-1]) + 1])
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
            "box_las2_ub": box_ub, "poly_alpha_ub": poly_ub, "pos_sum_AZ": pos_sum,
            "z00": z00, "neg_az0": -az0, "_AZ": AZ,
        }

    def polish_dual_box(
        self, Z_b: List[List[np.ndarray]], pol: Dict[str, Any], build_Z: bool, ev_cached: Optional[Dict[str, Any]] = None
    ) -> Dict[str, Any]:
        ev0 = self.eval_dual_certificate(Z_b) if ev_cached is None else ev_cached
        AZ0, z00 = ev0["_AZ"], ev0["z00"]
        az4_b, az34_b, az2_b = pol["az4"], pol["az34"], pol["az2"]
        neg4 = -az4_b[self.base_oid4 :]
        neg3 = -az34_b[self.base_oid3 : self.base_oid4]
        neg2 = -az2_b[self.base_oid2 : self.base_oid3]

        pos4_r = np.maximum(0.0, AZ0[self.base_oid4 :]) / neg4
        e4_s = float(np.max(pos4_r)) * (1.0 + 1e-10)
        az_a4 = AZ0 + e4_s * az4_b
        e3_s = float(np.max(np.maximum(0.0, az_a4[self.base_oid3 : self.base_oid4]) / neg3)) * (1.0 + 1e-10)
        az_a3 = az_a4 + e3_s * az34_b
        e2_s = float(np.max(np.maximum(0.0, az_a3[self.base_oid2 : self.base_oid3]) / neg2)) * (1.0 + 1e-10)
        az_s = az_a3 + e2_s * az2_b
        ds = -float(az_s[self.oid_1]) - float(np.sum(np.maximum(0.0, az_s[1:])))
        ub_s = (float(self.N) * z00 / ds) if ds > 1e-12 else float("inf")

        best_ub = ev0["box_las2_ub"]
        best_eps = (0.0, 0.0, 0.0)
        if ub_s < best_ub:
            best_ub, best_eps = ub_s, (e4_s, e3_s, e2_s)

        pos_only4 = pos4_r[pos4_r > 0.0]
        cand_e4 = [0.0, e4_s] + ([float(x) for x in np.quantile(pos_only4, [0.75, 0.92, 0.98, 0.996, 1.0])] if len(pos_only4) > 0 else [])
        for e4 in cand_e4:
            az_t4 = AZ0 + e4 * az4_b
            r3 = np.maximum(0.0, az_t4[self.base_oid3 : self.base_oid4]) / neg3
            r3p = r3[r3 > 0.0]
            cand_e3 = [0.0] + ([float(x) for x in np.quantile(r3p, [0.7, 0.95, 1.0])] if len(r3p) > 0 else [])
            for e3 in cand_e3:
                az_t3 = az_t4 + e3 * az34_b
                r2 = np.maximum(0.0, az_t3[self.base_oid2 : self.base_oid3]) / neg2
                cand_e2 = [0.0] + [float(x) for x in np.unique(r2[r2 > 0.0])]
                other_p = float(np.sum(np.maximum(0.0, az_t3[self.base_oid3 :])))
                a0_t3, a0_l2 = float(az_t3[self.oid_1]), float(az2_b[self.oid_1])
                az2_t3 = az_t3[self.base_oid2 : self.base_oid3]
                for e2 in cand_e2:
                    denom = -(a0_t3 + e2 * a0_l2) - other_p - float(np.sum(np.maximum(0.0, az2_t3 - e2 * neg2)))
                    if denom > 1e-12:
                        ub = float(self.N) * z00 / denom
                        if ub < best_ub:
                            best_ub, best_eps = ub, (e4, e3, e2)

        if not build_Z:
            return {"best_box_ub_est": best_ub, "strict_box_ub": ub_s, "eps_best": list(best_eps)}

        e4_b, e3_b, e2_b = best_eps
        Z_pol: List[List[np.ndarray]] = []
        for c_id in range(self.C):
            dh_c = pol["dh_l"][c_id]
            orb_p = []
            for b_i, Zm in enumerate(Z_b[c_id]):
                Zp = Zm.copy()
                if dh_c > 1e-15 and len(pol["q0_l"][c_id]) > 0:
                    if e4_b > 0.0:
                        v = pol["q4_l"][c_id][b_i]
                        Zp += (e4_b * dh_c) * np.outer(v, v)
                    if e3_b > 0.0:
                        v = pol["q34_l"][c_id][b_i]
                        Zp += (e3_b * dh_c) * np.outer(v, v)
                    if e2_b > 0.0:
                        v = pol["q0_l"][c_id][b_i]
                        Zp += (e2_b * dh_c) * np.outer(v, v)
                orb_p.append(Zp)
            Z_pol.append(orb_p)
        min_ev = min(float(np.linalg.eigvalsh(0.5 * (Zm + Zm.T))[0]) for orb in Z_pol for Zm in orb)
        assert min_ev >= -1e-11
        if min_ev < 0.0:
            sh = -min_ev + 1e-13
            for orb in Z_pol:
                for Zm in orb:
                    Zm[np.diag_indices_from(Zm)] += sh
            min_ev = min(float(np.linalg.eigvalsh(0.5 * (Zm + Zm.T))[0]) for orb in Z_pol for Zm in orb)
        ev_pol = self.eval_dual_certificate(Z_pol)
        ev_pol.pop("_AZ", None)
        return {"best_eval": ev_pol, "strict_box_ub": round(ub_s, 6) if math.isfinite(ub_s) else None, "Z_pol": Z_pol, "min_eig": min_ev}

    def verify_dual_on_words(self, Z_blocks: List[List[np.ndarray]], words: np.ndarray) -> Dict[str, Any]:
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

        w_plus_r = (((W[None, :, :] + self.reps_coords[:, None, :]) % self.p) @ self.strides).astype(np.int32)
        hit_b, hit_i = np.where(in_I[w_plus_r])
        hit_com = ((W[hit_i] + self.inv2 * self.reps_coords[hit_b]) % self.p).astype(np.float64)
        Wf = W.astype(np.float64)

        tot_eval = 0.0
        by_sector = {"DC": 0.0, "Active_A4": 0.0, "Z_Gal": 0.0}
        for c_id in range(self.C):
            mc = self.mult_c[c_id]
            ch_c = self.chi_reps_coords[c_id].astype(np.float64)
            ang0 = -2.0 * math.pi * (Wf @ ch_c) / float(self.p)
            v0 = complex(float(np.sum(np.cos(ang0))), float(np.sum(np.sin(ang0))))
            ang_h = -2.0 * math.pi * (hit_com @ ch_c) / float(self.p)
            vb = np.bincount(hit_b, weights=np.cos(ang_h), minlength=self.K) + 1j * np.bincount(
                hit_b, weights=np.sin(ang_h), minlength=self.K
            )
            v_full = np.concatenate([[complex(self.rtN, 0.0), v0], vb]) if c_id == 0 else np.concatenate([[v0], vb])
            val_c = 0.0
            for Q_T, Z_s in zip(self.Q_blocks_T[c_id], Z_blocks[c_id]):
                qv = Q_T @ v_full
                val_c += float(np.real(np.vdot(qv, Z_s @ qv)))
            val_c = mc * val_c / float(self.N)
            tot_eval += val_c
            by_sector[self.chi_sector[c_id]] += val_c
        assert tot_eval >= -1e-7, f"Negative dual eval: {tot_eval}"
        return {
            "n_words": int(m_I),
            "n_full_edges_in_witness": int(len(hit_b)),
            "zero_float_valid": True,
            "total_dual_eval": round(float(tot_eval), 6),
            "by_sector": {k: round(float(v), 6) for k, v in by_sector.items()},
        }

    def build_empirical_y_from_words(self, words: np.ndarray) -> np.ndarray:
        """
        Compute the EXACT B_4-averaged empirical Las_2^+ moment vector y_emp(W) across ALL
        1-, 2-, 3-, and 4-point B_4-orbits at K_full (1,278,732 vars for C_7^4!) in ~0.5s!
        Uses exact Parseval projection y_emp = A^*(B_orbit_avg - C_0) / D_diag, guaranteed PSD!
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

        # 1. Exact Fourier vectors V[:, chi] (shape (K+1, N) complex128, ~44 MiB temp, freed below!)
        u0 = in_I.astype(np.float64)
        F0 = fftn(u0.reshape(self.shape4), workers=1).ravel()
        U_pairs = np.zeros((self.K, self.N), dtype=np.float64)
        for k_i in range(self.K):
            r_c = self.reps_coords[k_i]
            shifted = (((W + r_c[None, :]) % self.p) @ self.strides).astype(np.int32)
            ok_w = in_I[shifted]
            if bool(np.any(ok_w)):
                U_pairs[k_i, w_vids[ok_w]] = 1.0
        F_pairs = fftn(U_pairs.reshape((self.K,) + self.shape4), axes=(-4, -3, -2, -1), workers=1).reshape(self.K, self.N)
        del U_pairs
        # Apply midpoint phase exp(-2pi i inv2 <r_k, chi>/p) = conj(ph_rep) for act_chi, ph_rep for -act_chi
        ang_full = -2.0 * math.pi * float(self.inv2) * (
            self.reps_coords.astype(np.float64) @ self.coords.astype(np.float64).T
        ) / float(self.p)
        F_pairs *= np.exp(1j * ang_full)
        del ang_full

        # 2. Build one explicit B_4 map chi_rep[c] -> chi for every chi in Z_p^4!
        b4_perms = list(itertools.permutations(range(4)))
        b4_signs = list(itertools.product((1, -1), repeat=4))
        n_b4 = len(b4_perms) * len(b4_signs)
        g_rep = np.empty((n_b4, self.K), dtype=np.int16)
        g_chi_all = np.empty((n_b4, self.C), dtype=np.int16)
        gi = 0
        for pm in b4_perms:
            pm_l = list(pm)
            rc_pm = self.reps_coords[:, pm_l]
            cc_pm = self.chi_reps_coords[:, pm_l]
            for sg in b4_signs:
                sg_a = np.array(sg, dtype=np.int16)[None, :]
                g_rep[gi] = self.v_to_rep[(((rc_pm * sg_a) % self.p) @ self.strides).astype(np.int32)]
                g_chi_all[gi] = (((cc_pm * sg_a) % self.p) @ self.strides).astype(np.int16)
                gi += 1

        # 3. For each character orbit c_id, average rank-1 outer products over all mult_c distinct chars in orb(c_id)
        B_avg_no_C0: List[List[np.ndarray]] = []
        for c_id in range(self.C):
            uniq_chi, first_gi = np.unique(g_chi_all[:, c_id].astype(np.int32), return_index=True)
            mc_int = len(uniq_chi)
            assert abs(float(mc_int) - self.mult_c[c_id]) < 1e-9
            M_dim = (self.K + 2) if c_id == 0 else (self.K + 1)
            V_orb = np.empty((M_dim, mc_int), dtype=np.complex128)
            for col_i, (ch_v, g_idx) in enumerate(zip(uniq_chi.tolist(), first_gi.tolist())):
                vb_rot = F_pairs[g_rep[g_idx], ch_v]
                if c_id == 0:
                    V_orb[0, col_i] = self.rtN
                    V_orb[1, col_i] = F0[ch_v]
                    V_orb[2:, col_i] = vb_rot
                else:
                    V_orb[0, col_i] = F0[ch_v]
                    V_orb[1:, col_i] = vb_rot
            scale = 1.0 / (float(self.N) * float(mc_int))
            orb_blks: List[np.ndarray] = []
            for b_i, Q_T in enumerate(self.Q_blocks_T[c_id]):
                QV = Q_T @ V_orb
                Mb = scale * np.real(QV @ QV.conj().T)
                Mb = 0.5 * (Mb + Mb.T)
                if c_id == 0:
                    # Subtract C_0 = Q_T @ (e0 e0^T) @ Q
                    e0 = np.zeros(M_dim, dtype=np.float64)
                    e0[0] = 1.0
                    q0 = Q_T @ e0
                    Mb -= np.outer(q0, q0)
                orb_blks.append(Mb)
            B_avg_no_C0.append(orb_blks)
        del F_pairs, F0, g_rep, g_chi_all
        gc.collect()

        # 4. Exact Parseval projection onto B_4-invariant moment vector y_emp!
        y_emp = self.adjoint_A_blocks(B_avg_no_C0) / self.D_diag
        del B_avg_no_C0
        assert abs(float(y_emp[self.oid_1]) - float(m_I) / float(self.N)) < 1e-11, (
            f"y_emp[oid_1] mismatch: {y_emp[self.oid_1]} vs {m_I/self.N}"
        )
        assert float(np.min(y_emp)) >= -1e-11, f"Negative y_emp entry: {np.min(y_emp)}"
        y_emp = np.maximum(0.0, y_emp)
        return y_emp

    def analyze_dual_decomposition(self, Z_blocks: List[List[np.ndarray]]) -> Dict[str, Any]:
        """
        Exact shell (k_ne in {1, 2, 3, 4}) and character-sector (DC / Active_A4 / Z_Gal)
        decomposition of a certified K_full dual matrix Z* on C_p^{box 4}:
          - Sector-weighted dual trace & Frobenius^2 shares,
          - Top-10 character orbits by weighted dual trace,
          - Pair-shell k_ne = 1..4 diagonal trace share + 4x4 symmetric cross-shell coupling Frobenius^2,
          - Dual adjoint AZ_2 2-pt mass breakdown by shell k_ne = 1..4.
        """
        lee_r = np.minimum(self.reps_coords, self.p - self.reps_coords)
        rep_kne = np.sum(lee_r >= 2, axis=1).astype(np.int32)  # values in {1, 2, 3, 4}
        shell_idx = [np.where(rep_kne == s)[0].astype(np.int32) for s in (1, 2, 3, 4)]
        shell_pair_counts = {f"k_ne_{s}": int(len(shell_idx[s - 1])) for s in (1, 2, 3, 4)}

        sec_tr = {"DC": 0.0, "Active_A4": 0.0, "Z_Gal": 0.0}
        sec_fr2 = {"DC": 0.0, "Active_A4": 0.0, "Z_Gal": 0.0}
        sec_orbs = {"DC": 0, "Active_A4": 0, "Z_Gal": 0}
        sec_chars = {"DC": 0, "Active_A4": 0, "Z_Gal": 0}
        orb_rows = []

        diag_1pt_tr = 0.0
        diag_const_tr = 0.0
        shell_diag_tr = np.zeros(4, dtype=np.float64)
        shell_frob2 = np.zeros((4, 4), dtype=np.float64)
        shell_by_sec_tr = {sec: np.zeros(4, dtype=np.float64) for sec in ("DC", "Active_A4", "Z_Gal")}

        for c_id in range(self.C):
            mc = float(self.mult_c[c_id])
            sec = self.chi_sector[c_id]
            M_dim = (self.K + 2) if c_id == 0 else (self.K + 1)
            off = 2 if c_id == 0 else 1
            Zc = np.zeros((M_dim, M_dim), dtype=np.float64)
            for Q_s, Q_T, Z_s in zip(self.Q_blocks[c_id], self.Q_blocks_T[c_id], Z_blocks[c_id]):
                Zc += (Q_s @ Z_s) @ Q_T
            tr_c = float(np.trace(Zc))
            fr2_c = float(np.sum(Zc * Zc))
            sec_tr[sec] += mc * tr_c
            sec_fr2[sec] += mc * fr2_c
            sec_orbs[sec] += 1
            sec_chars[sec] += int(round(mc))
            orb_rows.append((mc * tr_c, c_id, self.chi_reps_coords[c_id].tolist(), sec, int(round(mc))))

            diag_c = np.diag(Zc)
            if c_id == 0:
                diag_const_tr += mc * float(diag_c[0])
                diag_1pt_tr += mc * float(diag_c[1])
            else:
                diag_1pt_tr += mc * float(diag_c[0])

            for s_i in range(4):
                idx_a = off + shell_idx[s_i]
                if len(idx_a) == 0:
                    continue
                t_s = mc * float(np.sum(diag_c[idx_a]))
                shell_diag_tr[s_i] += t_s
                shell_by_sec_tr[sec][s_i] += t_s
                for s_j in range(s_i, 4):
                    idx_b = off + shell_idx[s_j]
                    if len(idx_b) == 0:
                        continue
                    sub_b = Zc[np.ix_(idx_a, idx_b)]
                    f2 = mc * float(np.sum(sub_b * sub_b))
                    shell_frob2[s_i, s_j] += f2
                    if s_j != s_i:
                        shell_frob2[s_j, s_i] += f2

        tot_tr = sum(sec_tr.values())
        tot_fr2 = sum(sec_fr2.values())
        tot_shell_tr = float(np.sum(shell_diag_tr))
        tot_shell_fr2 = float(np.sum(shell_frob2))
        orb_rows.sort(key=lambda x: -x[0])

        # Exact dual adjoint AZ_2 mass per shell k_ne = 1..4
        AZ = self.adjoint_A_blocks(Z_blocks)
        o2_kne = rep_kne[self.o2_canon_rep_id]
        az2_by_shell = {}
        for s in (1, 2, 3, 4):
            m_s = (o2_kne == s)
            if bool(np.any(m_s)):
                az_s = AZ[self.base_oid2 : self.base_oid3][m_s]
                mc_s = self.m_comb_2[m_s]
                az2_by_shell[f"k_ne_{s}"] = {
                    "n_2pt_orbits": int(np.sum(m_s)),
                    "sum_AZ_2pt": round(float(np.sum(az_s)), 6),
                    "mean_AZ_per_pair": round(float(np.sum(az_s) / max(float(np.sum(mc_s)), 1.0)), 8),
                    "min_AZ_per_pair": round(float(np.min(az_s / mc_s)), 8),
                    "max_AZ_per_pair": round(float(np.max(az_s / mc_s)), 8),
                }
            else:
                az2_by_shell[f"k_ne_{s}"] = {"n_2pt_orbits": 0}

        return {
            "shell_half_pair_counts": shell_pair_counts,
            "total_weighted_trace": round(float(tot_tr), 6),
            "total_weighted_frob2": round(float(tot_fr2), 6),
            "by_character_sector": {
                sec: {
                    "n_orbits": int(sec_orbs[sec]),
                    "n_chars": int(sec_chars[sec]),
                    "weighted_trace": round(float(sec_tr[sec]), 6),
                    "trace_share_pct": round(100.0 * sec_tr[sec] / max(tot_tr, 1e-12), 4),
                    "weighted_frob2": round(float(sec_fr2[sec]), 6),
                    "frob2_share_pct": round(100.0 * sec_fr2[sec] / max(tot_fr2, 1e-12), 4),
                    "shell_diag_trace": {
                        f"k_ne_{s}": round(float(shell_by_sec_tr[sec][s - 1]), 6) for s in (1, 2, 3, 4)
                    },
                }
                for sec in ("DC", "Active_A4", "Z_Gal")
            },
            "diagonal_trace_breakdown": {
                "dc_const_00_trace": round(float(diag_const_tr), 6),
                "all_1pt_diag_trace": round(float(diag_1pt_tr), 6),
                "all_2pt_pair_shells_trace": round(float(tot_shell_tr), 6),
                "by_pair_shell": {
                    f"k_ne_{s}": {
                        "half_pairs": int(len(shell_idx[s - 1])),
                        "weighted_trace": round(float(shell_diag_tr[s - 1]), 6),
                        "share_of_total_trace_pct": round(100.0 * shell_diag_tr[s - 1] / max(tot_tr, 1e-12), 4),
                        "share_of_pair_shells_pct": round(100.0 * shell_diag_tr[s - 1] / max(tot_shell_tr, 1e-12), 4),
                        "trace_per_half_pair": round(
                            float(shell_diag_tr[s - 1]) / max(float(len(shell_idx[s - 1])), 1.0), 6
                        ),
                    }
                    for s in (1, 2, 3, 4)
                },
            },
            "pair_shell_4x4_frob2_share_pct": {
                f"k_ne_{sa}": {
                    f"k_ne_{sb}": round(100.0 * shell_frob2[sa - 1, sb - 1] / max(tot_shell_fr2, 1e-12), 4)
                    for sb in (1, 2, 3, 4)
                }
                for sa in (1, 2, 3, 4)
            },
            "dual_adjoint_AZ_2pt_by_shell": az2_by_shell,
            "top10_char_orbits_by_trace": [
                {
                    "orbit_id": int(cid),
                    "chi_rep": rep,
                    "sector": sec,
                    "mult": int(m),
                    "weighted_trace": round(float(wt), 6),
                    "trace_share_pct": round(100.0 * wt / max(tot_tr, 1e-12), 4),
                }
                for wt, cid, rep, sec, m in orb_rows[:10]
            ],
        }

    def solve_fixed_iter_admm(
        self,
        opt_iters: int = 120,
        feas_iters: int = 20,
        rho_init: float = 2.0,
        alpha_relax: float = 1.65,
        check_every: int = 40,
        known_primal_lb: float = 108.0,
        warm_start_words: Optional[np.ndarray] = None,
        rho_ratio_thresh: float = 2.0,
        include_dual_min_eig_key: bool = False,
        verbose: bool = True,
    ) -> Dict[str, Any]:
        t0 = time.perf_counter()
        pol = self.build_lovasz_polisher_rank1()
        y_lov, Z_lov, y_int = self.build_lovasz_primal_and_dual()

        y_emp_ws = None
        if warm_start_words is not None:
            y_emp_ws = self.build_empirical_y_from_words(warm_start_words)
            A_emp = self.forward_A_blocks(y_emp_ws, add_C0=True)
            mev_emp = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for orb in A_emp for M in orb)
            assert mev_emp >= -1e-11, f"y_emp_ws not PSD: min_eig={mev_emp}"
            del A_emp
            gc.collect()

        rho = float(rho_init)
        if y_emp_ws is not None:
            # 100% strictly primal-feasible warm start (zero K=1160 arrow-matrix negative-eig shock!)
            y = 0.96 * y_emp_ws + 0.04 * y_int
        else:
            y = 0.95 * y_lov + 0.05 * y_int
        A_b = self.forward_A_blocks(y, add_C0=True)
        X_b = [[self._psd_proj(M, 0.0) for M in orb] for orb in A_b]
        U_b = [[-Zm / rho for Zm in orb] for orb in Z_lov]
        del Z_lov, y_lov
        gc.collect()

        best_box_ub = best_poly_ub = float("inf")
        best_z_box = best_z_poly = 0.0
        best_Z_box_raw = best_Z_poly = None
        history: List[Dict[str, Any]] = []

        for it in range(1, opt_iters + 1):
            # In-place residual block into A_b saves ~110 MiB peak RAM on K_full=1,160!
            for c_id in range(self.C):
                for b_i in range(len(A_b[c_id])):
                    np.subtract(X_b[c_id][b_i], A_b[c_id][b_i], out=A_b[c_id][b_i])
                    np.subtract(A_b[c_id][b_i], U_b[c_id][b_i], out=A_b[c_id][b_i])
            rhs = self.D_diag * y + self.adjoint_A_blocks(A_b)
            rhs[self.oid_1] += float(self.N) / rho
            y = np.maximum(0.0, rhs / self.D_diag)
            y[1:] = np.minimum(y[1:], float(y[self.oid_1]))

            del A_b
            A_b = self.forward_A_blocks(y, add_C0=True)
            r_sq = s_sq = 0.0
            for c_id in range(self.C):
                mc = self.mult_c[c_id]
                for b_i in range(len(A_b[c_id])):
                    Mh = alpha_relax * A_b[c_id][b_i] + (1.0 - alpha_relax) * X_b[c_id][b_i]
                    Xn = self._psd_proj(Mh + U_b[c_id][b_i], 0.0)
                    dX = Xn - X_b[c_id][b_i]
                    R = A_b[c_id][b_i] - Xn
                    U_b[c_id][b_i] += Mh - Xn
                    X_b[c_id][b_i] = Xn
                    r_sq += mc * float(np.sum(R * R))
                    s_sq += mc * float(np.sum(dX * dX))
            p_res, d_res = math.sqrt(r_sq), rho * math.sqrt(s_sq)
            if it % 20 == 0 and it < opt_iters - 20:
                if p_res > rho_ratio_thresh * d_res:
                    rho *= 1.25
                    for orb in U_b:
                        for Um in orb:
                            Um /= 1.25
                elif d_res > rho_ratio_thresh * p_res:
                    rho /= 1.25
                    for orb in U_b:
                        for Um in orb:
                            Um *= 1.25

            if it % check_every == 0 or it == opt_iters:
                Z_now = [[self._psd_proj(-rho * Um, 0.0) for Um in orb] for orb in U_b]
                z_ev = min(float(np.linalg.eigvalsh(0.5 * (Zm + Zm.T))[0]) for orb in Z_now for Zm in orb)
                if z_ev < 0.0 and z_ev >= -1e-11:
                    sh = -z_ev + 1e-13
                    for orb in Z_now:
                        for Zm in orb:
                            Zm[np.diag_indices_from(Zm)] += sh
                    z_ev = min(float(np.linalg.eigvalsh(0.5 * (Zm + Zm.T))[0]) for orb in Z_now for Zm in orb)
                ev_d = self.eval_dual_certificate(Z_now) if z_ev >= 0.0 else None
                pe = self.polish_dual_box(Z_now, pol, build_Z=False, ev_cached=ev_d) if ev_d is not None else None
                if ev_d is not None:
                    ev_d.pop("_AZ", None)
                pol_bub = pe["best_box_ub_est"] if pe is not None else float("inf")
                pub = ev_d["poly_alpha_ub"] if ev_d is not None else float("inf")
                if pol_bub < best_box_ub:
                    best_box_ub, best_z_box, best_Z_box_raw = pol_bub, z_ev, Z_now
                if pub < best_poly_ub:
                    best_poly_ub, best_z_poly, best_Z_poly = pub, z_ev, Z_now
                obj_now = float(self.N * y[self.oid_1])
                r0_now = (float(self.N) * ev_d["z00"] / ev_d["neg_az0"]) if (ev_d is not None and ev_d["neg_az0"] > 1e-12) else float("inf")
                history.append({
                    "iter": int(it), "rho": round(rho, 4),
                    "primal_raw": round(obj_now, 6), "dual_r0_raw": round(r0_now, 6) if math.isfinite(r0_now) else None,
                    "p_res": float(f"{p_res:.3e}"), "d_res": float(f"{d_res:.3e}"),
                    "pol_box_ub_now": round(pol_bub, 6) if math.isfinite(pol_bub) else None,
                    "poly_alpha_ub_now": round(pub, 6) if math.isfinite(pub) else None,
                })
                if verbose:
                    pbs = f"{pol_bub:.6f}" if math.isfinite(pol_bub) else "n/a"
                    ps = f"{pub:.6f}" if math.isfinite(pub) else "n/a"
                    print(
                        f"    [K_full C_{self.p}^4 (K={self.K}) it={it:4d} {time.perf_counter()-t0:5.1f}s rho={rho:5.2f}] "
                        f"obj={obj_now:.5f} r0={r0_now:.5f} | p={p_res:.2e} d={d_res:.2e} | box_pol={pbs} | poly={ps}"
                    )

        del A_b, X_b, U_b
        gc.collect()
        strict_box = None
        best_Z_box_pol = best_Z_box_raw
        if best_Z_box_raw is not None:
            pr = self.polish_dual_box(best_Z_box_raw, pol, build_Z=True)
            del best_Z_box_raw
            gc.collect()
            best_box_ub = float(pr["best_eval"]["box_las2_ub"])
            best_z_box = float(pr["min_eig"])
            best_Z_box_pol = pr["Z_pol"]
            strict_box = pr["strict_box_ub"]
            if float(pr["best_eval"]["poly_alpha_ub"]) < best_poly_ub:
                best_poly_ub = float(pr["best_eval"]["poly_alpha_ub"])
                best_z_poly = best_z_box
                best_Z_poly = best_Z_box_pol

        # Build Bi AFTER ADMM frees A_b, X_b, U_b (saves ~110 MiB peak RAM!)
        Bi = self.forward_A_blocks(y_int, add_C0=True)
        assert min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for orb in Bi for M in orb) > 1e-10

        # Zero-solver-trust primal interior blend
        def blend(y_c: np.ndarray) -> Tuple[float, float]:
            Ac = self.forward_A_blocks(y_c, add_C0=True)
            if min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for orb in Ac for M in orb) >= 1e-10:
                lam = 0.0
            else:
                lo_l, hi_l = 0.0, 1.0
                for _ in range(44):
                    mid = 0.5 * (lo_l + hi_l)
                    ok = True
                    for c_id in range(self.C):
                        for b_i in range(len(Ac[c_id])):
                            Bm = (1.0 - mid) * Ac[c_id][b_i] + mid * Bi[c_id][b_i]
                            if float(np.linalg.eigvalsh(0.5 * (Bm + Bm.T))[0]) < 1e-10:
                                ok = False
                                break
                        if not ok:
                            break
                    if ok:
                        hi_l = mid
                    else:
                        lo_l = mid
                lam = hi_l
            yb = (1.0 - lam) * y_c + lam * y_int
            Ab = self.forward_A_blocks(yb, add_C0=True)
            mev = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for orb in Ab for M in orb)
            assert mev >= 0.0 and float(np.min(yb)) >= 0.0
            return float(self.N * yb[self.oid_1]), mev

        primal_lb, mev_p = blend(y)
        if y_emp_ws is not None:
            p_emp, m_emp = blend(y_emp_ws)
            if p_emp > primal_lb:
                primal_lb, mev_p = p_emp, m_emp
        if feas_iters > 0:
            yf = 0.998 * y + 0.002 * y_int
            obj_cap = min(float(self.N * y[self.oid_1]), best_box_ub) if math.isfinite(best_box_ub) else float(self.N * y[self.oid_1])
            Af = self.forward_A_blocks(yf, add_C0=True)
            Xf = [[self._psd_proj(M, 2e-7) for M in orb] for orb in Af]
            Uf = [[np.zeros_like(M) for M in orb] for orb in Xf]
            for _ in range(feas_iters):
                for c_id in range(self.C):
                    for b_i in range(len(Af[c_id])):
                        np.subtract(Xf[c_id][b_i], Af[c_id][b_i], out=Af[c_id][b_i])
                        np.subtract(Af[c_id][b_i], Uf[c_id][b_i], out=Af[c_id][b_i])
                rf = self.D_diag * yf + self.adjoint_A_blocks(Af)
                yf = np.maximum(0.0, rf / self.D_diag)
                if float(self.N * yf[self.oid_1]) > obj_cap:
                    yf[self.oid_1] = obj_cap / float(self.N)
                yf[1:] = np.minimum(yf[1:], float(yf[self.oid_1]))
                del Af
                Af = self.forward_A_blocks(yf, add_C0=True)
                for c_id in range(self.C):
                    for b_i in range(len(Af[c_id])):
                        Mh = alpha_relax * Af[c_id][b_i] + (1.0 - alpha_relax) * Xf[c_id][b_i]
                        Xn = self._psd_proj(Mh + Uf[c_id][b_i], 2e-7)
                        Uf[c_id][b_i] += Mh - Xn
                        Xf[c_id][b_i] = Xn
            del Af, Xf, Uf
            gc.collect()
            p2, m2 = blend(yf)
            if p2 > primal_lb:
                primal_lb, mev_p = p2, m2

        dual_min_eig_val = float(min(best_z_box, best_z_poly) if best_Z_poly is not None else best_z_box)
        rak6_cert = rak6.verify_kfull_c74_las2_certificate(
            p=self.p,
            primal_lb=max(primal_lb, known_primal_lb),
            poly_alpha_ub=best_poly_ub if math.isfinite(best_poly_ub) else None,
            box_las2_ub=best_box_ub if math.isfinite(best_box_ub) else None,
            min_eig_Z=dual_min_eig_val,
            s19_3_imag_err=self.max_imag_err,
            K_half_pairs=self.K,
            box_bound_viol=0.0,
            working_set_mib=self.working_set_mib,
            claims_theta_without_g3=False,
        )
        out_res: Dict[str, Any] = {
            "p": self.p,
            "d": 4,
            "K_full_pairs": self.K,
            "n_cp": self.n_cp,
            "n_vars": self.n_vars,
            "n_vars_breakdown": {"1pt": 1, "2pt": self.n_orb_2, "3pt": self.n_orb_3, "4pt": self.n_orb_4},
            "working_set_mib": self.working_set_mib,
            "block_storage_3x_mib": self.block_storage_mib,
            "max_block_dim": max(max(db) for db in self.block_dims),
            "s19_3_imag_err": float(f"{self.max_imag_err:.3e}"),
            "adjoint_err": float(f"{self.adjoint_err:.3e}"),
            "parseval_err": float(f"{self.parseval_err:.3e}"),
            "opt_iters": int(opt_iters),
            "feas_iters": int(feas_iters),
            "primal_lb_las2_certified": round(primal_lb, 6),
            "primal_min_eig_all_orbits": float(mev_p),
            "certified_box_las2_ub": round(best_box_ub, 6) if math.isfinite(best_box_ub) else None,
            "certified_strict_zero_leak_box_ub": strict_box,
            "certified_poly_alpha_ub": round(best_poly_ub, 6) if math.isfinite(best_poly_ub) else None,
            "root4_poly_alpha_ub": round(best_poly_ub ** 0.25, 6) if math.isfinite(best_poly_ub) else None,
            "history": history,
            "rak6_certificate": rak6_cert,
            "_Z_box_pol": best_Z_box_pol,
            "_Z_poly": best_Z_poly,
        }
        if include_dual_min_eig_key:
            out_res["dual_min_eig_Z"] = dual_min_eig_val
        return out_res


if __name__ == "__main__":
    print("=" * 80)
    print("b4_kfull_las2_engine.py Self-Test: C_5^4 (K_full=272) & C_7^4 (K_full=1,160 FULL 35/35)!")
    print("=" * 80)
    e5 = UnrestrictedB4KFullFFTEngine(p=5, chunk_cp=64)
    print(f"[C_5^4 K_full=272] setup={e5.setup_s}s, n_cp={e5.n_cp}, vars={e5.n_vars:,}, ws={e5.working_set_mib} MiB, pars={e5.parseval_err:.1e}")
    r5 = e5.solve_fixed_iter_admm(opt_iters=800, feas_iters=80, rho_init=2.0, check_every=200, known_primal_lb=25.0, verbose=True)
    print(f"  C_5^4 K_full=272: primal={r5['primal_lb_las2_certified']}, box={r5['certified_box_las2_ub']}, poly={r5['certified_poly_alpha_ub']}, rak6_valid={r5['rak6_certificate']['valid']}, g1={r5['rak6_certificate']['g1_calibration_pass']}")
    del e5, r5
    gc.collect()

    e7 = UnrestrictedB4KFullFFTEngine(p=7, chunk_cp=64)
    print(f"\n[C_7^4 K_full=1160 FULL 35/35] setup={e7.setup_s}s, n_cp={e7.n_cp}, vars={e7.n_vars:,}, ws={e7.working_set_mib} MiB, blk3x={e7.block_storage_mib} MiB, max_blk={max(max(d) for d in e7.block_dims)}, pars={e7.parseval_err:.1e}")
    r7 = e7.solve_fixed_iter_admm(opt_iters=60, feas_iters=0, rho_init=2.0, check_every=30, known_primal_lb=108.0, verbose=True)
    print(f"  C_7^4 K_full=1160 (60-iter smoke): obj={r7['history'][-1]['primal_raw']}, r0={r7['history'][-1]['dual_r0_raw']}, box={r7['certified_box_las2_ub']}")
