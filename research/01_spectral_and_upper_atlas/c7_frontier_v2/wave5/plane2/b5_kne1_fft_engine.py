#!/usr/bin/env python3
"""
b5_kne1_fft_engine.py — Plane 2 Wave 5 Phase B (`P2-H2.v5`) Core 5D Engine:
  Exact B_5-Symmetric, Pure k_ne = 1 Pair-Row Truncated, Zero-Table 5D Radix-p FFT Parseval-ADMM Engine
  for Unrestricted C_5^{box 5} (3,125 verts, 21 orbits, K_1 = 405, ~50 MiB!) and
  Unrestricted C_7^{box 5} (16,807 verts, 56 orbits, K_1 = 810, ~600 MiB << 1.2 GiB!).

Key Architectural Innovations (vs Wave 4 / Wave 5 Phase A dense-Fourier B_4 engine):
  1. Zero-Table 5D Radix-p FFT (`scipy.fft.fftn` on `(chunk_cp, p, p, p, p, p)`, `workers=1`):
     Eliminates the 5,042 MiB dense (E_tr, E_ti) Fourier matrices completely (`0.0 MiB` table RAM!)
     while running all 514 canonical-pair 5D Radix-7 FFTs in ~0.06s forward + ~0.07s adjoint!
  2. Exact 40-bit Lossless (Z_p^5 rtimes B_5) Canonicalizer `canon_b5_ksets`:
     Exploits B_5 = {+-1}^5 rtimes S_5 acting by independent column sign-flips + column sort,
     canonicalizing all 8.19M 4-sets on C_7^5 in ~3s without iterating over |B_5| = 3,840!
  3. Rank-1 Vectorized 5D Lovasz-Cosine PSD Dual Polisher (`< 0.5 MiB` storage!):
     Exact calculus-optimal beta^* = 2 * beta_min rank-1 cosine vectors on all active dhat > 0 orbits
     (works identically on `full`, `active_plus_zgal_n3_le_2`, `active_plus_zgal_n3_le_1`, `active_all`!).
  4. Compact `uint16` `raw_to_w_local` indexing (`35 MiB` vs `140 MiB` for all 56 orbits).

Strictly honors FIXED-ITER-W5 (MS-W4-8: zero wall-clock caps, zero volatile JSON keys), S19-3,
UNRESTRICTED-SCOPE (bounds alpha(C_p^5) ONLY, NEVER Theta without all-d G3 proof),
C5-POW5-ODD-GUARD (Theta(C_5)^5 = 5^{5/2} = 55.901699 vs integer alpha(C_5^5) <= 55),
zero /tmp, zero __pycache__, single-threaded, < 2 GiB RAM, -W error clean.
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
from scipy.fft import fftn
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
)


def canon_b5_ksets(arr: np.ndarray, p: int) -> np.ndarray:
    """
    Exact lossless canonicalizer for k-subsets (k in {3, 4}) of Z_p^5 (p in {5, 7}) under Z_p^5 rtimes B_5.
    Input: arr of shape (M, k, 5), integer entries in 0..p-1.
    Returns: int64 array of shape (M,) uniquely identifying each (Z_p^5 rtimes B_5)-orbit!

    Exact proof: Every translation placing vertex m at 0 leaves (k-1) nonzero rows; ordering them
    gives k! ordered matrices U in Z_p^{(k-1) x 5}. B_5 = {+-1}^5 rtimes S_5 acts on U by
    independently sign-flipping each column (col -> min_lex(col, -col mod p)) and permuting the
    5 columns (ascending sort of the 5 minimized column codes). Minimizing the bit-packed sorted
    5-tuple over all k! orderings is an exact bijection onto (Z_p^5 rtimes B_5)-orbits!
    """
    M, k, d = arr.shape
    assert d == 5 and k in (3, 4) and p in (5, 7)
    if M == 0:
        return np.zeros(0, dtype=np.int64)
    A = np.asarray(arr, dtype=np.int16) % p
    best = np.full(M, np.iinfo(np.int64).max, dtype=np.int64)

    if k == 3:
        # 6 orderings: (origin, r1, r2)
        for o_i in range(3):
            others = [j for j in range(3) if j != o_i]
            origin = A[:, o_i, :]
            for r1, r2 in ((others[0], others[1]), (others[1], others[0])):
                u1 = (A[:, r1, :] - origin) % p
                u2 = (A[:, r2, :] - origin) % p
                v = u1 * p + u2
                vn = ((-u1) % p) * p + ((-u2) % p)
                ck = np.minimum(v, vn)
                cs = np.sort(ck, axis=1).astype(np.int64)
                # Max column code <= (p^2)//2 <= 24 < 64 (6 bits/col -> 30 bits)
                key = (cs[:, 0] << 24) | (cs[:, 1] << 18) | (cs[:, 2] << 12) | (cs[:, 3] << 6) | cs[:, 4]
                np.minimum(best, key, out=best)
        return best

    # k == 4: 24 orderings: (origin, r1, r2, r3)
    p2 = p * p
    for o_i in range(4):
        others = [j for j in range(4) if j != o_i]
        origin = A[:, o_i, :]
        # Precompute the 3 differences once per origin
        d0 = (A[:, others[0], :] - origin) % p
        d1 = (A[:, others[1], :] - origin) % p
        d2 = (A[:, others[2], :] - origin) % p
        diffs = (d0, d1, d2)
        ndiffs = ((-d0) % p, (-d1) % p, (-d2) % p)
        for i0, i1, i2 in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):
            v = diffs[i0] * p2 + diffs[i1] * p + diffs[i2]
            vn = ndiffs[i0] * p2 + ndiffs[i1] * p + ndiffs[i2]
            ck = np.minimum(v, vn)
            cs = np.sort(ck, axis=1).astype(np.int64)
            # Max column code <= (p^3)//2 <= 171 < 256 (8 bits/col -> 40 bits)
            key = (cs[:, 0] << 32) | (cs[:, 1] << 24) | (cs[:, 2] << 16) | (cs[:, 3] << 8) | cs[:, 4]
            np.minimum(best, key, out=best)
    return best


class UnrestrictedB5Kne1FFTEngine:
    """
    Exact B_5-symmetric, pure k_ne = 1 pair-row truncated, zero-table 5D Radix-p FFT Las_2^+ engine
    on unrestricted C_p^{box 5} (p in {5, 7}).
    """

    def __init__(
        self,
        p: int,
        active_mode: str = "full",
        chunk_cp: int = 32,
        keep_canon_keys: bool = False,
    ) -> None:
        t0 = time.perf_counter()
        assert p in (5, 7)
        self.p = p
        self.d = 5
        self.N = p ** 5
        self.inv2 = (p + 1) // 2
        self.active_mode = active_mode
        self.chunk_cp = chunk_cp
        self.shape5 = (p, p, p, p, p)

        b5_ref = rak5.exact_bd_char_orbits_zpd(p, 5)
        self.b5_ref = b5_ref

        self.strides = np.array([p ** 4, p ** 3, p ** 2, p, 1], dtype=np.int32)
        self.coords = np.array(list(itertools.product(range(p), repeat=5)), dtype=np.int16)
        self.lee = np.minimum(self.coords, p - self.coords)
        self.k_ne_all = np.sum(self.lee >= 2, axis=1).astype(np.int32)
        self.is_edge = np.all(self.lee <= 1, axis=1)
        self.is_edge[0] = False
        self.not_edge = ~self.is_edge
        self.deg = int(np.sum(self.is_edge))
        assert self.deg == 242

        self.neg_idx = (((-self.coords) % p) @ self.strides).astype(np.int32)
        all_ne_idx = np.where((~self.is_edge) & (np.arange(self.N) != 0))[0].astype(np.int32)
        self.all_ne_reps = all_ne_idx[all_ne_idx < self.neg_idx[all_ne_idx]].astype(np.int32)
        self.K_full = len(self.all_ne_reps)
        assert self.K_full == b5_ref["K_total_half_pairs"]

        # Pure k_ne = 1 antipodal pair representatives (K_1 = 405 on C_5^5, 810 on C_7^5!)
        self.reps = self.all_ne_reps[self.k_ne_all[self.all_ne_reps] == 1].astype(np.int32)
        self.K = len(self.reps)
        assert self.K == b5_ref["K_1_kne1_half_pairs"]
        self.reps_coords = self.coords[self.reps]
        self.v_to_rep = np.full(self.N, -1, dtype=np.int32)
        self.v_to_rep[self.reps] = np.arange(self.K, dtype=np.int32)
        self.v_to_rep[self.neg_idx[self.reps]] = np.arange(self.K, dtype=np.int32)

        # Exact B_5 action (|B_5| = 3,840) on K_1 pair reps
        perms5 = list(itertools.permutations(range(5)))
        signs5 = list(itertools.product((1, -1), repeat=5))
        b5_order = 3840
        b5_perms: List[Tuple[int, ...]] = []
        b5_signs: List[Tuple[int, ...]] = []
        g_rep = np.empty((b5_order, self.K), dtype=np.int16)
        g_key_map: Dict[Tuple[Tuple[int, ...], Tuple[int, ...]], int] = {}
        gi = 0
        for pm in perms5:
            rc_p = self.reps_coords[:, pm]
            for sg in signs5:
                b5_perms.append(pm)
                b5_signs.append(sg)
                g_key_map[(pm, sg)] = gi
                v_img = ((rc_p * np.array(sg, dtype=np.int16)[None, :]) % p) @ self.strides
                mapped = self.v_to_rep[v_img]
                assert int(np.min(mapped)) >= 0
                g_rep[gi] = mapped
                gi += 1

        # Verify canon_b5_ksets exactness on 64 random 3-sets and 4-sets under random B_5 + translation!
        rng_c = np.random.default_rng(7500 + p)
        for k_chk in (3, 4):
            s_rnd = rng_c.integers(0, p, size=(64, k_chk, 5), dtype=np.int16)
            k_orig = canon_b5_ksets(s_rnd, p)
            for _ in range(4):
                gi_r = int(rng_c.integers(0, b5_order))
                pm_r = b5_perms[gi_r]
                sg_r = np.array(b5_signs[gi_r], dtype=np.int16)
                tr_r = rng_c.integers(0, p, size=(64, 1, 5), dtype=np.int16)
                perm_k = rng_c.permutation(k_chk)
                s_tr = (s_rnd[:, perm_k, :][:, :, pm_r] * sg_r[None, None, :] + tr_r) % p
                assert np.array_equal(k_orig, canon_b5_ksets(s_tr, p)), f"canon_b5_ksets failed invariance k={k_chk}"

        # 1. Exact FULL 2-point orbits across ALL non-edges (15 on C_5^5, 50 on C_7^5) -> full Las_1!
        self.oid_1 = 0
        lee_all_sorted = np.sort(self.lee[self.all_ne_reps], axis=1)
        u2_rows, inv_all2, cnt_all2 = np.unique(lee_all_sorted, axis=0, return_inverse=True, return_counts=True)
        self.n_orb_2 = int(len(u2_rows))
        self.base_oid2 = 1
        self.full_o2_rep_counts = cnt_all2.astype(np.int32)

        self.grid2 = np.full(self.N, -1, dtype=np.int32)
        self.grid2[0] = self.oid_1
        self.grid2[self.all_ne_reps] = self.base_oid2 + inv_all2.astype(np.int32)
        self.grid2[self.neg_idx[self.all_ne_reps]] = self.base_oid2 + inv_all2.astype(np.int32)
        self.g2_valid = np.where(self.grid2 >= 0)[0].astype(np.int32)
        self.g2_oids = self.grid2[self.g2_valid].copy()
        self.oid_2_by_rep = self.grid2[self.reps].copy()

        uniq_k1_o2, inv_k1_o2, cnt_k1_o2 = np.unique(
            self.oid_2_by_rep - self.base_oid2, return_inverse=True, return_counts=True
        )
        self.n_k1_o2 = int(len(uniq_k1_o2))
        self.k1_o2_global = uniq_k1_o2.astype(np.int32)
        self.rep_to_k1o2 = inv_k1_o2.astype(np.int32)
        self.k1_o2_counts = cnt_k1_o2.astype(np.int32)
        self.k1_o2_canon_rep_id = np.array(
            [int(np.where(inv_k1_o2 == o)[0][0]) for o in range(self.n_k1_o2)], dtype=np.int32
        )

        # 2. Exact B_5 Character Orbits (21 on C_5^5, 56 on C_7^5)
        self.C = int(b5_ref["n_bd_char_orbits"])
        self.chi_reps_coords = np.array([o["lee_rep"] for o in b5_ref["orbits"]], dtype=np.int16)
        self.chi_reps_vid = (self.chi_reps_coords @ self.strides).astype(np.int32)
        self.mult_c = np.array([float(o["mult"]) for o in b5_ref["orbits"]], dtype=np.float64)
        self.chi_wt5 = np.array([int(o["wt"]) for o in b5_ref["orbits"]], dtype=np.int32)
        self.chi_n2 = np.array([int(o["n2"]) for o in b5_ref["orbits"]], dtype=np.int32)
        self.chi_n3 = np.array([sum(1 for v in o["lee_rep"] if v == 3) for o in b5_ref["orbits"]], dtype=np.int32)
        self.chi_sector = [str(o["sector"]) for o in b5_ref["orbits"]]

        if active_mode == "full":
            self.active_c = np.ones(self.C, dtype=bool)
        elif active_mode == "active_plus_zgal_n3_le_2":
            self.active_c = (self.chi_n3 <= 2)
        elif active_mode == "active_plus_zgal_n3_le_1":
            self.active_c = (self.chi_n3 <= 1)
        elif active_mode == "active_all":
            self.active_c = np.array([(s == "DC") or (s == "Active_A5") for s in self.chi_sector], dtype=bool)
        else:
            raise ValueError(f"Unknown active_mode: {active_mode}")
        assert bool(self.active_c[0])
        self.active_orb_ids = np.where(self.active_c)[0].astype(np.int32)
        self.n_active = int(len(self.active_orb_ids))
        self.inact_orb_ids = np.where(~self.active_c)[0].astype(np.int32)
        self.n_inact = int(len(self.inact_orb_ids))

        # Disjoint per-orbit antipodal character slices (vectorized via Lee profile!)
        self.antipodal_v = np.minimum(np.arange(self.N, dtype=np.int32), self.neg_idx)
        # Map every character vid to its B_5 orbit id via sorted Lee tuple
        orb_tuple_to_id = {tuple(self.chi_reps_coords[c].tolist()): c for c in range(self.C)}
        sorted_lee_all = np.sort(self.lee, axis=1)
        act_chi_list: List[int] = []
        self.w_start = np.zeros(self.n_active, dtype=np.int32)
        self.w_len = np.zeros(self.n_active, dtype=np.int32)
        is_canon_antipodal = (np.arange(self.N, dtype=np.int32) == self.antipodal_v)
        # Group antipodal characters by orbit cleanly
        antipodal_vids = np.where(is_canon_antipodal)[0].astype(np.int32)
        anti_orb = np.array(
            [orb_tuple_to_id[tuple(sorted_lee_all[v].tolist())] for v in antipodal_vids], dtype=np.int32
        )
        for c_loc, c_id in enumerate(self.active_orb_ids.tolist()):
            self.w_start[c_loc] = len(act_chi_list)
            ws_c = antipodal_vids[anti_orb == c_id]
            act_chi_list.extend(ws_c.tolist())
            self.w_len[c_loc] = len(ws_c)
        self.act_chi_vids = np.array(act_chi_list, dtype=np.int32)
        assert int(self.act_chi_vids[0]) == 0 and len(set(act_chi_list)) == len(act_chi_list)
        self.n_w = int(len(self.act_chi_vids))
        self.act_chi_coords = self.coords[self.act_chi_vids]
        self.vid_to_w = np.full(self.N, -1, dtype=np.int32)
        self.vid_to_w[self.act_chi_vids] = np.arange(self.n_w, dtype=np.int32)
        self.vid_to_w[self.neg_idx[self.act_chi_vids]] = np.arange(self.n_w, dtype=np.int32)

        # 3. Exact B_5 Canonical Pair-Orbit Compression on K_1 x K_1 (140 on C_5^5, 514 on C_7^5!)
        self.pair_i, self.pair_j = np.triu_indices(self.K)
        self.pair_i = self.pair_i.astype(np.int32)
        self.pair_j = self.pair_j.astype(np.int32)
        self.n_raw_pairs = int(len(self.pair_i))
        self.sym_mult = np.where(self.pair_i == self.pair_j, 1.0, 2.0)

        tri_lookup = np.full((self.K, self.K), -1, dtype=np.int32)
        tri_lookup[self.pair_i, self.pair_j] = np.arange(self.n_raw_pairs, dtype=np.int32)
        tri_lookup[self.pair_j, self.pair_i] = np.arange(self.n_raw_pairs, dtype=np.int32)

        b5_inv = np.empty(b5_order, dtype=np.int16)
        for idx, (pm, sg) in enumerate(zip(b5_perms, b5_signs)):
            inv_pm = [0, 0, 0, 0, 0]
            inv_sg = [0, 0, 0, 0, 0]
            for j in range(5):
                inv_pm[pm[j]] = j
                inv_sg[pm[j]] = sg[j]
            b5_inv[idx] = g_key_map[(tuple(inv_pm), tuple(inv_sg))]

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
            img_raw = tri_lookup[g_rep[:, a0], g_rep[:, b0]]
            uniq_r, first_pos = np.unique(img_raw, return_index=True)
            raw_to_cp[uniq_r] = cp_id
            raw_to_g[uniq_r] = b5_inv[first_pos]
            cp_weight_list.append(float(np.sum(self.sym_mult[uniq_r])))
        del tri_lookup

        self.n_cp = int(len(cp_a_list))
        self.cp_a = np.array(cp_a_list, dtype=np.int32)
        self.cp_b = np.array(cp_b_list, dtype=np.int32)
        self.cp_weight = np.array(cp_weight_list, dtype=np.float64)
        self.raw_to_cp = raw_to_cp.astype(np.uint16)
        assert abs(float(np.sum(self.cp_weight)) - float(self.K * self.K)) < 1e-9

        # Compact uint16 raw_to_w_local (35 MiB instead of 140 MiB for all 56 orbits!)
        assert int(np.max(self.w_len)) < 65535
        g_chi_w_local = np.empty((self.n_active, b5_order), dtype=np.uint16)
        # Vectorized B_5 action on all n_active character reps at once
        for gi_m, (pm, sg) in enumerate(zip(b5_perms, b5_signs)):
            ch_imgs = (self.chi_reps_coords[self.active_orb_ids][:, pm] * np.array(sg, dtype=np.int16)[None, :]) % p
            vids = (ch_imgs @ self.strides).astype(np.int32)
            g_chi_w_local[:, gi_m] = (self.vid_to_w[vids] - self.w_start).astype(np.uint16)

        self.raw_to_w_local = np.empty((self.n_active, self.n_raw_pairs), dtype=np.uint16)
        for c_loc in range(self.n_active):
            self.raw_to_w_local[c_loc] = g_chi_w_local[c_loc, raw_to_g]
        del raw_to_g, raw_to_cp

        rep_to_g = np.full(self.K, -1, dtype=np.int16)
        for k1_o in range(self.n_k1_o2):
            a0 = int(self.k1_o2_canon_rep_id[k1_o])
            rep_to_g[g_rep[:, a0]] = b5_inv
        assert int(np.min(rep_to_g)) >= 0
        self.rep_to_w_local3 = np.empty((self.n_active, self.K), dtype=np.uint16)
        for c_loc in range(self.n_active):
            self.rep_to_w_local3[c_loc] = g_chi_w_local[c_loc, rep_to_g]
        del rep_to_g, g_chi_w_local, b5_inv

        # 4. Exact Canonical 3-Point & 4-Point Orbit Enumeration (Streaming with 40-bit canon_b5_ksets!)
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
                arr3 = np.empty((len(ts), 3, 5), dtype=np.int16)
                arr3[:, 0, :] = 0
                arr3[:, 1, :] = self.coords[ts]
                arr3[:, 2, :] = self.coords[ws]
                g3_s3_coords.append(arr3)

        g3_k3 = canon_b5_ksets(np.concatenate(g3_s3_coords, axis=0), p)
        del g3_s3_coords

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
                p4_k3_l.append(canon_b5_ksets(np.concatenate(buf_c3, axis=0), p))
                buf_c3.clear()
                n_b3 = 0

        def flush_c4() -> None:
            nonlocal n_b4
            if buf_c4:
                p4_k4_l.append(canon_b5_ksets(np.concatenate(buf_c4, axis=0), p))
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
                a3 = np.empty((len(third), 3, 5), dtype=np.int16)
                a3[:, 0, :] = 0
                a3[:, 1, :] = ra_c
                a3[:, 2, :] = self.coords[third]
                buf_c3.append(a3)
                n_b3 += len(third)
                if n_b3 >= 120000:
                    flush_c3()
            m4 = (cards == 4)
            if np.any(m4):
                t4 = ts[m4]
                w4 = ws[m4]
                a4 = np.empty((len(t4), 4, 5), dtype=np.int16)
                a4[:, 0, :] = 0
                a4[:, 1, :] = ra_c
                a4[:, 2, :] = self.coords[t4]
                a4[:, 3, :] = self.coords[w4]
                buf_c4.append(a4)
                n_b4 += len(t4)
                if n_b4 >= 180000:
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
        self.u3_keys: Optional[np.ndarray] = u3_keys if keep_canon_keys else None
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
        del p4_k4_l
        u4_keys, inv4 = np.unique(p4_k4_all, return_inverse=True)
        del p4_k4_all
        self.n_orb_4 = int(len(u4_keys))
        self.base_oid4 = self.base_oid3 + self.n_orb_3
        self.n_vars = self.base_oid4 + self.n_orb_4
        self.u4_keys: Optional[np.ndarray] = u4_keys if keep_canon_keys else None
        if not keep_canon_keys:
            del u4_keys

        self.p4_o = np.empty(len(self.p4_p), dtype=np.int32)
        self.p4_o[p4_cards == 2] = np.concatenate(p4_k2_l) if p4_k2_l else np.zeros(0, dtype=np.int32)
        self.p4_o[p4_cards == 3] = self.base_oid3 + inv3_all[n_g3_s3:]
        self.p4_o[p4_cards == 4] = self.base_oid4 + inv4.astype(np.int32)
        del p4_cards, p4_k2_l, inv3_all, inv4
        self.cp_ptr = np.searchsorted(self.p4_p, np.arange(self.n_cp + 1, dtype=np.int32))

        # 5. Exact Full-Space Parseval Diagonal D_diag & Combinatorial Multiplicities
        self.D_diag = np.zeros(self.n_vars, dtype=np.float64)
        self.D_diag[self.oid_1] += 2.0 * float(self.N)
        np.add.at(self.D_diag, self.oid_2_by_rep, 2.0 * float(self.N))
        np.add.at(self.D_diag, self.g2_oids, float(self.N))
        np.add.at(self.D_diag, self.g3_o, 2.0 * float(self.N) * self.k1_o2_counts[self.g3_o2].astype(np.float64))
        self.D_diag += np.bincount(
            self.p4_o, weights=float(self.N) * self.cp_weight[self.p4_p], minlength=self.n_vars
        )
        assert float(np.min(self.D_diag)) > 0.0

        self.m_comb_2 = 2.0 * self.full_o2_rep_counts.astype(np.float64)
        m3_all = np.bincount(self.g3_o, weights=self.k1_o2_counts[self.g3_o2].astype(np.float64), minlength=self.n_vars)
        self.m_comb_3 = m3_all[self.base_oid3 : self.base_oid4].copy()
        m4_all = np.bincount(self.p4_o, weights=self.cp_weight[self.p4_p], minlength=self.n_vars)
        self.m_comb_4 = m4_all[self.base_oid4 :].copy()
        assert float(np.min(self.m_comb_2)) > 0 and float(np.min(self.m_comb_3)) > 0 and float(np.min(self.m_comb_4)) > 0

        # 6. Precompute Phase Tables ONLY (ZERO E_tr/E_ti matrices — 5D Radix-p FFT handles all transforms!)
        o2_reps_c = self.reps_coords[self.k1_o2_canon_rep_id].astype(np.float64)
        ang3 = -2.0 * math.pi * float(self.inv2) * (o2_reps_c @ self.act_chi_coords.astype(np.float64).T) / float(p)
        self.ph3 = np.ascontiguousarray(np.exp(1j * ang3), dtype=np.complex128)
        del ang3

        cp_diff = (self.reps_coords[self.cp_a] - self.reps_coords[self.cp_b]).astype(np.float64)
        ang4 = 2.0 * math.pi * float(self.inv2) * (cp_diff @ self.act_chi_coords.astype(np.float64).T) / float(p)
        self.ph4 = np.ascontiguousarray(np.exp(1j * ang4), dtype=np.complex128)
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
                p_arr[off:] = off + g_rep[gi_m]
                return p_arr

            invs: List[np.ndarray] = []
            zero_axes = [ax for ax in range(5) if ch0[ax] == 0]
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
            nz_vals = [ch0[i] for i in range(5) if ch0[i] > 0]
            if len(nz_vals) >= 4:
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
            self.Q_blocks.append(q_list)
            self.Q_blocks_T.append([q.T.tocsc() for q in q_list])
            self.block_dims.append([int(q.shape[1]) for q in q_list])
        del g_rep, g_key_map, b5_perms, b5_signs

        # Reusable 5D FFT scratch buffers (tiny!)
        ch_n = min(self.chunk_cp, self.n_cp)
        self._Y2_buf = np.zeros(self.N, dtype=np.float64)
        self._Y3_buf = np.zeros((self.n_k1_o2, self.N), dtype=np.float64)
        self._S3_buf = np.zeros((self.n_k1_o2, self.N), dtype=np.complex128)
        self._Y4_chunk = np.zeros((ch_n, self.N), dtype=np.float64)
        self._S4_chunk = np.zeros((ch_n, self.N), dtype=np.complex128)
        self.inact_chi_vids = self.chi_reps_vid[self.inact_orb_ids].copy()
        self.rtN = math.sqrt(float(self.N))

        # 8. Mandatory Verification Probes: S19-3 Reality + Block-Diag + Adjoint + Exact FULL Parseval!
        rng_v = np.random.default_rng(5526 + 10 * p)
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
        del yv1, yv2, B1, B2, adj_b2

        # Exact deterministic working-set memory accounting (MiB)
        blk_bytes = sum(sum(d * d * 8 for d in dims) for dims in self.block_dims)
        arr_bytes = (
            self.p4_p.nbytes + self.p4_t.nbytes + self.p4_o.nbytes
            + self.raw_to_w_local.nbytes + self.raw_to_cp.nbytes + self.rep_to_w_local3.nbytes
            + self.ph3.nbytes + self.ph4.nbytes
            + self._Y4_chunk.nbytes + self._S4_chunk.nbytes
            + self.D_diag.nbytes * 4
            + 3 * blk_bytes
            + 2 * (self.K + 2) * (self.K + 2) * 8
        )
        self.working_set_mib = round(arr_bytes / (1024.0 * 1024.0), 2)
        self.block_storage_mib = round(3 * blk_bytes / (1024.0 * 1024.0), 2)
        self.setup_s = round(time.perf_counter() - t0, 3)

    def _fft5_forward_rows(self, arr_2d: np.ndarray) -> np.ndarray:
        """Exact 5D Radix-p FFT along spatial axis -> complex128 (cnt, n_w) on act_chi_vids."""
        cnt = arr_2d.shape[0]
        F = fftn(arr_2d.reshape((cnt,) + self.shape5), axes=(-5, -4, -3, -2, -1), workers=1)
        return F.reshape(cnt, self.N)[:, self.act_chi_vids]

    def _check_reality_probe(self, y: np.ndarray) -> float:
        self._Y2_buf.fill(0.0)
        self._Y2_buf[self.g2_valid] = y[self.g2_oids]
        F2 = fftn(self._Y2_buf.reshape(self.shape5), workers=1).ravel()
        max_im = float(np.max(np.abs(F2[self.act_chi_vids].imag)))

        self._Y3_buf.fill(0.0)
        self._Y3_buf[self.g3_o2, self.g3_t] = y[self.g3_o]
        F3 = self._fft5_forward_rows(self._Y3_buf) * self.ph3
        max_im = max(max_im, float(np.max(np.abs(F3.imag))))

        for p0 in range(0, self.n_cp, self.chunk_cp):
            p1 = min(self.n_cp, p0 + self.chunk_cp)
            cnt = p1 - p0
            buf = self._Y4_chunk[:cnt]
            buf.fill(0.0)
            e0, e1 = int(self.cp_ptr[p0]), int(self.cp_ptr[p1])
            if e0 < e1:
                buf[self.p4_p[e0:e1].astype(np.int32) - p0, self.p4_t[e0:e1].astype(np.int32)] = y[self.p4_o[e0:e1]]
            F4 = self._fft5_forward_rows(buf) * self.ph4[p0:p1]
            max_im = max(max_im, float(np.max(np.abs(F4.imag))))
        return max_im

    def _compute_fourier_tables(self, y: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        self._Y2_buf.fill(0.0)
        self._Y2_buf[self.g2_valid] = y[self.g2_oids]
        F2_full = fftn(self._Y2_buf.reshape(self.shape5), workers=1).ravel()
        f2 = F2_full[self.act_chi_vids].real.copy()

        self._Y3_buf.fill(0.0)
        self._Y3_buf[self.g3_o2, self.g3_t] = y[self.g3_o]
        f3 = (self._fft5_forward_rows(self._Y3_buf) * self.ph3).real

        f4 = np.empty((self.n_cp, self.n_w), dtype=np.float64)
        for p0 in range(0, self.n_cp, self.chunk_cp):
            p1 = min(self.n_cp, p0 + self.chunk_cp)
            cnt = p1 - p0
            buf = self._Y4_chunk[:cnt]
            buf.fill(0.0)
            e0, e1 = int(self.cp_ptr[p0]), int(self.cp_ptr[p1])
            if e0 < e1:
                buf[self.p4_p[e0:e1].astype(np.int32) - p0, self.p4_t[e0:e1].astype(np.int32)] = y[self.p4_o[e0:e1]]
            f4[p0:p1] = (self._fft5_forward_rows(buf) * self.ph4[p0:p1]).real
        return f2, f3, f4

    def _assemble_dense_orbit(
        self, c_loc: int, y: np.ndarray, f2: np.ndarray, f3: np.ndarray, f4: np.ndarray, add_C0: bool
    ) -> np.ndarray:
        c_id = int(self.active_orb_ids[c_loc])
        w0 = int(self.vid_to_w[int(self.chi_reps_vid[c_id])])
        ws = int(self.w_start[c_loc])
        wl = int(self.w_len[c_loc])
        f3_c = f3[:, ws : ws + wl]
        f4_c = f4[:, ws : ws + wl]
        m3 = f3_c[self.rep_to_k1o2, self.rep_to_w_local3[c_loc]]
        m4 = f4_c[self.raw_to_cp, self.raw_to_w_local[c_loc]]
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
            for Q_s, Q_T, Z_s in zip(self.Q_blocks[c_loc], self.Q_blocks_T[c_loc], Z_blocks[c_loc]):
                Zc += (Q_s @ Z_s) @ Q_T

            idx3 = self.rep_to_k1o2 * wl + self.rep_to_w_local3[c_loc].astype(np.int32)
            idx4 = self.raw_to_cp.astype(np.int32) * wl + self.raw_to_w_local[c_loc].astype(np.int32)
            if c_id == 0:
                adj[self.oid_1] += 2.0 * mc * self.rtN * Zc[0, 1]
                np.add.at(adj, self.oid_2_by_rep, 2.0 * mc * self.rtN * Zc[0, 2:])
                g2_w[w0] += mc * Zc[1, 1]
                g3_mat[:, ws : ws + wl] = np.bincount(
                    idx3, weights=2.0 * mc * Zc[1, 2:], minlength=self.n_k1_o2 * wl
                ).reshape((self.n_k1_o2, wl))
                z4_vals = mc * self.sym_mult * Zc[2 + self.pair_i, 2 + self.pair_j]
                g4_mat[:, ws : ws + wl] = np.bincount(
                    idx4, weights=z4_vals, minlength=self.n_cp * wl
                ).reshape((self.n_cp, wl))
            else:
                g2_w[w0] += mc * Zc[0, 0]
                g3_mat[:, ws : ws + wl] = np.bincount(
                    idx3, weights=2.0 * mc * Zc[0, 1:], minlength=self.n_k1_o2 * wl
                ).reshape((self.n_k1_o2, wl))
                z4_vals = mc * self.sym_mult * Zc[1 + self.pair_i, 1 + self.pair_j]
                g4_mat[:, ws : ws + wl] = np.bincount(
                    idx4, weights=z4_vals, minlength=self.n_cp * wl
                ).reshape((self.n_cp, wl))

        # Exact 5D Radix-p FFT adjoints (ZERO E_tr/E_ti matrices!)
        s2_full = np.zeros(self.N, dtype=np.complex128)
        s2_full[self.act_chi_vids] = g2_w
        w2_t = fftn(s2_full.reshape(self.shape5), workers=1).real.ravel()
        np.add.at(adj, self.g2_oids, w2_t[self.g2_valid])

        self._S3_buf.fill(0.0j)
        self._S3_buf[:, self.act_chi_vids] = g3_mat * self.ph3
        w3_mat = fftn(
            self._S3_buf.reshape((self.n_k1_o2,) + self.shape5), axes=(-5, -4, -3, -2, -1), workers=1
        ).real.reshape(self.n_k1_o2, self.N)
        np.add.at(adj, self.g3_o, w3_mat[self.g3_o2, self.g3_t])

        for p0 in range(0, self.n_cp, self.chunk_cp):
            p1 = min(self.n_cp, p0 + self.chunk_cp)
            cnt = p1 - p0
            e0, e1 = int(self.cp_ptr[p0]), int(self.cp_ptr[p1])
            if e0 == e1:
                continue
            sbuf = self._S4_chunk[:cnt]
            sbuf.fill(0.0j)
            sbuf[:, self.act_chi_vids] = g4_mat[p0:p1] * self.ph4[p0:p1]
            wbuf = fftn(
                sbuf.reshape((cnt,) + self.shape5), axes=(-5, -4, -3, -2, -1), workers=1
            ).real.reshape(cnt, self.N)
            wts = wbuf[self.p4_p[e0:e1].astype(np.int32) - p0, self.p4_t[e0:e1].astype(np.int32)]
            adj += np.bincount(self.p4_o[e0:e1], weights=wts, minlength=self.n_vars)
        return adj

    def forward_inact_las1(self, y: np.ndarray) -> np.ndarray:
        if self.n_inact == 0:
            return np.zeros(0, dtype=np.float64)
        self._Y2_buf.fill(0.0)
        self._Y2_buf[self.g2_valid] = y[self.g2_oids]
        F2 = fftn(self._Y2_buf.reshape(self.shape5), workers=1).ravel()
        return F2[self.inact_chi_vids].real.copy()

    def adjoint_inact_las1(self, z_inact: np.ndarray) -> np.ndarray:
        adj = np.zeros(self.n_vars, dtype=np.float64)
        if self.n_inact == 0:
            return adj
        s2_in = np.zeros(self.N, dtype=np.complex128)
        s2_in[self.inact_chi_vids] = self.mult_c[self.inact_orb_ids] * z_inact
        w2 = fftn(s2_in.reshape(self.shape5), workers=1).real.ravel()
        np.add.at(adj, self.g2_oids, w2[self.g2_valid])
        return adj

    def verify_dual_on_words(
        self,
        Z_blocks: List[List[np.ndarray]],
        words: np.ndarray,
        z_inact: Optional[np.ndarray] = None,
    ) -> Dict[str, Any]:
        """Zero-float witness validation + exact <Z*, M(y_emp(I))> >= 0 evaluation by sector."""
        W = np.asarray(words, dtype=np.int64) % self.p
        m_I = len(W)
        diff = np.abs(W[:, None, :] - W[None, :, :])
        lee_d = np.minimum(diff, self.p - diff)
        adj_m = np.all(lee_d <= 1, axis=2)
        np.fill_diagonal(adj_m, False)
        assert not bool(np.any(adj_m)), "Words are NOT an independent set in C_p^{box 5}!"

        w_vids = (W @ self.strides).astype(np.int32)
        in_I = np.zeros(self.N, dtype=bool)
        in_I[w_vids] = True
        assert int(np.sum(in_I)) == m_I

        # Compute hit_mask and sparse edge list (much leaner than dense 810 x 367 x 5!)
        w_plus_r = (((W[None, :, :] + self.reps_coords[:, None, :]) % self.p) @ self.strides).astype(np.int32)
        hit_b, hit_i = np.where(in_I[w_plus_r])
        hit_com = ((W[hit_i] + self.inv2 * self.reps_coords[hit_b]) % self.p).astype(np.float64)
        Wf = W.astype(np.float64)

        tot_eval = 0.0
        by_sector = {"DC": 0.0, "Active_A5": 0.0, "Z_Gal": 0.0, "inact_Las1": 0.0}
        for c_loc, c_id in enumerate(self.active_orb_ids.tolist()):
            mc = self.mult_c[c_id]
            ch_c = self.chi_reps_coords[c_id].astype(np.float64)
            ang0 = -2.0 * math.pi * (Wf @ ch_c) / float(self.p)
            v0 = complex(float(np.sum(np.cos(ang0))), float(np.sum(np.sin(ang0))))
            ang_h = -2.0 * math.pi * (hit_com @ ch_c) / float(self.p)
            vb_r = np.bincount(hit_b, weights=np.cos(ang_h), minlength=self.K)
            vb_i = np.bincount(hit_b, weights=np.sin(ang_h), minlength=self.K)
            vb = vb_r + 1j * vb_i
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
                ang0 = -2.0 * math.pi * (Wf @ ch_c) / float(self.p)
                v0_sq = float(np.sum(np.cos(ang0))) ** 2 + float(np.sum(np.sin(ang0))) ** 2
                val_in = mc * float(z_inact[k_i]) * v0_sq / float(self.N)
                tot_eval += val_in
                by_sector["inact_Las1"] += val_in

        assert tot_eval >= -1e-7, f"Negative dual evaluation on valid witness: {tot_eval}"
        return {
            "n_words": int(m_I),
            "n_kne1_edges_in_witness": int(len(hit_b)),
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
        """Strictly PD classical distribution: 25% empty + 25% singletons + 45% k_ne=1 pairs + 5% full non-edge pairs!"""
        y_int = np.zeros(self.n_vars, dtype=np.float64)
        y_int[self.oid_1] = 0.25 / float(self.N) + 0.50 * (2.0 / float(self.N))
        y_int[self.base_oid2 : self.base_oid3] = 0.05 / float(self.N * self.K_full)
        y_int[self.base_oid2 + self.k1_o2_global] += 0.45 / float(self.N * self.K)
        return y_int

    def build_lovasz_primal_2pt(self) -> np.ndarray:
        """Exact closed-form 5D tensor product Lovasz optimal 2-point vector (zero on edges, N*y[0]=TH_p^5)."""
        th_p = TH5 if self.p == 5 else TH7
        m = self.p // 2
        A = (th_p * th_p) / float(self.p)
        cos_pi_p = math.cos(math.pi / float(self.p))
        t_arr = np.arange(self.p, dtype=np.float64)
        x_1d = (A / float(self.p)) * (1.0 + np.cos(2.0 * math.pi * m * t_arr / float(self.p)) / cos_pi_p)
        x_1d[1] = 0.0
        x_1d[self.p - 1] = 0.0
        assert abs(float(x_1d[0]) - th_p / float(self.p)) < 1e-12 and float(np.min(x_1d)) >= 0.0

        y_lov = np.zeros(self.n_vars, dtype=np.float64)
        y_lov[self.oid_1] = (th_p ** 5) / float(self.N)
        # Assign exact 2-pt orbit values by product of x_1d along each orbit's Lee rep
        for idx_r in range(len(self.all_ne_reps)):
            v = int(self.all_ne_reps[idx_r])
            oid = int(self.grid2[v])
            if y_lov[oid] == 0.0:
                y_lov[oid] = float(np.prod(x_1d[self.coords[v]]))
        return y_lov

    def build_lovasz_dual_blocks(self) -> Tuple[List[List[np.ndarray]], np.ndarray]:
        """Exact closed-form Lovasz theta^5 PSD dual (z00 = TH_p^5, 0 on pair blocks) for ADMM warm-start!"""
        th_p = TH5 if self.p == 5 else TH7
        th5 = th_p ** 5
        c0 = 1.0 / (2.0 * math.cos(math.pi / float(self.p)))
        cos_p = np.cos(2.0 * math.pi * np.arange(self.p) / float(self.p))
        dhat_1d = 1.0 + 2.0 * c0 * cos_p
        dhat_1d[self.p // 2] = 0.0
        dhat_1d[self.p - (self.p // 2)] = 0.0

        Z_lov_blocks: List[List[np.ndarray]] = []
        for c_loc, c_id in enumerate(self.active_orb_ids.tolist()):
            ch = self.chi_reps_coords[c_id]
            dh_c = float(np.prod(dhat_1d[ch]))
            dims_c = self.block_dims[c_loc]
            if c_id == 0:
                e0 = np.zeros(self.K + 2, dtype=np.float64)
                e1 = np.zeros(self.K + 2, dtype=np.float64)
                e0[0] = 1.0
                e1[1] = 1.0
                v_dc = math.sqrt(th5) * e0 - (self.rtN / math.sqrt(th5)) * e1
                Z_lov_blocks.append([np.outer(Q_T @ v_dc, Q_T @ v_dc) for Q_T in self.Q_blocks_T[c_loc]])
            elif dh_c > 1e-15:
                e0 = np.zeros(self.K + 1, dtype=np.float64)
                e0[0] = 1.0
                Z_lov_blocks.append([dh_c * np.outer(Q_T @ e0, Q_T @ e0) for Q_T in self.Q_blocks_T[c_loc]])
            else:
                Z_lov_blocks.append([np.zeros((d, d), dtype=np.float64) for d in dims_c])

        Z_lov_inact = np.zeros(self.n_inact, dtype=np.float64)
        for k_i, c_id in enumerate(self.inact_orb_ids.tolist()):
            Z_lov_inact[k_i] = float(np.prod(dhat_1d[self.chi_reps_coords[c_id]]))
        return Z_lov_blocks, Z_lov_inact

    def build_lovasz_polisher_basis_rank1(self) -> Optional[Dict[str, Any]]:
        """
        Rank-1 vectorized (< 0.5 MiB!) exact 5D B_5-invariant Lovasz-Cosine PSD Dual Polisher Basis!
        Stores ONLY the rank-1 vectors q0, q4, q34 per block (zero 188 MiB dense copies!) and their
        exact adjoint vectors az_lov2, az_lov4, az_lov34 (calculus-optimal beta^* = 2 * beta_min!).
        """
        th_p = TH5 if self.p == 5 else TH7
        th5 = th_p ** 5
        dhat_0 = float(self.N) / th5
        c0 = 1.0 / (2.0 * math.cos(math.pi / float(self.p)))
        cos_p = np.cos(2.0 * math.pi * np.arange(self.p) / float(self.p))
        dhat_1d = 1.0 + 2.0 * c0 * cos_p
        dhat_1d[self.p // 2] = 0.0
        dhat_1d[self.p - (self.p // 2)] = 0.0

        for c_id in self.inact_orb_ids.tolist():
            if float(np.prod(dhat_1d[self.chi_reps_coords[c_id]])) > 1e-12:
                return None

        # Pass 1: Build rank-1 vectors for Z_lov2 and Z_lov4 and compute exact adjoints!
        dh_by_loc: List[float] = []
        q0_by_loc: List[List[np.ndarray]] = []
        q4_by_loc: List[List[np.ndarray]] = []
        vc4_by_loc: List[Optional[np.ndarray]] = []

        Z2_tmp: List[List[np.ndarray]] = []
        Z4_tmp: List[List[np.ndarray]] = []
        e0 = np.zeros(self.K + 1, dtype=np.float64)
        e0[0] = 1.0

        for c_loc, c_id in enumerate(self.active_orb_ids.tolist()):
            dims_c = self.block_dims[c_loc]
            if c_id == 0:
                dh_by_loc.append(0.0)
                q0_by_loc.append([])
                q4_by_loc.append([])
                vc4_by_loc.append(None)
                Z2_tmp.append([np.zeros((d, d), dtype=np.float64) for d in dims_c])
                Z4_tmp.append([np.zeros((d, d), dtype=np.float64) for d in dims_c])
                continue
            ch = self.chi_reps_coords[c_id].astype(np.float64)
            dh_c = float(np.prod(dhat_1d[self.chi_reps_coords[c_id]]))
            dh_by_loc.append(dh_c)
            if dh_c <= 1e-15:
                q0_by_loc.append([])
                q4_by_loc.append([])
                vc4_by_loc.append(None)
                Z2_tmp.append([np.zeros((d, d), dtype=np.float64) for d in dims_c])
                Z4_tmp.append([np.zeros((d, d), dtype=np.float64) for d in dims_c])
                continue

            ang_r = 2.0 * math.pi * float(self.inv2) * (self.reps_coords.astype(np.float64) @ ch) / float(self.p)
            vc_4 = np.zeros(self.K + 1, dtype=np.float64)
            vc_4[1:] = np.cos(ang_r)
            vc4_by_loc.append(vc_4)

            q0_l = [Q_T @ e0 for Q_T in self.Q_blocks_T[c_loc]]
            q4_l = [Q_T @ vc_4 for Q_T in self.Q_blocks_T[c_loc]]
            q0_by_loc.append(q0_l)
            q4_by_loc.append(q4_l)
            Z2_tmp.append([dh_c * np.outer(v, v) for v in q0_l])
            Z4_tmp.append([dh_c * np.outer(v, v) for v in q4_l])

        az_lov2 = self.adjoint_A_blocks(Z2_tmp)
        az_lov4 = self.adjoint_A_blocks(Z4_tmp)
        del Z2_tmp, Z4_tmp

        beta_min_3 = float(np.max(az_lov4[self.base_oid3 : self.base_oid4] / (2.0 * dhat_0 * self.m_comb_3)))
        beta3 = max(1.0, 2.0 * beta_min_3)

        q34_by_loc: List[List[np.ndarray]] = []
        Z34_tmp: List[List[np.ndarray]] = []
        for c_loc, c_id in enumerate(self.active_orb_ids.tolist()):
            dims_c = self.block_dims[c_loc]
            vc_4 = vc4_by_loc[c_loc]
            dh_c = dh_by_loc[c_loc]
            if vc_4 is None or dh_c <= 1e-15:
                q34_by_loc.append([])
                Z34_tmp.append([np.zeros((d, d), dtype=np.float64) for d in dims_c])
                continue
            vc_34 = vc_4.copy()
            vc_34[0] = beta3
            q34_l = [Q_T @ vc_34 for Q_T in self.Q_blocks_T[c_loc]]
            q34_by_loc.append(q34_l)
            Z34_tmp.append([dh_c * np.outer(v, v) for v in q34_l])

        az_lov34 = self.adjoint_A_blocks(Z34_tmp)
        del Z34_tmp, vc4_by_loc

        assert float(np.max(np.abs(az_lov2[self.base_oid2 : self.base_oid3] + dhat_0 * self.m_comb_2))) < 1e-8
        assert float(np.max(np.abs(az_lov2[self.base_oid3 :]))) < 1e-8
        assert float(np.max(np.abs(az_lov4[self.base_oid4 :] + dhat_0 * self.m_comb_4))) < 1e-7
        assert float(np.max(az_lov34[self.base_oid3 : self.base_oid4])) < -1e-5
        assert float(np.max(az_lov34[self.base_oid4 :])) < -1e-5

        return {
            "dh_by_loc": dh_by_loc,
            "q0_by_loc": q0_by_loc,
            "q4_by_loc": q4_by_loc,
            "q34_by_loc": q34_by_loc,
            "az_lov2": az_lov2,
            "az_lov4": az_lov4,
            "az_lov34": az_lov34,
            "beta_min_3": beta_min_3,
            "beta3": beta3,
            "dhat_0": dhat_0,
        }

    def eval_dual_certificate(
        self,
        Z_b: List[List[np.ndarray]],
        z_inact: np.ndarray,
        s_max_known: Optional[float] = None,
    ) -> Dict[str, Any]:
        """Zero-solver-trust evaluation separating box_las2_ub (relaxed Las_2^+) vs poly_alpha_ub (integer alpha)."""
        th_p = TH5 if self.p == 5 else TH7
        th5 = th_p ** 5
        s_cap = (th5 + 0.05) if s_max_known is None else float(s_max_known)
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

        s_ref = float(int(math.floor(th5)))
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
            "P_at_th5": float(P(th5)),
            "tau_234": [tau2, tau3, tau4],
            "delta_234": [del2, del3, del4],
            "z00": z00,
            "neg_az0": -az0,
            "_AZ": AZ,
        }

    def polish_dual_for_box_ub(
        self,
        Z_b: List[List[np.ndarray]],
        z_inact: np.ndarray,
        pol_basis: Optional[Dict[str, Any]],
        build_explicit_Z: bool = True,
        base_ev_cached: Optional[Dict[str, Any]] = None,
    ) -> Dict[str, Any]:
        """Rank-1 Lovasz-Cosine PSD dual polisher (zero extra adjoint call when base_ev_cached given!)."""
        base_ev = self.eval_dual_certificate(Z_b, z_inact) if base_ev_cached is None else base_ev_cached
        if pol_basis is None:
            return {
                "best_eval": base_ev,
                "base_eval": base_ev,
                "best_box_ub_est": base_ev["box_las2_ub"],
                "strict_zero_leak_box_ub": None,
                "eps_best": [0.0, 0.0, 0.0],
                "eps_strict": [0.0, 0.0, 0.0],
                "Z_pol": (Z_b, z_inact),
                "min_eig_Z_pol": None,
            }

        AZ0 = base_ev["_AZ"]
        z00 = base_ev["z00"]
        az4_b = pol_basis["az_lov4"]
        az34_b = pol_basis["az_lov34"]
        az2_b = pol_basis["az_lov2"]

        def box_from_eps(e4: float, e3: float, e2: float) -> float:
            az = AZ0 + e4 * az4_b + e3 * az34_b + e2 * az2_b
            denom = -float(az[self.oid_1]) - float(np.sum(np.maximum(0.0, az[1:])))
            return (float(self.N) * z00 / denom) if denom > 1e-12 else float("inf")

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

        best_ub = base_ev["box_las2_ub"]
        best_eps = (0.0, 0.0, 0.0)
        if ub_strict < best_ub:
            best_ub = ub_strict
            best_eps = (e4_strict, e3_strict, e2_strict)

        pos_only4 = pos4_r[pos4_r > 0.0]
        cand_e4 = [0.0, e4_strict]
        if len(pos_only4) > 0:
            qs = np.quantile(pos_only4, [0.50, 0.80, 0.92, 0.96, 0.99, 0.996, 0.999, 1.0])
            cand_e4.extend([float(x) for x in qs])

        for e4 in cand_e4:
            az_t4 = AZ0 + e4 * az4_b
            r3 = np.maximum(0.0, az_t4[self.base_oid3 : self.base_oid4]) / neg3
            r3_pos = r3[r3 > 0.0]
            cand_e3 = [0.0]
            if len(r3_pos) > 0:
                cand_e3.extend([float(x) for x in np.quantile(r3_pos, [0.5, 0.85, 0.96, 1.0])])
            for e3 in cand_e3:
                az_t3 = az_t4 + e3 * az34_b
                r2 = np.maximum(0.0, az_t3[self.base_oid2 : self.base_oid3]) / neg2
                cand_e2 = [0.0] + [float(x) for x in np.unique(r2[r2 > 0.0])]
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
        dh_l = pol_basis["dh_by_loc"]
        q0_l = pol_basis["q0_by_loc"]
        q4_l = pol_basis["q4_by_loc"]
        q34_l = pol_basis["q34_by_loc"]
        Z_pol: List[List[np.ndarray]] = []
        for c_loc in range(self.n_active):
            dh_c = dh_l[c_loc]
            orb_pol: List[np.ndarray] = []
            for b_i, Zm in enumerate(Z_b[c_loc]):
                Zp = Zm.copy()
                if dh_c > 1e-15 and len(q0_l[c_loc]) > 0:
                    if e4_b > 0.0:
                        v = q4_l[c_loc][b_i]
                        Zp += (e4_b * dh_c) * np.outer(v, v)
                    if e3_b > 0.0:
                        v = q34_l[c_loc][b_i]
                        Zp += (e3_b * dh_c) * np.outer(v, v)
                    if e2_b > 0.0:
                        v = q0_l[c_loc][b_i]
                        Zp += (e2_b * dh_c) * np.outer(v, v)
                orb_pol.append(Zp)
            Z_pol.append(orb_pol)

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
        inact_map = {int(c_id): int(k_i) for k_i, c_id in enumerate(self.inact_orb_ids.tolist())}
        act_map = {int(c_id): int(c_loc) for c_loc, c_id in enumerate(self.active_orb_ids.tolist())}

        per_orbit: List[Dict[str, Any]] = []
        tot_tr = tot_f2 = tot_las1_tr = 0.0
        sec_tr: Dict[str, float] = {"DC": 0.0, "Active_A5": 0.0, "Z_Gal": 0.0}
        sec_f2: Dict[str, float] = {"DC": 0.0, "Active_A5": 0.0, "Z_Gal": 0.0}
        n3_tr: Dict[str, float] = {}

        for c_id in range(self.C):
            mc = float(self.mult_c[c_id])
            sec = self.chi_sector[c_id]
            w5 = int(self.chi_wt5[c_id])
            n2 = int(self.chi_n2[c_id])
            n3 = int(self.chi_n3[c_id])
            if c_id in act_map:
                c_loc = act_map[c_id]
                eigs_all = np.concatenate([
                    np.linalg.eigvalsh(0.5 * (Zm + Zm.T)) for Zm in Z_blocks[c_loc]
                ])
                tr_c = float(np.sum(np.maximum(0.0, eigs_all)))
                f2_c = float(np.sum(eigs_all * eigs_all))
                top_ev = float(np.max(eigs_all))
                rank_1e6 = int(np.sum(eigs_all > 1e-6 * max(1.0, top_ev)))
                las1_row = 1 if c_id == 0 else 0
                z_las1 = 0.0
                for Q_s, Z_s in zip(self.Q_blocks[c_loc], Z_blocks[c_loc]):
                    rv = Q_s.getrow(las1_row).toarray().ravel()
                    if np.any(rv != 0.0):
                        z_las1 += float(rv @ (Z_s @ rv))
                mode_c = "Las2_kne1"
            else:
                zv = float(z_inact[inact_map[c_id]])
                tr_c, f2_c, top_ev, z_las1 = zv, zv * zv, zv, zv
                rank_1e6 = 1 if zv > 1e-9 else 0
                mode_c = "Las1_scalar"

            w_tr = mc * tr_c
            w_f2 = mc * f2_c
            tot_tr += w_tr
            tot_f2 += w_f2
            tot_las1_tr += mc * z_las1
            sec_tr[sec] = sec_tr.get(sec, 0.0) + w_tr
            sec_f2[sec] = sec_f2.get(sec, 0.0) + w_f2
            n3_tr[f"n3_{n3}"] = n3_tr.get(f"n3_{n3}", 0.0) + w_tr
            per_orbit.append({
                "orbit_id": int(c_id),
                "lee_rep": self.chi_reps_coords[c_id].tolist(),
                "mult": int(round(mc)),
                "sector": sec,
                "wt5": w5,
                "n2": n2,
                "n3": n3,
                "mode": mode_c,
                "z_las1_diag": round(z_las1, 6),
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
            "non_las1_pair_trace_share_pct": round(100.0 * max(0.0, tot_tr - tot_las1_tr) / max(tot_tr, 1e-12), 4),
            "by_sector_trace_share_pct": {k: round(100.0 * v / max(tot_tr, 1e-12), 4) for k, v in sec_tr.items()},
            "by_sector_frob2_share_pct": {k: round(100.0 * v / max(tot_f2, 1e-12), 4) for k, v in sec_f2.items()},
            "by_n3_trace_share_pct": {k: round(100.0 * v / max(tot_tr, 1e-12), 4) for k, v in sorted(n3_tr.items())},
            "top15_orbits_by_trace": sorted(per_orbit, key=lambda x: -x["trace_share_pct"])[:15],
        }
        if words is not None:
            out["witness_eval"] = self.verify_dual_on_words(Z_blocks, words, z_inact=z_inact)
        return out

    def solve_fixed_iter_admm(
        self,
        opt_iters: int = 400,
        feas_iters: int = 60,
        rho_init: float = 4.0,
        alpha_relax: float = 1.65,
        check_every: int = 100,
        known_primal_lb: float = 0.0,
        verbose: bool = True,
    ) -> Dict[str, Any]:
        """100% FIXED-ITERATION exact 5D-FFT Parseval-ADMM for pure k_ne = 1 Las_2^+(C_p^{box 5})."""
        t0 = time.perf_counter()
        pol_basis = self.build_lovasz_polisher_basis_rank1()
        y_int = self.build_interior_classical_y()
        Bi = self.forward_A_blocks(y_int, add_C0=True)
        min_ev_int = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for orb in Bi for M in orb)
        assert min_ev_int > 1e-10, f"Interior anchor not PD: {min_ev_int}"

        rho = float(rho_init)
        y_lov = self.build_lovasz_primal_2pt()
        y = 0.95 * y_lov + 0.05 * y_int
        A_b = self.forward_A_blocks(y, add_C0=True)
        X_b = [[self._psd_proj(M, 0.0) for M in orb] for orb in A_b]
        # Warm-start ADMM dual U_b = -Z_lov / rho at exact Lovasz theta^5 optimum!
        Z_lov_b, z_lov_in = self.build_lovasz_dual_blocks()
        U_b = [[-Zm / rho for Zm in orb] for orb in Z_lov_b]
        del Z_lov_b, y_lov
        a_in = self.forward_inact_las1(y) if self.n_inact > 0 else np.zeros(0, dtype=np.float64)
        x_in = np.maximum(0.0, a_in)
        u_in = -z_lov_in / rho if self.n_inact > 0 else np.zeros(0, dtype=np.float64)
        del z_lov_in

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
            ev_d = self.eval_dual_certificate(Z_b, z_in)
            pol_est = self.polish_dual_for_box_ub(Z_b, z_in, pol_basis, build_explicit_Z=False, base_ev_cached=ev_d)
            ev_d.pop("_AZ", None)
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
                        f"    [5D-FFT C_{self.p}^5 ({self.active_mode}) it={it:4d} {time.perf_counter()-t0:5.1f}s rho={rho:5.2f}] "
                        f"obj={obj_now:.5f} r0={r0_now:.5f} | p={p_res:.2e} d={d_res:.2e} | "
                        f"box_raw={rbs} box_pol={pbs} strict0={sbs} | poly={ps}"
                    )

        # Free ADMM workspace before building explicit polished dual Z_pol (keeps peak RAM minimal!)
        del A_b, X_b, U_b, a_in, x_in, u_in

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
            best_meta_box.pop("_AZ", None)
            best_box_ub = float(best_meta_box["box_las2_ub"])
            if pol_res["min_eig_Z_pol"] is not None:
                best_z_ev_box = float(pol_res["min_eig_Z_pol"])
            best_Z_box_pol = pol_res["Z_pol"]
            pol_eps_best = pol_res["eps_best"]
            pol_eps_strict = pol_res["eps_strict"]
            strict_box_cert = pol_res["strict_zero_leak_box_ub"]
            if float(best_meta_box["poly_alpha_ub"]) < best_poly_ub:
                best_poly_ub = float(best_meta_box["poly_alpha_ub"])
                best_z_ev_poly = best_z_ev_box
                best_Z_poly = best_Z_box_pol
                best_meta_poly = best_meta_box

        # Fixed-iter primal feasibility polish + exact interior blend against y_int -> zero-solver-trust primal LB!
        obj_cap = min(float(self.N * y[self.oid_1]), best_box_ub) if math.isfinite(best_box_ub) else float(self.N * y[self.oid_1])
        a_in_int = self.forward_inact_las1(y_int) if self.n_inact > 0 else np.zeros(0)

        def exact_interior_blend(y_cand: np.ndarray) -> Tuple[np.ndarray, float, float, float]:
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
                    if self.n_inact > 0 and float(np.min((1.0 - mid) * a_in_cand + mid * a_in_int)) < 1e-10:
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
            y_b = (1.0 - lam) * y_cand + lam * y_int
            Ab = self.forward_A_blocks(y_b, add_C0=True)
            mev = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for orb in Ab for M in orb)
            min_in = float(np.min(self.forward_inact_las1(y_b))) if self.n_inact > 0 else 0.0
            assert mev >= 0.0 and min_in >= -1e-12 and float(np.min(y_b)) >= 0.0
            return y_b, lam, mev, float(self.N * y_b[self.oid_1])

        y_c1, lam1, mev1, obj1 = exact_interior_blend(y)

        if feas_iters > 0:
            feas_floor = 2e-7
            yf = 0.998 * y + 0.002 * y_int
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
            del Af_b, Xf_b, Uf_b, af_in, xf_in, uf_in
            y_c2, lam2, mev2, obj2 = exact_interior_blend(yf)
        else:
            y_c2, lam2, mev2, obj2 = y_c1, lam1, mev1, obj1

        if obj2 >= obj1:
            y_cert, lam_b, min_ev_c, primal_lb_las2 = y_c2, lam2, mev2, obj2
        else:
            y_cert, lam_b, min_ev_c, primal_lb_las2 = y_c1, lam1, mev1, obj1

        box_viol_cert = float(np.max(y_cert[1:] - y_cert[self.oid_1]))
        assert box_viol_cert <= 1e-15

        primal_lb_total = max(primal_lb_las2, float(known_primal_lb))
        best_cert_ub = min(best_poly_ub, best_box_ub)
        min_z_ev_both = min(best_z_ev_box, best_z_ev_poly) if best_Z_poly is not None else best_z_ev_box
        rak5_cert = rak5.verify_unrestricted_bd_las2_certificate(
            p=self.p,
            d=5,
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
            "d": 5,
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
            "primal_lb_las2_root5": round(primal_lb_las2 ** 0.2, 6),
            "primal_blend_lambda": round(lam_b, 6),
            "primal_min_eig_all_orbits": float(min_ev_c),
            "known_classical_lb": round(float(known_primal_lb), 6),
            "certified_raw_box_las2_ub": round(best_raw_box_ub, 6) if math.isfinite(best_raw_box_ub) else None,
            "certified_box_las2_ub": round(best_box_ub, 6) if math.isfinite(best_box_ub) else None,
            "root5_box_las2_ub": round(best_box_ub ** 0.2, 6) if math.isfinite(best_box_ub) else None,
            "certified_strict_zero_leak_box_ub": strict_box_cert,
            "lovasz_polisher_eps_best": pol_eps_best,
            "lovasz_polisher_eps_strict": pol_eps_strict,
            "certified_poly_alpha_ub": round(best_poly_ub, 6) if math.isfinite(best_poly_ub) else None,
            "root5_poly_alpha_ub": round(best_poly_ub ** 0.2, 6) if math.isfinite(best_poly_ub) else None,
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
        }


def _self_test() -> None:
    print("=" * 80)
    print("b5_kne1_fft_engine.py Self-Test: 5D Radix-p FFT C_5^5 (21/21) & C_7^5 (56/56)!")
    print("=" * 80)
    eng5 = UnrestrictedB5Kne1FFTEngine(p=5, active_mode="full", chunk_cp=32)
    print(
        f"[C_5^5 5D-FFT FULL 21/21] setup={eng5.setup_s:.2f}s | K1={eng5.K}/{eng5.K_full}, n_cp={eng5.n_cp}, "
        f"vars={eng5.n_vars:,} (2pt={eng5.n_orb_2}, 3pt={eng5.n_orb_3}, 4pt={eng5.n_orb_4}), ws={eng5.working_set_mib} MiB | "
        f"imag={eng5.max_imag_err:.1e}, blk={eng5.block_diag_err:.1e}, adj={eng5.adjoint_err:.1e}, pars={eng5.parseval_err:.1e}"
    )
    r5 = eng5.solve_fixed_iter_admm(opt_iters=500, feas_iters=60, rho_init=4.0, check_every=100, known_primal_lb=50.0, verbose=True)
    print(
        f"  C_5^5 FULL 21/21 (300 iters): primal={r5['primal_lb_las2_certified']}, "
        f"box_pol={r5['certified_box_las2_ub']}, strict0={r5['certified_strict_zero_leak_box_ub']}, "
        f"poly={r5['certified_poly_alpha_ub']} | rak5_valid={r5['rak5_certificate']['valid']}, "
        f"odd_guard={r5['rak5_certificate']['c5_pow5_odd_guard_triggered']}"
    )
    del eng5, r5

    eng7 = UnrestrictedB5Kne1FFTEngine(p=7, active_mode="full", chunk_cp=32)
    print(
        f"\n[C_7^5 5D-FFT FULL 56/56] setup={eng7.setup_s:.2f}s | K1={eng7.K}/{eng7.K_full}, n_cp={eng7.n_cp}, "
        f"vars={eng7.n_vars:,} (2pt={eng7.n_orb_2}, 3pt={eng7.n_orb_3}, 4pt={eng7.n_orb_4}), ws={eng7.working_set_mib} MiB | "
        f"imag={eng7.max_imag_err:.1e}, blk={eng7.block_diag_err:.1e}, adj={eng7.adjoint_err:.1e}, pars={eng7.parseval_err:.1e}"
    )
    r7 = eng7.solve_fixed_iter_admm(opt_iters=80, feas_iters=0, rho_init=8.0, check_every=20, known_primal_lb=367.0, verbose=True)
    print(
        f"  C_7^5 FULL 56/56 80-iter test: obj={r7['history'][-1]['primal_raw']}, "
        f"r0={r7['history'][-1]['dual_r0_raw']}, box_pol={r7['certified_box_las2_ub']}, poly={r7['certified_poly_alpha_ub']}"
    )


if __name__ == "__main__":
    _self_test()
