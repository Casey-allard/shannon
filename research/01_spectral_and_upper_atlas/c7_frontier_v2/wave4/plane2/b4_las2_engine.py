#!/usr/bin/env python3
"""
Plane 2 — Wave 4 Core Engine (`P2-H2.v4`):
Exact B_4-Symmetric (|B_4| = 384) Parseval-ADMM Las_2^+ Engine for Unrestricted C_p^{box 4}
(p = 5: N = 625, 15 B_4 char orbits, 354 canonical pair orbits;
 p = 7: N = 2,401, 35 B_4 char orbits, 4,850 canonical pair orbits — 138.8x exact compression!).

Features:
  - 100% deterministic fixed-iteration updates (ZERO wall-clock stopping, ZERO /tmp, ZERO __pycache__).
  - Exact center-of-mass real phase gauge (S19-3 verified < 1e-11).
  - Exact commuting involution sparse orthogonal block-diagonalization of every M(chi_c)
    (up to 8 blocks per character orbit -> ~15x faster eigh & < 450 MiB total RSS on C_7^4!).
  - Exact active-shell proximal Parseval-ADMM: supports ANY active orbit subset S <= {0..n_C-1}
    (e.g., full 15 orbits on C_5^4; DC + Active_A4(n_2 <= 1) = 9 orbits or DC + Active_A4 = 15 orbits on C_7^4),
    evaluating the EXACT dual constraint A^*(Z) on ALL ~1.35M B_4 4-point orbits of unrestricted C_7^4!
  - Wave 2 Note 1 principal-minor box bounds 0 <= y_o <= y_1 enforced strictly in BOTH primal & dual.
  - Strictly honors UNRESTRICTED-SCOPE: bounds alpha(C_p^{box 4}) ONLY, NOT Theta(C_p) without G3!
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
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.linalg import eigh as sp_eigh
from scipy.sparse import csc_matrix

REFEREE_W4_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/referee")
if str(REFEREE_W4_DIR) not in sys.path:
    sys.path.insert(0, str(REFEREE_W4_DIR))

import referee_audit_kit_w4 as rak4  # noqa: E402

TH5 = math.sqrt(5.0)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def sort4_cols(
    c0: np.ndarray, c1: np.ndarray, c2: np.ndarray, c3: np.ndarray
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    a0, a1 = np.minimum(c0, c1), np.maximum(c0, c1)
    a2, a3 = np.minimum(c2, c3), np.maximum(c2, c3)
    b0, b2 = np.minimum(a0, a2), np.maximum(a0, a2)
    b1, b3 = np.minimum(a1, a3), np.maximum(a1, a3)
    m1, m2 = np.minimum(b1, b2), np.maximum(b1, b2)
    return b0, m1, m2, b3


def canon_b4_ksets(pts_coords: np.ndarray, p: int) -> np.ndarray:
    """
    Exact G = Z_p^4 rtimes B_4 canonical 64-bit key for k-sets (k in {2, 3, 4}) of points in Z_p^4!
    pts_coords: (M, k, 4) int16.
    Uses O(1) per-column sign normalization + sort4_cols across all k! ordered anchor-shifted tuples.
    """
    M, k, _ = pts_coords.shape
    assert k in (2, 3, 4)
    best = np.full(M, np.iinfo(np.int64).max, dtype=np.int64)
    if k == 2:
        d0 = (pts_coords[:, 1, :] - pts_coords[:, 0, :]) % p
        lee = np.minimum(d0, p - d0).astype(np.int64)
        s0, s1, s2, s3 = sort4_cols(lee[:, 0], lee[:, 1], lee[:, 2], lee[:, 3])
        return (s0 << 12) | (s1 << 8) | (s2 << 4) | s3

    if k == 3:
        p2 = p * p
        c_vals = np.arange(p2, dtype=np.int32)
        u_v, v_v = c_vals // p, c_vals % p
        neg_c = (((-u_v) % p) * p + ((-v_v) % p)).astype(np.int32)
        min_c = np.minimum(c_vals, neg_c).astype(np.int64)
        for anc in range(3):
            others = [j for j in range(3) if j != anc]
            a_c = pts_coords[:, anc, :]
            d0 = (pts_coords[:, others[0], :] - a_c) % p
            d1 = (pts_coords[:, others[1], :] - a_c) % p
            for o0, o1 in ((d0, d1), (d1, d0)):
                cols = min_c[o0 * p + o1]
                s0, s1, s2, s3 = sort4_cols(cols[:, 0], cols[:, 1], cols[:, 2], cols[:, 3])
                code = (s0 << 18) | (s1 << 12) | (s2 << 6) | s3
                best = np.minimum(best, code)
        return best

    # k == 4
    p2 = p * p
    p3 = p2 * p
    c_vals = np.arange(p3, dtype=np.int32)
    u_v = c_vals // p2
    v_v = (c_vals // p) % p
    w_v = c_vals % p
    neg_c = (((-u_v) % p) * p2 + ((-v_v) % p) * p + ((-w_v) % p)).astype(np.int32)
    min_c = np.minimum(c_vals, neg_c).astype(np.int64)
    for anc in range(4):
        others = [j for j in range(4) if j != anc]
        a_c = pts_coords[:, anc, :]
        d0 = (pts_coords[:, others[0], :] - a_c) % p
        d1 = (pts_coords[:, others[1], :] - a_c) % p
        d2 = (pts_coords[:, others[2], :] - a_c) % p
        for o0, o1, o2 in itertools.permutations((d0, d1, d2)):
            cols = min_c[o0 * p2 + o1 * p + o2]
            s0, s1, s2, s3 = sort4_cols(cols[:, 0], cols[:, 1], cols[:, 2], cols[:, 3])
            code = (s0 << 27) | (s1 << 18) | (s2 << 9) | s3
            best = np.minimum(best, code)
    return best


def build_involution_blocks(inv_perms: List[np.ndarray], M_dim: int) -> List[csc_matrix]:
    """
    Given a commuting list of involution permutations (each length M_dim, P^2 = I, P_a P_b = P_b P_a),
    build the exact sparse real orthogonal block-diagonalization matrices Q_s (each M_dim x d_s,
    Q_s^T Q_s = I, sum_s Q_s Q_s^T = I) decomposing any commuting symmetric matrix into 2^r blocks!
    """
    r = len(inv_perms)
    if r == 0:
        eye = csc_matrix((np.ones(M_dim, dtype=np.float64), (np.arange(M_dim), np.arange(M_dim))), shape=(M_dim, M_dim))
        return [eye]

    # Verify involution + pairwise commutation!
    ident = np.arange(M_dim, dtype=np.int32)
    for a in range(r):
        assert np.array_equal(inv_perms[a][inv_perms[a]], ident), f"Involution {a} failed P^2=I"
        for b in range(a + 1, r):
            assert np.array_equal(inv_perms[a][inv_perms[b]], inv_perms[b][inv_perms[a]]), f"Non-commuting ({a},{b})"

    # Generate all 2^r group elements and their character sign tables
    G_elems: List[np.ndarray] = []
    G_bits: List[Tuple[int, ...]] = []
    for bits in itertools.product((0, 1), repeat=r):
        cur = ident.copy()
        for k_i, bit in enumerate(bits):
            if bit:
                cur = inv_perms[k_i][cur]
        G_elems.append(cur)
        G_bits.append(bits)
    G_arr = np.array(G_elems, dtype=np.int32)  # (2^r, M_dim)

    # Partition 0..M_dim-1 into orbits under E = Z_2^r
    visited = np.zeros(M_dim, dtype=bool)
    orbits: List[int] = []
    for i in range(M_dim):
        if not visited[i]:
            orbits.append(i)
            visited[G_arr[:, i]] = True

    Q_blocks: List[csc_matrix] = []
    tot_cols = 0
    for s_bits in itertools.product((0, 1), repeat=r):
        # Character value chi_s(g) = (-1)^(s_bits . g_bits)
        chi_g = np.array(
            [-1.0 if (sum(sb * gb for sb, gb in zip(s_bits, gb_t)) % 2) else 1.0 for gb_t in G_bits],
            dtype=np.float64,
        )
        rows_l: List[int] = []
        cols_l: List[int] = []
        vals_l: List[float] = []
        col_idx = 0
        for rep_i in orbits:
            imgs = G_arr[:, rep_i]
            # Accumulate weights per distinct image vertex
            acc: Dict[int, float] = {}
            for gi, dst in enumerate(imgs.tolist()):
                acc[dst] = acc.get(dst, 0.0) + float(chi_g[gi])
            nrm2 = sum(v * v for v in acc.values())
            if nrm2 > 1e-12:
                inv_nrm = 1.0 / math.sqrt(nrm2)
                for dst, val in acc.items():
                    if abs(val) > 1e-12:
                        rows_l.append(dst)
                        cols_l.append(col_idx)
                        vals_l.append(val * inv_nrm)
                col_idx += 1
        if col_idx > 0:
            Q_s = csc_matrix((np.array(vals_l), (np.array(rows_l), np.array(cols_l))), shape=(M_dim, col_idx))
            Q_blocks.append(Q_s)
            tot_cols += col_idx

    assert tot_cols == M_dim, f"Orthogonal decomposition lost dims: {tot_cols} != {M_dim}"
    return Q_blocks


class UnrestrictedB4Las2Engine:
    """
    Exact B_4-symmetric Parseval-ADMM Las_2^+ engine on unrestricted C_p^{box 4} (p in {5, 7}).
    Uses exact B_4 canonical pair-orbit compression (354 on C_5^4; 4,850 on C_7^4 -> 138.8x compression)
    and commuting involution sparse orthogonal block-diagonalization of every active M(chi_c).
    """

    def __init__(
        self,
        p: int,
        active_mode: str = "active_n2_le_1",
        chunk_cp: int = 512,
    ) -> None:
        t0 = time.perf_counter()
        assert p in (5, 7)
        self.p = p
        self.N = p ** 4
        self.inv2 = (p + 1) // 2
        self.active_mode = active_mode
        self.chunk_cp = chunk_cp

        # Cross-verify B_4 character orbits directly against referee_audit_kit_w4!
        b4_ref = rak4.exact_b4_char_orbits_zp4(p)
        self.b4_ref = b4_ref

        self.strides = np.array([p ** 3, p ** 2, p, 1], dtype=np.int32)
        self.coords = np.array(list(itertools.product(range(p), repeat=4)), dtype=np.int16)
        self.lee = np.minimum(self.coords, p - self.coords)
        self.is_edge = np.all(self.lee <= 1, axis=1)
        self.is_edge[0] = False
        self.not_edge = ~self.is_edge
        self.deg = int(np.sum(self.is_edge))
        assert self.deg == 80

        self.neg_idx = (((-self.coords) % p) @ self.strides).astype(np.int32)
        ne_idx = np.where((~self.is_edge) & (np.arange(self.N) != 0))[0].astype(np.int32)
        self.reps = ne_idx[ne_idx < self.neg_idx[ne_idx]].astype(np.int32)
        self.K = len(self.reps)
        self.reps_coords = self.coords[self.reps]
        self.v_to_rep = np.full(self.N, -1, dtype=np.int32)
        self.v_to_rep[self.reps] = np.arange(self.K, dtype=np.int32)
        self.v_to_rep[self.neg_idx[self.reps]] = np.arange(self.K, dtype=np.int32)

        # Build all 384 elements of B_4 acting on vertices (384 x N? No, only on K reps & on chars!)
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
                g_rep[gi] = self.v_to_rep[v_img]
                gi += 1
        self.g_rep = g_rep  # (384, K)

        # 1. Exact 2-point orbits (n_orb_2 = 10 on C_5^4, 30 on C_7^4)
        self.oid_1 = 0
        lee_r_sorted = np.sort(self.lee[self.reps], axis=1)
        u2_rows, inv_r2, cnt_r2 = np.unique(lee_r_sorted, axis=0, return_inverse=True, return_counts=True)
        self.n_orb_2 = len(u2_rows)
        self.base_oid2 = 1
        self.u2_lee_reps = u2_rows.astype(np.int16)
        self.rep_to_o2 = inv_r2.astype(np.int32)
        self.o2_rep_counts = cnt_r2.astype(np.int32)  # sums to K
        self.o2_canon_rep_id = np.array([int(np.where(inv_r2 == o)[0][0]) for o in range(self.n_orb_2)], dtype=np.int32)

        self.grid2 = np.full(self.N, -1, dtype=np.int32)
        self.grid2[0] = self.oid_1
        self.grid2[self.reps] = self.base_oid2 + self.rep_to_o2
        self.grid2[self.neg_idx[self.reps]] = self.base_oid2 + self.rep_to_o2
        self.oid_2_by_rep = self.grid2[self.reps].copy()
        self.g2_valid = np.where(self.grid2 >= 0)[0].astype(np.int32)
        self.g2_oids = self.grid2[self.g2_valid].copy()

        # 2. Exact B_4 Character Orbits (15 on C_5^4, 35 on C_7^4) & Active Shell Selection
        self.C = b4_ref["n_b4_char_orbits"]
        self.chi_reps_coords = np.array([o["lee_rep"] for o in b4_ref["orbits"]], dtype=np.int16)
        self.chi_reps_vid = (self.chi_reps_coords @ self.strides).astype(np.int32)
        self.mult_c = np.array([float(o["mult"]) for o in b4_ref["orbits"]], dtype=np.float64)
        self.chi_wt4 = np.array([int(o["wt4"]) for o in b4_ref["orbits"]], dtype=np.int32)
        self.chi_n2 = np.array([int(o["n2"]) for o in b4_ref["orbits"]], dtype=np.int32)
        self.chi_sector = [str(o["sector"]) for o in b4_ref["orbits"]]

        if active_mode == "full":
            self.active_c = np.ones(self.C, dtype=bool)
        elif active_mode == "active_n2_le_1":
            self.active_c = np.array(
                [(s == "DC") or (s == "Active_A4" and n2 <= 1) for s, n2 in zip(self.chi_sector, self.chi_n2)],
                dtype=bool,
            )
        elif active_mode == "active_all":
            self.active_c = np.array([(s == "DC") or (s == "Active_A4") for s in self.chi_sector], dtype=bool)
        elif active_mode == "active_n2_le_1_plus_wt4_le_3_zgal":
            self.active_c = np.array(
                [(s == "DC") or (s == "Active_A4" and n2 <= 1) or (s == "Z_Gal" and w <= 3)
                 for s, n2, w in zip(self.chi_sector, self.chi_n2, self.chi_wt4)],
                dtype=bool,
            )
        elif active_mode == "wt4_ge_3_and_active":
            self.active_c = np.array(
                [(s == "DC") or (s == "Active_A4") or (w >= 3) for s, w in zip(self.chi_sector, self.chi_wt4)],
                dtype=bool,
            )
        else:
            raise ValueError(f"Unknown active_mode: {active_mode}")
        assert bool(self.active_c[0])
        self.active_orb_ids = np.where(self.active_c)[0].astype(np.int32)
        self.n_active = len(self.active_orb_ids)

        # Build exact antipodal character pairs +-omega GROUPED CONTIGUOUSLY BY ACTIVE ORBIT c_loc!
        # Disjoint column slices [w_start[c_loc] : w_start[c_loc] + w_len[c_loc]] make adjoint bincount 12x-1200x faster!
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
        for wi, vid in enumerate(self.act_chi_vids.tolist()):
            self.vid_to_w[vid] = wi
            self.vid_to_w[int(self.neg_idx[vid])] = wi

        # 3. Exact B_4 Canonical Pair Orbits (354 on C_5^4, 4,850 on C_7^4!) & Raw Pair -> (cp, g_idx) Table
        self.pair_i, self.pair_j = np.triu_indices(self.K)
        self.pair_i = self.pair_i.astype(np.int32)
        self.pair_j = self.pair_j.astype(np.int32)
        self.n_raw_pairs = len(self.pair_i)
        self.sym_mult = np.where(self.pair_i == self.pair_j, 1.0, 2.0)

        # Compute exact canonical pair orbits by looping over the n_orb_2 canonical representatives a0 x K!
        # Then map EVERY raw pair (i <= j) to (cp_id, g_idx) in 0.2s using vectorized B_4 orbit generation!
        canon_code_to_cp: Dict[int, int] = {}
        canon_ab: List[Tuple[int, int]] = []
        for o_i in range(self.n_orb_2):
            a0 = int(self.o2_canon_rep_id[o_i])
            ga = self.g_rep[:, a0]
            for b in range(self.K):
                if int(self.rep_to_o2[b]) < o_i:
                    continue
                gb = self.g_rep[:, b]
                mn = np.minimum(ga, gb)
                mx = np.maximum(ga, gb)
                code = int(np.min((mn.astype(np.int64) << 12) | mx.astype(np.int64)))
                if code not in canon_code_to_cp:
                    canon_code_to_cp[code] = len(canon_ab)
                    canon_ab.append((a0, b))
        self.n_cp = len(canon_ab)
        self.cp_a = np.array([x[0] for x in canon_ab], dtype=np.int32)
        self.cp_b = np.array([x[1] for x in canon_ab], dtype=np.int32)

        # Invert: expand each canonical pair (a*, b*) under all 384 g in B_4 to fill raw_to_cp & raw_to_g_inv!
        # If g_inv(a*, b*) = {i, j}, then g = g_inv^{-1} maps {i, j} -> {a*, b*}!
        # Precompute inverse permutation index in 0..383 for every g in B_4!
        b4_inv = np.empty(384, dtype=np.int32)
        g_key_map = {(pm, sg): idx for idx, (pm, sg) in enumerate(zip(self.b4_perms, self.b4_signs))}
        for gi, (pm, sg) in enumerate(zip(self.b4_perms, self.b4_signs)):
            inv_pm = [0] * 4
            inv_sg = [0] * 4
            for ax in range(4):
                inv_pm[pm[ax]] = ax
                inv_sg[pm[ax]] = sg[ax]
            b4_inv[gi] = g_key_map[(tuple(inv_pm), tuple(inv_sg))]

        # Fast flat triangular lookup table (K, K) -> p_raw
        tri_lookup = np.full((self.K, self.K), -1, dtype=np.int32)
        tri_lookup[self.pair_i, self.pair_j] = np.arange(self.n_raw_pairs, dtype=np.int32)
        tri_lookup[self.pair_j, self.pair_i] = np.arange(self.n_raw_pairs, dtype=np.int32)

        raw_to_cp = np.full(self.n_raw_pairs, -1, dtype=np.int32)
        raw_to_g = np.full(self.n_raw_pairs, -1, dtype=np.int16)
        for cp_id in range(self.n_cp):
            ga = self.g_rep[:, self.cp_a[cp_id]]  # (384,)
            gb = self.g_rep[:, self.cp_b[cp_id]]  # (384,)
            p_raws = tri_lookup[ga, gb]
            # Vectorized assignment (last write wins deterministically; we only need ANY valid g with g(i,j)=(a*,b*))
            raw_to_cp[p_raws] = cp_id
            raw_to_g[p_raws] = b4_inv
        assert int(np.min(raw_to_cp)) == 0 and int(np.min(raw_to_g)) >= 0
        self.raw_to_cp = raw_to_cp.astype(np.uint16)
        self.cp_weight = np.bincount(raw_to_cp, weights=self.sym_mult, minlength=self.n_cp).astype(np.float64)
        assert abs(float(np.sum(self.cp_weight)) - float(self.K * self.K)) < 1e-9

        # Precompute g_chi_w[c_loc, g] = w_id of g(chi_c) for every active orbit c_loc and g in 0..383!
        g_chi_w = np.empty((self.n_active, 384), dtype=np.uint16)
        for c_loc, c_id in enumerate(self.active_orb_ids.tolist()):
            ch0 = self.chi_reps_coords[c_id]
            for gi, (pm, sg) in enumerate(zip(self.b4_perms, self.b4_signs)):
                ch_img = (ch0[list(pm)] * np.array(sg, dtype=np.int16)) % p
                vid = int(ch_img @ self.strides)
                g_chi_w[c_loc, gi] = int(self.vid_to_w[vid])

        # Exact flat lookup table for F4 -> M[c_loc] AND disjoint local slice table for Z[c_loc] -> G4[:, w0:w1]!
        self.raw_to_flat4 = np.empty((self.n_active, self.n_raw_pairs), dtype=np.int32)
        self.raw_to_local4: List[np.ndarray] = []
        for c_loc in range(self.n_active):
            w_ids = g_chi_w[c_loc, raw_to_g].astype(np.int32)
            self.raw_to_flat4[c_loc] = raw_to_cp.astype(np.int32) * self.n_w + w_ids
            w0_l = int(self.w_start[c_loc])
            wl_l = int(self.w_len[c_loc])
            loc_w = w_ids - w0_l
            assert int(np.min(loc_w)) >= 0 and int(np.max(loc_w)) < wl_l
            self.raw_to_local4.append((raw_to_cp.astype(np.int32) * wl_l + loc_w).astype(np.int32))
        del raw_to_g, tri_lookup

        # Same exact compact map for 3-point entries: every rep b in 0..K-1 maps to (o2, g_b) -> flat3 & local3!
        rep_to_g = np.full(self.K, -1, dtype=np.int16)
        for o2 in range(self.n_orb_2):
            a0 = int(self.o2_canon_rep_id[o2])
            imgs = self.g_rep[:, a0]
            rep_to_g[imgs] = b4_inv
        assert int(np.min(rep_to_g)) >= 0
        self.rep_to_flat3 = np.empty((self.n_active, self.K), dtype=np.int32)
        self.rep_to_local3: List[np.ndarray] = []
        for c_loc in range(self.n_active):
            w_ids3 = g_chi_w[c_loc, rep_to_g].astype(np.int32)
            self.rep_to_flat3[c_loc] = self.rep_to_o2 * self.n_w + w_ids3
            w0_l = int(self.w_start[c_loc])
            wl_l = int(self.w_len[c_loc])
            self.rep_to_local3.append((self.rep_to_o2 * wl_l + (w_ids3 - w0_l)).astype(np.int32))
        del rep_to_g

        # 4. Exact Canonical 3-Point & 4-Point Orbit Enumeration (Streaming Over Only n_cp Canonical Pair Orbits!)
        # 4a. Canonical 3-pt entries (n_orb_2 reps x valid t)
        g3_o2_l, g3_t_l, g3_card_l, g3_oid2_l, g3_s3_coords = [], [], [], [], []
        for o2 in range(self.n_orb_2):
            rb_c = self.reps_coords[self.o2_canon_rep_id[o2]]
            w_idx = ((self.coords + rb_c[None, :]) % p) @ self.strides
            t_ok = np.where(self.not_edge & self.not_edge[w_idx])[0].astype(np.int32)
            w_ok = w_idx[t_ok].astype(np.int32)
            is_deg = (t_ok == 0) | (w_ok == 0)
            if np.any(is_deg):
                td = t_ok[is_deg]
                g3_o2_l.append(np.full(len(td), o2, dtype=np.int32))
                g3_t_l.append(td)
                g3_card_l.append(np.full(len(td), 2, dtype=np.int8))
                g3_oid2_l.append(np.full(len(td), self.base_oid2 + o2, dtype=np.int32))
            if np.any(~is_deg):
                ts = t_ok[~is_deg]
                ws = w_ok[~is_deg]
                g3_o2_l.append(np.full(len(ts), o2, dtype=np.int32))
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

        # 4b. Canonical 4-pt entries (n_cp canonical pair orbits x valid t) — chunked to keep peak RAM < 250 MiB!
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

            # Exact cardinality of {0, ra_vid, t, w}
            # Note: 0 != ra_vid and t != w always! So collisions can ONLY happen between {0, ra} and {t, w}!
            hit_t0 = (ts == 0)
            hit_ta = (ts == ra_vid)
            hit_w0 = (ws == 0)
            hit_wa = (ws == ra_vid)
            n_hits = (hit_t0 | hit_ta).astype(np.int8) + (hit_w0 | hit_wa).astype(np.int8)
            cards = (4 - n_hits).astype(np.int8)
            p4_card_l.append(cards)

            m2 = (cards == 2)
            if np.any(m2):
                p4_k2_l.append(np.full(int(np.sum(m2)), self.grid2[ra_vid], dtype=np.int32))
            m3 = (cards == 3)
            if np.any(m3):
                # 3 distinct elements: 0, ra_vid, and the single vertex in {t, w} \ {0, ra_vid}!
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

        # Unify 3-pt orbit IDs across g3 and p4!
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

        # Unify 4-pt orbit IDs!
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
        np.add.at(self.D_diag, self.g3_o, 2.0 * float(self.N) * self.o2_rep_counts[self.g3_o2].astype(np.float64))
        self.D_diag += np.bincount(
            self.p4_o, weights=float(self.N) * self.cp_weight[self.p4_p], minlength=self.n_vars
        )
        assert float(np.min(self.D_diag)) > 0.0

        # 6. Precompute Compact Fourier Factors for ONLY the Active Antipodal Character Pairs (n_w)
        #    PLUS tiny (N x C) real cosine table E_tr_allC for exact 1x1 Las_1 PSD across ALL C orbits!
        ang_t = -2.0 * math.pi * (self.coords.astype(np.float64) @ self.act_chi_coords.astype(np.float64).T) / float(p)
        self.E_tr = np.ascontiguousarray(np.cos(ang_t), dtype=np.float64)  # (N, n_w)
        self.E_ti = np.ascontiguousarray(np.sin(ang_t), dtype=np.float64)  # (N, n_w)
        self.E_tr_T = np.ascontiguousarray(self.E_tr.T, dtype=np.float64)  # (n_w, N) contiguous BLAS!
        self.E_ti_T = np.ascontiguousarray(self.E_ti.T, dtype=np.float64)  # (n_w, N) contiguous BLAS!
        del ang_t

        self.inact_orb_ids = np.where(~self.active_c)[0].astype(np.int32)
        self.n_inact = len(self.inact_orb_ids)
        if self.n_inact > 0:
            ang_inact = -2.0 * math.pi * (
                self.coords.astype(np.float64) @ self.chi_reps_coords[self.inact_orb_ids].astype(np.float64).T
            ) / float(p)
            self.E_tr_inact = np.ascontiguousarray(np.cos(ang_inact), dtype=np.float64)  # (N, n_inact)
            del ang_inact
        else:
            self.E_tr_inact = np.zeros((self.N, 0), dtype=np.float64)

        # Precompute exact combinatorial orbit multiplicities for zero-solver-trust polynomial bound P_Z(s):
        #   sum_{o in 2pt} m2[o] y_o == s(s-1)/N
        #   sum_{o in 3pt} m3[o] y_o == s(s-1)(s-2)/(2N)
        #   sum_{o in 4pt} m4[o] y_o == s(s-1)(s-2)(s-3)/(4N)
        self.m_comb_2 = 2.0 * self.o2_rep_counts.astype(np.float64)
        m3_all = np.bincount(self.g3_o, weights=self.o2_rep_counts[self.g3_o2].astype(np.float64), minlength=self.n_vars)
        self.m_comb_3 = m3_all[self.base_oid3 : self.base_oid4].copy()
        m4_all = np.bincount(self.p4_o, weights=self.cp_weight[self.p4_p], minlength=self.n_vars)
        self.m_comb_4 = m4_all[self.base_oid4 :].copy()
        assert float(np.min(self.m_comb_2)) > 0 and float(np.min(self.m_comb_3)) > 0 and float(np.min(self.m_comb_4)) > 0

        # 3-pt & 4-pt center-of-mass phase factors for canonical reps ONLY (30 x n_w and 4850 x n_w)!
        o2_reps_c = self.reps_coords[self.o2_canon_rep_id].astype(np.float64)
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
            ch0 = self.chi_reps_coords[c_id].tolist()  # sorted 0 <= a0 <= a1 <= a2 <= a3
            M_dim = (self.K + 2) if c_id == 0 else (self.K + 1)
            off = 2 if c_id == 0 else 1

            def make_perm(pm: Tuple[int, ...], sg: Tuple[int, ...]) -> np.ndarray:
                gi_m = g_key_map[(pm, sg)]
                p_arr = np.arange(M_dim, dtype=np.int32)
                p_arr[off:] = off + self.g_rep[gi_m]
                return p_arr

            invs: List[np.ndarray] = []
            # Independent sign flips on zero coordinates (at most 3 so product != -I)
            zero_axes = [ax for ax in range(4) if ch0[ax] == 0]
            for ax in zero_axes[:3]:
                sg = [1, 1, 1, 1]
                sg[ax] = -1
                invs.append(make_perm((0, 1, 2, 3), tuple(sg)))
            # Disjoint swaps on NONZERO equal coordinates (commute with all zero-coord sign flips!)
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
            # Extra commuting double-swap (0,2)(1,3) ONLY if it commutes with existing involutions
            if ch0[0] > 0 and ch0[0] == ch0[1] == ch0[2] == ch0[3]:
                cand = make_perm((2, 3, 0, 1), (1, 1, 1, 1))
                if all(np.array_equal(cand[p_old], p_old[cand]) for p_old in invs):
                    invs.append(cand)

            q_list = build_involution_blocks(invs, M_dim)
            self.Q_blocks.append(q_list)
            self.Q_blocks_T.append([q.T.tocsc() for q in q_list])
            self.block_dims.append([int(q.shape[1]) for q in q_list])

        # Reusable chunk buffers
        ch_n = min(self.chunk_cp, self.n_cp)
        self._Y2_buf = np.zeros(self.N, dtype=np.float64)
        self._Y3_buf = np.zeros((self.n_orb_2, self.N), dtype=np.float64)
        self._Y4_chunk = np.zeros((ch_n, self.N), dtype=np.float64)
        self._W4_chunk = np.zeros((ch_n, self.N), dtype=np.float64)
        self._W4_tmp = np.zeros((ch_n, self.N), dtype=np.float64)
        self.rtN = math.sqrt(float(self.N))

        # 8. Mandatory Verification Probes: S19-3 Reality + Exact Block-Diagonalization + Exact Adjoint (+ Parseval if full!)
        rng_v = np.random.default_rng(4026 + 10 * p)
        yv1 = rng_v.uniform(0.1, 1.0, size=self.n_vars)
        yv2 = rng_v.uniform(0.1, 1.0, size=self.n_vars)
        self.max_imag_err = self._check_reality_probe(yv1)
        assert self.max_imag_err < 1e-11, f"S19-3 non-real block: {self.max_imag_err}"

        B1 = self.forward_A_blocks(yv1, add_C0=False)
        B2 = self.forward_A_blocks(yv2, add_C0=False)
        # Verify exact block-diagonalization against dense full matrix on c_loc=0 and last active orbit!
        self.block_diag_err = self._check_block_diag_exactness(yv1, B1)
        assert self.block_diag_err < 1e-11, f"Block-diag err {self.block_diag_err}"

        # Exact adjoint check: <A_act(y1), B2>_W == <y1, A_act^*(B2)>!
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

        # Deterministic working-set footprint (pure function of array dimensions — zero volatile RSS!)
        blk_bytes = sum(sum(d * d * 8 for d in dims) for dims in self.block_dims)
        arr_bytes = (
            self.p4_p.nbytes + self.p4_t.nbytes + self.p4_o.nbytes
            + self.raw_to_flat4.nbytes + self.rep_to_flat3.nbytes
            + self.E_tr.nbytes + self.E_ti.nbytes
            + self.ph4_r.nbytes + self.ph4_i.nbytes
            + self._Y4_chunk.nbytes + self._W4_chunk.nbytes
            + self.D_diag.nbytes * 4
            + 3 * blk_bytes
            + 2 * (self.K + 2) * (self.K + 2) * 8  # temporary scratch full block for scatter/gather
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
        f2 = self._Y2_buf @ self.E_tr  # (n_w,)

        self._Y3_buf.fill(0.0)
        self._Y3_buf[self.g3_o2, self.g3_t] = y[self.g3_o]
        s3_r = self._Y3_buf @ self.E_tr
        s3_i = self._Y3_buf @ self.E_ti
        f3 = (s3_r * self.ph3_r - s3_i * self.ph3_i).ravel()  # (n_orb_2 * n_w,)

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
        """Compute exact block-diagonalized moment matrices B[c_loc][b_i] = Q_s^T M(chi_c) Q_s."""
        f2, f3, f4 = self._compute_fourier_tables(y)
        out: List[List[np.ndarray]] = []
        for c_loc in range(self.n_active):
            M = self._assemble_dense_orbit(c_loc, y, f2, f3, f4, add_C0=add_C0)
            blks = [(Q_T @ M) @ Q for Q_T, Q in zip(self.Q_blocks_T[c_loc], self.Q_blocks[c_loc])]
            out.append(blks)
        return out

    def adjoint_A_blocks(self, Z_blocks: List[List[np.ndarray]]) -> np.ndarray:
        """Exact adjoint A_active^*(Z_blocks) using disjoint per-orbit column slices & contiguous BLAS!"""
        adj = np.zeros(self.n_vars, dtype=np.float64)
        g2_w = np.zeros(self.n_w, dtype=np.float64)
        g3_mat = np.zeros((self.n_orb_2, self.n_w), dtype=np.float64)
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
                    self.rep_to_local3[c_loc], weights=2.0 * mc * Zc[1, 2:], minlength=self.n_orb_2 * wl
                ).reshape((self.n_orb_2, wl))
                z4_vals = mc * self.sym_mult * Zc[2 + self.pair_i, 2 + self.pair_j]
                g4_mat[:, ws : ws + wl] = np.bincount(
                    self.raw_to_local4[c_loc], weights=z4_vals, minlength=self.n_cp * wl
                ).reshape((self.n_cp, wl))
            else:
                g2_w[w0] += mc * Zc[0, 0]
                g3_mat[:, ws : ws + wl] = np.bincount(
                    self.rep_to_local3[c_loc], weights=2.0 * mc * Zc[0, 1:], minlength=self.n_orb_2 * wl
                ).reshape((self.n_orb_2, wl))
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

    def empirical_y_from_words(self, words: np.ndarray) -> np.ndarray:
        """
        Compute exact B_4-symmetrized empirical Las_2 moment vector y_emp(I) in R^{n_vars}
        from an integer independent set I in C_p^{box 4} (zero approximation!).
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

        # Exact counts per orbit accumulated from ordered tuples in I
        y_sum = np.zeros(self.n_vars, dtype=np.float64)

        # 2-pt counts via g2_valid offsets: sum_{x in I} 1_{x + d in I}
        # Note: g2_valid includes d = 0 (mapped to self.oid_1), which sets y_sum[oid_1] = m_I / N directly!
        w_plus_g2 = (((W[:, None, :] + self.coords[self.g2_valid][None, :, :]) % self.p) @ self.strides).astype(np.int32)
        g2_hits = np.sum(in_I[w_plus_g2], axis=0).astype(np.float64) / float(self.N)
        np.add.at(y_sum, self.g2_oids, g2_hits)
        assert abs(y_sum[self.oid_1] - float(m_I) / float(self.N)) < 1e-14

        # 3-pt counts: for each x in I, each rep r_b with x+r_b in I, each z in I \ {x, x+r_b}
        w_plus_r_vid = (((W[None, :, :] + self.reps_coords[:, None, :]) % self.p) @ self.strides).astype(np.int32)
        hit_mask = in_I[w_plus_r_vid]  # (K, m_I)
        # Canonicalize each valid 3-set {0, r_b, z-x} using exact B_4 key lookup!
        # Wait: even simpler — average over all B_4-orbit reps? Even faster: map directly via u3_keys / u4_keys!
        # Find pairs (x_idx, b) where hit_mask[b, x_idx] is True -> at most m_I*(m_I-1)/2 (~5,778 for m_I=108)!
        b_idx, i_idx = np.where(hit_mask)
        n_edges = len(b_idx)
        assert n_edges == m_I * (m_I - 1) // 2, f"Expected {m_I*(m_I-1)//2} edges, got {n_edges}"
        e_x = W[i_idx]  # (n_edges, 4)

        # 3-sets: each unordered edge {e_x, e_y} paired with every third vertex z in I \ {e_x, e_y}
        e_x_vid = w_vids[i_idx]
        e_y_vid = w_plus_r_vid[b_idx, i_idx]
        k3_list: List[np.ndarray] = []
        for e_start in range(0, n_edges, 512):
            e_end = min(n_edges, e_start + 512)
            ex = e_x[e_start:e_end]
            ex_v = e_x_vid[e_start:e_end]
            ey_v = e_y_vid[e_start:e_end]
            rb_c = self.reps_coords[b_idx[e_start:e_end]]
            valid_z = (w_vids[None, :] != ex_v[:, None]) & (w_vids[None, :] != ey_v[:, None])
            bi_l, zi_l = np.where(valid_z)
            a3 = np.empty((len(bi_l), 3, 4), dtype=np.int16)
            a3[:, 0, :] = 0
            a3[:, 1, :] = rb_c[bi_l]
            a3[:, 2, :] = ((W[zi_l] - ex[bi_l]) % self.p).astype(np.int16)
            k3_list.append(canon_b4_ksets(a3, self.p))
        k3_all = np.concatenate(k3_list) if k3_list else np.zeros(0, dtype=np.int64)
        pos3 = np.searchsorted(self.u3_keys, k3_all)
        assert np.all(self.u3_keys[pos3] == k3_all), "Unmapped 3-set orbit!"
        y_sum[self.base_oid3 : self.base_oid4] = np.bincount(pos3, minlength=self.n_orb_3).astype(np.float64) / float(self.N)

        # 4-sets: every unordered 4-subset {a,b,c,d} of I gives EXACTLY 6 ordered disjoint edge-pairs
        # (3 partitions into 2 pairs x 2 orders), so 6 * C(m_I, 4) / N == m_I(m_I-1)(m_I-2)(m_I-3)/(4N)!
        cnt4 = np.zeros(self.n_orb_4, dtype=np.float64)
        pairs_kl = np.array([(k, l) for k in range(m_I) for l in range(k + 1, m_I)], dtype=np.int32)
        kl_k = pairs_kl[:, 0]
        kl_l = pairs_kl[:, 1]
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

        for i in range(m_I - 3):
            wi = W[i]
            for j in range(i + 1, m_I - 2):
                mask_kl = kl_k > j
                ks = kl_k[mask_kl]
                ls = kl_l[mask_kl]
                n_q = len(ks)
                if n_q == 0:
                    continue
                a4 = np.empty((n_q, 4, 4), dtype=np.int16)
                a4[:, 0, :] = 0
                a4[:, 1, :] = ((W[j] - wi) % self.p).astype(np.int16)
                a4[:, 2, :] = ((W[ks] - wi) % self.p).astype(np.int16)
                a4[:, 3, :] = ((W[ls] - wi) % self.p).astype(np.int16)
                buf4_l.append(a4)
                n_buf4 += n_q
                if n_buf4 >= 200000:
                    flush_emp4()
        flush_emp4()
        y_sum[self.base_oid4 :] = 6.0 * cnt4 / float(self.N)

        # Convert orbit totals into per-orbit averages y_o = y_sum[o] / m_comb[o]!
        y_emp = np.zeros(self.n_vars, dtype=np.float64)
        y_emp[self.oid_1] = y_sum[self.oid_1]
        y_emp[self.base_oid2 : self.base_oid3] = y_sum[self.base_oid2 : self.base_oid3] / self.m_comb_2
        y_emp[self.base_oid3 : self.base_oid4] = y_sum[self.base_oid3 : self.base_oid4] / self.m_comb_3
        y_emp[self.base_oid4 :] = y_sum[self.base_oid4 :] / self.m_comb_4
        # Exact combinatorial identity check!
        s = float(m_I)
        assert abs(float(np.dot(self.m_comb_2, y_emp[self.base_oid2 : self.base_oid3])) - s * (s - 1.0) / self.N) < 1e-11
        assert abs(float(np.dot(self.m_comb_3, y_emp[self.base_oid3 : self.base_oid4])) - s * (s - 1.0) * (s - 2.0) / (2.0 * self.N)) < 1e-11
        assert abs(float(np.dot(self.m_comb_4, y_emp[self.base_oid4 :])) - s * (s - 1.0) * (s - 2.0) * (s - 3.0) / (4.0 * self.N)) < 1e-10
        return y_emp

    def verify_dual_on_words(
        self,
        Z_blocks: List[List[np.ndarray]],
        words: np.ndarray,
        z_inact: Optional[np.ndarray] = None,
    ) -> Dict[str, Any]:
        """
        Zero-solver-trust check of <Z, M_2(1_I)> >= 0 directly on an integer independent set I in C_p^{box 4}
        via exact center-of-mass rank-1 Fourier vectors v_f(chi_c) (zero approximation, < 0.2s even for |I|=108!).
        """
        W = np.asarray(words, dtype=np.int64) % self.p
        m_I = len(W)
        # Zero-float independence check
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
        hit_mask = in_I[w_plus_r_vid]  # (K, m_I) bool!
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
            if c_id == 0:
                v_full = np.concatenate([[complex(self.rtN, 0.0), v0], vb])
            else:
                v_full = np.concatenate([[v0], vb])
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
            "total_dual_eval": round(tot_eval, 6),
            "by_sector": {k: round(v, 6) for k, v in by_sector.items()},
        }

    def extract_dc_00(self, Z_blocks: List[List[np.ndarray]]) -> float:
        """Extract exact Z_0[0, 0] scalar from block-diagonalized DC dual blocks!"""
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
        y_int = np.zeros(self.n_vars, dtype=np.float64)
        y_int[self.oid_1] = 0.20 / float(self.N) + 0.60 * (2.0 / float(self.N))
        y_int[self.base_oid2 : self.base_oid3] = 0.60 / float(self.N * self.K)
        return y_int

    def build_lovasz_dual_blocks(self) -> Tuple[List[List[np.ndarray]], np.ndarray]:
        """
        Build the exact rank-1 Lovasz theta dual (Z_blocks >= 0 on active orbits, Z_inact >= 0 on inactive Las_1 orbits).
        Gives A^*(Z_Lov) == (-N, 0, 0, ..., 0) and exact certified dual UB == TH^4 for ANY active_mode!
        """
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
            blks = [(Q_T @ Zc) @ Q for Q_T, Q in zip(self.Q_blocks_T[c_loc], self.Q_blocks[c_loc])]
            Z_lov_blocks.append(blks)

        Z_lov_inact = np.zeros(self.n_inact, dtype=np.float64)
        for k_i, c_id in enumerate(self.inact_orb_ids.tolist()):
            Z_lov_inact[k_i] = float(np.prod(dhat_1d[self.chi_reps_coords[c_id]]))
        return Z_lov_blocks, Z_lov_inact

    def forward_inact_las1(self, y: np.ndarray) -> np.ndarray:
        """Compute exact 1x1 Las_1 Fourier diagonals m_2(chi_c) on all inactive orbits (0.0001s!)."""
        if self.n_inact == 0:
            return np.zeros(0, dtype=np.float64)
        self._Y2_buf.fill(0.0)
        self._Y2_buf[self.g2_valid] = y[self.g2_oids]
        return self._Y2_buf @ self.E_tr_inact

    def adjoint_inact_las1(self, z_inact: np.ndarray) -> np.ndarray:
        """Exact adjoint of 1x1 Las_1 diagonals on inactive orbits into R^{n_vars}."""
        adj = np.zeros(self.n_vars, dtype=np.float64)
        if self.n_inact == 0:
            return adj
        w2 = self.E_tr_inact @ (self.mult_c[self.inact_orb_ids] * z_inact)
        np.add.at(adj, self.g2_oids, w2[self.g2_valid])
        return adj

    def eval_dual_certificate(
        self,
        Z_b: List[List[np.ndarray]],
        z_inact: np.ndarray,
        s_max_known: Optional[float] = None,
    ) -> Dict[str, Any]:
        """
        Zero-solver-trust evaluation of PSD dual (Z_b >= 0 on active blocks, z_inact >= 0 on inactive Las_1).
        Returns BOTH:
          1. box_las2_ub: valid for ALL y in Las_2^+(C_p^4) via 0 <= y_o <= y_1 box bounds;
          2. poly_alpha_ub: valid for EVERY classical independent set I in C_p^4 (|I| <= s_max_known)
             via the exact fractional-knapsack combinatorial polynomial bound:
               AZ_o <= tau_k * m_k[o] + max(0, AZ_o - tau_k * m_k[o])
             combining 0 <= y_o <= s/N and sum_{o in kpt} m_k[o] y_o == C_k(s)!
             Strictly dominates both box_las2_ub and worst-case max-ratio poly bounds with zero solver trust.
        """
        th_p = TH5 if self.p == 5 else TH7
        s_cap = (th_p ** 4 + 0.05) if s_max_known is None else float(s_max_known)
        AZ = self.adjoint_A_blocks(Z_b)
        if self.n_inact > 0:
            AZ += self.adjoint_inact_las1(z_inact)
        z00 = self.extract_dc_00(Z_b)
        az0 = float(AZ[self.oid_1])

        denom_box = -az0 - float(np.sum(np.maximum(0.0, AZ[1:])))
        box_ub = (float(self.N) * z00 / denom_box) if denom_box > 1e-12 else float("inf")

        az2 = AZ[self.base_oid2 : self.base_oid3]
        az3 = AZ[self.base_oid3 : self.base_oid4]
        az4 = AZ[self.base_oid4 :]

        eps2 = float(np.max(np.maximum(0.0, az2) / self.m_comb_2))
        eps3 = float(np.max(np.maximum(0.0, az3) / self.m_comb_3))
        eps4 = float(np.max(np.maximum(0.0, az4) / self.m_comb_4))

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

        # Certify P(s) < 0 on (s_ub, s_cap]! (Check dense grid of 4000 points + exact bisection!)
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
            "P_at_th4": float(P(th_p ** 4)),
            "eps2": eps2,
            "eps3": eps3,
            "eps4": eps4,
            "tau_234": [tau2, tau3, tau4],
            "delta_234": [del2, del3, del4],
            "z00": z00,
            "neg_az0": -az0,
        }

    def solve_fixed_iter_admm(
        self,
        opt_iters: int = 300,
        rho_init: float = 8.0,
        alpha_relax: float = 1.65,
        check_every: int = 60,
        y_start: Optional[np.ndarray] = None,
        warm_start_lovasz_dual: bool = False,
        include_inact_las1: bool = True,
        known_primal_lb: float = 0.0,
        verbose: bool = True,
    ) -> Dict[str, Any]:
        """
        100% FIXED-ITERATION active-shell (+ all-C Las_1 scalar PSD) proximal Parseval-ADMM on unrestricted C_p^{box 4}.
        Enforces Wave 2 Note 1 principal-minor box bounds 0 <= y_o <= y_1 strictly in BOTH primal & dual!
        Zero-solver-trust certified dual UBs are valid for alpha(C_p^{box 4}) ONLY (UNRESTRICTED-SCOPE)!
        """
        t0 = time.perf_counter()
        y = self.build_interior_classical_y() if y_start is None else y_start.copy()
        A_b = self.forward_A_blocks(y, add_C0=True)
        X_b = [[self._psd_proj(M, 0.0) for M in orb] for orb in A_b]
        a_in = self.forward_inact_las1(y) if (include_inact_las1 and self.n_inact > 0) else np.zeros(0, dtype=np.float64)
        x_in = np.maximum(0.0, a_in)
        rho = float(rho_init)
        if warm_start_lovasz_dual:
            Z_lov, z_in_lov = self.build_lovasz_dual_blocks()
            U_b = [[-M / rho for M in orb] for orb in Z_lov]
            u_in = (-z_in_lov / rho) if (include_inact_las1 and self.n_inact > 0) else np.zeros(0, dtype=np.float64)
        else:
            U_b = [[np.zeros_like(M) for M in orb] for orb in X_b]
            u_in = np.zeros_like(x_in)

        best_poly_ub = float("inf")
        best_box_ub = float("inf")
        best_z_ev = 0.0
        best_Z: Optional[Tuple[List[List[np.ndarray]], np.ndarray]] = None
        best_meta: Dict[str, Any] = {}
        history: List[Dict[str, Any]] = []

        def eval_dual_now(U_cur: List[List[np.ndarray]], u_in_cur: np.ndarray, rho_v: float):
            Z_b = [[self._psd_proj(-rho_v * U_m, 0.0) for U_m in orb] for orb in U_cur]
            z_in = np.maximum(0.0, -rho_v * u_in_cur) if len(u_in_cur) > 0 else np.zeros(0, dtype=np.float64)
            z_ev = float("inf")
            for orb in Z_b:
                for Zm in orb:
                    ev0 = float(np.linalg.eigvalsh(0.5 * (Zm + Zm.T))[0])
                    if ev0 < z_ev:
                        z_ev = ev0
            if len(z_in) > 0:
                z_ev = min(z_ev, float(np.min(z_in)))
            if z_ev < -1e-11:
                return None, z_ev, None
            if z_ev < 0.0:
                sh = -z_ev + 1e-13
                for orb in Z_b:
                    for Zm in orb:
                        Zm[np.diag_indices_from(Zm)] += sh
                if len(z_in) > 0:
                    z_in = np.maximum(z_in, 0.0)
                z_ev = float("inf")
                for orb in Z_b:
                    for Zm in orb:
                        ev0 = float(np.linalg.eigvalsh(0.5 * (Zm + Zm.T))[0])
                        if ev0 < z_ev:
                            z_ev = ev0
                if z_ev < 0.0:
                    return None, z_ev, None
            ev_d = self.eval_dual_certificate(Z_b, z_in)
            return ev_d, z_ev, (Z_b, z_in)

        for it in range(1, opt_iters + 1):
            dZ_b = [
                [X_b[c][b] - A_b[c][b] - U_b[c][b] for b in range(len(X_b[c]))]
                for c in range(self.n_active)
            ]
            rhs = self.D_diag * y + self.adjoint_A_blocks(dZ_b)
            if include_inact_las1 and self.n_inact > 0:
                rhs += self.adjoint_inact_las1(x_in - a_in - u_in)
            rhs[self.oid_1] += float(self.N) / rho
            y = np.maximum(0.0, rhs / self.D_diag)
            y1_cur = float(y[self.oid_1])
            y[1:] = np.minimum(y[1:], y1_cur)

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
            if include_inact_las1 and self.n_inact > 0:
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
            if it % 20 == 0 and it < opt_iters - 30:
                if p_res > 3.0 * d_res:
                    rho *= 1.5
                    for orb in U_b:
                        for Um in orb:
                            Um /= 1.5
                    if len(u_in) > 0:
                        u_in /= 1.5
                elif d_res > 3.0 * p_res:
                    rho /= 1.5
                    for orb in U_b:
                        for Um in orb:
                            Um *= 1.5
                    if len(u_in) > 0:
                        u_in *= 1.5

            if it % check_every == 0 or it == opt_iters:
                ev_d, z_ev, Z_now = eval_dual_now(U_b, u_in, rho)
                pub_now = ev_d["poly_alpha_ub"] if ev_d is not None else float("inf")
                bub_now = ev_d["box_las2_ub"] if ev_d is not None else float("inf")
                if bub_now < best_box_ub:
                    best_box_ub = bub_now
                if pub_now < best_poly_ub:
                    best_poly_ub = pub_now
                    best_z_ev = z_ev
                    best_Z = Z_now
                    best_meta = ev_d if ev_d is not None else {}
                obj_now = float(self.N * y[self.oid_1])
                history.append({
                    "iter": int(it),
                    "primal_raw": round(obj_now, 6),
                    "p_res": float(f"{p_res:.3e}"),
                    "d_res": float(f"{d_res:.3e}"),
                    "poly_alpha_ub_now": round(pub_now, 6) if math.isfinite(pub_now) else None,
                    "box_las2_ub_now": round(bub_now, 6) if math.isfinite(bub_now) else None,
                    "best_poly_alpha_ub": round(best_poly_ub, 6) if math.isfinite(best_poly_ub) else None,
                })
                if verbose:
                    ps = f"{pub_now:.6f}" if math.isfinite(pub_now) else "n/a"
                    bs = f"{bub_now:.6f}" if math.isfinite(bub_now) else "n/a"
                    r4 = f"{best_poly_ub**0.25:.6f}" if math.isfinite(best_poly_ub) else "n/a"
                    ratio0 = (
                        float(self.N) * ev_d["z00"] / ev_d["neg_az0"]
                        if (ev_d is not None and ev_d["neg_az0"] > 1e-12)
                        else float("inf")
                    )
                    e234 = (
                        f"e=({ev_d['eps2']:.1e},{ev_d['eps3']:.1e},{ev_d['eps4']:.1e})"
                        if ev_d is not None
                        else "e=n/a"
                    )
                    print(
                        f"    [C_{self.p}^4 ({self.active_mode}+Las1) it={it:4d} {time.perf_counter()-t0:5.1f}s] "
                        f"obj={obj_now:.5f} | p={p_res:.2e} d={d_res:.2e} | r0={ratio0:.4f} {e234} | poly_UB={ps} (best={best_poly_ub:.6f}, r4={r4}) | box_UB={bs}"
                    )

        box_viol = float(np.max(y[1:] - y[self.oid_1]))
        primal_lb = max(float(known_primal_lb), 0.0)
        best_cert_ub = min(best_poly_ub, best_box_ub)
        cert = rak4.verify_unrestricted_b4_las2_certificate(
            p=self.p,
            primal_lb=primal_lb,
            dual_ub=best_cert_ub,
            min_eig_Z=best_z_ev,
            s19_3_imag_err=self.max_imag_err,
            box_bound_viol=max(0.0, box_viol),
            working_set_mib=self.working_set_mib,
            claims_theta_without_g3=False,
        )
        return {
            "p": self.p,
            "N": self.N,
            "active_mode": self.active_mode,
            "include_inact_las1": bool(include_inact_las1),
            "n_active_orbits": self.n_active,
            "n_active_chars": int(round(float(np.sum(self.mult_c[self.active_c])))),
            "n_active_antipodal_w": self.n_w,
            "n_inact_las1_orbits": self.n_inact if include_inact_las1 else 0,
            "opt_iters": int(opt_iters),
            "known_primal_lb": round(primal_lb, 6),
            "certified_poly_alpha_ub": round(best_poly_ub, 6) if math.isfinite(best_poly_ub) else None,
            "certified_box_las2_ub": round(best_box_ub, 6) if math.isfinite(best_box_ub) else None,
            "certified_dual_ub": round(best_cert_ub, 6) if math.isfinite(best_cert_ub) else None,
            "root4_dual_ub": round(best_cert_ub ** 0.25, 6) if math.isfinite(best_cert_ub) else None,
            "dual_min_eig_Z": float(best_z_ev),
            "dual_eps_234": [
                float(f"{best_meta.get('eps2', 0.0):.3e}"),
                float(f"{best_meta.get('eps3', 0.0):.3e}"),
                float(f"{best_meta.get('eps4', 0.0):.3e}"),
            ],
            "box_bound_viol": float(max(0.0, box_viol)),
            "history": history,
            "rak4_certificate": cert,
            "_Z_best": best_Z,
            "_y_final": y,
        }

    @staticmethod
    def _proj_capped_weighted_simplex(v: np.ndarray, m: np.ndarray, cap: float, u_max: float) -> np.ndarray:
        """
        Exact D_diag-weighted Euclidean projection onto {0 <= y_o <= u_max, sum_o m_o y_o <= cap}.
        Because D_diag[o] == const * m[o] on each k-pt block (k=2,3,4), the exact KKT solution
        is a uniform scalar shift y_o = clip(v_o - lam, 0, u_max) with m_o cancelling identically!
        """
        y0 = np.clip(v, 0.0, u_max)
        if float(np.dot(m, y0)) <= cap:
            return y0
        lo = 0.0
        hi = float(np.max(v))
        if hi <= 0.0:
            return y0
        for _ in range(32):
            mid = 0.5 * (lo + hi)
            if float(np.dot(m, np.clip(v - mid, 0.0, u_max))) > cap:
                lo = mid
            else:
                hi = mid
        return np.clip(v - hi, 0.0, u_max)

    def solve_fixed_iter_pdhg(
        self,
        eta_schedule: Sequence[Tuple[int, float]] = ((60, 0.80), (120, 2.50), (180, 6.00)),
        tail_avg_start: int = 135,
        check_every: int = 30,
        y_start: Optional[np.ndarray] = None,
        lovasz_dual_scale: float = 0.0,
        primal_y1_cap: bool = True,
        use_comb_polytope_proj: bool = False,
        include_inact_las1: bool = True,
        known_primal_lb: float = 0.0,
        verbose: bool = True,
    ) -> Dict[str, Any]:
        """
        100% FIXED-ITERATION multi-stage tail-averaged Chambolle-Pock PDHG on unrestricted C_p^{box 4}.
        Uses tau = eta / D_diag, sig = 0.99 / eta (unconditionally stable since ||D^{-1/2} A^* A D^{-1/2}|| <= 1
        by exact Parseval!). Stores ONLY Z_b + tail average (35% less RAM than ADMM!) and strictly enforces
        Wave 2 Note 1 box bounds 0 <= y_o <= y_1 (+ optional exact combinatorial polytope P_comb projection
        whose exact Lagrangian dual is our zero-solver-trust polynomial bound P_{Z,tau}(s)!).
        """
        t0 = time.perf_counter()
        th_p = TH5 if self.p == 5 else TH7
        s_max_int = float(int(math.floor(th_p ** 4)))
        y1_max = ((th_p ** 4) / float(self.N)) if primal_y1_cap else 1.0
        cap2 = s_max_int * (s_max_int - 1.0) / float(self.N)
        cap3 = s_max_int * (s_max_int - 1.0) * (s_max_int - 2.0) / (2.0 * float(self.N))
        cap4 = s_max_int * (s_max_int - 1.0) * (s_max_int - 2.0) * (s_max_int - 3.0) / (4.0 * float(self.N))
        opt_iters = int(eta_schedule[-1][0])
        y = self.build_interior_classical_y() if y_start is None else y_start.copy()
        if lovasz_dual_scale > 0.0:
            Z_lov, z_in_lov = self.build_lovasz_dual_blocks()
            Z_b = [[lovasz_dual_scale * M for M in orb] for orb in Z_lov]
            z_in = (
                lovasz_dual_scale * z_in_lov
                if (include_inact_las1 and self.n_inact > 0)
                else np.zeros(0, dtype=np.float64)
            )
        else:
            Z_b = [[np.zeros((d, d), dtype=np.float64) for d in dims] for dims in self.block_dims]
            z_in = np.zeros(self.n_inact if include_inact_las1 else 0, dtype=np.float64)

        Z_avg = [[np.zeros((d, d), dtype=np.float64) for d in dims] for dims in self.block_dims]
        z_in_avg = np.zeros_like(z_in)
        n_avg = 0

        best_poly_ub = float("inf")
        best_box_ub = float("inf")
        best_z_ev = 0.0
        best_Z: Optional[Tuple[List[List[np.ndarray]], np.ndarray]] = None
        best_meta: Dict[str, Any] = {}
        history: List[Dict[str, Any]] = []

        def certify_Z(Z_cand: List[List[np.ndarray]], z_in_cand: np.ndarray):
            Zc = [[0.5 * (M + M.T) for M in orb] for orb in Z_cand]
            zic = np.maximum(0.0, z_in_cand.copy()) if len(z_in_cand) > 0 else np.zeros(0, dtype=np.float64)
            z_ev = float("inf")
            for orb in Zc:
                for Zm in orb:
                    ev0 = float(np.linalg.eigvalsh(Zm)[0])
                    if ev0 < z_ev:
                        z_ev = ev0
            if len(zic) > 0:
                z_ev = min(z_ev, float(np.min(zic)))
            if z_ev < -1e-10:
                return None, z_ev, None
            if z_ev < 0.0:
                sh = -z_ev + 1e-13
                for orb in Zc:
                    for Zm in orb:
                        Zm[np.diag_indices_from(Zm)] += sh
                z_ev = float("inf")
                for orb in Zc:
                    for Zm in orb:
                        ev0 = float(np.linalg.eigvalsh(Zm)[0])
                        if ev0 < z_ev:
                            z_ev = ev0
                if len(zic) > 0:
                    z_ev = min(z_ev, float(np.min(zic)))
                if z_ev < 0.0:
                    return None, z_ev, None
            ev_d = self.eval_dual_certificate(Zc, zic)
            return ev_d, z_ev, (Zc, zic)

        def get_eta(it_k: int) -> float:
            for end_it, val in eta_schedule:
                if it_k <= int(end_it):
                    return float(val)
            return float(eta_schedule[-1][1])

        for it in range(1, opt_iters + 1):
            eta = get_eta(it)
            tau = eta / self.D_diag
            sig = 0.99 / eta

            AZ = self.adjoint_A_blocks(Z_b)
            if include_inact_las1 and self.n_inact > 0:
                AZ += self.adjoint_inact_las1(z_in)
            AZ[self.oid_1] += float(self.N)
            y_cand = y + tau * AZ
            y1_new = min(max(0.0, float(y_cand[self.oid_1])), y1_max)
            if use_comb_polytope_proj:
                y_new = np.empty_like(y)
                y_new[self.oid_1] = y1_new
                y_new[self.base_oid2 : self.base_oid3] = self._proj_capped_weighted_simplex(
                    y_cand[self.base_oid2 : self.base_oid3], self.m_comb_2, cap2, y1_new
                )
                y_new[self.base_oid3 : self.base_oid4] = self._proj_capped_weighted_simplex(
                    y_cand[self.base_oid3 : self.base_oid4], self.m_comb_3, cap3, y1_new
                )
                y_new[self.base_oid4 :] = self._proj_capped_weighted_simplex(
                    y_cand[self.base_oid4 :], self.m_comb_4, cap4, y1_new
                )
            else:
                y_new = np.maximum(0.0, y_cand)
                y_new[self.oid_1] = y1_new
                y_new[1:] = np.minimum(y_new[1:], y1_new)
            y_bar = 2.0 * y_new - y
            y = y_new

            f2, f3, f4 = self._compute_fourier_tables(y_bar)
            for c_loc in range(self.n_active):
                M_c = self._assemble_dense_orbit(c_loc, y_bar, f2, f3, f4, add_C0=True)
                for b_i, (Q_T, Q) in enumerate(zip(self.Q_blocks_T[c_loc], self.Q_blocks[c_loc])):
                    A_blk = (Q_T @ M_c) @ Q
                    Z_b[c_loc][b_i] = self._psd_proj(Z_b[c_loc][b_i] - sig * A_blk, 0.0)
            if include_inact_las1 and self.n_inact > 0:
                a_in = self.forward_inact_las1(y_bar)
                z_in = np.maximum(0.0, z_in - sig * a_in)

            if it >= tail_avg_start:
                for c_loc in range(self.n_active):
                    for b_i in range(len(Z_b[c_loc])):
                        Z_avg[c_loc][b_i] += Z_b[c_loc][b_i]
                if len(z_in) > 0:
                    z_in_avg += z_in
                n_avg += 1

            if it % check_every == 0 or it == opt_iters:
                ev_d, z_ev, Z_now = certify_Z(Z_b, z_in)
                pub_now = ev_d["poly_alpha_ub"] if ev_d is not None else float("inf")
                bub_now = ev_d["box_las2_ub"] if ev_d is not None else float("inf")
                if bub_now < best_box_ub:
                    best_box_ub = bub_now
                if pub_now < best_poly_ub:
                    best_poly_ub = pub_now
                    best_z_ev = z_ev
                    best_Z = Z_now
                    best_meta = ev_d if ev_d is not None else {}
                obj_now = float(self.N * y[self.oid_1])
                r0_now = (
                    float(self.N) * ev_d["z00"] / ev_d["neg_az0"]
                    if (ev_d is not None and ev_d["neg_az0"] > 1e-12)
                    else float("inf")
                )
                history.append({
                    "iter": int(it),
                    "eta": float(eta),
                    "primal_raw": round(obj_now, 6),
                    "dual_r0_raw": round(r0_now, 6) if math.isfinite(r0_now) else None,
                    "delta_sum": round(float(sum(ev_d["delta_234"])), 4) if ev_d is not None else None,
                    "P_at_th4": round(float(ev_d["P_at_th4"]), 4) if ev_d is not None else None,
                    "poly_alpha_ub_now": round(pub_now, 6) if math.isfinite(pub_now) else None,
                    "box_las2_ub_now": round(bub_now, 6) if math.isfinite(bub_now) else None,
                    "best_poly_alpha_ub": round(best_poly_ub, 6) if math.isfinite(best_poly_ub) else None,
                })
                if verbose:
                    ps = f"{pub_now:.6f}" if math.isfinite(pub_now) else "n/a"
                    bs = f"{bub_now:.6f}" if math.isfinite(bub_now) else "n/a"
                    r4 = f"{best_poly_ub**0.25:.6f}" if math.isfinite(best_poly_ub) else "n/a"
                    t234 = ev_d["tau_234"] if ev_d is not None else [0.0, 0.0, 0.0]
                    dsum = sum(ev_d["delta_234"]) if ev_d is not None else 0.0
                    pth4 = ev_d["P_at_th4"] if ev_d is not None else float("inf")
                    naz0 = ev_d["neg_az0"] if ev_d is not None else 0.0
                    pnorm = (pth4 * float(self.N) / naz0) if naz0 > 1e-12 else float("inf")
                    print(
                        f"    [PDHG C_{self.p}^4 ({self.active_mode}+Las1) it={it:4d} {time.perf_counter()-t0:5.1f}s eta={eta:4.2f}] "
                        f"obj={obj_now:.4f} | az={naz0:6.1f} r0={r0_now:.4f} dsum={dsum:.1f} tau=({t234[0]:.1e},{t234[1]:.1e},{t234[2]:.1e}) "
                        f"Pn={pnorm:+.2f} | poly={ps} (best={best_poly_ub:.6f}, r4={r4}) | box={bs}"
                    )

        # Evaluate tail-averaged dual (convex combination of PSD matrices is strictly PSD!)
        if n_avg > 0:
            Za = [[M / float(n_avg) for M in orb] for orb in Z_avg]
            zia = z_in_avg / float(n_avg) if len(z_in_avg) > 0 else np.zeros(0, dtype=np.float64)
            ev_a, z_ev_a, Z_a_cert = certify_Z(Za, zia)
            if ev_a is not None:
                pub_a = ev_a["poly_alpha_ub"]
                bub_a = ev_a["box_las2_ub"]
                if bub_a < best_box_ub:
                    best_box_ub = bub_a
                if pub_a < best_poly_ub:
                    best_poly_ub = pub_a
                    best_z_ev = z_ev_a
                    best_Z = Z_a_cert
                    best_meta = ev_a
                r0_a = float(self.N) * ev_a["z00"] / max(ev_a["neg_az0"], 1e-12)
                history.append({
                    "iter": int(opt_iters),
                    "tag": f"tail_avg_n{n_avg}",
                    "dual_r0_raw": round(r0_a, 6),
                    "poly_alpha_ub_now": round(pub_a, 6) if math.isfinite(pub_a) else None,
                    "box_las2_ub_now": round(bub_a, 6) if math.isfinite(bub_a) else None,
                    "best_poly_alpha_ub": round(best_poly_ub, 6) if math.isfinite(best_poly_ub) else None,
                })
                if verbose:
                    ps = f"{pub_a:.6f}" if math.isfinite(pub_a) else "n/a"
                    bs = f"{bub_a:.6f}" if math.isfinite(bub_a) else "n/a"
                    r4 = f"{best_poly_ub**0.25:.6f}" if math.isfinite(best_poly_ub) else "n/a"
                    t234a = ev_a["tau_234"]
                    dsuma = sum(ev_a["delta_234"])
                    pth4a = ev_a["P_at_th4"]
                    print(
                        f"    [PDHG TAIL-AVG n={n_avg}] r0={r0_a:.4f} dsum={dsuma:.1f} "
                        f"tau=({t234a[0]:.1e},{t234a[1]:.1e},{t234a[2]:.1e}) P(th4)={pth4a:+.3f} | "
                        f"poly={ps} (best={best_poly_ub:.6f}, r4={r4}) | box={bs}"
                    )

        box_viol = float(np.max(y[1:] - y[self.oid_1]))
        primal_lb = max(float(known_primal_lb), 0.0)
        best_cert_ub = min(best_poly_ub, best_box_ub)
        cert = rak4.verify_unrestricted_b4_las2_certificate(
            p=self.p,
            primal_lb=primal_lb,
            dual_ub=best_cert_ub,
            min_eig_Z=best_z_ev,
            s19_3_imag_err=self.max_imag_err,
            box_bound_viol=max(0.0, box_viol),
            working_set_mib=self.working_set_mib,
            claims_theta_without_g3=False,
        )
        return {
            "p": self.p,
            "N": self.N,
            "solver": "fixed_iter_multistage_tailavg_PDHG",
            "eta_schedule": [[int(k), float(v)] for k, v in eta_schedule],
            "tail_avg_start": int(tail_avg_start),
            "active_mode": self.active_mode,
            "include_inact_las1": bool(include_inact_las1),
            "n_active_orbits": self.n_active,
            "n_active_chars": int(round(float(np.sum(self.mult_c[self.active_c])))),
            "n_active_antipodal_w": self.n_w,
            "n_inact_las1_orbits": self.n_inact if include_inact_las1 else 0,
            "opt_iters": int(opt_iters),
            "known_primal_lb": round(primal_lb, 6),
            "certified_poly_alpha_ub": round(best_poly_ub, 6) if math.isfinite(best_poly_ub) else None,
            "certified_box_las2_ub": round(best_box_ub, 6) if math.isfinite(best_box_ub) else None,
            "certified_dual_ub": round(best_cert_ub, 6) if math.isfinite(best_cert_ub) else None,
            "root4_dual_ub": round(best_cert_ub ** 0.25, 6) if math.isfinite(best_cert_ub) else None,
            "dual_min_eig_Z": float(best_z_ev),
            "dual_tau_234": [float(f"{x:.3e}") for x in best_meta.get("tau_234", [0.0, 0.0, 0.0])],
            "dual_delta_234": [round(float(x), 6) for x in best_meta.get("delta_234", [0.0, 0.0, 0.0])],
            "box_bound_viol": float(max(0.0, box_viol)),
            "history": history,
            "rak4_certificate": cert,
            "_Z_best": best_Z,
            "_y_final": y,
        }


def _self_test() -> None:
    print("=" * 78)
    print("b4_las2_engine.py Self-Test: C_5^4 (G1=25) & C_7^4 Setup/Speed Benchmark")
    print("=" * 78)
    eng5 = UnrestrictedB4Las2Engine(p=5, active_mode="full", chunk_cp=256)
    print(
        f"[C_5^4 full] setup={eng5.setup_s:.2f}s | K={eng5.K}, C={eng5.C}, n_cp={eng5.n_cp}, "
        f"vars={eng5.n_vars:,} (2pt={eng5.n_orb_2}, 3pt={eng5.n_orb_3}, 4pt={eng5.n_orb_4}), "
        f"ws={eng5.working_set_mib} MiB (blks={eng5.block_storage_mib} MiB) | "
        f"imag={eng5.max_imag_err:.1e}, blk={eng5.block_diag_err:.1e}, adj={eng5.adjoint_err:.1e}, pars={eng5.parseval_err:.1e}"
    )
    r5 = eng5.solve_fixed_iter_admm(opt_iters=720, rho_init=12.0, check_every=180, known_primal_lb=25.0, verbose=True)
    print(f"C_5^4 full G1 check: UB={r5['certified_dual_ub']:.6f}, valid={r5['rak4_certificate']['valid']}, g1={r5['rak4_certificate']['g1_calibration_pass']}")

    for mode7 in ("active_n2_le_1", "active_all"):
        eng7 = UnrestrictedB4Las2Engine(p=7, active_mode=mode7, chunk_cp=512)
        hwm = 0.0
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for ln in fh:
                if ln.startswith("VmHWM:"):
                    hwm = float(ln.split()[1]) / 1024.0
        print(
            f"[C_7^4 {mode7}] setup={eng7.setup_s:.2f}s | K={eng7.K}, C_act={eng7.n_active}/{eng7.C}, "
            f"n_w={eng7.n_w}, n_cp={eng7.n_cp}, vars={eng7.n_vars:,} (2pt={eng7.n_orb_2}, 3pt={eng7.n_orb_3}, "
            f"4pt={eng7.n_orb_4}), ws={eng7.working_set_mib} MiB (blks={eng7.block_storage_mib} MiB, VmHWM={hwm:.1f} MiB) | "
            f"imag={eng7.max_imag_err:.1e}, blk={eng7.block_diag_err:.1e}, adj={eng7.adjoint_err:.1e}"
        )
        print("Block dims:", {str(eng7.chi_reps_coords[c].tolist()): d for c, d in zip(eng7.active_orb_ids, eng7.block_dims)})
        r7 = eng7.solve_fixed_iter_admm(opt_iters=20, rho_init=5.0, check_every=10, known_primal_lb=108.0, verbose=True)
        print(f"C_7^4 ({mode7}) 20-iter speed test OK: UB={r7['certified_dual_ub']}, VmHWM={hwm:.1f} MiB!")


if __name__ == "__main__":
    _self_test()
