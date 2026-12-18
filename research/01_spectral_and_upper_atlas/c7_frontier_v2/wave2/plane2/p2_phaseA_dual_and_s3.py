#!/home/callard/shannon/.venv/bin/python
r"""
Plane 2 Wave 2 Phase A (`P2-H2.v2a` + `P2-H2.v2b` Shared Primitives & Handoff):
  1. Pure-BLAS `< 80 MB` working-set Parseval-ADMM (ZERO `/tmp`, ZERO C++ compiler!)
     solving FULL `Las_2^+(C_7^{\boxtimes 3})` (`N=343, K=158, C=20`), calibrated against
     exact Clarabel on `Las_2^+(C_7^{\boxtimes 2})` (`10.008759`) and `Las_2^+(C_5^{\boxtimes 3})`
     (`10.433409`), with zero-solver-trust certified dual upper bound & primal lower bound.
  2. Exact Hamming-weight dual decomposition (`wt = 0, 1, 2, 3`) of `Las_2^+(C_7^{\boxtimes 3})`
     (and `C_5^{\boxtimes 3}`, `C_7^{\boxtimes 2}`): dual trace share, Frobenius share, exact
     dual objective denominator `-A*(Z)[oid_1]` share, 2-pt / 3-pt / 4-pt dual slack anatomy,
     dominant `wt <= 1` eigenpairs, and exact cubic Fourier/bispectrum dual templates exported
     for Plane 1 (`P1-H2.v2` `Z_Gal` `L^3` cuts), verified directly on `I3_33`, `C5^3(10)`, `C5^2(5)`.
  3. Exact primal orbit anatomy (`k_ne = 1, 2, 3` selective axis-crush vs mixed-boost profile)
     and exact 3-point non-product departure ratios on `C_7^{\boxtimes 2}` and `C_7^{\boxtimes 3}`.
  4. Non-product $S_3$-triangle kernels (`W_3 >= 0` escaping `Thm P2-H2.2` `1.0889 > 1`, strictly
     `S19-3` compliant via `2p x 2p` real-block LMI / true complex SVD), Fano 7-triangle
     `{a, a+2, a+4}` (`(2,2,3)`) vs `PG(2,2)` `{a, a+1, a+3}` exact Fourier bispectrum bridge
     (for Plane 4 `H_Fano` coordination), and exact `d = 1, 2, 3` block-product Cauchy-Schwarz
     vs PSD-constrained QP thresholds (`B_CS(d) = 1.0889 -> 1.0277 -> 0.9462 < 1`!).

Compliance:
  - Strictly honors `MS-W1-1..6`, `S19-3` (true complex SVD / `2p x 2p` real-block LMI),
    `S65(a)`, `S79`, `W30.1` (NEVER claims finite-d `Las_2^+` as a `G3`-sound upper bound on
    `Theta(C_7)`).

Run standalone:
  PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane2/p2_phaseA_dual_and_s3.py
"""
from __future__ import annotations

import os
import sys

# Must pin Rayon & BLAS threads BEFORE importing numpy / scipy / cvxpy (< 2 GiB prlimit hygiene)
for _env_k in (
    "RAYON_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[_env_k] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import cvxpy as cp
import numpy as np
from scipy.linalg import eigh as sp_eigh

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane2")
HANDOFF_PATH = OUT_DIR / "p2_phaseA_dual_decomp.json"

TH5 = math.sqrt(5.0)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
R5 = TH5 / 5.0
R7 = TH7 / 7.0

# 1D Lovasz optimal primals X_p and edge-masking duals A_p
X5 = np.fft.ifft([TH5, 0.0, (5.0 - TH5) / 2.0, (5.0 - TH5) / 2.0, 0.0]).real
X7 = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
A5 = 1.0 - (5.0 / TH5) * (X5 - np.eye(5)[0])
A7 = 1.0 - (7.0 / TH7) * (X7 - np.eye(7)[0])
E5 = np.array([1.0, 1.0, 0.0, 0.0, 1.0], dtype=float)
E7 = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0], dtype=float)


def process_mem_mib() -> Tuple[float, float]:
    """Read Linux /proc/self/status (VmHWM, VmPeak) in MiB."""
    hwm = peak = 0.0
    with open("/proc/self/status", "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("VmHWM:"):
                hwm = float(line.split()[1]) / 1024.0
            elif line.startswith("VmPeak:"):
                peak = float(line.split()[1]) / 1024.0
    return hwm, peak


def cmat_to_real_2p(M: np.ndarray) -> np.ndarray:
    """Exact S19-3 2p x 2p real-block lifting [[Re M, -Im M], [Im M, Re M]]."""
    Mr = np.asarray(M.real, dtype=float)
    Mi = np.asarray(M.imag, dtype=float)
    return np.block([[Mr, -Mi], [Mi, Mr]])


def sort3_cols(c0: np.ndarray, c1: np.ndarray, c2: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Branchless vectorized 3-element sorting network (much faster than np.sort)."""
    a, b = np.minimum(c0, c1), np.maximum(c0, c1)
    b2, c = np.minimum(b, c2), np.maximum(b, c2)
    a2, b3 = np.minimum(a, b2), np.maximum(a, b2)
    return a2, b3, c


def sort4_cols(
    c0: np.ndarray, c1: np.ndarray, c2: np.ndarray, c3: np.ndarray
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Branchless vectorized 4-element sorting network (5 comparisons)."""
    a0, a1 = np.minimum(c0, c1), np.maximum(c0, c1)
    a2, a3 = np.minimum(c2, c3), np.maximum(c2, c3)
    b0, b2 = np.minimum(a0, a2), np.maximum(a0, a2)
    b1, b3 = np.minimum(a1, a3), np.maximum(a1, a3)
    m1, m2 = np.minimum(b1, b2), np.maximum(b1, b2)
    return b0, m1, m2, b3


# ---------------------------------------------------------------------------
# MODULE 1: Pure-BLAS Chunked Parseval-ADMM for Full Las_2^+(C_p^{\boxtimes d})
# (Zero /tmp, Zero C++, < 80 MB working set!)
# ---------------------------------------------------------------------------

class FullLas2ParsevalEngine:
    """
    Exact B_d-symmetry-reduced Parseval-ADMM engine for FULL Las_2^+(C_p^{\boxtimes d})
    (d in {2, 3}, p in {5, 7}), using pure NumPy/OpenBLAS chunked matrix multiplies
    (zero /tmp, zero C++, ADMM array working set < 55 MB even on C_7^3!).
    """

    def __init__(self, p: int, d: int, chunk_pairs: int = 2048) -> None:
        t0 = time.perf_counter()
        self.p = p
        self.d = d
        self.N = p ** d
        self.inv2 = (p + 1) // 2
        self.chunk_pairs = chunk_pairs
        assert self.N <= 512

        strides = np.array([p ** (d - 1 - k) for k in range(d)], dtype=np.int32)
        self.coords = np.array(list(itertools.product(range(p), repeat=d)), dtype=np.int32)
        self.is_edge = np.any(self.coords != 0, axis=1) & np.all(
            (self.coords == 0) | (self.coords == 1) | (self.coords == p - 1), axis=1
        )
        self.is_ne = np.any(self.coords != 0, axis=1) & (~self.is_edge)
        self.k_ne = np.sum((self.coords >= 2) & (self.coords <= p - 2), axis=1).astype(np.int32)
        self.sub = (((self.coords[:, None, :] - self.coords[None, :, :]) % p) @ strides).astype(np.int16)
        self.add = (((self.coords[:, None, :] + self.coords[None, :, :]) % p) @ strides).astype(np.int16)

        # Build B_d action table (|B_d| x N)
        bd_rows = []
        for pm in itertools.permutations(range(d)):
            for sg in itertools.product((1, -1), repeat=d):
                sg_a = np.array(sg, dtype=np.int32)[None, :]
                bd_rows.append(((self.coords[:, list(pm)] * sg_a) % p) @ strides)
        self.bd_mat = np.array(bd_rows, dtype=np.int16)
        self.n_bd = self.bd_mat.shape[0]

        # Non-edge +/- pair representatives
        reps = []
        seen = set()
        for idx in np.where(self.is_ne)[0]:
            c = tuple(int(x) for x in self.coords[idx])
            if tuple((-x) % p for x in c) not in seen:
                seen.add(c)
                reps.append(int(idx))
        self.reps = np.array(reps, dtype=np.int32)
        self.K = len(reps)
        self.reps_arr = self.coords[self.reps]
        self.rep_kne = self.k_ne[self.reps]
        self.rep_pos = np.full(self.N, -1, dtype=np.int32)
        for i, r in enumerate(reps):
            self.rep_pos[r] = i
            self.rep_pos[int(self.sub[0, r])] = i

        # Helper: exact two-stage vectorized G = Z_p^d \rtimes B_d canonicalization
        # Stage 1: anchor at 0, min over B_d -> collapses ~1M sets to ~30k B_d-orbits
        # Stage 2: test all m anchors on the ~30k survivors -> exact G-orbits!
        def canon_sets_exact(pts: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
            """
            Given (M, m) int32 array of distinct-element sets containing 0 in column 0
            (sorted ascending per row), return (uniq_keys, inv_idx) where inv_idx in [0, n_orb).
            """
            m_len = pts.shape[1]
            assert m_len in (2, 3, 4)

            def min_bd_code(arr: np.ndarray) -> np.ndarray:
                M_n = arr.shape[0]
                best = np.full(M_n, np.iinfo(np.int64).max, dtype=np.int64)
                bs = 40000
                for s0 in range(0, M_n, bs):
                    s1 = min(M_n, s0 + bs)
                    blk = arr[s0:s1]
                    b_loc = best[s0:s1]
                    if m_len == 2:
                        c1 = blk[:, 1]
                        for g in range(self.n_bd):
                            v1 = self.bd_mat[g, c1].astype(np.int64)
                            b_loc = np.minimum(b_loc, v1)
                    elif m_len == 3:
                        c1, c2 = blk[:, 1], blk[:, 2]
                        for g in range(self.n_bd):
                            v1 = self.bd_mat[g, c1].astype(np.int64)
                            v2 = self.bd_mat[g, c2].astype(np.int64)
                            x1, x2 = np.minimum(v1, v2), np.maximum(v1, v2)
                            code = (x1 << 9) | x2
                            b_loc = np.minimum(b_loc, code)
                    else:
                        c1, c2, c3 = blk[:, 1], blk[:, 2], blk[:, 3]
                        for g in range(self.n_bd):
                            v1 = self.bd_mat[g, c1].astype(np.int64)
                            v2 = self.bd_mat[g, c2].astype(np.int64)
                            v3 = self.bd_mat[g, c3].astype(np.int64)
                            x1, x2, x3 = sort3_cols(v1, v2, v3)
                            code = (x1 << 18) | (x2 << 9) | x3
                            b_loc = np.minimum(b_loc, code)
                    best[s0:s1] = b_loc
                return best

            # Stage 1: B_d orbit anchored at 0
            c_st1 = min_bd_code(pts)
            uniq1, inv1 = np.unique(c_st1, return_inverse=True)
            # Reconstruct canonical representative tuple for each uniq1
            if m_len == 2:
                rep1 = np.column_stack([np.zeros(len(uniq1), dtype=np.int32), uniq1.astype(np.int32)])
            elif m_len == 3:
                rep1 = np.column_stack([
                    np.zeros(len(uniq1), dtype=np.int32),
                    ((uniq1 >> 9) & 511).astype(np.int32),
                    (uniq1 & 511).astype(np.int32),
                ])
            else:
                rep1 = np.column_stack([
                    np.zeros(len(uniq1), dtype=np.int32),
                    ((uniq1 >> 18) & 511).astype(np.int32),
                    ((uniq1 >> 9) & 511).astype(np.int32),
                    (uniq1 & 511).astype(np.int32),
                ])

            # Stage 2: anchor at every element a in rep1
            best2 = uniq1.copy()
            for a_idx in range(1, m_len):
                anc = rep1[:, a_idx]
                shifted = np.empty_like(rep1)
                cols_keep = [k for k in range(m_len) if k != a_idx]
                shifted[:, 0] = 0
                for ci_k, orig_k in enumerate(cols_keep):
                    shifted[:, ci_k + 1] = self.sub[rep1[:, orig_k], anc]
                best2 = np.minimum(best2, min_bd_code(shifted))

            uniq2, inv2 = np.unique(best2, return_inverse=True)
            return uniq2, inv2[inv1]

        # 1. Singleton orbit (oid = 0)
        self.oid_1 = 0
        # 2. Pair orbits (m_len = 2)
        ne_idx = np.where(self.is_ne)[0].astype(np.int32)
        pts2 = np.column_stack([np.zeros(len(ne_idx), dtype=np.int32), ne_idx])
        u2_keys, u2_inv = canon_sets_exact(pts2)
        self.n_orb_2 = len(u2_keys)
        self.base_oid2 = 1
        self.u2_keys = u2_keys
        self.grid2 = np.full(self.N, -1, dtype=np.int32)
        self.grid2[0] = self.oid_1
        self.grid2[ne_idx] = self.base_oid2 + u2_inv
        self.oid_2_by_rep = self.grid2[self.reps].copy()
        self.g2_valid = np.where(self.grid2 >= 0)[0].astype(np.int32)
        self.g2_oids = self.grid2[self.g2_valid].copy()

        # 3. Collect all valid (bi, t) for 3-pt block & all valid (pair_p, t) for 4-pt block
        self.pair_i, self.pair_j = np.triu_indices(self.K)
        self.pair_i = self.pair_i.astype(np.int32)
        self.pair_j = self.pair_j.astype(np.int32)
        self.n_pairs = len(self.pair_i)
        self.sym_mult = np.where(self.pair_i == self.pair_j, 1.0, 2.0)
        pair_lookup = np.full((self.K, self.K), -1, dtype=np.int32)
        pair_lookup[self.pair_i, self.pair_j] = np.arange(self.n_pairs, dtype=np.int32)

        # 3-pt entries (0, t, t+rb): separate degenerate 2-sets vs strict 3-sets
        g3_b_l, g3_t_l, g3_card_l = [], [], []
        g3_oid2_l = []
        g3_s3_pts = []
        not_edge = ~self.is_edge
        for bi in range(self.K):
            rb = int(self.reps[bi])
            w_arr = self.add[:, rb]
            t_ok = np.where(not_edge & not_edge[w_arr])[0].astype(np.int32)
            w_ok = w_arr[t_ok].astype(np.int32)
            # Degenerate iff t == 0 or w == 0 (since rb != 0 and t != w always)
            is_deg = (t_ok == 0) | (w_ok == 0)
            if np.any(is_deg):
                td = t_ok[is_deg]
                g3_b_l.append(np.full(len(td), bi, dtype=np.int32))
                g3_t_l.append(td)
                g3_card_l.append(np.full(len(td), 2, dtype=np.int8))
                # Degenerate 2-set is {0, rb} or {0, -rb}, same orbit oid_2_by_rep[bi]!
                g3_oid2_l.append(np.full(len(td), int(self.oid_2_by_rep[bi]), dtype=np.int32))
            if np.any(~is_deg):
                ts = t_ok[~is_deg]
                ws = w_ok[~is_deg]
                g3_b_l.append(np.full(len(ts), bi, dtype=np.int32))
                g3_t_l.append(ts)
                g3_card_l.append(np.full(len(ts), 3, dtype=np.int8))
                a1, a2 = np.minimum(ts, ws), np.maximum(ts, ws)
                g3_s3_pts.append(np.column_stack([np.zeros(len(ts), dtype=np.int32), a1, a2]))

        # 4-pt entries (0, ra, t, t+rb) for ai <= bi: vectorized per bi
        p4_p_l, p4_t_l = [], []
        p4_pts_raw = []
        for bi in range(self.K):
            rb = int(self.reps[bi])
            w_arr = self.add[:, rb]
            t_ok = np.where(not_edge & not_edge[w_arr])[0].astype(np.int32)
            w_ok = w_arr[t_ok].astype(np.int32)
            ra_arr = self.reps[: bi + 1]
            # Valid mask (len(t_ok), bi+1)
            ok_mat = not_edge[self.sub[t_ok[:, None], ra_arr[None, :]]] & not_edge[
                self.sub[w_ok[:, None], ra_arr[None, :]]
            ]
            ti_idx, ai_idx = np.where(ok_mat)
            if len(ti_idx) == 0:
                continue
            ts = t_ok[ti_idx]
            ws = w_ok[ti_idx]
            ras = ra_arr[ai_idx]
            ps = pair_lookup[ai_idx, bi]
            p4_p_l.append(ps.astype(np.uint16))
            p4_t_l.append(ts.astype(np.uint16))
            s0, s1, s2, s3 = sort4_cols(np.zeros_like(ts), ras, ts, ws)
            pack = (
                (s0.astype(np.int64) << 27)
                | (s1.astype(np.int64) << 18)
                | (s2.astype(np.int64) << 9)
                | s3.astype(np.int64)
            )
            p4_pts_raw.append(pack)

        self.p4_p = np.concatenate(p4_p_l)
        self.p4_t = np.concatenate(p4_t_l)
        p4_pack_all = np.concatenate(p4_pts_raw)
        del p4_p_l, p4_t_l, p4_pts_raw

        # Deduplicate all unique sorted 4-tuples (including degenerate 2-sets and 3-sets)
        uniq_p4, inv_p4 = np.unique(p4_pack_all, return_inverse=True)
        del p4_pack_all
        u4_c0 = ((uniq_p4 >> 27) & 511).astype(np.int32)
        u4_c1 = ((uniq_p4 >> 18) & 511).astype(np.int32)
        u4_c2 = ((uniq_p4 >> 9) & 511).astype(np.int32)
        u4_c3 = (uniq_p4 & 511).astype(np.int32)
        del uniq_p4

        # Classify distinct cardinality of each unique sorted 4-tuple (note u4_c0 == 0 always!)
        neq1 = (u4_c1 != u4_c0)
        neq2 = (u4_c2 != u4_c1)
        neq3 = (u4_c3 != u4_c2)
        card_u4 = 1 + neq1.astype(np.int32) + neq2.astype(np.int32) + neq3.astype(np.int32)
        assert int(np.min(card_u4)) >= 2

        # Collect ALL strict 3-sets (from BOTH g3 and degenerate p4!) to assign unified 3-pt orbit IDs
        m_u4_c2 = (card_u4 == 2)
        m_u4_c3 = (card_u4 == 3)
        m_u4_c4 = (card_u4 == 4)

        # Extract distinct 3-sets from m_u4_c3
        idx_u4_c3 = np.where(m_u4_c3)[0]
        p4_s3_pts = np.empty((len(idx_u4_c3), 3), dtype=np.int32)
        p4_s3_pts[:, 0] = 0
        for r_k, ui in enumerate(idx_u4_c3):
            vals = sorted({int(u4_c0[ui]), int(u4_c1[ui]), int(u4_c2[ui]), int(u4_c3[ui])})
            p4_s3_pts[r_k, 1] = vals[1]
            p4_s3_pts[r_k, 2] = vals[2]

        g3_s3_arr = np.vstack(g3_s3_pts)
        n_g3_s3 = len(g3_s3_arr)
        all_s3 = np.vstack([g3_s3_arr, p4_s3_pts]) if len(p4_s3_pts) > 0 else g3_s3_arr
        pack_s3 = (all_s3[:, 1].astype(np.int64) << 9) | all_s3[:, 2].astype(np.int64)
        uniq_s3_p, inv_s3_p = np.unique(pack_s3, return_inverse=True)
        uniq_s3_arr = np.column_stack([
            np.zeros(len(uniq_s3_p), dtype=np.int32),
            ((uniq_s3_p >> 9) & 511).astype(np.int32),
            (uniq_s3_p & 511).astype(np.int32),
        ])
        u3_keys, u3_orb_inv = canon_sets_exact(uniq_s3_arr)
        s3_oids_all = u3_orb_inv[inv_s3_p]
        self.n_orb_3 = len(u3_keys)
        self.base_oid3 = self.base_oid2 + self.n_orb_2
        self.u3_keys = u3_keys

        # Assemble g3 arrays
        self.g3_b = np.concatenate(g3_b_l).astype(np.int32)
        self.g3_t = np.concatenate(g3_t_l).astype(np.int32)
        g3_cards = np.concatenate(g3_card_l)
        self.g3_o = np.empty(len(self.g3_b), dtype=np.int32)
        self.g3_o[g3_cards == 2] = np.concatenate(g3_oid2_l)
        self.g3_o[g3_cards == 3] = self.base_oid3 + s3_oids_all[:n_g3_s3]

        # Canonicalize all strict 4-sets (m_u4_c4)
        idx_u4_c4 = np.where(m_u4_c4)[0]
        pts_u4_c4 = np.column_stack([u4_c0[idx_u4_c4], u4_c1[idx_u4_c4], u4_c2[idx_u4_c4], u4_c3[idx_u4_c4]])
        u4_keys, u4_orb_inv = canon_sets_exact(pts_u4_c4)
        self.n_orb_4 = len(u4_keys)
        self.base_oid4 = self.base_oid3 + self.n_orb_3
        self.n_vars = self.base_oid4 + self.n_orb_4
        self.u4_keys = u4_keys
        del pts_u4_c4

        # Map uniq_p4 -> orbit id
        u4_to_oid = np.full(len(card_u4), -1, dtype=np.int32)
        # card == 2: {0, max(c1, c2, c3)}
        idx_u4_c2 = np.where(m_u4_c2)[0]
        u4_to_oid[idx_u4_c2] = self.grid2[u4_c3[idx_u4_c2]]
        # card == 3
        if len(idx_u4_c3) > 0:
            u4_to_oid[idx_u4_c3] = self.base_oid3 + s3_oids_all[n_g3_s3:]
        # card == 4
        u4_to_oid[idx_u4_c4] = self.base_oid4 + u4_orb_inv
        assert int(np.min(u4_to_oid)) >= 0

        p4_o_i32 = u4_to_oid[inv_p4]
        del inv_p4, u4_to_oid, u4_c0, u4_c1, u4_c2, u4_c3
        self.p4_o = p4_o_i32.astype(np.uint16 if self.n_vars < 65535 else np.int32)
        del p4_o_i32

        # Orbit cardinalities
        self.orb_card = np.empty(self.n_vars, dtype=np.int8)
        self.orb_card[0] = 1
        self.orb_card[self.base_oid2 : self.base_oid3] = 2
        self.orb_card[self.base_oid3 : self.base_oid4] = 3
        self.orb_card[self.base_oid4 :] = 4

        # Precompute chunk ranges on p4_p (sorted by pair_p) for < 12 MB chunked BLAS!
        ord_p = np.argsort(self.p4_p, kind="mergesort")
        self.p4_p = self.p4_p[ord_p]
        self.p4_t = self.p4_t[ord_p]
        self.p4_o = self.p4_o[ord_p]
        del ord_p
        self.pair_ptr = np.searchsorted(self.p4_p, np.arange(self.n_pairs + 1, dtype=np.int32))

        # Character orbits & Hamming weights
        chi_counts: Dict[Tuple[int, ...], int] = {}
        for i in range(self.N):
            key = tuple(sorted(min(int(x), p - int(x)) for x in self.coords[i]))
            chi_counts[key] = chi_counts.get(key, 0) + 1
        self.chis = sorted(chi_counts.keys())
        self.C = len(self.chis)
        assert sum(chi_counts.values()) == self.N
        self.mult_c = np.array([float(chi_counts[ch]) for ch in self.chis], dtype=float)
        self.chi_wt = np.array([sum(1 for x in ch if x != 0) for ch in self.chis], dtype=np.int32)
        self.chis_arr = np.array(self.chis, dtype=np.int32)

        # Exact Fourier phases (N x C), (K x C), (n_pairs x C)
        ang_t = -2.0 * math.pi * (self.coords @ self.chis_arr.T) / float(p)
        self.E_tr = np.ascontiguousarray(np.cos(ang_t), dtype=np.float64)
        self.E_ti = np.ascontiguousarray(np.sin(ang_t), dtype=np.float64)
        ang_r = 2.0 * math.pi * self.inv2 * (self.reps_arr @ self.chis_arr.T) / float(p)
        self.ph3_r = np.ascontiguousarray(np.cos(-ang_r), dtype=np.float64)
        self.ph3_i = np.ascontiguousarray(np.sin(-ang_r), dtype=np.float64)
        ang_p = ang_r[self.pair_i, :] - ang_r[self.pair_j, :]
        self.ph4_r = np.ascontiguousarray(np.cos(ang_p), dtype=np.float64)
        self.ph4_i = np.ascontiguousarray(np.sin(ang_p), dtype=np.float64)

        # Exact Parseval diagonal D_diag[oid] = <A(e_oid), A(e_oid)>_W
        self.D_diag = np.zeros(self.n_vars, dtype=np.float64)
        self.D_diag[self.oid_1] += 2.0 * float(self.N)
        np.add.at(self.D_diag, self.oid_2_by_rep, 2.0 * float(self.N))
        np.add.at(self.D_diag, self.g2_oids, float(self.N))
        np.add.at(self.D_diag, self.g3_o, 2.0 * float(self.N))
        np.add.at(self.D_diag, self.p4_o.astype(np.int32), float(self.N) * self.sym_mult[self.p4_p])

        # Preallocate small reusable chunked BLAS buffers (< 12 MB total!)
        self._Y2_buf = np.zeros(self.N, dtype=np.float64)
        self._Y3_buf = np.zeros((self.K, self.N), dtype=np.float64)
        self._Y4_chunk = np.zeros((min(self.chunk_pairs, self.n_pairs), self.N), dtype=np.float64)
        self._W4_chunk = np.zeros((min(self.chunk_pairs, self.n_pairs), self.N), dtype=np.float64)
        self.rtN = math.sqrt(float(self.N))

        # S19-3 reality check + Parseval orthogonality + Adjoint exactness verification!
        rng_v = np.random.default_rng(2026 + 10 * p + d)
        yv1 = rng_v.uniform(0.1, 1.0, size=self.n_vars)
        yv2 = rng_v.uniform(0.1, 1.0, size=self.n_vars)
        # Check imaginary part on probe vector is identically 0 under B_d symmetry
        self.max_imag_err = self._check_reality_probe(yv1)
        assert self.max_imag_err < 1e-11, f"Non-real B_d block detected! {self.max_imag_err}"

        A1_0, A1_r = self.forward_A(yv1, add_C0=False)
        A2_0, A2_r = self.forward_A(yv2, add_C0=False)
        ip_mat = self.mult_c[0] * float(np.sum(A1_0 * A2_0)) + float(
            np.sum(self.mult_c[1:, None, None] * A1_r * A2_r)
        )
        ip_diag = float(np.sum(self.D_diag * yv1 * yv2))
        self.parseval_err = abs(ip_mat - ip_diag) / max(1.0, abs(ip_diag))
        assert self.parseval_err < 1e-11, f"Parseval err {self.parseval_err}"
        adj_chk = self.adjoint_A(A2_0, A2_r)
        self.adjoint_err = float(np.max(np.abs(adj_chk - self.D_diag * yv2)) / np.max(self.D_diag * yv2))
        assert self.adjoint_err < 1e-11, f"Adjoint err {self.adjoint_err}"

        # Estimate engine array footprint in MiB
        arr_bytes = (
            self.p4_p.nbytes + self.p4_t.nbytes + self.p4_o.nbytes
            + self._Y4_chunk.nbytes + self._W4_chunk.nbytes
            + self.ph4_r.nbytes + self.ph4_i.nbytes
            + 3 * (self.C * (self.K + 2) * (self.K + 2) * 8)
        )
        self.working_set_mib = round(arr_bytes / (1024.0 * 1024.0), 2)
        self.setup_s = round(time.perf_counter() - t0, 3)

    def _check_reality_probe(self, y: np.ndarray) -> float:
        """Explicit S19-3 verification that imaginary part of M(chi) vanishes under B_d symmetry."""
        # Check imaginary parts of m2, m3, and m4 across all C character orbits
        self._Y2_buf.fill(0.0)
        self._Y2_buf[self.g2_valid] = y[self.g2_oids]
        max_im = float(np.max(np.abs(self._Y2_buf @ self.E_ti)))

        self._Y3_buf.fill(0.0)
        self._Y3_buf[self.g3_b, self.g3_t] = y[self.g3_o]
        s3_r = self._Y3_buf @ self.E_tr
        s3_i = self._Y3_buf @ self.E_ti
        max_im = max(max_im, float(np.max(np.abs(s3_r * self.ph3_i + s3_i * self.ph3_r))))

        # Sample chunks of p4
        for p0 in range(0, self.n_pairs, self.chunk_pairs):
            p1 = min(self.n_pairs, p0 + self.chunk_pairs)
            cnt = p1 - p0
            buf = self._Y4_chunk[:cnt]
            buf.fill(0.0)
            e0, e1 = int(self.pair_ptr[p0]), int(self.pair_ptr[p1])
            if e0 < e1:
                buf[self.p4_p[e0:e1].astype(np.int32) - p0, self.p4_t[e0:e1].astype(np.int32)] = y[
                    self.p4_o[e0:e1].astype(np.int32)
                ]
            sr = buf @ self.E_tr
            si = buf @ self.E_ti
            im4 = sr * self.ph4_i[p0:p1] + si * self.ph4_r[p0:p1]
            max_im = max(max_im, float(np.max(np.abs(im4))))
        return max_im

    def forward_A(self, y: np.ndarray, add_C0: bool = True) -> Tuple[np.ndarray, np.ndarray]:
        """Exact forward map y -> (M0 (K+2,K+2), Mr (C-1,K+1,K+1)) via chunked BLAS."""
        self._Y2_buf.fill(0.0)
        self._Y2_buf[self.g2_valid] = y[self.g2_oids]
        m2_c = self._Y2_buf @ self.E_tr

        self._Y3_buf.fill(0.0)
        self._Y3_buf[self.g3_b, self.g3_t] = y[self.g3_o]
        s3_r = self._Y3_buf @ self.E_tr
        s3_i = self._Y3_buf @ self.E_ti
        m3_c = s3_r * self.ph3_r - s3_i * self.ph3_i

        m4_p = np.empty((self.n_pairs, self.C), dtype=np.float64)
        for p0 in range(0, self.n_pairs, self.chunk_pairs):
            p1 = min(self.n_pairs, p0 + self.chunk_pairs)
            cnt = p1 - p0
            buf = self._Y4_chunk[:cnt]
            buf.fill(0.0)
            e0, e1 = int(self.pair_ptr[p0]), int(self.pair_ptr[p1])
            if e0 < e1:
                buf[self.p4_p[e0:e1].astype(np.int32) - p0, self.p4_t[e0:e1].astype(np.int32)] = y[
                    self.p4_o[e0:e1].astype(np.int32)
                ]
            sr = buf @ self.E_tr
            si = buf @ self.E_ti
            m4_p[p0:p1] = sr * self.ph4_r[p0:p1] - si * self.ph4_i[p0:p1]

        M0 = np.zeros((self.K + 2, self.K + 2), dtype=np.float64)
        if add_C0:
            M0[0, 0] = 1.0
        M0[0, 1] = M0[1, 0] = self.rtN * y[self.oid_1]
        M0[0, 2:] = M0[2:, 0] = self.rtN * y[self.oid_2_by_rep]
        M0[1, 1] = m2_c[0]
        M0[1, 2:] = M0[2:, 1] = m3_c[:, 0]
        M0[2 + self.pair_i, 2 + self.pair_j] = m4_p[:, 0]
        M0[2 + self.pair_j, 2 + self.pair_i] = m4_p[:, 0]

        Mr = np.zeros((self.C - 1, self.K + 1, self.K + 1), dtype=np.float64)
        Mr[:, 0, 0] = m2_c[1:]
        Mr[:, 0, 1:] = m3_c[:, 1:].T
        Mr[:, 1:, 0] = m3_c[:, 1:].T
        Mr[:, 1 + self.pair_i, 1 + self.pair_j] = m4_p[:, 1:].T
        Mr[:, 1 + self.pair_j, 1 + self.pair_i] = m4_p[:, 1:].T
        return M0, Mr

    def adjoint_A(self, Z0: np.ndarray, Zr: np.ndarray, chi_mask: Optional[np.ndarray] = None) -> np.ndarray:
        """
        Exact weighted adjoint A*(Z) with optional boolean mask chi_mask (len C)
        to compute exact Hamming-weight-projected adjoint A*(Z^{(w)})!
        """
        mc = self.mult_c if chi_mask is None else (self.mult_c * chi_mask.astype(np.float64))
        adj = np.zeros(self.n_vars, dtype=np.float64)
        if mc[0] > 0.0:
            adj[self.oid_1] += 2.0 * mc[0] * self.rtN * Z0[0, 1]
            np.add.at(adj, self.oid_2_by_rep, 2.0 * mc[0] * self.rtN * Z0[0, 2:])

        z2_c = np.empty(self.C, dtype=np.float64)
        z2_c[0] = mc[0] * Z0[1, 1]
        z2_c[1:] = mc[1:] * Zr[:, 0, 0]
        w2_t = self.E_tr @ z2_c
        np.add.at(adj, self.g2_oids, w2_t[self.g2_valid])

        z3_c = np.empty((self.K, self.C), dtype=np.float64)
        z3_c[:, 0] = 2.0 * mc[0] * Z0[1, 2:]
        z3_c[:, 1:] = (2.0 * mc[1:, None] * Zr[:, 0, 1:]).T
        w3_mat = (z3_c * self.ph3_r) @ self.E_tr.T - (z3_c * self.ph3_i) @ self.E_ti.T
        np.add.at(adj, self.g3_o, w3_mat[self.g3_b, self.g3_t])

        z4_c = np.empty((self.n_pairs, self.C), dtype=np.float64)
        z4_c[:, 0] = mc[0] * self.sym_mult * Z0[2 + self.pair_i, 2 + self.pair_j]
        z4_c[:, 1:] = (
            (mc[1:, None] * Zr[:, 1 + self.pair_i, 1 + self.pair_j]).T * self.sym_mult[:, None]
        )
        for p0 in range(0, self.n_pairs, self.chunk_pairs):
            p1 = min(self.n_pairs, p0 + self.chunk_pairs)
            cnt = p1 - p0
            e0, e1 = int(self.pair_ptr[p0]), int(self.pair_ptr[p1])
            if e0 == e1:
                continue
            wbuf = self._W4_chunk[:cnt]
            np.matmul(z4_c[p0:p1] * self.ph4_r[p0:p1], self.E_tr.T, out=wbuf)
            wbuf -= (z4_c[p0:p1] * self.ph4_i[p0:p1]) @ self.E_ti.T
            wts = wbuf[self.p4_p[e0:e1].astype(np.int32) - p0, self.p4_t[e0:e1].astype(np.int32)]
            adj += np.bincount(self.p4_o[e0:e1].astype(np.int32), weights=wts, minlength=self.n_vars)
        return adj

    def build_s37e_y(self, beta: float) -> np.ndarray:
        """Smooth strictly-interior Lovasz product moment initialization."""
        th = TH5 if self.p == 5 else TH7
        a1 = A5 if self.p == 5 else A7
        c_d = beta * (th ** self.d) / float(self.N)
        P_d = beta * (th ** self.d - 1.0) / float(self.N - 1)
        a_full = np.ones(self.N, dtype=float)
        for k in range(self.d):
            a_full *= a1[self.coords[:, k]]
        tx2 = c_d * (1.0 - a_full)
        tx2[self.is_edge] = 0.0
        tx2[0] = 1.0

        y_init = np.zeros(self.n_vars, dtype=np.float64)
        y_init[self.oid_1] = P_d
        # 2-pt orbits from canonical keys
        for idx2, k2 in enumerate(self.u2_keys):
            y_init[self.base_oid2 + idx2] = P_d * tx2[int(k2)]
        # 3-pt orbits from canonical keys (0, v1, v2)
        for idx3, k3 in enumerate(self.u3_keys):
            v1 = int((k3 >> 9) & 511)
            v2 = int(k3 & 511)
            y_init[self.base_oid3 + idx3] = (P_d / c_d) * tx2[v1] * tx2[v2] * tx2[int(self.sub[v2, v1])]
        # 4-pt orbits from canonical keys (0, v1, v2, v3)
        v1a = ((self.u4_keys >> 18) & 511).astype(np.int32)
        v2a = ((self.u4_keys >> 9) & 511).astype(np.int32)
        v3a = (self.u4_keys & 511).astype(np.int32)
        y_init[self.base_oid4 :] = (
            (P_d / (c_d ** 3))
            * tx2[v1a] * tx2[v2a] * tx2[v3a]
            * tx2[self.sub[v2a, v1a]] * tx2[self.sub[v3a, v1a]] * tx2[self.sub[v3a, v2a]]
        )
        return y_init

    @staticmethod
    def _psd_proj(M: np.ndarray, floor: float = 0.0) -> np.ndarray:
        Ms = 0.5 * (M + M.T)
        ev, vec = sp_eigh(Ms, driver="evd", check_finite=False)
        return (vec * np.maximum(ev, floor)[None, :]) @ vec.T

    def eval_dual_upper_bound(
        self, U0: np.ndarray, Ur: np.ndarray, rho_val: float
    ) -> Tuple[Optional[float], float, float, Optional[Tuple[np.ndarray, np.ndarray]]]:
        """Zero-solver-trust certified dual upper bound from Z = Pi_{>=0}(-rho * U)."""
        Z0 = self._psd_proj(-rho_val * U0, floor=0.0)
        Zr = np.empty_like(Ur)
        for ci in range(self.C - 1):
            Zr[ci] = self._psd_proj(-rho_val * Ur[ci], floor=0.0)
        z_min_ev = min(
            float(np.linalg.eigvalsh(0.5 * (Z0 + Z0.T))[0]),
            min(float(np.linalg.eigvalsh(0.5 * (Zr[ci] + Zr[ci].T))[0]) for ci in range(self.C - 1)),
        )
        if z_min_ev < -1e-11:
            return None, z_min_ev, float("inf"), None
        if z_min_ev < 0.0:
            shift = -z_min_ev + 1e-13
            Z0[np.diag_indices_from(Z0)] += shift
            for ci in range(self.C - 1):
                Zr[ci][np.diag_indices_from(Zr[ci])] += shift
            z_min_ev = min(
                float(np.linalg.eigvalsh(0.5 * (Z0 + Z0.T))[0]),
                min(float(np.linalg.eigvalsh(0.5 * (Zr[ci] + Zr[ci].T))[0]) for ci in range(self.C - 1)),
            )
            if z_min_ev < 0.0:
                return None, z_min_ev, float("inf"), None
        AZ = self.adjoint_A(Z0, Zr)
        neg_c1 = -float(AZ[self.oid_1])
        pos_viol = float(np.sum(np.maximum(0.0, AZ[1:])))
        denom = neg_c1 - pos_viol
        if denom <= 1e-12:
            return None, z_min_ev, pos_viol, None
        ub = float(self.N) * float(Z0[0, 0]) / denom
        return ub, z_min_ev, pos_viol, (Z0, Zr)

    def solve_admm_with_dual_decomp(
        self,
        opt_iters: int = 1200,
        rho_init: float = 5.0,
        alpha_relax: float = 1.65,
        feas_iters: int = 160,
        time_cap_s: float = 48.0,
        verbose: bool = True,
    ) -> Dict[str, Any]:
        """Run over-relaxed Parseval-ADMM + certify dual UB + primal LB + exact wt=0..d dual anatomy."""
        t0 = time.perf_counter()
        y_int = self.build_s37e_y(0.45)
        Mi0, Mir = self.forward_A(y_int, add_C0=True)
        min_ev_int = min(
            float(np.linalg.eigvalsh(Mi0)[0]),
            min(float(np.linalg.eigvalsh(Mir[c])[0]) for c in range(self.C - 1)),
        )
        if min_ev_int < 1e-5:
            y_int = self.build_s37e_y(0.25)
            Mi0, Mir = self.forward_A(y_int, add_C0=True)
            min_ev_int = min(
                float(np.linalg.eigvalsh(Mi0)[0]),
                min(float(np.linalg.eigvalsh(Mir[c])[0]) for c in range(self.C - 1)),
            )
        assert min_ev_int > 1e-5 and float(np.min(y_int)) > 0.0

        y = self.build_s37e_y(0.55)
        A0, Ar = self.forward_A(y, add_C0=True)
        X0 = self._psd_proj(A0, 0.0)
        Xr = np.array([self._psd_proj(Ar[c], 0.0) for c in range(self.C - 1)])
        U0 = np.zeros_like(X0)
        Ur = np.zeros_like(Xr)
        rho = rho_init

        best_ub = float("inf")
        best_Z: Optional[Tuple[np.ndarray, np.ndarray]] = None
        best_z_min_ev = 0.0
        best_pos_viol = float("inf")
        it_done = 0

        for it in range(1, opt_iters + 1):
            Z0_rhs = X0 - U0
            Z0_rhs[0, 0] -= 1.0
            rhs = self.adjoint_A(Z0_rhs, Xr - Ur)
            rhs[self.oid_1] += float(self.N) / rho
            y = np.maximum(0.0, rhs / self.D_diag)

            A0, Ar = self.forward_A(y, add_C0=True)
            M0_hat = alpha_relax * A0 + (1.0 - alpha_relax) * X0
            X0_new = self._psd_proj(M0_hat + U0, 0.0)
            dX0 = X0_new - X0
            R0 = A0 - X0_new
            U0 += M0_hat - X0_new
            X0 = X0_new
            r_sq = self.mult_c[0] * float(np.sum(R0 * R0))
            s_sq = self.mult_c[0] * float(np.sum(dX0 * dX0))

            for c in range(self.C - 1):
                Mc_hat = alpha_relax * Ar[c] + (1.0 - alpha_relax) * Xr[c]
                Xc_new = self._psd_proj(Mc_hat + Ur[c], 0.0)
                dXc = Xc_new - Xr[c]
                Rc = Ar[c] - Xc_new
                Ur[c] += Mc_hat - Xc_new
                Xr[c] = Xc_new
                r_sq += self.mult_c[c + 1] * float(np.sum(Rc * Rc))
                s_sq += self.mult_c[c + 1] * float(np.sum(dXc * dXc))

            p_res = math.sqrt(r_sq)
            d_res = rho * math.sqrt(s_sq)
            it_done = it

            if it % 20 == 0 and it < opt_iters - 40:
                if p_res > 5.0 * d_res:
                    rho *= 1.5
                    U0 /= 1.5
                    Ur /= 1.5
                elif d_res > 5.0 * p_res:
                    rho /= 1.5
                    U0 *= 1.5
                    Ur *= 1.5

            elapsed = time.perf_counter() - t0
            if it in (1, 150, 350, 600, 850, 1050, 1250, 1450, opt_iters) or elapsed >= time_cap_s:
                ub_now, z_ev, pos_v, Z_now = self.eval_dual_upper_bound(U0, Ur, rho)
                if ub_now is not None and ub_now < best_ub:
                    best_ub = ub_now
                    best_Z = Z_now
                    best_z_min_ev = z_ev
                    best_pos_viol = pos_v
                if verbose:
                    ub_s = f"{ub_now:.6f}" if ub_now is not None else "n/a"
                    print(
                        f"    [C_{self.p}^{self.d} it={it:4d} {elapsed:5.1f}s] obj={self.N*y[self.oid_1]:.6f} "
                        f"| p_res={p_res:.2e} d_res={d_res:.2e} rho={rho:.2e} dual_UB={ub_s} (best={best_ub:.6f})"
                    )
                if elapsed >= time_cap_s:
                    break

        assert best_Z is not None and math.isfinite(best_ub), "Failed to certify dual UB!"

        # Phase-2 short feasibility polish for certified primal LB
        obj_ref = min(float(self.N * y[self.oid_1]), best_ub)
        yf = y.copy()
        Xf0, Xfr = X0.copy(), Xr.copy()
        Uf0, Ufr = np.zeros_like(X0), np.zeros_like(Xr)
        y_pin = 0.9975 * obj_ref / float(self.N)
        for it_f in range(1, feas_iters + 1):
            Z0_r = Xf0 - Uf0
            Z0_r[0, 0] -= 1.0
            rhs_f = self.adjoint_A(Z0_r, Xfr - Ufr)
            yf = np.maximum(0.0, rhs_f / self.D_diag)
            yf[self.oid_1] = y_pin
            Af0, Afr = self.forward_A(yf, add_C0=True)
            M0h = alpha_relax * Af0 + (1.0 - alpha_relax) * Xf0
            X0n = self._psd_proj(M0h + Uf0, floor=1e-6)
            Uf0 += M0h - X0n
            Xf0 = X0n
            for c in range(self.C - 1):
                Mch = alpha_relax * Afr[c] + (1.0 - alpha_relax) * Xfr[c]
                Xcn = self._psd_proj(Mch + Ufr[c], floor=1e-6)
                Ufr[c] += Mch - Xcn
                Xfr[c] = Xcn
            if it_f % 40 == 0:
                ev_f = min(
                    float(np.linalg.eigvalsh(0.5 * (Af0 + Af0.T))[0]),
                    min(float(np.linalg.eigvalsh(0.5 * (Afr[c] + Afr[c].T))[0]) for c in range(self.C - 1)),
                )
                if ev_f >= 1e-10:
                    break

        Af0, Afr = self.forward_A(yf, add_C0=True)
        ev_f = min(
            float(np.linalg.eigvalsh(0.5 * (Af0 + Af0.T))[0]),
            min(float(np.linalg.eigvalsh(0.5 * (Afr[c] + Afr[c].T))[0]) for c in range(self.C - 1)),
        )
        if ev_f >= 1e-10:
            lam_b = 0.0
        else:
            lo_l, hi_l = 0.0, 1.0
            for _ in range(40):
                mid = 0.5 * (lo_l + hi_l)
                B0 = (1.0 - mid) * Af0 + mid * Mi0
                m_ev = float(np.linalg.eigvalsh(0.5 * (B0 + B0.T))[0])
                if m_ev >= 1e-10:
                    for c in range(self.C - 1):
                        Bc = (1.0 - mid) * Afr[c] + mid * Mir[c]
                        m_ev = min(m_ev, float(np.linalg.eigvalsh(0.5 * (Bc + Bc.T))[0]))
                        if m_ev < 1e-10:
                            break
                if m_ev >= 1e-10:
                    hi_l = mid
                else:
                    lo_l = mid
            lam_b = hi_l
        y_cert = (1.0 - lam_b) * yf + lam_b * y_int
        Ac0, Acr = self.forward_A(y_cert, add_C0=True)
        min_eig_cert = min(
            float(np.linalg.eigvalsh(0.5 * (Ac0 + Ac0.T))[0]),
            min(float(np.linalg.eigvalsh(0.5 * (Acr[c] + Acr[c].T))[0]) for c in range(self.C - 1)),
        )
        assert min_eig_cert >= 0.0 and float(np.min(y_cert)) >= 0.0
        primal_lb = float(self.N * y_cert[self.oid_1])

        # Exact Hamming-weight dual decomposition!
        Z0_best, Zr_best = best_Z
        # Normalize Z so that denom = (-AZ[oid_1] - pos_viol) == N (then Z0[0,0] == best_ub!)
        AZ_full = self.adjoint_A(Z0_best, Zr_best)
        denom_raw = -float(AZ_full[self.oid_1]) - float(np.sum(np.maximum(0.0, AZ_full[1:])))
        scale_z = float(self.N) / denom_raw
        Z0_n = Z0_best * scale_z
        Zr_n = Zr_best * scale_z
        AZ_n = AZ_full * scale_z
        assert abs(float(Z0_n[0, 0]) - best_ub) < 1e-6

        decomp = self.decompose_dual_by_wt(Z0_n, Zr_n, AZ_n)
        primal_anat = self.extract_primal_orbit_anatomy(y_cert)

        return {
            "p": self.p,
            "d": self.d,
            "N": self.N,
            "K": self.K,
            "C": self.C,
            "n_vars": self.n_vars,
            "n_orb_2": self.n_orb_2,
            "n_orb_3": self.n_orb_3,
            "n_orb_4": self.n_orb_4,
            "working_set_mib": self.working_set_mib,
            "setup_s": self.setup_s,
            "solve_s": round(time.perf_counter() - t0, 3),
            "iters": it_done,
            "max_imag_err": self.max_imag_err,
            "parseval_err": self.parseval_err,
            "adjoint_err": self.adjoint_err,
            "primal_lb_cert": round(primal_lb, 6),
            "primal_root": round(primal_lb ** (1.0 / self.d), 6),
            "primal_min_eig": float(min_eig_cert),
            "dual_ub_cert": round(best_ub, 6),
            "dual_root": round(best_ub ** (1.0 / self.d), 6),
            "dual_min_eig_Z": float(best_z_min_ev * scale_z),
            "dual_pos_viol_scaled": round(float(best_pos_viol * scale_z), 6),
            "dual_decomposition": decomp,
            "primal_orbit_anatomy": primal_anat,
            "_Z_norm": (Z0_n, Zr_n),
            "_y_cert": y_cert,
        }

    def decompose_dual_by_wt(
        self, Z0: np.ndarray, Zr: np.ndarray, AZ_full: np.ndarray
    ) -> Dict[str, Any]:
        """Exact additive decomposition of Z by Hamming weight wt = 0..d & per chi orbit."""
        tot_tr = float(self.mult_c[0] * np.trace(Z0)) + float(
            sum(self.mult_c[c + 1] * np.trace(Zr[c]) for c in range(self.C - 1))
        )
        tot_frob2 = float(self.mult_c[0] * np.sum(Z0 * Z0)) + float(
            sum(self.mult_c[c + 1] * np.sum(Zr[c] * Zr[c]) for c in range(self.C - 1))
        )
        tot_neg_c1 = -float(AZ_full[self.oid_1])

        by_wt: Dict[str, Any] = {}
        for w in range(self.d + 1):
            msk = (self.chi_wt == w)
            AZ_w = self.adjoint_A(Z0, Zr, chi_mask=msk)
            tr_w = 0.0
            frob2_w = 0.0
            m1_tr_w = 0.0
            b0_frob2_w = 0.0
            m4_tr_w = 0.0
            for ci in np.where(msk)[0]:
                mc = float(self.mult_c[ci])
                if ci == 0:
                    tr_w += mc * float(np.trace(Z0))
                    frob2_w += mc * float(np.sum(Z0 * Z0))
                    m1_tr_w += mc * float(Z0[1, 1])
                    b0_frob2_w += 2.0 * mc * float(np.sum(Z0[1, 2:] ** 2))
                    m4_tr_w += mc * float(np.trace(Z0[2:, 2:]))
                else:
                    Zc = Zr[ci - 1]
                    tr_w += mc * float(np.trace(Zc))
                    frob2_w += mc * float(np.sum(Zc * Zc))
                    m1_tr_w += mc * float(Zc[0, 0])
                    b0_frob2_w += 2.0 * mc * float(np.sum(Zc[0, 1:] ** 2))
                    m4_tr_w += mc * float(np.trace(Zc[1:, 1:]))
            c2_sum = float(np.sum(AZ_w[self.base_oid2 : self.base_oid3]))
            c3_sum = float(np.sum(AZ_w[self.base_oid3 : self.base_oid4]))
            c4_sum = float(np.sum(AZ_w[self.base_oid4 :]))
            by_wt[f"wt_{w}"] = {
                "n_chi_orbits": int(np.sum(msk)),
                "n_chars": int(round(float(np.sum(self.mult_c[msk])))),
                "trace": round(tr_w, 6),
                "trace_share": round(tr_w / max(tot_tr, 1e-15), 6),
                "frob2_share": round(frob2_w / max(tot_frob2, 1e-15), 6),
                "m1_diag_trace": round(m1_tr_w, 6),
                "b0_3pt_frob2": round(b0_frob2_w, 6),
                "m4_4pt_trace": round(m4_tr_w, 6),
                "neg_AZ_oid1": round(-float(AZ_w[self.oid_1]), 6),
                "neg_AZ_oid1_share": round(-float(AZ_w[self.oid_1]) / max(tot_neg_c1, 1e-15), 6),
                "sum_AZ_2pt": round(c2_sum, 6),
                "sum_AZ_3pt": round(c3_sum, 6),
                "sum_AZ_4pt": round(c4_sum, 6),
            }

        # Per-chi-orbit breakdown
        z_lov_val = 2 if self.p == 5 else 3  # Lovasz zero-mode frequency in {2,3} for C5, {3,4} for C7
        per_chi = []
        for ci, ch in enumerate(self.chis):
            mc = float(self.mult_c[ci])
            msk_i = np.zeros(self.C, dtype=bool)
            msk_i[ci] = True
            AZ_i = self.adjoint_A(Z0, Zr, chi_mask=msk_i)
            in_z_lov = any(x == z_lov_val for x in ch)
            if ci == 0:
                Zc = Z0
                m1_z = float(Z0[1, 1])
                b0_n = float(np.linalg.norm(Z0[1, 2:]))
                m4_tr = float(np.trace(Z0[2:, 2:]))
            else:
                Zc = Zr[ci - 1]
                m1_z = float(Zc[0, 0])
                b0_n = float(np.linalg.norm(Zc[0, 1:]))
                m4_tr = float(np.trace(Zc[1:, 1:]))
            ev_c = np.linalg.eigvalsh(0.5 * (Zc + Zc.T))
            eff_rk = int(np.sum(ev_c > 1e-3 * max(float(ev_c[-1]), 1e-12)))
            per_chi.append({
                "chi": list(ch),
                "wt": int(self.chi_wt[ci]),
                "mult": int(round(mc)),
                "in_Z_Lovasz": bool(in_z_lov),
                "trace_weighted": round(mc * float(np.trace(Zc)), 6),
                "trace_share": round(mc * float(np.trace(Zc)) / max(tot_tr, 1e-15), 6),
                "m1_diag_weighted": round(mc * m1_z, 6),
                "b0_3pt_norm_weighted": round(math.sqrt(mc) * b0_n, 6),
                "m4_trace_weighted": round(mc * m4_tr, 6),
                "neg_AZ_oid1": round(-float(AZ_i[self.oid_1]), 6),
                "top3_eigs": [round(float(x), 6) for x in ev_c[-3:][::-1]],
                "eff_rank": eff_rk,
            })

        # Detailed wt <= 1 templates (for Plane 1 cubic L^3 cuts & Plane 2 Phase B!)
        wt_le1_templates = {}
        for ci, ch in enumerate(self.chis):
            if int(self.chi_wt[ci]) > 1:
                continue
            if ci == 0:
                Zc = Z0
                z_b0 = Z0[1, 2:]
                ev, vec = np.linalg.eigh(0.5 * (Z0 + Z0.T))
                off = 2
            else:
                Zc = Zr[ci - 1]
                z_b0 = Zc[0, 1:]
                ev, vec = np.linalg.eigh(0.5 * (Zc + Zc.T))
                off = 1

            # Group 3-pt dual coupling z_b0 by k_ne(u) AND by B_d orbit of u
            by_kne = {}
            for kk in range(1, self.d + 1):
                mk = (self.rep_kne == kk)
                by_kne[f"kne_{kk}"] = {
                    "n_reps": int(np.sum(mk)),
                    "sum_z_b0": round(float(np.sum(z_b0[mk])), 6),
                    "l2_z_b0": round(float(np.linalg.norm(z_b0[mk])), 6),
                    "mean_z_b0": round(float(np.mean(z_b0[mk])), 6) if np.any(mk) else 0.0,
                }
            by_u_orb = {}
            for oid_u in range(self.base_oid2, self.base_oid3):
                mu = (self.oid_2_by_rep == oid_u)
                rep_coord = tuple(int(x) for x in self.coords[int(self.u2_keys[oid_u - self.base_oid2])])
                by_u_orb[str(rep_coord)] = {
                    "k_ne": int(self.k_ne[int(self.u2_keys[oid_u - self.base_oid2])]),
                    "n_reps": int(np.sum(mu)),
                    "mean_z_b0": round(float(np.mean(z_b0[mu])), 6),
                    "l2_z_b0": round(float(np.linalg.norm(z_b0[mu])), 6),
                }

            # Top 3 eigenmodes scalar-vs-pair coupling
            top_modes = []
            for r_i in range(1, 4):
                lam = float(ev[-r_i])
                v = vec[:, -r_i]
                scalar_wt = float(v[off - 1] ** 2)
                pair_wt = float(np.sum(v[off:] ** 2))
                kne_wt = {
                    f"kne_{kk}": round(float(np.sum(v[off:][self.rep_kne == kk] ** 2)), 6)
                    for kk in range(1, self.d + 1)
                }
                top_modes.append({
                    "eigval": round(lam, 6),
                    "empty_wt": round(float(v[0] ** 2), 6) if ci == 0 else 0.0,
                    "scalar_m1_wt": round(scalar_wt, 6),
                    "pair_m4_wt": round(pair_wt, 6),
                    "pair_by_kne": kne_wt,
                })

            wt_le1_templates[str(ch)] = {
                "mult": int(round(float(self.mult_c[ci]))),
                "z_b0_by_kne": by_kne,
                "z_b0_by_u_orbit": by_u_orb,
                "top3_eigenmodes": top_modes,
            }

        # Top active 3-point dual slacks (for Plane 1 cubic L^3 cut extraction!)
        # Note: in optimal dual, AZ_full[v] <= 0 so dual slack is s_v = -AZ_full[v] >= 0
        s3_full = -AZ_full[self.base_oid3 : self.base_oid4]
        AZ_wt_le1 = self.adjoint_A(Z0, Zr, chi_mask=(self.chi_wt <= 1))
        s3_wtle1 = -AZ_wt_le1[self.base_oid3 : self.base_oid4]
        top3_idx = np.argsort(-np.abs(s3_full))[:15]
        top_3pt_slacks = []
        for idx3 in top3_idx:
            k3 = int(self.u3_keys[idx3])
            v1 = int((k3 >> 9) & 511)
            v2 = int(k3 & 511)
            c1 = tuple(int(x) for x in self.coords[v1])
            c2 = tuple(int(x) for x in self.coords[v2])
            top_3pt_slacks.append({
                "oid": int(self.base_oid3 + idx3),
                "rep_triple": [[0] * self.d, list(c1), list(c2)],
                "k_ne_edges": [int(self.k_ne[v1]), int(self.k_ne[v2]), int(self.k_ne[int(self.sub[v2, v1])])],
                "dual_slack_full": round(float(s3_full[idx3]), 6),
                "dual_slack_wt_le1": round(float(s3_wtle1[idx3]), 6),
            })

        # Also record ALL 2-pt dual slacks
        slacks_2pt = {}
        s2_full = -AZ_full[self.base_oid2 : self.base_oid3]
        s2_wtle1 = -AZ_wt_le1[self.base_oid2 : self.base_oid3]
        for idx2 in range(self.n_orb_2):
            v1 = int(self.u2_keys[idx2])
            c1 = tuple(int(x) for x in self.coords[v1])
            slacks_2pt[str(c1)] = {
                "k_ne": int(self.k_ne[v1]),
                "dual_slack_full": round(float(s2_full[idx2]), 6),
                "dual_slack_wt_le1": round(float(s2_wtle1[idx2]), 6),
            }

        # Check dual slack of Z^{(wt<=1)} vs full Z on the Lovasz product moment vector!
        y_lov_unit = self.build_s37e_y(1.0)
        A0_l, Ar_l = self.forward_A(y_lov_unit, add_C0=True)
        ip_lov_by_wt = {}
        for w in range(self.d + 1):
            val_w = 0.0
            for ci in np.where(self.chi_wt == w)[0]:
                mc = float(self.mult_c[ci])
                if ci == 0:
                    val_w += mc * float(np.sum(Z0 * A0_l))
                else:
                    val_w += mc * float(np.sum(Zr[ci - 1] * Ar_l[ci - 1]))
            ip_lov_by_wt[f"wt_{w}"] = round(val_w, 6)

        return {
            "total_dual_trace": round(tot_tr, 6),
            "total_neg_AZ_oid1": round(tot_neg_c1, 6),
            "by_hamming_weight": by_wt,
            "per_chi_orbit": per_chi,
            "wt_le1_templates": wt_le1_templates,
            "slacks_2pt": slacks_2pt,
            "top15_3pt_dual_slacks": top_3pt_slacks,
            "inner_prod_with_lovasz_y_by_wt": ip_lov_by_wt,
        }

    def extract_primal_orbit_anatomy(self, y: np.ndarray) -> Dict[str, Any]:
        """Measure selective axis-crush vs mixed-boost ratios y_2*(u) / y_2^{Lov}(u) and 3-pt departure."""
        th = TH5 if self.p == 5 else TH7
        a1 = A5 if self.p == 5 else A7
        y1 = float(y[self.oid_1])
        a_full = np.ones(self.N, dtype=float)
        for k in range(self.d):
            a_full *= a1[self.coords[:, k]]
        # Scaled Lovasz 2-pt matching the same y_1: y2^{Lov}(u) = y_1 * (y_1_lov_ratio) -> use y_1 * (th^d/N)*(1 - a_full(u))
        c_lov = (th ** self.d) / float(self.N)
        y2_ratios = {}
        for idx2 in range(self.n_orb_2):
            v1 = int(self.u2_keys[idx2])
            c1 = tuple(int(x) for x in self.coords[v1])
            y2_v = float(y[self.base_oid2 + idx2])
            y2_lov = y1 * c_lov * float(1.0 - a_full[v1])
            y2_ratios[str(c1)] = {
                "k_ne": int(self.k_ne[v1]),
                "is_pure_axis": bool(sum(1 for x in c1 if x != 0) == 1),
                "y2_opt": round(y2_v, 7),
                "y2_ratio_to_lov": round(y2_v / max(y2_lov, 1e-15), 5),
            }
        # Measure departure of y_3*(0,u,v) from pairwise product y_2*(u)*y_2*(v)*y_2*(v-u) / y_1^2
        ratios_3 = []
        for idx3 in range(self.n_orb_3):
            k3 = int(self.u3_keys[idx3])
            v1 = int((k3 >> 9) & 511)
            v2 = int(k3 & 511)
            v12 = int(self.sub[v2, v1])
            y3_v = float(y[self.base_oid3 + idx3])
            y3_prod = float(y[self.grid2[v1]] * y[self.grid2[v2]] * y[self.grid2[v12]]) / max(y1 * y1, 1e-15)
            if y3_prod > 1e-9:
                ratios_3.append(y3_v / y3_prod)
        r3_arr = np.array(ratios_3, dtype=float)
        return {
            "y1_opt": round(y1, 7),
            "y2_by_orbit": y2_ratios,
            "y3_over_y2_pairwise_prod_stats": {
                "count": int(len(r3_arr)),
                "min": round(float(np.min(r3_arr)), 5),
                "median": round(float(np.median(r3_arr)), 5),
                "max": round(float(np.max(r3_arr)), 5),
                "frac_above_1p5": round(float(np.mean(r3_arr > 1.5)), 5),
                "frac_below_0p5": round(float(np.mean(r3_arr < 0.5)), 5),
            },
        }

    def verify_dual_on_indep_set(
        self, Z0: np.ndarray, Zr: np.ndarray, words: np.ndarray
    ) -> Dict[str, Any]:
        """Zero-solver-trust evaluation of dual Z on exact binary indicator f = 1_I of an independent set."""
        p, d, N = self.p, self.d, self.N
        strides = np.array([p ** (d - 1 - k) for k in range(d)], dtype=np.int32)
        idx_w = (words @ strides).astype(np.int32)
        assert len(np.unique(idx_w)) == len(words)
        # Zero-float edge check
        for a in range(len(idx_w)):
            for b in range(a + 1, len(idx_w)):
                assert not bool(self.is_edge[self.sub[idx_w[a], idx_w[b]]]), "Witness has an edge!"

        f = np.zeros(N, dtype=np.float64)
        f[idx_w] = 1.0
        # Build exact empirical moment matrix M_2(chi; f) for every chi orbit!
        # Since I may not be B_d-invariant, average M_2(g*chi; f) over g in B_d or compute directly over all N chars!
        # Here compute over ALL N characters (grouped by chi orbit) and compare with Z_c!
        f_hat = np.fft.fftn(f.reshape((p,) * d)).ravel()
        # Pair indicator g_u(x) = f(x) * f(x + u) for each rep u in reps
        g_hat = np.empty((self.K, N), dtype=np.complex128)
        for ui, r_id in enumerate(self.reps):
            f_shift = f[self.add[:, r_id]]
            g_hat[ui] = np.fft.fftn((f * f_shift).reshape((p,) * d)).ravel()

        chi_to_cid = {ch: ci for ci, ch in enumerate(self.chis)}
        ip_by_wt = {w: 0.0 for w in range(d + 1)}
        # For each character ch_id in 0..N-1, map to canonical orbit ci via a B_d element g
        # Even simpler: average f's empirical orbit moments y_emp over G = Z_p^d \rtimes B_d,
        # which has EXACTLY the same inner product <Z, M_2(y_emp)>_W as summing over all N characters!
        # Let's compute y_emp directly from the indicator f and check BOTH ways on DC + wt_by_wt!
        # Direct character evaluation for each canonical chi (note: for B_d-invariant Z, <Z, avg_{g in B_d} M_2(g*f)> == <Z, M_2(y_emp)>)
        y_emp = np.zeros(self.n_vars, dtype=np.float64)
        y_emp[self.oid_1] = float(len(idx_w)) / float(N)
        # Count empirical pairs, triples, 4-tuples in I (fast: |I| <= 33)
        m_I = len(idx_w)
        # 2-pt counts
        c2_cnt = np.zeros(self.n_orb_2, dtype=np.float64)
        for a in range(m_I):
            for b in range(m_I):
                if a != b:
                    o2 = int(self.grid2[self.sub[idx_w[b], idx_w[a]]])
                    c2_cnt[o2 - self.base_oid2] += 1.0
        # Normalize by orbit size in Z_p^d (number of ordered pairs (0, x) in orbit * N)
        orb2_sz = np.bincount(self.g2_oids[self.g2_valid != 0] - self.base_oid2, minlength=self.n_orb_2)
        y_emp[self.base_oid2 : self.base_oid3] = c2_cnt / (float(N) * orb2_sz)

        # Direct evaluation of <Z, M_2(y_emp)> via exact G-symmetrization of f's 3-pt and 4-pt moments:
        # Actually, compute exact <Z_c, (1/|B_d|) sum_{g in B_d} M_2(chi; g.f)> directly via FFT!
        # Since (g.f)(x) = f(g^{-1} x), sum_{g} <Z_c, M_2(chi; g.f)> = (1/|B_d|) sum_{chi' in orbit(chi)} ...
        # Wait: Z_c is NOT B_d-invariant on individual chi' unless transformed by g! So computing y_emp
        # directly by exact orbit counts of 3-sets & 4-sets in I (only C(33,4)=40,920 4-sets!) is 100% exact & < 0.05s!
        # Build lookup from canonical key -> oid for 3-sets and 4-sets
        k3_map = {int(k): self.base_oid3 + i for i, k in enumerate(self.u3_keys)}
        k4_map = {int(k): self.base_oid4 + i for i, k in enumerate(self.u4_keys)}

        # Compute orbit sizes (number of unordered m-subsets of Z_p^d in each orbit)
        # Note: from D_diag or directly from g3_o / p4_o counts? Even simpler:
        # For each unordered 3-set in I, find its canonical orbit key directly!
        def canon_one_set(pts_tuple: Tuple[int, ...]) -> int:
            m_l = len(pts_tuple)
            best = 1 << 62
            for a_i in range(m_l):
                anc = pts_tuple[a_i]
                sh = [int(self.sub[q, anc]) for q in pts_tuple if q != anc]
                sh_cols = self.bd_mat[:, sh]  # (n_bd, m_l - 1)
                sh_cols.sort(axis=1)
                if m_l == 3:
                    codes = (sh_cols[:, 0].astype(np.int64) << 9) | sh_cols[:, 1].astype(np.int64)
                else:
                    codes = (
                        (sh_cols[:, 0].astype(np.int64) << 18)
                        | (sh_cols[:, 1].astype(np.int64) << 9)
                        | sh_cols[:, 2].astype(np.int64)
                    )
                mn = int(np.min(codes))
                if mn < best:
                    best = mn
            return best

        # Count orbit sizes of 3-sets and 4-sets containing 0:
        # Actually, for ANY orbit o of m-sets, number of UNORDERED m-sets in Z_p^d belonging to o is:
        #   (# of ordered (bi, t) hitting o in g3_o) / ... wait: let's compute exact |G| / |Stab(S)|!
        def orbit_size_unordered(pts_tuple: Tuple[int, ...]) -> int:
            # Count distinct unordered sets {g(s) + shift} = N * (# distinct B_d images containing 0) / m
            seen_s = set()
            m_l = len(pts_tuple)
            for a_i in range(m_l):
                anc = pts_tuple[a_i]
                sh = [int(self.sub[q, anc]) for q in pts_tuple]
                for g in range(self.n_bd):
                    seen_s.add(tuple(sorted(int(self.bd_mat[g, q]) for q in sh)))
            return (N * len(seen_s)) // m_l

        # 3-sets in I (at most C(33,3) = 5,456)
        c3_cnt = np.zeros(self.n_orb_3, dtype=np.float64)
        for a, b, c in itertools.combinations(idx_w.tolist(), 3):
            ck = canon_one_set((a, b, c))
            c3_cnt[k3_map[ck] - self.base_oid3] += 1.0
        for i3 in np.where(c3_cnt > 0)[0]:
            k3 = int(self.u3_keys[i3])
            osz = orbit_size_unordered((0, (k3 >> 9) & 511, k3 & 511))
            y_emp[self.base_oid3 + i3] = c3_cnt[i3] / float(osz)

        # 4-sets in I (at most C(33,4) = 40,920 -> vectorized batch!)
        if m_I >= 4:
            comb4 = np.array(list(itertools.combinations(idx_w.tolist(), 4)), dtype=np.int32)
            # Vectorized canonicalization over 4 anchors
            best4 = np.full(len(comb4), np.iinfo(np.int64).max, dtype=np.int64)
            for a_i in range(4):
                anc = comb4[:, a_i]
                ks = [k for k in range(4) if k != a_i]
                s1 = self.sub[comb4[:, ks[0]], anc]
                s2 = self.sub[comb4[:, ks[1]], anc]
                s3 = self.sub[comb4[:, ks[2]], anc]
                for g in range(self.n_bd):
                    v1 = self.bd_mat[g, s1].astype(np.int64)
                    v2 = self.bd_mat[g, s2].astype(np.int64)
                    v3 = self.bd_mat[g, s3].astype(np.int64)
                    x1, x2, x3 = sort3_cols(v1, v2, v3)
                    best4 = np.minimum(best4, (x1 << 18) | (x2 << 9) | x3)
            u_hit, u_cnt = np.unique(best4, return_counts=True)
            for uk, uc in zip(u_hit.tolist(), u_cnt.tolist()):
                oid4 = k4_map[int(uk)]
                osz = orbit_size_unordered((0, (int(uk) >> 18) & 511, (int(uk) >> 9) & 511, int(uk) & 511))
                y_emp[oid4] = float(uc) / float(osz)

        # Independently verify M_2(y_emp) >= 0!
        M0_e, Mr_e = self.forward_A(y_emp, add_C0=True)
        min_ev_e = min(
            float(np.linalg.eigvalsh(0.5 * (M0_e + M0_e.T))[0]),
            min(float(np.linalg.eigvalsh(0.5 * (Mr_e[c] + Mr_e[c].T))[0]) for c in range(self.C - 1)),
        )
        assert min_ev_e >= -1e-9, f"Empirical IS moment matrix not PSD! {min_ev_e}"

        # Compute exact <Z, M_2(y_emp)> by Hamming weight!
        for w in range(d + 1):
            val_w = 0.0
            for ci in np.where(self.chi_wt == w)[0]:
                mc = float(self.mult_c[ci])
                if ci == 0:
                    val_w += mc * float(np.sum(Z0 * M0_e))
                else:
                    val_w += mc * float(np.sum(Zr[ci - 1] * Mr_e[ci - 1]))
            ip_by_wt[w] = round(val_w, 6)
        tot_ip = sum(ip_by_wt.values())
        assert tot_ip >= -1e-7
        return {
            "indep_set_size": int(m_I),
            "emp_M2_min_eig": float(min_ev_e),
            "total_dual_eval": round(tot_ip, 6),
            "dual_eval_by_wt": {f"wt_{w}": ip_by_wt[w] for w in range(d + 1)},
            "dual_ub_minus_I": round(float(Z0[0, 0]) - float(m_I), 6),
        }


# ---------------------------------------------------------------------------
# MODULE 2: Concrete Witness Builders for Zero-Trust Dual Verification
# ---------------------------------------------------------------------------

def build_i3_33_c7() -> np.ndarray:
    """Exact maximum independent set of C_7^3 of size 33 (Baumert et al. 1971, zero-float 0-edge verified)."""
    pts = np.array([
        [0, 2, 6], [0, 3, 1], [0, 6, 2], [0, 6, 4], [1, 0, 0], [1, 1, 2], [1, 1, 4], [1, 3, 4],
        [1, 4, 6], [2, 2, 0], [2, 3, 2], [2, 5, 1], [2, 5, 3], [2, 6, 5], [3, 0, 1], [3, 0, 3],
        [3, 1, 5], [3, 3, 5], [4, 2, 1], [4, 2, 3], [4, 4, 0], [4, 4, 2], [4, 5, 4], [4, 6, 6],
        [5, 0, 4], [5, 2, 6], [5, 6, 2], [6, 0, 0], [6, 1, 2], [6, 2, 4], [6, 4, 3], [6, 4, 5],
        [6, 5, 0],
    ], dtype=np.int32)
    diff = np.abs(pts[:, None, :] - pts[None, :, :])
    diff = np.minimum(diff, 7 - diff)
    adj = np.all(diff <= 1, axis=2)
    np.fill_diagonal(adj, False)
    assert not np.any(adj) and len(pts) == 33
    return pts


def build_i3_10_c5() -> np.ndarray:
    """Exact maximum independent set of C_5^3 of size 10 (two shifted copies of C_5^2(5))."""
    c2 = [(c, (2 * c) % 5) for c in range(5)]
    pts = [[a, b, 0] for (a, b) in c2] + [[(a + 1) % 5, (b + 1) % 5, 2] for (a, b) in c2]
    arr = np.array(pts, dtype=np.int32)
    diff = np.abs(arr[:, None, :] - arr[None, :, :])
    diff = np.minimum(diff, 5 - diff)
    adj = np.all(diff <= 1, axis=2)
    np.fill_diagonal(adj, False)
    assert not np.any(adj) and len(arr) == 10
    return arr


def build_i2_5_c5() -> np.ndarray:
    return np.array([(c, (2 * c) % 5) for c in range(5)], dtype=np.int32)


def build_i2_10_c7() -> np.ndarray:
    for u in range(1, 10):
        pts = np.array([((7 * k) // 10, (7 * ((u * k) % 10)) // 10) for k in range(10)], dtype=np.int32)
        diff = np.abs(pts[:, None, :] - pts[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        adj = np.all(diff <= 1, axis=2)
        np.fill_diagonal(adj, False)
        if not np.any(adj):
            return pts
    raise RuntimeError("Could not find 10-point IS in C_7^2")


# ---------------------------------------------------------------------------
# MODULE 3: Non-Product S_3-Triangle Kernels, Fano 7-Triangle Bispectrum, &
#           Exact d = 1, 2, 3 Block-Product Cauchy-Schwarz + PSD-QP Thresholds
# ---------------------------------------------------------------------------

def run_s3_triangle_and_fano_module() -> Dict[str, Any]:
    """
    1. Exact 7-triangle C_7 independent-set design {a, a+2, a+4} (orbit (2,2,3)) vs
       Fano plane PG(2,2) {a, a+1, a+3} (orbit (1,2,3)): exact intersection profiles and
       complex 7x7 Fourier bispectra (for coordination with Plane 4 H_Fano & Plane 1 L^3 cuts!).
    2. Exact 1D S_3-symmetric 8-orbit W_3 >= 0 LMI controlling ALL 4 inclusion-exclusion terms
       (unmasked, E_t, E_{t-u}, E_{both}) via S19-3 2p x 2p real-block lifting & true complex SVD,
       sweeping Fano-triangle weight w_{(2,2,3)}.
    3. Exact d = 1, 2, 3 block-product Cauchy-Schwarz sequence B_CS(d) AND exact PSD-constrained
       B_d-orbit QP test (checking whether PSD-compatible g_d breaks < 1 at d = 2 or d = 3!).
    """
    t0 = time.perf_counter()

    # 3A. 7 independent triangles T_a = {a, a+2, a+4} vs PG(2,2) lines L_a = {a, a+1, a+3}
    c7_tris = [{a, (a + 2) % 7, (a + 4) % 7} for a in range(7)]
    pg22_lines = [{a, (a + 1) % 7, (a + 3) % 7} for a in range(7)]
    c7_inter_hist = [len(c7_tris[0] & c7_tris[b]) for b in range(7)]
    pg22_inter_hist = [len(pg22_lines[0] & pg22_lines[b]) for b in range(7)]
    assert sorted(pg22_inter_hist[1:]) == [1] * 6
    assert sorted(c7_inter_hist[1:]) == [0, 0, 1, 1, 2, 2]

    # Build 7x7 indicator matrices anchored at 0: T(u, t) = 1 iff {0, u, t} is in family (all 3 distinct)
    W_c7_tri = np.zeros((7, 7), dtype=float)
    W_pg22 = np.zeros((7, 7), dtype=float)
    for tri in c7_tris:
        if 0 in tri:
            rem = [x for x in tri if x != 0]
            W_c7_tri[rem[0], rem[1]] = 1.0
            W_c7_tri[rem[1], rem[0]] = 1.0
    for ln in pg22_lines:
        if 0 in ln:
            rem = [x for x in ln if x != 0]
            W_pg22[rem[0], rem[1]] = 1.0
            W_pg22[rem[1], rem[0]] = 1.0
    assert int(np.sum(W_c7_tri)) == 6 and int(np.sum(W_pg22)) == 6

    # Exact complex 2D FFT bispectra (7x7) for both 7-triangle families + Lovasz product + CS product
    B_c7_tri = np.fft.fft2(W_c7_tri)
    B_pg22 = np.fft.fft2(W_pg22)
    # Symmetrized bispectrum norms across (c1, c2) in {0..3}^2
    bispec_compare = {}
    for c1 in range(4):
        for c2 in range(c1, 4):
            bispec_compare[f"({c1},{c2})"] = {
                "c7_indep_tri_abs": round(float(abs(B_c7_tri[c1, c2])), 6),
                "c7_indep_tri_re": round(float(B_c7_tri[c1, c2].real), 6),
                "c7_indep_tri_im": round(float(B_c7_tri[c1, c2].imag), 6),
                "pg22_fano_abs": round(float(abs(B_pg22[c1, c2])), 6),
                "pg22_fano_re": round(float(B_pg22[c1, c2].real), 6),
                "pg22_fano_im": round(float(B_pg22[c1, c2].imag), 6),
            }

    # 3B. Exact 1D S_3 x D_7 8-orbit W_3 >= 0 LMI controlling ALL 4 inclusion-exclusion terms
    # (unmasked, E_t, E_{t-u}, E_{both}) via S19-3 exact real-imag stacking / complex SVD!
    orb3: Dict[Tuple[int, int, int], int] = {}
    idx3 = np.zeros((7, 7), dtype=int)
    for u in range(7):
        for t in range(7):
            d1 = min(u, 7 - u)
            d2 = min(t, 7 - t)
            d3 = min((t - u) % 7, (u - t) % 7)
            key = tuple(sorted((d1, d2, d3)))
            if key not in orb3:
                orb3[key] = len(orb3)
            idx3[u, t] = orb3[key]
    n_o3 = len(orb3)
    assert n_o3 == 8
    orb3_keys = list(orb3.keys())

    ect7 = [np.exp(-2j * math.pi * c * np.arange(7) / 7.0) for c in range(4)]
    ph3_1d = [np.exp(2j * math.pi * c * 4 * np.arange(7) / 7.0) for c in range(4)]
    E_m1 = E7[None, :]
    E_m2 = np.array([[E7[(t - u) % 7] for t in range(7)] for u in range(7)], dtype=float)
    E_m12 = E_m1 * E_m2
    masks_all4 = [
        ("unmasked", np.ones((7, 7), dtype=float)),
        ("E_t", E_m1),
        ("E_tu", E_m2),
        ("E_both", E_m12),
    ]

    # Compare 1D W_3 models on ALL 4 masks (S19-3 exact complex vector norms & spectral norms):
    #   (i) Lovasz product W_3 = A7(u)*A7(t)*A7(t-u)
    #   (ii) CS product W_3 = g_CS(u)*g_CS(t)*g_CS(t-u)
    #   (iii) Fano-triangle-weighted S_3 non-product LMI (minimizing max_{all 4 masks, c} ||r_7^{3/2} b_0||_2
    #         subject to exact edge-triangle pinning W_3(0,0,0)=W_3(0,1,1)=W_3(1,1,2)=1 & DC linear cancellation!)
    #   (iv) Sweep over Fano-triangle weight w_{(2,2,3)} in [0.0, 0.05, 0.25, 0.5, 1.0, 2.0, free]
    g_cs_val = (7.0 / TH7 - 3.0) / 4.0
    g_cs_7 = np.array([1.0, 1.0, g_cs_val, g_cs_val, g_cs_val, g_cs_val, 1.0], dtype=float)
    u7_g, t7_g = np.meshgrid(np.arange(7), np.arange(7), indexing="ij")
    W3_lov_mat = A7[u7_g] * A7[t7_g] * A7[(t7_g - u7_g) % 7]
    W3_cs_mat = g_cs_7[u7_g] * g_cs_7[t7_g] * g_cs_7[(t7_g - u7_g) % 7]

    def eval_w3_all4(W_mat: np.ndarray) -> Dict[str, Any]:
        out_m = {}
        for m_nm, m_arr in masks_all4:
            u0_sq_max = 0.0
            l2_sq_max = 0.0
            c0_u0_sq = 0.0
            c0_l2_sq = 0.0
            for c in range(4):
                v_c = (((W_mat * m_arr) @ ect7[c]) * ph3_1d[c]) * (R7 ** 1.5)
                u0_sq = float(abs(v_c[0]) ** 2)
                l2_sq = float(np.sum(np.abs(v_c) ** 2))
                u0_sq_max = max(u0_sq_max, u0_sq)
                l2_sq_max = max(l2_sq_max, l2_sq)
                if c == 0:
                    c0_u0_sq = u0_sq
                    c0_l2_sq = l2_sq
            out_m[m_nm] = {
                "c0_u0_sq": round(c0_u0_sq, 6),
                "c0_l2_sq": round(c0_l2_sq, 6),
                "max_c_u0_sq": round(u0_sq_max, 6),
                "max_c_l2_sq": round(l2_sq_max, 6),
            }
        # Also evaluate actual combined (1 - E_t)(1 - E_{t-u}) strict-3pt b_0 vector norm!
        M_strict = (1.0 - E_m1) * (1.0 - E_m2)
        strict_norms = {}
        for c in range(4):
            v_s = (((W_mat * M_strict) @ ect7[c]) * ph3_1d[c]) * (R7 ** 1.5)
            strict_norms[f"c_{c}"] = round(float(np.sum(np.abs(v_s) ** 2)), 6)
        out_m["strict_3pt_combined_l2_sq"] = strict_norms
        return out_m

    w3_all4_benchmarks = {
        "Lovasz_prod": eval_w3_all4(W3_lov_mat),
        "CS_prod": eval_w3_all4(W3_cs_mat),
    }

    # Exact S_3 non-product LMI sweeping Fano-triangle weight w_{(2,2,3)}!
    # Regime 1 (signed edge-masking cumulant W_3): W_3(0,0,0)=W_3(0,1,1)=W_3(1,1,2)=1,
    #   r_7 * sum_t W_3(0,0,t) == 1, plus induced y_3 >= 0 on valid 1D independent triangle (2,2,3):
    #   1 - 2*A7[2] - A7[3] + A7[2]^2 + 2*A7[2]*A7[3] - w_{(2,2,3)} >= 0!
    # Regime 2 (nonnegative moment W_3 >= 0): row-0 pinned to X_7 (W_3(0,1,1)=0) or zero-mode vanishing!
    y3_tri_ub = float(1.0 - 2.0 * A7[2] - A7[3] + A7[2] * A7[2] + 2.0 * A7[2] * A7[3])
    fano_sweep = []
    for mode_nm, kind, w_tri_pin in [
        ("cumulant_signed_tri_0", "cumulant", 0.0),
        ("cumulant_signed_tri_lov", "cumulant", float(A7[2] * A7[2] * A7[3])),
        ("cumulant_signed_tri_free", "cumulant", None),
        ("moment_X7_nonneg_tri_0", "moment_X7", 0.0),
        ("moment_X7_nonneg_tri_X23", "moment_X7", float(X7[2] * X7[3])),
        ("moment_X7_nonneg_tri_free", "moment_X7", None),
        ("moment_free_zm_nonneg", "moment_zm", None),
    ]:
        wv = cp.Variable(n_o3, nonneg=(kind != "cumulant"))
        t_all = cp.Variable(nonneg=True)
        cons = []
        if kind == "cumulant":
            cons.append(wv[orb3[(0, 0, 0)]] == 1.0)
            cons.append(wv[orb3[(0, 1, 1)]] == 1.0)
            cons.append(wv[orb3[(1, 1, 2)]] == 1.0)
            row0_sum = np.array([float(np.sum(idx3[0, :] == oi)) for oi in range(n_o3)])
            cons.append(R7 * (row0_sum @ wv) == 1.0)
            # Induced 1D 3-IS nonnegativity on (2,2,3)
            cons.append(wv[orb3[(2, 2, 3)]] <= y3_tri_ub)
            if w_tri_pin is not None:
                cons.append(wv[orb3[(2, 2, 3)]] == float(w_tri_pin))
        elif kind == "moment_X7":
            for dv in (0, 1, 2, 3):
                cons.append(wv[orb3[(0, dv, dv)]] == float(X7[dv]))
            if w_tri_pin is not None:
                cons.append(wv[orb3[(2, 2, 3)]] == float(w_tri_pin))
        else:
            row0_c = [np.array([float(np.sum(((idx3[0, :] == oi) * ect7[c]).real)) for oi in range(n_o3)]) for c in range(4)]
            cons.append(R7 * (row0_c[0] @ wv) == 1.0)
            cons.append(row0_c[1] @ wv == 0.0)
            cons.append(row0_c[2] @ wv == 0.0)
            cons.append(wv[orb3[(2, 2, 3)]] >= 0.05)

        for m_nm, m_arr in masks_all4:
            for c in range(4):
                A_cpx = np.zeros((7, n_o3), dtype=np.complex128)
                for oi in range(n_o3):
                    A_cpx[:, oi] = (((idx3 == oi).astype(float) * m_arr) @ ect7[c]) * ph3_1d[c]
                A_real = np.vstack([A_cpx.real, A_cpx.imag]) * (R7 ** 1.5)
                cons.append(cp.norm2(A_real @ wv) <= t_all)
        prob = cp.Problem(cp.Minimize(t_all), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-7)
        assert prob.status == cp.OPTIMAL, f"S3 LMI failed for {mode_nm}: {prob.status}"
        w_opt = np.asarray(wv.value, dtype=float)
        W_m = w_opt[idx3]
        ev4 = eval_w3_all4(W_m)
        Bm = np.fft.fft2(W_m)
        fano_sweep.append({
            "mode": mode_nm,
            "kind": kind,
            "status": prob.status,
            "opt_max_all4_l2_norm": round(float(prob.value), 6),
            "opt_max_all4_l2_sq": round(float(prob.value) ** 2, 6),
            "w_tri_223": round(float(w_opt[orb3[(2, 2, 3)]]), 6),
            "w_orbits": {str(orb3_keys[i]): round(float(w_opt[i]), 5) for i in range(n_o3)},
            "all4_eval": ev4,
            "bispectrum_abs_c0_to_3": [
                [round(float(abs(Bm[c1, c2])), 5) for c2 in range(4)] for c1 in range(4)
            ],
        })

    # Also test chiral D_7-breaking PG(2,2) split of orbit (1,2,3) -> {0,1,3} vs {0,6,4} under S19-3!
    # Enumerate Z_7 x S_3 chiral orbits (splitting (1,2,3) into +chiral PG(2,2) and -chiral)
    chiral_orb: Dict[Tuple[Any, ...], int] = {}
    idx3_ch = np.zeros((7, 7), dtype=int)
    for u in range(7):
        for t in range(7):
            d_key = tuple(sorted((min(u, 7 - u), min(t, 7 - t), min((t - u) % 7, (u - t) % 7))))
            if d_key == (1, 2, 3):
                # Check if {0, u, t} is a cyclic shift of {0, 1, 3} (PG(2,2)) or {0, 6, 4} (anti-PG(2,2))
                s_set = {0, u, t}
                is_pg = any(s_set == ln for ln in pg22_lines)
                ckey = (d_key, 1 if is_pg else -1)
            else:
                ckey = (d_key, 0)
            if ckey not in chiral_orb:
                chiral_orb[ckey] = len(chiral_orb)
            idx3_ch[u, t] = chiral_orb[ckey]
    n_o3_ch = len(chiral_orb)
    assert n_o3_ch == 9
    wv_ch = cp.Variable(n_o3_ch)
    t_ch = cp.Variable(nonneg=True)
    cons_ch = [
        wv_ch[chiral_orb[((0, 0, 0), 0)]] == 1.0,
        wv_ch[chiral_orb[((0, 1, 1), 0)]] == 1.0,
        wv_ch[chiral_orb[((1, 1, 2), 0)]] == 1.0,
        wv_ch[chiral_orb[((2, 2, 3), 0)]] <= y3_tri_ub,
    ]
    r0_ch = np.array([float(np.sum(idx3_ch[0, :] == oi)) for oi in range(n_o3_ch)])
    cons_ch.append(R7 * (r0_ch @ wv_ch) == 1.0)
    # Note: chiral W_3 breaks c <-> -c symmetry, so MUST check ALL c in 0..6 (S19-3!)
    ect7_all = [np.exp(-2j * math.pi * c * np.arange(7) / 7.0) for c in range(7)]
    ph3_all = [np.exp(2j * math.pi * c * 4 * np.arange(7) / 7.0) for c in range(7)]
    for m_nm, m_arr in masks_all4:
        for c in range(7):
            A_cpx = np.zeros((7, n_o3_ch), dtype=np.complex128)
            for oi in range(n_o3_ch):
                A_cpx[:, oi] = (((idx3_ch == oi).astype(float) * m_arr) @ ect7_all[c]) * ph3_all[c]
            A_real = np.vstack([A_cpx.real, A_cpx.imag]) * (R7 ** 1.5)
            cons_ch.append(cp.norm2(A_real @ wv_ch) <= t_ch)
    p_ch = cp.Problem(cp.Minimize(t_ch), cons_ch)
    p_ch.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-7)
    assert p_ch.status == cp.OPTIMAL
    w_ch_opt = np.asarray(wv_ch.value, dtype=float)
    fano_sweep.append({
        "mode": "cumulant_chiral_PG22_all7c",
        "kind": "cumulant_chiral",
        "status": p_ch.status,
        "opt_max_all4_l2_norm": round(float(p_ch.value), 6),
        "opt_max_all4_l2_sq": round(float(p_ch.value) ** 2, 6),
        "w_tri_223": round(float(w_ch_opt[chiral_orb[((2, 2, 3), 0)]]), 6),
        "w_pg22_plus": round(float(w_ch_opt[chiral_orb[((1, 2, 3), 1)]]), 6),
        "w_pg22_minus": round(float(w_ch_opt[chiral_orb[((1, 2, 3), -1)]]), 6),
    })

    # 3C. Exact d = 1, 2, 3, 4 block-product Cauchy-Schwarz sequence B_CS(d) &
    #     exact B_d-orbit PSD-constrained QP for d = 1, 2, 3!
    # Check: B_CS(d) = r_7^{3d} * (3^d + (3^d - r_7^{-d})^2 / (7^d - 3^d))^2
    block_cs_seq = {}
    for dd in (1, 2, 3, 4):
        n_ed = 3 ** dd
        n_ne = (7 ** dd) - n_ed
        g_cs_d = (R7 ** (-dd) - float(n_ed)) / float(n_ne)
        b_cs_d = (R7 ** (3 * dd)) * ((float(n_ed) + ((float(n_ed) - R7 ** (-dd)) ** 2) / float(n_ne)) ** 2)
        b_lov_d = ((R7 ** 3) * (float(np.sum(A7 ** 2)) ** 2)) ** dd
        e_quad_d = ((R7 ** 3) * 9.0) ** dd

        # Solve exact B_d-orbit QP for d <= 3:
        #   min sum_x g(x)^2  s.t. g|_{N[0]} = 1, r_7^d * hat{g}(0) <= 1, AND (mode PSD) r_7^d * hat{g}(chi) <= 1 forall chi != 0!
        qp_psd_base = None
        qp_psd_g_orbits = None
        qp_unconst_err = None
        if dd <= 3:
            coords_d = np.array(list(itertools.product(range(7), repeat=dd)), dtype=np.int32)
            is_n0 = np.all((coords_d == 0) | (coords_d == 1) | (coords_d == 6), axis=1)
            # B_d orbits on Z_7^d
            orb_keys_d = sorted(set(
                tuple(sorted(min(int(x), 7 - int(x)) for x in row)) for row in coords_d
            ))
            orb_map_d = {k: i for i, k in enumerate(orb_keys_d)}
            n_od = len(orb_keys_d)
            v_oid = np.array([
                orb_map_d[tuple(sorted(min(int(x), 7 - int(x)) for x in row))] for row in coords_d
            ], dtype=np.int32)
            orb_sz = np.bincount(v_oid, minlength=n_od).astype(float)
            orb_is_n0 = np.array([all(x <= 1 for x in k) for k in orb_keys_d], dtype=bool)
            # Cosine character matrix C_mat[ci, oi] = sum_{x in orb oi} cos(2pi chi_ci . x / 7)
            chi_d = np.array(orb_keys_d, dtype=np.int32)
            C_mat = np.zeros((n_od, n_od), dtype=float)
            for oi in range(n_od):
                pts_o = coords_d[v_oid == oi]
                C_mat[:, oi] = np.sum(np.cos(2.0 * math.pi * (chi_d @ pts_o.T) / 7.0), axis=1)

            # Check unconstrained CS QP first (must match exact analytical formula b_cs_d to 1e-10!)
            gv = cp.Variable(n_od)
            cons_u = [gv[orb_is_n0] == 1.0, (R7 ** dd) * (C_mat[0] @ gv) <= 1.0]
            p_u = cp.Problem(cp.Minimize(cp.sum(cp.multiply(orb_sz, cp.square(gv)))), cons_u)
            p_u.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
            assert p_u.status == cp.OPTIMAL
            b_qp_u = (R7 ** (3 * dd)) * (float(p_u.value) ** 2)
            qp_unconst_err = abs(b_qp_u - b_cs_d)
            assert qp_unconst_err < 1e-8, (dd, b_qp_u, b_cs_d)

            # Now add exact PSD y_2 constraint: r_7^d * hat{g}(chi) <= 1 for ALL chi != 0!
            # (Equivalently, y_2(x) = r_7^d * (1 - g(x)) has hat{y_2}(chi) = -r_7^d * hat{g}(chi) >= 0?
            #  WAIT: hat{y_2}(chi) = r_7^d * (7^d * delta_{chi,0} - hat{g}(chi))!
            #  For chi != 0: hat{y_2}(chi) >= 0  <==>  hat{g}(chi) <= 0!!
            #  Wait: let's check A_7!! A_7 = 1 - (7/TH7)*(X_7 - e_0) = 1 - (1/r_7)*(X_7 - e_0), so
            #  hat{A_7}(chi) = -(1/r_7)*(hat{X_7}(chi) - 1) = (1/r_7) * (1 - hat{X_7}(chi))!
            #  Since hat{X_7}(chi) >= 0 for ALL chi, we have r_7 * hat{A_7}(chi) = 1 - hat{X_7}(chi) <= 1!!
            #  EXACT!! That matches r_7^d * hat{g}(chi) <= 1 forall chi != 0!! Because y_2(0) = 1 and y_2(x) = r_7^d*(1-g(x)) for x != 0,
            #  so hat{y_2}(chi) = 1 - r_7^d * (hat{g}(chi) - g(0))? Check: sum_{x} y_2(x) e^{-i chi.x} = 1 + r_7^d * sum_{x!=0} (1 - g(x)) e^{-i chi.x}
            #  = 1 + r_7^d * (0 - 1 - (hat{g}(chi) - 1)) = 1 - r_7^d * hat{g}(chi) >= 0 <==> r_7^d * hat{g}(chi) <= 1!!
            #  Let's double check on A_7: at chi = 1, r_7 * hat{A_7}(1) = 1 - hat{X_7}(1) = 1 - 0 = 1.0 EXACTLY!)
            # Verify formula on A_7 for d=1:
            if dd == 1:
                a7_orb = np.array([A7[k[0]] for k in orb_keys_d])
                chk_psd = R7 * (C_mat @ a7_orb)
                assert float(np.max(chk_psd[1:])) <= 1.0 + 1e-11 and abs(chk_psd[0] - 1.0) < 1e-11

            gv2 = cp.Variable(n_od)
            cons_p = [
                gv2[orb_is_n0] == 1.0,
                (R7 ** dd) * (C_mat[0] @ gv2) <= 1.0,
                (R7 ** dd) * (C_mat[1:] @ gv2) <= 1.0,
            ]
            p_p = cp.Problem(cp.Minimize(cp.sum(cp.multiply(orb_sz, cp.square(gv2)))), cons_p)
            p_p.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
            assert p_p.status == cp.OPTIMAL
            qp_psd_base = (R7 ** (3 * dd)) * (float(p_p.value) ** 2)
            g_psd_v = np.asarray(gv2.value, dtype=float)
            qp_psd_g_orbits = {str(orb_keys_d[i]): round(float(g_psd_v[i]), 6) for i in range(n_od)}

        block_cs_seq[f"d_{dd}"] = {
            "N": 7 ** dd,
            "n_closed_nbr": n_ed,
            "n_nonedges": n_ne,
            "lovasz_prod_base": round(b_lov_d, 6),
            "edge_quad_asymptote": round(e_quad_d, 6),
            "cs_unconstrained_base": round(b_cs_d, 6),
            "cs_g_nonedge_val": round(g_cs_d, 6),
            "cs_breaks_below_1": bool(b_cs_d < 1.0),
            "qp_unconst_err": qp_unconst_err,
            "psd_y2_constrained_base": round(qp_psd_base, 6) if qp_psd_base is not None else None,
            "psd_breaks_below_1": bool(qp_psd_base < 1.0) if qp_psd_base is not None else None,
            "psd_g_orbits": qp_psd_g_orbits,
        }

    return {
        "fano_vs_c7_triangles": {
            "c7_indep_tri_diffs": [2, 2, 3],
            "c7_indep_tri_intersections": c7_inter_hist,
            "pg22_fano_line_diffs": [1, 2, 3],
            "pg22_fano_intersections": pg22_inter_hist,
            "note": (
                "The 7 maximum independent sets {a,a+2,a+4} of C_7 have difference multiset {2,2,3} and "
                "intersection multiset {0,0,1,1,2,2} (cyclic 3-uniform tight-path hypergraph, NOT PG(2,2) "
                "which is {a,a+1,a+3} with all pairwise intersections == 1 and edge diffs +/-1)."
            ),
            "bispectrum_comparison": bispec_compare,
        },
        "s3_1d_all4_benchmarks": w3_all4_benchmarks,
        "s3_1d_fano_lmi_sweep": fano_sweep,
        "block_product_cs_and_psd_qp": block_cs_seq,
        "time_s": round(time.perf_counter() - t0, 3),
    }


def main() -> None:
    t_start = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("=" * 78)
    print("PLANE 2 WAVE 2 PHASE A: Full Las_2^+(C_7^3) Dual Decomp + S_3/Fano Primitives")
    print("=" * 78)

    # 1. Calibration on C_7^2 (exact Clarabel benchmark: 10.008759)
    print("\n[1/4] Calibration: Parseval-ADMM Dual Decomp on C_7^2 (exact ref = 10.008759)...")
    eng_c7_2 = FullLas2ParsevalEngine(p=7, d=2, chunk_pairs=512)
    print(
        f"  C_7^2 setup={eng_c7_2.setup_s:.2f}s | vars={eng_c7_2.n_vars} "
        f"(2pt={eng_c7_2.n_orb_2}, 3pt={eng_c7_2.n_orb_3}, 4pt={eng_c7_2.n_orb_4}), "
        f"ws={eng_c7_2.working_set_mib} MiB | imag={eng_c7_2.max_imag_err:.1e}, "
        f"parseval={eng_c7_2.parseval_err:.1e}"
    )
    res_c7_2 = eng_c7_2.solve_admm_with_dual_decomp(opt_iters=800, rho_init=5.0, feas_iters=120, time_cap_s=8.0, verbose=False)
    i2_10 = build_i2_10_c7()
    res_c7_2["witness_dual_check_I2_10"] = eng_c7_2.verify_dual_on_indep_set(*res_c7_2["_Z_norm"], i2_10)
    print(
        f"  C_7^2 certified: [{res_c7_2['primal_lb_cert']:.6f}, {res_c7_2['dual_ub_cert']:.6f}] "
        f"| wt shares (tr): "
        + ", ".join(
            f"wt{w}={res_c7_2['dual_decomposition']['by_hamming_weight'][f'wt_{w}']['trace_share']:.4f}"
            for w in range(3)
        )
    )

    # 2. Calibration on C_5^3 (exact Clarabel benchmark: 10.433409)
    print("\n[2/4] Calibration: Parseval-ADMM Dual Decomp on C_5^3 (exact ref = 10.433409)...")
    eng_c5_3 = FullLas2ParsevalEngine(p=5, d=3, chunk_pairs=1024)
    print(
        f"  C_5^3 setup={eng_c5_3.setup_s:.2f}s | vars={eng_c5_3.n_vars} "
        f"(2pt={eng_c5_3.n_orb_2}, 3pt={eng_c5_3.n_orb_3}, 4pt={eng_c5_3.n_orb_4}), "
        f"ws={eng_c5_3.working_set_mib} MiB | imag={eng_c5_3.max_imag_err:.1e}, "
        f"parseval={eng_c5_3.parseval_err:.1e}"
    )
    res_c5_3 = eng_c5_3.solve_admm_with_dual_decomp(opt_iters=1000, rho_init=5.0, feas_iters=140, time_cap_s=12.0, verbose=False)
    i3_10_c5 = build_i3_10_c5()
    res_c5_3["witness_dual_check_C5_3_10"] = eng_c5_3.verify_dual_on_indep_set(*res_c5_3["_Z_norm"], i3_10_c5)
    print(
        f"  C_5^3 certified: [{res_c5_3['primal_lb_cert']:.6f}, {res_c5_3['dual_ub_cert']:.6f}] "
        f"| wt shares (tr): "
        + ", ".join(
            f"wt{w}={res_c5_3['dual_decomposition']['by_hamming_weight'][f'wt_{w}']['trace_share']:.4f}"
            for w in range(4)
        )
        + " | (-AZ1 share): "
        + ", ".join(
            f"wt{w}={res_c5_3['dual_decomposition']['by_hamming_weight'][f'wt_{w}']['neg_AZ_oid1_share']:.4f}"
            for w in range(4)
        )
    )

    # 3. PRIMARY: Full Las_2^+(C_7^{\boxtimes 3}) (< 80 MB working set!)
    print("\n[3/4] PRIMARY: Pure-BLAS Parseval-ADMM on FULL Las_2^+(C_7^3) (N=343, K=158, C=20)...")
    eng_c7_3 = FullLas2ParsevalEngine(p=7, d=3, chunk_pairs=2048)
    hwm_s, peak_s = process_mem_mib()
    print(
        f"  C_7^3 setup={eng_c7_3.setup_s:.2f}s | vars={eng_c7_3.n_vars:,} "
        f"(2pt={eng_c7_3.n_orb_2}, 3pt={eng_c7_3.n_orb_3}, 4pt={eng_c7_3.n_orb_4}), "
        f"ws={eng_c7_3.working_set_mib} MiB (RSS HWM={hwm_s:.1f} MiB) | "
        f"imag={eng_c7_3.max_imag_err:.1e}, parseval={eng_c7_3.parseval_err:.1e}, adj={eng_c7_3.adjoint_err:.1e}"
    )
    res_c7_3 = eng_c7_3.solve_admm_with_dual_decomp(
        opt_iters=1600, rho_init=5.0, alpha_relax=1.65, feas_iters=160, time_cap_s=75.0, verbose=True
    )
    i3_33 = build_i3_33_c7()
    res_c7_3["witness_dual_check_I3_33"] = eng_c7_3.verify_dual_on_indep_set(*res_c7_3["_Z_norm"], i3_33)
    dd73 = res_c7_3["dual_decomposition"]
    print(
        f"  C_7^3 CERTIFIED SANDWICH: {res_c7_3['primal_lb_cert']:.6f} <= Las_2^+(C_7^3) <= {res_c7_3['dual_ub_cert']:.6f} "
        f"(root in [{res_c7_3['primal_root']:.6f}, {res_c7_3['dual_root']:.6f}])"
    )
    print("  C_7^3 Exact Dual Decomposition by Hamming Weight:")
    for w in range(4):
        bw = dd73["by_hamming_weight"][f"wt_{w}"]
        print(
            f"    wt={w} ({bw['n_chars']:3d} chars): tr_share={bw['trace_share']:.4f}, "
            f"frob2_share={bw['frob2_share']:.4f}, neg_AZ1_share={bw['neg_AZ_oid1_share']:+.4f}, "
            f"m1_tr={bw['m1_diag_trace']:.3f}, b0_frob2={bw['b0_3pt_frob2']:.3f}, m4_tr={bw['m4_4pt_trace']:.3f}, "
            f"AZ_3pt={bw['sum_AZ_3pt']:+.2f}, AZ_4pt={bw['sum_AZ_4pt']:+.2f}"
        )
    print(
        f"  C_7^3 Dual Check on I3_33 (|I|=33): total_eval={res_c7_3['witness_dual_check_I3_33']['total_dual_eval']:.4f} "
        f"(by_wt={res_c7_3['witness_dual_check_I3_33']['dual_eval_by_wt']})"
    )

    # 4. Non-product S_3-triangle kernels, Fano 7-triangle bispectrum, & d=1..4 CS/PSD-QP thresholds
    print("\n[4/4] Non-Product S_3-Triangle Kernels, Fano 7-Tri Bispectrum, & d=1..4 CS/PSD-QP...")
    res_s3 = run_s3_triangle_and_fano_module()
    for dd in (1, 2, 3, 4):
        row = res_s3["block_product_cs_and_psd_qp"][f"d_{dd}"]
        print(
            f"  Block-product d={dd}: Lov={row['lovasz_prod_base']:.6f} | "
            f"CS_unconst={row['cs_unconstrained_base']:.6f} (<1? {row['cs_breaks_below_1']}) | "
            f"PSD_y2_QP={row['psd_y2_constrained_base']} (<1? {row['psd_breaks_below_1']})"
        )
    for sw in res_s3["s3_1d_fano_lmi_sweep"]:
        if "opt_max_all4_l2_sq" in sw:
            print(
                f"  1D S_3 all-4-masks [{sw['mode']:30s}]: max_l2_sq={sw['opt_max_all4_l2_sq']:.6f}, "
                f"w_(2,2,3)={sw['w_tri_223']:.5f}"
            )

    # Strip internal numpy arrays before JSON dump
    for r in (res_c7_2, res_c5_3, res_c7_3):
        r.pop("_Z_norm", None)
        r.pop("_y_cert", None)

    hwm_f, peak_f = process_mem_mib()
    elapsed_tot = round(time.perf_counter() - t_start, 2)
    payload = {
        "script": "p2_phaseA_dual_and_s3.py",
        "wave": "wave2_phaseA",
        "hypotheses": ["P2-H2.v2a", "P2-H2.v2b"],
        "elapsed_s": elapsed_tot,
        "memory_mib": {"VmHWM": round(hwm_f, 2), "VmPeak": round(peak_f, 2)},
        "constants": {"TH5": TH5, "TH7": TH7, "R5": R5, "R7": R7},
        "calibration_c7_2": res_c7_2,
        "calibration_c5_3": res_c5_3,
        "primary_c7_3_full_las2": res_c7_3,
        "s3_triangle_and_fano": res_s3,
        "compliance_notes": {
            "MS_W1_2_no_NPA1AB": True,
            "MS_W1_4_no_1d_product_or_hard_kne2_claim": True,
            "S19_3_true_complex_2p_LMI_and_reality_verified": True,
            "W30_1_finite_d_Las2_NOT_claimed_as_G3_bound_on_Theta": True,
        },
    }
    with open(HANDOFF_PATH, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
    print(f"\nSaved Phase A handoff JSON -> {HANDOFF_PATH}")
    print(f"Total elapsed: {elapsed_tot:.2f}s | VmHWM={hwm_f:.1f} MiB | VmPeak={peak_f:.1f} MiB | DONE.")


if __name__ == "__main__":
    main()
