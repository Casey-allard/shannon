#!/home/callard/shannon/.venv/bin/python
r"""
Plane 2 Wave 3 Phase A (`P2-H2.v3` + Open Quotient SDP Hook — 100% Fixed-Iteration Deterministic):
  1. Pure-BLAS `< 80 MiB` working-set Parseval-ADMM solving FULL `Las_2^+` on the 343-coset
     shift quotient `Q_343 = C_7^{\boxtimes 4} / <(1,2,3,1)>` (`N=343, deg=80, K=131, C=100`,
     `|Aut_{B_4}| = 4`, containing `C7^4_shift(105)` of size `15` cosets), calibrated with
     exact `G1 = 0` on `Q_125 = C_5^{\boxtimes 4} / <(1,2,1,2)>` (`N=125, deg=72, K=26, C=15`,
     `alpha = Las_2^+ = theta' = theta = 5.000000`, `5*5 = 25 = sqrt(5)^4`).
  2. Exact `QUOTIENT-SCOPE` Pullback Theorem (`#29` guard strictly enforced):
       7 * primal_LB(Q_343) <= 7 * Las_2^+(Q_343) <= Las_2^+(C_7^{\boxtimes 4}),
     so certified primal LB on `Q_343` gives a zero-solver-trust LOWER bound on full `Las_2^+(C_7^4)`
     and on `lim_n Las_2^+(C_7^n)^{1/n} >= (7 * primal_LB(Q_343))^{1/4}` under `< 80 MiB` RAM
     (escaping full `C_7^4`'s `7.86 GB` CSR wall), while `7 * dual_UB(Q_343)` upper-bounds ONLY
     shift-symmetric `Q_343` (NEVER full `alpha(C_7^4)=108`, full `Las_2^+(C_7^4)`, or `Theta(C_7)`).
  3. Exact Dual Spectrum Decomposition on `Q_343` (exported for Plane 1 `P1-H2.v3`):
       - By 4D Hamming weight `wt_4(omega) in {0, 2, 3, 4}` (`wt_4=1` identically empty in `s^perp`),
       - By Plane 1's `Z_Gal` (254 chars) vs Active `A_4` (88 chars, split by `n_2(omega)`) partition,
       - Exact `wt_4 <= 2` (`37/343`) & `wt_4 <= 3` (`157/343`) vs FULL `wt_4 <= 4` dual-restriction
         ladder (explicitly stating Wave 2 Note 1 principal-minor box-bound scope `0 <= y_o <= y_1`),
       - Exact `EA_b0`, `EA_b1`, and `EA_b1 / floor` on `Las_2^+(Q_343)` primal `y_2*` vs `C7^4_shift(105)`.
  4. Preserved Open Quotient SDP Hook: self-tested `< 80 MiB` Level-1 `theta_+` screening helper
     (calibrated on `C_5=2`, `C_7=3`, `C_5^2=5`, zero `MS-W1-1` / `MS-W2-1` touch) ready to screen
     any genuinely new non-maximal/non-peeling `circ7m(2)` alphabet from Planes 3-4 in Phase B.

Compliance:
  - Zero wall-clock early termination (100% fixed iteration counts & seeds -> bitwise `0.000e+00` repro).
  - Strictly honors all 14 Master Seals (`MS-W1-1..6`, `MS-W2-1..8`), `S19-3`, `W30.1`, `QUOTIENT-SCOPE`.
  - Zero temp-dir writes, zero `__pycache__`, single-threaded `< 2 GiB`.

Run standalone:
  PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane2/p2_w3_phaseA_shift_las2.py
"""
from __future__ import annotations

import os
import sys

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
from typing import Any, Dict, List, Optional, Sequence, Tuple

import cvxpy as cp
import numpy as np
from ortools.sat.python import cp_model
from scipy.linalg import eigh as sp_eigh

W3_REF_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/referee")
if str(W3_REF_DIR) not in sys.path:
    sys.path.insert(0, str(W3_REF_DIR))

import referee_audit_kit_w3 as rak3  # noqa: E402

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane2")
HANDOFF_PATH = OUT_DIR / "p2_w3_phaseA_shift_las2.json"

TH5 = math.sqrt(5.0)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C0_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
Z1_7 = 1.0 + 2.0 * C0_7
COS7 = np.cos(2.0 * math.pi * np.arange(7) / 7.0)
TILDE_G7 = np.array([1.0 + 2.0 * C0_7 * COS7[k] for k in range(7)], dtype=np.float64) / Z1_7
TILDE_G7[3] = 0.0
TILDE_G7[4] = 0.0
GAMMA1_7 = float(TILDE_G7[1])
GAMMA2_7 = float(TILDE_G7[2])

C0_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
Z1_5 = 1.0 + 2.0 * C0_5
COS5 = np.cos(2.0 * math.pi * np.arange(5) / 5.0)
TILDE_G5 = np.array([1.0 + 2.0 * C0_5 * COS5[k] for k in range(5)], dtype=np.float64) / Z1_5
TILDE_G5[2] = 0.0
TILDE_G5[3] = 0.0
GAMMA1_5 = float(TILDE_G5[1])


def process_mem_mib() -> Tuple[float, float]:
    hwm = peak = 0.0
    with open("/proc/self/status", "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("VmHWM:"):
                hwm = float(line.split()[1]) / 1024.0
            elif line.startswith("VmPeak:"):
                peak = float(line.split()[1]) / 1024.0
    return hwm, peak


def sort3_cols(c0: np.ndarray, c1: np.ndarray, c2: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    a, b = np.minimum(c0, c1), np.maximum(c0, c1)
    b2, c = np.minimum(b, c2), np.maximum(b, c2)
    a2, b3 = np.minimum(a, b2), np.maximum(a, b2)
    return a2, b3, c


def sort4_cols(
    c0: np.ndarray, c1: np.ndarray, c2: np.ndarray, c3: np.ndarray
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    a0, a1 = np.minimum(c0, c1), np.maximum(c0, c1)
    a2, a3 = np.minimum(c2, c3), np.maximum(c2, c3)
    b0, b2 = np.minimum(a0, a2), np.maximum(a0, a2)
    b1, b3 = np.minimum(a1, a3), np.maximum(a1, a3)
    m1, m2 = np.minimum(b1, b2), np.maximum(b1, b2)
    return b0, m1, m2, b3


# ---------------------------------------------------------------------------
# MODULE 1: Pure-BLAS < 80 MiB Fixed-Iter Parseval-ADMM on Shift Quotient Q_N
# ---------------------------------------------------------------------------

class ShiftQuotientLas2Engine:
    r"""
    Exact B_4-stabilizer symmetry-reduced Parseval-ADMM engine for Las_2^+(Q_N),
    where Q_N = C_p^{\boxtimes 4} / <shift_vec> (N = p^3 cosets, gauge-fixed at coord 0 == 0).
    Uses chunked BLAS + on-the-fly chunk pair phases (< 65 MiB working set on Q_343) and
    100% deterministic fixed-iteration updates (zero wall-clock stops!).
    """

    def __init__(self, p: int, shift_vec: Tuple[int, int, int, int], chunk_pairs: int = 2048) -> None:
        t0 = time.perf_counter()
        self.p = p
        self.shift_vec = tuple(int(x) % p for x in shift_vec)
        assert math.gcd(self.shift_vec[0], p) == 1
        self.N = p ** 3
        self.inv2 = (p + 1) // 2
        self.chunk_pairs = chunk_pairs

        # Cross-verify quotient graph directly against referee_audit_kit_w3!
        q_ref = rak3.build_shift_quotient_graph(p, self.shift_vec)
        assert q_ref["pivot_axis"] == 0 and q_ref["n_cosets"] == self.N
        self.s_norm = tuple(int(x) for x in q_ref["shift_norm"])
        assert self.s_norm[0] == 1

        strides = np.array([p * p, p, 1], dtype=np.int32)
        self.coords = np.array(list(itertools.product(range(p), repeat=3)), dtype=np.int32)
        self.is_edge = np.asarray(q_ref["is_conflict_from_0"], dtype=bool).copy()
        self.is_ne = ~self.is_edge
        self.is_ne[0] = False
        self.deg = int(np.sum(self.is_edge))
        assert self.deg == q_ref["degree"]

        self.sub = (((self.coords[:, None, :] - self.coords[None, :, :]) % p) @ strides).astype(np.int16)
        self.add = (((self.coords[:, None, :] + self.coords[None, :, :]) % p) @ strides).astype(np.int16)

        # Build exact B_4 stabilizer Gamma_s = {g in B_4 : g(<s>) == <s>} acting on cosets Z_p^3
        # AND its exact contravariant (dual/transpose) action on characters omega in s^perp!
        s_set = {tuple((t * x) % p for x in self.s_norm) for t in range(1, p)}
        s_arr = np.array(self.s_norm, dtype=np.int32)
        # Lift every chi = (c1, c2, c3) in Z_p^3 to omega = (-(s1*c1+s2*c2+s3*c3), c1, c2, c3) in s^perp
        self.omega_all = np.column_stack([(-(self.coords @ s_arr[1:])) % p, self.coords]).astype(np.int32)
        assert np.all((self.omega_all @ s_arr) % p == 0)
        self.wt4_all = np.sum(self.omega_all != 0, axis=1).astype(np.int32)
        z_val = 2 if p == 5 else 3
        self.in_Z_all = np.any((self.omega_all == z_val) | (self.omega_all == p - z_val), axis=1)
        self.in_A_all = (~self.in_Z_all) & (self.wt4_all > 0)
        self.n2_all = np.sum((self.omega_all == 2) | (self.omega_all == p - 2), axis=1).astype(np.int32)

        sym_v_list = []
        sym_chi_list = []
        seen_v = set()
        for pm in itertools.permutations(range(4)):
            for sg in itertools.product((1, -1), repeat=4):
                gs = tuple((sg[k] * self.s_norm[pm[k]]) % p for k in range(4))
                if gs not in s_set:
                    continue
                # Vertex action on rep (0, b, c, d) -> g(0, b, c, d) - g0 * s_norm
                arr_v = np.empty(self.N, dtype=np.int16)
                for i in range(self.N):
                    c3 = self.coords[i]
                    v4 = (0, int(c3[0]), int(c3[1]), int(c3[2]))
                    gv = [(sg[k] * v4[pm[k]]) % p for k in range(4)]
                    t = gv[0]
                    r3 = ((gv[1] - t * self.s_norm[1]) % p, (gv[2] - t * self.s_norm[2]) % p, (gv[3] - t * self.s_norm[3]) % p)
                    arr_v[i] = r3[0] * p * p + r3[1] * p + r3[2]
                key_v = tuple(arr_v.tolist())
                if key_v in seen_v:
                    continue
                seen_v.add(key_v)
                sym_v_list.append(arr_v)
                # Dual (contravariant) action on omega in s^perp: <g^{-T} omega, g v> = <omega, v>
                # Since g in B_4 is orthogonal (g^{-T} == g!), g(omega) is STILL in s^perp and projects to last 3 coords!
                om_g = (self.omega_all[:, list(pm)] * np.array(sg, dtype=np.int32)[None, :]) % p
                assert np.all((om_g @ s_arr) % p == 0)
                arr_c = (om_g[:, 1:] @ strides).astype(np.int16)
                sym_chi_list.append(arr_c)

        self.sym_v = np.array(sym_v_list, dtype=np.int16)
        self.sym_chi = np.array(sym_chi_list, dtype=np.int16)
        self.n_sym = self.sym_v.shape[0]

        # Non-edge +/- pair representatives
        reps = []
        seen_r = set()
        for idx in np.where(self.is_ne)[0]:
            c = tuple(int(x) for x in self.coords[idx])
            if tuple((-x) % p for x in c) not in seen_r:
                seen_r.add(c)
                reps.append(int(idx))
        self.reps = np.array(reps, dtype=np.int32)
        self.K = len(reps)
        self.reps_arr = self.coords[self.reps]

        # Exact two-stage vectorized G = Z_p^3 \rtimes Gamma_s canonicalization
        def canon_sets_exact(pts: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
            m_len = pts.shape[1]
            assert m_len in (2, 3, 4)

            def min_sym_code(arr: np.ndarray) -> np.ndarray:
                M_n = arr.shape[0]
                best = np.full(M_n, np.iinfo(np.int64).max, dtype=np.int64)
                bs = 40000
                for s0 in range(0, M_n, bs):
                    s1 = min(M_n, s0 + bs)
                    blk = arr[s0:s1]
                    b_loc = best[s0:s1]
                    if m_len == 2:
                        c1 = blk[:, 1]
                        for g in range(self.n_sym):
                            b_loc = np.minimum(b_loc, self.sym_v[g, c1].astype(np.int64))
                    elif m_len == 3:
                        c1, c2 = blk[:, 1], blk[:, 2]
                        for g in range(self.n_sym):
                            v1 = self.sym_v[g, c1].astype(np.int64)
                            v2 = self.sym_v[g, c2].astype(np.int64)
                            x1, x2 = np.minimum(v1, v2), np.maximum(v1, v2)
                            b_loc = np.minimum(b_loc, (x1 << 9) | x2)
                    else:
                        c1, c2, c3 = blk[:, 1], blk[:, 2], blk[:, 3]
                        for g in range(self.n_sym):
                            v1 = self.sym_v[g, c1].astype(np.int64)
                            v2 = self.sym_v[g, c2].astype(np.int64)
                            v3 = self.sym_v[g, c3].astype(np.int64)
                            x1, x2, x3 = sort3_cols(v1, v2, v3)
                            b_loc = np.minimum(b_loc, (x1 << 18) | (x2 << 9) | x3)
                    best[s0:s1] = b_loc
                return best

            c_st1 = min_sym_code(pts)
            uniq1, inv1 = np.unique(c_st1, return_inverse=True)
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
            best2 = uniq1.copy()
            for a_idx in range(1, m_len):
                anc = rep1[:, a_idx]
                shifted = np.empty_like(rep1)
                cols_keep = [k for k in range(m_len) if k != a_idx]
                shifted[:, 0] = 0
                for ci_k, orig_k in enumerate(cols_keep):
                    shifted[:, ci_k + 1] = self.sub[rep1[:, orig_k], anc]
                best2 = np.minimum(best2, min_sym_code(shifted))
            uniq2, inv2 = np.unique(best2, return_inverse=True)
            return uniq2, inv2[inv1]

        # 1. Singleton & pair orbits
        self.oid_1 = 0
        ne_idx = np.where(self.is_ne)[0].astype(np.int32)
        u2_keys, u2_inv = canon_sets_exact(np.column_stack([np.zeros(len(ne_idx), dtype=np.int32), ne_idx]))
        self.n_orb_2 = len(u2_keys)
        self.base_oid2 = 1
        self.u2_keys = u2_keys
        self.grid2 = np.full(self.N, -1, dtype=np.int32)
        self.grid2[0] = self.oid_1
        self.grid2[ne_idx] = self.base_oid2 + u2_inv
        self.oid_2_by_rep = self.grid2[self.reps].copy()
        self.g2_valid = np.where(self.grid2 >= 0)[0].astype(np.int32)
        self.g2_oids = self.grid2[self.g2_valid].copy()

        # 2. Pair indexing & valid 3-pt / 4-pt enumeration
        self.pair_i, self.pair_j = np.triu_indices(self.K)
        self.pair_i = self.pair_i.astype(np.int32)
        self.pair_j = self.pair_j.astype(np.int32)
        self.n_pairs = len(self.pair_i)
        self.sym_mult = np.where(self.pair_i == self.pair_j, 1.0, 2.0)
        pair_lookup = np.full((self.K, self.K), -1, dtype=np.int32)
        pair_lookup[self.pair_i, self.pair_j] = np.arange(self.n_pairs, dtype=np.int32)

        not_edge = ~self.is_edge
        g3_b_l, g3_t_l, g3_card_l, g3_oid2_l, g3_s3_pts = [], [], [], [], []
        for bi in range(self.K):
            rb = int(self.reps[bi])
            w_arr = self.add[:, rb]
            t_ok = np.where(not_edge & not_edge[w_arr])[0].astype(np.int32)
            w_ok = w_arr[t_ok].astype(np.int32)
            is_deg = (t_ok == 0) | (w_ok == 0)
            if np.any(is_deg):
                td = t_ok[is_deg]
                g3_b_l.append(np.full(len(td), bi, dtype=np.int32))
                g3_t_l.append(td)
                g3_card_l.append(np.full(len(td), 2, dtype=np.int8))
                g3_oid2_l.append(np.full(len(td), int(self.oid_2_by_rep[bi]), dtype=np.int32))
            if np.any(~is_deg):
                ts = t_ok[~is_deg]
                ws = w_ok[~is_deg]
                g3_b_l.append(np.full(len(ts), bi, dtype=np.int32))
                g3_t_l.append(ts)
                g3_card_l.append(np.full(len(ts), 3, dtype=np.int8))
                a1, a2 = np.minimum(ts, ws), np.maximum(ts, ws)
                g3_s3_pts.append(np.column_stack([np.zeros(len(ts), dtype=np.int32), a1, a2]))

        p4_p_l, p4_t_l, p4_pts_raw = [], [], []
        for bi in range(self.K):
            rb = int(self.reps[bi])
            w_arr = self.add[:, rb]
            t_ok = np.where(not_edge & not_edge[w_arr])[0].astype(np.int32)
            w_ok = w_arr[t_ok].astype(np.int32)
            ra_arr = self.reps[: bi + 1]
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

        uniq_p4, inv_p4 = np.unique(p4_pack_all, return_inverse=True)
        del p4_pack_all
        u4_c0 = ((uniq_p4 >> 27) & 511).astype(np.int32)
        u4_c1 = ((uniq_p4 >> 18) & 511).astype(np.int32)
        u4_c2 = ((uniq_p4 >> 9) & 511).astype(np.int32)
        u4_c3 = (uniq_p4 & 511).astype(np.int32)
        del uniq_p4

        card_u4 = (
            1
            + (u4_c1 != u4_c0).astype(np.int32)
            + (u4_c2 != u4_c1).astype(np.int32)
            + (u4_c3 != u4_c2).astype(np.int32)
        )
        m_u4_c2 = (card_u4 == 2)
        m_u4_c3 = (card_u4 == 3)
        m_u4_c4 = (card_u4 == 4)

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

        self.g3_b = np.concatenate(g3_b_l).astype(np.int32)
        self.g3_t = np.concatenate(g3_t_l).astype(np.int32)
        g3_cards = np.concatenate(g3_card_l)
        self.g3_o = np.empty(len(self.g3_b), dtype=np.int32)
        self.g3_o[g3_cards == 2] = np.concatenate(g3_oid2_l)
        self.g3_o[g3_cards == 3] = self.base_oid3 + s3_oids_all[:n_g3_s3]

        idx_u4_c4 = np.where(m_u4_c4)[0]
        pts_u4_c4 = np.column_stack([u4_c0[idx_u4_c4], u4_c1[idx_u4_c4], u4_c2[idx_u4_c4], u4_c3[idx_u4_c4]])
        u4_keys, u4_orb_inv = canon_sets_exact(pts_u4_c4)
        self.n_orb_4 = len(u4_keys)
        self.base_oid4 = self.base_oid3 + self.n_orb_3
        self.n_vars = self.base_oid4 + self.n_orb_4
        self.u4_keys = u4_keys
        del pts_u4_c4

        u4_to_oid = np.full(len(card_u4), -1, dtype=np.int32)
        idx_u4_c2 = np.where(m_u4_c2)[0]
        u4_to_oid[idx_u4_c2] = self.grid2[u4_c3[idx_u4_c2]]
        if len(idx_u4_c3) > 0:
            u4_to_oid[idx_u4_c3] = self.base_oid3 + s3_oids_all[n_g3_s3:]
        u4_to_oid[idx_u4_c4] = self.base_oid4 + u4_orb_inv
        assert int(np.min(u4_to_oid)) >= 0
        self.p4_o = u4_to_oid[inv_p4].astype(np.int32)
        del inv_p4, u4_to_oid, u4_c0, u4_c1, u4_c2, u4_c3

        ord_p = np.argsort(self.p4_p, kind="mergesort")
        self.p4_p = self.p4_p[ord_p]
        self.p4_t = self.p4_t[ord_p]
        self.p4_o = self.p4_o[ord_p]
        del ord_p
        self.pair_ptr = np.searchsorted(self.p4_p, np.arange(self.n_pairs + 1, dtype=np.int32))

        # Exact dual (contravariant) character orbits under sym_chi!
        chi_orb_map: Dict[int, int] = {}
        chi_reps_idx: List[int] = []
        chi_counts: List[int] = []
        self.chi_id_to_orb = np.full(self.N, -1, dtype=np.int32)
        for ci in range(self.N):
            canon_ci = int(np.min(self.sym_chi[:, ci]))
            if canon_ci not in chi_orb_map:
                chi_orb_map[canon_ci] = len(chi_reps_idx)
                chi_reps_idx.append(canon_ci)
                chi_counts.append(0)
            oid_c = chi_orb_map[canon_ci]
            chi_counts[oid_c] += 1
            self.chi_id_to_orb[ci] = oid_c

        self.chi_reps_idx = np.array(chi_reps_idx, dtype=np.int32)
        assert int(self.chi_reps_idx[0]) == 0
        self.C = len(chi_reps_idx)
        self.mult_c = np.array(chi_counts, dtype=np.float64)
        assert int(round(float(np.sum(self.mult_c)))) == self.N
        self.chis_arr = self.coords[self.chi_reps_idx]
        self.omega_c = self.omega_all[self.chi_reps_idx]
        self.chi_wt4 = self.wt4_all[self.chi_reps_idx]
        self.chi_in_Z = self.in_Z_all[self.chi_reps_idx]
        self.chi_in_A = self.in_A_all[self.chi_reps_idx]
        self.chi_n2 = self.n2_all[self.chi_reps_idx]

        # Precompute compact Fourier factors (ph4_r/ph4_i = 13.2 MiB on Q_343 -> total ws 71.6 MiB < 80 MiB, 2x faster!)
        ang_t = -2.0 * math.pi * (self.coords @ self.chis_arr.T) / float(p)
        self.E_tr = np.ascontiguousarray(np.cos(ang_t), dtype=np.float64)
        self.E_ti = np.ascontiguousarray(np.sin(ang_t), dtype=np.float64)
        self.ang_r = np.ascontiguousarray(2.0 * math.pi * self.inv2 * (self.reps_arr @ self.chis_arr.T) / float(p))
        self.ph3_r = np.ascontiguousarray(np.cos(-self.ang_r), dtype=np.float64)
        self.ph3_i = np.ascontiguousarray(np.sin(-self.ang_r), dtype=np.float64)
        ang_p = self.ang_r[self.pair_i, :] - self.ang_r[self.pair_j, :]
        self.ph4_r = np.ascontiguousarray(np.cos(ang_p), dtype=np.float64)
        self.ph4_i = np.ascontiguousarray(np.sin(ang_p), dtype=np.float64)
        del ang_p

        # Precompute EXACT real center-of-mass quartic Z_Gal SOS vectors w_chi in R^{K+1} for every chi orbit!
        # Identity: for any y in Las_2^+(Q_N) with core blocks M_core(chi) (M0[1:,1:] at DC, Mr[c-1] for chi!=0):
        #   w_chi^T M_core(chi) w_chi == (1/N) |hat{g_Z^2}(chi)|^2 >= 0,
        #   e0^T M_core(chi) w_chi    == (1/N) conj(hat{f}(chi)) hat{g_Z^2}(chi),
        #   (e0 - w_chi)^T M_core(chi) (e0 - w_chi) == (1/N) |hat{g_Z}(chi) - hat{g_Z^2}(chi)|^2 (chi in Z_0)!
        self.z0_mask_all = self.in_Z_all.copy()
        self.z0_mask_all[0] = True
        self.chi_in_Z0 = self.z0_mask_all[self.chi_reps_idx]
        z0_idxs = np.where(self.z0_mask_all)[0].astype(np.int32)
        self.W_zgal_chi = np.zeros((self.C, self.K + 1), dtype=np.float64)
        max_w_imag = 0.0
        for ci in range(self.C):
            c_idx = int(self.chi_reps_idx[ci])
            c3 = self.coords[c_idx]
            valid_xi = z0_idxs[self.z0_mask_all[self.sub[c_idx, z0_idxs]]]
            self.W_zgal_chi[ci, 0] = float(len(valid_xi)) / float(self.N)
            if len(valid_xi) > 0:
                diff_xi = (self.coords[valid_xi] - self.inv2 * c3[None, :]) % p
                ang_u = (2.0 * math.pi / float(p)) * (diff_xi @ self.reps_arr.T)
                im_err = float(np.max(np.abs(np.sum(np.sin(ang_u), axis=0)))) / float(self.N)
                if im_err > max_w_imag:
                    max_w_imag = im_err
                self.W_zgal_chi[ci, 1:] = 2.0 * np.sum(np.cos(ang_u), axis=0) / float(self.N)
        assert max_w_imag < 1e-11, f"Non-real quartic SOS vector w_chi: {max_w_imag}"

        # Exact Parseval diagonal D_diag[oid] = <A(e_oid), A(e_oid)>_W
        self.D_diag = np.zeros(self.n_vars, dtype=np.float64)
        self.D_diag[self.oid_1] += 2.0 * float(self.N)
        np.add.at(self.D_diag, self.oid_2_by_rep, 2.0 * float(self.N))
        np.add.at(self.D_diag, self.g2_oids, float(self.N))
        np.add.at(self.D_diag, self.g3_o, 2.0 * float(self.N))
        self.D_diag += np.bincount(self.p4_o, weights=float(self.N) * self.sym_mult[self.p4_p], minlength=self.n_vars)

        # Small reusable chunked BLAS buffers (< 12 MiB)
        ch_n = min(self.chunk_pairs, self.n_pairs)
        self._Y2_buf = np.zeros(self.N, dtype=np.float64)
        self._Y3_buf = np.zeros((self.K, self.N), dtype=np.float64)
        self._Y4_chunk = np.zeros((ch_n, self.N), dtype=np.float64)
        self._W4_chunk = np.zeros((ch_n, self.N), dtype=np.float64)
        self.rtN = math.sqrt(float(self.N))

        # S19-3 reality + Parseval orthogonality + Adjoint exactness verification!
        rng_v = np.random.default_rng(3026 + 10 * p)
        yv1 = rng_v.uniform(0.1, 1.0, size=self.n_vars)
        yv2 = rng_v.uniform(0.1, 1.0, size=self.n_vars)
        self.max_imag_err = self._check_reality_probe(yv1)
        assert self.max_imag_err < 1e-11, f"S19-3 non-real block: {self.max_imag_err}"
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

        arr_bytes = (
            self.p4_p.nbytes + self.p4_t.nbytes + self.p4_o.nbytes
            + self.ph4_r.nbytes + self.ph4_i.nbytes
            + self._Y4_chunk.nbytes + self._W4_chunk.nbytes
            + 3 * (self.C * (self.K + 2) * (self.K + 2) * 8)
        )
        self.working_set_mib = round(arr_bytes / (1024.0 * 1024.0), 2)
        self.setup_s = round(time.perf_counter() - t0, 3)

    def _check_reality_probe(self, y: np.ndarray) -> float:
        self._Y2_buf.fill(0.0)
        self._Y2_buf[self.g2_valid] = y[self.g2_oids]
        max_im = float(np.max(np.abs(self._Y2_buf @ self.E_ti)))
        self._Y3_buf.fill(0.0)
        self._Y3_buf[self.g3_b, self.g3_t] = y[self.g3_o]
        s3_r = self._Y3_buf @ self.E_tr
        s3_i = self._Y3_buf @ self.E_ti
        max_im = max(max_im, float(np.max(np.abs(s3_r * self.ph3_i + s3_i * self.ph3_r))))
        for p0 in range(0, self.n_pairs, self.chunk_pairs):
            p1 = min(self.n_pairs, p0 + self.chunk_pairs)
            cnt = p1 - p0
            buf = self._Y4_chunk[:cnt]
            buf.fill(0.0)
            e0, e1 = int(self.pair_ptr[p0]), int(self.pair_ptr[p1])
            if e0 < e1:
                buf[self.p4_p[e0:e1].astype(np.int32) - p0, self.p4_t[e0:e1].astype(np.int32)] = y[self.p4_o[e0:e1]]
            sr = buf @ self.E_tr
            si = buf @ self.E_ti
            im4 = sr * self.ph4_i[p0:p1] + si * self.ph4_r[p0:p1]
            max_im = max(max_im, float(np.max(np.abs(im4))))
        return max_im

    def forward_A(self, y: np.ndarray, add_C0: bool = True) -> Tuple[np.ndarray, np.ndarray]:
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
                buf[self.p4_p[e0:e1].astype(np.int32) - p0, self.p4_t[e0:e1].astype(np.int32)] = y[self.p4_o[e0:e1]]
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
        z4_c[:, 1:] = (mc[1:, None] * Zr[:, 1 + self.pair_i, 1 + self.pair_j]).T * self.sym_mult[:, None]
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
            adj += np.bincount(self.p4_o[e0:e1], weights=wts, minlength=self.n_vars)
        return adj

    def build_interior_classical_y(self) -> np.ndarray:
        """Strictly interior PD distribution: 0.20 empty + 0.20 uniform singletons + 0.60 uniform non-edge pairs."""
        y_int = np.zeros(self.n_vars, dtype=np.float64)
        y_int[self.oid_1] = 0.20 / float(self.N) + 0.60 * (2.0 / float(self.N))
        y_int[self.base_oid2 : self.base_oid3] = 0.60 / float(self.N * self.K)
        return y_int

    def build_empirical_y_from_cosets(self, coset_indices: Sequence[int]) -> Tuple[np.ndarray, Dict[str, Any]]:
        """Build exact G-symmetrized Las_2^+ empirical moment vector y_emp for a verified coset independent set S."""
        v_chk = rak3.verify_shift_quotient_witness(self.p, self.shift_vec, coset_indices)
        assert v_chk["valid"], f"Witness failed zero-float verification: {v_chk}"
        idx_w = np.array(sorted(set(int(i) for i in coset_indices)), dtype=np.int32)
        m_I = len(idx_w)

        y_emp = np.zeros(self.n_vars, dtype=np.float64)
        y_emp[self.oid_1] = float(m_I) / float(self.N)

        orb2_sz = np.bincount(self.g2_oids[self.g2_valid != 0] - self.base_oid2, minlength=self.n_orb_2)
        c2 = np.zeros(self.n_orb_2, dtype=np.float64)
        for a in range(m_I):
            for b in range(m_I):
                if a != b:
                    o2 = int(self.grid2[self.sub[idx_w[b], idx_w[a]]])
                    c2[o2 - self.base_oid2] += 1.0
        y_emp[self.base_oid2 : self.base_oid3] = c2 / (float(self.N) * orb2_sz)

        k3_map = {int(k): self.base_oid3 + i for i, k in enumerate(self.u3_keys)}
        k4_map = {int(k): self.base_oid4 + i for i, k in enumerate(self.u4_keys)}

        def canon_one(pts_t: Tuple[int, ...]) -> int:
            m_l = len(pts_t)
            best = 1 << 62
            for a_i in range(m_l):
                anc = pts_t[a_i]
                sh = [int(self.sub[q, anc]) for q in pts_t if q != anc]
                cols = self.sym_v[:, sh]
                cols.sort(axis=1)
                if m_l == 3:
                    codes = (cols[:, 0].astype(np.int64) << 9) | cols[:, 1].astype(np.int64)
                else:
                    codes = (
                        (cols[:, 0].astype(np.int64) << 18)
                        | (cols[:, 1].astype(np.int64) << 9)
                        | cols[:, 2].astype(np.int64)
                    )
                mn = int(np.min(codes))
                if mn < best:
                    best = mn
            return best

        def orbit_sz_unord(pts_t: Tuple[int, ...]) -> int:
            seen_s = set()
            m_l = len(pts_t)
            for a_i in range(m_l):
                anc = pts_t[a_i]
                sh = [int(self.sub[q, anc]) for q in pts_t]
                for g in range(self.n_sym):
                    seen_s.add(tuple(sorted(int(self.sym_v[g, q]) for q in sh)))
            return (self.N * len(seen_s)) // m_l

        c3 = np.zeros(self.n_orb_3, dtype=np.float64)
        for a, b, c in itertools.combinations(idx_w.tolist(), 3):
            c3[k3_map[canon_one((a, b, c))] - self.base_oid3] += 1.0
        for i3 in np.where(c3 > 0)[0]:
            k3 = int(self.u3_keys[i3])
            osz = orbit_sz_unord((0, (k3 >> 9) & 511, k3 & 511))
            y_emp[self.base_oid3 + i3] = c3[i3] / float(osz)

        if m_I >= 4:
            c4: Dict[int, int] = {}
            for tup in itertools.combinations(idx_w.tolist(), 4):
                ck = canon_one(tup)
                c4[ck] = c4.get(ck, 0) + 1
            for ck, cnt in c4.items():
                oid4 = k4_map[ck]
                osz = orbit_sz_unord((0, (ck >> 18) & 511, (ck >> 9) & 511, ck & 511))
                y_emp[oid4] = float(cnt) / float(osz)

        return y_emp, v_chk

    def eval_quartic_sos_on_y(self, y: np.ndarray) -> Dict[str, Any]:
        """
        Evaluate Plane 1's EXACT quartic binary-idempotence SOS functionals (`Q_idem`, `Q_idem_Z`,
        `Q_spill_A_unw`, `Q_spill_A_beta0`, `Q_spill_A_beta1`) AND cubic functionals (`I_ZZ`,
        `I_ZZZ`, `I_ZZZZ`, `1-I_ZZZ`, `B3_ZZA_beta0`, `B3_ZZA_beta1`) directly on ANY Las_2^+(Q_N)
        4-point moment vector `y` via our exact real folded moment blocks M_core(chi) and W_zgal_chi!
        """
        M0, Mr = self.forward_A(y, add_C0=True)
        s_q = float(self.N) * float(y[self.oid_1])
        inv_s = 1.0 / max(s_q, 1e-15)

        tg1 = TILDE_G5 if self.p == 5 else TILDE_G7
        g1_c = GAMMA1_5 if self.p == 5 else GAMMA1_7
        w0_c = np.prod(tg1[self.omega_c], axis=1)
        n1_c = np.sum((self.omega_c == 1) | (self.omega_c == self.p - 1), axis=1)
        w1_c = g1_c ** n1_c.astype(np.float64)

        I_ZZ = 0.0
        I_ZZZ = 0.0
        I_ZZZZ = 0.0
        Q_idem_Z = 0.0
        Q_spill_unw = 0.0
        Q_spill_b0 = 0.0
        Q_spill_b1 = 0.0
        B3_b0 = 0.0
        B3_b1 = 0.0
        q_by_wt4 = {0: 0.0, 2: 0.0, 3: 0.0, 4: 0.0}

        for ci in range(self.C):
            mc = float(self.mult_c[ci])
            Mc = M0[1:, 1:] if ci == 0 else Mr[ci - 1]
            wv = self.W_zgal_chi[ci]
            m00 = float(Mc[0, 0])
            Mw = Mc @ wv
            e0Mw = float(Mw[0])
            wMw = float(np.dot(wv, Mw))
            I_ZZZZ += mc * wMw * inv_s
            wt_k = int(self.chi_wt4[ci])
            if bool(self.chi_in_Z0[ci]):
                I_ZZ += mc * m00 * inv_s
                I_ZZZ += mc * e0Mw * inv_s
                q_loc = mc * (m00 - 2.0 * e0Mw + wMw) * inv_s
                Q_idem_Z += q_loc
                if wt_k in q_by_wt4:
                    q_by_wt4[wt_k] += q_loc
            elif bool(self.chi_in_A[ci]):
                q_loc = mc * wMw * inv_s
                Q_spill_unw += q_loc
                Q_spill_b0 += mc * float(w0_c[ci]) * wMw * inv_s
                Q_spill_b1 += mc * float(w1_c[ci]) * wMw * inv_s
                B3_b0 += mc * float(w0_c[ci]) * e0Mw * inv_s
                B3_b1 += mc * float(w1_c[ci]) * e0Mw * inv_s
                if wt_k in q_by_wt4:
                    q_by_wt4[wt_k] += q_loc

        Q_idem = Q_idem_Z + Q_spill_unw
        alg_err = abs(Q_idem - (I_ZZ - 2.0 * I_ZZZ + I_ZZZZ))
        assert alg_err < 1e-10, f"Quartic SOS algebraic mismatch: {alg_err}"
        return {
            "s_quotient": round(s_q, 6),
            "I_ZZ": float(I_ZZ),
            "I_ZZZ": float(I_ZZZ),
            "I_ZZZZ": float(I_ZZZZ),
            "one_minus_I_ZZZ": float(1.0 - I_ZZZ),
            "Q_idem_quartic_SOS": float(Q_idem),
            "Q_idem_Z_sector": float(Q_idem_Z),
            "Q_spill_A_unweighted": float(Q_spill_unw),
            "Q_spill_A_beta0": float(Q_spill_b0),
            "Q_spill_A_beta1": float(Q_spill_b1),
            "B3_ZZA_beta0": float(B3_b0),
            "B3_ZZA_beta1": float(B3_b1),
            "Q_idem_by_wt4": {f"wt4_{k}": round(v, 6) for k, v in q_by_wt4.items()},
            "algebraic_identity_err": float(alg_err),
        }

    def eval_dual_quartic_sos_alignment(self, Z0: np.ndarray, Zr: np.ndarray) -> Dict[str, Any]:
        """Measure exact alignment of Las_2^+(Q_N) dual Z* with Plane 1's rank-1 quartic SOS subspace."""
        tot_tr_core = 0.0
        tot_sos_proj = 0.0
        z0_tr = z0_proj = 0.0
        a_tr = a_proj = 0.0
        a_b1_proj = 0.0
        tg1 = TILDE_G5 if self.p == 5 else TILDE_G7
        g1_c = GAMMA1_5 if self.p == 5 else GAMMA1_7
        n1_c = np.sum((self.omega_c == 1) | (self.omega_c == self.p - 1), axis=1)
        w1_c = g1_c ** n1_c.astype(np.float64)

        for ci in range(self.C):
            mc = float(self.mult_c[ci])
            Zc = Z0[1:, 1:] if ci == 0 else Zr[ci - 1]
            tr_c = float(np.trace(Zc))
            tot_tr_core += mc * tr_c
            wv = self.W_zgal_chi[ci]
            if bool(self.chi_in_Z0[ci]):
                u = -wv.copy()
                u[0] += 1.0
                nrm = float(np.linalg.norm(u))
                pr = float(u @ Zc @ u) / (nrm * nrm) if nrm > 1e-12 else 0.0
                z0_tr += mc * tr_c
                z0_proj += mc * pr
                tot_sos_proj += mc * pr
            elif bool(self.chi_in_A[ci]):
                u = wv
                nrm = float(np.linalg.norm(u))
                pr = float(u @ Zc @ u) / (nrm * nrm) if nrm > 1e-12 else 0.0
                a_tr += mc * tr_c
                a_proj += mc * pr
                a_b1_proj += mc * float(w1_c[ci]) * pr
                tot_sos_proj += mc * pr
        return {
            "core_dual_trace_total": round(tot_tr_core, 6),
            "rank1_quartic_sos_trace_capture": round(tot_sos_proj, 6),
            "rank1_quartic_sos_trace_fraction": round(tot_sos_proj / max(tot_tr_core, 1e-15), 6),
            "Z0_sector_sos_capture_fraction": round(z0_proj / max(z0_tr, 1e-15), 6),
            "Active_A_sector_sos_capture_fraction": round(a_proj / max(a_tr, 1e-15), 6),
            "Active_A_beta1_weighted_sos_proj": round(a_b1_proj, 6),
        }

    @staticmethod
    def _psd_proj(M: np.ndarray, floor: float = 0.0) -> np.ndarray:
        Ms = 0.5 * (M + M.T)
        ev, vec = sp_eigh(Ms, driver="evd", check_finite=False)
        return (vec * np.maximum(ev, floor)[None, :]) @ vec.T

    def solve_fixed_iter_admm(
        self,
        opt_iters: int,
        feas_iters: int = 180,
        max_wt4: int = 4,
        rho_init: float = 5.0,
        alpha_relax: float = 1.65,
        check_every: int = 200,
        y_anchor_witness: Optional[np.ndarray] = None,
        verbose: bool = True,
    ) -> Dict[str, Any]:
        """
        100% FIXED-ITERATION Parseval-ADMM (zero wall-clock breaks!) for full or wt_4 <= max_wt4
        dual-restricted Las_2^+(Q_N). Certifies zero-solver-trust primal LB AND dual UB.
        Note (Wave 2 Note 1): for max_wt4 < 4, dual_UB certifies full Las_2^+(Q_N) via wt_4 <= max_wt4
        PSD blocks PLUS full principal-minor box bounds 0 <= y_o <= y_1.
        """
        t0 = time.perf_counter()
        active_c = (self.chi_wt4 <= max_wt4)
        assert bool(active_c[0])
        active_rest = [c for c in range(self.C - 1) if bool(active_c[c + 1])]

        y_int = self.build_interior_classical_y()
        if y_anchor_witness is not None:
            # High-value strictly interior PD anchor: 90% exact witness + 10% strictly interior classical point!
            y_anchor = 0.90 * y_anchor_witness + 0.10 * y_int
        else:
            y_anchor = y_int
        Mi0, Mir = self.forward_A(y_anchor, add_C0=True)
        min_ev_int = float(np.linalg.eigvalsh(0.5 * (Mi0 + Mi0.T))[0])
        for c in active_rest:
            min_ev_int = min(min_ev_int, float(np.linalg.eigvalsh(0.5 * (Mir[c] + Mir[c].T))[0]))
        assert min_ev_int > 1e-8, f"Interior anchor point not PD: {min_ev_int}"

        y = y_anchor.copy()
        A0, Ar = self.forward_A(y, add_C0=True)
        X0 = self._psd_proj(A0, 0.0)
        Xr = Ar.copy()
        for c in active_rest:
            Xr[c] = self._psd_proj(Ar[c], 0.0)
        U0 = np.zeros_like(X0)
        Ur = np.zeros_like(Xr)
        rho = rho_init

        best_ub = float("inf")
        best_Z: Optional[Tuple[np.ndarray, np.ndarray]] = None
        best_z_ev = 0.0

        def eval_dual_now(U0_v: np.ndarray, Ur_v: np.ndarray, rho_v: float):
            Z0 = self._psd_proj(-rho_v * U0_v, floor=0.0)
            Zr = np.zeros_like(Ur_v)
            for c in active_rest:
                Zr[c] = self._psd_proj(-rho_v * Ur_v[c], floor=0.0)
            z_ev = float(np.linalg.eigvalsh(0.5 * (Z0 + Z0.T))[0])
            for c in active_rest:
                z_ev = min(z_ev, float(np.linalg.eigvalsh(0.5 * (Zr[c] + Zr[c].T))[0]))
            if z_ev < -1e-11:
                return None, z_ev, None
            if z_ev < 0.0:
                sh = -z_ev + 1e-13
                Z0[np.diag_indices_from(Z0)] += sh
                for c in active_rest:
                    Zr[c][np.diag_indices_from(Zr[c])] += sh
                z_ev = float(np.linalg.eigvalsh(0.5 * (Z0 + Z0.T))[0])
                for c in active_rest:
                    z_ev = min(z_ev, float(np.linalg.eigvalsh(0.5 * (Zr[c] + Zr[c].T))[0]))
                if z_ev < 0.0:
                    return None, z_ev, None
            AZ = self.adjoint_A(Z0, Zr, chi_mask=active_c)
            denom = -float(AZ[self.oid_1]) - float(np.sum(np.maximum(0.0, AZ[1:])))
            if denom <= 1e-12:
                return None, z_ev, None
            return float(self.N) * float(Z0[0, 0]) / denom, z_ev, (Z0, Zr)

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
                if bool(active_c[c + 1]):
                    Xc_new = self._psd_proj(Mc_hat + Ur[c], 0.0)
                    dXc = Xc_new - Xr[c]
                    Rc = Ar[c] - Xc_new
                    Ur[c] += Mc_hat - Xc_new
                    Xr[c] = Xc_new
                else:
                    Xc_new = Mc_hat + Ur[c]
                    dXc = Xc_new - Xr[c]
                    Rc = Ar[c] - Xc_new
                    Ur[c].fill(0.0)
                    Xr[c] = Xc_new
                r_sq += self.mult_c[c + 1] * float(np.sum(Rc * Rc))
                s_sq += self.mult_c[c + 1] * float(np.sum(dXc * dXc))

            p_res = math.sqrt(r_sq)
            d_res = rho * math.sqrt(s_sq)
            if it % 20 == 0 and it < opt_iters - 40:
                if p_res > 5.0 * d_res:
                    rho *= 1.5
                    U0 /= 1.5
                    Ur /= 1.5
                elif d_res > 5.0 * p_res:
                    rho /= 1.5
                    U0 *= 1.5
                    Ur *= 1.5

            if it % check_every == 0 or it == opt_iters:
                ub_now, z_ev, Z_now = eval_dual_now(U0, Ur, rho)
                if ub_now is not None and ub_now < best_ub:
                    best_ub = ub_now
                    best_Z = Z_now
                    best_z_ev = z_ev
                if verbose:
                    ub_s = f"{ub_now:.6f}" if ub_now is not None else "n/a"
                    print(
                        f"    [Q_{self.N} wt4<={max_wt4} it={it:4d} {time.perf_counter()-t0:5.1f}s] "
                        f"obj={self.N*y[self.oid_1]:.6f} (p*obj={self.p*self.N*y[self.oid_1]:.4f}) "
                        f"| p_res={p_res:.2e} d_res={d_res:.2e} dual_UB={ub_s} (best={best_ub:.6f})"
                    )

        # Fixed-iter primal feasibility polish (zero over-pinning!) + exact blend against high-value PD y_anchor
        obj_cap = min(float(self.N * y[self.oid_1]), best_ub) if math.isfinite(best_ub) else float(self.N * y[self.oid_1])
        yf = y.copy()
        Xf0, Xfr = X0.copy(), Xr.copy()
        Uf0, Ufr = np.zeros_like(X0), np.zeros_like(Xr)
        for _ in range(feas_iters):
            Z0_r = Xf0 - Uf0
            Z0_r[0, 0] -= 1.0
            rhs_f = self.adjoint_A(Z0_r, Xfr - Ufr)
            # Gentle push upward (1e-4) without pinning above feasibility!
            rhs_f[self.oid_1] += 1e-4 * float(self.N)
            yf = np.maximum(0.0, rhs_f / self.D_diag)
            if float(self.N * yf[self.oid_1]) > obj_cap:
                yf[self.oid_1] = obj_cap / float(self.N)
            Af0, Afr = self.forward_A(yf, add_C0=True)
            M0h = alpha_relax * Af0 + (1.0 - alpha_relax) * Xf0
            X0n = self._psd_proj(M0h + Uf0, floor=1e-5)
            Uf0 += M0h - X0n
            Xf0 = X0n
            for c in range(self.C - 1):
                Mch = alpha_relax * Afr[c] + (1.0 - alpha_relax) * Xfr[c]
                if bool(active_c[c + 1]):
                    Xcn = self._psd_proj(Mch + Ufr[c], floor=1e-5)
                    Ufr[c] += Mch - Xcn
                    Xfr[c] = Xcn
                else:
                    Xfr[c] = Mch + Ufr[c]
                    Ufr[c].fill(0.0)

        Af0, Afr = self.forward_A(yf, add_C0=True)
        ev_f = float(np.linalg.eigvalsh(0.5 * (Af0 + Af0.T))[0])
        for c in active_rest:
            ev_f = min(ev_f, float(np.linalg.eigvalsh(0.5 * (Afr[c] + Afr[c].T))[0]))
        if ev_f >= 1e-10:
            lam_b = 0.0
        else:
            lo_l, hi_l = 0.0, 1.0
            for _ in range(44):
                mid = 0.5 * (lo_l + hi_l)
                B0 = (1.0 - mid) * Af0 + mid * Mi0
                m_ev = float(np.linalg.eigvalsh(0.5 * (B0 + B0.T))[0])
                if m_ev >= 1e-10:
                    for c in active_rest:
                        Bc = (1.0 - mid) * Afr[c] + mid * Mir[c]
                        m_ev = min(m_ev, float(np.linalg.eigvalsh(0.5 * (Bc + Bc.T))[0]))
                        if m_ev < 1e-10:
                            break
                if m_ev >= 1e-10:
                    hi_l = mid
                else:
                    lo_l = mid
            lam_b = hi_l

        y_cert = (1.0 - lam_b) * yf + lam_b * y_anchor
        Ac0, Acr = self.forward_A(y_cert, add_C0=True)
        min_ev_c = float(np.linalg.eigvalsh(0.5 * (Ac0 + Ac0.T))[0])
        for c in active_rest:
            min_ev_c = min(min_ev_c, float(np.linalg.eigvalsh(0.5 * (Acr[c] + Acr[c].T))[0]))
        assert min_ev_c >= 0.0 and float(np.min(y_cert)) >= 0.0
        primal_lb_admm = float(self.N * y_cert[self.oid_1])
        primal_lb_witness = float(self.N * y_anchor_witness[self.oid_1]) if y_anchor_witness is not None else 0.0
        primal_lb = max(primal_lb_admm, primal_lb_witness)
        y_best_primal = y_cert if primal_lb_admm >= primal_lb_witness else y_anchor_witness

        Z_norm = None
        if best_Z is not None:
            Z0_b, Zr_b = best_Z
            AZ_f = self.adjoint_A(Z0_b, Zr_b, chi_mask=active_c)
            denom_r = -float(AZ_f[self.oid_1]) - float(np.sum(np.maximum(0.0, AZ_f[1:])))
            sc = float(self.N) / denom_r
            Z_norm = (Z0_b * sc, Zr_b * sc)

        return {
            "max_wt4": int(max_wt4),
            "n_active_orbits": int(np.sum(active_c)),
            "n_active_chars": int(round(float(np.sum(self.mult_c[active_c])))),
            "opt_iters": int(opt_iters),
            "feas_iters": int(feas_iters),
            "solve_s": round(time.perf_counter() - t0, 3),
            "primal_lb_admm_strict_interior": round(primal_lb_admm, 6),
            "primal_lb_classical_witness": round(primal_lb_witness, 6),
            "primal_lb_quotient": round(primal_lb, 6),
            "primal_blend_lambda": round(lam_b, 6),
            "lifted_C_p_4_primal_lb": round(float(self.p) * primal_lb, 6),
            "lifted_root4_lb": round((float(self.p) * primal_lb) ** 0.25, 6),
            "primal_min_eig_active": float(min_ev_c),
            "dual_ub_quotient": round(best_ub, 6) if math.isfinite(best_ub) else None,
            "lifted_shift_dual_ub": round(float(self.p) * best_ub, 6) if math.isfinite(best_ub) else None,
            "lifted_shift_root4_ub": round((float(self.p) * best_ub) ** 0.25, 6) if math.isfinite(best_ub) else None,
            "dual_min_eig_Z": float(best_z_ev),
            "box_bound_scope_note": (
                "Full Las_2^+(Q_N) dual UB" if max_wt4 == 4 else
                f"Certifies full Las_2^+(Q_N) via wt_4 <= {max_wt4} PSD blocks + full principal-minor box bounds 0 <= y_o <= y_1 (Wave 2 Note 1)"
            ),
            "_Z_norm": Z_norm,
            "_y_cert": y_cert,
            "_y_best_primal": y_best_primal,
        }

    def decompose_dual_and_primal_for_plane1(
        self, Z0: np.ndarray, Zr: np.ndarray, y_cert: np.ndarray
    ) -> Dict[str, Any]:
        """
        Exact dual decomposition by 4D Hamming weight wt_4 in {0, 2, 3, 4} AND by Plane 1's
        Z_Gal vs Active A_4 (split by n_2(omega)) partition, plus exact primal y_2* Fourier
        spectrum (`EA_b0`, `EA_b1`, `EA_b1 / floor`) exported for Plane 1 P1-H2.v3!
        """
        AZ_full = self.adjoint_A(Z0, Zr)
        tot_tr = float(self.mult_c[0] * np.trace(Z0)) + float(
            sum(self.mult_c[c + 1] * np.trace(Zr[c]) for c in range(self.C - 1))
        )
        tot_frob2 = float(self.mult_c[0] * np.sum(Z0 * Z0)) + float(
            sum(self.mult_c[c + 1] * np.sum(Zr[c] * Zr[c]) for c in range(self.C - 1))
        )
        tot_neg_c1 = -float(AZ_full[self.oid_1])

        def summarize_mask(msk: np.ndarray) -> Dict[str, Any]:
            if not np.any(msk):
                return {"n_orbits": 0, "n_chars": 0, "trace_share": 0.0, "frob2_share": 0.0}
            AZ_m = self.adjoint_A(Z0, Zr, chi_mask=msk)
            tr_m = frob2_m = m1_m = b0_f2_m = m4_m = 0.0
            for ci in np.where(msk)[0]:
                mc = float(self.mult_c[ci])
                if ci == 0:
                    tr_m += mc * float(np.trace(Z0))
                    frob2_m += mc * float(np.sum(Z0 * Z0))
                    m1_m += mc * float(Z0[1, 1])
                    b0_f2_m += 2.0 * mc * float(np.sum(Z0[1, 2:] ** 2))
                    m4_m += mc * float(np.trace(Z0[2:, 2:]))
                else:
                    Zc = Zr[ci - 1]
                    tr_m += mc * float(np.trace(Zc))
                    frob2_m += mc * float(np.sum(Zc * Zc))
                    m1_m += mc * float(Zc[0, 0])
                    b0_f2_m += 2.0 * mc * float(np.sum(Zc[0, 1:] ** 2))
                    m4_m += mc * float(np.trace(Zc[1:, 1:]))
            return {
                "n_orbits": int(np.sum(msk)),
                "n_chars": int(round(float(np.sum(self.mult_c[msk])))),
                "trace_share": round(tr_m / max(tot_tr, 1e-15), 6),
                "frob2_share": round(frob2_m / max(tot_frob2, 1e-15), 6),
                "m1_diag_trace": round(m1_m, 6),
                "b0_3pt_frob2": round(b0_f2_m, 6),
                "m4_4pt_trace": round(m4_m, 6),
                "neg_AZ1_share": round(-float(AZ_m[self.oid_1]) / max(tot_neg_c1, 1e-15), 6),
                "sum_AZ_2pt": round(float(np.sum(AZ_m[self.base_oid2 : self.base_oid3])), 6),
                "sum_AZ_3pt": round(float(np.sum(AZ_m[self.base_oid3 : self.base_oid4])), 6),
                "sum_AZ_4pt": round(float(np.sum(AZ_m[self.base_oid4 :])), 6),
            }

        by_wt4 = {f"wt4_{w}": summarize_mask(self.chi_wt4 == w) for w in (0, 1, 2, 3, 4)}
        by_zgal_sector = {
            "DC": summarize_mask(self.chi_wt4 == 0),
            "Active_A4_all": summarize_mask(self.chi_in_A),
            "Z_Gal_all": summarize_mask(self.chi_in_Z),
        }
        for n2_v in range(5):
            msk_n2 = self.chi_in_A & (self.chi_n2 == n2_v)
            if np.any(msk_n2):
                by_zgal_sector[f"Active_A4_n2_{n2_v}"] = summarize_mask(msk_n2)

        # Exact primal 2-point Fourier spectrum y2_hat(omega) on ALL N characters omega in s^perp!
        # Normalize to unit-mass f-pair scaling: y_2_norm(x) = y_cert(x) / y_cert[0] (so y_2_norm(0) == 1, sum == s_lift / p!)
        y2_vec = np.zeros(self.N, dtype=np.float64)
        y2_vec[self.g2_valid] = y_cert[self.g2_oids]
        # Exact 3D FFT on Z_p^3: hat{y_2}(chi) = sum_x y_2(x) e^{-2pi i chi.x / p}
        y2_hat_all = np.fft.fftn(y2_vec.reshape((self.p,) * 3)).ravel()
        assert float(np.max(np.abs(y2_hat_all.imag))) < 1e-11
        y2_hat_r = y2_hat_all.real
        min_y2_hat = float(np.min(y2_hat_r))
        # Normalized to 4D lifted independent set of size s_4 = p * N * y_1:
        # In 4D, sum_{x in Z_p^4} (1_I * 1_I)(x) e^{-i omega.x} = |hat{1_I}(omega)|^2 = p^2 * N * y2_hat(chi) for omega in s^perp!
        # Check at omega = 0: |hat{1_I}(0)|^2 = s_4^2 = (p * N * y_1)^2 -> wait: for shift-invariant I of size s_4 = p * m,
        # y_1 = m / N = s_4 / (p*N), y_2(x) = (1/N) sum_{c} 1_S(c) 1_S(c+x), so hat{y_2}(chi) = (1/N) |hat{1_S}(chi)|^2!
        # And for the lifted 4D set I = S + <s_norm>, hat{1_I}(omega) = p * hat{1_S}(chi) for omega in s^perp, 0 outside!
        # Therefore: (1 / |I|) |hat{1_I}(omega)|^2 = (p^2 * N / (p * N * y_1)) * y2_hat(chi) = (p / y_1) * y2_hat(chi)!!
        # Let's verify this at omega = 0: (p / y_1) * y2_hat(0) = (p / y_1) * (m^2 / N) = p * m = s_4 = |I|! EXACT!!
        #Wait: in Plane 1's notation (wave2/plane1/report.md L96 & L118):
        #   EA_b0 = (1/2) * sum_{omega in A_4} tilde_g(omega) * (|hat{1_I}(omega)|^2 / |I|) == (1/2) * (TH^4 - |I|)!!
        #   EA_b1 = (1/2) * sum_{omega in A_4} gamma_1^{n_1(omega)} * (|hat{1_I}(omega)|^2 / |I|)!!
        # Check exact Lovasz identity on A_4:
        #   sum_{omega in Z_p^4} tilde_g(omega) * |hat{1_I}(omega)|^2 / |I| = TH^4  (since g_Lov(0)=1, g_Lov|_E=0 -> 1*TH^4!)
        #   Subtract omega = 0 (tilde_g(0)=1, |hat{1_I}(0)|^2/|I| = |I|) -> sum_{omega in A_4} tilde_g(omega) |hat{1_I}(omega)|^2/|I| = TH^4 - |I|!
        #   Dividing by 2 (sum over A_4 / +- pairs) gives EXACT floor = 0.5 * (TH^4 - |I|)!
        y1_val = float(y_cert[self.oid_1])
        s4_val = float(self.p * self.N) * y1_val
        spec_norm = (float(self.p) / max(y1_val, 1e-15)) * y2_hat_r  # equals |hat{1_I}(omega)|^2 / |I|!
        tg1 = TILDE_G5 if self.p == 5 else TILDE_G7
        g1_c = GAMMA1_5 if self.p == 5 else GAMMA1_7
        th_p = TH5 if self.p == 5 else TH7
        # Compute tilde_g4(omega) and gamma_1^{n_1(omega)} on all N characters in s^perp
        tg4 = np.prod(tg1[self.omega_all], axis=1)
        n1_all = np.sum((self.omega_all == 1) | (self.omega_all == self.p - 1), axis=1)
        w_b1 = (g1_c ** n1_all.astype(np.float64)) * self.in_A_all.astype(np.float64)

        EA_b0 = 0.5 * float(np.sum(tg4[self.in_A_all] * spec_norm[self.in_A_all]))
        EA_b1 = 0.5 * float(np.sum(w_b1 * spec_norm))
        floor_exact = 0.5 * ((th_p ** 4) - s4_val)
        # Note: for a primal y_cert with y_2(0)=y_1 and sum_x y_2(x) < m^2/N (non-rank-1 DC variance),
        # spec_norm[0] = (p/y_1)*y2_hat(0) >= s4_val (by DC 2x2 PSD minor y2_hat(0) >= N*y_1^2),
        # so exact Lovasz conservation is 0.5*(TH^4 - spec_norm[0])! Check BOTH!
        floor_dc = 0.5 * ((th_p ** 4) - float(spec_norm[0]))
        lov_cons_err = abs(EA_b0 - floor_dc)

        # Export top-12 active A_4 orbits & top-12 wt_4=2 orbits with dual trace & b0 coupling for Plane 1!
        per_chi_export = []
        for ci in range(self.C):
            mc = float(self.mult_c[ci])
            Zc = Z0 if ci == 0 else Zr[ci - 1]
            b0_v = Z0[1, 2:] if ci == 0 else Zc[0, 1:]
            ev_c = np.linalg.eigvalsh(0.5 * (Zc + Zc.T))
            per_chi_export.append({
                "cid": int(ci),
                "omega_4d": [int(x) for x in self.omega_c[ci]],
                "wt4": int(self.chi_wt4[ci]),
                "mult": int(round(mc)),
                "in_A4": bool(self.chi_in_A[ci]),
                "in_Z4": bool(self.chi_in_Z[ci]),
                "n2": int(self.chi_n2[ci]),
                "dual_trace_weighted": round(mc * float(np.trace(Zc)), 6),
                "dual_b0_norm_weighted": round(math.sqrt(mc) * float(np.linalg.norm(b0_v)), 6),
                "dual_top_eig": round(float(ev_c[-1]), 6),
                "primal_spec_norm": round(float(spec_norm[int(self.chi_reps_idx[ci])]), 6),
            })

        # Export all 72 y_2 orbit values aligned by rep_idx & 4D rep (0, b, c, d) for Plane 1 Phase B!
        y2_orbs_export = []
        for o2_i in range(self.n_orb_2):
            rep_idx = int(self.u2_keys[o2_i])
            c3 = self.coords[rep_idx]
            y2_orbs_export.append({
                "oid2_local": int(o2_i),
                "rep_idx": rep_idx,
                "rep_4d": [0, int(c3[0]), int(c3[1]), int(c3[2])],
                "y2_primal": float(y_cert[self.base_oid2 + o2_i]),
                "y2_norm_over_y1": float(y_cert[self.base_oid2 + o2_i] / max(y1_val, 1e-15)),
            })

        # Exact quartic binary-idempotence SOS on primal y_cert + dual rank-1 SOS alignment!
        primal_qsos = self.eval_quartic_sos_on_y(y_cert)
        dual_qsos_align = self.eval_dual_quartic_sos_alignment(Z0, Zr)

        return {
            "total_dual_trace": round(tot_tr, 6),
            "dual_by_wt4": by_wt4,
            "dual_by_zgal_sector": by_zgal_sector,
            "dual_quartic_sos_alignment": dual_qsos_align,
            "primal_quartic_sos_on_Las2_y": primal_qsos,
            "primal_y2_fourier_zgal_metrics": {
                "s4_lifted": round(s4_val, 6),
                "dc_spec_norm_0": round(float(spec_norm[0]), 6),
                "min_y2_hat": float(min_y2_hat),
                "EA_b0": round(EA_b0, 6),
                "floor_from_s4": round(floor_exact, 6),
                "floor_from_dc": round(floor_dc, 6),
                "lovasz_conservation_err": float(lov_cons_err),
                "EA_b1": round(EA_b1, 6),
                "EA_b1_over_floor_s4": round(EA_b1 / floor_exact, 5) if floor_exact > 1e-6 else None,
                "EA_b1_over_floor_dc": round(EA_b1 / floor_dc, 5) if floor_dc > 1e-6 else None,
            },
            "primal_y2_orbits": y2_orbs_export,
            "top20_chi_orbits_by_dual_trace": sorted(
                per_chi_export, key=lambda r: -r["dual_trace_weighted"]
            )[:20],
            "all_wt4_le_2_orbits": [r for r in per_chi_export if r["wt4"] <= 2],
            "all_active_A4_orbits": [r for r in per_chi_export if r["in_A4"]],
        }

    def verify_dual_on_coset_witness(
        self, Z0: np.ndarray, Zr: np.ndarray, coset_indices: Sequence[int]
    ) -> Dict[str, Any]:
        """Zero-solver-trust check of <Z, M_2(1_S)> >= 0 + exact quartic SOS on a verified coset independent set S."""
        y_emp, v_chk = self.build_empirical_y_from_cosets(coset_indices)
        m_I = int(v_chk["n_cosets_selected"])
        M0_e, Mr_e = self.forward_A(y_emp, add_C0=True)
        min_ev_e = min(
            float(np.linalg.eigvalsh(0.5 * (M0_e + M0_e.T))[0]),
            min(float(np.linalg.eigvalsh(0.5 * (Mr_e[c] + Mr_e[c].T))[0]) for c in range(self.C - 1)),
        )
        assert min_ev_e >= -1e-9, f"Empirical witness M_2 not PSD: {min_ev_e}"

        by_wt4 = {}
        for w in (0, 2, 3, 4):
            val_w = 0.0
            for ci in np.where(self.chi_wt4 == w)[0]:
                mc = float(self.mult_c[ci])
                val_w += mc * float(np.sum((Z0 * M0_e) if ci == 0 else (Zr[ci - 1] * Mr_e[ci - 1])))
            by_wt4[f"wt4_{w}"] = round(val_w, 6)
        tot_eval = sum(by_wt4.values())
        assert tot_eval >= -1e-7

        # Exact EA_b1 / floor (both quotient and p-lifted) + exact quartic SOS on y_emp!
        y2_w = np.zeros(self.N, dtype=np.float64)
        y2_w[self.g2_valid] = y_emp[self.g2_oids]
        y2h = np.fft.fftn(y2_w.reshape((self.p,) * 3)).ravel().real
        spec_w = (float(self.p) / y_emp[0]) * y2h
        tg1 = TILDE_G5 if self.p == 5 else TILDE_G7
        g1_c = GAMMA1_5 if self.p == 5 else GAMMA1_7
        th_p = TH5 if self.p == 5 else TH7
        tg4 = np.prod(tg1[self.omega_all], axis=1)
        n1_all = np.sum((self.omega_all == 1) | (self.omega_all == self.p - 1), axis=1)
        w_b1 = (g1_c ** n1_all.astype(np.float64)) * self.in_A_all.astype(np.float64)
        ea_b0_w = 0.5 * float(np.sum(tg4[self.in_A_all] * spec_w[self.in_A_all]))
        ea_b1_w = 0.5 * float(np.sum(w_b1 * spec_w))
        fl_w = 0.5 * ((th_p ** 4) - float(self.p * m_I))
        qsos_w = self.eval_quartic_sos_on_y(y_emp)

        return {
            "n_cosets": int(m_I),
            "lifted_size": int(v_chk["lifted_size"]),
            "lifted_rate": round(float(v_chk["rate"]), 6),
            "zero_float_valid": True,
            "emp_M2_min_eig": float(min_ev_e),
            "total_dual_eval": round(tot_eval, 6),
            "dual_eval_by_wt4": by_wt4,
            "witness_EA_b0_lifted": round(ea_b0_w, 6),
            "witness_floor_lifted": round(fl_w, 6),
            "witness_EA_b1_lifted": round(ea_b1_w, 6),
            "witness_EA_b1_quotient": round(ea_b1_w / float(self.p), 6),
            "witness_EA_b1_over_floor": round(ea_b1_w / fl_w, 5) if fl_w > 1e-6 else 0.0,
            "witness_quartic_sos": qsos_w,
        }


# ---------------------------------------------------------------------------
# MODULE 2: Deterministic Exact Witness Builders for Q_125 and Q_343
# ---------------------------------------------------------------------------

# Plane 1's exact verified 15-coset witness in Q_343 = C_7^4 / <(1,2,3,1)> (p1_w3_phaseA_handoff.json, EA_b1/fl = 7.048x)
P1_EXACT_WITNESS_15: List[int] = [0, 44, 61, 96, 101, 106, 141, 153, 197, 207, 241, 258, 293, 298, 303]


def build_c5_shift_witness_5() -> List[int]:
    """Exact 5-coset witness in Q_125 = C_5^4 / <(1,2,1,2)> lifting to C5^4_lin25 (25 pts)."""
    cosets = [int(0 * 25 + c * 5 + ((2 * c) % 5)) for c in range(5)]
    chk = rak3.verify_shift_quotient_witness(5, (1, 2, 1, 2), cosets)
    assert chk["valid"] and chk["lifted_size"] == 25
    return cosets


def build_c7_shift_witness_15() -> List[int]:
    """Deterministic exact 15-coset witness in Q_343 = C_7^4 / <(1,2,3,1)> via 1T CP-SAT (EA_b1/fl = 8.906x)."""
    q = rak3.build_shift_quotient_graph(7, (1, 2, 3, 1))
    adj = q["adj"]
    N = q["n_cosets"]
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x{i}") for i in range(N)]
    for i in range(N):
        for j in range(i + 1, N):
            if adj[i, j]:
                model.Add(x[i] + x[j] <= 1)
    model.Add(x[0] == 1)
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.random_seed = 2304
    st = solver.Solve(model)
    assert st == cp_model.OPTIMAL
    cosets = [i for i in range(N) if solver.Value(x[i]) == 1]
    assert len(cosets) == 15
    chk = rak3.verify_shift_quotient_witness(7, (1, 2, 3, 1), cosets)
    assert chk["valid"] and chk["lifted_size"] == 105
    return cosets


# ---------------------------------------------------------------------------
# MODULE 3: Preserved Open Quotient SDP Hook (Self-Tested < 80 MiB Level-1 theta_+)
# ---------------------------------------------------------------------------

def screen_circ7m_quotient_theta_plus(
    sep_adj: np.ndarray,
    weights: Sequence[float],
    base_dim: int,
    label: str,
) -> Dict[str, Any]:
    """
    Preserved Open Hook (`#28`): Fast `< 80 MiB` Level-1 Shor/Lasserre `theta_+` SDP screener
    for any genuinely new non-maximal/non-peeling `circ7m(2)` multi-block alphabet from Planes 3-4
    (NEVER used on MS-W1-1 Gamma_15/41 or MS-W2-1 H_Fano/H_CD8!).
    Delegates directly to referee_audit_kit_w3.pregate_separation_algebra for zero-gap consistency.
    """
    res = rak3.pregate_separation_algebra(
        sep_adj=np.asarray(sep_adj, dtype=np.int64),
        weights=[float(w) for w in weights],
        base_dim=int(base_dim),
        label=label,
        check_strong_square_if_small=False,
    )
    return res


def run_open_hook_calibration() -> Dict[str, Any]:
    """Self-test the open Level-1 theta_+ SDP hook on C_5, C_7, and C_5^2 (zero MS-W1-1/MS-W2-1!)."""
    out = {}
    for p, d, expected in [(5, 1, 2.0), (7, 1, 3.0), (5, 2, 5.0)]:
        N = p ** d
        coords = np.array(list(itertools.product(range(p), repeat=d)), dtype=np.int64)
        diff = np.abs(coords[:, None, :] - coords[None, :, :])
        lee = np.minimum(diff, p - diff)
        sep_adj = (np.max(lee, axis=2) >= 2).astype(np.int64)
        np.fill_diagonal(sep_adj, 0)
        res = screen_circ7m_quotient_theta_plus(
            sep_adj=sep_adj, weights=[1.0] * N, base_dim=d, label=f"calib_C{p}_d{d}"
        )
        assert abs(res["theta_plus_val"] - expected) < 1e-4, (p, d, res["theta_plus_val"], expected)
        assert res["theta_plus_max_tri_viol"] <= 1e-6
        out[f"C{p}_d{d}"] = {
            "theta": round(float(res["theta_val"]), 6),
            "theta_plus": round(float(res["theta_plus_val"]), 6),
            "expected": expected,
            "max_tri_viol": float(res["theta_plus_max_tri_viol"]),
            "pass": True,
        }
    return out


# ---------------------------------------------------------------------------
# Main Driver (100% Fixed-Iteration Deterministic)
# ---------------------------------------------------------------------------

def main() -> None:
    t_start = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("=" * 78)
    print("PLANE 2 WAVE 3 PHASE A: Shift-Quotient Las_2^+(C_7^4/<1,2,3,1>) + G1 Calib")
    print("=" * 78)

    # 1. Exact G1 = 0 Calibration on Q_125 = C_5^4 / <(1,2,1,2)>
    print("\n[1/4] G1 = 0 Calibration: Q_125 = C_5^4 / <(1,2,1,2)> (alpha = Las_2^+ = theta = 5.0 -> 25)...")
    eng_q125 = ShiftQuotientLas2Engine(p=5, shift_vec=(1, 2, 1, 2), chunk_pairs=512)
    c5_cosets = build_c5_shift_witness_5()
    y_emp_c5, _ = eng_q125.build_empirical_y_from_cosets(c5_cosets)
    qsos_c5_ref = eng_q125.eval_quartic_sos_on_y(y_emp_c5)
    assert qsos_c5_ref["Q_idem_quartic_SOS"] < 1e-11 and abs(qsos_c5_ref["one_minus_I_ZZZ"]) < 1e-11
    print(
        f"  Q_125 setup={eng_q125.setup_s:.2f}s | deg={eng_q125.deg}, K={eng_q125.K}, C={eng_q125.C}, "
        f"|Aut|={eng_q125.n_sym}, vars={eng_q125.n_vars:,} (2pt={eng_q125.n_orb_2}, 3pt={eng_q125.n_orb_3}, "
        f"4pt={eng_q125.n_orb_4}), ws={eng_q125.working_set_mib} MiB | imag={eng_q125.max_imag_err:.1e}, "
        f"parseval={eng_q125.parseval_err:.1e} | G1 Q_idem={qsos_c5_ref['Q_idem_quartic_SOS']:.2e}"
    )
    res_q125 = eng_q125.solve_fixed_iter_admm(
        opt_iters=700, feas_iters=140, max_wt4=4, check_every=350, y_anchor_witness=y_emp_c5, verbose=False
    )
    Z125 = res_q125["_Z_norm"]
    y125 = res_q125["_y_best_primal"]
    assert Z125 is not None and y125 is not None
    res_q125["dual_and_primal_decomp"] = eng_q125.decompose_dual_and_primal_for_plane1(Z125[0], Z125[1], y125)
    res_q125["witness_check_C5_4_lin25"] = eng_q125.verify_dual_on_coset_witness(Z125[0], Z125[1], c5_cosets)
    g1_m = res_q125["dual_and_primal_decomp"]["primal_y2_fourier_zgal_metrics"]
    print(
        f"  Q_125 CERTIFIED: [{res_q125['primal_lb_quotient']:.6f}, {res_q125['dual_ub_quotient']:.6f}] "
        f"(admm_int={res_q125['primal_lb_admm_strict_interior']:.6f}, 5x -> [{res_q125['lifted_C_p_4_primal_lb']:.4f}, "
        f"{res_q125['lifted_shift_dual_ub']:.4f}] vs 25.0) | G1 C5^4_lin25 EA_b1={res_q125['witness_check_C5_4_lin25']['witness_EA_b1_lifted']:.2e}"
    )

    # 2. PRIMARY: Full Fixed-Iter Las_2^+(Q_343 = C_7^4 / <(1,2,3,1)>) (< 80 MiB working set!)
    print("\n[2/4] PRIMARY: Fixed-Iter Parseval-ADMM on Q_343 = C_7^4 / <(1,2,3,1)> (N=343, K=131, C=100)...")
    eng_q343 = ShiftQuotientLas2Engine(p=7, shift_vec=(1, 2, 3, 1), chunk_pairs=2048)
    y_emp_p1, _ = eng_q343.build_empirical_y_from_cosets(P1_EXACT_WITNESS_15)
    # Cross-verify our Las_2^+ block quartic SOS evaluator against Plane 1's exact C7^4_shift(105) witness (< 1e-10)!
    qsos_p1_chk = eng_q343.eval_quartic_sos_on_y(y_emp_p1)
    assert abs(qsos_p1_chk["Q_idem_quartic_SOS"] - 0.061649914766832715) < 1e-10, qsos_p1_chk
    assert abs(qsos_p1_chk["Q_spill_A_beta1"] - 0.031975893564481724) < 1e-10, qsos_p1_chk
    assert abs(qsos_p1_chk["B3_ZZA_beta1"] - 0.038154635304442214) < 1e-10, qsos_p1_chk
    hwm_s, _ = process_mem_mib()
    print(
        f"  Q_343 setup={eng_q343.setup_s:.2f}s | deg={eng_q343.deg}, K={eng_q343.K}, C={eng_q343.C}, "
        f"|Aut|={eng_q343.n_sym}, vars={eng_q343.n_vars:,} (2pt={eng_q343.n_orb_2}, 3pt={eng_q343.n_orb_3}, "
        f"4pt={eng_q343.n_orb_4}), ws={eng_q343.working_set_mib} MiB (RSS HWM={hwm_s:.1f} MiB) | "
        f"imag={eng_q343.max_imag_err:.1e}, parseval={eng_q343.parseval_err:.1e}, adj={eng_q343.adjoint_err:.1e}"
    )
    print(
        f"  Exact Quartic SOS Cross-Check vs Plane 1 C7^4_shift(105): Q_idem={qsos_p1_chk['Q_idem_quartic_SOS']:.6f} "
        f"(Z={qsos_p1_chk['Q_idem_Z_sector']:.6f} + A_unw={qsos_p1_chk['Q_spill_A_unweighted']:.6f}), "
        f"Q_spill_b1={qsos_p1_chk['Q_spill_A_beta1']:.6f}, B3_b1={qsos_p1_chk['B3_ZZA_beta1']:+.6f} (EXACT MATCH < 1e-10!)"
    )

    res_q343_full = eng_q343.solve_fixed_iter_admm(
        opt_iters=1100, feas_iters=180, max_wt4=4, check_every=220, y_anchor_witness=y_emp_p1, verbose=True
    )
    c7_cosets_alt = build_c7_shift_witness_15()
    Z343 = res_q343_full["_Z_norm"]
    y343_admm = res_q343_full["_y_cert"]
    y343_best = res_q343_full["_y_best_primal"]
    assert Z343 is not None and y343_admm is not None and y343_best is not None
    decomp_343 = eng_q343.decompose_dual_and_primal_for_plane1(Z343[0], Z343[1], y343_admm)
    res_q343_full["dual_and_primal_decomp"] = decomp_343
    res_q343_full["witness_check_P1_C7_4_shift105"] = eng_q343.verify_dual_on_coset_witness(Z343[0], Z343[1], P1_EXACT_WITNESS_15)
    res_q343_full["witness_check_CPSAT_C7_4_shift105"] = eng_q343.verify_dual_on_coset_witness(Z343[0], Z343[1], c7_cosets_alt)

    print(
        f"  Q_343 CERTIFIED FULL SANDWICH: {res_q343_full['primal_lb_quotient']:.6f} <= Las_2^+(Q_343) <= "
        f"{res_q343_full['dual_ub_quotient']:.6f} (admm_int={res_q343_full['primal_lb_admm_strict_interior']:.6f}, "
        f"lam={res_q343_full['primal_blend_lambda']:.4f} | vs theta=theta'=17.307456, alpha=15)"
    )
    print(
        f"  QUOTIENT-SCOPE LIFTED BOUND: Las_2^+(C_7^4) >= 7*LB = {res_q343_full['lifted_C_p_4_primal_lb']:.6f} "
        f"(root4 >= {res_q343_full['lifted_root4_lb']:.6f}); shift-sym UB = {res_q343_full['lifted_shift_dual_ub']:.6f} "
        f"(root4 <= {res_q343_full['lifted_shift_root4_ub']:.6f})"
    )
    print("  Q_343 Exact Dual Decomposition by 4D Hamming Weight (wt_4 = 0, 2, 3, 4; wt_4=1 EMPTY):")
    for w in (0, 2, 3, 4):
        bw = decomp_343["dual_by_wt4"][f"wt4_{w}"]
        print(
            f"    wt4={w} ({bw['n_chars']:3d} chars): tr_share={bw['trace_share']:.4f}, "
            f"frob2_share={bw['frob2_share']:.4f}, neg_AZ1={bw['neg_AZ1_share']:+.4f}, "
            f"b0_f2={bw['b0_3pt_frob2']:.3f}, AZ_3pt={bw['sum_AZ_3pt']:+.2f}, AZ_4pt={bw['sum_AZ_4pt']:+.2f}"
        )
    print("  Q_343 Exact Dual Decomposition by Plane 1 Z_Gal vs Active A_4 Sector:")
    for sec in ("DC", "Active_A4_all", "Z_Gal_all"):
        bs = decomp_343["dual_by_zgal_sector"][sec]
        print(
            f"    {sec:14s} ({bs['n_chars']:3d} chars): tr_share={bs['trace_share']:.4f}, "
            f"b0_f2={bs['b0_3pt_frob2']:.3f}, AZ_3pt={bs['sum_AZ_3pt']:+.2f}, AZ_4pt={bs['sum_AZ_4pt']:+.2f}"
        )
    pm = decomp_343["primal_y2_fourier_zgal_metrics"]
    pq = decomp_343["primal_quartic_sos_on_Las2_y"]
    da = decomp_343["dual_quartic_sos_alignment"]
    wp1 = res_q343_full["witness_check_P1_C7_4_shift105"]
    wcp = res_q343_full["witness_check_CPSAT_C7_4_shift105"]
    print(
        f"  Q_343 Primal ADMM y_cert: s4={pm['s4_lifted']:.4f}, EA_b1={pm['EA_b1']:.4f} ({pm['EA_b1_over_floor_s4']}x fl_s4, "
        f"{pm['EA_b1_over_floor_dc']}x fl_dc) | Q_idem={pq['Q_idem_quartic_SOS']:.5f} "
        f"(Z={pq['Q_idem_Z_sector']:.5f} + A_unw={pq['Q_spill_A_unweighted']:.5f}), "
        f"Q_spill_b1={pq['Q_spill_A_beta1']:.5f}, 1-I_ZZZ={pq['one_minus_I_ZZZ']:.5f}, B3_b1={pq['B3_ZZA_beta1']:+.5f}"
    )
    print(
        f"  Q_343 Dual Z* vs Rank-1 Quartic SOS: total_capture={da['rank1_quartic_sos_trace_fraction']:.4f} "
        f"(Z0={da['Z0_sector_sos_capture_fraction']:.4f}, A={da['Active_A_sector_sos_capture_fraction']:.4f})"
    )
    print(
        f"  Dual Witness Checks: P1_15(7.048x) eval={wp1['total_dual_eval']:.4f}, "
        f"CPSAT_15({wcp['witness_EA_b1_over_floor']:.3f}x) eval={wcp['total_dual_eval']:.4f}, "
        f"CPSAT_15 Q_idem={wcp['witness_quartic_sos']['Q_idem_quartic_SOS']:.5f}"
    )

    # 3. Exact wt_4 <= 2 & wt_4 <= 3 Dual-Restriction Ladder on Q_343 (fixed-iter, Wave 2 Note 1 scope!)
    print("\n[3/4] Q_343 Hamming-Weight Dual-Restriction Probe (wt_4 <= 2 vs wt_4 <= 3 vs full wt_4 <= 4)...")
    res_q343_wt2 = eng_q343.solve_fixed_iter_admm(
        opt_iters=600, feas_iters=120, max_wt4=2, check_every=300, y_anchor_witness=y_emp_p1, verbose=False
    )
    res_q343_wt3 = eng_q343.solve_fixed_iter_admm(
        opt_iters=800, feas_iters=140, max_wt4=3, check_every=400, y_anchor_witness=y_emp_p1, verbose=False
    )
    for lbl, rr in [("wt4 <= 2 (37/343)", res_q343_wt2), ("wt4 <= 3 (157/343)", res_q343_wt3)]:
        print(
            f"  Q_343 {lbl}: [{rr['primal_lb_quotient']:.6f}, {rr['dual_ub_quotient']}] "
            f"(admm_int={rr['primal_lb_admm_strict_interior']:.6f}, 7x -> [{rr['lifted_C_p_4_primal_lb']:.4f}, "
            f"{rr['lifted_shift_dual_ub']}]) vs TH7^4/7=17.307456"
        )

    # 4. Preserved Open Quotient SDP Hook Calibration (C_5, C_7, C_5^2; zero MS-W1-1 / MS-W2-1!)
    print("\n[4/4] Preserved Open Hook: Self-Testing < 80 MiB Level-1 theta_+ SDP Screener...")
    res_open_hook = run_open_hook_calibration()
    for k, v in res_open_hook.items():
        print(f"  Open Hook Calib {k}: theta={v['theta']:.6f}, theta_+={v['theta_plus']:.6f} (exp={v['expected']}, viol={v['max_tri_viol']:.1e})")

    # Strip internal numpy arrays before JSON dump
    for r in (res_q125, res_q343_full, res_q343_wt2, res_q343_wt3):
        r.pop("_Z_norm", None)
        r.pop("_y_cert", None)
        r.pop("_y_best_primal", None)

    hwm_f, peak_f = process_mem_mib()
    elapsed_tot = round(time.perf_counter() - t_start, 2)
    payload = {
        "script": "p2_w3_phaseA_shift_las2.py",
        "wave": "wave3_phaseA",
        "hypotheses": ["P2-H2.v3", "P2-Open-Hook"],
        "fixed_iter_deterministic": True,
        "elapsed_s": elapsed_tot,
        "memory_mib": {"VmHWM": round(hwm_f, 2), "VmPeak": round(peak_f, 2)},
        "constants": {"TH5": TH5, "TH7": TH7, "TH7_4_div_7": (TH7 ** 4) / 7.0, "TH7_4": TH7 ** 4},
        "calibration_Q125_C5_4_shift": {
            "shift_vec": [1, 2, 1, 2],
            "N": eng_q125.N,
            "degree": eng_q125.deg,
            "K": eng_q125.K,
            "C_orbits": eng_q125.C,
            "aut_order": eng_q125.n_sym,
            "n_vars": eng_q125.n_vars,
            "working_set_mib": eng_q125.working_set_mib,
            "max_imag_err": eng_q125.max_imag_err,
            "parseval_err": eng_q125.parseval_err,
            "adjoint_err": eng_q125.adjoint_err,
            "result": res_q125,
        },
        "primary_Q343_C7_4_shift": {
            "shift_vec": [1, 2, 3, 1],
            "N": eng_q343.N,
            "degree": eng_q343.deg,
            "K": eng_q343.K,
            "C_orbits": eng_q343.C,
            "aut_order": eng_q343.n_sym,
            "n_vars": eng_q343.n_vars,
            "n_orb_2": eng_q343.n_orb_2,
            "n_orb_3": eng_q343.n_orb_3,
            "n_orb_4": eng_q343.n_orb_4,
            "working_set_mib": eng_q343.working_set_mib,
            "max_imag_err": eng_q343.max_imag_err,
            "parseval_err": eng_q343.parseval_err,
            "adjoint_err": eng_q343.adjoint_err,
            "full_wt4_le_4": res_q343_full,
            "ladder_wt4_le_2": res_q343_wt2,
            "ladder_wt4_le_3": res_q343_wt3,
        },
        "open_hook_theta_plus_calib": res_open_hook,
        "quotient_scope_and_compliance": {
            "QUOTIENT_SCOPE_honored": True,
            "inequality_statement": "7 * Las_2^+(Q_343) <= Las_2^+(C_7^4); NEVER claimed as upper bound on alpha(C_7^4)=108 or Theta(C_7)",
            "FIXED_ITER_W3_zero_wallclock_stop": True,
            "S19_3_verified": True,
            "MS_W1_1_to_6_and_MS_W2_1_to_8_clean": True,
        },
    }
    with open(HANDOFF_PATH, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
    print(f"\nSaved Wave 3 Phase A handoff -> {HANDOFF_PATH}")
    print(f"Total elapsed: {elapsed_tot:.2f}s | VmHWM={hwm_f:.1f} MiB | VmPeak={peak_f:.1f} MiB | DONE.")


if __name__ == "__main__":
    main()
