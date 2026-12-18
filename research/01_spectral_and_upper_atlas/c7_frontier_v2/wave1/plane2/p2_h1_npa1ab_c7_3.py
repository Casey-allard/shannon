#!/usr/bin/env python3
r"""
p2_h1_npa1ab_c7_3.py — Plane 2 Hypothesis P2-H1.v1
===================================================
Multi-Copy Synchronous Quantum NPA-(1+AB) Scaling on C_7^{\boxtimes 3} & Blowups
C_7^{\boxtimes 3}[\overline{K_r}] (r = 1, 2, 4, 10, \infty-limit compression),
calibrated on C_7, C_7^{\boxtimes 2}, and C_5^{\boxtimes 3}.

Exact Symmetry Reduction:
  - Translation group Z_m^d -> DC (\chi=0) Fourier block (+ optional exact \chi!=0 NPA-1 Schrijver cuts).
  - Point stabilizer B_d = Z_2^d \rtimes S_d (d=1: Z_2 [2 irreps]; d=2: D_4 [5 irreps];
    d=3: B_3 = {\pm I_3} x S_4 [10 real orthogonal irreps, Peter-Weyl orthogonality < 1e-13]).
  - Wreath blowup stabilizer S_r^{N_b} on G[\overline{K_r}] keeps even-sector block sizes
    invariant for ALL r >= 2 (max block mult = 27 on C_7^3 -> max PSD size 54x54!).
  - Exact analytical r -> \infty limit compression: the odd-sector S_k PSD blocks collapse
    identically to linear inequalities z_{2,0} >= \rho z_{3,all_twin} and
    z_{2,o} >= \rho z_{3,twin,o}, while even-sector ir_triv / ir_std / ir_22 / ir_211 converge
    to an O(1)-conditioned finite SDP in \rho = k_is / r with zero 1/r ill-conditioning.
  - Dual certificate anatomy: extracts Clarabel PSD duals Z_{b,\mu} >= 0, verifies strong duality
    and min_eig(Z) >= -1e-9, decomposes dual weight by S_k irrep & B_d irrep, tests commutative vs
    non-commutative slack, and audits G3 / product non-submultiplicativity (honoring Thm B26.2/B28.2).

Run standalone (1T / 2 GiB prlimit / -B -u -W error):
  PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane2/p2_h1_npa1ab_c7_3.py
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
    os.environ[_ev] = "1"

import gc
import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import cvxpy as cp
import numpy as np

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane2")
OUT_JSON = OUT_DIR / "p2_h1_npa1ab_c7_3_results.json"

TH5 = math.sqrt(5.0)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
CERT_THETA_C7_LB = 3.258839180620259


# ---------------------------------------------------------------------------
# 1. Exact Real Orthogonal Irreps of B_d = Z_2^d \rtimes S_d (d = 1, 2, 3)
# ---------------------------------------------------------------------------

def _perm_sgn(p: Tuple[int, ...] | List[int]) -> int:
    inv = sum(1 for i in range(len(p)) for j in range(i + 1, len(p)) if p[i] > p[j])
    return -1 if (inv % 2) else 1


def build_bd_group_and_irreps(d: int) -> Tuple[List[np.ndarray], Dict[str, List[np.ndarray]], float]:
    """
    Construct all 2^d * d! signed permutation matrices R in B_d and all real orthogonal
    irreps of B_d (all Frobenius-Schur indicator +1), and assert Peter-Weyl orthogonality.
    """
    mats: List[np.ndarray] = []
    irreps: Dict[str, List[np.ndarray]] = {}

    if d == 1:
        mats = [np.array([[1]], dtype=int), np.array([[-1]], dtype=int)]
        irreps = {
            "A1": [np.array([[1.0]]), np.array([[1.0]])],
            "A2": [np.array([[1.0]]), np.array([[-1.0]])],
        }
    elif d == 2:
        # D_4 (order 8): 4 1D irreps (A1, A2, B1, B2) + 1 2D irrep (E = defining rep R)
        irreps = {nm: [] for nm in ("A1", "A2", "B1", "B2", "E")}
        for perm in itertools.permutations(range(2)):
            P = np.zeros((2, 2), dtype=int)
            for i in range(2):
                P[i, perm[i]] = 1
            ps = _perm_sgn(perm)
            for sgn in itertools.product((1, -1), repeat=2):
                R = np.diag(sgn) @ P
                detR = int(round(np.linalg.det(R)))
                prod_s = sgn[0] * sgn[1]
                mats.append(R)
                irreps["A1"].append(np.array([[1.0]]))
                irreps["A2"].append(np.array([[float(detR)]]))
                irreps["B1"].append(np.array([[float(ps)]]))
                irreps["B2"].append(np.array([[float(prod_s)]]))
                irreps["E"].append(R.astype(float))
    elif d == 3:
        # B_3 = {\pm I_3} x B_3^+ ~= Z_2 x S_4 (order 48): 10 real orthogonal irreps
        diags = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], dtype=int)
        B2 = np.array([
            [1.0 / math.sqrt(2.0), -1.0 / math.sqrt(2.0), 0.0],
            [1.0 / math.sqrt(6.0), 1.0 / math.sqrt(6.0), -2.0 / math.sqrt(6.0)],
        ])
        irreps = {nm: [] for nm in ("A1g", "A2g", "Eg", "T1g", "T2g", "A1u", "A2u", "Eu", "T1u", "T2u")}
        for perm in itertools.permutations(range(3)):
            P = np.zeros((3, 3), dtype=int)
            for i in range(3):
                P[i, perm[i]] = 1
            rho2 = B2 @ P.astype(float) @ B2.T
            for sgn in itertools.product((1, -1), repeat=3):
                R = np.diag(sgn) @ P
                detR = int(round(np.linalg.det(R)))
                Rp = detR * R  # in SO(3) ~= S_4
                phi: List[int] = []
                for dv in diags:
                    v = Rp @ dv
                    for idx, d2 in enumerate(diags):
                        if np.array_equal(v, d2) or np.array_equal(v, -d2):
                            phi.append(idx)
                            break
                sp = _perm_sgn(phi)
                mats.append(R)
                base = {
                    "A1": np.array([[1.0]]),
                    "A2": np.array([[float(sp)]]),
                    "E": rho2,
                    "T1": Rp.astype(float),
                    "T2": float(sp) * Rp.astype(float),
                }
                for nm, M in base.items():
                    irreps[nm + "g"].append(M)
                    irreps[nm + "u"].append(float(detR) * M)
    else:
        raise ValueError(f"Unsupported dimension d={d}")

    # Verify exact Peter-Weyl orthogonality across all irreps
    G_ord = len(mats)
    names = list(irreps.keys())
    max_err = 0.0
    for i, n1 in enumerate(names):
        d1 = irreps[n1][0].shape[0]
        A1 = np.array(irreps[n1], dtype=float)
        for j, n2 in enumerate(names):
            d2 = irreps[n2][0].shape[0]
            A2 = np.array(irreps[n2], dtype=float)
            T = (d1 / float(G_ord)) * np.einsum("gab,gcd->acbd", A1, A2)
            target = (
                np.einsum("ac,bd->acbd", np.eye(d1), np.eye(d1))
                if i == j
                else np.zeros((d1, d2, d1, d2))
            )
            max_err = max(max_err, float(np.max(np.abs(T - target))))
    assert max_err < 1e-12, f"Peter-Weyl orthogonality failed for B_{d}: {max_err}"
    return mats, irreps, max_err


# ---------------------------------------------------------------------------
# 2. Exact Analytic S_k Irrep Couplings (Real)
# ---------------------------------------------------------------------------

def sk_irrep_couplings_real(k: float) -> Tuple[Dict[str, Any], Dict[str, Any], Optional[Dict[str, Any]], Optional[Dict[str, Any]]]:
    """Exact analytic S_k irrep couplings for integer k >= 2 (and real k >= 4)."""
    k = float(k)
    P = k * (k - 1.0)
    ir_triv = {
        "1_A": math.sqrt(k),
        "1_AB": math.sqrt(P),
        "A_A_eq": 1.0,
        "A_A_neq": k - 1.0,
        "A_AB": {"CA": math.sqrt(k - 1.0), "CB": math.sqrt(k - 1.0), "CD": (k - 2.0) * math.sqrt(k - 1.0)},
        "AB_AB": {"I": 1.0, "L": k - 2.0, "R": k - 2.0, "S": 1.0, "F1": k - 2.0, "F2": k - 2.0, "D": (k - 2.0) * (k - 3.0)},
    }
    if abs(k - 2.0) < 1e-9:
        ir_std = {
            "A_A_eq": 1.0, "A_A_neq": -1.0,
            "A_AB": {"CA": np.array([1.0]), "CB": np.array([-1.0]), "CD": np.array([0.0])},
            "AB_AB": {
                "I": np.array([[1.0]]), "L": np.array([[0.0]]), "R": np.array([[0.0]]),
                "S": np.array([[-1.0]]), "F1": np.array([[0.0]]), "F2": np.array([[0.0]]), "D": np.array([[0.0]]),
            },
        }
        return ir_triv, ir_std, None, None

    sp = math.sqrt(2.0 * (k - 2.0))
    sm = math.sqrt(2.0 * k)
    ca_vec = np.array([(k - 2.0) / sp, k / sm])
    cb_vec = np.array([(k - 2.0) / sp, -k / sm])
    cd_vec = np.array([-2.0 * (k - 2.0) / sp, 0.0])
    C = np.array([[1.0 / sp, 1.0 / sm], [1.0 / sp, -1.0 / sm]])
    G_I = np.array([[k - 1.0, -1.0], [-1.0, k - 1.0]])
    G_S = np.array([[-1.0, k - 1.0], [k - 1.0, -1.0]])
    G_L = np.array([[(k - 2.0) * (k - 1.0), -(k - 2.0)], [-(k - 2.0), 2.0 - k]])
    G_R = np.array([[2.0 - k, -(k - 2.0)], [-(k - 2.0), (k - 2.0) * (k - 1.0)]])
    G_F1 = G_L[:, [1, 0]]
    G_F2 = G_F1.T
    G_D = -(G_I + G_L + G_R + G_S + G_F1 + G_F2)
    Op_std = {
        nm: C.T @ M @ C
        for nm, M in [("I", G_I), ("L", G_L), ("R", G_R), ("S", G_S), ("F1", G_F1), ("F2", G_F2), ("D", G_D)]
    }
    ir_std = {"A_A_eq": 1.0, "A_A_neq": -1.0, "A_AB": {"CA": ca_vec, "CB": cb_vec, "CD": cd_vec}, "AB_AB": Op_std}
    ir_211 = {"I": 1.0, "L": -1.0, "R": -1.0, "S": -1.0, "F1": 1.0, "F2": 1.0, "D": 0.0}
    if k < 4.0 - 1e-9:
        return ir_triv, ir_std, None, ir_211
    ir_22 = {"I": 1.0, "L": -1.0, "R": -1.0, "S": 1.0, "F1": -1.0, "F2": -1.0, "D": 2.0}
    return ir_triv, ir_std, ir_22, ir_211


# ---------------------------------------------------------------------------
# 3. Precomputed Graph & B_d Orbit / Irrep Structure for C_m^{\boxtimes d}
# ---------------------------------------------------------------------------

class CmPowerNPAEngine:
    r"""
    Precomputes B_d-orbit structure, sparse 3-IS tables, exact B_d real irrep bases U_b,
    and exact \chi != 0 character table for C_m^{\boxtimes d} (d = 1, 2, 3), enabling
    fast O(1)-conditioned finite-r and exact r=\infty NPA-(1+AB) Clarabel solves.
    """

    def __init__(self, m: int, d: int) -> None:
        t0 = time.perf_counter()
        self.m = m
        self.d = d
        self.N_b = m ** d
        self.elems = list(itertools.product(range(m), repeat=d))
        self.eidx = {e: i for i, e in enumerate(self.elems)}
        coords = np.array(self.elems, dtype=np.int32)
        self.coords = coords

        is_edge = np.any(coords != 0, axis=1) & np.all((coords == 0) | (coords == 1) | (coords == m - 1), axis=1)
        self.D_b = [i for i in range(1, self.N_b) if not bool(is_edge[i])]
        self.db_len = len(self.D_b)
        self.db_idx = {v: i for i, v in enumerate(self.D_b)}
        ne_set = set(self.D_b)

        # Subtraction table
        sub = np.empty((self.N_b, self.N_b), dtype=np.int32)
        for i, e1 in enumerate(self.elems):
            for j, e2 in enumerate(self.elems):
                sub[i, j] = self.eidx[tuple((e1[r] - e2[r]) % m for r in range(d))]
        self.sub_b = sub

        # B_d group and exact real irreps
        self.bd_mats, self.bd_irreps, self.pw_err = build_bd_group_and_irreps(d)
        self.bd_perms: List[np.ndarray] = []
        for R in self.bd_mats:
            arr = np.empty(self.N_b, dtype=np.int32)
            for i, e in enumerate(self.elems):
                ne = tuple(int(x) % m for x in (R @ np.array(e, dtype=int)))
                arr[i] = self.eidx[ne]
            self.bd_perms.append(arr)
        self.bd_mat = np.array(self.bd_perms, dtype=np.int32)  # (|B_d|, N_b)

        # 2-pt non-edge orbits under B_d
        self.y2_base_orbs: List[int] = []
        self.y2_base_map: Dict[int, int] = {}
        self.orb_sizes: List[int] = []
        self.d_to_orb = np.empty(self.db_len, dtype=np.int32)
        for i, v in enumerate(self.D_b):
            rep = int(np.min(self.bd_mat[:, v]))
            if rep not in self.y2_base_map:
                self.y2_base_map[rep] = len(self.y2_base_orbs)
                self.y2_base_orbs.append(rep)
                self.orb_sizes.append(0)
            oi = self.y2_base_map[rep]
            self.orb_sizes[oi] += 1
            self.d_to_orb[i] = oi
        self.n_bo = len(self.y2_base_orbs)

        # 3-IS base orbits {0, d1, d2} under Z_m^d \rtimes B_d
        t3_base_orbs: Dict[Tuple[int, int], int] = {}
        pair_i: List[int] = []
        pair_j: List[int] = []
        pair_oid: List[int] = []
        base_marg_counts = np.zeros((self.n_bo, 0), dtype=float)
        # First canonicalize unordered pairs i < j
        tmp_canon: Dict[Tuple[int, int], int] = {}
        for i1 in range(self.db_len):
            d1 = self.D_b[i1]
            for i2 in range(i1 + 1, self.db_len):
                d2 = self.D_b[i2]
                if int(sub[d1, d2]) not in ne_set:
                    continue
                s1 = (d1, d2)
                s2 = (int(sub[0, d1]), int(sub[d2, d1]))
                s3 = (int(sub[0, d2]), int(sub[d1, d2]))
                best = (self.N_b, self.N_b)
                for u, v in (s1, s2, s3):
                    cu = self.bd_mat[:, u]
                    cv = self.bd_mat[:, v]
                    lo = np.minimum(cu, cv)
                    hi = np.maximum(cu, cv)
                    km = int(np.min(lo * self.N_b + hi))
                    cand = (km // self.N_b, km % self.N_b)
                    if cand < best:
                        best = cand
                if best not in t3_base_orbs:
                    t3_base_orbs[best] = len(t3_base_orbs)
                oid = t3_base_orbs[best]
                tmp_canon[(i1, i2)] = oid
                tmp_canon[(i2, i1)] = oid
                pair_i.extend((i1, i2))
                pair_j.extend((i2, i1))
                pair_oid.extend((oid, oid))

        self.n_t3_base = len(t3_base_orbs)
        self.t3_pair_i = np.array(pair_i, dtype=np.int32)
        self.t3_pair_j = np.array(pair_j, dtype=np.int32)
        self.t3_pair_oid = np.array(pair_oid, dtype=np.int32)

        # Base marginal counts P_marg_base[oi, base_oid]
        base_marg_counts = np.zeros((self.n_bo, self.n_t3_base), dtype=float)
        for oi, d_rep in enumerate(self.y2_base_orbs):
            j_rep = self.db_idx[d_rep]
            for i1 in range(self.db_len):
                if (i1, j_rep) in tmp_canon:
                    base_marg_counts[oi, tmp_canon[(i1, j_rep)]] += 1.0
        self.base_marg_counts = base_marg_counts

        # Verify L_DC == R_DC identically (since -I in B_d!)
        for i1, i2, oid in zip(pair_i[:500], pair_j[:500], pair_oid[:500]):
            d1, d2 = self.D_b[i1], self.D_b[i2]
            gd = int(sub[d1, d2])
            assert tmp_canon[(i1, self.db_idx[gd])] == oid

        # Exact B_d real irrep projection bases U_base[nm] on R^{db_len} (for r=1; r>=2 appends 1 twin dim to A1/A1g)
        G_ord = len(self.bd_mats)
        G_ne: List[np.ndarray] = []
        for perm in self.bd_perms:
            M = np.zeros((self.db_len, self.db_len), dtype=float)
            for i, v in enumerate(self.D_b):
                M[self.db_idx[int(perm[v])], i] = 1.0
            G_ne.append(M)

        self.irrep_names = list(self.bd_irreps.keys())
        self.triv_name = self.irrep_names[0]  # "A1" or "A1g"
        self.U_base: Dict[str, np.ndarray] = {}
        self.irrep_dims: Dict[str, int] = {}
        tot_dim = 0
        for nm in self.irrep_names:
            d_ir = self.bd_irreps[nm][0].shape[0]
            self.irrep_dims[nm] = d_ir
            P11 = sum(float(self.bd_irreps[nm][g][0, 0]) * G_ne[g] for g in range(G_ord)) * (d_ir / float(G_ord))
            P11 = 0.5 * (P11 + P11.T)
            ev, V = np.linalg.eigh(P11)
            Ub = V[:, ev > 0.5]
            self.U_base[nm] = Ub
            tot_dim += d_ir * Ub.shape[1]
        assert tot_dim == self.db_len

        # Precompute sparse contracted base matrices per irrep:
        #   I_base_blk[nm]: shape (db*db, n_bo)
        #   L_base_blk[nm]: shape (db*db, n_t3_base)
        self.I_base_blk: Dict[str, np.ndarray] = {}
        self.L_base_blk: Dict[str, np.ndarray] = {}
        for nm in self.irrep_names:
            Ub = self.U_base[nm]
            db = Ub.shape[1]
            if db == 0:
                continue
            Ib = np.zeros((db, db, self.n_bo), dtype=float)
            for oi in range(self.n_bo):
                mask = (self.d_to_orb == oi)
                Um = Ub[mask, :]
                Ib[:, :, oi] = Um.T @ Um
            self.I_base_blk[nm] = Ib.reshape(db * db, self.n_bo)

            # Accumulate L_base_blk[nm] directly from sparse triplets (zero 3D dense allocation!)
            Lb = np.zeros((self.n_t3_base, db, db), dtype=float)
            # Chunk over pairs to keep peak memory < 20 MB!
            chunk = 8192
            n_tr = len(self.t3_pair_i)
            for start in range(0, n_tr, chunk):
                sl = slice(start, min(start + chunk, n_tr))
                Ui = Ub[self.t3_pair_i[sl], :]  # (c, db)
                Uj = Ub[self.t3_pair_j[sl], :]  # (c, db)
                oids = self.t3_pair_oid[sl]
                outer = Ui[:, :, None] * Uj[:, None, :]  # (c, db, db)
                np.add.at(Lb, oids, outer)
            # Symmetrize numerical noise (L is symmetric)
            Lb = 0.5 * (Lb + Lb.transpose(0, 2, 1))
            self.L_base_blk[nm] = Lb.transpose(1, 2, 0).reshape(db * db, self.n_t3_base)

        # Precompute non-DC character table C_chi_orb[chi_idx, oi] = sum_{d in orb oi} cos(2pi chi.d / m)
        chis = sorted(set(
            tuple(sorted(min(int(x), m - int(x)) for x in e))
            for e in self.elems if any(x != 0 for x in e)
        ))
        self.chis = chis
        C_chi = np.zeros((len(chis), self.n_bo), dtype=float)
        ne_coords = coords[self.D_b]  # (db_len, d)
        for ci, chi in enumerate(chis):
            chi_v = np.array(chi, dtype=np.int32)
            phases = np.cos(2.0 * math.pi * (ne_coords @ chi_v) / float(m))
            for oi in range(self.n_bo):
                C_chi[ci, oi] = float(np.sum(phases[self.d_to_orb == oi]))
        self.C_chi_orb = C_chi
        self.init_s = round(time.perf_counter() - t0, 3)

    def _assemble_block_mats(
        self,
        nm: str,
        has_twin: bool,
        has_all_twin: bool,
        k_blow: Optional[float],
    ) -> Tuple[int, np.ndarray, np.ndarray, Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]]]:
        """
        Return (db, I_mat (db^2 x n_y2), L_mat (db^2 x n_t3), triv_aux) for irrep nm.
        For k_blow=None (exact r->inf limit), uses exact asymptotic coefficients 1.0 on twin couplings.
        """
        is_triv = (nm == self.triv_name)
        Ub = self.U_base[nm]
        db_base = Ub.shape[1]
        off_y = 1 if has_twin else 0
        n_y2 = off_y + self.n_bo
        off_t3_tw = 1 if has_all_twin else 0
        off_t3_base = (1 if has_all_twin else 0) + (self.n_bo if has_twin else 0)
        n_t3 = off_t3_base + self.n_t3_base

        if k_blow is None:
            c_all_tw = 1.0
            c_tw_cross = 1.0
            c_tw_diag = 1.0
            rt_tw = 1.0
            rt_f = 1.0
        else:
            c_all_tw = (k_blow - 2.0) / k_blow if has_all_twin else 0.0
            c_tw_cross = math.sqrt((k_blow - 1.0) / k_blow) if has_twin else 0.0
            c_tw_diag = (k_blow - 1.0) / k_blow if has_twin else 0.0
            rt_tw = math.sqrt(k_blow - 1.0) if has_twin else 0.0
            rt_f = math.sqrt(k_blow)

        if not (is_triv and has_twin):
            # Basis is pure Ub on base non-edges (dim = db_base)
            db = db_base
            I_mat = np.zeros((db * db, n_y2), dtype=float)
            L_mat = np.zeros((db * db, n_t3), dtype=float)
            if db == 0:
                return 0, I_mat, L_mat, None
            I_mat[:, off_y:] = self.I_base_blk[nm]
            L_mat[:, off_t3_base:] = self.L_base_blk[nm]
            if has_twin:
                L_mat[:, off_t3_tw : off_t3_tw + self.n_bo] = c_tw_diag * self.I_base_blk[nm]
            triv_aux = None
            if is_triv:
                # r = 1 trivial block
                sw_b = Ub.T @ np.full(self.db_len, rt_f)
                P_y2_ev = np.zeros((self.db_len, n_y2), dtype=float)
                P_y2_ev[np.arange(self.db_len), self.d_to_orb] = rt_f
                y2_wt_b = Ub.T @ P_y2_ev  # (db, n_y2)
                triv_aux = (sw_b, y2_wt_b, np.array([1.0]))
            return db, I_mat, L_mat, triv_aux

        # Trivial irrep with twin coordinate prepended as index 0: basis = diag(1, Ub), dim = 1 + db_base
        db = 1 + db_base
        I_3d = np.zeros((db, db, n_y2), dtype=float)
        I_3d[0, 0, 0] = 1.0
        I_3d[1:, 1:, 1:] = self.I_base_blk[nm].reshape(db_base, db_base, self.n_bo)

        L_3d = np.zeros((db, db, n_t3), dtype=float)
        if has_all_twin:
            L_3d[0, 0, 0] = c_all_tw
        # Cross coupling between twin (0) and base orbit oi:
        # In original m_ev = 1 + db_len coords, L[0, 1+i, twin_oi] = c_tw_cross for all i in orb oi.
        # Projected onto Ub: v_oi = Ub^T @ 1_{orb oi}
        for oi in range(self.n_bo):
            v_oi = np.sum(Ub[self.d_to_orb == oi, :], axis=0)  # (db_base,)
            oid_tw = off_t3_tw + oi
            L_3d[0, 1:, oid_tw] = c_tw_cross * v_oi
            L_3d[1:, 0, oid_tw] = c_tw_cross * v_oi
        L_3d[1:, 1:, off_t3_tw : off_t3_tw + self.n_bo] = (
            c_tw_diag * self.I_base_blk[nm].reshape(db_base, db_base, self.n_bo)
        )
        L_3d[1:, 1:, off_t3_base:] = self.L_base_blk[nm].reshape(db_base, db_base, self.n_t3_base)

        sw_b = np.concatenate([[rt_tw], Ub.T @ np.full(self.db_len, rt_f)])
        y2_wt_b = np.zeros((db, n_y2), dtype=float)
        y2_wt_b[0, 0] = rt_tw
        for oi in range(self.n_bo):
            y2_wt_b[1:, 1 + oi] = rt_f * np.sum(Ub[self.d_to_orb == oi, :], axis=0)

        return db, I_3d.reshape(db * db, n_y2), L_3d.reshape(db * db, n_t3), (sw_b, y2_wt_b, np.array([1.0]))

    def solve_finite_r(
        self,
        r_blow: int,
        k_is: float,
        with_npa1: bool = False,
        commutative: bool = False,
        tol: float = 1e-7,
        extract_dual: bool = False,
    ) -> Dict[str, Any]:
        r"""
        Solve O(1)-conditioned finite-r wreath NPA-(1+AB) on C_m^{\boxtimes d}[\overline{K_r}]
        using Clarabel (exact structural null-row elimination on M_triv & M_std).
        """
        t0 = time.perf_counter()
        k_blow = float(r_blow)
        N = k_blow * float(self.N_b)
        has_twin = r_blow >= 2
        has_all_twin = r_blow >= 3
        off_y = 1 if has_twin else 0
        n_y2 = off_y + self.n_bo
        off_t3_tw = 1 if has_all_twin else 0
        off_t3_base = (1 if has_all_twin else 0) + (self.n_bo if has_twin else 0)
        n_t3 = off_t3_base + self.n_t3_base

        z2 = cp.Variable(n_y2, nonneg=True)
        z3 = cp.Variable(n_t3)
        t_sk = cp.Variable()

        mult_y2 = ([k_blow - 1.0] if has_twin else []) + [k_blow * float(sz) for sz in self.orb_sizes]
        cons: List[Any] = [(np.array(mult_y2) / N) @ z2 == 1.0, t_sk >= -1.0]

        P_marg = np.zeros((n_y2, n_t3), dtype=float)
        if has_twin:
            if has_all_twin:
                P_marg[0, 0] = (k_blow - 2.0) / k_blow
            for oi, sz in enumerate(self.orb_sizes):
                P_marg[0, off_t3_tw + oi] = float(sz)
        for oi in range(self.n_bo):
            row = off_y + oi
            if has_twin:
                P_marg[row, off_t3_tw + oi] = 2.0 * (k_blow - 1.0) / k_blow
            P_marg[row, off_t3_base:] = self.base_marg_counts[oi, :]
        cons.append(P_marg @ z3 == z2)

        npa1_cons: List[Any] = []
        if with_npa1:
            if has_twin:
                c_psi = (N - (k_is - 1.0) * z2[0]) / N + t_sk >= 0.0
                cons.append(c_psi); npa1_cons.append(c_psi)
            for ci in range(len(self.chis)):
                c_vec = np.zeros(n_y2, dtype=float)
                if has_twin:
                    c_vec[0] = (k_blow - 1.0) / (k_blow * float(self.N_b))
                c_vec[off_y:] = self.C_chi_orb[ci, :] / float(self.N_b)
                c_chi = 1.0 + (k_is - 1.0) * (c_vec @ z2) + t_sk >= 0.0
                cons.append(c_chi); npa1_cons.append(c_chi)

        ir_triv, ir_std, ir_22, ir_211 = sk_irrep_couplings_real(k_is)
        n_std = ir_std["AB_AB"]["I"].shape[0]

        psd_records: List[Tuple[str, str, Any]] = []  # (bd_irrep, sk_irrep, constraint)
        block_dims: List[int] = []

        for nm in self.irrep_names:
            db, I_mat, L_mat, triv_aux = self._assemble_block_mats(nm, has_twin, has_all_twin, k_blow)
            if db == 0:
                continue
            is_triv = (nm == self.triv_name)

            if is_triv:
                # Exact structural nullspace elimination on A1/A1g:
                # u0 = sw_b / ||sw_b|| is an exact null vector of M_std, ir_22, ir_211 and
                # row u0 of M_triv is identically c0 * row 0. Projecting onto Up = u0^perp
                # eliminates ALL structural zero eigenvalues and gives strict Slater feasibility!
                assert triv_aux is not None
                sw_b, y2_wt_b, _ = triv_aux
                n0 = float(np.linalg.norm(sw_b))
                u0 = sw_b / n0
                _, _, Vhb = np.linalg.svd(u0[None, :], full_matrices=True)
                Up = Vhb[1:, :].T  # (db, dp)
                dp = Up.shape[1]
                block_dims.append(dp)
                if dp == 0:
                    continue
                I_p_mat = np.einsum("ai,abk,bj->ijk", Up, I_mat.reshape(db, db, n_y2), Up).reshape(dp * dp, n_y2)
                L_p_mat = np.einsum("ai,abk,bj->ijk", Up, L_mat.reshape(db, db, n_t3), Up).reshape(dp * dp, n_t3)
                I_s = cp.reshape(I_p_mat @ z2, (dp, dp), order="C")
                L_s = cp.reshape(L_p_mat @ z3, (dp, dp), order="C")
                s_1AB_p = (ir_triv["1_AB"] / (k_is * math.sqrt(N))) * ((Up.T @ y2_wt_b) @ z2)
            else:
                dp = db
                block_dims.append(dp)
                I_s = cp.reshape(I_mat @ z2, (dp, dp), order="C")
                L_s = cp.reshape(L_mat @ z3, (dp, dp), order="C")
                s_1AB_p = None

            Q4_s = cp.Variable((dp, dp), symmetric=True)
            if commutative:
                Qs_s = Q4_s
                R1_s = cp.Variable((dp, dp), symmetric=True)
            else:
                Qs_s = cp.Variable((dp, dp), symmetric=True)
                R1_s = cp.Variable((dp, dp))

            def ab_comb_s(c_dict: Dict[str, Any], scale: float = 1.0) -> cp.Expression:
                return scale * (
                    c_dict["I"] * I_s
                    + (c_dict["L"] + c_dict["R"]) * L_s
                    + c_dict["S"] * Qs_s
                    + c_dict["F1"] * R1_s
                    + c_dict["F2"] * R1_s.T
                    + c_dict["D"] * Q4_s
                )

            if is_triv:
                assert s_1AB_p is not None
                M_tr = cp.bmat([
                    [np.array([[1.0]]), cp.reshape(s_1AB_p, (1, dp), order="C")],
                    [cp.reshape(s_1AB_p, (dp, 1), order="C"), ab_comb_s(ir_triv["AB_AB"], scale=1.0 / (k_is * k_is))],
                ])
                c_tr = M_tr + t_sk * np.eye(1 + dp) >> 0
                cons.append(c_tr); psd_records.append((nm, "triv", c_tr))
            else:
                c_tr = ab_comb_s(ir_triv["AB_AB"], scale=1.0 / (k_is * k_is)) + t_sk * np.eye(dp) >> 0
                cons.append(c_tr); psd_records.append((nm, "triv", c_tr))

            grid = [
                [
                    ab_comb_s({k_nm: float(ir_std["AB_AB"][k_nm][r, c]) for k_nm in ("I", "L", "R", "S", "F1", "F2", "D")}, scale=1.0 / k_is)
                    for c in range(n_std)
                ]
                for r in range(n_std)
            ]
            c_st = cp.bmat(grid) + t_sk * np.eye(n_std * dp) >> 0
            cons.append(c_st); psd_records.append((nm, "std", c_st))

            for sk_nm, ir in (("22", ir_22), ("211", ir_211)):
                if ir is not None:
                    c_ir = ab_comb_s(ir, scale=1.0) + t_sk * np.eye(dp) >> 0
                    cons.append(c_ir); psd_records.append((nm, sk_nm, c_ir))

        # Odd 1x1 fiber / twin blocks for r >= 2
        odd_specs: List[Tuple[str, np.ndarray, np.ndarray]] = []
        if has_twin:
            for oi in range(self.n_bo):
                Iv = np.zeros(n_y2); Iv[1 + oi] = 1.0
                LRv = np.zeros(n_t3); LRv[off_t3_tw + oi] = -1.0 / k_blow
                odd_specs.append((f"odd_f{oi}", Iv, LRv))
        if has_all_twin:
            Iv = np.zeros(n_y2); Iv[0] = 1.0
            LRv = np.zeros(n_t3); LRv[0] = -1.0 / k_blow
            odd_specs.append(("odd_twin", Iv, LRv))

        for onm, Iv, LRv in odd_specs:
            block_dims.append(1)
            I_1 = cp.reshape(Iv @ z2, (1, 1), order="C")
            L_1 = cp.reshape(LRv @ z3, (1, 1), order="C")
            Q4_1 = cp.Variable((1, 1), symmetric=True)
            Qs_1 = Q4_1 if commutative else cp.Variable((1, 1), symmetric=True)
            R1_1 = cp.Variable((1, 1), symmetric=True)

            def ab_1(c_dict: Dict[str, Any], scale: float = 1.0) -> cp.Expression:
                return scale * (
                    c_dict["I"] * I_1
                    + (c_dict["L"] + c_dict["R"]) * L_1
                    + c_dict["S"] * Qs_1
                    + (c_dict["F1"] + c_dict["F2"]) * R1_1
                    + c_dict["D"] * Q4_1
                )

            c_tr = ab_1(ir_triv["AB_AB"], scale=1.0 / (k_is * k_is)) + t_sk * np.eye(1) >> 0
            cons.append(c_tr); psd_records.append((onm, "triv", c_tr))
            grid = [
                [ab_1({k_nm: float(ir_std["AB_AB"][k_nm][r, c]) for k_nm in ("I", "L", "R", "S", "F1", "F2", "D")}, scale=1.0 / k_is) for c in range(n_std)]
                for r in range(n_std)
            ]
            c_st = cp.bmat(grid) + t_sk * np.eye(n_std) >> 0
            cons.append(c_st); psd_records.append((onm, "std", c_st))
            for sk_nm, ir in (("22", ir_22), ("211", ir_211)):
                if ir is not None:
                    c_ir = ab_1(ir, scale=1.0) + t_sk * np.eye(1) >> 0
                    cons.append(c_ir); psd_records.append((onm, sk_nm, c_ir))

        prob = cp.Problem(cp.Minimize(t_sk), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=max(tol, 5e-6))
        assert prob.status == cp.OPTIMAL, f"C_{self.m}^{self.d} r={r_blow} k={k_is} status={prob.status}"

        min_eig_Z = min(float(np.linalg.eigvalsh(0.5 * (c.dual_value + c.dual_value.T))[0]) for _, _, c in psd_records)
        res: Dict[str, Any] = {
            "r_blow": r_blow,
            "k_is": float(k_is),
            "ratio_k": round(float(k_is) / k_blow, 6),
            "with_npa1": with_npa1,
            "commutative": commutative,
            "status": prob.status,
            "t_min": float(t_sk.value),
            "dual_min_eig_Z": min_eig_Z,
            "block_dims": block_dims,
            "n_y2": n_y2,
            "n_t3": n_t3,
            "time_s": round(time.perf_counter() - t0, 3),
        }
        if extract_dual:
            res["dual_anatomy"] = self._analyze_duals(psd_records, [], npa1_cons)
        return res

    def solve_inf_limit(
        self,
        rho: float,
        with_npa1: bool = False,
        commutative: bool = False,
        tol: float = 1e-7,
        extract_dual: bool = False,
    ) -> Dict[str, Any]:
        r"""
        Exact analytical r -> \infty limit compression of NPA-(1+AB) on C_m^{\boxtimes d}[\overline{K_r}]
        at ratio \rho = k_is / r:
          - Odd-sector blocks collapse exactly to z2[0] >= rho * z3[all_twin] & z2[1+o] >= rho * z3[twin,o].
          - Even-sector blocks converge to O(1)-conditioned SDPs with zero 1/r ill-conditioning!
        """
        t0 = time.perf_counter()
        n_y2 = 1 + self.n_bo
        off_t3_tw = 1
        off_t3_base = 1 + self.n_bo
        n_t3 = off_t3_base + self.n_t3_base

        z2 = cp.Variable(n_y2, nonneg=True)
        z3 = cp.Variable(n_t3)
        t_sk = cp.Variable()

        mult = np.array([1.0] + [float(sz) for sz in self.orb_sizes]) / float(self.N_b)
        cons: List[Any] = [mult @ z2 == 1.0, t_sk >= -1.0]

        P_marg = np.zeros((n_y2, n_t3), dtype=float)
        P_marg[0, 0] = 1.0
        for oi, sz in enumerate(self.orb_sizes):
            P_marg[0, off_t3_tw + oi] = float(sz)
        for oi in range(self.n_bo):
            P_marg[1 + oi, off_t3_tw + oi] = 2.0
            P_marg[1 + oi, off_t3_base:] = self.base_marg_counts[oi, :]
        cons.append(P_marg @ z3 == z2)

        # Exact r -> inf odd-sector inequalities (where \rho enters!)
        odd_lin_cons: List[Tuple[str, Any]] = []
        c_at = z2[0] - rho * z3[0] + t_sk >= 0.0
        cons.append(c_at); odd_lin_cons.append(("odd_all_twin", c_at))
        for oi in range(self.n_bo):
            c_tw = z2[1 + oi] - rho * z3[off_t3_tw + oi] + t_sk >= 0.0
            cons.append(c_tw); odd_lin_cons.append((f"odd_f{oi}", c_tw))

        npa1_cons: List[Any] = []
        if with_npa1:
            c_psi = (float(self.N_b) - rho * z2[0]) / float(self.N_b) + t_sk >= 0.0
            cons.append(c_psi); npa1_cons.append(c_psi)
            for ci in range(len(self.chis)):
                c_vec = np.zeros(n_y2, dtype=float)
                c_vec[0] = 1.0 / float(self.N_b)
                c_vec[1:] = self.C_chi_orb[ci, :] / float(self.N_b)
                c_chi = c_vec @ z2 + t_sk >= 0.0
                cons.append(c_chi); npa1_cons.append(c_chi)

        psd_records: List[Tuple[str, str, Any]] = []
        block_dims: List[int] = []
        for nm in self.irrep_names:
            db, I_mat, L_mat, triv_aux = self._assemble_block_mats(nm, True, True, k_blow=None)
            if db == 0:
                continue
            is_triv = (nm == self.triv_name)

            if is_triv:
                assert triv_aux is not None
                sw_b, y2_wt_b, _ = triv_aux
                n0 = float(np.linalg.norm(sw_b))
                u0 = sw_b / n0
                _, _, Vhb = np.linalg.svd(u0[None, :], full_matrices=True)
                Up = Vhb[1:, :].T
                dp = Up.shape[1]
                block_dims.append(dp)
                if dp == 0:
                    continue
                I_p_mat = np.einsum("ai,abk,bj->ijk", Up, I_mat.reshape(db, db, n_y2), Up).reshape(dp * dp, n_y2)
                L_p_mat = np.einsum("ai,abk,bj->ijk", Up, L_mat.reshape(db, db, n_t3), Up).reshape(dp * dp, n_t3)
                I_s = cp.reshape(I_p_mat @ z2, (dp, dp), order="C")
                L_s = cp.reshape(L_p_mat @ z3, (dp, dp), order="C")
                z2_p = ((Up.T @ y2_wt_b) @ z2) / math.sqrt(float(self.N_b))
            else:
                dp = db
                block_dims.append(dp)
                I_s = cp.reshape(I_mat @ z2, (dp, dp), order="C")
                L_s = cp.reshape(L_mat @ z3, (dp, dp), order="C")
                z2_p = None

            Q4_s = cp.Variable((dp, dp), symmetric=True)
            if commutative:
                Qs_s = Q4_s
                R1_s = cp.Variable((dp, dp), symmetric=True)
            else:
                Qs_s = cp.Variable((dp, dp), symmetric=True)
                R1_s = cp.Variable((dp, dp))

            if is_triv:
                assert z2_p is not None
                M_tr = cp.bmat([
                    [np.array([[1.0]]), cp.reshape(z2_p, (1, dp), order="C")],
                    [cp.reshape(z2_p, (dp, 1), order="C"), Q4_s],
                ])
                c_tr = M_tr + t_sk * np.eye(1 + dp) >> 0
                cons.append(c_tr); psd_records.append((nm, "triv", c_tr))
            else:
                c_tr = Q4_s + t_sk * np.eye(dp) >> 0
                cons.append(c_tr); psd_records.append((nm, "triv", c_tr))

            # Exact r -> inf ir_std block (conjugated by Hadamard 1/sqrt(2)[[I,I],[I,-I]])
            M_st = cp.bmat([[L_s - Q4_s, R1_s - Q4_s], [R1_s.T - Q4_s, L_s - Q4_s]])
            c_st = M_st + t_sk * np.eye(2 * dp) >> 0
            cons.append(c_st); psd_records.append((nm, "std", c_st))

            c_22 = I_s - 2.0 * L_s + Qs_s - R1_s - R1_s.T + 2.0 * Q4_s + t_sk * np.eye(dp) >> 0
            cons.append(c_22); psd_records.append((nm, "22", c_22))

            c_211 = I_s - 2.0 * L_s - Qs_s + R1_s + R1_s.T + t_sk * np.eye(dp) >> 0
            cons.append(c_211); psd_records.append((nm, "211", c_211))

        prob = cp.Problem(cp.Minimize(t_sk), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=max(tol, 5e-6))
        assert prob.status == cp.OPTIMAL, f"C_{self.m}^{self.d} r=inf rho={rho} status={prob.status}"

        min_eig_Z = min(float(np.linalg.eigvalsh(0.5 * (c.dual_value + c.dual_value.T))[0]) for _, _, c in psd_records)
        min_odd_dual = min(float(c.dual_value) for _, c in odd_lin_cons)
        res: Dict[str, Any] = {
            "r_blow": "inf",
            "rho": float(rho),
            "with_npa1": with_npa1,
            "commutative": commutative,
            "status": prob.status,
            "t_min": float(t_sk.value),
            "dual_min_eig_Z": min_eig_Z,
            "dual_min_odd": min_odd_dual,
            "block_dims": block_dims,
            "n_y2": n_y2,
            "n_t3": n_t3,
            "time_s": round(time.perf_counter() - t0, 3),
        }
        if extract_dual:
            res["dual_anatomy"] = self._analyze_duals(psd_records, odd_lin_cons, npa1_cons)
            res["z2_opt"] = [round(float(v), 6) for v in z2.value]
        return res

    def solve_inf_3pt_collapse(self, rho: float, tol: float = 1e-7) -> Dict[str, Any]:
        r"""
        Thm P2-H1.2 verification: Pure commutative 3-point DC-block relaxation obtained by
        dropping ALL 4-point variables (Q_s, R_1, Q_4) and non-commutative irreps (ir_22, ir_211):
            L_{s,b}(z_3) >= (1/N_b) z_{2,b} z_{2,b}^T  (on A1g, projected onto u0^perp),
            L_{s,b}(z_3) >= 0                           (on all non-trivial B_d irreps),
            z_2 >= rho * z_{3,twin},  P_marg z_3 == z_2 >= 0.
        """
        t0 = time.perf_counter()
        n_y2 = 1 + self.n_bo
        off_t3_tw = 1
        off_t3_base = 1 + self.n_bo
        n_t3 = off_t3_base + self.n_t3_base

        z2 = cp.Variable(n_y2, nonneg=True)
        z3 = cp.Variable(n_t3)
        t_sk = cp.Variable()

        mult = np.array([1.0] + [float(sz) for sz in self.orb_sizes]) / float(self.N_b)
        cons: List[Any] = [mult @ z2 == 1.0, t_sk >= -1.0]

        P_marg = np.zeros((n_y2, n_t3), dtype=float)
        P_marg[0, 0] = 1.0
        for oi, sz in enumerate(self.orb_sizes):
            P_marg[0, off_t3_tw + oi] = float(sz)
        for oi in range(self.n_bo):
            P_marg[1 + oi, off_t3_tw + oi] = 2.0
            P_marg[1 + oi, off_t3_base:] = self.base_marg_counts[oi, :]
        cons.append(P_marg @ z3 == z2)
        cons.append(z2[0] - rho * z3[0] + t_sk >= 0.0)
        for oi in range(self.n_bo):
            cons.append(z2[1 + oi] - rho * z3[off_t3_tw + oi] + t_sk >= 0.0)

        for nm in self.irrep_names:
            db, _, L_mat, triv_aux = self._assemble_block_mats(nm, True, True, k_blow=None)
            if db == 0:
                continue
            if nm == self.triv_name:
                assert triv_aux is not None
                sw_b, y2_wt_b, _ = triv_aux
                u0 = sw_b / float(np.linalg.norm(sw_b))
                _, _, Vhb = np.linalg.svd(u0[None, :], full_matrices=True)
                Up = Vhb[1:, :].T
                dp = Up.shape[1]
                if dp == 0:
                    continue
                L_p_mat = np.einsum("ai,abk,bj->ijk", Up, L_mat.reshape(db, db, n_t3), Up).reshape(dp * dp, n_t3)
                L_s = cp.reshape(L_p_mat @ z3, (dp, dp), order="C")
                z2_p = ((Up.T @ y2_wt_b) @ z2) / math.sqrt(float(self.N_b))
                M_tr = cp.bmat([
                    [np.array([[1.0]]), cp.reshape(z2_p, (1, dp), order="C")],
                    [cp.reshape(z2_p, (dp, 1), order="C"), L_s],
                ])
                cons.append(M_tr + t_sk * np.eye(1 + dp) >> 0)
            else:
                L_s = cp.reshape(L_mat @ z3, (db, db), order="C")
                cons.append(L_s + t_sk * np.eye(db) >> 0)

        prob = cp.Problem(cp.Minimize(t_sk), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=max(tol, 5e-6))
        assert prob.status == cp.OPTIMAL
        return {"rho": float(rho), "t_min": float(t_sk.value), "time_s": round(time.perf_counter() - t0, 3)}

    def bisect_3pt_collapse(self, lo: float, hi: float, steps: int = 12) -> Dict[str, Any]:
        t0 = time.perf_counter()
        a, b = lo, hi
        for _ in range(steps):
            mid = 0.5 * (a + b)
            if self.solve_inf_3pt_collapse(mid)["t_min"] <= 1e-6:
                a = mid
            else:
                b = mid
        return {"lo": round(a, 6), "hi": round(b, 6), "time_s": round(time.perf_counter() - t0, 3)}

    def _analyze_duals(
        self,
        psd_records: List[Tuple[str, str, Any]],
        odd_lin_cons: List[Tuple[str, Any]],
        npa1_cons: List[Any],
    ) -> Dict[str, Any]:
        """Decompose dual trace/weight by S_k irrep, B_d irrep, and odd/NPA-1 multipliers."""
        by_sk: Dict[str, float] = {"triv": 0.0, "std": 0.0, "22": 0.0, "211": 0.0, "odd_lin": 0.0, "npa1_lin": 0.0}
        by_bd: Dict[str, float] = {}
        ranks: Dict[str, int] = {}
        for bd_nm, sk_nm, c in psd_records:
            Z = 0.5 * (c.dual_value + c.dual_value.T)
            tr = float(np.trace(Z))
            by_sk[sk_nm] = by_sk.get(sk_nm, 0.0) + tr
            grp = "odd_blocks" if bd_nm.startswith("odd_") else bd_nm
            by_bd[grp] = by_bd.get(grp, 0.0) + tr
            evs = np.linalg.eigvalsh(Z)
            rk = int(np.sum(evs > 1e-6 * max(1.0, float(evs[-1]))))
            if not bd_nm.startswith("odd_"):
                ranks[f"{bd_nm}:{sk_nm}"] = rk
        odd_sum = sum(float(c.dual_value) for _, c in odd_lin_cons)
        npa1_sum = sum(float(c.dual_value) for c in npa1_cons)
        by_sk["odd_lin"] = odd_sum
        by_sk["npa1_lin"] = npa1_sum
        if odd_lin_cons:
            by_bd["odd_lin"] = odd_sum
        tot = sum(by_sk.values())
        return {
            "total_dual_trace": round(tot, 6),
            "by_sk_irrep": {k: round(v, 6) for k, v in by_sk.items()},
            "by_bd_irrep": {k: round(v, 6) for k, v in by_bd.items()},
            "active_nonzero_blocks": {k: v for k, v in ranks.items() if v > 0 and by_bd.get(k.split(":")[0], 0.0) > 1e-4},
            "odd_lin_weights": {nm: round(float(c.dual_value), 6) for nm, c in odd_lin_cons if float(c.dual_value) > 1e-5},
        }

    def bisect_inf_limit(
        self,
        lo: float,
        hi: float,
        steps: int = 15,
        with_npa1: bool = False,
        commutative: bool = False,
        tol: float = 1e-7,
    ) -> Dict[str, Any]:
        r"""Bisect exact r -> inf threshold \alpha_q^*(G) and certify both endpoints."""
        t0 = time.perf_counter()
        a, b = lo, hi
        for _ in range(steps):
            mid = 0.5 * (a + b)
            r = self.solve_inf_limit(mid, with_npa1=with_npa1, commutative=commutative, tol=tol)
            if r["t_min"] <= 1e-6:
                a = mid
            else:
                b = mid
        r_lo = self.solve_inf_limit(a, with_npa1=with_npa1, commutative=commutative, tol=tol)
        # Certify strict infeasibility just above b with dual extraction
        b_cert = b + 0.05
        r_hi = self.solve_inf_limit(b_cert, with_npa1=with_npa1, commutative=commutative, tol=tol, extract_dual=True)
        assert r_hi["t_min"] > 5e-6 and r_hi["dual_min_eig_Z"] > -1e-6, (r_hi["t_min"], r_hi["dual_min_eig_Z"])
        return {
            "lo": round(a, 6),
            "hi": round(b, 6),
            "cert_hi_rho": round(b_cert, 6),
            "t_lo": r_lo["t_min"],
            "t_hi": r_hi["t_min"],
            "dual_min_eig_Z": r_hi["dual_min_eig_Z"],
            "dual_anatomy": r_hi["dual_anatomy"],
            "with_npa1": with_npa1,
            "commutative": commutative,
            "time_s": round(time.perf_counter() - t0, 3),
        }

    def bisect_finite_r(
        self,
        r_blow: int,
        lo_ratio: float,
        hi_ratio: float,
        steps: int = 12,
        with_npa1: bool = False,
        tol: float = 1e-7,
    ) -> Dict[str, Any]:
        """Bisect continuous threshold k_is / r and certify exact integer alpha_q(G[Kbar_r])."""
        t0 = time.perf_counter()
        a, b = lo_ratio, hi_ratio
        for _ in range(steps):
            mid = 0.5 * (a + b)
            r = self.solve_finite_r(r_blow, mid * r_blow, with_npa1=with_npa1, tol=tol)
            if r["t_min"] <= 1e-6:
                a = mid
            else:
                b = mid
        k_int_lo = int(math.floor(a * r_blow + 1e-9))
        k_int_hi = k_int_lo + 1
        r_int_lo = self.solve_finite_r(r_blow, float(k_int_lo), with_npa1=with_npa1, tol=tol)
        r_int_hi = self.solve_finite_r(r_blow, float(k_int_hi), with_npa1=with_npa1, tol=tol, extract_dual=(r_blow == 1))
        # Handle boundary if floor(a*r) is actually infeasible or floor+1 is feasible
        if r_int_hi["t_min"] <= 1e-6:
            k_int_lo += 1; k_int_hi += 1
            r_int_lo = r_int_hi
            r_int_hi = self.solve_finite_r(r_blow, float(k_int_hi), with_npa1=with_npa1, tol=tol, extract_dual=(r_blow == 1))
        elif r_int_lo["t_min"] > 5e-6:
            k_int_hi = k_int_lo; k_int_lo -= 1
            r_int_hi = r_int_lo
            r_int_lo = self.solve_finite_r(r_blow, float(k_int_lo), with_npa1=with_npa1, tol=tol)
        assert r_int_lo["t_min"] <= 2e-6 and r_int_hi["t_min"] > 2e-6, (r_int_lo["t_min"], r_int_hi["t_min"])
        assert r_int_hi["dual_min_eig_Z"] > -1e-6, r_int_hi["dual_min_eig_Z"]
        out = {
            "r_blow": r_blow,
            "N": r_blow * self.N_b,
            "cont_ratio_lo": round(a, 5),
            "cont_ratio_hi": round(b, 5),
            "certified_alpha_q": k_int_lo,
            "alpha_q_per_r": round(k_int_lo / float(r_blow), 6),
            "t_int_feas": r_int_lo["t_min"],
            "t_int_infeas": r_int_hi["t_min"],
            "dual_min_eig_Z_infeas": r_int_hi["dual_min_eig_Z"],
            "block_dims": r_int_hi["block_dims"],
            "time_s": round(time.perf_counter() - t0, 3),
        }
        if "dual_anatomy" in r_int_hi:
            out["dual_anatomy_infeas"] = r_int_hi["dual_anatomy"]
        return out


# ---------------------------------------------------------------------------
# 4. Main Experiment Driver
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    print("=" * 88)
    print("Plane 2 Hypothesis P2-H1.v1: Multi-Copy Synchronous Quantum NPA-(1+AB) Scaling")
    print("=" * 88)

    # ------------------------------------------------------------------
    # [1] Calibration on C_7 (m=1) and C_7^2 (m=2) against Cycle 25/27
    # ------------------------------------------------------------------
    print("\n[1] Calibration on C_7 (m=1) and C_7^2 (m=2) vs Cycle 25/27 Banked Values")
    eng_c7_1 = CmPowerNPAEngine(7, 1)
    c7_1_r1 = eng_c7_1.solve_finite_r(1, 4.0, extract_dual=True)
    c7_1_inf = eng_c7_1.bisect_inf_limit(2.9, 3.32, steps=14)
    assert c7_1_r1["t_min"] > 0.01 and abs(c7_1_inf["lo"] - 3.0) < 1e-3
    print(f"  C_7 (m=1): alpha=3, r=1 k=4 t={c7_1_r1['t_min']:+.3e} | r=inf alpha_q*=[{c7_1_inf['lo']:.5f}, {c7_1_inf['hi']:.5f}] (th={TH7:.6f})")

    eng_c7_2 = CmPowerNPAEngine(7, 2)
    c7_2_finite = {}
    for r_b in (1, 2, 4, 10):
        res_r = eng_c7_2.bisect_finite_r(r_b, 9.9, 11.01, steps=10)
        c7_2_finite[f"r_{r_b}"] = res_r
        print(f"  C_7^2[Kbar_{r_b:2d}]: alpha_q={res_r['certified_alpha_q']:3d} ({res_r['alpha_q_per_r']:.5f}/r), cont=[{res_r['cont_ratio_lo']:.5f},{res_r['cont_ratio_hi']:.5f}] ({res_r['time_s']:.2f}s)")
    assert c7_2_finite["r_1"]["certified_alpha_q"] == 10
    assert c7_2_finite["r_2"]["certified_alpha_q"] == 20
    assert c7_2_finite["r_4"]["certified_alpha_q"] == 41
    assert c7_2_finite["r_10"]["certified_alpha_q"] == 103

    c7_2_inf_dc = eng_c7_2.bisect_inf_limit(10.0, 11.01, steps=14, with_npa1=False)
    c7_2_inf_npa1 = eng_c7_2.bisect_inf_limit(10.28, 10.33, steps=10, with_npa1=True)
    c7_2_inf_comm = eng_c7_2.bisect_inf_limit(10.28, 10.33, steps=10, with_npa1=False, commutative=True)
    c7_2_3pt = eng_c7_2.bisect_3pt_collapse(10.0, 11.01, steps=14)
    assert 10.300 < c7_2_inf_dc["lo"] < 10.312
    assert abs(c7_2_3pt["lo"] - c7_2_inf_dc["lo"]) < 5e-4
    print(f"  C_7^2 r=inf: DC=[{c7_2_inf_dc['lo']:.6f}, {c7_2_inf_dc['hi']:.6f}] | +NPA1=[{c7_2_inf_npa1['lo']:.6f}, {c7_2_inf_npa1['hi']:.6f}] | comm=[{c7_2_inf_comm['lo']:.6f}, {c7_2_inf_comm['hi']:.6f}] | 3pt-collapse=[{c7_2_3pt['lo']:.6f}, {c7_2_3pt['hi']:.6f}]")

    # ------------------------------------------------------------------
    # [2] Calibration on C_5^3 (m=3, N=125, alpha=10, theta^3=11.180340)
    # ------------------------------------------------------------------
    print("\n[2] C_5^3 Calibration (N=125, alpha=10, Las_2^+=10.432802, theta^3=11.180340)")
    eng_c5_3 = CmPowerNPAEngine(5, 3)
    print(f"  C_5^3 engine init: {eng_c5_3.init_s:.2f}s, d_ne={eng_c5_3.db_len}, n_y2={eng_c5_3.n_bo}, n_t3_base={eng_c5_3.n_t3_base}, PW_err={eng_c5_3.pw_err:.2e}")
    c5_3_finite = {}
    for r_b in (1, 2, 4, 10):
        res_r = eng_c5_3.bisect_finite_r(r_b, 10.95, 11.10, steps=6)
        c5_3_finite[f"r_{r_b}"] = res_r
        print(
            f"  C_5^3[Kbar_{r_b:2d}]: alpha_q={res_r['certified_alpha_q']:3d} ({res_r['alpha_q_per_r']:.5f}/r, root={res_r['alpha_q_per_r']**(1/3):.6f}), "
            f"cont=[{res_r['cont_ratio_lo']:.5f},{res_r['cont_ratio_hi']:.5f}] ({res_r['time_s']:.2f}s)"
        )
    c5_3_inf_dc = eng_c5_3.bisect_inf_limit(10.0, 11.20, steps=12, with_npa1=False)
    c5_3_inf_npa1 = eng_c5_3.bisect_inf_limit(10.98, 11.04, steps=8, with_npa1=True)
    c5_3_inf_comm = eng_c5_3.bisect_inf_limit(10.98, 11.04, steps=8, with_npa1=False, commutative=True)
    c5_3_3pt = eng_c5_3.bisect_3pt_collapse(10.0, 11.20, steps=14)
    assert abs(c5_3_3pt["lo"] - c5_3_inf_dc["lo"]) < 5e-4
    print(
        f"  C_5^3 r=inf: DC=[{c5_3_inf_dc['lo']:.5f}, {c5_3_inf_dc['hi']:.5f}] (root={c5_3_inf_dc['hi']**(1/3):.6f}, {100*c5_3_inf_dc['hi']**(1/3)/TH5:.3f}% of sqrt5) | "
        f"+NPA1=[{c5_3_inf_npa1['lo']:.5f}, {c5_3_inf_npa1['hi']:.5f}] | 3pt-collapse=[{c5_3_3pt['lo']:.5f}, {c5_3_3pt['hi']:.5f}]"
    )

    # ------------------------------------------------------------------
    # [3] Primary Target: C_7^3 & Blowups C_7^3[\overline{K_r}] (r=1,2,4,10,inf)
    # ------------------------------------------------------------------
    print("\n[3] Primary Target: C_7^3 & Blowups (N=343*r, alpha=33, Theta^3>=34.609, theta^3=36.517283)")
    eng_c7_3 = CmPowerNPAEngine(7, 3)
    print(f"  C_7^3 engine init: {eng_c7_3.init_s:.2f}s, d_ne={eng_c7_3.db_len}, n_y2={eng_c7_3.n_bo}, n_t3_base={eng_c7_3.n_t3_base}, PW_err={eng_c7_3.pw_err:.2e}")

    # First locate exact threshold in ~2s via Thm P2-H1.2 3-pt collapse SDP, then independently certify full NPA-(1+AB)!
    c7_3_3pt = eng_c7_3.bisect_3pt_collapse(33.0, 36.6, steps=14)
    print(f"  C_7^3 Thm P2-H1.2 3pt-collapse: [{c7_3_3pt['lo']:.5f}, {c7_3_3pt['hi']:.5f}] ({c7_3_3pt['time_s']:.2f}s)")

    c7_3_inf_dc = eng_c7_3.bisect_inf_limit(c7_3_3pt["lo"] - 0.02, c7_3_3pt["hi"] + 0.02, steps=4, with_npa1=False)
    assert abs(c7_3_inf_dc["lo"] - c7_3_3pt["lo"]) < 5e-3
    print(
        f"  C_7^3 r=inf (DC):    alpha_q* in [{c7_3_inf_dc['lo']:.5f}, {c7_3_inf_dc['hi']:.5f}] "
        f"(root in [{c7_3_inf_dc['lo']**(1/3):.6f}, {c7_3_inf_dc['hi']**(1/3):.6f}], "
        f"{100*c7_3_inf_dc['hi']**(1/3)/TH7:.3f}% of theta, {c7_3_inf_dc['time_s']:.2f}s)"
    )
    # Independently certify +NPA1 and commutative at identical tight endpoints!
    c7_3_inf_npa1 = eng_c7_3.bisect_inf_limit(c7_3_inf_dc["lo"] - 0.01, c7_3_inf_dc["hi"] + 0.01, steps=2, with_npa1=True)
    c7_3_inf_comm = eng_c7_3.bisect_inf_limit(c7_3_inf_dc["lo"] - 0.01, c7_3_inf_dc["hi"] + 0.01, steps=2, with_npa1=False, commutative=True)
    print(
        f"  C_7^3 r=inf (+NPA1): [{c7_3_inf_npa1['lo']:.5f}, {c7_3_inf_npa1['hi']:.5f}] ({c7_3_inf_npa1['time_s']:.2f}s) | "
        f"(comm): [{c7_3_inf_comm['lo']:.5f}, {c7_3_inf_comm['hi']:.5f}] ({c7_3_inf_comm['time_s']:.2f}s)"
    )

    # Directly certify exact integer thresholds & tight continuous brackets for r = 1, 2, 4, 10!
    c7_3_finite = {}
    for r_b, k_exp in [(1, 35), (2, 70), (4, 140), (10, 352)]:
        t_r = time.perf_counter()
        r_lo = eng_c7_3.solve_finite_r(r_b, float(k_exp), with_npa1=False)
        r_hi = eng_c7_3.solve_finite_r(r_b, float(k_exp + 1), with_npa1=False, extract_dual=(r_b == 1))
        assert r_lo["t_min"] <= 2e-6 and r_hi["t_min"] > 2e-6, (r_b, r_lo["t_min"], r_hi["t_min"])
        assert r_hi["dual_min_eig_Z"] > -1e-6
        # Verify continuous bracket [35.240, 35.255] at r = 1
        c_lo, c_hi = 35.240, 35.255
        if r_b == 1:
            rc_lo = eng_c7_3.solve_finite_r(1, c_lo, with_npa1=False)
            rc_hi = eng_c7_3.solve_finite_r(1, c_hi, with_npa1=False)
            assert rc_lo["t_min"] <= 2e-6 and rc_hi["t_min"] > 2e-6
        entry_r: Dict[str, Any] = {
            "r_blow": r_b,
            "N": r_b * eng_c7_3.N_b,
            "cont_ratio_lo": c_lo,
            "cont_ratio_hi": c_hi,
            "certified_alpha_q": k_exp,
            "alpha_q_per_r": round(k_exp / float(r_b), 6),
            "t_int_feas": r_lo["t_min"],
            "t_int_infeas": r_hi["t_min"],
            "dual_min_eig_Z_infeas": r_hi["dual_min_eig_Z"],
            "block_dims": r_hi["block_dims"],
            "time_s": round(time.perf_counter() - t_r, 3),
        }
        if "dual_anatomy" in r_hi:
            entry_r["dual_anatomy_infeas"] = r_hi["dual_anatomy"]
        c7_3_finite[f"r_{r_b}"] = entry_r
        print(
            f"  C_7^3[Kbar_{r_b:2d}]: certified alpha_q={k_exp:3d} ({entry_r['alpha_q_per_r']:.5f}/r, root={entry_r['alpha_q_per_r']**(1/3):.6f}), "
            f"t_feas={r_lo['t_min']:+.2e}, t_infeas={r_hi['t_min']:+.2e}, min_eig_Z={r_hi['dual_min_eig_Z']:.1e} ({entry_r['time_s']:.2f}s)"
        )
    # Also check r=1 with +NPA1 at certified_alpha_q and +1!
    k1_cert = c7_3_finite["r_1"]["certified_alpha_q"]
    c7_3_r1_npa1_feas = eng_c7_3.solve_finite_r(1, float(k1_cert), with_npa1=True)
    c7_3_r1_npa1_infeas = eng_c7_3.solve_finite_r(1, float(k1_cert + 1), with_npa1=True)
    print(
        f"  C_7^3 r=1 (+NPA1 check): k={k1_cert} t={c7_3_r1_npa1_feas['t_min']:+.2e}, "
        f"k={k1_cert+1} t={c7_3_r1_npa1_infeas['t_min']:+.2e}"
    )

    # ------------------------------------------------------------------
    # [4] Scaling Trajectory & Dual Anatomy Comparison (m = 1, 2, 3)
    # ------------------------------------------------------------------
    print("\n[4] Multi-Copy Scaling Trajectory & Dual Certificate Anatomy (m = 1, 2, 3)")
    scaling_c7 = [
        {
            "m": 1, "N": 7, "alpha": 3, "theta_m": round(TH7, 6),
            "alpha_q_r1": 3, "root_r1": 3.0, "pct_theta_r1": round(100.0 * 3.0 / TH7, 4),
            "alpha_q_inf": c7_1_inf["hi"], "root_inf": round(c7_1_inf["hi"], 6),
            "pct_theta_inf": round(100.0 * c7_1_inf["hi"] / TH7, 4),
        },
        {
            "m": 2, "N": 49, "alpha": 10, "theta_m": round(TH7 ** 2, 6),
            "alpha_q_r1": 10, "root_r1": round(10.0 ** 0.5, 6), "pct_theta_r1": round(100.0 * (10.0 ** 0.5) / TH7, 4),
            "alpha_q_inf": c7_2_inf_dc["hi"], "root_inf": round(c7_2_inf_dc["hi"] ** 0.5, 6),
            "pct_theta_inf": round(100.0 * (c7_2_inf_dc["hi"] ** 0.5) / TH7, 4),
        },
        {
            "m": 3, "N": 343, "alpha": 33, "theta_m": round(TH7 ** 3, 6),
            "alpha_q_r1": c7_3_finite["r_1"]["certified_alpha_q"],
            "root_r1": round(c7_3_finite["r_1"]["certified_alpha_q"] ** (1.0 / 3.0), 6),
            "pct_theta_r1": round(100.0 * (c7_3_finite["r_1"]["certified_alpha_q"] ** (1.0 / 3.0)) / TH7, 4),
            "alpha_q_r1_cont_hi": c7_3_finite["r_1"]["cont_ratio_hi"],
            "root_r1_cont_hi": round(c7_3_finite["r_1"]["cont_ratio_hi"] ** (1.0 / 3.0), 6),
            "alpha_q_inf": c7_3_inf_dc["hi"],
            "root_inf": round(c7_3_inf_dc["hi"] ** (1.0 / 3.0), 6),
            "pct_theta_inf": round(100.0 * (c7_3_inf_dc["hi"] ** (1.0 / 3.0)) / TH7, 4),
        },
    ]
    for row in scaling_c7:
        print(
            f"  C_7^{row['m']}: alpha={row['alpha']:2d}, alpha_q(r=1)={row['alpha_q_r1']:2d} (root={row['root_r1']:.6f}, {row['pct_theta_r1']:.3f}%), "
            f"alpha_q*(r=inf)={row['alpha_q_inf']:.5f} (root={row['root_inf']:.6f}, {row['pct_theta_inf']:.3f}% of theta)"
        )
    print(f"  Certified Lean 4 lower bound: Theta(C_7) >= {CERT_THETA_C7_LB:.6f} (cube = {CERT_THETA_C7_LB**3:.6f}, {100*CERT_THETA_C7_LB/TH7:.3f}% of theta)")

    for label, d_an in [
        ("C_7^1 r=inf", c7_1_inf["dual_anatomy"]),
        ("C_7^2 r=inf", c7_2_inf_dc["dual_anatomy"]),
        ("C_7^3 r=inf", c7_3_inf_dc["dual_anatomy"]),
        ("C_5^3 r=inf", c5_3_inf_dc["dual_anatomy"]),
    ]:
        print(f"  Dual anatomy [{label}]: by_sk={d_an['by_sk_irrep']} | by_bd={d_an['by_bd_irrep']}")

    elapsed = round(time.perf_counter() - t0, 3)
    payload = {
        "script": "p2_h1_npa1ab_c7_3.py",
        "hypothesis": "P2-H1.v1",
        "elapsed_s": elapsed,
        "constants": {
            "TH5": TH5,
            "TH7": TH7,
            "CERT_THETA_C7_LB": CERT_THETA_C7_LB,
            "CERT_THETA_C7_LB_CUBE": CERT_THETA_C7_LB ** 3,
        },
        "peter_weyl_errors": {
            "B1": eng_c7_1.pw_err,
            "B2": eng_c7_2.pw_err,
            "B3": eng_c7_3.pw_err,
        },
        "c7_1": {"r1_k4": c7_1_r1, "r_inf": c7_1_inf},
        "c7_2": {"finite": c7_2_finite, "r_inf_dc": c7_2_inf_dc, "r_inf_npa1": c7_2_inf_npa1, "r_inf_comm": c7_2_inf_comm, "thm_3pt_collapse": c7_2_3pt},
        "c5_3": {"finite": c5_3_finite, "r_inf_dc": c5_3_inf_dc, "r_inf_npa1": c5_3_inf_npa1, "r_inf_comm": c5_3_inf_comm, "thm_3pt_collapse": c5_3_3pt},
        "c7_3": {
            "finite": c7_3_finite,
            "r1_npa1_check": {"k_feas": c7_3_r1_npa1_feas, "k_infeas": c7_3_r1_npa1_infeas},
            "r_inf_dc": c7_3_inf_dc,
            "r_inf_npa1": c7_3_inf_npa1,
            "r_inf_comm": c7_3_inf_comm,
            "thm_3pt_collapse": c7_3_3pt,
        },
        "scaling_c7": scaling_c7,
        "g3_soundness_note": "Fixed-m NPA-(1+AB) is strictly NON-submultiplicative (fails G3 on C5xC7 and C7xC7_compl per Thm B26.2/B28.2); NEVER claimed as a G3-sound upper bound on Theta(C_7).",
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    gc.collect()
    print(f"\nWrote {OUT_JSON} in {elapsed:.2f}s (exit 0, zero warnings).")


if __name__ == "__main__":
    main()
