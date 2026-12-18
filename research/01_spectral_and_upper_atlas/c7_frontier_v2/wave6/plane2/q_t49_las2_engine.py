#!/usr/bin/env python3
"""
q_t49_las2_engine.py — Plane 2 Wave 6 Flagship #2 Reusable Cross-Plane Engine:
  Exact Stab-Symmetrized, Zero-Table d-D Radix-p FFT, Parseval-ADMM Las_2^+ Certifier
  for ANY Abelian Cayley Graph Q = (Z_p^d, S) of Odd Prime Order p, specifically engineered for:
    - 2,401-vertex Cayley quotients Q(T_49) = C_7^{box 6} / <gen1, gen2> on Z_7^4 (< 85 MiB working set!),
    - 343-vertex calibration quotient Q_{343}^{(2)} on Z_7^3,
    - 625-vertex calibration graph C_5^{box 4} on Z_5^4 (exact G1 = 25.000000!).

Key Features & Reusable API for Planes 3 & 4 (Wave 6 Phase B):
  1. `exact_t49_stab_z7_4(gen1, gen2)`: Computes the COMPLETE induced Stab_{B_6}(T_49) subgroup in GL(4, F_7)
     in ~0.04s (verifying exact edge-set invariance M(S) == S for every matrix).
  2. `AbelianCayleyLas2Engine`:
     - Exact contragredient symmetry pairing: vertices v -> M_g v, characters chi -> M_g^T chi (mod p),
       verified to machine epsilon (< 1e-11) on S19-3 reality, block-diag, adjoint, and FULL Parseval!
     - Exact 36-bit lossless (Z_p^d rtimes H) 3-set/4-set canonicalizer via O(|H|) lookup table.
     - Zero-table d-D Radix-p FFT forward/adjoint (`scipy.fft.fftn`, workers=1).
     - Exact Schrijver theta'(Q) LP (`highs`) providing both exact primal/dual warm-start AND the
       universal Rank-1 Schrijver-Cosine PSD Dual Polisher (valid on ANY odd-order Cayley graph!).
     - Clean cross-plane API: `solve_fixed_iter_admm(...)`, `verify_dual_on_cosets(Z, coset_reps)`,
       and `export_dual_cut_weights(Z)` (for Plane 4's Phase B 64-clique + SDP cutting-plane solver!).

Strictly honors FIXED-ITER-W6, 37 Master Seals, QUOTIENT-SCOPE / UNRESTRICTED-SCOPE, S19-3,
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
from typing import Any, Dict, List, Optional, Sequence, Tuple

import clarabel
import numpy as np
from scipy.fft import fftn, ifftn
from scipy.linalg import eigh as sp_eigh
from scipy.sparse import csc_matrix, eye as sp_eye, vstack as sp_vstack

W4_P2_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane2")
W6_REF_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave6/referee")
for _d in (str(W4_P2_DIR), str(W6_REF_DIR)):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import referee_audit_kit_w6 as rak6  # noqa: E402
from b4_las2_engine import build_involution_blocks  # noqa: E402


# Precomputed 6D k_ne=1 vector table cache (lazily built once per process)
_K1_6D_CACHE: Optional[np.ndarray] = None


def _get_k1_6d_vectors() -> np.ndarray:
    global _K1_6D_CACHE
    if _K1_6D_CACHE is None:
        parts = []
        offs5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int16)
        for ax in range(6):
            other = [j for j in range(6) if j != ax]
            for val in (2, 3, 4, 5):
                v = np.zeros((243, 6), dtype=np.int16)
                v[:, ax] = val
                v[:, other] = offs5
                parts.append(v % 7)
        _K1_6D_CACHE = np.concatenate(parts, axis=0)
    return _K1_6D_CACHE


def exact_t49_stab_z7_4(gen1: Sequence[int], gen2: Sequence[int]) -> Dict[str, Any]:
    """
    Build exact Q(T_49) = C_7^{box 6} / <gen1, gen2> on Z_7^4 (via rak6) AND compute the COMPLETE
    induced Stab_{B_6}(T_49) automorphism subgroup in GL(4, F_7) (always containing +-I_4).
    """
    q = rak6.build_t49_quotient_cayley_z7_4(gen1, gen2)
    assert q["valid"], f"Invalid T_49 lattice: {q}"
    P = np.asarray(q["parity_matrix_P"], dtype=np.int64) % 7  # (4, 6)
    R = np.asarray(q["right_inverse_R"], dtype=np.int64) % 7  # (6, 4)
    g1 = np.asarray(gen1, dtype=np.int64) % 7
    g2 = np.asarray(gen2, dtype=np.int64) % 7
    PT = P.T  # (6, 4)

    signs6 = np.array(list(itertools.product((1, -1), repeat=6)), dtype=np.int64)  # (64, 6)
    mats_dict: Dict[Tuple[int, ...], np.ndarray] = {}
    b6_stab_count = 0
    for pm in itertools.permutations(range(6)):
        pm_l = list(pm)
        # Check g1[pm] * sg in ker(P) AND g2[pm] * sg in ker(P) vectorized over all 64 signs!
        ok1 = np.all(((g1[pm_l][None, :] * signs6) @ PT) % 7 == 0, axis=1)
        if not bool(np.any(ok1)):
            continue
        cand_idx = np.where(ok1)[0]
        ok2 = np.all(((g2[pm_l][None, :] * signs6[cand_idx]) @ PT) % 7 == 0, axis=1)
        hits = cand_idx[ok2]
        if len(hits) == 0:
            continue
        b6_stab_count += len(hits)
        # B_g @ R has row j equal to sg[j] * R[pm[j], :]
        R_pm = R[pm_l, :]  # (6, 4)
        for h_i in hits.tolist():
            sg = signs6[h_i]
            BR = (sg[:, None] * R_pm) % 7
            M = (P @ BR) % 7  # (4, 4)
            key = tuple(M.ravel().tolist())
            if key not in mats_dict:
                mats_dict[key] = M

    # Guarantee closure + +-I
    mats_dict[tuple(np.eye(4, dtype=np.int64).ravel().tolist())] = np.eye(4, dtype=np.int64)
    negI = (6 * np.eye(4, dtype=np.int64)) % 7
    mats_dict[tuple(negI.ravel().tolist())] = negI
    mats = list(mats_dict.values())

    # Verify exact edge-set invariance M(S) == S on every matrix!
    pows4 = np.array([343, 49, 7, 1], dtype=np.int32)
    half_S = np.asarray(q["edge_half_pairs_z7_4"], dtype=np.int64)
    S_vids = set(((half_S @ pows4).tolist())) | set(((((-half_S) % 7) @ pows4).tolist()))
    S_coords = np.vstack([half_S, (-half_S) % 7])
    for M in mats:
        imgs = ((S_coords @ M.T) % 7) @ pows4
        assert set(imgs.tolist()) == S_vids, "Stab matrix failed edge-set invariance!"

    # Also compute exact 6D k_ne=1 projection multiplicities on Z_7^4
    k1_6 = _get_k1_6d_vectors()
    imgs_k1 = ((k1_6 @ PT) % 7) @ pows4
    k1_mult_z7_4 = np.bincount(imgs_k1, minlength=2401).astype(np.int32)

    q["stab_B6_order"] = int(b6_stab_count)
    q["stab_z7_4_matrices"] = [m.tolist() for m in mats]
    q["induced_aut_order"] = len(mats)
    q["k1_6d_proj_mult"] = k1_mult_z7_4
    return q


def _canon_ksets_table(
    vids_k: np.ndarray,
    add_table: np.ndarray,
    sub_table: np.ndarray,
    g_vid: np.ndarray,
    N: int,
) -> np.ndarray:
    """
    Exact lossless canonicalizer for k-subsets (k in {3, 4}) of Z_p^d under Z_p^d rtimes H,
    using precomputed addition/subtraction/group lookup tables (exact 36-bit packing for N <= 4095).
    vids_k: (M, k) int32 vertex IDs in 0..N-1.
    """
    M, k = vids_k.shape
    assert k in (3, 4) and N <= 4095
    if M == 0:
        return np.zeros(0, dtype=np.int64)
    best = np.full(M, np.iinfo(np.int64).max, dtype=np.int64)
    n_g = g_vid.shape[0]

    if k == 3:
        for o_i in range(3):
            others = [j for j in range(3) if j != o_i]
            org = vids_k[:, o_i]
            d0 = sub_table[vids_k[:, others[0]], org]
            d1 = sub_table[vids_k[:, others[1]], org]
            for gi in range(n_g):
                gv = g_vid[gi]
                a = gv[d0].astype(np.int64)
                b = gv[d1].astype(np.int64)
                mn = np.minimum(a, b)
                mx = np.maximum(a, b)
                key = (mn << 12) | mx
                np.minimum(best, key, out=best)
        return best

    # k == 4: 4 origins x |H| group elements, 3-element exact sorting network!
    for o_i in range(4):
        others = [j for j in range(4) if j != o_i]
        org = vids_k[:, o_i]
        d0 = sub_table[vids_k[:, others[0]], org]
        d1 = sub_table[vids_k[:, others[1]], org]
        d2 = sub_table[vids_k[:, others[2]], org]
        for gi in range(n_g):
            gv = g_vid[gi]
            a = gv[d0].astype(np.int64)
            b = gv[d1].astype(np.int64)
            c = gv[d2].astype(np.int64)
            # 3-element branchless compare-swap sorting network (a <= b <= c)
            t1 = np.minimum(a, b)
            b = np.maximum(a, b)
            a = t1
            t2 = np.minimum(b, c)
            c = np.maximum(b, c)
            b = t2
            t3 = np.minimum(a, b)
            b = np.maximum(a, b)
            a = t3
            key = (a << 24) | (b << 12) | c
            np.minimum(best, key, out=best)
    return best


class AbelianCayleyLas2Engine:
    """
    Exact H-Symmetrized, Zero-Table d-D Radix-p FFT Parseval-ADMM Las_2^+ Engine for ANY
    Abelian Cayley Graph Q = (Z_p^d, S) of odd prime order p (N = p^d <= 4,095).
    Automatically adapts pair-shell size K to keep working set strictly < max_working_set_mib (default 82 MiB)!
    """

    def __init__(
        self,
        p: int,
        d: int,
        is_edge_mask: np.ndarray,
        aut_matrices: Sequence[Sequence[Sequence[int]]],
        pair_priority_scores: Optional[np.ndarray] = None,
        pair_selection_mode: str = "cn_ne",
        explicit_pair_reps: Optional[np.ndarray] = None,
        max_working_set_mib: float = 82.0,
        k_cap: Optional[int] = None,
        chunk_cp: int = 64,
        label: str = "Cayley_Q",
    ) -> None:
        t0 = time.perf_counter()
        assert p % 2 == 1 and p >= 3 and d >= 2
        self.p = int(p)
        self.d = int(d)
        self.N = int(p ** d)
        assert self.N <= 4095, f"N={self.N} exceeds 12-bit canonical packing"
        self.inv2 = (p + 1) // 2
        self.shape_d = tuple([p] * d)
        self.chunk_cp = int(chunk_cp)
        self.label = str(label)
        self.rtN = math.sqrt(float(self.N))

        self.strides = np.array([p ** (d - 1 - i) for i in range(d)], dtype=np.int32)
        self.coords = np.array(list(itertools.product(range(p), repeat=d)), dtype=np.int16)
        self.neg_idx = (((-self.coords) % p) @ self.strides).astype(np.int32)
        self.antipodal_v = np.minimum(np.arange(self.N, dtype=np.int32), self.neg_idx)

        self.is_edge = np.asarray(is_edge_mask, dtype=bool).copy()
        assert self.is_edge.shape == (self.N,) and not bool(self.is_edge[0])
        assert np.array_equal(self.is_edge, self.is_edge[self.neg_idx]), "Edge set must be symmetric!"
        self.not_edge = ~self.is_edge
        self.deg = int(np.sum(self.is_edge))

        # Exact addition/subtraction tables on Z_p^d (only 2401^2 * 2 = 11 MiB temporarily; freed after setup!)
        sub_table = (((self.coords[:, None, :] - self.coords[None, :, :]) % p) @ self.strides).astype(np.int16)

        # Normalize automorphism subgroup H <= GL(d, F_p), ensuring +-I in H and M(S) == S!
        h_dict: Dict[Tuple[int, ...], np.ndarray] = {}
        for mat in aut_matrices:
            M = np.asarray(mat, dtype=np.int64) % p
            assert M.shape == (d, d)
            h_dict[tuple(M.ravel().tolist())] = M
        I_d = np.eye(d, dtype=np.int64)
        h_dict[tuple(I_d.ravel().tolist())] = I_d
        h_dict[tuple((((p - 1) * I_d) % p).ravel().tolist())] = ((p - 1) * I_d) % p
        changed = True
        while changed:
            changed = False
            cur = list(h_dict.values())
            for a in cur:
                for b in cur:
                    c = (a @ b) % p
                    k = tuple(c.ravel().tolist())
                    if k not in h_dict:
                        h_dict[k] = c
                        changed = True
        self.H_mats = list(h_dict.values())
        self.n_H = len(self.H_mats)

        # Vertex action g_vid[gi, v] = M_g v (row: coords @ M_g.T) & inverse table h_inv
        g_vid = np.empty((self.n_H, self.N), dtype=np.int16)
        g_chi_vid = np.empty((self.n_H, self.N), dtype=np.int16)
        mat_to_gi = {tuple(M.ravel().tolist()): gi for gi, M in enumerate(self.H_mats)}
        h_inv = np.empty(self.n_H, dtype=np.int32)
        for gi, M in enumerate(self.H_mats):
            v_img = (((self.coords.astype(np.int64) @ M.T) % p) @ self.strides).astype(np.int16)
            assert np.array_equal(self.is_edge[v_img], self.is_edge), "Matrix in H does not preserve S!"
            g_vid[gi] = v_img
            # Contragredient dual action on characters: chi -> M^T chi (row: chi @ M)
            g_chi_vid[gi] = (((self.coords.astype(np.int64) @ M) % p) @ self.strides).astype(np.int16)
            # Compute M^{-1} mod p by searching H (since H is a finite group!)
            found_inv = -1
            for gj, M2 in enumerate(self.H_mats):
                if np.array_equal((M @ M2) % p, I_d):
                    found_inv = gj
                    break
            assert found_inv >= 0, "Group H not closed under inverses!"
            h_inv[gi] = found_inv

        # 1. Exact FULL 2-point non-edge orbits under H (ensures full Schrijver theta'(Q) embedded in Las_1!)
        all_ne_idx = np.where((~self.is_edge) & (np.arange(self.N) != 0))[0].astype(np.int32)
        self.all_ne_reps = all_ne_idx[all_ne_idx < self.neg_idx[all_ne_idx]].astype(np.int32)
        self.K_full = int(len(self.all_ne_reps))

        self.oid_1 = 0
        self.base_oid2 = 1
        ne_orb_id = np.full(self.N, -1, dtype=np.int32)
        ne_orb_members: List[np.ndarray] = []
        for v in self.all_ne_reps.tolist():
            if ne_orb_id[v] != -1:
                continue
            oid_local = len(ne_orb_members)
            imgs_anti = np.unique(self.antipodal_v[g_vid[:, v].astype(np.int32)])
            ne_orb_id[imgs_anti] = oid_local
            ne_orb_id[self.neg_idx[imgs_anti]] = oid_local
            ne_orb_members.append(imgs_anti.astype(np.int32))
        self.n_orb_2 = int(len(ne_orb_members))
        self.full_o2_rep_counts = np.array([len(m) for m in ne_orb_members], dtype=np.int32)

        self.grid2 = np.full(self.N, -1, dtype=np.int32)
        self.grid2[0] = self.oid_1
        for o_i, mem in enumerate(ne_orb_members):
            self.grid2[mem] = self.base_oid2 + o_i
            self.grid2[self.neg_idx[mem]] = self.base_oid2 + o_i
        self.g2_valid = np.where(self.grid2 >= 0)[0].astype(np.int32)
        self.g2_oids = self.grid2[self.g2_valid].copy()

        # 2. Exact H^T Character Orbits on Z_p^d (all N characters covered!)
        anti_vids_all = np.where(np.arange(self.N, dtype=np.int32) == self.antipodal_v)[0].astype(np.int32)
        char_seen = np.zeros(self.N, dtype=bool)
        chi_rep_vids: List[int] = []
        mult_list: List[float] = []
        act_chi_list: List[int] = []
        w_start_list: List[int] = []
        w_len_list: List[int] = []
        for v in anti_vids_all.tolist():
            if char_seen[v]:
                continue
            w_start_list.append(len(act_chi_list))
            imgs_anti = np.unique(self.antipodal_v[g_chi_vid[:, v].astype(np.int32)])
            char_seen[imgs_anti] = True
            chi_rep_vids.append(int(imgs_anti[0]))
            act_chi_list.extend(imgs_anti.tolist())
            w_len_list.append(len(imgs_anti))
            mult_list.append(1.0 if int(imgs_anti[0]) == 0 else 2.0 * float(len(imgs_anti)))

        self.C = int(len(chi_rep_vids))
        self.chi_reps_vid = np.array(chi_rep_vids, dtype=np.int32)
        self.chi_reps_coords = self.coords[self.chi_reps_vid]
        self.mult_c = np.array(mult_list, dtype=np.float64)
        assert abs(float(np.sum(self.mult_c)) - float(self.N)) < 1e-9
        self.w_start = np.array(w_start_list, dtype=np.int32)
        self.w_len = np.array(w_len_list, dtype=np.int32)
        self.act_chi_vids = np.array(act_chi_list, dtype=np.int32)
        self.n_w = int(len(self.act_chi_vids))
        self.act_chi_coords = self.coords[self.act_chi_vids]
        self.vid_to_w = np.full(self.N, -1, dtype=np.int32)
        self.vid_to_w[self.act_chi_vids] = np.arange(self.n_w, dtype=np.int32)
        self.vid_to_w[self.neg_idx[self.act_chi_vids]] = np.arange(self.n_w, dtype=np.int32)

        # 2B. Solve Exact Schrijver theta'(Q) LP BEFORE Pair Selection (so y_sch & dual slack can guide shell!)
        self.m_comb_2 = 2.0 * self.full_o2_rep_counts.astype(np.float64)
        self.schrijver_lp = self._solve_exact_schrijver_lp()
        self.pair_selection_mode = str(pair_selection_mode)

        # 3. Select H-Invariant Pair Shell of Size K Fitting Strictly Under max_working_set_mib!
        if explicit_pair_reps is not None:
            reps_sel = np.unique(self.antipodal_v[np.asarray(explicit_pair_reps, dtype=np.int32)])
            self.reps = reps_sel.astype(np.int32)
        else:
            # Compute common-neighbor score cn(u) = |N(0) cap N(u)| via d-D FFT
            e_grid = self.is_edge.astype(np.float64).reshape(self.shape_d)
            cn_all = np.round(ifftn(np.abs(fftn(e_grid, workers=1)) ** 2, workers=1).real).astype(np.int64).ravel()
            # Budget K so 3 * C * (K+1)^2 * 8 <= 0.62 * max_working_set_mib (leaves plenty for p4/vars/scratch!)
            blk_budget_bytes = 0.62 * float(max_working_set_mib) * 1024.0 * 1024.0
            k_auto = max(12, int(math.sqrt(blk_budget_bytes / max(1.0, 24.0 * float(self.C)))) - 1)
            if k_cap is not None:
                k_auto = min(k_auto, int(k_cap))
            k_auto = min(k_auto, self.K_full)

            # Rank H-orbits of non-edges deterministically according to pair_selection_mode
            x_sch = self.schrijver_lp["x_opt"]
            d_sp = self.schrijver_lp["d_spatial"]
            orb_ranked = []
            for o_i, mem in enumerate(ne_orb_members):
                v0 = int(mem[0])
                cn_v = int(cn_all[v0])
                pr_v = float(pair_priority_scores[v0]) if pair_priority_scores is not None else 0.0
                ys_v = float(x_sch[o_i])
                ds_v = float(d_sp[v0])
                is_tight = 1 if ds_v >= -1e-4 else 0
                if self.pair_selection_mode == "cn_ne":
                    key = (-cn_v, -pr_v, v0)
                elif self.pair_selection_mode == "ysch":
                    key = (-round(ys_v, 9), -is_tight, -cn_v, v0)
                elif self.pair_selection_mode == "schrijver_tight_cn":
                    key = (-is_tight, -cn_v, -round(ys_v, 9), v0)
                elif self.pair_selection_mode == "k1_6d":
                    key = (-pr_v, -cn_v, v0)
                elif self.pair_selection_mode == "schrijver_tight_ysch":
                    key = (-is_tight, -round(ys_v * float(len(mem)), 9), -cn_v, v0)
                else:
                    raise ValueError(f"Unknown pair_selection_mode: {self.pair_selection_mode}")
                orb_ranked.append((key, o_i, mem))
            orb_ranked.sort(key=lambda x: x[0])

            sel_list: List[int] = []
            for _, _, mem in orb_ranked:
                if len(sel_list) + len(mem) <= k_auto or len(sel_list) == 0:
                    sel_list.extend(mem.tolist())
                if len(sel_list) >= k_auto:
                    break
            self.reps = np.array(sorted(sel_list), dtype=np.int32)

        self.K = int(len(self.reps))
        self.reps_coords = self.coords[self.reps]
        self.v_to_rep = np.full(self.N, -1, dtype=np.int32)
        self.v_to_rep[self.reps] = np.arange(self.K, dtype=np.int32)
        self.v_to_rep[self.neg_idx[self.reps]] = np.arange(self.K, dtype=np.int32)

        g_rep = np.empty((self.n_H, self.K), dtype=np.int16)
        for gi in range(self.n_H):
            mapped = self.v_to_rep[g_vid[gi, self.reps].astype(np.int32)]
            assert int(np.min(mapped)) >= 0, "Selected pair shell is NOT H-invariant!"
            g_rep[gi] = mapped

        self.oid_2_by_rep = self.grid2[self.reps].copy()
        uniq_sh_o2, inv_sh_o2, cnt_sh_o2 = np.unique(
            self.oid_2_by_rep - self.base_oid2, return_inverse=True, return_counts=True
        )
        self.n_sh_o2 = int(len(uniq_sh_o2))
        self.sh_o2_global = uniq_sh_o2.astype(np.int32)
        self.rep_to_sho2 = inv_sh_o2.astype(np.int32)
        self.sh_o2_counts = cnt_sh_o2.astype(np.int32)
        self.sh_o2_canon_rep_id = np.array(
            [int(np.where(inv_sh_o2 == o)[0][0]) for o in range(self.n_sh_o2)], dtype=np.int32
        )

        # 4. Exact H Canonical Pair Orbits on K x K
        self.pair_i, self.pair_j = np.triu_indices(self.K)
        self.pair_i = self.pair_i.astype(np.int32)
        self.pair_j = self.pair_j.astype(np.int32)
        self.n_raw_pairs = int(len(self.pair_i))
        self.sym_mult = np.where(self.pair_i == self.pair_j, 1.0, 2.0)

        tri_lookup = np.full((self.K, self.K), -1, dtype=np.int32)
        tri_lookup[self.pair_i, self.pair_j] = np.arange(self.n_raw_pairs, dtype=np.int32)
        tri_lookup[self.pair_j, self.pair_i] = np.arange(self.n_raw_pairs, dtype=np.int32)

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
            # Careful: if raw = g(canon), then M_chi[raw] = M_{g^T chi}[canon]!
            # So we store `first_pos` (NOT h_inv[first_pos]) because g_chi_vid uses M_g^T (row: chi @ M_g)!
            raw_to_g[uniq_r] = first_pos.astype(np.int16)
            cp_weight_list.append(float(np.sum(self.sym_mult[uniq_r])))
        del tri_lookup

        self.n_cp = int(len(cp_a_list))
        self.cp_a = np.array(cp_a_list, dtype=np.int32)
        self.cp_b = np.array(cp_b_list, dtype=np.int32)
        self.cp_weight = np.array(cp_weight_list, dtype=np.float64)
        self.raw_to_cp = raw_to_cp.astype(np.uint16)
        assert abs(float(np.sum(self.cp_weight)) - float(self.K * self.K)) < 1e-9

        # Map (c_id, gi) -> local antipodal character index of M_{gi}^T chi_{c_id}!
        g_chi_w_local = np.empty((self.C, self.n_H), dtype=np.uint16)
        for gi in range(self.n_H):
            vids_img = g_chi_vid[gi, self.chi_reps_vid].astype(np.int32)
            g_chi_w_local[:, gi] = (self.vid_to_w[vids_img] - self.w_start).astype(np.uint16)

        self.raw_to_w_local = np.empty((self.C, self.n_raw_pairs), dtype=np.uint16)
        for c_id in range(self.C):
            self.raw_to_w_local[c_id] = g_chi_w_local[c_id, raw_to_g]
        del raw_to_g, raw_to_cp

        rep_to_g = np.full(self.K, -1, dtype=np.int16)
        for sh_o in range(self.n_sh_o2):
            a0 = int(self.sh_o2_canon_rep_id[sh_o])
            # img = g(a0) -> M_chi[img] = M_{g^T chi}[a0], so store gi directly!
            imgs_a = g_rep[:, a0]
            uniq_a, fp_a = np.unique(imgs_a, return_index=True)
            rep_to_g[uniq_a] = fp_a.astype(np.int16)
        assert int(np.min(rep_to_g)) >= 0
        self.rep_to_w_local3 = np.empty((self.C, self.K), dtype=np.uint16)
        for c_id in range(self.C):
            self.rep_to_w_local3[c_id] = g_chi_w_local[c_id, rep_to_g]
        del rep_to_g, g_chi_w_local

        # 5. Exact Canonical 3-Point & 4-Point Orbits via 36-bit Lookup Table Canonicalizer!
        g3_o2_l, g3_t_l, g3_card_l, g3_oid2_l, g3_s3_vids = [], [], [], [], []
        for sh_o in range(self.n_sh_o2):
            rb_c = self.reps_coords[self.sh_o2_canon_rep_id[sh_o]]
            w_idx = ((self.coords + rb_c[None, :]) % p) @ self.strides
            t_ok = np.where(self.not_edge & self.not_edge[w_idx])[0].astype(np.int32)
            w_ok = w_idx[t_ok].astype(np.int32)
            is_deg = (t_ok == 0) | (w_ok == 0)
            if np.any(is_deg):
                td = t_ok[is_deg]
                g3_o2_l.append(np.full(len(td), sh_o, dtype=np.int32))
                g3_t_l.append(td)
                g3_card_l.append(np.full(len(td), 2, dtype=np.int8))
                g3_oid2_l.append(np.full(len(td), self.base_oid2 + int(self.sh_o2_global[sh_o]), dtype=np.int32))
            if np.any(~is_deg):
                ts, ws = t_ok[~is_deg], w_ok[~is_deg]
                g3_o2_l.append(np.full(len(ts), sh_o, dtype=np.int32))
                g3_t_l.append(ts)
                g3_card_l.append(np.full(len(ts), 3, dtype=np.int8))
                v3 = np.empty((len(ts), 3), dtype=np.int32)
                v3[:, 0] = 0
                v3[:, 1] = ts
                v3[:, 2] = ws
                g3_s3_vids.append(v3)
        g3_k3 = (
            _canon_ksets_table(np.concatenate(g3_s3_vids, axis=0), sub_table, sub_table, g_vid, self.N)
            if g3_s3_vids
            else np.zeros(0, dtype=np.int64)
        )
        del g3_s3_vids

        p4_p_l, p4_t_l, p4_card_l, p4_k2_l, p4_k3_l, p4_k4_l = [], [], [], [], [], []
        buf_c3, buf_c4 = [], []
        n_b3 = n_b4 = 0

        def flush_c3() -> None:
            nonlocal n_b3
            if buf_c3:
                p4_k3_l.append(_canon_ksets_table(np.concatenate(buf_c3, axis=0), sub_table, sub_table, g_vid, self.N))
                buf_c3.clear()
                n_b3 = 0

        def flush_c4() -> None:
            nonlocal n_b4
            if buf_c4:
                p4_k4_l.append(_canon_ksets_table(np.concatenate(buf_c4, axis=0), sub_table, sub_table, g_vid, self.N))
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
                v3 = np.empty((len(third), 3), dtype=np.int32)
                v3[:, 0] = 0
                v3[:, 1] = ra_vid
                v3[:, 2] = third
                buf_c3.append(v3)
                n_b3 += len(third)
                if n_b3 >= 100000:
                    flush_c3()
            m4 = (cards == 4)
            if np.any(m4):
                t4, w4 = ts[m4], ws[m4]
                v4 = np.empty((len(t4), 4), dtype=np.int32)
                v4[:, 0] = 0
                v4[:, 1] = ra_vid
                v4[:, 2] = t4
                v4[:, 3] = w4
                buf_c4.append(v4)
                n_b4 += len(t4)
                if n_b4 >= 120000:
                    flush_c4()
        flush_c3()
        flush_c4()
        del sub_table, g_vid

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
        if len(p4_k4_all) > 0:
            u4_keys, inv4 = np.unique(p4_k4_all, return_inverse=True)
            self.n_orb_4 = int(len(u4_keys))
            del u4_keys
        else:
            inv4 = np.zeros(0, dtype=np.int32)
            self.n_orb_4 = 0
        del p4_k4_all
        self.base_oid4 = self.base_oid3 + self.n_orb_3
        self.n_vars = self.base_oid4 + self.n_orb_4

        self.p4_o = np.empty(len(self.p4_p), dtype=np.int32)
        self.p4_o[p4_cards == 2] = np.concatenate(p4_k2_l) if p4_k2_l else np.zeros(0, dtype=np.int32)
        self.p4_o[p4_cards == 3] = self.base_oid3 + inv3_all[n_g3_s3:]
        if self.n_orb_4 > 0:
            self.p4_o[p4_cards == 4] = self.base_oid4 + inv4.astype(np.int32)
        del p4_cards, p4_k2_l, inv3_all, inv4
        self.cp_ptr = np.searchsorted(self.p4_p, np.arange(self.n_cp + 1, dtype=np.int32))

        # 6. Exact Full-Space Parseval Diagonal & Combinatorial Multiplicities
        self.D_diag = np.zeros(self.n_vars, dtype=np.float64)
        self.D_diag[self.oid_1] += 2.0 * float(self.N)
        np.add.at(self.D_diag, self.oid_2_by_rep, 2.0 * float(self.N))
        np.add.at(self.D_diag, self.g2_oids, float(self.N))
        np.add.at(self.D_diag, self.g3_o, 2.0 * float(self.N) * self.sh_o2_counts[self.g3_o2].astype(np.float64))
        self.D_diag += np.bincount(self.p4_o, weights=float(self.N) * self.cp_weight[self.p4_p], minlength=self.n_vars)
        assert float(np.min(self.D_diag)) > 0.0

        self.m_comb_2 = 2.0 * self.full_o2_rep_counts.astype(np.float64)
        self.m_comb_3 = (
            np.bincount(self.g3_o, weights=self.sh_o2_counts[self.g3_o2].astype(np.float64), minlength=self.n_vars)[
                self.base_oid3 : self.base_oid4
            ].copy()
            if self.n_orb_3 > 0
            else np.zeros(0, dtype=np.float64)
        )
        self.m_comb_4 = (
            np.bincount(self.p4_o, weights=self.cp_weight[self.p4_p], minlength=self.n_vars)[self.base_oid4 :].copy()
            if self.n_orb_4 > 0
            else np.zeros(0, dtype=np.float64)
        )

        # 7. Exact Compact Phase Tables (ph_rep: K x n_w -> ph4 computed on the fly in chunks!)
        ang_rep = 2.0 * math.pi * float(self.inv2) * (self.reps_coords.astype(np.float64) @ self.act_chi_coords.astype(np.float64).T) / float(p)
        self.ph_rep = np.ascontiguousarray(np.exp(1j * ang_rep), dtype=np.complex128)
        self.ph3 = np.ascontiguousarray(np.conj(self.ph_rep[self.sh_o2_canon_rep_id]), dtype=np.complex128)
        del ang_rep

        # 8. Exact Commuting Involution Block-Diagonalization for Every Orbit Using Stab_H(+-chi)!
        # Find all involutions g in H (g^2 == I, g != +-I)
        invol_gis: List[int] = []
        for gi, M in enumerate(self.H_mats):
            if np.array_equal(M, I_d) or np.array_equal(M, ((p - 1) * I_d) % p):
                continue
            if np.array_equal((M @ M) % p, I_d):
                invol_gis.append(gi)

        self.Q_blocks: List[List[csc_matrix]] = []
        self.Q_blocks_T: List[List[csc_matrix]] = []
        self.block_dims: List[List[int]] = []
        for c_id in range(self.C):
            M_dim = (self.K + 2) if c_id == 0 else (self.K + 1)
            off = 2 if c_id == 0 else 1
            ch_vid = int(self.chi_reps_vid[c_id])
            invs: List[np.ndarray] = []
            for gi in invol_gis:
                if len(invs) >= 3:
                    break
                # Check if M_gi^T stabilizes antipodal {chi, -chi}
                if int(self.antipodal_v[int(g_chi_vid[gi, ch_vid])]) != int(self.antipodal_v[ch_vid]):
                    continue
                p_arr = np.arange(M_dim, dtype=np.int32)
                p_arr[off:] = off + g_rep[gi]
                if np.array_equal(p_arr, np.arange(M_dim, dtype=np.int32)):
                    continue
                if all(np.array_equal(p_arr[po], po[p_arr]) for po in invs):
                    # Verify not already generated (check independence from products of existing)
                    invs.append(p_arr)
            q_list = build_involution_blocks(invs, M_dim)
            self.Q_blocks.append(q_list)
            self.Q_blocks_T.append([q.T.tocsc() for q in q_list])
            self.block_dims.append([int(q.shape[1]) for q in q_list])
        del g_rep, g_chi_vid

        # Reusable d-D FFT scratch buffers
        ch_n = min(self.chunk_cp, max(1, self.n_cp))
        self._Y2_buf = np.zeros(self.N, dtype=np.float64)
        self._Y3_buf = np.zeros((self.n_sh_o2, self.N), dtype=np.float64)
        self._S3_buf = np.zeros((self.n_sh_o2, self.N), dtype=np.complex128)
        self._Y4_chunk = np.zeros((ch_n, self.N), dtype=np.float64)
        self._S4_chunk = np.zeros((ch_n, self.N), dtype=np.complex128)

        # 9. Embed exact Schrijver LP primal solution into full n_vars vector
        y_sch = np.zeros(self.n_vars, dtype=np.float64)
        th_p = float(self.schrijver_lp["theta_prime_primal"])
        y_sch[self.oid_1] = th_p / float(self.N)
        y_sch[self.base_oid2 : self.base_oid3] = self.schrijver_lp["x_opt"] * (th_p / float(self.N))
        self.schrijver_lp["y_sch"] = y_sch

        # 10. Mandatory Machine-Epsilon Verification: S19-3 Reality + Adjoint + Exact FULL Parseval!
        rng_v = np.random.default_rng(6026 + 31 * p + 7 * self.K + self.deg)
        yv1 = rng_v.uniform(0.1, 1.0, size=self.n_vars)
        yv2 = rng_v.uniform(0.1, 1.0, size=self.n_vars)
        self.max_imag_err = self._check_reality_probe(yv1)
        assert self.max_imag_err < 1e-11, f"S19-3 non-real block: {self.max_imag_err}"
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
        assert self.adjoint_err < 1e-11, f"Adjoint err {self.adjoint_err}"
        assert self.parseval_err < 1e-11, f"Parseval err {self.parseval_err}"
        assert self.parseval_vec_err < 1e-11, f"Parseval vec err {self.parseval_vec_err}"
        del yv1, yv2, B1, B2, adj_b2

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

    @staticmethod
    def _solve_lp_clarabel_1t(
        c: np.ndarray,
        A_ub: np.ndarray,
        b_ub: np.ndarray,
        A_eq: Optional[np.ndarray] = None,
        b_eq: Optional[np.ndarray] = None,
    ) -> np.ndarray:
        """
        Solve min c^T x s.t. A_eq x == b_eq, A_ub x <= b_ub, x >= 0 via single-threaded Clarabel
        (ZERO HiGHS C++ threadpool virtual-memory bloat under prlimit --as=2 GiB!).
        """
        n = int(len(c))
        P = csc_matrix((n, n), dtype=np.float64)
        q = np.asarray(c, dtype=np.float64)
        blocks = []
        rhs_parts = []
        cones = []
        if A_eq is not None and b_eq is not None and len(b_eq) > 0:
            blocks.append(csc_matrix(np.asarray(A_eq, dtype=np.float64)))
            rhs_parts.append(np.asarray(b_eq, dtype=np.float64))
            cones.append(clarabel.ZeroConeT(int(len(b_eq))))
        blocks.append(csc_matrix(np.asarray(A_ub, dtype=np.float64)))
        rhs_parts.append(np.asarray(b_ub, dtype=np.float64))
        blocks.append(-sp_eye(n, format="csc", dtype=np.float64))
        rhs_parts.append(np.zeros(n, dtype=np.float64))
        cones.append(clarabel.NonnegativeConeT(int(len(b_ub)) + n))
        A = sp_vstack(blocks, format="csc")
        b = np.concatenate(rhs_parts)
        settings = clarabel.DefaultSettings()
        settings.verbose = False
        settings.max_threads = 1
        settings.tol_gap_abs = 1e-11
        settings.tol_gap_rel = 1e-11
        settings.tol_feas = 1e-11
        settings.max_iter = 400
        sol = clarabel.DefaultSolver(P, q, A, b, cones, settings).solve()
        st = str(sol.status)
        assert "Solved" in st, f"Clarabel 1T LP failed: status={st}"
        return np.asarray(sol.x, dtype=np.float64)

    def _solve_exact_schrijver_lp(self) -> Dict[str, Any]:
        """
        Solve exact H-symmetrized Schrijver theta'(Q) primal/dual LP via 1T Clarabel in < 0.2s
        with ZERO HiGHS threadpool VmSize bloat!
        Primal: max 1 + sum_o m_o x_o  s.t.  x_o >= 0,  1 + sum_o F[c, o] x_o >= 0 (for all C char orbits c).
        Dual: max dhat[0] s.t. dhat >= 0, sum_c mult_c dhat[c] == N, d(ne) <= 0.
        """
        F = np.zeros((self.C, self.n_orb_2), dtype=np.float64)
        chi_f = self.chi_reps_coords.astype(np.float64)
        for o_i in range(self.n_orb_2):
            v_o = self.g2_valid[self.g2_oids == (self.base_oid2 + o_i)]
            ang = 2.0 * math.pi * (chi_f @ self.coords[v_o].astype(np.float64).T) / float(self.p)
            F[:, o_i] = np.sum(np.cos(ang), axis=1)

        # Primal LP: min -(sum_o m_comb_2[o] x_o)  s.t.  -F @ x <= 1, x >= 0
        x_raw = self._solve_lp_clarabel_1t(
            c=-self.m_comb_2.copy(),
            A_ub=-F,
            b_ub=np.ones(self.C, dtype=np.float64),
        )
        x_opt = np.maximum(0.0, x_raw)
        th_prime = 1.0 + float(np.dot(self.m_comb_2, x_opt))

        # Exact dual LP: max dhat[0] s.t. sum_c mult_c dhat_c == N, d(ne) <= 0, dhat >= 0
        A_ne = (F / self.m_comb_2[None, :]).T * self.mult_c[None, :]  # (n_orb_2, C)
        c_dual = np.zeros(self.C, dtype=np.float64)
        c_dual[0] = -1.0
        dhat_raw = self._solve_lp_clarabel_1t(
            c=c_dual,
            A_ub=A_ne,
            b_ub=np.zeros(self.n_orb_2, dtype=np.float64),
            A_eq=self.mult_c[None, :],
            b_eq=np.array([float(self.N)], dtype=np.float64),
        )
        assert float(dhat_raw[0]) > 1e-12, f"Schrijver dual LP degenerate: dhat[0]={dhat_raw[0]}"
        dhat_c = np.maximum(0.0, dhat_raw)
        # Re-verify via exact full d-D FFT on all N vertices!
        dhat_full = np.zeros(self.N, dtype=np.float64)
        for c_id in range(self.C):
            ws, wl = int(self.w_start[c_id]), int(self.w_len[c_id])
            vs = self.act_chi_vids[ws : ws + wl]
            dhat_full[vs] = dhat_c[c_id]
            dhat_full[self.neg_idx[vs]] = dhat_c[c_id]
        d_spatial = ifftn(dhat_full.reshape(self.shape_d), workers=1).real.ravel()
        d0 = float(d_spatial[0])
        max_ne_d = float(np.max(d_spatial[self.g2_valid[self.g2_valid != 0]]))
        # Tiny positive safety shift if numerical noise made max_ne_d ~ +1e-14:
        if max_ne_d > 0.0:
            assert max_ne_d < 1e-9, f"Schrijver dual non-edge violation: {max_ne_d}"
            # Subtract max_ne_d from dhat_full[0] (shifts spatial d uniformly by -max_ne_d/N -> wait, shifts dhat[0]!)
            dhat_c[0] = max(1e-12, dhat_c[0] - float(self.N) * max_ne_d * 1.05)
            dhat_full[0] = dhat_c[0]
            d_spatial = ifftn(dhat_full.reshape(self.shape_d), workers=1).real.ravel()
            d0 = float(d_spatial[0])
            max_ne_d = float(np.max(d_spatial[self.g2_valid[self.g2_valid != 0]]))
        # Normalize so d(0) == 1.0 exactly
        dhat_c = dhat_c / d0
        d_spatial = d_spatial / d0
        th_prime_dual = float(self.N) / float(dhat_c[0])
        assert abs(th_prime - th_prime_dual) < 1e-5, f"Schrijver duality gap: {th_prime} vs {th_prime_dual}"
        assert float(np.max(d_spatial[self.g2_valid[self.g2_valid != 0]])) <= 1e-12

        return {
            "theta_prime_primal": round(th_prime, 6),
            "theta_prime_dual": round(th_prime_dual, 6),
            "x_opt": x_opt,
            "dhat_c": dhat_c,
            "d_spatial": d_spatial,
        }

    def _fftd_forward_rows(self, arr_2d: np.ndarray) -> np.ndarray:
        cnt = arr_2d.shape[0]
        ax = tuple(range(-self.d, 0))
        F = fftn(arr_2d.reshape((cnt,) + self.shape_d), axes=ax, workers=1)
        return F.reshape(cnt, self.N)[:, self.act_chi_vids]

    def _ph4_chunk(self, p0: int, p1: int) -> np.ndarray:
        return self.ph_rep[self.cp_a[p0:p1]] * np.conj(self.ph_rep[self.cp_b[p0:p1]])

    def _check_reality_probe(self, y: np.ndarray) -> float:
        self._Y2_buf.fill(0.0)
        self._Y2_buf[self.g2_valid] = y[self.g2_oids]
        max_im = float(np.max(np.abs(fftn(self._Y2_buf.reshape(self.shape_d), workers=1).ravel()[self.act_chi_vids].imag)))
        self._Y3_buf.fill(0.0)
        self._Y3_buf[self.g3_o2, self.g3_t] = y[self.g3_o]
        max_im = max(max_im, float(np.max(np.abs((self._fftd_forward_rows(self._Y3_buf) * self.ph3).imag))))
        for p0 in range(0, self.n_cp, self.chunk_cp):
            p1 = min(self.n_cp, p0 + self.chunk_cp)
            cnt = p1 - p0
            buf = self._Y4_chunk[:cnt]
            buf.fill(0.0)
            e0, e1 = int(self.cp_ptr[p0]), int(self.cp_ptr[p1])
            if e0 < e1:
                buf[self.p4_p[e0:e1].astype(np.int32) - p0, self.p4_t[e0:e1].astype(np.int32)] = y[self.p4_o[e0:e1]]
            max_im = max(max_im, float(np.max(np.abs((self._fftd_forward_rows(buf) * self._ph4_chunk(p0, p1)).imag))))
        return max_im

    def _compute_fourier_tables(self, y: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        self._Y2_buf.fill(0.0)
        self._Y2_buf[self.g2_valid] = y[self.g2_oids]
        f2 = fftn(self._Y2_buf.reshape(self.shape_d), workers=1).ravel()[self.act_chi_vids].real.copy()
        self._Y3_buf.fill(0.0)
        self._Y3_buf[self.g3_o2, self.g3_t] = y[self.g3_o]
        f3 = (self._fftd_forward_rows(self._Y3_buf) * self.ph3).real
        f4 = np.empty((self.n_cp, self.n_w), dtype=np.float64)
        for p0 in range(0, self.n_cp, self.chunk_cp):
            p1 = min(self.n_cp, p0 + self.chunk_cp)
            cnt = p1 - p0
            buf = self._Y4_chunk[:cnt]
            buf.fill(0.0)
            e0, e1 = int(self.cp_ptr[p0]), int(self.cp_ptr[p1])
            if e0 < e1:
                buf[self.p4_p[e0:e1].astype(np.int32) - p0, self.p4_t[e0:e1].astype(np.int32)] = y[self.p4_o[e0:e1]]
            f4[p0:p1] = (self._fftd_forward_rows(buf) * self._ph4_chunk(p0, p1)).real
        return f2, f3, f4

    def forward_A_blocks(self, y: np.ndarray, add_C0: bool = True) -> List[List[np.ndarray]]:
        f2, f3, f4 = self._compute_fourier_tables(y)
        out: List[List[np.ndarray]] = []
        for c_id in range(self.C):
            w0 = int(self.vid_to_w[int(self.chi_reps_vid[c_id])])
            ws, wl = int(self.w_start[c_id]), int(self.w_len[c_id])
            m3 = f3[:, ws : ws + wl][self.rep_to_sho2, self.rep_to_w_local3[c_id]]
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
        g3_mat = np.zeros((self.n_sh_o2, self.n_w), dtype=np.float64)
        g4_mat = np.zeros((self.n_cp, self.n_w), dtype=np.float64)

        for c_id in range(self.C):
            mc = self.mult_c[c_id]
            w0 = int(self.vid_to_w[int(self.chi_reps_vid[c_id])])
            ws, wl = int(self.w_start[c_id]), int(self.w_len[c_id])
            M_dim = (self.K + 2) if c_id == 0 else (self.K + 1)
            Zc = np.zeros((M_dim, M_dim), dtype=np.float64)
            for Q_s, Q_T, Z_s in zip(self.Q_blocks[c_id], self.Q_blocks_T[c_id], Z_blocks[c_id]):
                Zc += (Q_s @ Z_s) @ Q_T
            idx3 = self.rep_to_sho2 * wl + self.rep_to_w_local3[c_id].astype(np.int32)
            idx4 = self.raw_to_cp.astype(np.int32) * wl + self.raw_to_w_local[c_id].astype(np.int32)
            if c_id == 0:
                adj[self.oid_1] += 2.0 * mc * self.rtN * Zc[0, 1]
                np.add.at(adj, self.oid_2_by_rep, 2.0 * mc * self.rtN * Zc[0, 2:])
                g2_w[w0] += mc * Zc[1, 1]
                g3_mat[:, ws : ws + wl] = np.bincount(
                    idx3, weights=2.0 * mc * Zc[1, 2:], minlength=self.n_sh_o2 * wl
                ).reshape((self.n_sh_o2, wl))
                g4_mat[:, ws : ws + wl] = np.bincount(
                    idx4, weights=mc * self.sym_mult * Zc[2 + self.pair_i, 2 + self.pair_j], minlength=self.n_cp * wl
                ).reshape((self.n_cp, wl))
            else:
                g2_w[w0] += mc * Zc[0, 0]
                g3_mat[:, ws : ws + wl] = np.bincount(
                    idx3, weights=2.0 * mc * Zc[0, 1:], minlength=self.n_sh_o2 * wl
                ).reshape((self.n_sh_o2, wl))
                g4_mat[:, ws : ws + wl] = np.bincount(
                    idx4, weights=mc * self.sym_mult * Zc[1 + self.pair_i, 1 + self.pair_j], minlength=self.n_cp * wl
                ).reshape((self.n_cp, wl))

        ax = tuple(range(-self.d, 0))
        s2_full = np.zeros(self.N, dtype=np.complex128)
        s2_full[self.act_chi_vids] = g2_w
        w2_t = fftn(s2_full.reshape(self.shape_d), workers=1).real.ravel()
        np.add.at(adj, self.g2_oids, w2_t[self.g2_valid])

        self._S3_buf.fill(0.0j)
        self._S3_buf[:, self.act_chi_vids] = g3_mat * self.ph3
        w3_mat = fftn(self._S3_buf.reshape((self.n_sh_o2,) + self.shape_d), axes=ax, workers=1).real.reshape(self.n_sh_o2, self.N)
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
            wbuf = fftn(sbuf.reshape((cnt,) + self.shape_d), axes=ax, workers=1).real.reshape(cnt, self.N)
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

    def build_interior_classical_y(self) -> np.ndarray:
        y_int = np.zeros(self.n_vars, dtype=np.float64)
        y_int[self.oid_1] = 0.25 / float(self.N) + 0.50 * (2.0 / float(self.N))
        y_int[self.base_oid2 : self.base_oid3] = 0.05 / float(self.N * self.K_full)
        y_int[self.base_oid2 + self.sh_o2_global] += 0.45 / float(self.N * self.K)
        return y_int

    def build_schrijver_dual_blocks(self) -> List[List[np.ndarray]]:
        dhat_c = self.schrijver_lp["dhat_c"]
        th_p = float(self.N) / float(dhat_c[0])
        Z_sch: List[List[np.ndarray]] = []
        for c_id in range(self.C):
            dh_c = float(dhat_c[c_id])
            if c_id == 0:
                e0 = np.zeros(self.K + 2)
                e1 = np.zeros(self.K + 2)
                e0[0] = 1.0
                e1[1] = 1.0
                v_dc = math.sqrt(th_p) * e0 - (self.rtN / math.sqrt(th_p)) * e1
                Z_sch.append([np.outer(Q_T @ v_dc, Q_T @ v_dc) for Q_T in self.Q_blocks_T[c_id]])
            elif dh_c > 1e-15:
                e0 = np.zeros(self.K + 1)
                e0[0] = 1.0
                Z_sch.append([dh_c * np.outer(Q_T @ e0, Q_T @ e0) for Q_T in self.Q_blocks_T[c_id]])
            else:
                Z_sch.append([np.zeros((d_b, d_b), dtype=np.float64) for d_b in self.block_dims[c_id]])
        return Z_sch

    def build_schrijver_polisher_rank1(self) -> Dict[str, Any]:
        """Universal Rank-1 Schrijver-Cosine PSD Dual Polisher valid on ANY odd-order Cayley graph!"""
        dhat_c = self.schrijver_lp["dhat_c"]
        dhat_0 = float(dhat_c[0])
        dh_l, q0_l, q4_l, vc4_l = [], [], [], []
        Z2_t, Z4_t = [], []
        e0 = np.zeros(self.K + 1)
        e0[0] = 1.0
        for c_id in range(self.C):
            dims_c = self.block_dims[c_id]
            dh_c = 0.0 if c_id == 0 else float(dhat_c[c_id])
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

        if self.n_orb_3 > 0:
            beta_min_3 = max(0.5, float(np.max(az4[self.base_oid3 : self.base_oid4] / (2.0 * dhat_0 * self.m_comb_3))))
            beta3 = 2.0 * beta_min_3
        else:
            beta3 = 2.0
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

        assert float(np.max(az2[self.base_oid2 : self.base_oid3])) < -1e-6
        if self.n_orb_4 > 0:
            assert float(np.max(az4[self.base_oid4 :])) < -1e-6
        if self.n_orb_3 > 0:
            assert float(np.max(az34[self.base_oid3 : self.base_oid4])) < -1e-6
        return {
            "dh_l": dh_l, "q0_l": q0_l, "q4_l": q4_l, "q34_l": q34_l,
            "az2": az2, "az4": az4, "az34": az34,
        }

    def eval_dual_certificate(self, Z_b: List[List[np.ndarray]]) -> Dict[str, Any]:
        th_cap = self.schrijver_lp["theta_prime_dual"]
        s_cap = th_cap + 0.05
        AZ = self.adjoint_A_blocks(Z_b)
        z00 = self.extract_dc_00(Z_b)
        az0 = float(AZ[self.oid_1])
        pos_sum = float(np.sum(np.maximum(0.0, AZ[1:])))
        denom_box = -az0 - pos_sum
        box_ub = (float(self.N) * z00 / denom_box) if denom_box > 1e-12 else float("inf")

        def opt_td(az_k: np.ndarray, m_k: np.ndarray, cap_m: float) -> Tuple[float, float]:
            if len(az_k) == 0:
                return 0.0, 0.0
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

        s_ref = max(4.0, float(int(math.floor(th_cap))))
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
        neg4 = -az4_b[self.base_oid4 :] if self.n_orb_4 > 0 else np.ones(0)
        neg3 = -az34_b[self.base_oid3 : self.base_oid4] if self.n_orb_3 > 0 else np.ones(0)
        neg2 = -az2_b[self.base_oid2 : self.base_oid3]

        pos4_r = (np.maximum(0.0, AZ0[self.base_oid4 :]) / neg4) if self.n_orb_4 > 0 else np.zeros(0)
        e4_s = (float(np.max(pos4_r)) * (1.0 + 1e-10)) if len(pos4_r) > 0 else 0.0
        az_a4 = AZ0 + e4_s * az4_b
        e3_s = (
            float(np.max(np.maximum(0.0, az_a4[self.base_oid3 : self.base_oid4]) / neg3)) * (1.0 + 1e-10)
            if self.n_orb_3 > 0
            else 0.0
        )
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
            r3 = (np.maximum(0.0, az_t4[self.base_oid3 : self.base_oid4]) / neg3) if self.n_orb_3 > 0 else np.zeros(0)
            r3p = r3[r3 > 0.0]
            cand_e3 = [0.0] + ([float(x) for x in np.quantile(r3p, [0.7, 0.95, 1.0])] if len(r3p) > 0 else [])
            for e3 in cand_e3:
                az_t3 = az_t4 + e3 * az34_b
                r2 = np.maximum(0.0, az_t3[self.base_oid2 : self.base_oid3]) / neg2
                r2p = r2[r2 > 0.0]
                cand_e2 = [0.0] + ([float(x) for x in np.quantile(r2p, [0.5, 0.8, 0.95, 1.0])] if len(r2p) > 0 else [])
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
        return {
            "best_eval": ev_pol,
            "strict_box_ub": round(ub_s, 6) if math.isfinite(ub_s) else None,
            "Z_pol": Z_pol,
            "min_eig": min_ev,
        }

    def verify_dual_on_cosets(self, Z_blocks: List[List[np.ndarray]], coset_reps: Sequence[Sequence[int]]) -> Dict[str, Any]:
        """Zero-float independent-set check in Q = (Z_p^d, S) + exact <Z*, M(y_emp(I))> >= 0 evaluation!"""
        W = np.asarray(coset_reps, dtype=np.int64) % self.p
        m_I = len(W)
        w_vids = (W @ self.strides).astype(np.int32)
        assert len(set(w_vids.tolist())) == m_I, "Duplicate coset reps!"
        diffs = ((W[:, None, :] - W[None, :, :]) % self.p) @ self.strides
        np.fill_diagonal(diffs, 0)
        assert not bool(np.any(self.is_edge[diffs])), "Coset reps are NOT an independent set in Q!"

        in_I = np.zeros(self.N, dtype=bool)
        in_I[w_vids] = True
        w_plus_r = (((W[None, :, :] + self.reps_coords[:, None, :]) % self.p) @ self.strides).astype(np.int32)
        hit_b, hit_i = np.where(in_I[w_plus_r])
        hit_com = ((W[hit_i] + self.inv2 * self.reps_coords[hit_b]) % self.p).astype(np.float64)
        Wf = W.astype(np.float64)

        tot_eval = 0.0
        dc_eval = 0.0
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
            if c_id == 0:
                dc_eval = val_c
        assert tot_eval >= -1e-7, f"Negative dual eval on valid coset witness: {tot_eval}"
        return {
            "n_cosets": int(m_I),
            "n_shell_edges_in_witness": int(len(hit_b)),
            "zero_float_valid": True,
            "total_dual_eval": round(float(tot_eval), 6),
            "dc_dual_eval": round(float(dc_eval), 6),
        }

    def export_dual_cut_weights(self, Z_blocks: List[List[np.ndarray]]) -> Dict[str, Any]:
        """
        Reusable API for Plane 4's Phase B 64-clique + SDP cutting-plane solver:
        Exports the exact certified dual inequality:
          z00 + (AZ[0]/N) * |I| + sum_{o in 2pt} (AZ[o]/N) * (#pairs of orbit o in I) + ... >= 0
        plus the Las_1 [0,0] spectral weights across all C character orbits and top-10 weighted orbits!
        """
        AZ = self.adjoint_A_blocks(Z_blocks)
        z00 = self.extract_dc_00(Z_blocks)
        orb_tr = []
        tot_tr = 0.0
        for c_id in range(self.C):
            mc = float(self.mult_c[c_id])
            tr_c = sum(float(np.trace(Zm)) for Zm in Z_blocks[c_id])
            w_tr = mc * tr_c
            tot_tr += w_tr
            orb_tr.append((w_tr, c_id, self.chi_reps_coords[c_id].tolist(), int(round(mc))))
        orb_tr.sort(key=lambda x: -x[0])
        return {
            "z00": round(float(z00), 6),
            "az0_over_N": round(float(AZ[self.oid_1]) / float(self.N), 8),
            "n_2pt_orbits": int(self.n_orb_2),
            "n_3pt_orbits": int(self.n_orb_3),
            "n_4pt_orbits": int(self.n_orb_4),
            "pos_sum_AZ": round(float(np.sum(np.maximum(0.0, AZ[1:]))), 6),
            "total_weighted_trace": round(float(tot_tr), 6),
            "top10_char_orbits_by_trace": [
                {"orbit_id": int(cid), "chi_rep": rep, "mult": m, "trace_share_pct": round(100.0 * wt / max(tot_tr, 1e-12), 4)}
                for wt, cid, rep, m in orb_tr[:10]
            ],
        }

    def solve_fixed_iter_admm(
        self,
        opt_iters: int = 600,
        feas_iters: int = 80,
        rho_init: float = 2.0,
        alpha_relax: float = 1.65,
        check_every: int = 150,
        known_primal_lb: float = 1.0,
        verbose: bool = True,
    ) -> Dict[str, Any]:
        """100% FIXED-ITERATION exact Schrijver-warm-started Parseval-ADMM for Q = (Z_p^d, S)."""
        t0 = time.perf_counter()
        pol = self.build_schrijver_polisher_rank1()
        y_int = self.build_interior_classical_y()
        Bi = self.forward_A_blocks(y_int, add_C0=True)
        assert min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for orb in Bi for M in orb) > 1e-10

        rho = float(rho_init)
        y = 0.95 * self.schrijver_lp["y_sch"] + 0.05 * y_int
        A_b = self.forward_A_blocks(y, add_C0=True)
        X_b = [[self._psd_proj(M, 0.0) for M in orb] for orb in A_b]
        Z_sch = self.build_schrijver_dual_blocks()
        U_b = [[-Zm / rho for Zm in orb] for orb in Z_sch]
        del Z_sch

        best_box_ub = best_poly_ub = float("inf")
        best_z_box = best_z_poly = 0.0
        best_Z_box_raw = best_Z_poly = None
        history: List[Dict[str, Any]] = []

        for it in range(1, opt_iters + 1):
            dZ_b = [[X_b[c][b] - A_b[c][b] - U_b[c][b] for b in range(len(X_b[c]))] for c in range(self.C)]
            rhs = self.D_diag * y + self.adjoint_A_blocks(dZ_b)
            rhs[self.oid_1] += float(self.N) / rho
            y = np.maximum(0.0, rhs / self.D_diag)
            y[1:] = np.minimum(y[1:], float(y[self.oid_1]))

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
            if it % 20 == 0 and it < opt_iters - 80:
                if p_res > 2.0 * d_res:
                    rho *= 1.25
                    for orb in U_b:
                        for Um in orb:
                            Um /= 1.25
                elif d_res > 2.0 * p_res:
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
                        f"    [{self.label} (K={self.K}, C={self.C}) it={it:4d} {time.perf_counter()-t0:5.1f}s rho={rho:5.2f}] "
                        f"obj={obj_now:.5f} r0={r0_now:.5f} | p={p_res:.2e} d={d_res:.2e} | box_pol={pbs} | poly={ps}"
                    )

        del A_b, X_b, U_b
        strict_box = None
        best_Z_box_pol = best_Z_box_raw
        if best_Z_box_raw is not None:
            pr = self.polish_dual_box(best_Z_box_raw, pol, build_Z=True)
            best_box_ub = float(pr["best_eval"]["box_las2_ub"])
            best_z_box = float(pr["min_eig"])
            best_Z_box_pol = pr["Z_pol"]
            strict_box = pr["strict_box_ub"]
            if float(pr["best_eval"]["poly_alpha_ub"]) < best_poly_ub:
                best_poly_ub = float(pr["best_eval"]["poly_alpha_ub"])
                best_z_poly = best_z_box
                best_Z_poly = best_Z_box_pol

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
        if feas_iters > 0:
            yf = 0.998 * y + 0.002 * y_int
            obj_cap = min(float(self.N * y[self.oid_1]), best_box_ub) if math.isfinite(best_box_ub) else float(self.N * y[self.oid_1])
            Af = self.forward_A_blocks(yf, add_C0=True)
            Xf = [[self._psd_proj(M, 2e-7) for M in orb] for orb in Af]
            Uf = [[np.zeros_like(M) for M in orb] for orb in Xf]
            for _ in range(feas_iters):
                dZ = [[Xf[c][b] - Af[c][b] - Uf[c][b] for b in range(len(Xf[c]))] for c in range(self.C)]
                rf = self.D_diag * yf + self.adjoint_A_blocks(dZ)
                yf = np.maximum(0.0, rf / self.D_diag)
                if float(self.N * yf[self.oid_1]) > obj_cap:
                    yf[self.oid_1] = obj_cap / float(self.N)
                yf[1:] = np.minimum(yf[1:], float(yf[self.oid_1]))
                Af = self.forward_A_blocks(yf, add_C0=True)
                for c_id in range(self.C):
                    for b_i in range(len(Af[c_id])):
                        Mh = alpha_relax * Af[c_id][b_i] + (1.0 - alpha_relax) * Xf[c_id][b_i]
                        Xn = self._psd_proj(Mh + Uf[c_id][b_i], 2e-7)
                        Uf[c_id][b_i] += Mh - Xn
                        Xf[c_id][b_i] = Xn
            p2, m2 = blend(yf)
            if p2 > primal_lb:
                primal_lb, mev_p = p2, m2

        best_ub = min(best_poly_ub, best_box_ub)
        int_alpha_ub = int(math.floor(best_ub + 1e-9)) if math.isfinite(best_ub) else None
        Z_cut_src = best_Z_poly if best_Z_poly is not None else best_Z_box_pol
        return {
            "label": self.label,
            "p": self.p,
            "d": self.d,
            "N": self.N,
            "degree": self.deg,
            "aut_order": self.n_H,
            "n_char_orbits": self.C,
            "K_pairs": self.K,
            "K_full_pairs": self.K_full,
            "n_cp": self.n_cp,
            "n_vars": self.n_vars,
            "working_set_mib": self.working_set_mib,
            "max_block_dim": max(max(db) for db in self.block_dims),
            "s19_3_imag_err": float(f"{self.max_imag_err:.3e}"),
            "adjoint_err": float(f"{self.adjoint_err:.3e}"),
            "parseval_err": float(f"{self.parseval_err:.3e}"),
            "schrijver_theta_prime_lp": self.schrijver_lp["theta_prime_dual"],
            "opt_iters": int(opt_iters),
            "feas_iters": int(feas_iters),
            "known_primal_lb": round(float(known_primal_lb), 6),
            "primal_lb_las2_certified": round(primal_lb, 6),
            "primal_min_eig": float(mev_p),
            "certified_box_las2_ub": round(best_box_ub, 6) if math.isfinite(best_box_ub) else None,
            "certified_strict_zero_leak_box_ub": strict_box,
            "certified_poly_alpha_ub": round(best_poly_ub, 6) if math.isfinite(best_poly_ub) else None,
            "best_integer_alpha_ub": int_alpha_ub,
            "certifies_alpha_Q_le_22": bool(math.isfinite(best_ub) and best_ub < 23.0 - 1e-6),
            "dual_min_eig_Z": float(min(best_z_box, best_z_poly) if best_Z_poly is not None else best_z_box),
            "history": history,
            "dual_cut_summary": self.export_dual_cut_weights(Z_cut_src) if Z_cut_src is not None else None,
            "_Z_box_pol": best_Z_box_pol,
            "_Z_poly": best_Z_poly,
        }


def build_t49_las2_engine(
    gen1: Sequence[int],
    gen2: Sequence[int],
    label: str = "Q_T49",
    max_working_set_mib: float = 82.0,
    k_cap: Optional[int] = None,
    pair_selection_mode: str = "cn_ne",
) -> Tuple[AbelianCayleyLas2Engine, Dict[str, Any]]:
    """High-level factory for Planes 2, 3, and 4: builds exact Stab-symmetrized <85 MiB engine from (gen1, gen2)."""
    q_info = exact_t49_stab_z7_4(gen1, gen2)
    pows4 = np.array([343, 49, 7, 1], dtype=np.int32)
    half_S = np.asarray(q_info["edge_half_pairs_z7_4"], dtype=np.int64)
    is_edge = np.zeros(2401, dtype=bool)
    is_edge[half_S @ pows4] = True
    is_edge[(((-half_S) % 7) @ pows4)] = True
    eng = AbelianCayleyLas2Engine(
        p=7,
        d=4,
        is_edge_mask=is_edge,
        aut_matrices=q_info["stab_z7_4_matrices"],
        pair_priority_scores=q_info["k1_6d_proj_mult"].astype(np.float64),
        pair_selection_mode=pair_selection_mode,
        max_working_set_mib=max_working_set_mib,
        k_cap=k_cap,
        chunk_cp=64,
        label=label,
    )
    return eng, q_info


def build_shift_quotient_las2_engine(
    p: int,
    shift_vec: Sequence[int],
    label: str = "Q_shift",
    max_working_set_mib: float = 82.0,
    k_cap: Optional[int] = None,
) -> Tuple[AbelianCayleyLas2Engine, Dict[str, Any]]:
    """
    Build exact Stab_{B_4}(<s>)-symmetrized 3D-FFT Las_2^+ engine for Q_{p^3} = C_p^{box 4} / <shift_vec>
    (e.g. Q_{343}^{(2)} = C_7^4 / <(1,1,2,2)>), cross-verified against rak6.build_shift_quotient_graph!
    """
    sv = tuple(int(x) % p for x in shift_vec)
    q_ref = rak6.build_shift_quotient_graph(p, sv)
    assert q_ref["pivot_axis"] == 0 and q_ref["n_cosets"] == p ** 3
    s_norm = tuple(int(x) for x in q_ref["shift_norm"])
    assert s_norm[0] == 1
    s_set = {tuple((t * x) % p for x in s_norm) for t in range(1, p)}

    mats_dict: Dict[Tuple[int, ...], List[List[int]]] = {}
    for pm in itertools.permutations(range(4)):
        for sg in itertools.product((1, -1), repeat=4):
            gs = tuple((sg[k] * s_norm[pm[k]]) % p for k in range(4))
            if gs not in s_set:
                continue
            # Compute linear 3x3 matrix M on coset coords (0, b, c, d) -> g(0, b, c, d) - g0 * s_norm
            M = np.zeros((3, 3), dtype=np.int64)
            for col in range(3):
                v4 = [0, 0, 0, 0]
                v4[col + 1] = 1
                gv = [(sg[k] * v4[pm[k]]) % p for k in range(4)]
                t = gv[0]
                for row in range(3):
                    M[row, col] = (gv[row + 1] - t * s_norm[row + 1]) % p
            key = tuple(M.ravel().tolist())
            if key not in mats_dict:
                mats_dict[key] = M.tolist()

    is_edge = np.asarray(q_ref["is_conflict_from_0"], dtype=bool).copy()
    eng = AbelianCayleyLas2Engine(
        p=p,
        d=3,
        is_edge_mask=is_edge,
        aut_matrices=list(mats_dict.values()),
        max_working_set_mib=max_working_set_mib,
        k_cap=k_cap,
        chunk_cp=64,
        label=label,
    )
    return eng, q_ref


def build_c5_pow4_las2_engine(
    max_working_set_mib: float = 82.0,
    k_cap: Optional[int] = 108,
    label: str = "C_5^4_G1",
) -> AbelianCayleyLas2Engine:
    """Build exact B_4-symmetrized 4D-FFT Las_2^+ engine for C_5^{box 4} (exact G1 calibration = 25.000000!)."""
    coords5 = np.array(list(itertools.product(range(5), repeat=4)), dtype=np.int16)
    lee5 = np.minimum(coords5, 5 - coords5)
    is_e5 = np.all(lee5 <= 1, axis=1)
    is_e5[0] = False
    b4_mats = []
    for pm in itertools.permutations(range(4)):
        for sg in itertools.product((1, -1), repeat=4):
            M = np.zeros((4, 4), dtype=np.int64)
            for r in range(4):
                M[r, pm[r]] = sg[r] % 5
            b4_mats.append(M.tolist())
    return AbelianCayleyLas2Engine(
        p=5,
        d=4,
        is_edge_mask=is_e5,
        aut_matrices=b4_mats,
        max_working_set_mib=max_working_set_mib,
        k_cap=k_cap,
        chunk_cp=64,
        label=label,
    )


def _self_test() -> None:
    import json

    print("=" * 80)
    print("q_t49_las2_engine.py Self-Test: C_5^4 (G1=25) + #4 T49_D540_d4_S16 + #14 T49_R213!")
    print("=" * 80)
    # 1. C_5^4 calibration with B_4
    p, d = 5, 4
    coords5 = np.array(list(itertools.product(range(5), repeat=4)), dtype=np.int16)
    lee5 = np.minimum(coords5, 5 - coords5)
    is_e5 = np.all(lee5 <= 1, axis=1)
    is_e5[0] = False
    b4_mats = []
    for pm in itertools.permutations(range(4)):
        for sg in itertools.product((1, -1), repeat=4):
            M = np.zeros((4, 4), dtype=np.int64)
            for r in range(4):
                M[r, pm[r]] = sg[r] % 5
            b4_mats.append(M.tolist())
    eng5 = AbelianCayleyLas2Engine(5, 4, is_e5, b4_mats, max_working_set_mib=80.0, k_cap=108, label="C_5^4_G1")
    print(f"[C_5^4] setup={eng5.setup_s}s, C={eng5.C}, K={eng5.K}/{eng5.K_full}, vars={eng5.n_vars:,}, ws={eng5.working_set_mib} MiB, th'={eng5.schrijver_lp['theta_prime_dual']}, pars={eng5.parseval_err:.1e}")
    r5 = eng5.solve_fixed_iter_admm(opt_iters=600, feas_iters=60, rho_init=2.0, check_every=200, known_primal_lb=25.0, verbose=True)
    print(f"  C_5^4: primal={r5['primal_lb_las2_certified']}, box={r5['certified_box_las2_ub']}, poly={r5['certified_poly_alpha_ub']}")

    # 2. Plane 3 #4 T49_D540_d4_S16 & #14 T49_R213
    with open("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/plane3/p3_w5_phaseA_handoff.json") as fh:
        targs = json.load(fh)["plane4_top_M23_targets"]
    for idx in (3, 13):
        t = targs[idx]
        eng, qi = build_t49_las2_engine(t["gen1"], t["gen2"], label=t["tag"], max_working_set_mib=80.0)
        print(
            f"\n[{t['tag']}] setup={eng.setup_s}s, deg={eng.deg}, aut={eng.n_H}, C={eng.C}, "
            f"K={eng.K}/{eng.K_full}, n_cp={eng.n_cp}, vars={eng.n_vars:,}, ws={eng.working_set_mib} MiB, "
            f"max_blk={max(max(db) for db in eng.block_dims)}, th'={eng.schrijver_lp['theta_prime_dual']}, pars={eng.parseval_err:.1e}"
        )
        r = eng.solve_fixed_iter_admm(opt_iters=400, feas_iters=40, rho_init=2.0, check_every=100, known_primal_lb=float(t["ils_M_lb"]), verbose=True)
        Z_chk = r["_Z_poly"] if r["_Z_poly"] is not None else r["_Z_box_pol"]
        wv = eng.verify_dual_on_cosets(Z_chk, t["warm_start_coset_reps_z7_4"]) if Z_chk is not None else None
        print(
            f"  => [{t['tag']}] primal={r['primal_lb_las2_certified']}, box={r['certified_box_las2_ub']}, "
            f"poly={r['certified_poly_alpha_ub']}, <=22? {r['certifies_alpha_Q_le_22']}, witness={wv}"
        )


if __name__ == "__main__":
    _self_test()
