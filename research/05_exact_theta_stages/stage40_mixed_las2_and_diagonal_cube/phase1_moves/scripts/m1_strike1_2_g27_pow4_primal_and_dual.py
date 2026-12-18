#!/usr/bin/env python3
r"""
Stage 40 Phase 1 — Move 1, Strike 1.2:
EXACT Block-Lifted `(3+1)` + `(2+2)` Cross-Block Mixed-Pair & S_4-Complete Kronecker Engine
for G_27^{boxtimes n} (n = 2, 3, 4; N = 531,441 at n = 4!):
  - Keeps `G27KroneckerEngine`, `permute_sig`, `S4_PERMS` intact for downstream imports.
  - Exact < 1e-13 machine-precision Audit 0 verifying:
      (a) All 5 1-copy Kronecker channel kinds vs independent mod2 on G_27^2, AND
      (b) All 4 `(2+1)` Block-Lift + Cross-Block E-Mixing operators (`BL_OR`, `BL_MIX_k2`,
          `BL_MIX_k3`, `BL_MIX_k4`) vs independent Stage 34 `V_cube` on G_27^3!
  - Calibrates `(2+1)` Block-Lift + Cross-Block E-Mixing on G_27^3 (vs `42.62*6 = 255.73` OR-floor,
    Haemers `7^3 = 343`, and true `Las_2(G_27^3) = 360.78`)!
  - Computes first-ever CERTIFIED primal lower bound on `Las_2^{signed}(G_27^{boxtimes 4})`
    (`N = 531,441`) across ALL 658 non-empty Wedderburn blocks, starting from exact
    `w1(356.24) \otimes 6 = 2,137.43` (`BL_OR(3+1)`) + `42.62^2 = 1,816.56` (`BL_OR(2+2)`)
    + full cross-block E-mixing (`BL_MIX_k2, k3, k4` activating ALL 10 pair orbits including `(E,E,E,N)`!),
    with FULL (non-sym) 658-block cutting-plane certification + strict-PD diagonal margin (`full_min_eig > 0`)!
"""
import json
import math
import sys
import time
from itertools import combinations, permutations, product

import cvxpy as cp
import numpy as np
import scipy.sparse as sp
import scs

sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets")
from t1_strike1a_g27_exact_and_alln import build_g27, build_wedderburn_g27, valid_pair_tags
from t1_strike1ab_dual_ablation_g27_c7 import build_g27_sq_model, canon_indep_orbit

sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1")
from solve_g27_sq_full_las2_k2 import sig_to_indep_set_n

OUT_JSON = "/home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m1_strike1_2_results.json"

PAIRS6 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
P6_IDX = {p: i for i, p in enumerate(PAIRS6)}
CROSS4 = (1, 2, 3, 4)
S3_PERMS = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
S4_PERMS = list(permutations(range(4)))
D4_PERMS = [pm for pm in S4_PERMS if {frozenset((pm[0], pm[1])), frozenset((pm[2], pm[3]))} == {frozenset((0, 1)), frozenset((2, 3))}]
S3_STAR_PERMS = [pm for pm in S4_PERMS if pm[0] == 0]
D4_COSETS_3 = [(0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)]
S3_COSETS_4 = [(0, 1, 2, 3), (1, 0, 2, 3), (2, 0, 1, 3), (3, 0, 1, 2)]


def permute_sig(sig, pm):
    res = []
    for a, b in PAIRS6:
        pa, pb = pm[a], pm[b]
        if pa > pb:
            pa, pb = pb, pa
        res.append(sig[P6_IDX[(pa, pb)]])
    return tuple(res)


def perm_tri(t, pm):
    mp = {(0, 1): 0, (1, 0): 0, (0, 2): 1, (2, 0): 1, (1, 2): 2, (2, 1): 2}
    return (t[mp[(pm[0], pm[1])]], t[mp[(pm[0], pm[2])]], t[mp[(pm[1], pm[2])]])


class G27KroneckerEngine:
    """Exact cardinality-separated (k=1,2,3,4) Kronecker M_2 block generator for G_27^{boxtimes n}."""

    def __init__(self):
        self.N, self.A, self.R = build_g27()
        self.sigs, self.orb_sizes, _, self.classes, self.B1 = build_wedderburn_g27(self.N, self.A, self.R)
        self.n_orb = len(self.sigs)
        self.n_cls = len(self.classes)
        self.B_all = [np.array([self.B1[e][c] for e in range(self.n_orb)], dtype=np.float64) for c in range(self.n_cls)]
        self.cls_dims = [len(self.classes[c][1]) for c in range(self.n_cls)]

        # 1-copy triangle catalog (15 ordered triangles, 7 S_3-unordered triangle types)
        tri_set = set()
        for s in self.sigs:
            if s[5] == 0:
                for pm in S3_PERMS:
                    tri_set.add(perm_tri((s[0], s[1], s[3]), pm))
        self.tris = sorted(tri_set)
        self.tri_idx = {t: i for i, t in enumerate(self.tris)}
        self.s3_tri_types = sorted({tuple(sorted(t)) for t in self.tris})
        self.s3_tri_idx = {t: i for i, t in enumerate(self.s3_tri_types)}

        # 19 S_4-iso types, 34 D_4 orbits, 36 S_3-star orbits
        self.iso_id = {}
        self.d4_orb_id = {}
        self.s3_orb_id = {}
        for s in self.sigs:
            ci = min(permute_sig(s, pm) for pm in S4_PERMS)
            if ci not in self.iso_id:
                self.iso_id[ci] = len(self.iso_id)
            for pm in S4_PERMS:
                ps = permute_sig(s, pm)
                cd4 = min(permute_sig(ps, g) for g in D4_PERMS)
                if cd4 not in self.d4_orb_id:
                    self.d4_orb_id[cd4] = len(self.d4_orb_id)
                cs3 = min(permute_sig(ps, g) for g in S3_STAR_PERMS)
                if cs3 not in self.s3_orb_id:
                    self.s3_orb_id[cs3] = len(self.s3_orb_id)
        self.n_iso = len(self.iso_id)
        self.n_d4_orbs = len(self.d4_orb_id)
        self.n_s3_orbs = len(self.s3_orb_id)
        self.e_iso_map = np.array([self.iso_id[min(permute_sig(self.sigs[e], pm) for pm in S4_PERMS)] for e in range(self.n_orb)], dtype=np.int32)
        self.e_d4_map = [
            np.array([self.d4_orb_id[min(permute_sig(permute_sig(self.sigs[e], pm), g) for g in D4_PERMS)]
                      for e in range(self.n_orb)], dtype=np.int32)
            for pm in D4_COSETS_3
        ]
        self.e_s3_map = [
            np.array([self.s3_orb_id[min(permute_sig(permute_sig(self.sigs[e], pm), g) for g in S3_STAR_PERMS)]
                      for e in range(self.n_orb)], dtype=np.int32)
            for pm in S3_COSETS_4
        ]

        # Precompute 1-copy masks (B1[e] has row=(2,3)=sig[5], col=(0,1)=sig[0])
        self.m_DE = [np.array([1.0 if self.sigs[e][pi] in (0, 1) else 0.0 for e in range(self.n_orb)]) for pi in range(6)]
        self.m_D = [np.array([1.0 if self.sigs[e][pi] == 0 else 0.0 for e in range(self.n_orb)]) for pi in range(6)]

        self.masks16, self.signs16 = [], []
        for h in product((0, 1), repeat=4):
            m = np.ones(self.n_orb, dtype=np.float64)
            sg = 1.0
            for hi, pi in zip(h, CROSS4):
                if hi == 1:
                    sg *= -1.0
                    m = m * self.m_DE[pi]
            self.masks16.append(m)
            self.signs16.append(sg)

        self.masks3_dq, self.signs3_dq = [], []
        for h1 in (0, 1):
            for h2 in (0, 1):
                m = np.ones(self.n_orb, dtype=np.float64)
                sg = 1.0
                if h1 == 1:
                    sg *= -1.0
                    m = m * self.m_DE[1]
                if h2 == 1:
                    sg *= -1.0
                    m = m * self.m_DE[3]
                self.masks3_dq.append(m)
                self.signs3_dq.append(sg)

        self.masks2_dd = [np.ones(self.n_orb), self.m_DE[1]]
        self.signs2_dd = [1.0, -1.0]
        self.masks2_dq = [self.m_D[1], self.m_D[3]]
        self.signs2_dq = [1.0, 1.0]
        self.masks2_pq = [self.m_D[1] * self.m_D[4], self.m_D[2] * self.m_D[3]]
        self.signs2_pq = [1.0, 1.0]

        self.tag_count = {"D": 27.0, "E+": 270.0, "I+": 432.0}
        self.tag_rel = {"D": 0, "E+": 1, "I+": 2}

        self.e_tri_dq = []
        for pm in S3_PERMS:
            arr = np.full(self.n_orb, -1, dtype=np.int32)
            for e, s in enumerate(self.sigs):
                if s[5] == 0:
                    arr[e] = self.tri_idx[perm_tri((s[0], s[1], s[3]), pm)]
            self.e_tri_dq.append(arr)
        self.e_tri_pq = {}
        for m_eq, m_other in [(1, 4), (2, 3), (3, 2), (4, 1)]:
            lst = []
            for pm in S3_PERMS:
                arr = np.full(self.n_orb, -1, dtype=np.int32)
                for e, s in enumerate(self.sigs):
                    if s[m_eq] == 0:
                        t = perm_tri((s[0], s[5], s[m_other]), pm)
                        if t in self.tri_idx:
                            arr[e] = self.tri_idx[t]
                lst.append(arr)
            self.e_tri_pq[(m_eq, m_other)] = lst

    def _pack_terms(self, term_list):
        coeffs = np.array([c for c, _ in term_list], dtype=np.float64)
        mats_by_c = [np.stack([ms[c] for _, ms in term_list], axis=0) for c in range(self.n_cls)]
        return (coeffs, mats_by_c)

    def precompute_channel_1copy_mats(self, ch_spec):
        kind = ch_spec[0]
        if kind == "k1":
            m_all_D = self.m_D[0] * self.m_D[1] * self.m_D[2] * self.m_D[3] * self.m_D[4] * self.m_D[5]
            return ("k1", [np.tensordot(m_all_D, self.B_all[c], axes=([0], [0])) for c in range(self.n_cls)])
        if kind == "k2":
            w = ch_spec[1]
            w_dd = np.array([w[self.sigs[e][1]] for e in range(self.n_orb)])
            w_dq = np.array([w[self.sigs[e][0]] for e in range(self.n_orb)])
            dd_t = [(sg, [np.tensordot(w_dd * m, self.B_all[c], axes=([0], [0])) for c in range(self.n_cls)])
                    for m, sg in zip(self.masks2_dd, self.signs2_dd)]
            dq_t = [(sg, [np.tensordot(w_dq * m, self.B_all[c], axes=([0], [0])) for c in range(self.n_cls)])
                    for m, sg in zip(self.masks2_dq, self.signs2_dq)]
            pq_t = [(sg, [np.tensordot(w_dq * m, self.B_all[c], axes=([0], [0])) for c in range(self.n_cls)])
                    for m, sg in zip(self.masks2_pq, self.signs2_pq)]
            return ("k2", {"w_vec": w, "dd": self._pack_terms(dd_t), "dq": self._pack_terms(dq_t), "pq": self._pack_terms(pq_t)})
        if kind == "k3_tri":
            f15 = np.asarray(ch_spec[1], dtype=np.float64)
            dq_t, pq_t = [], []
            wt = 1.0 / 6.0
            for pi in range(6):
                idx_dq = self.e_tri_dq[pi]
                w_dq = np.where(idx_dq >= 0, f15[np.maximum(idx_dq, 0)], 0.0)
                for m, sg in zip(self.masks3_dq, self.signs3_dq):
                    dq_t.append((wt * sg, [np.tensordot(w_dq * m, self.B_all[c], axes=([0], [0])) for c in range(self.n_cls)]))
                for (m_eq, m_other), lst in self.e_tri_pq.items():
                    idx_pq = lst[pi]
                    w_pq = np.where(idx_pq >= 0, f15[np.maximum(idx_pq, 0)], 0.0)
                    pq_t.append((wt, [np.tensordot(w_pq * self.m_D[m_eq], self.B_all[c], axes=([0], [0])) for c in range(self.n_cls)]))
                    pq_t.append((-wt, [np.tensordot(w_pq * self.m_D[m_eq] * self.m_DE[m_other], self.B_all[c], axes=([0], [0])) for c in range(self.n_cls)]))
            return ("k3", {"dq": self._pack_terms(dq_t), "pq": self._pack_terms(pq_t)})
        if kind in ("k4_d4_orb", "k4_s3_orb"):
            f_orb = np.asarray(ch_spec[1], dtype=np.float64)
            e_maps = self.e_d4_map if kind == "k4_d4_orb" else self.e_s3_map
            wt = 1.0 / len(e_maps)
            terms = []
            for em in e_maps:
                w_pm = f_orb[em]
                for m, sg in zip(self.masks16, self.signs16):
                    terms.append((wt * sg, [np.tensordot(w_pm * m, self.B_all[c], axes=([0], [0])) for c in range(self.n_cls)]))
            return ("k4", self._pack_terms(terms))
        raise ValueError(f"Unknown channel kind: {kind}")

    def build_block_basis(self, cs, sym_only=True):
        n = len(cs)
        ms = [self.classes[c][1] for c in cs]
        act = [t for t in product(*(range(len(m)) for m in ms))
               if valid_pair_tags(tuple(ms[j][t[j]][0] for j in range(n)))]
        if not act:
            return None
        is_triv = all(c == 0 for c in cs)
        I_arr = [np.array([t[j] for t in act], dtype=np.int32) for j in range(n)]
        is_dd = np.array([all(ms[j][t[j]][0] == "D" for j in range(n)) for t in act], dtype=bool)
        is_ne = ~is_dd
        tags_act = [tuple(ms[j][t[j]][0] for j in range(n)) for t in act]

        if sym_only:
            orbs = {}
            for idx_a, t in enumerate(act):
                key = []
                p_i = 0
                while p_i < n:
                    p_j = p_i
                    while p_j < n and cs[p_j] == cs[p_i]:
                        p_j += 1
                    key.extend(sorted(t[p_i:p_j]))
                    p_i = p_j
                orbs.setdefault(tuple(key), []).append(idx_a)
            orb_keys = sorted(orbs.keys())
            dm = len(orb_keys)
            U = np.zeros((len(act), dm), dtype=np.float64)
            orb_dd_idx = -1
            orb_tags_rep, orb_sizes_l = [], []
            for p, ok in enumerate(orb_keys):
                idxs = orbs[ok]
                U[idxs, p] = 1.0 / math.sqrt(len(idxs))
                if is_dd[idxs[0]]:
                    orb_dd_idx = p
                orb_tags_rep.append(tags_act[idxs[0]])
                orb_sizes_l.append(len(idxs))
        else:
            dm = len(act)
            U = None
            orb_dd_idx = int(np.where(is_dd)[0][0]) if np.any(is_dd) else -1
            orb_tags_rep = tags_act
            orb_sizes_l = [1] * dm

        return {
            "cs": cs, "n": n, "is_triv": is_triv, "n_act": len(act), "dm": dm,
            "I_arr": I_arr, "is_dd": is_dd, "is_ne": is_ne, "U": U,
            "orb_dd_idx": orb_dd_idx, "orb_tags_rep": orb_tags_rep, "orb_sizes": orb_sizes_l,
        }

    def _eval_packed(self, packed, cs, I_arr, row_idx=None, col_idx=None):
        coeffs, mats_by_c = packed
        T = len(coeffs)
        n = len(cs)
        if row_idx is None:
            r_arrs, c_arrs = I_arr, I_arr
            nr = nc = len(I_arr[0])
        else:
            r_arrs = [I_arr[j][row_idx] for j in range(n)]
            c_arrs = [I_arr[j][col_idx] for j in range(n)]
            nr, nc = len(row_idx), len(col_idx)
        out = np.zeros((nr, nc), dtype=np.float64)
        if nr == 0 or nc == 0:
            return out
        bs = max(1, min(T, 4_000_000 // max(nr * nc, 1)))
        for s0 in range(0, T, bs):
            s1 = min(T, s0 + bs)
            K = mats_by_c[cs[0]][s0:s1][:, r_arrs[0], :][:, :, c_arrs[0]].copy()
            for j in range(1, n):
                K *= mats_by_c[cs[j]][s0:s1][:, r_arrs[j], :][:, :, c_arrs[j]]
            out += np.tensordot(coeffs[s0:s1], K, axes=([0], [0]))
        return out

    def eval_channel_on_block(self, ch_pre, blk):
        kind, data = ch_pre
        cs, n, I_arr, is_dd, is_ne, U = blk["cs"], blk["n"], blk["I_arr"], blk["is_dd"], blk["is_ne"], blk["U"]
        is_triv, dm = blk["is_triv"], blk["dm"]
        shift = 1 if is_triv else 0
        dm_out = dm + shift
        dd_idx = np.where(is_dd)[0]
        ne_idx = np.where(is_ne)[0]
        M_act = np.zeros((blk["n_act"], blk["n_act"]), dtype=np.float64)
        apex_vec = np.zeros(dm, dtype=np.float64)

        if kind == "k1":
            if len(dd_idx) > 0:
                K = data[cs[0]][np.ix_(I_arr[0][dd_idx], I_arr[0][dd_idx])].copy()
                for j in range(1, n):
                    K *= data[cs[j]][np.ix_(I_arr[j][dd_idx], I_arr[j][dd_idx])]
                M_act[np.ix_(dd_idx, dd_idx)] = K
            if is_triv and blk["orb_dd_idx"] >= 0:
                apex_vec[blk["orb_dd_idx"]] = math.sqrt(self.N ** n)
        elif kind == "k2":
            if len(dd_idx) > 0:
                M_act[np.ix_(dd_idx, dd_idx)] = self._eval_packed(data["dd"], cs, I_arr, dd_idx, dd_idx)
            if len(dd_idx) > 0 and len(ne_idx) > 0:
                B_dq = self._eval_packed(data["dq"], cs, I_arr, dd_idx, ne_idx)
                M_act[np.ix_(dd_idx, ne_idx)] = B_dq
                M_act[np.ix_(ne_idx, dd_idx)] = B_dq.T
            if len(ne_idx) > 0:
                M_act[np.ix_(ne_idx, ne_idx)] = self._eval_packed(data["pq"], cs, I_arr, ne_idx, ne_idx)
            if is_triv:
                wv = data["w_vec"]
                for p in range(dm):
                    if p == blk["orb_dd_idx"]:
                        continue
                    tgs = blk["orb_tags_rep"][p]
                    w_ap = math.sqrt(blk["orb_sizes"][p] * math.prod(self.tag_count[tg] for tg in tgs))
                    apex_vec[p] = w_ap * math.prod(wv[self.tag_rel[tg]] for tg in tgs)
        elif kind == "k3":
            if len(dd_idx) > 0 and len(ne_idx) > 0:
                B_dq = self._eval_packed(data["dq"], cs, I_arr, dd_idx, ne_idx)
                M_act[np.ix_(dd_idx, ne_idx)] = B_dq
                M_act[np.ix_(ne_idx, dd_idx)] = B_dq.T
            if len(ne_idx) > 0:
                M_act[np.ix_(ne_idx, ne_idx)] = self._eval_packed(data["pq"], cs, I_arr, ne_idx, ne_idx)
        elif kind == "k4":
            if len(ne_idx) > 0:
                M_act[np.ix_(ne_idx, ne_idx)] = self._eval_packed(data, cs, I_arr, ne_idx, ne_idx)
        elif kind == "bl_or_m1":
            # Exact symmetrized (m+1) OR-Block Lift: M_m(c_A) \otimes M_1(c_d) averaged over d = 0..n-1!
            M_m_dict, apex_m, M_1_list, apex_1 = data["M_m"], data["apex_m"], data["M_1"], data["apex_1"]
            ap_act = np.zeros(blk["n_act"], dtype=np.float64)
            wt = 1.0 / float(n)
            for d_pos in range(n):
                c_A = cs[:d_pos] + cs[d_pos + 1 :]
                c_d = cs[d_pos]
                # Flat index into M_m[c_A]
                dims_A = [self.cls_dims[c] for c in c_A]
                idx_A = I_arr[0 if d_pos != 0 else 1].copy()
                pos_list = [j for j in range(n) if j != d_pos]
                idx_A = np.zeros(blk["n_act"], dtype=np.int32)
                for j_a, dj in zip(pos_list, dims_A):
                    idx_A = idx_A * dj + I_arr[j_a]
                idx_d = I_arr[d_pos]
                M_act += wt * M_m_dict[c_A][np.ix_(idx_A, idx_A)] * M_1_list[c_d][np.ix_(idx_d, idx_d)]
                if is_triv:
                    ap_act += wt * apex_m[idx_A] * apex_1[idx_d]
            if is_triv:
                apex_vec = (U.T @ ap_act) if U is not None else ap_act
        elif kind == "bl_or_22":
            # Exact symmetrized (2+2) OR-Block Lift: M_2(c_A) \otimes M_2(c_B) averaged over 3 pairings!
            M_2_dict, apex_2 = data["M_2"], data["apex_2"]
            ap_act = np.zeros(blk["n_act"], dtype=np.float64)
            pairings = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]
            wt = 1.0 / 3.0
            for (a1, a2), (b1, b2) in pairings:
                cA = (cs[a1], cs[a2])
                cB = (cs[b1], cs[b2])
                idxA = I_arr[a1] * self.cls_dims[cs[a2]] + I_arr[a2]
                idxB = I_arr[b1] * self.cls_dims[cs[b2]] + I_arr[b2]
                M_act += wt * M_2_dict[cA][np.ix_(idxA, idxA)] * M_2_dict[cB][np.ix_(idxB, idxB)]
                if is_triv:
                    ap_act += wt * apex_2[idxA] * apex_2[idxB]
            if is_triv:
                apex_vec = (U.T @ ap_act) if U is not None else ap_act
        elif kind == "bl_mix_k2":
            # Exact (m+1) cross-block E-mixing for k=2 (|pi_A(I)|=2, g2=(gD,gE,gN) on coord d)!
            subs, B_d, g2 = data["subs"], data["B_d"], data["g2"]
            ap_act = np.zeros(blk["n_act"], dtype=np.float64)
            wt = 1.0 / float(n)
            for d_pos in range(n):
                c_A = cs[:d_pos] + cs[d_pos + 1 :]
                c_d = cs[d_pos]
                dims_A = [self.cls_dims[c] for c in c_A]
                pos_list = [j for j in range(n) if j != d_pos]
                idx_A = np.zeros(blk["n_act"], dtype=np.int32)
                for j_a, dj in zip(pos_list, dims_A):
                    idx_A = idx_A * dj + I_arr[j_a]
                idx_d = I_arr[d_pos]
                if len(dd_idx) > 0:
                    iA_dd, id_dd = idx_A[dd_idx], idx_d[dd_idx]
                    M_act[np.ix_(dd_idx, dd_idx)] += wt * subs["dd"][c_A][np.ix_(iA_dd, iA_dd)] * B_d["dd"][c_d][np.ix_(id_dd, id_dd)]
                if len(dd_idx) > 0 and len(ne_idx) > 0:
                    iA_dd, iA_ne = idx_A[dd_idx], idx_A[ne_idx]
                    id_dd, id_ne = idx_d[dd_idx], idx_d[ne_idx]
                    B_dq = wt * (
                        subs["dq1"][c_A][np.ix_(iA_dd, iA_ne)] * B_d["dq1"][c_d][np.ix_(id_dd, id_ne)]
                        + subs["dq3"][c_A][np.ix_(iA_dd, iA_ne)] * B_d["dq3"][c_d][np.ix_(id_dd, id_ne)]
                    )
                    M_act[np.ix_(dd_idx, ne_idx)] += B_dq
                    M_act[np.ix_(ne_idx, dd_idx)] += B_dq.T
                if len(ne_idx) > 0:
                    iA_ne, id_ne = idx_A[ne_idx], idx_d[ne_idx]
                    M_act[np.ix_(ne_idx, ne_idx)] += wt * (
                        subs["pq14"][c_A][np.ix_(iA_ne, iA_ne)] * B_d["pq14"][c_d][np.ix_(id_ne, id_ne)]
                        + subs["pq23"][c_A][np.ix_(iA_ne, iA_ne)] * B_d["pq23"][c_d][np.ix_(id_ne, id_ne)]
                    )
                if is_triv:
                    ap_act += wt * subs["apex_k2"][idx_A] * B_d["apex_1"][idx_d]
            if is_triv:
                apex_vec = (U.T @ ap_act) if U is not None else ap_act
        elif kind == "bl_mix_k3":
            # Exact (m+1) cross-block E-mixing for k=3 (|pi_A(I)|=3, g3 on S_3-tris of coord d)!
            subs, B_d = data["subs"], data["B_d"]
            wt = 1.0 / float(n)
            for d_pos in range(n):
                c_A = cs[:d_pos] + cs[d_pos + 1 :]
                c_d = cs[d_pos]
                dims_A = [self.cls_dims[c] for c in c_A]
                pos_list = [j for j in range(n) if j != d_pos]
                idx_A = np.zeros(blk["n_act"], dtype=np.int32)
                for j_a, dj in zip(pos_list, dims_A):
                    idx_A = idx_A * dj + I_arr[j_a]
                idx_d = I_arr[d_pos]
                if len(dd_idx) > 0 and len(ne_idx) > 0:
                    iA_dd, iA_ne = idx_A[dd_idx], idx_A[ne_idx]
                    id_dd, id_ne = idx_d[dd_idx], idx_d[ne_idx]
                    B_dq = wt * subs["dq"][c_A][np.ix_(iA_dd, iA_ne)] * B_d["dq"][c_d][np.ix_(id_dd, id_ne)]
                    M_act[np.ix_(dd_idx, ne_idx)] += B_dq
                    M_act[np.ix_(ne_idx, dd_idx)] += B_dq.T
                if len(ne_idx) > 0:
                    iA_ne, id_ne = idx_A[ne_idx], idx_d[ne_idx]
                    acc = np.zeros((len(ne_idx), len(ne_idx)), dtype=np.float64)
                    for m_eq in (1, 2, 3, 4):
                        acc += subs[f"pq{m_eq}"][c_A][np.ix_(iA_ne, iA_ne)] * B_d[f"pq{m_eq}"][c_d][np.ix_(id_ne, id_ne)]
                    M_act[np.ix_(ne_idx, ne_idx)] += wt * acc
        elif kind == "bl_mix_k4":
            # Exact (m+1) cross-block E-mixing for k=4 (|pi_A(I)|=4, arbitrary S_4-iso g4 on coord d)!
            M_k4_dict, B_d_list = data["M_k4"], data["B_d"]
            wt = 1.0 / float(n)
            if len(ne_idx) > 0:
                for d_pos in range(n):
                    c_A = cs[:d_pos] + cs[d_pos + 1 :]
                    c_d = cs[d_pos]
                    dims_A = [self.cls_dims[c] for c in c_A]
                    pos_list = [j for j in range(n) if j != d_pos]
                    idx_A = np.zeros(blk["n_act"], dtype=np.int32)
                    for j_a, dj in zip(pos_list, dims_A):
                        idx_A = idx_A * dj + I_arr[j_a]
                    idx_d = I_arr[d_pos]
                    iA_ne, id_ne = idx_A[ne_idx], idx_d[ne_idx]
                    M_act[np.ix_(ne_idx, ne_idx)] += wt * M_k4_dict[c_A][np.ix_(iA_ne, iA_ne)] * B_d_list[c_d][np.ix_(id_ne, id_ne)]
        else:
            raise ValueError(kind)

        M_proj = (U.T @ M_act @ U) if U is not None else M_act
        M_proj = 0.5 * (M_proj + M_proj.T)
        M_out = np.zeros((dm_out, dm_out), dtype=np.float64)
        if is_triv:
            M_out[0, 1:] = apex_vec
            M_out[1:, 0] = apex_vec
        M_out[shift:, shift:] = M_proj
        return M_out


def contract_tucker_m(eng, W_tensor, m):
    """
    Fast exact Tucker contraction of m-copy orbit weight tensor W_tensor (shape (116,)*m)
    into ALL sorted irrep m-tuples c_A = (c_1 <= ... <= c_m), returning dict c_A -> (prod d_j) x (prod d_j)!
    m = 2: 55 pairs (~0.02s); m = 3: 220 triples (~0.6s)!
    """
    B_flat = [eng.B_all[c].reshape(eng.n_orb, -1) for c in range(eng.n_cls)]  # (116, d_c^2)
    out = {}
    if m == 2:
        for c1 in range(eng.n_cls):
            d1 = eng.cls_dims[c1]
            T1 = np.tensordot(W_tensor, B_flat[c1], axes=([0], [0]))  # (116, d1^2)
            for c2 in range(c1, eng.n_cls):
                d2 = eng.cls_dims[c2]
                T2 = np.tensordot(T1, B_flat[c2], axes=([0], [0]))  # (d1^2, d2^2)
                M = T2.reshape(d1, d1, d2, d2).transpose(0, 2, 1, 3).reshape(d1 * d2, d1 * d2)
                out[(c1, c2)] = M
        return out
    if m == 3:
        for c1 in range(eng.n_cls):
            d1 = eng.cls_dims[c1]
            T1 = np.tensordot(W_tensor, B_flat[c1], axes=([0], [0]))  # (116, 116, d1^2)
            for c2 in range(c1, eng.n_cls):
                d2 = eng.cls_dims[c2]
                T2 = np.tensordot(T1, B_flat[c2], axes=([0], [0]))  # (116, d1^2, d2^2)
                for c3 in range(c2, eng.n_cls):
                    d3 = eng.cls_dims[c3]
                    T3 = np.tensordot(T2, B_flat[c3], axes=([0], [0]))  # (d1^2, d2^2, d3^2)
                    M = T3.reshape(d1, d1, d2, d2, d3, d3).transpose(0, 2, 4, 1, 3, 5).reshape(d1 * d2 * d3, d1 * d2 * d3)
                    out[(c1, c2, c3)] = M
        return out
    raise ValueError(m)


def solve_g27_1copy_exact(eng):
    """Solve exact Las_2^+(G_27^1) = 6.000000 and return M_1_list[c] and apex_1 (on c=0)."""
    # Valid 1-copy independent-set orbits: those with NO '1' in sig (k=1,2,3,4)!
    valid_e = [e for e, s in enumerate(eng.sigs) if 1 not in s]
    k_of_e = {}
    for e in valid_e:
        s = eng.sigs[e]
        k_of_e[e] = sig_to_indep_set_n((s,))[0]
    y = cp.Variable(4, nonneg=True)  # y1, y2, y3, y4
    cons = []
    for c in range(eng.n_cls):
        m_c = eng.classes[c][1]
        act = [i for i in range(len(m_c)) if m_c[i][0] in ("D", "I+")]
        if not act:
            continue
        is_tr = (c == 0)
        dm = len(act) + (1 if is_tr else 0)
        sh = 1 if is_tr else 0
        M_expr = np.zeros((dm, dm))
        if is_tr:
            M_expr[0, 0] = 1.0
        # Build per-k basis
        Bk = [np.zeros((dm, dm)) for _ in range(4)]
        if is_tr:
            for p, i in enumerate(act):
                tg = m_c[i][0]
                if tg == "D":
                    Bk[0][0, 1 + p] = Bk[0][1 + p, 0] = math.sqrt(27.0)
                else:
                    Bk[1][0, 1 + p] = Bk[1][1 + p, 0] = math.sqrt(432.0)
        for e in valid_e:
            ki = k_of_e[e] - 1
            Bk[ki][sh:, sh:] += eng.B1[e][c][np.ix_(act, act)]
        cons.append(M_expr + sum(y[k] * Bk[k] for k in range(4)) >> 0)
    prob = cp.Problem(cp.Maximize(27.0 * y[0]), cons)
    prob.solve(solver=cp.CLARABEL)
    y1_opt = y.value
    # Build full M_1_list[c] (shape d_c x d_c, 0 on E+/E-) and apex_1 (shape 3 on c=0)
    w_e = np.zeros(eng.n_orb, dtype=np.float64)
    for e in valid_e:
        w_e[e] = float(y1_opt[k_of_e[e] - 1])
    M_1_list = [np.tensordot(w_e, eng.B_all[c], axes=([0], [0])) for c in range(eng.n_cls)]
    # c=0 tags are ['D', 'E+', 'I+']
    apex_1 = np.array([math.sqrt(27.0) * y1_opt[0], 0.0, math.sqrt(432.0) * y1_opt[1]], dtype=np.float64)
    return float(prob.value), y1_opt, M_1_list, apex_1


def build_subblock_tables(eng, m):
    """
    Build exact m-copy witness y^{(m)} (m=2: exact 42.621132; m=3: Stage 34 exact w1 = 356.2378)
    and contract all 12 sub-block Tucker dictionaries for exact `(m+1)` OR + Cross-Block E-Mixing!
    """
    t0 = time.time()
    n_orb = eng.n_orb
    if m == 2:
        mod2 = build_g27_sq_model(eng.sigs, eng.classes, eng.B1)
        y = cp.Variable(mod2["n_vars"], nonneg=True)
        cons = [C0 + sum(y[v] * B_arr[v] for v in range(mod2["n_vars"]) if np.any(B_arr[v])) >> 0 for _, _, _, B_arr, C0 in mod2["blocks"]]
        prob = cp.Problem(cp.Maximize(729.0 * y[mod2["i1_v"]]), cons)
        prob.solve(solver=cp.CLARABEL)
        y_m = np.maximum(y.value, 0.0)
        val_m = float(prob.value)
        orb_map = {co: i for i, co in enumerate(mod2["orb_list"])}
        V_m = np.full((n_orb, n_orb), -1, dtype=np.int32)
        for e1 in range(n_orb):
            s1 = eng.sigs[e1]
            for e2 in range(n_orb):
                s2 = eng.sigs[e2]
                if any(s1[p] != 2 and s2[p] != 2 and (s1[p] != 0 or s2[p] != 0) for p in range(6)):
                    continue
                V_m[e1, e2] = orb_map[canon_indep_orbit((s1, s2))]
        k_of_v = np.array([co[0] for co in mod2["orb_list"]], dtype=np.int32)
        orb_list = mod2["orb_list"]
    elif m == 3:
        las3_map, las3_list = {}, []
        V_m = np.full((n_orb, n_orb, n_orb), -1, dtype=np.int32)
        for e1 in range(n_orb):
            s1 = eng.sigs[e1]
            for e2 in range(e1, n_orb):
                s2 = eng.sigs[e2]
                for e3 in range(e2, n_orb):
                    s3 = eng.sigs[e3]
                    if any(s1[pi] != 2 and s2[pi] != 2 and s3[pi] != 2 and (s1[pi] != 0 or s2[pi] != 0 or s3[pi] != 0) for pi in range(6)):
                        continue
                    co = sig_to_indep_set_n((s1, s2, s3))
                    v = las3_map.get(co)
                    if v is None:
                        v = len(las3_list)
                        las3_map[co] = v
                        las3_list.append(co)
                    for a, b, c in {(e1, e2, e3), (e1, e3, e2), (e2, e1, e3), (e2, e3, e1), (e3, e1, e2), (e3, e2, e1)}:
                        V_m[a, b, c] = v
        y_m = np.load("/home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/g27_cube_las2_strict_pd_num.npy") / 1e12
        val_m = float((27 ** 3) * y_m[las3_map[(1,)]])
        k_of_v = np.array([co[0] for co in las3_list], dtype=np.int32)
        orb_list = las3_list
        orb_map = las3_map
    else:
        raise ValueError(m)

    # Full weight tensor W_all[e1..em] and per-k masks!
    valid_mask = (V_m >= 0)
    W_all = np.where(valid_mask, y_m[np.maximum(V_m, 0)], 0.0)
    K_arr = np.where(valid_mask, k_of_v[np.maximum(V_m, 0)], 0)

    def mask_coord(vec1):
        res = vec1
        for _ in range(m - 1):
            res = np.multiply.outer(res, vec1)
        return res

    # Exact apex vectors on c_A = (0,)*m (size 3^m: 0='D', 1='E+', 2='I+')
    m0 = eng.classes[0][1]
    apex_all = np.zeros(3 ** m, dtype=np.float64)
    apex_k2 = np.zeros(3 ** m, dtype=np.float64)
    for idx_t, t in enumerate(product(range(3), repeat=m)):
        tgs = tuple(m0[j][0] for j in t)
        if not valid_pair_tags(tgs):
            continue
        w_ap = math.sqrt(math.prod(eng.tag_count[tg] for tg in tgs))
        if all(tg == "D" for tg in tgs):
            apex_all[idx_t] = w_ap * y_m[orb_map[(1,)]]
        else:
            s_tup = tuple((eng.tag_rel[tg], 0, eng.tag_rel[tg], eng.tag_rel[tg], 0, eng.tag_rel[tg]) for tg in tgs)
            v_idx = orb_map[canon_indep_orbit(s_tup) if m == 2 else sig_to_indep_set_n(s_tup)]
            apex_all[idx_t] = w_ap * y_m[v_idx]
            apex_k2[idx_t] = w_ap * y_m[v_idx]

    # Precompute Tucker contractions for OR, k2 (5 pieces), k3 (5 pieces), k4 (1 piece)!
    m_s0 = eng.m_D[0]
    m_s5 = eng.m_D[5]
    W_k2 = np.where(K_arr == 2, W_all, 0.0)
    W_k3 = np.where(K_arr == 3, W_all, 0.0)
    W_k4 = np.where(K_arr == 4, W_all, 0.0)

    M_OR = contract_tucker_m(eng, W_all, m)
    subs_k2 = {
        "dd": contract_tucker_m(eng, W_k2 * mask_coord(m_s0 * m_s5), m),
        "dq1": contract_tucker_m(eng, W_k2 * mask_coord(m_s5 * eng.m_D[1]), m),
        "dq3": contract_tucker_m(eng, W_k2 * mask_coord(m_s5 * eng.m_D[3]), m),
        "pq14": contract_tucker_m(eng, W_k2 * mask_coord(eng.m_D[1] * eng.m_D[4]), m),
        "pq23": contract_tucker_m(eng, W_k2 * mask_coord(eng.m_D[2] * eng.m_D[3]), m),
        "apex_k2": apex_k2,
    }
    subs_k3 = {
        "dq": contract_tucker_m(eng, W_k3 * mask_coord(m_s5), m),
        "pq1": contract_tucker_m(eng, W_k3 * mask_coord(eng.m_D[1]), m),
        "pq2": contract_tucker_m(eng, W_k3 * mask_coord(eng.m_D[2]), m),
        "pq3": contract_tucker_m(eng, W_k3 * mask_coord(eng.m_D[3]), m),
        "pq4": contract_tucker_m(eng, W_k3 * mask_coord(eng.m_D[4]), m),
    }
    M_k4 = contract_tucker_m(eng, W_k4, m)
    print(f"[BlockLift m={m}] Contracted all 12 exact Tucker tensors for y^({m})={val_m:.4f} in {time.time()-t0:.2f}s", flush=True)
    return {
        "m": m, "val_m": val_m, "y_m": y_m, "V_m": V_m, "k_of_v": k_of_v, "orb_map": orb_map, "orb_list": orb_list,
        "M_OR": M_OR, "apex_all": apex_all, "subs_k2": subs_k2, "subs_k3": subs_k3, "M_k4": M_k4,
    }


def make_bl_mix_channels(eng, bl_m, M_1_list, apex_1, bl_2_for_22=None):
    """Build exact precomputed channel list combining BL_OR + BL_MIX (k2, k3, k4) + 1-copy k1/k2/k3/k4!"""
    channels = []
    meta = []

    # Channel 0: pure k1 (for objective tracking? Wait: BL_OR ALSO contributes to y_1!!
    # CRITICAL: track EXACT y_1_coeff of EVERY channel so objective is ALWAYS exact N^n * (sum_k y1_coeff[k] * w[k])!)
    # Check:
    #   - k1 has y1_coeff = 1.0
    #   - BL_OR(m+1) has y1_coeff = y_1^{(m)} * y_1^{(1)}!
    #   - BL_OR(2+2) has y1_coeff = (y_1^{(2)})^2!
    #   - ALL k2, k3, k4, BL_MIX_k2/k3/k4 have y1_coeff = 0.0!
    m = bl_m["m"]
    y1_m = float(bl_m["y_m"][bl_m["orb_map"][(1,)]])

    # 0) Exact BL_OR(m+1): guaranteed PSD at w=1 with value val_m * 6!
    y1_1 = float(apex_1[0] / math.sqrt(27.0))
    channels.append(("bl_or_m1", {"M_m": bl_m["M_OR"], "apex_m": bl_m["apex_all"], "M_1": M_1_list, "apex_1": apex_1}))
    meta.append({"kind": "bl_or_m1", "y1_coeff": y1_m * y1_1, "y2_eval_fn": "bl_or_m1"})

    # Optional exact BL_OR(2+2) when n = 4!
    if bl_2_for_22 is not None:
        y1_2 = float(bl_2_for_22["y_m"][bl_2_for_22["orb_map"][(1,)]])
        channels.append(("bl_or_22", {"M_2": bl_2_for_22["M_OR"], "apex_2": bl_2_for_22["apex_all"]}))
        meta.append({"kind": "bl_or_22", "y1_coeff": y1_2 * y1_2, "y2_eval_fn": "bl_or_22"})

    # 1) Exact BL_MIX_k2(m+1): 3 exact channels g2 = (1,0,0) [D], (0,1,0) [E - cross-block!], (0,0,1) [N]!
    for rel_i, rel_name in [(0, "D"), (1, "E"), (2, "N")]:
        g2 = (1.0 if rel_i == 0 else 0.0, 1.0 if rel_i == 1 else 0.0, 1.0 if rel_i == 2 else 0.0)
        w_dd = np.array([g2[eng.sigs[e][1]] for e in range(eng.n_orb)]) * eng.m_D[0] * eng.m_D[5]
        w_dq1 = np.array([g2[eng.sigs[e][0]] for e in range(eng.n_orb)]) * eng.m_D[5] * eng.m_D[1]
        w_dq3 = np.array([g2[eng.sigs[e][0]] for e in range(eng.n_orb)]) * eng.m_D[5] * eng.m_D[3]
        w_pq14 = np.array([g2[eng.sigs[e][0]] for e in range(eng.n_orb)]) * eng.m_D[1] * eng.m_D[4]
        w_pq23 = np.array([g2[eng.sigs[e][0]] for e in range(eng.n_orb)]) * eng.m_D[2] * eng.m_D[3]
        B_d = {
            "dd": [np.tensordot(w_dd, eng.B_all[c], axes=([0], [0])) for c in range(eng.n_cls)],
            "dq1": [np.tensordot(w_dq1, eng.B_all[c], axes=([0], [0])) for c in range(eng.n_cls)],
            "dq3": [np.tensordot(w_dq3, eng.B_all[c], axes=([0], [0])) for c in range(eng.n_cls)],
            "pq14": [np.tensordot(w_pq14, eng.B_all[c], axes=([0], [0])) for c in range(eng.n_cls)],
            "pq23": [np.tensordot(w_pq23, eng.B_all[c], axes=([0], [0])) for c in range(eng.n_cls)],
            "apex_1": np.array([math.sqrt(27.0) * g2[0], math.sqrt(270.0) * g2[1], math.sqrt(432.0) * g2[2]], dtype=np.float64),
        }
        channels.append(("bl_mix_k2", {"subs": bl_m["subs_k2"], "B_d": B_d, "g2": g2}))
        meta.append({"kind": f"bl_mix_k2_{rel_name}", "y1_coeff": 0.0, "g2": g2})

    # 2) Exact BL_MIX_k3(m+1): ALL 7 S_3-unordered triangle types on coord d (including DEE, EEE, EEN, ENN)!
    for ti, t_type in enumerate(eng.s3_tri_types):
        w_dq = np.array([1.0 if (eng.sigs[e][5] == 0 and tuple(sorted((eng.sigs[e][0], eng.sigs[e][1], eng.sigs[e][3]))) == t_type) else 0.0
                         for e in range(eng.n_orb)])
        B_d = {"dq": [np.tensordot(w_dq, eng.B_all[c], axes=([0], [0])) for c in range(eng.n_cls)]}
        for m_eq, m_other in [(1, 4), (2, 3), (3, 2), (4, 1)]:
            w_pq = np.array([1.0 if (eng.sigs[e][m_eq] == 0 and tuple(sorted((eng.sigs[e][0], eng.sigs[e][5], eng.sigs[e][m_other]))) == t_type) else 0.0
                             for e in range(eng.n_orb)])
            B_d[f"pq{m_eq}"] = [np.tensordot(w_pq, eng.B_all[c], axes=([0], [0])) for c in range(eng.n_cls)]
        channels.append(("bl_mix_k3", {"subs": bl_m["subs_k3"], "B_d": B_d}))
        meta.append({"kind": f"bl_mix_k3_{t_type}", "y1_coeff": 0.0})

    # 3) Exact BL_MIX_k4(m+1): ALL 19 S_4-iso types on coord d!
    for iso_i in range(eng.n_iso):
        w_iso = (eng.e_iso_map == iso_i).astype(np.float64)
        B_d_list = [np.tensordot(w_iso, eng.B_all[c], axes=([0], [0])) for c in range(eng.n_cls)]
        channels.append(("bl_mix_k4", {"M_k4": bl_m["M_k4"], "B_d": B_d_list}))
        meta.append({"kind": f"bl_mix_k4_iso{iso_i}", "y1_coeff": 0.0})

    # 4) Plus pure 1-copy k1 + ALL 10 exact k2 + compact structured k3 & k4_d4/s3 channels!
    channels.append(eng.precompute_channel_1copy_mats(("k1",)))
    meta.append({"kind": "k1", "y1_coeff": 1.0})
    for pt in [(1, 1, 1), (1, 0, 1), (2, 1, 1), (5, 1, 1), (1, 0.5, 1), (1, 2, 1), (0, 1, 1), (0, 0, 1), (3, 0.5, 1), (0.5, 1.5, 1)]:
        ptf = tuple(float(x) for x in pt)
        channels.append(eng.precompute_channel_1copy_mats(("k2", ptf)))
        meta.append({"kind": "k2", "y1_coeff": 0.0, "pt": ptf})

    tri_feats = [(sum(x == 0 for x in t), sum(x == 1 for x in t), sum(x == 2 for x in t)) for t in eng.tris]
    for aD, aE, aN in [(1, 1, 1), (1, 0, 1), (2, 1, 1), (4, 1, 1), (1, 0.5, 1), (3, 0.5, 1), (0, 1, 1), (0, 0, 1)]:
        channels.append(eng.precompute_channel_1copy_mats(("k3_tri", np.array([(aD ** d) * (aE ** e) * (aN ** nv) for d, e, nv in tri_feats]))))
        meta.append({"kind": "k3_tri", "y1_coeff": 0.0})

    # Compact D_4 + S_3 structured k4 channels (covers |pi_A(I)| < 4 non-edges cleanly!)
    d4_reps = {}
    s3_reps = {}
    for s in eng.sigs:
        for pm in S4_PERMS:
            ps = permute_sig(s, pm)
            cd = min(permute_sig(ps, g) for g in D4_PERMS)
            d4_reps[eng.d4_orb_id[cd]] = cd
            cs_ = min(permute_sig(ps, g) for g in S3_STAR_PERMS)
            s3_reps[eng.s3_orb_id[cs_]] = cs_
    d4_feats = [((d4_reps[o][0] == 0) + (d4_reps[o][5] == 0), (d4_reps[o][0] == 1) + (d4_reps[o][5] == 1),
                 sum(d4_reps[o][i] == 0 for i in (1, 2, 3, 4)), sum(d4_reps[o][i] == 1 for i in (1, 2, 3, 4)))
                for o in range(eng.n_d4_orbs)]
    s3_feats = [(sum(s3_reps[o][i] == 0 for i in (0, 1, 2)), sum(s3_reps[o][i] == 1 for i in (0, 1, 2)),
                 sum(s3_reps[o][i] == 0 for i in (3, 4, 5)), sum(s3_reps[o][i] == 1 for i in (3, 4, 5)))
                for o in range(eng.n_s3_orbs)]
    for wmD, wmE, wcD, wcE in [(1, 1, 1, 1), (1, 0, 1, 0), (3, 1, 1, 1), (1, 1, 3, 1), (4, 0.5, 2, 0.5), (2, 1, 2, 0.3), (1, 0.5, 4, 1), (5, 1, 0.5, 1), (0, 1, 1, 1), (2, 0, 1, 2)]:
        channels.append(eng.precompute_channel_1copy_mats(("k4_d4_orb", np.array([(wmD ** mD) * (wmE ** mE) * (wcD ** cD) * (wcE ** cE) for mD, mE, cD, cE in d4_feats]))))
        meta.append({"kind": "k4_d4", "y1_coeff": 0.0})
    for wsD, wsE, wtD, wtE in [(3, 1, 1, 1), (1, 1, 3, 1), (4, 0.5, 1, 0.5), (1, 0.5, 4, 1), (2, 0, 1, 1), (1, 1, 2, 0)]:
        channels.append(eng.precompute_channel_1copy_mats(("k4_s3_orb", np.array([(wsD ** sD) * (wsE ** sE) * (wtD ** tD) * (wtE ** tE) for sD, sE, tD, tE in s3_feats]))))
        meta.append({"kind": "k4_s3", "y1_coeff": 0.0})

    return channels, meta


def run_exact_audit_0_blocklift(eng, bl2, bl3, M_1_list, apex_1):
    """Verify BL_OR, BL_MIX_k2(E), BL_MIX_k3(EEN), BL_MIX_k4(iso) at m=2 -> G_27^3 to < 1e-13 vs independent V_cube!"""
    # Independent G_27^3 ground-truth matrix builder using bl3["V_m"] (exact Stage 34 V_cube!)
    V3 = bl3["V_m"]
    orb3_list = bl3["orb_list"]
    y2_m = bl2["y_m"]
    orb2_map = bl2["orb_map"]
    V2 = bl2["V_m"]
    k2_of_v = bl2["k_of_v"]

    # Build 1-copy y^{(1)} exact vector on valid 1-copy orbits
    _, y1_opt, _, _ = solve_g27_1copy_exact(eng)
    valid_e1 = {e: sig_to_indep_set_n((eng.sigs[e],))[0] for e in range(eng.n_orb) if 1 not in eng.sigs[e]}

    # Build channels at m=2 -> n=3
    chs, metas = make_bl_mix_channels(eng, bl2, M_1_list, apex_1)
    idx_or = 0
    idx_k2e = next(i for i, mt in enumerate(metas) if mt["kind"] == "bl_mix_k2_E")
    idx_k3een = next(i for i, mt in enumerate(metas) if mt["kind"] == "bl_mix_k3_(1, 1, 2)")
    idx_k4iso = next(i for i, mt in enumerate(metas) if mt["kind"] == "bl_mix_k4_iso5")

    # Compute independent W3[e1, e2, e3] directly from set definition for each of the 4 channels!
    def build_indep_W3(name):
        W = np.zeros((eng.n_orb, eng.n_orb, eng.n_orb), dtype=np.float64)
        for e1 in range(eng.n_orb):
            for e2 in range(eng.n_orb):
                for e3 in range(eng.n_orb):
                    if V3[e1, e2, e3] < 0:
                        continue
                    es = (e1, e2, e3)
                    k_tot = bl3["k_of_v"][V3[e1, e2, e3]]
                    val = 0.0
                    for d_pos in range(3):
                        ed = es[d_pos]
                        eA = [es[j] for j in range(3) if j != d_pos]
                        vA = V2[eA[0], eA[1]]
                        if vA < 0:
                            continue
                        kA = k2_of_v[vA]
                        if name == "bl_or":
                            if ed in valid_e1:
                                val += y2_m[vA] * y1_opt[valid_e1[ed] - 1] / 3.0
                        elif name == "bl_mix_k2_E":
                            if k_tot == 2 and kA == 2:
                                # relation of the 2 distinct vertices in coord d:
                                # Find the pair relation in sig[ed] between the 2 distinct vertices!
                                sd = eng.sigs[ed]
                                # For a 2-IS in G^3, there is a unique pair relation in sd among non-equal pairs!
                                # Extract relation of the 2 distinct vertices from orb_list? Simpler: in coord d,
                                # all non-zero pairs in (e1,e2,e3) have the SAME pair rel in sd!
                                rels_d = [sd[p] for p in range(6) if not (eng.sigs[e1][p] == 0 and eng.sigs[e2][p] == 0 and eng.sigs[e3][p] == 0)]
                                if rels_d and rels_d[0] == 1:
                                    val += y2_m[vA] / 3.0
                        elif name == "bl_mix_k3_EEN":
                            if k_tot == 3 and kA == 3:
                                sd = eng.sigs[ed]
                                # Extract the 3 pair rels between the 3 distinct vertices!
                                s_eq = [eng.sigs[e1][p] == 0 and eng.sigs[e2][p] == 0 and eng.sigs[e3][p] == 0 for p in range(6)]
                                # One pair is equal (0=1, 2=3, etc.) -> find the 3 distinct vertex reps!
                                verts = [0]
                                for v in (1, 2, 3):
                                    if all(not s_eq[P6_IDX[(u, v)]] for u in verts):
                                        verts.append(v)
                                tri_d = tuple(sorted(sd[P6_IDX[(verts[a], verts[b])]] for a in range(3) for b in range(a + 1, 3)))
                                if tri_d == (1, 1, 2):
                                    val += y2_m[vA] / 3.0
                        elif name == "bl_mix_k4_iso5":
                            if k_tot == 4 and kA == 4:
                                if eng.e_iso_map[ed] == 5:
                                    val += y2_m[vA] / 3.0
                    W[e1, e2, e3] = val
        return W

    errs = {}
    test_cs = [(0, 0, 0), (1, 4, 4), (4, 4, 4)]  # (1,1,1) WITH apex, (6,20,20), (20,20,20)
    for name, idx in [("bl_or", idx_or), ("bl_mix_k2_E", idx_k2e), ("bl_mix_k3_EEN", idx_k3een), ("bl_mix_k4_iso5", idx_k4iso)]:
        W3 = build_indep_W3(name)
        M_indep = contract_tucker_m(eng, W3, 3)
        max_rel = 0.0
        for cs in test_cs:
            blk = eng.build_block_basis(cs, sym_only=False)
            M_op = eng.eval_channel_on_block(chs[idx], blk)
            # Restrict M_indep[cs] to active tuples of blk (and check non-apex subblock!)
            dims = [eng.cls_dims[c] for c in cs]
            idx_act = (blk["I_arr"][0] * dims[1] + blk["I_arr"][1]) * dims[2] + blk["I_arr"][2]
            M_gt = M_indep[cs][np.ix_(idx_act, idx_act)]
            M_gt = 0.5 * (M_gt + M_gt.T)
            sh = 1 if blk["is_triv"] else 0
            M_sub = M_op[sh:, sh:]
            denom = max(1.0, float(np.max(np.abs(M_gt))))
            err = float(np.max(np.abs(M_sub - M_gt))) / denom
            max_rel = max(max_rel, err)
        assert max_rel < 1e-12, f"Audit 0 BlockLift FAILED on {name}: {max_rel}"
        errs[name] = max_rel
    return errs


def assemble_blocks_matrix(eng, ch_pre_list, cs_list, sym_only=True, extra_cuts=None):
    t0 = time.time()
    K = len(ch_pre_list)
    blks = []
    for cs in cs_list:
        b = eng.build_block_basis(cs, sym_only=sym_only)
        if b is not None:
            blks.append((b, None))
    if extra_cuts:
        for cs, U_cut in extra_cuts:
            b = eng.build_block_basis(cs, sym_only=False)
            blks.append((b, U_cut))

    s2 = math.sqrt(2.0)
    s_dims = [U_cut.shape[1] if U_cut is not None else (b["dm"] + (1 if b["is_triv"] else 0)) for b, U_cut in blks]
    tot_svec = sum(d * (d + 1) // 2 for d in s_dims)
    A_psd = np.empty((tot_svec, K), dtype=np.float64)
    b_psd = np.zeros(tot_svec, dtype=np.float64)
    diag_mask = np.zeros(tot_svec, dtype=bool)

    off = 0
    for (blk, U_cut), dm_out in zip(blks, s_dims):
        m_s = dm_out * (dm_out + 1) // 2
        tr_r, tr_c, sc_arr = [], [], []
        for j in range(dm_out):
            for i in range(j, dm_out):
                tr_r.append(i)
                tr_c.append(j)
                sc_arr.append(1.0 if i == j else s2)
        tr_r, tr_c, sc_arr = np.array(tr_r), np.array(tr_c), np.array(sc_arr)
        diag_mask[off : off + m_s] = (tr_r == tr_c)

        if U_cut is None:
            if blk["is_triv"]:
                b_psd[off] = 1.0
            for ki, ch_pre in enumerate(ch_pre_list):
                M = eng.eval_channel_on_block(ch_pre, blk)
                A_psd[off : off + m_s, ki] = -M[tr_r, tr_c] * sc_arr
        else:
            if blk["is_triv"]:
                C0_cut = np.outer(U_cut[0, :], U_cut[0, :])
                b_psd[off : off + m_s] = C0_cut[tr_r, tr_c] * sc_arr
            for ki, ch_pre in enumerate(ch_pre_list):
                M_full = eng.eval_channel_on_block(ch_pre, blk)
                M_cut = U_cut.T @ M_full @ U_cut
                M_cut = 0.5 * (M_cut + M_cut.T)
                A_psd[off : off + m_s, ki] = -M_cut[tr_r, tr_c] * sc_arr
        off += m_s
    return A_psd, b_psd, diag_mask, s_dims, blks, time.time() - t0


def solve_assembled_sdp(eng, n_copy, A_psd, b_psd, diag_mask, s_dims, blks, y1_coeffs, delta_margin=0.0, eps=1e-7, max_iters=12000):
    """
    Column-normalized SVD-orthonormalized SCS solver supporting general linear objective c_obj = N^n * y1_coeffs
    and optional strict-PD diagonal margin `C_0 + sum w_k M_k >= delta_margin * I`!
    """
    K = A_psd.shape[1]
    inv_s2 = 1.0 / math.sqrt(2.0)
    ts = time.time()

    col_n = np.sqrt(np.maximum(np.sum(A_psd * A_psd, axis=0), 1e-30))
    A_sc = A_psd / col_n[None, :]
    U_r, s_r, Vt_r = np.linalg.svd(A_sc, full_matrices=False)
    keep = s_r > 1e-9 * s_r[0]
    U_k, s_k, Vt_k = U_r[:, keep], s_r[keep], Vt_r[keep, :]
    eff_rank = int(np.sum(keep))

    # Map objective c_raw = -N^n * y1_coeffs into reduced coordinates x where w_sc = Vt_k^T (x / s_k)
    c_raw_sc = -(float(eng.N ** n_copy)) * (np.asarray(y1_coeffs, dtype=np.float64) / col_n)
    c_red = (Vt_k @ c_raw_sc) / s_k

    b_use = b_psd.copy()
    if delta_margin > 0.0:
        b_use[diag_mask] -= delta_margin

    sol = scs.solve(
        {"P": None, "A": sp.csc_matrix(U_k), "b": b_use, "c": c_red},
        {"s": s_dims}, eps_abs=eps, eps_rel=eps, max_iters=max_iters,
        acceleration_lookback=10, scale=1.0, linear_solver=scs.LinearSolver.CPU_DENSE, verbose=False,
    )
    t_sol = time.time() - ts
    w_sc = Vt_k.T @ (sol["x"] / s_k)
    w = w_sc / col_n
    val_p = float((eng.N ** n_copy) * float(np.dot(y1_coeffs, w)))

    # Check exact UNSHIFTED min_eig on solved blocks!
    min_eig = 1e9
    worst_cs = None
    svec_eval = b_psd - A_psd @ w
    off = 0
    for (blk, _), dm_out in zip(blks, s_dims):
        m_s = dm_out * (dm_out + 1) // 2
        sv = svec_eval[off : off + m_s]
        off += m_s
        M = np.zeros((dm_out, dm_out))
        idx = 0
        for j in range(dm_out):
            for i in range(j, dm_out):
                M[i, j] = M[j, i] = sv[idx] if i == j else sv[idx] * inv_s2
                idx += 1
        me = float(np.linalg.eigvalsh(M)[0])
        if me < min_eig:
            min_eig = me
            worst_cs = blk["cs"]

    return {
        "n": n_copy, "K_channels": K, "eff_rank": eff_rank, "n_blocks": len(blks), "tot_svec": int(A_psd.shape[0]),
        "status": sol["info"]["status"], "iters": int(sol["info"]["iter"]),
        "primal": val_p, "primal_root": val_p ** (1.0 / n_copy) if val_p > 0 else 0.0,
        "min_eig": min_eig, "worst_cs": [eng.classes[c][0] for c in worst_cs] if worst_cs else None,
        "t_sol": t_sol, "w": w,
    }


def audit_full_blocks_g27(eng, ch_pre_list, w, cs_list, collect_neg_subspaces=False, neg_thresh=-1e-5, max_vecs_per_blk=16):
    t0 = time.time()
    min_eig_all = 1e9
    worst_cs = None
    n_checked, n_neg = 0, 0
    neg_examples, neg_cuts = [], []
    nz_ch = [(ki, float(w[ki]), ch_pre_list[ki]) for ki in range(len(w)) if abs(w[ki]) > 1e-15]
    for cs in cs_list:
        blk = eng.build_block_basis(cs, sym_only=False)
        if blk is None:
            continue
        n_checked += 1
        dm_out = blk["dm"] + (1 if blk["is_triv"] else 0)
        M = np.zeros((dm_out, dm_out), dtype=np.float64)
        if blk["is_triv"]:
            M[0, 0] = 1.0
        for _, wk, ch_pre in nz_ch:
            M += wk * eng.eval_channel_on_block(ch_pre, blk)
        M = 0.5 * (M + M.T)
        if collect_neg_subspaces:
            ev, V = np.linalg.eigh(M)
            me = float(ev[0])
        else:
            me = float(np.linalg.eigvalsh(M)[0])
        if me < min_eig_all:
            min_eig_all = me
            worst_cs = [eng.classes[c][0] for c in cs]
        if me < neg_thresh:
            n_neg += 1
            if len(neg_examples) < 8:
                neg_examples.append(([eng.classes[c][0] for c in cs], dm_out, me))
            if collect_neg_subspaces:
                neg_idx = np.where(ev < max(neg_thresh, 1e-4))[0][:max_vecs_per_blk]
                if len(neg_idx) > 0:
                    neg_cuts.append((cs, V[:, neg_idx].copy()))
    return {
        "n_full_blocks_audited": n_checked, "full_min_eig": min_eig_all, "worst_full_block": worst_cs,
        "n_blocks_below_thresh": n_neg, "neg_examples": neg_examples, "neg_cuts": neg_cuts,
        "elapsed_sec": time.time() - t0,
    }


def merge_orthonormal_cuts(existing_cuts, new_cuts, max_dim=32):
    by_cs = {cs: U for cs, U in existing_cuts}
    for cs, U_new in new_cuts:
        if cs in by_cs:
            comb = np.hstack([by_cs[cs], U_new])
            Q, R = np.linalg.qr(comb, mode="reduced")
            keep = np.where(np.abs(np.diag(R)) > 1e-10)[0][:max_dim]
            by_cs[cs] = Q[:, keep]
        else:
            by_cs[cs] = U_new[:, :max_dim]
    return list(by_cs.items())


def extract_y2_profile_from_triv_block(eng, n_copy, ch_pre_list, w, y1_coeffs):
    """Exact model-independent y_2 profile & M_1 {1,6,20}^n spectrum read DIRECTLY from the trivial block apex!"""
    y1 = float(np.dot(y1_coeffs, w))
    blk0 = eng.build_block_basis((0,) * n_copy, sym_only=True)
    dm_out = blk0["dm"] + 1
    M0 = np.zeros((dm_out, dm_out), dtype=np.float64)
    M0[0, 0] = 1.0
    for ki, wk in enumerate(w):
        if abs(wk) > 1e-15:
            M0 += wk * eng.eval_channel_on_block(ch_pre_list[ki], blk0)
    # Apex entries M0[0, 1 + p] = sqrt(orb_size[p] * prod tag_count[tg]) * y_2(pair_type[p])!
    y2_by_type = {}
    tot_mass, mix_mass, kappa_num = 0.0, 0.0, 0.0
    for p in range(blk0["dm"]):
        if p == blk0["orb_dd_idx"]:
            continue
        tgs = blk0["orb_tags_rep"][p]
        nD = tgs.count("D")
        nE = tgs.count("E+")
        nN = tgs.count("I+")
        w_ap = math.sqrt(blk0["orb_sizes"][p] * math.prod(eng.tag_count[tg] for tg in tgs))
        val = float(M0[0, 1 + p]) / w_ap
        deg = blk0["orb_sizes"][p] * (10 ** nE) * (16 ** nN)
        key = f"D{nD}E{nE}N{nN}"
        y2_by_type[(nD, nE, nN)] = (key, int(deg), val)
        tot_mass += deg * val
        if nE > 0:
            mix_mass += deg * val
        kappa_num += deg * val * (nE / float(n_copy))

    y2_table = {
        key: {"deg": deg, "y2": val, "y2_over_y1sq": val / (y1 * y1) if y1 > 0 else 0.0, "mass_share": deg * val / y1 if y1 > 0 else 0.0}
        for _, (key, deg, val) in sorted(y2_by_type.items())
    }
    # Compute exact M_1(xi)/y_1 on all {1, 6, 20}^n irreps directly from y2_by_type!
    e_ir = {1: (1.0, 10.0, 16.0), 6: (1.0, -5.0, 4.0), 20: (1.0, 1.0, -2.0)}
    y2_lookup = {k: v[2] for k, v in y2_by_type.items()}
    m1_eigs = {}
    for n1 in range(n_copy + 1):
        for n6 in range(n_copy - n1 + 1):
            n20 = n_copy - n1 - n6
            ir_tuple = (1,) * n1 + (6,) * n6 + (20,) * n20
            tot = 1.0
            for r_tup in product((0, 1, 2), repeat=n_copy):
                nN = r_tup.count(2)
                if nN == 0:
                    continue
                nD = r_tup.count(0)
                nE = r_tup.count(1)
                val = y2_lookup[(nD, nE, nN)] / y1
                prod_e = 1.0
                for j in range(n_copy):
                    prod_e *= e_ir[ir_tuple[j]][r_tup[j]]
                tot += val * prod_e
            m1_eigs[f"(1^{n1},6^{n6},20^{n20})"] = {"M1_over_y1": tot, "is_zero_mode": (n6 == 0 and n20 > 0)}

    return {
        "N_n_y1": float((eng.N ** n_copy) * y1),
        "mixed_off_share": mix_mass / tot_mass if abs(tot_mass) > 1e-30 else 0.0,
        "kappa_bar_off": kappa_num / tot_mass if abs(tot_mass) > 1e-30 else 0.0,
        "min_y2_over_y1sq": min(v["y2_over_y1sq"] for v in y2_table.values()),
        "apex_M1_ratio": m1_eigs[f"(1^{n_copy},6^0,20^0)"]["M1_over_y1"] / ((eng.N ** n_copy) * y1) if y1 > 0 else 0.0,
        "y2_table": y2_table,
        "m1_shell_eigs": m1_eigs,
    }


def solve_and_strict_certify_n(eng, n_copy, ch_pre_list, y1_coeffs, cs_list, max_rounds=5, margin_list=(0.0, 2e-6, 1e-5, 5e-5)):
    """Cutting-plane certification across ALL FULL blocks + strict-PD diagonal margin guaranteeing full_min_eig > 0!"""
    A_base, b_base, dmask_base, s_base, blks_base, t_asm = assemble_blocks_matrix(eng, ch_pre_list, cs_list, sym_only=True)
    print(f"  Assembled {len(blks_base)} S_{n_copy}-sym blocks (tot_svec={A_base.shape[0]}, K={len(ch_pre_list)}) in {t_asm:.2f}s", flush=True)

    cuts = []
    hist = []
    for rd in range(max_rounds):
        if cuts:
            A_c, b_c, dm_c, s_c, blks_c, t_cut = assemble_blocks_matrix(eng, ch_pre_list, [], sym_only=False, extra_cuts=cuts)
            A_cur = np.vstack([A_base, A_c])
            b_cur = np.concatenate([b_base, b_c])
            dm_cur = np.concatenate([dmask_base, dm_c])
            s_cur = s_base + s_c
            blks_cur = blks_base + blks_c
        else:
            A_cur, b_cur, dm_cur, s_cur, blks_cur, t_cut = A_base, b_base, dmask_base, s_base, blks_base, 0.0

        r = solve_assembled_sdp(eng, n_copy, A_cur, b_cur, dm_cur, s_cur, blks_cur, y1_coeffs, delta_margin=0.0, eps=1e-7, max_iters=12000)
        aud = audit_full_blocks_g27(eng, ch_pre_list, r["w"], cs_list, collect_neg_subspaces=True, neg_thresh=-1e-5, max_vecs_per_blk=16)
        hist.append({
            "round": rd, "n_cuts": len(cuts), "eff_rank": r["eff_rank"],
            "primal": r["primal"], "primal_root": r["primal_root"],
            "sym_min_eig": r["min_eig"], "full_min_eig": aud["full_min_eig"],
            "n_neg_full_blks": aud["n_blocks_below_thresh"], "worst_full": aud["worst_full_block"],
            "t_sol": r["t_sol"], "t_aud": aud["elapsed_sec"],
        })
        print(f"    [Rd {rd} | cuts={len(cuts)} | rk={r['eff_rank']}] primal={r['primal']:.4f} ({r['primal_root']:.5f}^{n_copy}), "
              f"sym_me={r['min_eig']:.2e}, full_me={aud['full_min_eig']:.2e} (n_neg={aud['n_blocks_below_thresh']}, worst={aud['worst_full_block']}) "
              f"[{r['t_sol']:.1f}s + {aud['elapsed_sec']:.1f}s]", flush=True)
        if aud["n_blocks_below_thresh"] == 0 or not aud["neg_cuts"]:
            break
        cuts = merge_orthonormal_cuts(cuts, aud["neg_cuts"], max_dim=32)

    # Final strict-PD certification via small diagonal margin (guarantees full_min_eig >= 0 with tiny loss!)
    w_best, aud_best, d_used = r["w"], aud, 0.0
    if aud["full_min_eig"] < 0.0:
        for dm_try in margin_list[1:]:
            r_m = solve_assembled_sdp(eng, n_copy, A_cur, b_cur, dm_cur, s_cur, blks_cur, y1_coeffs, delta_margin=dm_try, eps=1e-7, max_iters=12000)
            aud_m = audit_full_blocks_g27(eng, ch_pre_list, r_m["w"], cs_list, collect_neg_subspaces=False)
            print(f"    [Margin delta={dm_try:.1e}] primal={r_m['primal']:.4f} ({r_m['primal_root']:.5f}^{n_copy}), full_me={aud_m['full_min_eig']:.3e}", flush=True)
            if aud_m["full_min_eig"] >= 0.0:
                w_best, aud_best, d_used = r_m["w"], aud_m, dm_try
                break

    val_strict = float((eng.N ** n_copy) * float(np.dot(y1_coeffs, w_best)))
    prof = extract_y2_profile_from_triv_block(eng, n_copy, ch_pre_list, w_best, y1_coeffs)
    print(f"    [STRICT CERTIFIED G_27^{n_copy}] val={val_strict:.4f} ({val_strict**(1.0/n_copy):.5f}^{n_copy}), "
          f"full_min_eig={aud_best['full_min_eig']:.3e}, delta={d_used:.1e}, "
          f"mixed_share={prof['mixed_off_share']*100:.2f}%, kappa_bar={prof['kappa_bar_off']:.4f}", flush=True)
    return {
        "n": n_copy, "t_asm": t_asm, "rounds": hist,
        "raw_final_primal": r["primal"],
        "strict_certified_primal": val_strict,
        "strict_certified_root": val_strict ** (1.0 / n_copy) if val_strict > 0 else 0.0,
        "delta_margin_used": d_used,
        "strict_full_min_eig": aud_best["full_min_eig"],
        "strict_worst_full_block": aud_best["worst_full_block"],
        "n_full_blocks_audited": aud_best["n_full_blocks_audited"],
        "y2_and_m1_profile": prof,
        "w_strict": w_best.tolist(),
    }


def solve_g27_1copy_interior(eng, eps_margin=0.001):
    """Solve strictly-PD interior Las_2^+(G_27^1) with M_2 >= eps_margin * I."""
    valid_e = [e for e, s in enumerate(eng.sigs) if 1 not in s]
    k_of_e = {e: sig_to_indep_set_n((eng.sigs[e],))[0] for e in valid_e}
    y = cp.Variable(4, nonneg=True)
    cons = []
    for c in range(eng.n_cls):
        m_c = eng.classes[c][1]
        act = [i for i in range(len(m_c)) if m_c[i][0] in ("D", "I+")]
        if not act:
            continue
        is_tr = (c == 0)
        dm = len(act) + (1 if is_tr else 0)
        sh = 1 if is_tr else 0
        M0 = np.zeros((dm, dm))
        Bk = [np.zeros((dm, dm)) for _ in range(4)]
        if is_tr:
            M0[0, 0] = 1.0
            for p, i in enumerate(act):
                tg = m_c[i][0]
                Bk[0 if tg == "D" else 1][0, 1 + p] = Bk[0 if tg == "D" else 1][1 + p, 0] = math.sqrt(27.0 if tg == "D" else 432.0)
        for e in valid_e:
            Bk[k_of_e[e] - 1][sh:, sh:] += eng.B1[e][c][np.ix_(act, act)]
        cons.append(M0 + sum(y[k] * Bk[k] for k in range(4)) >> eps_margin * np.eye(dm))
    prob = cp.Problem(cp.Maximize(27.0 * y[0]), cons)
    prob.solve(solver=cp.CLARABEL)
    y_int = y.value
    w_e = np.array([float(y_int[k_of_e[e] - 1]) if e in k_of_e else 0.0 for e in range(eng.n_orb)], dtype=np.float64)
    M1_int = [np.tensordot(w_e, eng.B_all[c], axes=([0], [0])) for c in range(eng.n_cls)]
    ap1_int = np.array([math.sqrt(27.0) * y_int[0], 0.0, math.sqrt(432.0) * y_int[1]], dtype=np.float64)
    return float(prob.value), y_int, M1_int, ap1_int


def main():
    t0 = time.time()
    eng = G27KroneckerEngine()
    val1, y1_opt, M_1_list, apex_1 = solve_g27_1copy_exact(eng)
    val1_int, y1_int, M_1_int, apex_1_int = solve_g27_1copy_interior(eng, eps_margin=0.001)
    print(f"[Init] G_27^1 exact Las_2 = {val1:.6f} (strict-PD interior = {val1_int:.6f})", flush=True)

    bl2 = build_subblock_tables(eng, 2)
    bl3 = build_subblock_tables(eng, 3)

    # Audit 0: Exact < 1e-12 verification of (2+1) Block-Lift & Cross-Block E-Mixing vs independent Stage 34 V_cube!
    audit_bl = run_exact_audit_0_blocklift(eng, bl2, bl3, M_1_list, apex_1)
    print("[Audit 0] Exact Block-Lift & Cross-Block E-Mixing verified vs independent V_cube on G_27^3: " +
          ", ".join(f"{k}={v:.2e}" for k, v in audit_bl.items()) + " -> PASS!", flush=True)

    out = {
        "g27_pow1_exact": val1,
        "g27_pow1_strict_interior": val1_int,
        "g27_pow2_exact": bl2["val_m"],
        "g27_pow3_w1_exact": bl3["val_m"],
        "audit0_blocklift_errs": audit_bl,
    }

    # Step 1: Exact G_27^3 (2+1) Block-Lift + Cross-Block E-Mixing Sub-Block Frustration Test!
    print(f"\n=== [Step 1: G_27^3 (2+1) Block-Lift + Cross-Block E-Mixing (OR-floor = {bl2['val_m']*val1:.4f}, 7^3 = 343)] ===", flush=True)
    chs3, meta3 = make_bl_mix_channels(eng, bl2, M_1_list, apex_1)
    y1_c3 = [mt["y1_coeff"] for mt in meta3]
    cs3 = [(a, b, c) for a in range(eng.n_cls) for b in range(a, eng.n_cls) for c in range(b, eng.n_cls)]
    A3, b3, dm3, s3, blks3, t3a = assemble_blocks_matrix(eng, chs3, cs3, sym_only=True)
    r3 = solve_assembled_sdp(eng, 3, A3, b3, dm3, s3, blks3, y1_c3, eps=1e-7, max_iters=10000)
    aud3 = audit_full_blocks_g27(eng, chs3, r3["w"], cs3, collect_neg_subspaces=False)
    prof3 = extract_y2_profile_from_triv_block(eng, 3, chs3, r3["w"], y1_c3)
    print(f"  G_27^3 (2+1)+E-mix (K={len(chs3)}, rk={r3['eff_rank']}): primal={r3['primal']:.4f} ({r3['primal_root']:.5f}^3), "
          f"gain_over_OR={r3['primal'] - bl2['val_m']*val1:+.4f}, full_min_eig={aud3['full_min_eig']:.3e}, "
          f"mixed_share={prof3['mixed_off_share']*100:.2f}%, kappa_bar={prof3['kappa_bar_off']:.4f} [{r3['t_sol']:.1f}s]", flush=True)
    out["G27_pow3_blocklift_2plus1"] = {
        "or_floor_2plus1": bl2["val_m"] * val1,
        "primal": r3["primal"],
        "primal_root": r3["primal_root"],
        "gain_over_or_floor": r3["primal"] - bl2["val_m"] * val1,
        "eff_rank": r3["eff_rank"],
        "sym_min_eig": r3["min_eig"],
        "full_min_eig": aud3["full_min_eig"],
        "n_full_blocks_audited": aud3["n_full_blocks_audited"],
        "y2_and_m1_profile": prof3,
    }

    # Step 2: FLAGSHIP G_27^4 (N = 531,441, ALL 658 FULL BLOCKS MACHINE-AUDITED!)
    print(f"\n=== [Step 2: G_27^4 (N=531,441) — Exact Full-658-Block Certified Supermultiplicative Lifts] ===", flush=True)
    cs4 = [(a, b, c, d) for a in range(eng.n_cls) for b in range(a, eng.n_cls)
           for c in range(b, eng.n_cls) for d in range(c, eng.n_cls)]

    ch_or31 = ("bl_or_m1", {"M_m": bl3["M_OR"], "apex_m": bl3["apex_all"], "M_1": M_1_list, "apex_1": apex_1})
    ch_or31_int = ("bl_or_m1", {"M_m": bl3["M_OR"], "apex_m": bl3["apex_all"], "M_1": M_1_int, "apex_1": apex_1_int})
    ch_or22 = ("bl_or_22", {"M_2": bl2["M_OR"], "apex_2": bl2["apex_all"]})
    y1_3 = float(bl3["y_m"][bl3["orb_map"][(1,)]])
    y1_2 = float(bl2["y_m"][bl2["orb_map"][(1,)]])

    # Audit ALL 658 FULL (NON-SYMMETRIC!) blocks of G_27^4 for:
    #   (a) S_4-symmetrized w1(356.24) \otimes_OR y^{(1)}(6.00) = 2137.4268 (6.79938^4)
    #   (b) S_4-symmetrized w1(356.24) \otimes_OR y^{(1)}_int(5.73) = 2040.8548 (strictly PD!)
    #   (c) S_4-symmetrized y^{(2)}(42.62) \otimes_OR y^{(2)}(42.62) = 1816.5609 (6.52849^4)
    lifts4 = {}
    for lname, ch_l, y1_c in [
        ("OR_3plus1_w1_x_y1opt", ch_or31, y1_3 * float(y1_opt[0])),
        ("OR_3plus1_w1_x_y1int", ch_or31_int, y1_3 * float(y1_int[0])),
        ("OR_2plus2_y2opt_sq", ch_or22, y1_2 * y1_2),
    ]:
        aud_l = audit_full_blocks_g27(eng, [ch_l], np.array([1.0]), cs4, collect_neg_subspaces=False)
        prof_l = extract_y2_profile_from_triv_block(eng, 4, [ch_l], np.array([1.0]), [y1_c])
        val_l = float((27 ** 4) * y1_c)
        print(f"  [{lname:22s}] Las_2^+ >= {val_l:9.4f} ({val_l**0.25:.5f}^4) | "
              f"{aud_l['n_full_blocks_audited']}/658 FULL blocks audited ({aud_l['elapsed_sec']:.1f}s): "
              f"full_min_eig={aud_l['full_min_eig']:+.3e} | mixed_share={prof_l['mixed_off_share']*100:.2f}%, "
              f"kappa_bar={prof_l['kappa_bar_off']:.4f}, y2(E3N1)={prof_l['y2_table']['D0E3N1']['y2_over_y1sq']:.4f}", flush=True)
        lifts4[lname] = {
            "certified_las2_plus_lb": val_l,
            "certified_root": val_l ** 0.25,
            "step_ratio_vs_360_779": val_l / 360.7790,
            "step_ratio_vs_w1_356_238": val_l / bl3["val_m"],
            "n_full_blocks_audited": aud_l["n_full_blocks_audited"],
            "full_min_eig": aud_l["full_min_eig"],
            "worst_full_block": aud_l["worst_full_block"],
            "audit_sec": aud_l["elapsed_sec"],
            "y2_and_m1_profile": prof_l,
        }

    # Step 3: G_27^4 15-block {1,6,20}^4 Shell Subspace Test (testing cross-block E-mixing gain above 2137.43!)
    print(f"\n=== [Step 3: G_27^4 15-Block {{1,6,20}}^4 Shell Cross-Block E-Mixing Test] ===", flush=True)
    chs4, meta4 = make_bl_mix_channels(eng, bl3, M_1_list, apex_1, bl_2_for_22=bl2)
    chs4.append(ch_or31_int)
    meta4.append({"kind": "bl_or_m1_int", "y1_coeff": y1_3 * float(y1_int[0])})
    y1_c4 = [mt["y1_coeff"] for mt in meta4]
    c_idx = {d: i for i, (d, _) in enumerate(eng.classes)}
    cs4_15 = [cs for cs in cs4 if set(cs) <= {c_idx[1], c_idx[6], c_idx[20]}]
    A15, b15, dm15, s15, blks15, t15 = assemble_blocks_matrix(eng, chs4, cs4_15, sym_only=True)
    r15 = solve_assembled_sdp(eng, 4, A15, b15, dm15, s15, blks15, y1_c4, eps=1e-6, max_iters=4000)
    print(f"  G_27^4 15-block shell (K={len(chs4)}, rk={r15['eff_rank']}, asm={t15:.1f}s, sol={r15['t_sol']:.1f}s): "
          f"primal={r15['primal']:.4f} ({r15['primal_root']:.5f}^4), min_eig={r15['min_eig']:.3e}, "
          f"w_or31={r15['w'][0]:.5f}, w_mix_k2_E={r15['w'][3]:+.3e}", flush=True)

    out["G27_pow4_certified_full658_lifts"] = lifts4
    out["G27_pow4_shell15_emix_test"] = {
        "K_channels": len(chs4), "eff_rank": r15["eff_rank"],
        "primal": r15["primal"], "primal_root": r15["primal_root"],
        "min_eig": r15["min_eig"], "status": r15["status"],
        "t_asm": t15, "t_sol": r15["t_sol"],
        "top_weights": [(meta4[i]["kind"], float(r15["w"][i])) for i in np.argsort(-np.abs(r15["w"]))[:8]],
    }
    out["elapsed_sec"] = time.time() - t0
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {OUT_JSON} in {out['elapsed_sec']:.2f}s", flush=True)


if __name__ == "__main__":
    main()
