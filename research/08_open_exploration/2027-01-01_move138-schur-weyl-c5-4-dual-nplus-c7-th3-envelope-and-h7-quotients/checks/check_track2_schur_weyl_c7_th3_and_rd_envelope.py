#!/usr/bin/env python3
r"""Move 138 Track 2 — Exact Schur-Weyl TH, TH', 1-Vertex Conditioned theta_3', & N_+ Clique Cuts
on C_7^d (d = 2, 3), plus Exact Upper Envelope on R_d(X) = Tr(L_{u_1}^{2 \otimes d} X) / (M (1+2u_1)^d).

  1. Ports exact Okounkov-Vershik Schur-Weyl block-diagonalization for G = Z_2^d \rtimes S_d to C_7^d:
     - d = 2: 6 blocks (<= 12x12), full 49x49 spectrum check (< 1e-11)
     - d = 3: 12 blocks (<= 30x30), trace/Frobenius/d-norm/sum-d/L_{u_1}^2 checks (< 1e-11)
  2. Computes exact upper-bound hierarchy on d = 2 and d = 3:
     - TH(C_7^d)             (verify 11.006916 / 36.517283)
     - TH'(C_7^d)            (X >= 0)
     - TH'_3(C_7^d)          (1-vertex conditioned: d_0 = 1, d_v = 0 on N(0), X >= 0; d=2 -> 10.7453...)
     - N_+ + TH'_3(C_7^d)    (exact 2^d-clique cuts, first verified <= 1e-11 on I_10 and I_33!)
  3. Computes exact max R_d(X) upper envelope at fixed M:
     - d = 2: M in {10.0, 10.5, 10.745}  (compare vs I_10: R_2 = 0.94426, -ln(R_2)/2 = 0.02868)
     - d = 3: M in {33.0, 34.0, 35.0}    (compare vs I_33: R_3 = 0.93215, -ln(R_3)/3 = 0.02342)
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
import warnings
from collections import defaultdict
from pathlib import Path

import cvxpy as cp
import numpy as np
import scipy.sparse as sp

REPO_ROOT = Path(__file__).resolve().parents[4]
CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track2_results.json"

sys.path.insert(0, str(CAMPAIGN_DIR / "checks"))
from check_track1_schur_weyl_c5_4_dual_and_nplus import okounkov_vershik_bases  # noqa: E402

U1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def apply_Lu1(H: np.ndarray, d: int) -> np.ndarray:
    out = H
    for ax in range(d):
        out = out + U1_7 * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))
    return out


def build_i10_c7() -> list[tuple[int, int]]:
    pts49 = [(a, b) for a in range(7) for b in range(7)]
    adj = [0] * 49
    for i in range(49):
        for j in range(49):
            if i == j:
                continue
            d0 = min((pts49[i][0] - pts49[j][0]) % 7, (pts49[j][0] - pts49[i][0]) % 7)
            d1 = min((pts49[i][1] - pts49[j][1]) % 7, (pts49[j][1] - pts49[i][1]) % 7)
            if max(d0, d1) <= 1:
                adj[i] |= 1 << j
    sol: list[list[tuple[int, int]] | None] = [None]

    def dfs(cur: list[int], avail: int) -> None:
        if sol[0] is not None:
            return
        if len(cur) == 10:
            sol[0] = [pts49[i] for i in cur]
            return
        if len(cur) + avail.bit_count() < 10:
            return
        while avail:
            lsb = avail & -avail
            v = lsb.bit_length() - 1
            avail ^= lsb
            dfs(cur + [v], avail & ~adj[v])
            if sol[0] is not None:
                return

    dfs([0], ((1 << 49) - 1) & ~1 & ~adj[0])
    assert sol[0] is not None
    return sol[0]


def load_i33_c7() -> list[tuple[int, int, int]]:
    p33 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod5_lean_round2/agents/lq-p5-w16/witness_d3_M33.json"
    with p33.open() as f:
        pts = [tuple(int(c) for c in pt) for pt in json.load(f)["points"]]
    # Shift so (0,0,0) in I_33
    s0 = pts[0]
    sh = [((p[0] - s0[0]) % 7, (p[1] - s0[1]) % 7, (p[2] - s0[2]) % 7) for p in pts]
    assert (0, 0, 0) in sh and len(sh) == 33
    return sh


def build_schur_weyl_c7(d: int) -> dict[str, object]:
    t0 = time.perf_counter()
    s2 = 1.0 / math.sqrt(2.0)
    # 1D orthonormal Z_2 eigenbasis on R^7: 0,1,2,3 even (dim 4); 4,5,6 odd (dim 3)
    U1 = np.array([
        [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        [0.0, s2, 0.0, 0.0, 0.0, 0.0, s2],
        [0.0, 0.0, s2, 0.0, 0.0, s2, 0.0],
        [0.0, 0.0, 0.0, s2, s2, 0.0, 0.0],
        [0.0, s2, 0.0, 0.0, 0.0, 0.0, -s2],
        [0.0, 0.0, s2, 0.0, 0.0, -s2, 0.0],
        [0.0, 0.0, 0.0, s2, -s2, 0.0, 0.0],
    ], dtype=np.float64)
    assert float(np.max(np.abs(U1 @ U1.T - np.eye(7)))) < 1e-14

    pair_to_k: dict[tuple[int, int], int] = {}
    k_pairs: list[list[tuple[int, int]]] = []
    k_is_edge_or_eq: list[bool] = []
    k_is_diag: list[bool] = []
    for u in range(7):
        for v in range(7):
            if (u, v) in pair_to_k:
                continue
            orb = sorted({(u, v), ((-u) % 7, (-v) % 7)})
            kid = len(k_pairs)
            k_pairs.append(orb)
            for p in orb:
                pair_to_k[p] = kid
            dist = min((u - v) % 7, (v - u) % 7)
            k_is_edge_or_eq.append(dist <= 1)
            k_is_diag.append(u == v)
    n_k = len(k_pairs)
    assert n_k == 25
    k_swap = [pair_to_k[(orb[0][1], orb[0][0])] for orb in k_pairs]

    E_even = np.zeros((n_k, 4, 4), dtype=np.float64)
    E_odd = np.zeros((n_k, 3, 3), dtype=np.float64)
    for kid, orb in enumerate(k_pairs):
        M = np.zeros((7, 7), dtype=np.float64)
        for u, v in orb:
            M[u, v] = 1.0
        Mt = U1 @ M @ U1.T
        assert float(np.max(np.abs(Mt[:4, 4:]))) < 1e-14
        assert float(np.max(np.abs(Mt[4:, :4]))) < 1e-14
        E_even[kid] = Mt[:4, :4]
        E_odd[kid] = Mt[4:, 4:]

    def canon_orb(ks: tuple[int, ...]) -> tuple[int, ...]:
        sw = tuple(sorted(k_swap[k] for k in ks))
        return ks if ks <= sw else sw

    orb_list: list[tuple[int, ...]] = []
    orb_seen: set[tuple[int, ...]] = set()
    orb_is_diag: list[bool] = []
    orb_size: list[int] = []
    orb_diag_type: list[tuple[int, int, int, int] | None] = []
    for ks in itertools.combinations_with_replacement(range(n_k), d):
        is_diag = all(k_is_diag[k] for k in ks)
        is_edge_eq = all(k_is_edge_or_eq[k] for k in ks)
        if is_edge_eq and not is_diag:
            continue
        c = canon_orb(ks)
        if c in orb_seen:
            continue
        orb_seen.add(c)
        orb_list.append(c)
        orb_is_diag.append(is_diag)
        sw = tuple(sorted(k_swap[k] for k in c))
        cnts: dict[int, int] = defaultdict(int)
        for k in c:
            cnts[k] += 1
        n_perm = math.factorial(d)
        for v in cnts.values():
            n_perm //= math.factorial(v)
        p_prod = 1
        for k in c:
            p_prod *= len(k_pairs[k])
        sz_ord = n_perm * p_prod
        orb_size.append(sz_ord if (is_diag or c == sw) else 2 * sz_ord)
        if is_diag:
            n0 = sum(1 for k in c if k_pairs[k][0] == (0, 0))
            n1 = sum(1 for k in c if k_pairs[k][0] in ((1, 1), (6, 6)))
            n2 = sum(1 for k in c if k_pairs[k][0] in ((2, 2), (5, 5)))
            n3 = sum(1 for k in c if k_pairs[k][0] in ((3, 3), (4, 4)))
            orb_diag_type.append((n0, n1, n2, n3))
        else:
            orb_diag_type.append(None)

    n_orb = len(orb_list)
    orb_to_oid = {c: i for i, c in enumerate(orb_list)}
    diag_indices = [i for i, fl in enumerate(orb_is_diag) if fl]
    assert sum(orb_size[i] for i in diag_indices) == 7 ** d
    assert sum(orb_size) == (7 ** d) * (7 ** d - 3 ** d + 1)

    # Exact 1D L_{u_1}^2 entry weights for Tr(L_{u_1}^{2 \otimes d} X)
    L1 = np.eye(7, dtype=np.float64)
    for i in range(7):
        L1[i, (i + 1) % 7] = U1_7
        L1[i, (i - 1) % 7] = U1_7
    K2_1d = L1 @ L1
    k2_orb_sum = np.array([sum(float(K2_1d[u, v]) for u, v in orb) for orb in k_pairs], dtype=np.float64)

    w_sum = np.zeros(n_orb, dtype=np.float64)
    w_lu1sq = np.zeros(n_orb, dtype=np.float64)
    for oid, c in enumerate(orb_list):
        if orb_is_diag[oid]:
            w_sum[oid] = float(orb_size[oid])
        # Sum prod_j K2_1d[u_j, v_j] over all ordered pairs (u,v) in unordered orbit oid
        sw = tuple(sorted(k_swap[k] for k in c))
        cnts = defaultdict(int)
        for k in c:
            cnts[k] += 1
        n_perm = math.factorial(d)
        for v in cnts.values():
            n_perm //= math.factorial(v)
        val_ord = float(n_perm)
        for k in c:
            val_ord *= k2_orb_sum[k]
        w_lu1sq[oid] = val_ord if (orb_is_diag[oid] or c == sw) else 2.0 * val_ord

    # Build sector matrices and Schur-Weyl compress!
    nz_even = [[(a, b, float(E_even[k, a, b])) for a in range(4) for b in range(4) if abs(E_even[k, a, b]) > 1e-14] for k in range(n_k)]
    nz_odd = [[(a, b, float(E_odd[k, a, b])) for a in range(3) for b in range(3) if abs(E_odd[k, a, b]) > 1e-14] for k in range(n_k)]
    M_rows: list[list[int]] = [[] for _ in range(d + 1)]
    M_cols: list[list[int]] = [[] for _ in range(d + 1)]
    M_vals: list[list[float]] = [[] for _ in range(d + 1)]
    sector_dims = [(4 ** (d - r)) * (3 ** r) for r in range(d + 1)]

    def distinct_perms(t: tuple[int, ...]) -> list[tuple[int, ...]]:
        return sorted(set(itertools.permutations(t)))

    for oid, c in enumerate(orb_list):
        sw = tuple(sorted(k_swap[k] for k in c))
        tup_list = distinct_perms(c)
        if not orb_is_diag[oid] and sw != c:
            tup_list = tup_list + distinct_perms(sw)
        for r in range(d + 1):
            dim_r = sector_dims[r]
            acc: dict[int, float] = {}
            for p in tup_list:
                cur = [(0, 0, 1.0)]
                ok = True
                for pos in range(d - r):
                    nz = nz_even[p[pos]]
                    if not nz:
                        ok = False
                        break
                    cur = [(ri * 4 + a, ci * 4 + b, val * v) for (ri, ci, val) in cur for (a, b, v) in nz]
                if not ok:
                    continue
                for pos in range(d - r, d):
                    nz = nz_odd[p[pos]]
                    if not nz:
                        ok = False
                        break
                    cur = [(ri * 3 + a, ci * 3 + b, val * v) for (ri, ci, val) in cur for (a, b, v) in nz]
                if not ok:
                    continue
                for ri, ci, val in cur:
                    idx = ri * dim_r + ci
                    acc[idx] = acc.get(idx, 0.0) + val
            for idx, val in acc.items():
                if abs(val) > 1e-14:
                    M_rows[r].append(idx)
                    M_cols[r].append(oid)
                    M_vals[r].append(val)
    M_mats = [sp.csc_matrix((M_vals[r], (M_rows[r], M_cols[r])), shape=(sector_dims[r] ** 2, n_orb)) for r in range(d + 1)]

    # Vector map D_mat in V_+^d
    e_vec_even = np.zeros((n_k, 4), dtype=np.float64)
    for kid in range(n_k):
        if k_is_diag[kid]:
            v = np.zeros(7, dtype=np.float64)
            for u, _ in k_pairs[kid]:
                v[u] = 1.0
            e_vec_even[kid] = (U1 @ v)[:4]
    dr, dc, dv = [], [], []
    for oid in diag_indices:
        acc_d: dict[int, float] = {}
        for p in distinct_perms(orb_list[oid]):
            cur_d = [(0, 1.0)]
            for pos in range(d):
                ev = e_vec_even[p[pos]]
                cur_d = [(ri * 4 + a, val * float(ev[a])) for (ri, val) in cur_d for a in range(4) if abs(ev[a]) > 1e-14]
            for ri, val in cur_d:
                acc_d[ri] = acc_d.get(ri, 0.0) + val
        for ri, val in acc_d.items():
            if abs(val) > 1e-14:
                dr.append(ri)
                dc.append(oid)
                dv.append(val)
    D_mat = sp.csc_matrix((dv, (dr, dc)), shape=(4 ** d, n_orb))

    ov_even = {k: okounkov_vershik_bases(4, k) for k in range(d + 1)}
    ov_odd = {k: okounkov_vershik_bases(3, k) for k in range(d + 1)}
    blocks: list[dict[str, object]] = []
    for r in range(d + 1):
        dim_r = sector_dims[r]
        mult_r = math.comb(d, r)
        Mr_csc = M_mats[r].tocsc()
        for c_ev, f_ev, m_ev, U_ev in ov_even[d - r]:
            for c_od, f_od, m_od, U_od in ov_odd[r]:
                U_blk = np.kron(U_ev, U_od)
                d_b = U_blk.shape[1]
                mult_b = mult_r * f_ev * f_od
                b_rows, b_cols, b_vals = [], [], []
                for oid in range(n_orb):
                    st, en = Mr_csc.indptr[oid], Mr_csc.indptr[oid + 1]
                    if st == en:
                        continue
                    idx_a = Mr_csc.indices[st:en]
                    val_a = Mr_csc.data[st:en]
                    B = np.zeros((dim_r, dim_r), dtype=np.float64)
                    B.ravel()[idx_a] = val_a
                    C = U_blk.T @ B @ U_blk
                    C = 0.5 * (C + C.T)
                    nz_r, nz_c = np.where(np.abs(C) > 1e-13)
                    for rr, cc in zip(nz_r.tolist(), nz_c.tolist()):
                        b_rows.append(rr * d_b + cc)
                        b_cols.append(oid)
                        b_vals.append(float(C[rr, cc]))
                P_mat = sp.csc_matrix((b_vals, (b_rows, b_cols)), shape=(d_b * d_b, n_orb))
                is_triv = (r == 0 and c_ev == (d * (d - 1)) // 2)
                blocks.append({
                    "r": r,
                    "cas_ev": c_ev,
                    "cas_od": c_od,
                    "mult": mult_b,
                    "dim": d_b,
                    "P_mat": P_mat,
                    "is_triv": is_triv,
                })
    U_triv = ov_even[d][0][3]
    D_triv = sp.csc_matrix(U_triv.T @ D_mat.toarray())

    # Calibration checks!
    rng = np.random.default_rng(13870 + d)
    x_rand = rng.standard_normal(n_orb)
    tr_full = sum(orb_size[i] * float(x_rand[i]) for i in diag_indices)
    frob_full = sum(orb_size[i] * float(x_rand[i] ** 2) for i in range(n_orb))
    tr_blk = 0.0
    frob_blk = 0.0
    ev_sw, ev_sec = [], []
    for r in range(d + 1):
        Br = (M_mats[r] @ x_rand).reshape(sector_dims[r], sector_dims[r])
        eb = np.linalg.eigvalsh(0.5 * (Br + Br.T))
        for _ in range(math.comb(d, r)):
            ev_sec.extend(eb.tolist())
    for b in blocks:
        d_b = int(b["dim"])
        mult_b = int(b["mult"])
        Bb = (b["P_mat"] @ x_rand).reshape(d_b, d_b)
        tr_blk += mult_b * float(np.trace(Bb))
        frob_blk += mult_b * float(np.sum(Bb ** 2))
        eb = np.linalg.eigvalsh(0.5 * (Bb + Bb.T))
        for _ in range(mult_b):
            ev_sw.extend(eb.tolist())
    spec_err = float(np.max(np.abs(np.sort(ev_sec) - np.sort(ev_sw))))
    tr_err = abs(tr_full - tr_blk)
    frob_err = abs(frob_full - frob_blk) / max(1.0, frob_full)
    d_err = abs(float(np.sum((D_mat @ x_rand) ** 2)) - float(np.sum((D_triv @ x_rand) ** 2))) / max(1.0, float(np.sum((D_mat @ x_rand) ** 2)))
    assert max(spec_err, tr_err, frob_err, d_err) < 1e-10

    # 1-vertex conditioning orbits (0 in I => d_0 = 1, d_v = 0 for v in N(0), AND X_{0,w} == d_w,
    # Wait: for v in N(0), X_{0,v} == 0 automatically, and in TH'_3, fixing d_0 = 1 with X >= 0
    # and X_{u,w} <= d_u forces d_v = 0 for all v in N(0) and X_{0,w} == d_w for all non-neighbors w!
    # Also explicitly fix d_v = 0 for all v in N(0) AND X_{0,w} = d_w (all from 0 in I!).
    oid_zero = [oid for oid in diag_indices if orb_diag_type[oid] == (d, 0, 0, 0)][0]
    oids_N0 = [oid for oid in diag_indices if orb_diag_type[oid] is not None and orb_diag_type[oid][0] < d and orb_diag_type[oid][2] == 0 and orb_diag_type[oid][3] == 0]
    # Note: for every vertex w outside N[0], 0 in I implies X_{0,w} = 1_I(0) 1_I(w) = d_w!
    zero_eq_pairs = []  # (oid_0w, oid_w)
    for oid_w in diag_indices:
        if oid_w == oid_zero or oid_w in oids_N0:
            continue
        n0, n1, n2, n3 = orb_diag_type[oid_w]
        w_rep = (0,) * n0 + (1,) * n1 + (2,) * n2 + (3,) * n3
        ks = tuple(sorted(pair_to_k[(0, int(w_rep[j]))] for j in range(d)))
        c_orb = canon_orb(ks)
        assert c_orb in orb_to_oid
        zero_eq_pairs.append((orb_to_oid[c_orb], oid_w))

    # Build deduplicated 2^d-clique N_+ cuts (for d=2: 49 cliques; d=3: 343 cliques)
    pts_d = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int8)
    clq_offs = np.array(list(itertools.product((0, 1), repeat=d)), dtype=np.int8)
    cut1_set: dict[tuple[tuple[int, int], ...], np.ndarray] = {}
    cut2_set: dict[tuple[tuple[int, int], ...], np.ndarray] = {}
    for oid_u in diag_indices:
        n0, n1, n2, n3 = orb_diag_type[oid_u]
        u = np.array((0,) * n0 + (1,) * n1 + (2,) * n2 + (3,) * n3, dtype=np.int8)
        for c_pt in pts_d:
            clq = (c_pt[None, :] + clq_offs) % 7
            r1: dict[int, float] = {oid_u: -1.0}
            r2: dict[int, float] = {oid_u: 1.0}
            for w in clq:
                ks = tuple(sorted(pair_to_k[(int(u[j]), int(w[j]))] for j in range(d)))
                c_orb = canon_orb(ks)
                if c_orb in orb_to_oid:
                    oid_uw = orb_to_oid[c_orb]
                    r1[oid_uw] = r1.get(oid_uw, 0.0) + 1.0
                    r2[oid_uw] = r2.get(oid_uw, 0.0) - 1.0
                ks_w = tuple(sorted(pair_to_k[(int(w[j]), int(w[j]))] for j in range(d)))
                oid_w = orb_to_oid[ks_w]
                r2[oid_w] = r2.get(oid_w, 0.0) + 1.0
            k1 = tuple(sorted((k, int(round(v))) for k, v in r1.items() if abs(v) > 1e-12))
            k2 = tuple(sorted((k, int(round(v))) for k, v in r2.items() if abs(v) > 1e-12))
            if k1 and k1 not in cut1_set:
                arr = np.zeros(n_orb, dtype=np.float64)
                for k, v in k1:
                    arr[k] = float(v)
                if np.any(arr > 0.0):
                    cut1_set[k1] = arr
            if k2 and k2 not in cut2_set:
                arr = np.zeros(n_orb, dtype=np.float64)
                for k, v in k2:
                    arr[k] = float(v)
                if np.any(arr != 0.0):
                    cut2_set[k2] = arr
    A1 = sp.csc_matrix(np.vstack(list(cut1_set.values())))
    A2 = sp.csc_matrix(np.vstack(list(cut2_set.values())))

    return {
        "d": d,
        "n_orb": n_orb,
        "orb_size": orb_size,
        "pair_to_k": pair_to_k,
        "canon_orb": canon_orb,
        "orb_to_oid": orb_to_oid,
        "blocks": blocks,
        "D_triv": D_triv,
        "w_sum": w_sum,
        "w_lu1sq": w_lu1sq,
        "oid_zero": oid_zero,
        "oids_N0": oids_N0,
        "zero_eq_pairs": zero_eq_pairs,
        "A1": A1,
        "A2": A2,
        "n_cuts": (A1.shape[0], A2.shape[0]),
        "check": {"spec_err": spec_err, "tr_err": tr_err, "frob_err": frob_err, "d_norm_err": d_err},
        "build_s": time.perf_counter() - t0,
    }


def verify_real_code_on_c7_model(model: dict[str, object], pts: list[tuple[int, ...]], name: str) -> dict[str, float]:
    d = int(model["d"])
    n_orb = int(model["n_orb"])
    orb_size = np.array(model["orb_size"], dtype=np.float64)
    cnt = np.zeros(n_orb, dtype=np.float64)
    for u in pts:
        for v in pts:
            ks = tuple(sorted(model["pair_to_k"][(u[j], v[j])] for j in range(d)))
            c_orb = model["canon_orb"](ks)
            assert c_orb in model["orb_to_oid"]
            cnt[model["orb_to_oid"][c_orb]] += 1.0
    xv = cnt / orb_size
    sd = float(model["w_sum"] @ xv)
    assert abs(sd - len(pts)) < 1e-11
    # Check exact Tr(L_{u_1}^{2 \otimes d} X) == sum m_{u_1}^2!
    H = np.zeros((7,) * d, dtype=np.float64)
    for pt in pts:
        H[pt] = 1.0
    mu1 = apply_Lu1(H, d)
    lu1sq_direct = float(np.sum(mu1 ** 2))
    lu1sq_model = float(model["w_lu1sq"] @ xv)
    l_err = abs(lu1sq_direct - lu1sq_model)
    assert l_err < 1e-10, f"{name}: lu1sq err {l_err} ({lu1sq_model} vs {lu1sq_direct})"
    R_d = lu1sq_direct / (len(pts) * ((1.0 + 2.0 * U1_7) ** d))
    # Check N_+ cuts and 0-conditioning!
    v1 = float(np.max(model["A1"] @ xv))
    v2 = float(np.max(model["A2"] @ xv - 1.0))
    assert v1 <= 1e-11 and v2 <= 1e-11, f"{name} violated N_+: v1={v1}, v2={v2}"
    assert abs(xv[model["oid_zero"]] - 1.0) < 1e-12
    for oid_n in model["oids_N0"]:
        assert abs(xv[oid_n]) < 1e-12
    for o_uw, o_w in model["zero_eq_pairs"]:
        assert abs(xv[o_uw] - xv[o_w]) < 1e-12
    return {"M": len(pts), "R_d": R_d, "rate_lb": -math.log(R_d) / d, "lu1sq_err": l_err, "max_cut1": v1, "max_cut2": v2}


def solve_c7_sdp(model: dict[str, object], tier: str, fixed_M: float | None = None) -> dict[str, object]:
    """tier in {'TH', 'THp', 'THp3', 'Nplus_THp3'}."""
    d = int(model["d"])
    n_orb = int(model["n_orb"])
    orb_size = np.array(model["orb_size"], dtype=np.float64)
    col_sc = np.sqrt(orb_size)
    inv_sc = 1.0 / col_sc
    inv_diag = sp.diags(inv_sc)

    y = cp.Variable(n_orb)
    cons = []
    psd_cons = []
    for b in model["blocks"]:
        d_b = int(b["dim"])
        Bb = cp.reshape((b["P_mat"] @ inv_diag) @ y, (d_b, d_b), order="C")
        if b["is_triv"]:
            dt = (model["D_triv"] @ inv_diag) @ y
            A0 = cp.vstack([
                cp.hstack([cp.Constant(np.array([[1.0]])), cp.reshape(dt, (1, d_b), order="C")]),
                cp.hstack([cp.reshape(dt, (d_b, 1), order="C"), Bb]),
            ])
            c_p = A0 >> 0
        else:
            c_p = Bb >> 0
        cons.append(c_p)
        psd_cons.append((b, c_p))

    if tier in ("THp", "THp3", "Nplus_THp3"):
        cons.append(y >= 0)
    if tier in ("THp3", "Nplus_THp3"):
        o0 = model["oid_zero"]
        cons.append(y[o0] * inv_sc[o0] == 1.0)
        for on in model["oids_N0"]:
            cons.append(y[on] == 0.0)
        for ouw, ow in model["zero_eq_pairs"]:
            cons.append(y[ouw] * inv_sc[ouw] == y[ow] * inv_sc[ow])
    if tier == "Nplus_THp3":
        cons.append((model["A1"] @ inv_diag) @ y <= 0.0)
        cons.append((model["A2"] @ inv_diag) @ y <= 1.0)

    w_sum_y = model["w_sum"] * inv_sc
    w_l_y = model["w_lu1sq"] * inv_sc
    denom_const = (1.0 + 2.0 * U1_7) ** d
    if fixed_M is None:
        obj = cp.Maximize((w_sum_y / (VT7 ** d)) @ y)
    else:
        cons.append(w_sum_y @ y == fixed_M)
        obj = cp.Maximize((w_l_y / (fixed_M * denom_const)) @ y)

    t0 = time.perf_counter()
    prob = cp.Problem(obj, cons)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8, max_iter=300)
    except cp.error.SolverError as exc:
        return {"tier": tier, "fixed_M": fixed_M, "status": f"solver_error:{type(exc).__name__}", "solve_s": time.perf_counter() - t0}
    elapsed = time.perf_counter() - t0
    if prob.status in (cp.INFEASIBLE, cp.INFEASIBLE_INACCURATE):
        return {"tier": tier, "fixed_M": fixed_M, "status": str(prob.status), "solve_s": elapsed}
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"d={d} {tier} M={fixed_M} status={prob.status}"
    xv = np.asarray(y.value, dtype=np.float64) * inv_sc
    min_eig = 1e9
    for b, _ in psd_cons:
        d_b = int(b["dim"])
        Bv = (b["P_mat"] @ xv).reshape(d_b, d_b)
        if b["is_triv"]:
            dv = model["D_triv"] @ xv
            Mv = np.block([[np.array([[1.0]]), dv[None, :]], [dv[:, None], Bv]])
        else:
            Mv = Bv
        min_eig = min(min_eig, float(np.min(np.linalg.eigvalsh(0.5 * (Mv + Mv.T)))))
    sd = float(model["w_sum"] @ xv)
    out: dict[str, object] = {
        "tier": tier,
        "fixed_M": fixed_M,
        "sum_d": sd,
        "status": str(prob.status),
        "min_eig": min_eig,
        "solve_s": elapsed,
    }
    if fixed_M is not None:
        R_val = float(model["w_lu1sq"] @ xv) / (fixed_M * denom_const)
        out["max_R_d"] = R_val
        out["min_rate_lb"] = -math.log(max(R_val, 1e-15)) / d
    return out


def main() -> None:
    t0 = time.perf_counter()
    print("=== Move 138 Track 2: Exact Schur-Weyl C_7^{2,3} TH/TH'/TH'_3/N_+ & R_d(X) Envelope ===")
    i10 = build_i10_c7()
    i33 = load_i33_c7()

    data = {}
    for d, real_pts, real_nm, m_grid, target_vt in [
        (2, i10, "I_10", [10.0, 10.05, 10.5], VT7 ** 2),
        (3, i33, "I_33", [33.0, 34.0, 35.0], VT7 ** 3),
    ]:
        model = build_schur_weyl_c7(d)
        r_chk = verify_real_code_on_c7_model(model, real_pts, real_nm)
        print(f"\nd={d} SW built in {model['build_s']:.2f}s: {len(model['blocks'])} blocks, n_orb={model['n_orb']}, "
              f"dims={sorted([b['dim'] for b in model['blocks']], reverse=True)}, cuts={model['n_cuts']}")
        print(f"  Real {real_nm}: R_{d}={r_chk['R_d']:.6f} (-lnR/d={r_chk['rate_lb']:.6f}), lu1sq_err={r_chk['lu1sq_err']:.2e}")

        bounds = []
        for tier in ("TH", "THp", "THp3", "Nplus_THp3"):
            rb = solve_c7_sdp(model, tier, fixed_M=None)
            bounds.append(rb)
            print(f"  d={d} {tier:10s} max sum d = {rb['sum_d']:.6f} (status={rb['status']}, me={rb['min_eig']:.2e}, {rb['solve_s']:.2f}s)", flush=True)
        assert abs(float(bounds[0]["sum_d"]) - target_vt) < 1e-4

        env = []
        for M_fix in m_grid:
            for tier in ("TH", "THp3", "Nplus_THp3"):
                re = solve_c7_sdp(model, tier, fixed_M=M_fix)
                env.append(re)
                if "max_R_d" in re:
                    print(f"  d={d} M={M_fix:6.3f} {tier:10s}: max R={re['max_R_d']:.6f} (min -lnR/d={re['min_rate_lb']:.6f}) "
                          f"[{re['status']}, {re['solve_s']:.2f}s]", flush=True)
                else:
                    print(f"  d={d} M={M_fix:6.3f} {tier:10s}: {re['status']} [{re['solve_s']:.2f}s]", flush=True)
        data[f"d{d}"] = {
            "n_orb": model["n_orb"],
            "n_blocks": len(model["blocks"]),
            "n_cuts": list(model["n_cuts"]),
            "check": model["check"],
            "real_code": r_chk,
            "bounds": bounds,
            "R_envelope": env,
        }

    result = {"total_s": time.perf_counter() - t0, **data}
    with OUT_JSON.open("w") as f:
        json.dump(result, f, indent=2, allow_nan=False)
    print(f"\nTrack 2 DONE in {result['total_s']:.2f}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()
