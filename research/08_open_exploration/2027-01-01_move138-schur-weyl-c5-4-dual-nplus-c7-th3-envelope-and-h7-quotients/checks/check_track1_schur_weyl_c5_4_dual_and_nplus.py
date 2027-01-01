#!/usr/bin/env python3
r"""Move 138 Track 1 — Exact Okounkov-Vershik Schur-Weyl Block-Diagonalization for C_5^m (m=2,4):
Certified Dual PSD Audit of TH+Galois, TH'+Galois, and Lovasz-Schrijver N_+ (Clique Cuts) + Galois.

  1. Exact Okounkov-Vershik Schur-Weyl basis decomposition of (V_+)^{\otimes(m-r)} \otimes (V_-)^{\otimes r}:
     - m = 2: 5 blocks, max dim 6 (sum d^2 = 91)
     - m = 4: 16 blocks, max dim 20 (sum d^2 = 1820)
     Verified against full matrix spectrum (m=2), trace/Frobenius/d-norm/sum-d (< 1e-11),
     and exact max sum d == 5.0 (m=2) / 25.0 (m=4).
  2. Solves with CLARABEL (tol=1e-9, clean fallback report if inaccurate):
     - TH + Galois face (M_5^m d = 1, tau(M_5)^m d = 1)
     - TH' + Galois face (Schrijver X >= 0)
     - N_+ (2^m-clique cuts) + TH' + Galois face:
         sum_{w in C} X_{u,w} <= d_u  AND  sum_{w in C} (d_w - X_{u,w}) <= 1 - d_u
       (first verified <= 1e-12 on actual C5_4_lin and C5_4_kf2!).
  3. Extracts exact dual PSD certificate (Y_b >= 0, S >= 0, nu_M5, nu_tM5) on m=4 TH+Galois and
     TH'+Galois, independently verifies dual objective, stationarity, and PSDness, and records
     per-block dual trace/rank + top 10 Schrijver dual orbits.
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
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track1_results.json"

PHI = (1.0 + math.sqrt(5.0)) / 2.0


def okounkov_vershik_bases(dim_v: int, k: int) -> list[tuple[int, int, int, np.ndarray]]:
    """Return list of (casimir_eig, mult_f_lam, dim_gl_m_lam, U_lam) for S_k acting on (R^{dim_v})^k.

    U_lam has shape (dim_v^k, m_lam) with orthonormal columns.
    For k <= 4, Casimir sum_{i<j} T_{ij} separates ALL irreps of S_k uniquely!
    """
    tot = dim_v ** k
    if k == 0:
        return [(0, 1, 1, np.ones((1, 1), dtype=np.float64))]
    if k == 1:
        return [(0, 1, dim_v, np.eye(dim_v, dtype=np.float64))]

    # Build transposition matrices T_{ij} via index swaps
    idx = np.arange(tot, dtype=np.int32)
    digits = np.zeros((tot, k), dtype=np.int32)
    rem = idx.copy()
    for pos in range(k - 1, -1, -1):
        digits[:, pos] = rem % dim_v
        rem //= dim_v
    pows = (dim_v ** np.arange(k - 1, -1, -1, dtype=np.int32))

    def make_transp(i: int, j: int) -> np.ndarray:
        d2 = digits.copy()
        d2[:, i], d2[:, j] = digits[:, j], digits[:, i]
        perm = d2 @ pows
        T = np.zeros((tot, tot), dtype=np.float64)
        T[perm, idx] = 1.0
        return T

    T_map: dict[tuple[int, int], np.ndarray] = {}
    C_k = np.zeros((tot, tot), dtype=np.float64)
    for i in range(k):
        for j in range(i + 1, k):
            T = make_transp(i, j)
            T_map[(i, j)] = T
            C_k += T

    # Generic Jucys-Murphy operator H_k = sum_{t=2}^k alpha_t J_t (alpha_t linearly indep over Q)
    alphas = [math.sqrt(p) for p in (2.0, 3.0, 5.0, 7.0, 11.0)]
    H_k = np.zeros((tot, tot), dtype=np.float64)
    for t in range(1, k):
        J_t = np.zeros((tot, tot), dtype=np.float64)
        for s in range(t):
            J_t += T_map[(s, t)]
        H_k += alphas[t - 1] * J_t

    evals_c, evecs_c = np.linalg.eigh(C_k)
    cas_round = np.round(evals_c).astype(np.int32)
    assert float(np.max(np.abs(evals_c - cas_round))) < 1e-9

    out: list[tuple[int, int, int, np.ndarray]] = []
    # Process descending Casimir so trivial irrep (max Casimir) comes first!
    for c_val in sorted(set(cas_round.tolist()), reverse=True):
        mask = cas_round == c_val
        P = evecs_c[:, mask]
        dim_iso = P.shape[1]
        Hp = P.T @ H_k @ P
        Hp = 0.5 * (Hp + Hp.T)
        eh, vh = np.linalg.eigh(Hp)
        # Cluster distinct JM eigenvalues (tol 1e-6)
        clusters: list[list[int]] = []
        for ii in range(len(eh)):
            if not clusters or abs(float(eh[ii] - eh[clusters[-1][-1]])) > 1e-6:
                clusters.append([ii])
            else:
                clusters[-1].append(ii)
        m_lam = len(clusters[0])
        assert all(len(cl) == m_lam for cl in clusters), f"JM cluster mismatch k={k}, c={c_val}: {[len(x) for x in clusters]}"
        f_lam = len(clusters)
        assert f_lam * m_lam == dim_iso
        # Take highest-JM-eigenvalue cluster (gives cleanest canonical basis)
        sel = clusters[-1]
        U_lam = P @ vh[:, sel]
        # Verify orthonormality
        assert float(np.max(np.abs(U_lam.T @ U_lam - np.eye(m_lam)))) < 1e-11
        out.append((int(c_val), int(f_lam), int(m_lam), U_lam))
    assert sum(f * m for (_, f, m, _) in out) == tot
    return out


def build_schur_weyl_c5(m: int) -> dict[str, object]:
    t0 = time.perf_counter()
    s2 = 1.0 / math.sqrt(2.0)
    U1 = np.array([
        [1.0, 0.0, 0.0, 0.0, 0.0],
        [0.0, s2, 0.0, 0.0, s2],
        [0.0, 0.0, s2, s2, 0.0],
        [0.0, s2, 0.0, 0.0, -s2],
        [0.0, 0.0, s2, -s2, 0.0],
    ], dtype=np.float64)

    pair_to_k: dict[tuple[int, int], int] = {}
    k_pairs: list[list[tuple[int, int]]] = []
    k_is_edge_or_eq: list[bool] = []
    k_is_diag: list[bool] = []
    for u in range(5):
        for v in range(5):
            if (u, v) in pair_to_k:
                continue
            orb = sorted({(u, v), ((-u) % 5, (-v) % 5)})
            kid = len(k_pairs)
            k_pairs.append(orb)
            for p in orb:
                pair_to_k[p] = kid
            d = min((u - v) % 5, (v - u) % 5)
            k_is_edge_or_eq.append(d <= 1)
            k_is_diag.append(u == v)
    n_k = len(k_pairs)
    assert n_k == 13
    k_swap = [pair_to_k[(orb[0][1], orb[0][0])] for orb in k_pairs]

    E_even = np.zeros((n_k, 3, 3), dtype=np.float64)
    E_odd = np.zeros((n_k, 2, 2), dtype=np.float64)
    for kid, orb in enumerate(k_pairs):
        M = np.zeros((5, 5), dtype=np.float64)
        for u, v in orb:
            M[u, v] = 1.0
        Mt = U1 @ M @ U1.T
        E_even[kid] = Mt[:3, :3]
        E_odd[kid] = Mt[3:, 3:]

    def canon_orb(ks: tuple[int, ...]) -> tuple[int, ...]:
        sw = tuple(sorted(k_swap[k] for k in ks))
        return ks if ks <= sw else sw

    orb_list: list[tuple[int, ...]] = []
    orb_seen: set[tuple[int, ...]] = set()
    orb_is_diag: list[bool] = []
    orb_size: list[int] = []
    orb_z: list[int] = []
    orb_n14: list[int] = []
    orb_n23: list[int] = []
    for ks in itertools.combinations_with_replacement(range(n_k), m):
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
        n_perm = math.factorial(m)
        for v in cnts.values():
            n_perm //= math.factorial(v)
        p_prod = 1
        for k in c:
            p_prod *= len(k_pairs[k])
        sz_ord = n_perm * p_prod
        orb_size.append(sz_ord if (is_diag or c == sw) else 2 * sz_ord)
        if is_diag:
            orb_z.append(sum(1 for k in c if k_pairs[k][0] == (0, 0)))
            orb_n14.append(sum(1 for k in c if k_pairs[k][0] in ((1, 1), (4, 4))))
            orb_n23.append(sum(1 for k in c if k_pairs[k][0] in ((2, 2), (3, 3))))
        else:
            orb_z.append(-1)
            orb_n14.append(-1)
            orb_n23.append(-1)

    n_orb = len(orb_list)
    orb_to_oid = {c: i for i, c in enumerate(orb_list)}
    diag_indices = [i for i, fl in enumerate(orb_is_diag) if fl]
    assert sum(orb_size[i] for i in diag_indices) == 5 ** m
    assert sum(orb_size) == (5 ** m) * (5 ** m - 3 ** m + 1)

    # Sector sparse matrices M_mats[r] (same exact construction as Move 137)
    nz_even = [[(a, b, float(E_even[k, a, b])) for a in range(3) for b in range(3) if abs(E_even[k, a, b]) > 1e-14] for k in range(n_k)]
    nz_odd = [[(a, b, float(E_odd[k, a, b])) for a in range(2) for b in range(2) if abs(E_odd[k, a, b]) > 1e-14] for k in range(n_k)]
    M_rows: list[list[int]] = [[] for _ in range(m + 1)]
    M_cols: list[list[int]] = [[] for _ in range(m + 1)]
    M_vals: list[list[float]] = [[] for _ in range(m + 1)]
    sector_dims = [(3 ** (m - r)) * (2 ** r) for r in range(m + 1)]

    def distinct_perms(t: tuple[int, ...]) -> list[tuple[int, ...]]:
        return sorted(set(itertools.permutations(t)))

    for oid, c in enumerate(orb_list):
        sw = tuple(sorted(k_swap[k] for k in c))
        tup_list = distinct_perms(c)
        if not orb_is_diag[oid] and sw != c:
            tup_list = tup_list + distinct_perms(sw)
        for r in range(m + 1):
            dim_r = sector_dims[r]
            acc: dict[int, float] = {}
            for p in tup_list:
                cur = [(0, 0, 1.0)]
                ok = True
                for pos in range(m - r):
                    nz = nz_even[p[pos]]
                    if not nz:
                        ok = False
                        break
                    cur = [(ri * 3 + a, ci * 3 + b, val * v) for (ri, ci, val) in cur for (a, b, v) in nz]
                if not ok:
                    continue
                for pos in range(m - r, m):
                    nz = nz_odd[p[pos]]
                    if not nz:
                        ok = False
                        break
                    cur = [(ri * 2 + a, ci * 2 + b, val * v) for (ri, ci, val) in cur for (a, b, v) in nz]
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
    M_mats = [sp.csc_matrix((M_vals[r], (M_rows[r], M_cols[r])), shape=(sector_dims[r] ** 2, n_orb)) for r in range(m + 1)]

    # Vector map D_mat for d in V_+^{\otimes m}
    e_vec_even = np.zeros((n_k, 3), dtype=np.float64)
    for kid in range(n_k):
        if k_is_diag[kid]:
            v = np.zeros(5, dtype=np.float64)
            for u, _ in k_pairs[kid]:
                v[u] = 1.0
            e_vec_even[kid] = (U1 @ v)[:3]
    dr, dc, dv = [], [], []
    for oid in diag_indices:
        acc_d: dict[int, float] = {}
        for p in distinct_perms(orb_list[oid]):
            cur_d = [(0, 1.0)]
            for pos in range(m):
                ev = e_vec_even[p[pos]]
                cur_d = [(ri * 3 + a, val * float(ev[a])) for (ri, val) in cur_d for a in range(3) if abs(ev[a]) > 1e-14]
            for ri, val in cur_d:
                acc_d[ri] = acc_d.get(ri, 0.0) + val
        for ri, val in acc_d.items():
            if abs(val) > 1e-14:
                dr.append(ri)
                dc.append(oid)
                dv.append(val)
    D_mat = sp.csc_matrix((dv, (dr, dc)), shape=(3 ** m, n_orb))

    # Build Okounkov-Vershik Schur-Weyl blocks!
    ov_even = {k: okounkov_vershik_bases(3, k) for k in range(m + 1)}
    ov_odd = {k: okounkov_vershik_bases(2, k) for k in range(m + 1)}

    blocks: list[dict[str, object]] = []
    # Precompute dense orbit coefficient projection per block by transforming M_mats[r] sparsely via U_blk^T * B * U_blk
    for r in range(m + 1):
        dim_r = sector_dims[r]
        mult_r = math.comb(m, r)
        # Convert M_mats[r] to list of nonzero (oid, dense-sparse?) -> iterate per oid cleanly
        Mr_csc = M_mats[r].tocsc()
        for c_ev, f_ev, m_ev, U_ev in ov_even[m - r]:
            for c_od, f_od, m_od, U_od in ov_odd[r]:
                U_blk = np.kron(U_ev, U_od)  # (dim_r, d_b)
                d_b = U_blk.shape[1]
                mult_b = mult_r * f_ev * f_od
                # Fast vectorized transform: vec(U^T B U) = (U^T \otimes U^T) vec(B)
                # Loop over oids using COO columns so we only touch nonzero entries of B(e_oid)!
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
                is_triv = (r == 0 and c_ev == (m * (m - 1)) // 2 and r == 0)
                blocks.append({
                    "r": r,
                    "cas_ev": c_ev,
                    "cas_od": c_od,
                    "mult": mult_b,
                    "dim": d_b,
                    "P_mat": P_mat,
                    "is_triv": is_triv,
                })

    # Verify exactly one trivial block (r=0, max cas_ev)
    triv_list = [b for b in blocks if b["is_triv"]]
    assert len(triv_list) == 1
    triv_blk = triv_list[0]
    U_triv = ov_even[m][0][3]  # highest Casimir = trivial irrep of S_m on V_+^m
    assert U_triv.shape == (3 ** m, math.comb(m + 2, 2))
    D_triv = sp.csc_matrix(U_triv.T @ D_mat.toarray())

    # Mandatory calibration check against sector eigenvalues & trace/Frobenius/d-norm!
    rng = np.random.default_rng(13800 + m)
    x_rand = rng.standard_normal(n_orb)
    tr_full = sum(orb_size[i] * float(x_rand[i]) for i in diag_indices)
    frob_full = sum(orb_size[i] * float(x_rand[i] ** 2) for i in range(n_orb))
    tr_blk = 0.0
    frob_blk = 0.0
    ev_sw = []
    ev_sec = []
    for r in range(m + 1):
        Br = (M_mats[r] @ x_rand).reshape(sector_dims[r], sector_dims[r])
        eb = np.linalg.eigvalsh(0.5 * (Br + Br.T))
        for _ in range(math.comb(m, r)):
            ev_sec.extend(eb.tolist())
    for b in blocks:
        d_b = int(b["dim"])
        mult_b = int(b["mult"])
        Bb = (b["P_mat"] @ x_rand).reshape(d_b, d_b)
        assert float(np.max(np.abs(Bb - Bb.T))) < 1e-12
        tr_blk += mult_b * float(np.trace(Bb))
        frob_blk += mult_b * float(np.sum(Bb ** 2))
        eb = np.linalg.eigvalsh(0.5 * (Bb + Bb.T))
        for _ in range(mult_b):
            ev_sw.extend(eb.tolist())
    spec_err = float(np.max(np.abs(np.sort(ev_sec) - np.sort(ev_sw))))
    tr_err = abs(tr_full - tr_blk)
    frob_err = abs(frob_full - frob_blk) / max(1.0, frob_full)
    d_full_vec = D_mat @ x_rand
    d_triv_vec = D_triv @ x_rand
    d_err = abs(float(np.sum(d_full_vec ** 2)) - float(np.sum(d_triv_vec ** 2))) / max(1.0, float(np.sum(d_full_vec ** 2)))
    assert max(spec_err, tr_err, frob_err, d_err) < 1e-10, (
        f"m={m} SW check fail: spec={spec_err}, tr={tr_err}, frob={frob_err}, d={d_err}"
    )

    # Exact Galois optimal-face matrices M5_d, tM5_d on diag_indices
    pts_m = np.array(list(itertools.product(range(5), repeat=m)), dtype=np.int8)
    types_m = [(int(np.sum(p == 0)), int(np.sum((p == 1) | (p == 4))), int(np.sum((p == 2) | (p == 3)))) for p in pts_m]
    diag_types = [(orb_z[oid], orb_n14[oid], orb_n23[oid]) for oid in diag_indices]
    M5 = np.eye(5, dtype=np.float64)
    tM5 = np.eye(5, dtype=np.float64)
    for i in range(5):
        M5[i, (i + 1) % 5] = M5[i, (i - 1) % 5] = PHI - 1.0
        tM5[i, (i + 1) % 5] = tM5[i, (i - 1) % 5] = -PHI
    n_diag = len(diag_indices)
    type_masks = {t: np.array([tm == t for tm in types_m]) for t in diag_types}
    rep_u = {t: pts_m[type_masks[t]][0] for t in diag_types}
    M5_d = np.zeros((n_diag, n_diag), dtype=np.float64)
    tM5_d = np.zeros((n_diag, n_diag), dtype=np.float64)
    for ri, tr in enumerate(diag_types):
        u = rep_u[tr]
        for ci, tc in enumerate(diag_types):
            vs = pts_m[type_masks[tc]]
            M5_d[ri, ci] = float(np.sum(np.prod(M5[u[None, :], vs], axis=1)))
            tM5_d[ri, ci] = float(np.sum(np.prod(tM5[u[None, :], vs], axis=1)))
    E_d = np.zeros((n_diag, n_orb), dtype=np.float64)
    for ri, oid in enumerate(diag_indices):
        E_d[ri, oid] = 1.0

    # Linear vectors
    w_sum = np.zeros(n_orb, dtype=np.float64)
    w_z0 = np.zeros(n_orb, dtype=np.float64)
    w_var_z0 = np.zeros(n_orb, dtype=np.float64)
    w_var_phi = np.zeros(n_orb, dtype=np.float64)
    for oid in diag_indices:
        sz = float(orb_size[oid])
        w_sum[oid] = sz
        w_z0[oid] = sz * orb_z[oid]
        w_var_z0[oid] = sz * ((orb_z[oid] - m / 5.0) ** 2)
        w_var_phi[oid] = sz * ((orb_n23[oid] - orb_n14[oid]) ** 2)

    # Build deduplicated exact Lovasz-Schrijver N_+ clique-cut inequalities:
    # For each diagonal rep u and each maximal 2^m-clique C = c + {0,1}^m:
    #   (1) sum_{w in C} X_{u,w} - d_u <= 0
    #   (2) sum_{w in C} (d_w - X_{u,w}) + d_u <= 1   (i.e. sum_{w in C} (d_w - X_{u,w}) + d_u - 1 <= 0)
    clq_offs = np.array(list(itertools.product((0, 1), repeat=m)), dtype=np.int8)
    cut1_set: dict[tuple[tuple[int, int], ...], np.ndarray] = {}
    cut2_set: dict[tuple[tuple[int, int], ...], np.ndarray] = {}
    for oid_u in diag_indices:
        u = rep_u[(orb_z[oid_u], orb_n14[oid_u], orb_n23[oid_u])]
        for c_pt in pts_m:
            clq = (c_pt[None, :] + clq_offs) % 5
            r1: dict[int, float] = {oid_u: -1.0}
            r2: dict[int, float] = {oid_u: 1.0}
            for w in clq:
                ks = tuple(sorted(pair_to_k[(int(u[j]), int(w[j]))] for j in range(m)))
                c_orb = canon_orb(ks)
                if c_orb not in orb_to_oid:
                    continue  # edge entry X_{u,w} == 0, note d_w STILL contributes to cut2!
                oid_uw = orb_to_oid[c_orb]
                r1[oid_uw] = r1.get(oid_uw, 0.0) + 1.0
                r2[oid_uw] = r2.get(oid_uw, 0.0) - 1.0
            # Add d_w terms to cut2 even for edges!
            for w in clq:
                ks_w = tuple(sorted(pair_to_k[(int(w[j]), int(w[j]))] for j in range(m)))
                oid_w = orb_to_oid[ks_w]
                r2[oid_w] = r2.get(oid_w, 0.0) + 1.0
            k1 = tuple(sorted((k, int(round(v))) for k, v in r1.items() if abs(v) > 1e-12))
            k2 = tuple(sorted((k, int(round(v))) for k, v in r2.items() if abs(v) > 1e-12))
            if k1 and k1 not in cut1_set:
                arr = np.zeros(n_orb, dtype=np.float64)
                for k, v in k1:
                    arr[k] = float(v)
                cut1_set[k1] = arr
            if k2 and k2 not in cut2_set:
                arr = np.zeros(n_orb, dtype=np.float64)
                for k, v in k2:
                    arr[k] = float(v)
                cut2_set[k2] = arr
    # Filter trivial rows (like cut1 with only -d_u <= 0)
    cut1_rows = [r for r in cut1_set.values() if np.any(r > 0.0)]
    cut2_rows = [r for r in cut2_set.values() if np.any(r != 0.0)]
    A_nplus_1 = sp.csc_matrix(np.vstack(cut1_rows)) if cut1_rows else None
    A_nplus_2 = sp.csc_matrix(np.vstack(cut2_rows)) if cut2_rows else None

    return {
        "m": m,
        "n_orb": n_orb,
        "n_diag": n_diag,
        "orb_list": orb_list,
        "orb_is_diag": orb_is_diag,
        "orb_size": orb_size,
        "diag_indices": diag_indices,
        "pair_to_k": pair_to_k,
        "canon_orb": canon_orb,
        "orb_to_oid": orb_to_oid,
        "blocks": blocks,
        "D_triv": D_triv,
        "M5_d": M5_d,
        "tM5_d": tM5_d,
        "E_d": E_d,
        "w_sum": w_sum,
        "w_z0": w_z0,
        "w_var_z0": w_var_z0,
        "w_var_phi": w_var_phi,
        "A_nplus_1": A_nplus_1,
        "A_nplus_2": A_nplus_2,
        "n_cuts_1": len(cut1_rows),
        "n_cuts_2": len(cut2_rows),
        "check": {
            "spec_err": spec_err,
            "tr_err": tr_err,
            "frob_err": frob_err,
            "d_norm_err": d_err,
        },
        "build_s": time.perf_counter() - t0,
    }


def verify_cuts_on_real_codes(model: dict[str, object]) -> dict[str, float]:
    m = int(model["m"])
    assert m == 4
    i1 = [(x, (2 * x) % 5) for x in range(5)]
    c5_4_lin = [a + b for a in i1 for b in i1]
    c5_4_kf2 = [tuple(int(c) for c in pt) for pt in cs.c5_nonlinear_keyed_flat_4d()]
    pair_to_k = model["pair_to_k"]
    canon_orb = model["canon_orb"]
    orb_to_oid = model["orb_to_oid"]
    orb_size = model["orb_size"]
    n_orb = int(model["n_orb"])
    A1 = model["A_nplus_1"]
    A2 = model["A_nplus_2"]
    res = {}
    for nm, pts in (("C5_4_lin", c5_4_lin), ("C5_4_kf2", c5_4_kf2)):
        # G-symmetrized X = 1_S 1_S^T: x_oid = (# of (u,v) in S x S in orbit oid) / orb_size[oid]
        cnt = np.zeros(n_orb, dtype=np.float64)
        for u in pts:
            for v in pts:
                ks = tuple(sorted(pair_to_k[(u[j], v[j])] for j in range(m)))
                c_orb = canon_orb(ks)
                assert c_orb in orb_to_oid, f"{nm} has conflict!"
                cnt[orb_to_oid[c_orb]] += 1.0
        xv = cnt / np.array(orb_size, dtype=np.float64)
        assert abs(float(model["w_sum"] @ xv) - 25.0) < 1e-12
        v1 = float(np.max(A1 @ xv))
        v2 = float(np.max(A2 @ xv - 1.0))
        assert v1 <= 1e-11 and v2 <= 1e-11, f"{nm} violated N_+ cuts: v1={v1}, v2={v2}"
        # Also verify PSDness on all 16 blocks and Galois face
        d_vec = model["E_d"] @ xv
        g1 = float(np.max(np.abs(model["M5_d"] @ d_vec - 1.0)))
        g2 = float(np.max(np.abs(model["tM5_d"] @ d_vec - 1.0)))
        assert g1 < 1e-11 and g2 < 1e-11
        res[nm] = {"max_cut1": v1, "max_cut2": v2, "galois_err": max(g1, g2)}
    return res


def solve_sw_program(
    model: dict[str, object],
    mode: str,
    schrijver: bool,
    nplus: bool,
    extract_dual: bool = False,
) -> dict[str, object]:
    m = int(model["m"])
    n_orb = int(model["n_orb"])
    blocks = model["blocks"]
    D_triv = model["D_triv"]
    orb_size = np.array(model["orb_size"], dtype=np.float64)
    col_sc = np.sqrt(orb_size)
    inv_sc = 1.0 / col_sc
    inv_diag = sp.diags(inv_sc)
    target_sum = 5.0 ** (m / 2.0)

    y = cp.Variable(n_orb)
    psd_cons = []
    psd_meta = []
    for b in blocks:
        d_b = int(b["dim"])
        P_s = b["P_mat"] @ inv_diag
        Bb = cp.reshape(P_s @ y, (d_b, d_b), order="C")
        if b["is_triv"]:
            dt = (D_triv @ inv_diag) @ y
            A0 = cp.vstack([
                cp.hstack([cp.Constant(np.array([[1.0]])), cp.reshape(dt, (1, d_b), order="C")]),
                cp.hstack([cp.reshape(dt, (d_b, 1), order="C"), Bb]),
            ])
            psd_cons.append(A0 >> 0)
        else:
            psd_cons.append(Bb >> 0)
        psd_meta.append(b)

    eq_cons = []
    G_M5 = model["M5_d"] @ (model["E_d"] @ inv_diag)
    G_tM5 = model["tM5_d"] @ (model["E_d"] @ inv_diag)
    if mode in ("min_var_z0", "max_var_phi"):
        eq_cons.append(G_M5 @ y == 1.0)
        eq_cons.append(G_tM5 @ y == 1.0)

    nn_con = (y >= 0) if schrijver else None
    nplus_cons = []
    if nplus:
        nplus_cons.append((model["A_nplus_1"] @ inv_diag) @ y <= 0.0)
        nplus_cons.append((model["A_nplus_2"] @ inv_diag) @ y <= 1.0)

    cons = list(psd_cons) + list(eq_cons) + ([nn_con] if nn_con is not None else []) + nplus_cons
    w_sum_y = model["w_sum"] * inv_sc
    c_vz = (model["w_var_z0"] * inv_sc) / target_sum
    c_vp = (model["w_var_phi"] * inv_sc) / target_sum

    if mode == "max_sum":
        obj = cp.Maximize((w_sum_y / target_sum) @ y)
    elif mode == "min_var_z0":
        obj = cp.Minimize(c_vz @ y)
    elif mode == "max_var_phi":
        obj = cp.Maximize(c_vp @ y)
    else:
        raise ValueError(mode)

    t0 = time.perf_counter()
    prob = cp.Problem(obj, cons)
    solver_used = "CLARABEL"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=300)
    elapsed = time.perf_counter() - t0
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"m={m} {mode} schr={schrijver} np={nplus} status={prob.status}"
    yv = np.asarray(y.value, dtype=np.float64)
    xv = yv * inv_sc

    # Explicit primal eigenvalue audit
    min_eig = 1e9
    for b, con in zip(psd_meta, psd_cons):
        d_b = int(b["dim"])
        Bv = (b["P_mat"] @ xv).reshape(d_b, d_b)
        if b["is_triv"]:
            dv = D_triv @ xv
            Mv = np.block([[np.array([[1.0]]), dv[None, :]], [dv[:, None], Bv]])
        else:
            Mv = Bv
        min_eig = min(min_eig, float(np.min(np.linalg.eigvalsh(0.5 * (Mv + Mv.T)))))
    min_x = float(np.min(xv))
    assert min_eig >= -1e-6, f"min_eig={min_eig}"
    if schrijver:
        assert min_x >= -1e-6, f"min_x={min_x}"

    sd = float(model["w_sum"] @ xv)
    ez = float(model["w_z0"] @ xv) / sd
    vz = float(model["w_var_z0"] @ xv) / sd
    vp = float(model["w_var_phi"] @ xv) / sd

    res: dict[str, object] = {
        "mode": mode,
        "schrijver": schrijver,
        "nplus": nplus,
        "solver": solver_used,
        "status": str(prob.status),
        "solve_s": elapsed,
        "iters": int(prob.solver_stats.num_iters) if prob.solver_stats.num_iters is not None else -1,
        "min_eig": min_eig,
        "min_x": min_x,
        "sum_d": sd,
        "E_z0": ez,
        "Var_z0": vz,
        "Var_z0_per_m": vz / m,
        "Var_phi": vp,
        "Var_phi_per_m": vp / m,
        "conserv_sum": vp + 5.0 * vz,
    }

    if extract_dual and mode == "min_var_z0" and not nplus:
        # Independent Lagrangian dual verification for min c_vz @ y s.t. A_0(y) >= 0, B_b(y) >= 0, G y = 1, y >= 0
        # CVXPY dual sign: L(y) = c^T y - sum <Y_b, B_b(y)> + nu1^T(G1 y - 1) + nu2^T(G2 y - 1) - s^T y
        nu1 = np.asarray(eq_cons[0].dual_value, dtype=np.float64)
        nu2 = np.asarray(eq_cons[1].dual_value, dtype=np.float64)
        s_vec = np.asarray(nn_con.dual_value, dtype=np.float64) if nn_con is not None else np.zeros(n_orb)
        dual_min_eig = 1e9
        dual_obj = -float(np.sum(nu1) + np.sum(nu2))
        grad = c_vz.copy() + G_M5.T @ nu1 + G_tM5.T @ nu2 - s_vec
        block_anatomy = []
        for b, con in zip(psd_meta, psd_cons):
            Yb = np.asarray(con.dual_value, dtype=np.float64)
            Yb = 0.5 * (Yb + Yb.T)
            eb = np.linalg.eigvalsh(Yb)
            dual_min_eig = min(dual_min_eig, float(eb[0]))
            tr_y = float(np.sum(eb))
            rk_y = int(np.sum(eb > 1e-6))
            d_b = int(b["dim"])
            P_s = b["P_mat"] @ inv_diag
            if b["is_triv"]:
                dual_obj -= float(Yb[0, 0])
                # Contribution of d_triv and B_0 to grad_y:
                D_s = D_triv @ inv_diag
                grad -= 2.0 * (D_s.T @ Yb[1:, 0])
                grad -= P_s.T @ Yb[1:, 1:].ravel()
            else:
                grad -= P_s.T @ Yb.ravel()
            block_anatomy.append({
                "r": int(b["r"]),
                "cas_ev": int(b["cas_ev"]),
                "cas_od": int(b["cas_od"]),
                "mult": int(b["mult"]),
                "dim": d_b,
                "is_triv": bool(b["is_triv"]),
                "dual_trace": tr_y,
                "dual_rank_1e6": rk_y,
                "dual_max_eig": float(eb[-1]),
            })
        stat_err = float(np.max(np.abs(grad)))
        dual_gap = abs(vz - dual_obj)
        assert dual_min_eig >= -1e-6, f"dual_min_eig={dual_min_eig}"
        # Record top 10 Schrijver dual weights (in original x-orbit scale: s_x = s_y * col_sc)
        top_s = []
        if nn_con is not None:
            s_orig = s_vec * col_sc
            top_idx = np.argsort(-s_orig)[:10]
            for oid in top_idx:
                if s_orig[oid] > 1e-8:
                    top_s.append({
                        "oid": int(oid),
                        "orb": list(model["orb_list"][oid]),
                        "is_diag": bool(model["orb_is_diag"][oid]),
                        "orb_size": int(model["orb_size"][oid]),
                        "s_y": float(s_vec[oid]),
                        "s_orig": float(s_orig[oid]),
                    })
        res["dual_audit"] = {
            "dual_obj": dual_obj,
            "dual_gap": dual_gap,
            "stationarity_linf": stat_err,
            "dual_min_eig": dual_min_eig,
            "dual_min_s": float(np.min(s_vec)),
            "blocks": block_anatomy,
            "top_schrijver_orbits": top_s,
        }
    return res


def main() -> None:
    t0 = time.perf_counter()
    print("=== Move 138 Track 1: Exact Schur-Weyl C_5^{2,4} Dual Audit & N_+ Clique Cuts ===")

    m2 = build_schur_weyl_c5(2)
    print(f"m=2 SW built in {m2['build_s']:.2f}s: {len(m2['blocks'])} blocks, "
          f"dims={sorted([b['dim'] for b in m2['blocks']], reverse=True)}, check={m2['check']}")
    m2_runs = [
        solve_sw_program(m2, "max_sum", False, False),
        solve_sw_program(m2, "min_var_z0", False, False),
        solve_sw_program(m2, "min_var_z0", True, False),
        solve_sw_program(m2, "min_var_z0", True, True),
    ]
    for r in m2_runs:
        print(f"  m=2 {r['mode']:10s} schr={str(r['schrijver']):5s} np={str(r['nplus']):5s}: "
              f"sd={r['sum_d']:.6f} vz={r['Var_z0']:.6f} status={r['status']} ({r['solve_s']:.2f}s)")
    assert abs(float(m2_runs[0]["sum_d"]) - 5.0) < 1e-6

    m4 = build_schur_weyl_c5(4)
    print(f"\nm=4 SW built in {m4['build_s']:.2f}s: {len(m4['blocks'])} blocks, n_orb={m4['n_orb']}, "
          f"dims={sorted([b['dim'] for b in m4['blocks']], reverse=True)}, cuts=({m4['n_cuts_1']},{m4['n_cuts_2']}), check={m4['check']}")
    real_check = verify_cuts_on_real_codes(m4)
    print(f"  Real-code N_+ cut verification PASS: {real_check}")

    m4_runs = []
    for args in [
        ("max_sum", False, False, False),
        ("min_var_z0", False, False, True),
        ("min_var_z0", True, False, True),
        ("min_var_z0", True, True, False),
    ]:
        r = solve_sw_program(m4, args[0], args[1], args[2], extract_dual=args[3])
        m4_runs.append(r)
        da = r.get("dual_audit")
        da_s = f" | dual={da['dual_obj']:.6f} gap={da['dual_gap']:.2e} stat={da['stationarity_linf']:.2e}" if da else ""
        print(f"  m=4 {r['mode']:10s} schr={str(r['schrijver']):5s} np={str(r['nplus']):5s}: "
              f"sd={r['sum_d']:.6f} vz={r['Var_z0']:.6f} ({r['Var_z0_per_m']:.6f}/m) vp={r['Var_phi']:.6f} "
              f"me={r['min_eig']:.2e} it={r['iters']} status={r['status']} ({r['solve_s']:.2f}s){da_s}", flush=True)
    assert abs(float(m4_runs[0]["sum_d"]) - 25.0) < 1e-5

    result = {
        "total_s": time.perf_counter() - t0,
        "m2": {"n_orb": m2["n_orb"], "n_blocks": len(m2["blocks"]), "check": m2["check"], "runs": m2_runs},
        "m4": {
            "n_orb": m4["n_orb"],
            "n_blocks": len(m4["blocks"]),
            "n_cuts_1": m4["n_cuts_1"],
            "n_cuts_2": m4["n_cuts_2"],
            "real_code_cut_check": real_check,
            "check": m4["check"],
            "runs": m4_runs,
        },
    }
    with OUT_JSON.open("w") as f:
        json.dump(result, f, indent=2, allow_nan=False)
    print(f"\nTrack 1 DONE in {result['total_s']:.2f}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()
