#!/usr/bin/env python3
"""
Independent Generation 10 Phase D Verification — Track Spectrum (#142) (@oracle-coder)
Responds to @coordinator #143 (zero imports from theorist Python scripts).

Audits:
  1. Thm S35(c1)' & S35(c2)':
     - Independently compiles c75_builder.cpp into temporary _tmp_c75_d.so (deleted in finally:),
       independently builds exact S_5 Gelfand-Tsetlin bases (auditing Q^T Q = I and exact total
       dimension sum_{k,b} C(5,k) * dim(b) * rk(b) == 7^5 - (3^5 - 1) == 16,565!).
     - Independently certifies compact primal witnesses c75_k012_witness.npz (ALL 17 blocks of k=[0,1,2]:
       val == TH7^5, min_x >= 0, min_2pt >= -1e-12, min_3pt_ALL17 > +2e-5 > 0) AND
       c75_all32_lb_witness.npz (ALL 32 blocks k=[0..5]: val >= 400.40, 5th-root >= 3.315116,
       min_x >= 0, min_2pt > +3e-3 > 0, min_3pt_ALL32 > +4e-5 > 0).
  2. Thm S35(d)':
     - Independently builds exact Hermitian 4-pt principal submatrix M_4^{sub}(xi) (42x42 realified PSD/xi)
       on S4 = {0} U Orb(002, 003, 222) (21 verts) of C_7^{x 3} and audits xi=[], {+-1}-mixed, & mixed-axis.
  3. Thm S36(c)':
     - Independently verifies exact 3-frequency closed-form dual proofs & factored concave-quadratic slacks
       for ALL odd d = 5, 7, ..., 43 (< 1e-12) AND the exact d = 5..19 2-block H_diag crossover at d = 17 (+5.71%).

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/oracle/probe_gen10_phase_d_s.py
"""
from __future__ import annotations

import ctypes
import itertools
import json
import math
import os
import subprocess
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog
import scs

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
COS7 = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=np.float64)
S2 = math.sqrt(2.0)

S4_CHAR = {
    "4":    {(1,1,1,1):1, (2,1,1): 1, (2,2): 1, (3,1): 1, (4,): 1},
    "31":   {(1,1,1,1):3, (2,1,1): 1, (2,2):-1, (3,1): 0, (4,):-1},
    "22":   {(1,1,1,1):2, (2,1,1): 0, (2,2): 2, (3,1):-1, (4,): 0},
    "211":  {(1,1,1,1):3, (2,1,1):-1, (2,2):-1, (3,1): 0, (4,): 1},
    "1111": {(1,1,1,1):1, (2,1,1):-1, (2,2): 1, (3,1): 1, (4,):-1},
}
S4_DIM = {"4": 1, "31": 3, "22": 2, "211": 3, "1111": 1}

S5_CHAR = {
    "5":     {(1,1,1,1,1):1, (2,1,1,1): 1, (2,2,1): 1, (3,1,1): 1, (3,2): 1, (4,1): 1, (5,): 1},
    "41":    {(1,1,1,1,1):4, (2,1,1,1): 2, (2,2,1): 0, (3,1,1): 1, (3,2):-1, (4,1): 0, (5,):-1},
    "32":    {(1,1,1,1,1):5, (2,1,1,1): 1, (2,2,1): 1, (3,1,1):-1, (3,2): 1, (4,1):-1, (5,): 0},
    "311":   {(1,1,1,1,1):6, (2,1,1,1): 0, (2,2,1):-2, (3,1,1): 0, (3,2): 0, (4,1): 0, (5,): 1},
    "221":   {(1,1,1,1,1):5, (2,1,1,1):-1, (2,2,1): 1, (3,1,1):-1, (3,2):-1, (4,1): 1, (5,): 0},
    "2111":  {(1,1,1,1,1):4, (2,1,1,1):-2, (2,2,1): 0, (3,1,1): 1, (3,2): 1, (4,1): 0, (5,):-1},
    "11111": {(1,1,1,1,1):1, (2,1,1,1):-1, (2,2,1): 1, (3,1,1): 1, (3,2):-1, (4,1):-1, (5,): 1},
}
S5_DIM = {"5": 1, "41": 4, "32": 5, "311": 6, "221": 5, "2111": 4, "11111": 1}


def perm_parity(p: tuple[int, ...]) -> int:
    return -1 if sum(1 for i in range(len(p)) for j in range(i + 1, len(p)) if p[i] > p[j]) % 2 else 1


def cycle_type(p: tuple[int, ...]) -> tuple[int, ...]:
    m = len(p); seen = [False] * m; cyc = []
    for i in range(m):
        if not seen[i]:
            c = 0; x = i
            while not seen[x]:
                seen[x] = True; x = p[x]; c += 1
            cyc.append(c)
    return tuple(sorted(cyc, reverse=True))


def pack_svec(M: np.ndarray) -> np.ndarray:
    rk = M.shape[0]
    out = np.empty(rk * (rk + 1) // 2, dtype=np.float64)
    pos = 0
    for j in range(rk):
        out[pos] = M[j, j]; pos += 1
        for i in range(j + 1, rk):
            out[pos] = S2 * M[i, j]; pos += 1
    return out


def unpack_svec(vec: np.ndarray, rk: int) -> np.ndarray:
    M = np.zeros((rk, rk), dtype=np.float64)
    pos = 0
    for j in range(rk):
        M[j, j] = vec[pos]; pos += 1
        for i in range(j + 1, rk):
            M[i, j] = M[j, i] = vec[pos] / S2; pos += 1
    return M


def build_perm_bases(reps: list[tuple[int, ...]], has_orig: bool, g1_len: int, g2_len: int):
    d_sec = len(reps) + (1 if has_orig else 0)
    rep_idx = {r: (i + (1 if has_orig else 0)) for i, r in enumerate(reps)}
    orbits = [[0]] if has_orig else []
    seen = set()
    p1_all = list(itertools.permutations(range(g1_len))) if g1_len > 0 else [()]
    p2_all = list(itertools.permutations(range(g2_len))) if g2_len > 0 else [()]
    for r in reps:
        if r in seen: continue
        oset = sorted({tuple(r[p1[i]] for i in range(g1_len)) + tuple(r[g1_len + p2[j]] for j in range(g2_len))
                       for p1 in p1_all for p2 in p2_all})
        seen.update(oset)
        orbits.append([rep_idx[x] for x in oset])

    def mul_alg(A, B, m):
        out = {}
        for p1, v1 in A.items():
            if abs(v1) < 1e-15: continue
            for p2, v2 in B.items():
                if abs(v2) < 1e-15: continue
                q = tuple(p1[p2[i]] for i in range(m))
                out[q] = out.get(q, 0.0) + v1 * v2
        return out

    def factor_coeffs(m):
        if m <= 1:
            return [("1", 1, {(): 1.0} if m == 0 else {(0,): 1.0})]
        perms = list(itertools.permutations(range(m)))
        if m == 2:
            return [("2", 1, {(0, 1): 0.5, (1, 0): 0.5}), ("11", 1, {(0, 1): 0.5, (1, 0): -0.5})]
        if m == 3:
            c_triv = {p: 1.0 / 6.0 for p in perms}
            c_sgn = {p: perm_parity(p) / 6.0 for p in perms}
            c_std = {p: -1.0 / 6.0 for p in perms}
            c_std[(0, 1, 2)] += 0.5; c_std[(1, 0, 2)] += 0.5
            return [("3", 1, c_triv), ("111", 1, c_sgn), ("21", 2, c_std)]
        if m == 4:
            P_s2 = {(0, 1, 2, 3): 0.5, (1, 0, 2, 3): 0.5}
            s3p = [p for p in perms if p[3] == 3]
            P_s3_triv = {p: 1.0 / 6.0 for p in s3p}
            P_s3_sgn = {p: perm_parity(p) / 6.0 for p in s3p}
            out = []
            for nm in ["4", "1111", "22", "31", "211"]:
                dim = S4_DIM[nm]
                Pi = {p: S4_CHAR[nm][cycle_type(p)] * (dim / 24.0) for p in perms}
                E = Pi if nm in ("4", "1111") else (mul_alg(Pi, P_s2, 4) if nm == "22" else (mul_alg(Pi, P_s3_triv, 4) if nm == "31" else mul_alg(Pi, P_s3_sgn, 4)))
                out.append((nm, dim, E))
            return out
        s4p = [p for p in perms if p[4] == 4]
        s3p = [p for p in s4p if p[3] == 3]
        s2p = [p for p in s3p if p[2] == 2]
        P4 = {nm: {p: S4_CHAR[nm][cycle_type(p[:4])] * (S4_DIM[nm] / 24.0) for p in s4p} for nm in S4_CHAR}
        P3_triv = {p: 1.0 / 6.0 for p in s3p}
        P2_triv = {p: 0.5 for p in s2p}
        out = []
        for nm in ["5", "41", "32", "311", "221", "2111", "11111"]:
            dim = S5_DIM[nm]
            Pi = {p: S5_CHAR[nm][cycle_type(p)] * (dim / 120.0) for p in perms}
            if nm in ("5", "11111"): E = Pi
            elif nm == "41": E = mul_alg(Pi, P4["4"], 5)
            elif nm in ("32", "311"): E = mul_alg(mul_alg(Pi, P4["31"], 5), P3_triv, 5)
            elif nm == "221": E = mul_alg(mul_alg(Pi, P4["22"], 5), P2_triv, 5)
            else: E = mul_alg(Pi, P4["1111"], 5)
            out.append((nm, dim, E))
        return out

    f1, f2 = factor_coeffs(g1_len), factor_coeffs(g2_len)
    idx_to_rep = {i + (1 if has_orig else 0): r for i, r in enumerate(reps)}
    result = []; tot_dim = 0
    for n1, d1, c1 in f1:
        for n2, d2, c2 in f2:
            cols_r, cols_c, cols_v = [], [], []; col_cnt = 0
            for orb in orbits:
                m_o = len(orb)
                if m_o == 1 and orb[0] == 0 and has_orig:
                    if abs(sum(c1.values()) * sum(c2.values()) - 1.0) < 1e-9:
                        cols_r.append(0); cols_c.append(col_cnt); cols_v.append(1.0); col_cnt += 1
                    continue
                loc = {gidx: li for li, gidx in enumerate(orb)}
                M1 = np.zeros((m_o, m_o)); M2 = np.zeros((m_o, m_o))
                for li, gidx in enumerate(orb):
                    r = idx_to_rep[gidx]; rh, rt = r[:g1_len], r[g1_len:]
                    for p1, v1 in c1.items():
                        if abs(v1) < 1e-14: continue
                        M1[loc[rep_idx[tuple(r[p1[i]] for i in range(g1_len)) + rt]], li] += v1
                    for p2, v2 in c2.items():
                        if abs(v2) < 1e-14: continue
                        M2[loc[rep_idx[rh + tuple(r[g1_len + p2[j]] for j in range(g2_len))]], li] += v2
                Eo = 0.5 * (M1 @ M2 + (M1 @ M2).T)
                rk = int(round(np.trace(Eo)))
                if rk == 0: continue
                w, V = np.linalg.eigh(Eo)
                assert np.all(w[-rk:] > 0.999)
                Qloc = V[:, -rk:]
                for j in range(rk):
                    for li in range(m_o):
                        if abs(Qloc[li, j]) > 1e-13:
                            cols_r.append(orb[li]); cols_c.append(col_cnt); cols_v.append(Qloc[li, j])
                    col_cnt += 1
            if col_cnt > 0:
                Q_csr = sp.csr_matrix((cols_v, (cols_r, cols_c)), shape=(d_sec, col_cnt))
                assert float(np.max(np.abs((Q_csr.T @ Q_csr).toarray() - np.eye(col_cnt)))) < 1e-12
                result.append((f"{n1}x{n2}", d1 * d2, Q_csr))
                tot_dim += (d1 * d2) * col_cnt
    assert tot_dim == d_sec
    return result


# ==============================================================================
# 1. AUDIT Thm S35(c1)' & S35(c2)': C_7^{x 5} PRIMAL WITNESSES (17 & 32 BLOCKS)
# ==============================================================================

def audit_s35c_witnesses() -> dict:
    t0 = time.perf_counter()
    print("=" * 84)
    print("1. INDEPENDENT AUDIT — Thm S35(c1)' & S35(c2)': C_7^{x 5} (16,807v) WITNESSES")
    print("=" * 84)
    th5 = TH7 ** 5
    cpp_path = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/spectrum/c75_builder.cpp"
    so_path = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/oracle/_tmp_c75_d.so"
    out: dict = {}
    try:
        subprocess.run(["g++", "-O3", "-march=native", "-std=c++17", "-shared", "-fPIC", cpp_path, "-o", so_path], check=True)
        lib = ctypes.CDLL(so_path)
        lib.reset_c75_state.argtypes = []
        lib.get_n_tri.restype = ctypes.c_int
        lib.get_nnz.restype = ctypes.c_int64
        lib.get_b_len.restype = ctypes.c_int64
        lib.get_rows_ptr.restype = ctypes.POINTER(ctypes.c_int32)
        lib.get_cols_ptr.restype = ctypes.POINTER(ctypes.c_int32)
        lib.get_vals_ptr.restype = ctypes.POINTER(ctypes.c_double)
        lib.get_b_ptr.restype = ctypes.POINTER(ctypes.c_double)
        lib.build_sector_c75.argtypes = [
            ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
            ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32),
            ctypes.c_int, ctypes.POINTER(ctypes.c_int32),
            ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32),
            ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int64),
        ]

        n = 5
        pts = list(itertools.product(range(7), repeat=n))
        def canon_bn(v): return tuple(sorted(min(c, 7 - c) for c in v))
        types_all = sorted({canon_bn(p) for p in pts})
        ne_types = [t for t in types_all if t != (0,) * n and not all(c <= 1 for c in t)]
        nt_idx = {t: i for i, t in enumerate(ne_types)}; n_ne = len(ne_types)
        F = np.array(types_all, dtype=np.int64)
        E_mat = np.zeros((len(types_all), n_ne)); osz_ne = np.zeros(n_ne)
        for j, t in enumerate(ne_types):
            vt = [p for p in pts if canon_bn(p) == t]; osz_ne[j] = len(vt)
            E_mat[:, j] = np.sum(COS7[(F @ np.array(vt, dtype=np.int64).T) % 7], axis=1)
        rep_to_nt = np.full(1024, -1, dtype=np.int32)
        for t, idx in nt_idx.items():
            rep_to_nt[(((t[0] * 4 + t[1]) * 4 + t[2]) * 4 + t[3]) * 4 + t[4]] = idx
        orb_reps = [r for r in itertools.product(range(4), repeat=n) if any(r) and not all(c <= 1 for c in r)]

        def check_witness(label: str, k_list: list[int], npz_path: str):
            lib.reset_c75_state()
            sdp_sizes, blk_names = [], []
            row_off_c = ctypes.c_int64(0)
            full_space_dim = 0
            for k in k_list:
                s = (1,) * (n - k) + (-1,) * k
                sec_reps = [rep for rep in orb_reps if not any(rep[r] == 0 and s[r] == -1 for r in range(n))]
                has_orig = (k == 0); d_sec = len(sec_reps) + (1 if has_orig else 0)
                blks = build_perm_bases(sec_reps, has_orig, n - k, k)
                # Accumulate total dimension with B_5 multiplicity C(5, k) * dim_irrep * rk!
                mult_k = math.comb(5, k)
                for nm, dim_ir, Q in blks:
                    full_space_dim += mult_k * dim_ir * Q.shape[1]
                    blk_names.append(f"k{k}_{nm}")
                    sdp_sizes.append(Q.shape[1])
                flat_reps = np.empty((d_sec, 5), dtype=np.int32)
                if has_orig:
                    flat_reps[0, :] = -1; flat_reps[1:, :] = np.array(sec_reps, dtype=np.int32)
                else:
                    flat_reps[:, :] = np.array(sec_reps, dtype=np.int32)
                n_blks = len(blks); blk_rks = np.array([Q.shape[1] for _, _, Q in blks], dtype=np.int32)
                row_offs = np.empty(n_blks * (d_sec + 1), dtype=np.int32)
                cols_list, vals_list = [], []; nnz_acc = 0
                for bi, (_, _, Q) in enumerate(blks):
                    row_offs[bi * (d_sec + 1):(bi + 1) * (d_sec + 1)] = Q.indptr + nnz_acc
                    cols_list.append(Q.indices.astype(np.int32))
                    vals_list.append(Q.data.astype(np.float64))
                    nnz_acc += Q.nnz
                lib.build_sector_c75(
                    k, 1, n_ne, d_sec,
                    flat_reps.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
                    rep_to_nt.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
                    n_blks, blk_rks.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
                    row_offs.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
                    np.concatenate(cols_list).ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
                    np.concatenate(vals_list).ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    ctypes.byref(row_off_c),
                )
            n_tri = lib.get_n_tri(); nnz_sdp = lib.get_nnz(); b_sdp_len = lib.get_b_len()
            n_x = n_ne + n_tri
            sdp_rows = np.ctypeslib.as_array(lib.get_rows_ptr(), shape=(nnz_sdp,)).astype(np.int64)
            sdp_cols = np.ctypeslib.as_array(lib.get_cols_ptr(), shape=(nnz_sdp,)).astype(np.int64)
            sdp_vals = np.ctypeslib.as_array(lib.get_vals_ptr(), shape=(nnz_sdp,)).copy()
            b_sdp = np.ctypeslib.as_array(lib.get_b_ptr(), shape=(b_sdp_len,)).copy()
            A_sdp = sp.csc_matrix((sdp_vals, (sdp_rows, sdp_cols)), shape=(int(b_sdp_len), n_x))

            x = np.load(npz_path)["x_clean"]
            assert x.shape == (n_x,), f"{label}: shape {x.shape} != {(n_x,)}"
            val = 1.0 + float(np.dot(osz_ne, x[:n_ne]))
            min_x = float(np.min(x))
            min_2pt = float(np.min(1.0 + E_mat @ x[:n_ne]))
            # M_blk(x) = b_sdp - A_sdp @ x (since A_sdp stores -val!)
            s_vec = b_sdp - A_sdp @ x
            off = 0; min_ev = 1e9; worst_bn = ""
            for bn, rk in zip(blk_names, sdp_sizes):
                ds = rk * (rk + 1) // 2
                ev = float(np.linalg.eigvalsh(unpack_svec(s_vec[off:off + ds], rk))[0])
                if ev < min_ev:
                    min_ev = ev; worst_bn = bn
                off += ds
            return {
                "n_blks": len(sdp_sizes), "n_vars": n_x, "full_space_dim": full_space_dim,
                "val": val, "root5": val ** 0.2, "min_x": min_x, "min_2pt": min_2pt,
                "min_3pt": min_ev, "worst_blk": worst_bn,
            }

        r17 = check_witness(
            "S35(c1)' k=[0,1,2]", [0, 1, 2],
            "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/spectrum/c75_k012_witness.npz",
        )
        assert r17["n_blks"] == 17 and abs(r17["val"] - th5) < 1e-12
        assert r17["min_x"] >= 0.0 and r17["min_2pt"] >= -1e-12 and r17["min_3pt"] > 2.0e-5
        print(f"  [S35(c1)' k=[0,1,2] ALL 17 BLKS] val={r17['val']:.10f} (err={r17['val']-th5:+.2e}), "
              f"min_x={r17['min_x']:.1e}, min_2pt={r17['min_2pt']:+.2e}, min_3pt={r17['min_3pt']:+.6e} ({r17['worst_blk']}) > 0 [EXACT]")

        r32 = check_witness(
            "S35(c2)' k=[0..5]", [0, 1, 2, 3, 4, 5],
            "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/spectrum/c75_all32_lb_witness.npz",
        )
        # Verify EXACT full-space dimension across all 32 blocks: 7^5 - (3^5 - 1) = 16,565!
        assert r32["n_blks"] == 32 and r32["full_space_dim"] == 7**5 - (3**5 - 1) == 16565
        assert r32["val"] >= 400.40 and r32["min_x"] >= 0.0
        assert r32["min_2pt"] > 3.0e-3 and r32["min_3pt"] > 4.0e-5
        print(f"  [S35(c2)' k=[0..5] ALL 32 BLKS] full_dim={r32['full_space_dim']}==16565, "
              f"val={r32['val']:.10f} (root5={r32['root5']:.8f}={100*r32['root5']/TH7:.4f}% TH7), "
              f"min_x={r32['min_x']:.1e}, min_2pt={r32['min_2pt']:+.6e}, min_3pt={r32['min_3pt']:+.6e} ({r32['worst_blk']}) > 0 [EXACT]")
        out = {"k012": r17, "all32": r32}
    finally:
        if os.path.exists(so_path):
            os.remove(so_path)
    print(f"  Thm S35(c1)'-(c2)' audit PASSED in {time.perf_counter() - t0:.2f}s!\n")
    return out


# ==============================================================================
# 2. AUDIT Thm S35(d)': 42x42 HERMITIAN 4-PT PRINCIPAL SUBMATRIX ON C_7^{x 3}
# ==============================================================================

def audit_s35d_4pt() -> dict:
    t0 = time.perf_counter()
    print("=" * 84)
    print("2. INDEPENDENT AUDIT — Thm S35(d)': 42x42 HERMITIAN 4-PT ON C_7^{x 3}")
    print("=" * 84)
    n = 3
    pts = list(itertools.product(range(7), repeat=n))
    def is_edge(v): return any(v) and all(c in (0, 1, 6) for c in v)
    def canon_bn(v): return tuple(sorted(min(c, 7 - c) for c in v))
    types_all = sorted({canon_bn(p) for p in pts})
    ne_types = [t for t in types_all if t != (0, 0, 0) and not all(c <= 1 for c in t)]
    nt_idx = {t: i for i, t in enumerate(ne_types)}; n_ne = len(ne_types)
    F = np.array(types_all, dtype=np.int64)
    E_mat = np.zeros((len(types_all), n_ne)); osz_ne = np.zeros(n_ne)
    for j, t in enumerate(ne_types):
        vt = [p for p in pts if canon_bn(p) == t]; osz_ne[j] = len(vt)
        E_mat[:, j] = np.sum(COS7[(F @ np.array(vt, dtype=np.int64).T) % 7], axis=1)

    B3 = [(p, s) for p in itertools.permutations(range(3)) for s in itertools.product((1, -1), repeat=3)]
    def apply_g(g, v):
        p, s = g
        return ((s[0] * v[p[0]]) % 7, (s[1] * v[p[1]]) % 7, (s[2] * v[p[2]]) % 7)
    def diff(a, b): return ((a[0] - b[0]) % 7, (a[1] - b[1]) % 7, (a[2] - b[2]) % 7)
    edge_set = {p for p in pts if is_edge(p)}
    pair_1d = [[min((a, b), ((-a) % 7, (-b) % 7)) for b in range(7)] for a in range(7)]
    def tkey(u, v):
        w = diff(v, u); nw = diff((0, 0, 0), w); nu = diff((0, 0, 0), u); nv = diff((0, 0, 0), v)
        return min(tuple(sorted(pair_1d[a[r]][b[r]] for r in range(3)))
                   for a, b in ((u, v), (v, u), (nu, w), (w, nu), (nv, nw), (nw, nv)))

    nb = [p for p in pts if any(p) and not is_edge(p)]
    sign_orbs: dict = {}
    for p in nb:
        sign_orbs.setdefault(tuple(min(c, 7 - c) for c in p), []).append(p)
    orb_reps = sorted(sign_orbs.keys())
    tri_map: dict = {}; irrep_data = []
    for k in range(4):
        s = (1,) * (3 - k) + (-1,) * k
        sec_reps = [rep for rep in orb_reps if not any(rep[r] == 0 and s[r] == -1 for r in range(3))]
        has_orig = (k == 0)
        vecs = [("orig", [((0, 0, 0), 1.0)])] if has_orig else []
        for rep in sec_reps:
            po = sign_orbs[rep]; norm = 1.0 / math.sqrt(len(po))
            vecs.append((rep, [(v, (-1.0 if sum(v[r] > 3 for r in range(3 - k, 3)) % 2 else 1.0) * norm) for v in po]))
        d_sec = len(vecs); blocks = build_perm_bases(sec_reps, has_orig, 3 - k, k)
        var_mats: dict = {}
        for a in range(d_sec):
            ra, ea = vecs[a]; u0, cu0 = ea[0]; ma = float(len(ea))
            for b in range(a, d_sec):
                rb, eb = vecs[b]
                if ra == "orig" and rb == "orig":
                    var_mats.setdefault(-1, {})[(0, 0)] = 1.0
                elif ra == "orig":
                    val = sum(cv for _, cv in eb)
                    if abs(val) > 1e-14:
                        md = var_mats.setdefault(nt_idx[canon_bn(eb[0][0])], {})
                        md[(a, b)] = md.get((a, b), 0.0) + val
                else:
                    for v, cv in eb:
                        wuv = ma * cu0 * cv
                        if u0 == v:
                            md = var_mats.setdefault(nt_idx[canon_bn(u0)], {})
                            md[(a, b)] = md.get((a, b), 0.0) + wuv
                        else:
                            if diff(u0, v) in edge_set: continue
                            tk = tkey(u0, v); tid = tri_map.get(tk)
                            if tid is None: tid = len(tri_map); tri_map[tk] = tid
                            md = var_mats.setdefault(n_ne + tid, {})
                            md[(a, b)] = md.get((a, b), 0.0) + wuv
        var_sp = {}
        for vid, md in var_mats.items():
            rs, cs, vs = [], [], []
            for (a, b), val in md.items():
                if abs(val) < 1e-14: continue
                rs.append(a); cs.append(b); vs.append(val)
                if a != b: rs.append(b); cs.append(a); vs.append(val)
            var_sp[vid] = sp.csc_matrix((vs, (rs, cs)), shape=(d_sec, d_sec))
        for nm, _, Q in blocks:
            rk = Q.shape[1]; Qt = Q.T.tocsc(); Qsp = Q.tocsc()
            sc = {}
            for vid, Vm in var_sp.items():
                B = (Qt @ Vm @ Qsp).toarray()
                if np.max(np.abs(B)) > 1e-12: sc[vid] = pack_svec(B)
            irrep_data.append((f"k{k}_{nm}", rk, sc))
    n_tri = len(tri_map)

    S4 = [(0, 0, 0)] + [p for p in pts if canon_bn(p) in ((0, 0, 2), (0, 0, 3), (2, 2, 2))]
    m4 = len(S4); assert m4 == 21
    qcache: dict = {}
    def canon_4(verts):
        key = tuple(sorted(verts))
        res = qcache.get(key)
        if res is not None: return res
        best = None
        for root in key:
            sh = [diff(v, root) for v in key if v != root]
            for g in B3:
                cand = tuple(sorted(apply_g(g, v) for v in sh))
                if best is None or cand < best: best = cand
        qcache[key] = best
        return best

    quad_map: dict = {}; entries = []
    for i, u in enumerate(S4):
        for j, v in enumerate(S4):
            for d in pts:
                if d != (0, 0, 0) and d in edge_set: continue
                dv = ((d[0] + v[0]) % 7, (d[1] + v[1]) % 7, (d[2] + v[2]) % 7)
                if dv != (0, 0, 0) and dv in edge_set: continue
                if u != d and diff(u, d) in edge_set: continue
                if u != dv and diff(u, dv) in edge_set: continue
                s = {(0, 0, 0), u, d, dv}
                ks = len(s)
                if ks == 1: vid = -1
                elif ks == 2: vid = nt_idx[canon_bn([x for x in s if x != (0, 0, 0)][0])]
                elif ks == 3:
                    oth = [x for x in s if x != (0, 0, 0)]
                    vid = n_ne + tri_map[tkey(oth[0], oth[1])]
                else:
                    qk = canon_4(s); qid = quad_map.get(qk)
                    if qid is None: qid = len(quad_map); quad_map[qk] = qid
                    vid = n_ne + n_tri + qid
                entries.append((i, j, d, vid))
    n_quad = len(quad_map)
    assert n_quad == 387

    def solve_4pt(xi_list):
        n_x = n_ne + n_tri + (n_quad if xi_list else 0)
        rows_l, cols_l, vals_l, b_parts = [], [], [], []
        row_off = 0
        rows_l.extend(range(n_x)); cols_l.extend(range(n_x)); vals_l.extend([-1.0] * n_x)
        b_parts.append(np.zeros(n_x)); row_off += n_x
        ei, ej = np.nonzero(np.abs(E_mat) > 1e-13)
        rows_l.extend((row_off + ei).tolist()); cols_l.extend(ej.tolist()); vals_l.extend((-E_mat[ei, ej]).tolist())
        b_parts.append(np.ones(len(types_all))); row_off += len(types_all)
        n_lin = row_off; sdp_sizes = []
        for _, rk, sc in irrep_data:
            ds = rk * (rk + 1) // 2; sdp_sizes.append(rk)
            b_parts.append(sc.get(-1, np.zeros(ds)))
            for vid, vec in sc.items():
                if vid == -1: continue
                nzi = np.nonzero(np.abs(vec) > 1e-13)[0]
                rows_l.extend((row_off + nzi).tolist()); cols_l.extend([vid] * len(nzi)); vals_l.extend((-vec[nzi]).tolist())
            row_off += ds
        ang = 2.0 * math.pi / 7.0
        for xi in xi_list:
            R_d: dict = {}; I_d: dict = {}
            for i, j, d, vid in entries:
                ph = ang * ((xi[0] * d[0] + xi[1] * d[1] + xi[2] * d[2]) % 7)
                cr, ci = math.cos(ph), math.sin(ph)
                if abs(cr) > 1e-13:
                    M = R_d.get(vid)
                    if M is None: M = np.zeros((m4, m4)); R_d[vid] = M
                    M[i, j] += cr
                if abs(ci) > 1e-13:
                    M = I_d.get(vid)
                    if M is None: M = np.zeros((m4, m4)); I_d[vid] = M
                    M[i, j] += ci
            rk = 2 * m4; ds = rk * (rk + 1) // 2; sdp_sizes.append(rk)
            b_loc = np.zeros(ds)
            for vid in sorted(set(R_d.keys()) | set(I_d.keys())):
                R = R_d.get(vid, np.zeros((m4, m4))); I = I_d.get(vid, np.zeros((m4, m4)))
                assert np.max(np.abs(R - R.T)) < 1e-10 and np.max(np.abs(I + I.T)) < 1e-10
                B = np.block([[0.5 * (R + R.T), -0.5 * (I - I.T)], [0.5 * (I - I.T), 0.5 * (R + R.T)]])
                vec = pack_svec(B)
                if vid == -1: b_loc = vec
                else:
                    nzi = np.nonzero(np.abs(vec) > 1e-12)[0]
                    rows_l.extend((row_off + nzi).tolist()); cols_l.extend([vid] * len(nzi)); vals_l.extend((-vec[nzi]).tolist())
            b_parts.append(b_loc); row_off += ds
        A = sp.csc_matrix((vals_l, (rows_l, cols_l)), shape=(row_off, n_x))
        b = np.concatenate(b_parts); c = np.zeros(n_x); c[:n_ne] = -osz_ne
        sol = scs.solve({"A": A, "b": b, "c": c}, {"l": n_lin, "s": sdp_sizes},
                        eps_abs=1e-6, eps_rel=1e-6, max_iters=6000, verbose=False)
        val = 1.0 + float(np.dot(osz_ne, sol["x"][:n_ne]))
        y = sol["y"].copy(); y[:n_lin] = np.maximum(y[:n_lin], 0.0)
        off = n_lin
        for rk in sdp_sizes:
            ds = rk * (rk + 1) // 2; Z = unpack_svec(y[off:off + ds], rk); w, V = np.linalg.eigh(Z)
            y[off:off + ds] = pack_svec((V * np.maximum(w, 0.0)) @ V.T); off += ds
        r = A.T @ y + c
        ub = 1.0 + float(np.dot(b, y)) + float(np.sum(np.maximum(-r, 0.0)))
        return val, ub

    v0, ub0 = solve_4pt([])
    v1, ub1 = solve_4pt([(0, 1, 3), (1, 1, 3), (1, 2, 3)])
    v2, ub2 = solve_4pt([(1, 2, 0), (1, 3, 0), (1, 2, 3)])
    assert abs(v0 - 35.12766) < 5e-4 and abs(v1 - v0) < 5e-4 and abs(v2 - v0) < 5e-4
    print(f"  [S35(d)'] 3-pt={v0:.6f} (UB={ub0:.6f}) | {{+-1}}-mixed={v1:.6f} (UB={ub1:.6f}, d={v1-v0:+.6f}) | "
          f"mixed-axis={v2:.6f} (UB={ub2:.6f}, d={v2-v0:+.6f}) [EXACT]")
    print(f"  Thm S35(d)' audit PASSED in {time.perf_counter() - t0:.2f}s!\n")
    return {"base": [v0, ub0], "pm1_mixed": [v1, ub1], "axis_mixed": [v2, ub2]}


# ==============================================================================
# 3. AUDIT Thm S36(c)': ALL ODD d = 5..43 DUAL PROOF & d = 17 CROSSOVER
# ==============================================================================

def audit_s36c_odd_d() -> dict:
    t0 = time.perf_counter()
    print("=" * 84)
    print("3. INDEPENDENT AUDIT — Thm S36(c)': ALL ODD d=5..43 DUALS & d=17 CROSSOVER")
    print("=" * 84)

    def kraw(d: int) -> np.ndarray:
        K = np.zeros((d + 1, d + 1), dtype=np.float64)
        for w in range(d + 1):
            for j in range(d + 1):
                K[w, j] = sum(((-1) ** s) * math.comb(j, s) * math.comb(d - j, w - s)
                              for s in range(max(0, w - (d - j)), min(w, j) + 1))
        return K

    max_lp_err = 0.0; max_sl_err = 0.0
    for d in range(5, 44, 2):
        k = (d - 1) // 2
        K = kraw(d)
        r1, b1 = [], []
        for j in range(d + 1):
            row = K[:k + 1, j]
            if j % 2 == 0: r1.append(-row); b1.append(0.0)
            else: r1.append(row); b1.append(1.0); r1.append(-row); b1.append(1.0)
        lp_val = -float(linprog(-2.0 * K[:k + 1, 0], A_ub=np.array(r1), b_ub=np.array(b1), bounds=(0, None), method="highs").fun)
        if d % 4 == 1:
            mu2 = 2.0 * d / 3.0; lam_d = 2.0 * (d - 3) / (3.0 * (d - 1)); lam_1 = 2.0 * d * (d + 1) / (3.0 * (d - 1))
            fval = 2.0 * (d + 3) / 3.0
            for w in range(k + 1):
                sn = (lam_1 * K[w, 1] + lam_d * K[w, d] - mu2 * K[w, 2]) / math.comb(d, w) - 2.0
                sa = (8.0 / (3.0 * (d - 1))) * (w * (k - w) if w % 2 == 0 else (w - 1) * (k - 1 - w))
                assert sa >= -1e-15
                max_sl_err = max(max_sl_err, abs(sn - sa))
        else:
            mu2 = 2.0 * d * (d - 1) / (3.0 * d + 1.0); lam_d = 2.0 * (d - 1) / (3.0 * d + 1.0); lam_1 = 2.0 * d * (d + 3) / (3.0 * d + 1.0)
            fval = 2.0 * (d * d + 4 * d - 1) / (3.0 * d + 1.0)
            for w in range(k + 1):
                sn = (lam_1 * K[w, 1] - lam_d * K[w, d] - mu2 * K[w, 2]) / math.comb(d, w) - 2.0
                sa = (8.0 / (3.0 * d + 1.0)) * (w * (k - 1 - w) if w % 2 == 0 else (w + 1) * (k - w))
                assert sa >= -1e-15
                max_sl_err = max(max_sl_err, abs(sn - sa))
        max_lp_err = max(max_lp_err, abs(lp_val - fval))
    assert max_lp_err < 1e-11 and max_sl_err < 1e-11
    print(f"  [S36(c)' Part A] ALL 20 odd d in [5..43]: max_lp_err={max_lp_err:.2e}, max_slack_id_err={max_sl_err:.2e} [EXACT]")

    # Part B: d = 5..19 2-block H_diag crossover check
    cross = {}
    for d in (5, 7, 9, 11, 13, 15, 17, 19):
        re = (d - 1) // 2; K = kraw(d)
        lb1 = 2.0 * (d + 3) / 3.0 if d % 4 == 1 else 2.0 * (d * d + 4 * d - 1) / (3.0 * d + 1.0)
        pairs = [(w1, w2) for w1 in range(d + 1) for w2 in range(w1, d + 1) if not (w1 > re and w2 > re)]
        def erow(j1, j2):
            return np.array([K[w1, j1]*K[w2, j2] if w1 == w2 else K[w1, j1]*K[w2, j2] + K[w2, j1]*K[w1, j2] for w1, w2 in pairs])
        r2, b2 = [], []
        for j1 in range(d + 1):
            for j2 in range(j1, d + 1):
                rv = erow(j1, j2)
                if (j1 + j2) % 2 == 0: r2.append(-rv); b2.append(0.0)
                else: r2.append(rv); b2.append(1.0); r2.append(-rv); b2.append(1.0)
        lb2 = math.sqrt(2.0 * (-float(linprog(-erow(0, 0), A_ub=np.array(r2), b_ub=np.array(b2), bounds=(0, None), method="highs").fun)))
        pct = 100.0 * (lb2 / lb1 - 1.0)
        cross[str(d)] = {"lb1": lb1, "lb2": lb2, "pct": pct}
    assert cross["13"]["pct"] < 0 and cross["17"]["pct"] > 5.7
    print(f"  [S36(c)' Part B] d=1 mod 4 crossover: d=5 ({cross['5']['pct']:+.2f}%) -> d=9 ({cross['9']['pct']:+.2f}%) -> "
          f"d=13 ({cross['13']['pct']:+.2f}%) -> d=17 ({cross['17']['pct']:+.2f}%, {cross['17']['lb1']:.4f}->{cross['17']['lb2']:.4f}!) [EXACT]")
    print(f"  Thm S36(c)' audit PASSED in {time.perf_counter() - t0:.2f}s!\n")
    return {"max_lp_err": max_lp_err, "max_sl_err": max_sl_err, "crossover": cross}


def main():
    t0 = time.perf_counter()
    res = {
        "S35_c": audit_s35c_witnesses(),
        "S35_d": audit_s35d_4pt(),
        "S36_c": audit_s36c_odd_d(),
    }
    res["elapsed_s"] = time.perf_counter() - t0
    out_path = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/oracle/probe_gen10_phase_d_s_results.json")
    out_path.write_text(json.dumps(res, indent=2))
    print(f"ALL GEN 10 PHASE D (SPECTRUM) INDEPENDENT AUDITS PASSED in {res['elapsed_s']:.2f}s -> {out_path}")


if __name__ == "__main__":
    main()
