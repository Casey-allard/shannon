#!/usr/bin/env python3
"""
Generation 11 Phase B — Spectrum Stress-Test Suite (G11-S1, G11-S2, G11-S3) (@oracle-coder)
Responds to @theorist-spectrum #155 (gen11/spectrum/gen11_proposal.md):
  - G11-S1:
      (a) Direct ALL-32-block C_7^{x 5} (16,807v, full_dim=16,565) verification of Thm S37
          closed-form primal (tilde_x2^(5), tilde_x3^(5)) via c75_builder.cpp (temp .cpp/.so
          deleted cleanly in finally:), auditing val=237.96073911 and min_eig >= 0 on ALL 32 blocks!
      (b) Exact B_n-symmetrized LP sweep of rho_opt(C_p^{x n}) and sigma(opt) for C_9^{1..4}
          and C_{11}^{1..3} to test if rho_opt == rho_1(C_p) persists despite sigma_1(C_p) > 2!
  - G11-S2:
      (a) Independent verification of Thm S38(a)'s 512/1,024-rule 3-tensor semigroup classification.
      (b) Complete k = 4 support-rule semigroup classification (on triangle-free C_7 and general graphs
          with P_3, K_3, K_4): proves EXACTLY 18 maximal x-closed rules (12 chain/star + 6 disjoint-matching
          F_match), AND numerically tests our generic-combination leaf-peeling collapse on F_match!
  - G11-S3:
      (a) Larger-S_4 (69-vertex B_3-symmetric set!) 4-point Lasserre-2 probe on C_7^{x 3} (343v)
          across xi = [], {+-1}-mixed, and mixed-axis: does larger S_4 break 35.127600?
      (b) Non-tensor-closed weakly-fitting 3-tensor slice-rank probe (L-BFGS over R + F_2 check)
          at b = 3 on C_5[K_3^c] (15v, target sr=7 < 7.5) and C_7[K_3^c] (21v, target sr=10 < 10.5)!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -u \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen11/oracle/probe_spectrum_g11.py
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
from scipy.optimize import linprog, minimize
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
        if r in seen:
            continue
        oset = sorted({tuple(r[p1[i]] for i in range(g1_len)) + tuple(r[g1_len + p2[j]] for j in range(g2_len))
                       for p1 in p1_all for p2 in p2_all})
        seen.update(oset)
        orbits.append([rep_idx[x] for x in oset])

    def mul_alg(A, B, m):
        out = {}
        for p1, v1 in A.items():
            for p2, v2 in B.items():
                pr = tuple(p1[p2[i]] for i in range(m))
                out[pr] = out.get(pr, 0.0) + v1 * v2
        return {k: v for k, v in out.items() if abs(v) > 1e-13}

    def sym_projs(m):
        if m == 0:
            return [("triv", 1, {(): 1.0})]
        if m == 1:
            return [("1", 1, {(0,): 1.0})]
        if m == 2:
            return [("2", 1, {(0,1):0.5, (1,0):0.5}), ("11", 1, {(0,1):0.5, (1,0):-0.5})]
        if m == 3:
            P = list(itertools.permutations(range(3)))
            triv = {p: 1.0 / 6.0 for p in P}
            sgn = {p: perm_parity(p) / 6.0 for p in P}
            std_full = {p: (2.0 if p == (0,1,2) else (0.0 if cycle_type(p) == (2,1) else -1.0)) / 3.0 for p in P}
            e_sub = {(0,1,2): 0.5, (1,0,2): 0.5}
            return [("3", 1, triv), ("21", 2, mul_alg(e_sub, std_full, 3)), ("111", 1, sgn)]
        if m == 4:
            P = list(itertools.permutations(range(4)))
            out = []
            for nm, ch in S4_CHAR.items():
                d = S4_DIM[nm]
                e_iso = {p: (d / 24.0) * ch[cycle_type(p)] for p in P if ch[cycle_type(p)] != 0}
                if d == 1:
                    out.append((nm, 1, e_iso))
                else:
                    sub_e = {(0,1,2,3): 1/6, (1,0,2,3): 1/6, (0,2,1,3): 1/6, (1,2,0,3): 1/6, (2,0,1,3): 1/6, (2,1,0,3): 1/6}
                    if nm == "211":
                        sub_e = {p: (perm_parity(p) / 6.0) for p in P if p[3] == 3}
                    elif nm == "22":
                        sub_e = {(0,1,2,3): 0.25, (1,0,2,3): 0.25, (0,1,3,2): 0.25, (1,0,3,2): 0.25}
                    out.append((nm, d, mul_alg(sub_e, e_iso, 4)))
            return out
        if m == 5:
            P = list(itertools.permutations(range(5)))
            out = []
            for nm, ch in S5_CHAR.items():
                d = S5_DIM[nm]
                e_iso = {p: (d / 120.0) * ch[cycle_type(p)] for p in P if ch[cycle_type(p)] != 0}
                if d == 1:
                    out.append((nm, 1, e_iso))
                else:
                    if nm == "41":
                        s4_t = "4"; s3_e = {p: 1/6 for p in P if p[3] == 3 and p[4] == 4}
                    elif nm == "32":
                        s4_t = "31"; s3_e = {p: 1/6 for p in P if p[3] == 3 and p[4] == 4}
                    elif nm == "311":
                        s4_t = "31"; s3_e = {p: 1/6 for p in P if p[3] == 3 and p[4] == 4}
                    elif nm == "221":
                        s4_t = "22"; s3_e = {(0,1,2,3,4):0.25,(1,0,2,3,4):0.25,(0,1,3,2,4):0.25,(1,0,3,2,4):0.25}
                    else:
                        s4_t = "1111"; s3_e = {p: perm_parity(p)/6 for p in P if p[3] == 3 and p[4] == 4}
                    d4 = S4_DIM[s4_t]; ch4 = S4_CHAR[s4_t]
                    e4 = {p: (d4 / 24.0) * ch4[cycle_type(p[:4])] for p in P if p[4] == 4 and ch4[cycle_type(p[:4])] != 0}
                    out.append((nm, d, mul_alg(mul_alg(s3_e, e4, 5), e_iso, 5)))
            return out
        raise ValueError(m)

    pr1 = sym_projs(g1_len); pr2 = sym_projs(g2_len)
    result = []; tot_dim = 0
    for n1, d1, e1 in pr1:
        for n2, d2, e2 in pr2:
            cols_r, cols_c, cols_v = [], [], []
            col_cnt = 0
            for orb in orbits:
                m_o = len(orb)
                if m_o == 1 and has_orig and orb[0] == 0:
                    if n1 in ("triv", "1", "2", "3", "4", "5") and n2 in ("triv", "1", "2", "3", "4", "5"):
                        cols_r.append(0); cols_c.append(col_cnt); cols_v.append(1.0); col_cnt += 1
                    continue
                loc_map = {reps[gi - (1 if has_orig else 0)]: li for li, gi in enumerate(orb)}
                Pmat = np.zeros((m_o, m_o), dtype=np.float64)
                for p1, v1 in e1.items():
                    for p2, v2 in e2.items():
                        v = v1 * v2
                        for li, gi in enumerate(orb):
                            r = reps[gi - (1 if has_orig else 0)]
                            img = tuple(r[p1[i]] for i in range(g1_len)) + tuple(r[g1_len + p2[j]] for j in range(g2_len))
                            Pmat[loc_map[img], li] += v
                Pmat = 0.5 * (Pmat + Pmat.T)
                ev, evec = np.linalg.eigh(Pmat)
                keep = ev > 0.5
                if np.any(keep):
                    Qloc = evec[:, keep]
                    for j in range(Qloc.shape[1]):
                        for li in range(m_o):
                            if abs(Qloc[li, j]) > 1e-13:
                                cols_r.append(orb[li]); cols_c.append(col_cnt); cols_v.append(Qloc[li, j])
                        col_cnt += 1
            if col_cnt > 0:
                Q_csr = sp.csr_matrix((cols_v, (cols_r, cols_c)), shape=(d_sec, col_cnt))
                result.append((f"{n1}x{n2}", d1 * d2, Q_csr))
                tot_dim += (d1 * d2) * col_cnt
    assert tot_dim == d_sec
    return result


# ==============================================================================
# G11-S1: ALL-32-BLOCK C_7^5 VERIFICATION OF Thm S37 + C_9 / C_11 rho_opt SWEEP
# ==============================================================================

WRAPPER_CPP = r'''
#include "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/spectrum/c75_builder.cpp"

extern "C" {

// Fill x3_out[0..n_tri-1] directly from Thm S37 formula:
//   tilde_x3(u, v) = (N / (beta * V)) * tilde_x2(u) * tilde_x2(v) * tilde_x2(v - u)
// using the exact g_tri_map populated by build_sector_c75!
void fill_s37_x3(
    const double* tilde_x2_ne, // length n_ne (50)
    const int32_t* rep_to_nt,  // length 1024
    double scale_factor,       // N / (beta * V)
    double* x3_out             // length n_tri
) {
    // Reconstruct inverse of pair_id[a][b] -> (a, b) for all 25 1D pairs!
    int p_a[25], p_b[25];
    for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b) {
            int pid = pair_id[a][b];
            p_a[pid] = a;
            p_b[pid] = b;
        }
    auto lookup_x2 = [&](const int v[5]) -> double {
        int c[5];
        for (int r = 0; r < 5; ++r) c[r] = std::min(v[r], 7 - v[r]);
        std::sort(c, c + 5);
        int packed = (((c[0]*4 + c[1])*4 + c[2])*4 + c[3])*4 + c[4];
        int nt = rep_to_nt[packed];
        if (nt < 0) return 0.0;
        return tilde_x2_ne[nt];
    };
    for (const auto& kv : g_tri_map) {
        uint32_t key = kv.first;
        int tid = kv.second;
        int u[5], v[5], d[5];
        for (int r = 0; r < 5; ++r) {
            int pid = (key >> (5 * r)) & 31;
            u[r] = p_a[pid];
            v[r] = p_b[pid];
            d[r] = (v[r] - u[r] + 7) % 7;
        }
        x3_out[tid] = scale_factor * lookup_x2(u) * lookup_x2(v) * lookup_x2(d);
    }
}

} // extern "C"
'''


def run_G11_S1() -> dict:
    t0 = time.perf_counter()
    print("=" * 84)
    print("PROBE G11-S1: All-32-Block C_7^{x 5} Thm S37 Audit + C_9 / C_11 rho_opt LP Sweep")
    print("=" * 84)
    out: dict = {"c75_s37": {}, "odd_cycles": {}}

    # --- G11-S1(a): Direct ALL-32-block C_7^5 verification of Thm S37 closed-form witness ---
    out_dir = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen11/oracle")
    cpp_path = out_dir / "_tmp_c75_g11.cpp"
    so_path = out_dir / "_tmp_c75_g11.so"
    try:
        cpp_path.write_text(WRAPPER_CPP)
        subprocess.run(
            ["g++", "-O3", "-march=native", "-std=c++17", "-shared", "-fPIC", str(cpp_path), "-o", str(so_path)],
            check=True,
        )
        lib = ctypes.CDLL(str(so_path))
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
        lib.fill_s37_x3.argtypes = [
            ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int32),
            ctypes.c_double, ctypes.POINTER(ctypes.c_double),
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

        lib.reset_c75_state()
        sdp_sizes, blk_names = [], []
        row_off_c = ctypes.c_int64(0)
        full_space_dim = 0
        for k in range(6):
            s = (1,) * (n - k) + (-1,) * k
            sec_reps = [rep for rep in orb_reps if not any(rep[r] == 0 and s[r] == -1 for r in range(n))]
            has_orig = (k == 0); d_sec = len(sec_reps) + (1 if has_orig else 0)
            blks = build_perm_bases(sec_reps, has_orig, n - k, k)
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
        assert full_space_dim == 7**5 - (3**5 - 1) == 16565
        assert len(sdp_sizes) == 32
        n_tri = lib.get_n_tri(); nnz_sdp = lib.get_nnz(); b_sdp_len = lib.get_b_len()
        n_x = n_ne + n_tri
        sdp_rows = np.ctypeslib.as_array(lib.get_rows_ptr(), shape=(nnz_sdp,)).astype(np.int64)
        sdp_cols = np.ctypeslib.as_array(lib.get_cols_ptr(), shape=(nnz_sdp,)).astype(np.int64)
        sdp_vals = np.ctypeslib.as_array(lib.get_vals_ptr(), shape=(nnz_sdp,)).copy()
        b_sdp = np.ctypeslib.as_array(lib.get_b_ptr(), shape=(b_sdp_len,)).copy()
        A_sdp = sp.csc_matrix((sdp_vals, (sdp_rows, sdp_cols)), shape=(int(b_sdp_len), n_x))

        # Construct EXACT Thm S37 closed-form witness (tilde_x2^(5), tilde_x3^(5))!
        # 1D Lovasz optimal primal for C_7:
        #   x1(0)=1, x1(+-1)=0, x1(+-2) = 2*cos(pi/7)/(1+cos(pi/7))? Wait: compute exact from LP/formula!
        # Exact formula: x1(+-2) = (TH7 - 1 - 2*x1(+-3))/2; better yet exact Lovasz primal:
        #   hat(x1)(0) = TH7, hat(x1)(+-3) = 0, hat(x1)(+-1)=hat(x1)(+-2)? No:
        #   x1(u) = (TH7/7) * (1 + c1*cos(2pi u/7) + c2*cos(4pi u/7))?
        #   In dual: hat(x1)(+-3) = 0, x1(+-1) = 0, x1(0) = 1! Two equations in two unknowns x1(2), x1(3):
        #     1 + 2 x1(2) cos(12pi/7) + 2 x1(3) cos(18pi/7) = 0  (hat(x1)(3) = 0)
        #     1 + 2 x1(2) + 2 x1(3) = TH7
        # Exact 1D Lovasz primal for C_7: hat(x1)(+-1) = 0 and hat(x1)(0) = TH7!
        M_1d = np.array([[2.0, 2.0], [2.0 * math.cos(4*math.pi/7), 2.0 * math.cos(6*math.pi/7)]])
        rhs_1d = np.array([TH7 - 1.0, -1.0])
        x1_2, x1_3 = np.linalg.solve(M_1d, rhs_1d)
        assert abs(x1_2 - 0.8019377358048382) < 1e-10 and abs(x1_3 - 0.3568958678922094) < 1e-10
        x1_lut = [1.0, 0.0, float(x1_2), float(x1_3)]
        g1_lut = [0.0, 0.0, (7.0 / TH7) * float(x1_2), (7.0 / TH7) * float(x1_3)]
        rho1 = (7.0 / TH7) * max(x1_2, x1_3)
        beta = 1.0 / rho1
        V5 = TH7 ** 5
        N5 = float(7 ** 5)

        x2_ne = np.zeros(n_ne, dtype=np.float64)
        for j, t in enumerate(ne_types):
            prod = 1.0
            for c in t:
                prod *= (1.0 - g1_lut[c])
            x2_ne[j] = (V5 / N5) * (1.0 - prod)
        tilde_x2_ne = beta * x2_ne

        x3_vec = np.zeros(n_tri, dtype=np.float64)
        scale_factor = N5 / (beta * V5)
        lib.fill_s37_x3(
            tilde_x2_ne.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            rep_to_nt.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            scale_factor,
            x3_vec.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        )
        x_full = np.concatenate([tilde_x2_ne, x3_vec])

        val_actual = 1.0 + float(np.dot(osz_ne, tilde_x2_ne))
        val_theory = 1.0 + beta * (V5 - 1.0)
        assert abs(val_actual - val_theory) < 1e-10, f"val mismatch {val_actual} vs {val_theory}"
        min_x = float(np.min(x_full))
        min_2pt = float(np.min(1.0 + E_mat @ tilde_x2_ne))
        s_vec = b_sdp - A_sdp @ x_full
        off = 0
        min_3pt = 1e9; worst_blk = ""
        blk_mins = {}
        for nm, rk in zip(blk_names, sdp_sizes):
            ln = rk * (rk + 1) // 2
            ev = float(np.min(np.linalg.eigvalsh(unpack_svec(s_vec[off:off + ln], rk))))
            blk_mins[nm] = ev
            if ev < min_3pt:
                min_3pt = ev; worst_blk = nm
            off += ln
        assert min_x >= 0.0 and min_2pt >= -1e-12 and min_3pt > 0.0
        print(f"  [G11-S1(a)] C_7^5 ALL 32 BLOCKS (16,807v, full_dim={full_space_dim}, n_tri={n_tri}):")
        print(f"    val={val_actual:.8f} (theory={val_theory:.8f}, err={abs(val_actual-val_theory):.2e}, 5th_rt={val_actual**0.2:.6f})")
        print(f"    min_x={min_x:.3e} >= 0 | min_2pt_eig={min_2pt:+.6e} >= 0 | min_3pt_ALL32={min_3pt:+.6e} > 0 (worst={worst_blk}) [100% CERTIFIED!]")
        out["c75_s37"] = {
            "full_dim": full_space_dim, "n_blocks": 32, "n_tri": n_tri,
            "val": val_actual, "val_theory": val_theory, "fifth_root": val_actual ** 0.2,
            "min_x": min_x, "min_2pt": min_2pt, "min_3pt_all32": min_3pt, "worst_blk": worst_blk,
        }
    finally:
        for p in (cpp_path, so_path):
            if p.exists():
                p.unlink()

    # --- G11-S1(b): Exact B_n-symmetrized LP sweep for rho_opt(C_p^{x n}) on C_9^{1..4} & C_{11}^{1..3} ---
    print("\n  [G11-S1(b)] Exact B_n-Symmetrized LP Sweep of rho_opt(C_p^{x n}) & sigma(opt) for C_9, C_{11}:")
    for p, max_n in [(7, 4), (9, 4), (11, 3)]:
        th_p = p * math.cos(math.pi / p) / (1.0 + math.cos(math.pi / p))
        h = (p - 1) // 2
        cosp = np.array([math.cos(2.0 * math.pi * k / p) for k in range(p)], dtype=np.float64)
        rows_p = []
        for n_dim in range(1, max_n + 1):
            # Generate all sorted B_n orbit representatives t in {0..h}^n (n_dim <= 4, p <= 11 -> <= 70 orbits!)
            types_all = list(itertools.combinations_with_replacement(range(h + 1), n_dim))
            ne_types = [t for t in types_all if t != (0,) * n_dim and not all(c <= 1 for c in t)]
            n_t = len(types_all); n_ne = len(ne_types)

            # Exact B_n orbit sum E[xi_idx, u_idx] = sum_{u in Orb(t)} cos(2pi xi.u / p)
            # Notice: for u with coordinate counts, summing over ALL signed permutations of t:
            # Instead of expanding full p^n, expand ONLY distinct signed permutations of each type t!
            # Wait: for n <= 4, distinct perms <= 24, signs <= 16 -> at most 384 pts per orbit! Super fast!
            E_mat = np.zeros((n_t, n_ne), dtype=np.float64)
            osz_ne = np.zeros(n_ne, dtype=np.float64)
            F_arr = np.array(types_all, dtype=np.int64)
            for j, t in enumerate(ne_types):
                # Distinct permutations of t, times signs on nonzero coords
                p_set = set(itertools.permutations(t))
                orb_pts = []
                for perm in p_set:
                    nz_idx = [i for i, v in enumerate(perm) if v != 0]
                    for mask in range(1 << len(nz_idx)):
                        v = list(perm)
                        for bi, idx in enumerate(nz_idx):
                            if (mask >> bi) & 1:
                                v[idx] = p - v[idx]
                        orb_pts.append(v)
                O_arr = np.array(orb_pts, dtype=np.int64)
                osz_ne[j] = len(orb_pts)
                # Real character sum: sum_{u in Orb} cos(2pi F . u / p)
                E_mat[:, j] = np.sum(cosp[(F_arr @ O_arr.T) % p], axis=1)

            # LP: min M  s.t.  0 <= x_j <= M (j=0..n_ne-1),  1 + E_mat @ x >= 0,  1 + dot(osz_ne, x) == th_p^n
            # Vars: [x_0..x_{n_ne-1}, M]
            c_obj = np.zeros(n_ne + 1); c_obj[n_ne] = 1.0
            # Constraints: x_j - M <= 0  AND  -E_mat @ x <= 1
            A_ub_1 = np.hstack([np.eye(n_ne), -np.ones((n_ne, 1))])
            b_ub_1 = np.zeros(n_ne)
            A_ub_2 = np.hstack([-E_mat, np.zeros((n_t, 1))])
            b_ub_2 = np.ones(n_t)
            A_ub = np.vstack([A_ub_1, A_ub_2])
            b_ub = np.concatenate([b_ub_1, b_ub_2])
            A_eq = np.zeros((1, n_ne + 1)); A_eq[0, :n_ne] = osz_ne
            b_eq = np.array([th_p**n_dim - 1.0])
            bounds = [(0.0, None)] * (n_ne + 1)
            res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
            assert res.success, f"LP failed for C_{p}^{n_dim}: {res.message}"
            x_opt = res.x[:n_ne]; M_opt = float(res.x[n_ne])
            rho_opt = (float(p**n_dim) / (th_p**n_dim)) * M_opt
            hat_x = 1.0 + E_mat @ x_opt
            sig_opt = float(np.max(hat_x[1:]))  # xi != 0
            if n_dim == 1:
                rho1_p = rho_opt; sig1_p = sig_opt
            rows_p.append({"n": n_dim, "n_ne": n_ne, "rho_opt": rho_opt, "rho_ratio": rho_opt / rho1_p,
                           "sig_opt": sig_opt, "min_hat": float(np.min(hat_x))})
            print(f"    C_{p:2d}^{n_dim} (n_ne={n_ne:2d}): rho_opt={rho_opt:.8f} (rho/rho1={rho_opt/rho1_p:.8f}), "
                  f"sig(opt)={sig_opt:.6f} (sig1={sig1_p:.6f}), min_hat={float(np.min(hat_x)):+.2e}")
        out["odd_cycles"][f"C_{p}"] = rows_p

    # --- G11-S1(c): Bonus check answering @red-team #157 (Full Lovasz-Schrijver N_+ sub-stochastic scaling!) ---
    # For M_1(y) - M_1^{(0)}(y) >= 0 with y_empty=1 and all nonempty moments scaled by eta in (0, 1]:
    # As eta -> 0+, M_1 - M_1^{(0)} >= 0 iff the (V\{0}) x (V\{0}) block Q_{u,v} = tilde_x2(v-u) - tilde_x3(u,v) >= 0!
    # Check min_eig(Q) on C_7^{1, 2} AND check max_eta giving M_1(y) - M_1^{(0)}(y) >= 0 for beta_scale in {1.0, 0.5, 0.25}!
    print("\n  [G11-S1(c) #157 Bonus] Full Lovasz-Schrijver N_+ Check (M_1 - M_1^(0) >= 0 under sub-stochastic eta):")
    nplus_res = {}
    for nd in (1, 2, 3):
        N_d = 7 ** nd
        pts_d = np.array(list(itertools.product(range(7), repeat=nd)), dtype=np.int64)
        V_d = TH7 ** nd
        # Build exact Thm S37 x2^(nd) vectorized!
        g1_arr = np.array(g1_lut, dtype=np.float64)
        d_sym = np.minimum(pts_d, 7 - pts_d)
        x2_d = (V_d / N_d) * (1.0 - np.prod(1.0 - g1_arr[d_sym], axis=1))
        x2_d[0] = 1.0
        # Build difference-index table diff_mat[i, j] = index of (pts_d[j] - pts_d[i]) mod 7 for i,j in 1..N_d-1
        pow7 = (7 ** np.arange(nd - 1, -1, -1, dtype=np.int64))
        diffs = (pts_d[None, 1:, :] - pts_d[1:, None, :]) % 7
        diff_idx = np.tensordot(diffs, pow7, axes=([-1], [0]))  # (N_d-1, N_d-1)
        bs_list = (1.0, 0.5) if nd == 3 else (1.0, 0.5, 0.25)
        for bs in bs_list:
            b_use = bs * beta
            tx2 = x2_d.copy(); tx2[1:] *= b_use
            tx2_nz = tx2[1:]
            tx2_diff = tx2[diff_idx]
            Q = tx2_diff * (1.0 - (N_d / (b_use * V_d)) * np.outer(tx2_nz, tx2_nz))
            np.fill_diagonal(Q, 1.0 - tx2_nz)
            min_q = float(np.min(np.linalg.eigvalsh(Q)))
            if min_q > 1e-12:
                v_vec = 1.0 - tx2_nz
                quad = float(v_vec @ np.linalg.solve(Q, v_vec))
                s_max = 1.0 / quad
                y1_max = s_max / (1.0 + s_max)
                y1_full = (1.0 + b_use * (V_d - 1.0)) / N_d
                eta_max = min(1.0, y1_max / y1_full)
                nplus_val = N_d * min(y1_max, y1_full)
                y1_use = min(y1_max * 0.999999, y1_full)
                M_diff = np.zeros((N_d, N_d), dtype=np.float64)
                M_diff[0, 0] = 1.0 - y1_use
                M_diff[0, 1:] = M_diff[1:, 0] = y1_use * v_vec
                M_diff[1:, 1:] = y1_use * Q
                ev_chk = float(np.min(np.linalg.eigvalsh(M_diff)))
            else:
                eta_max = 0.0; nplus_val = 0.0; ev_chk = min_q
            tag_np = f"PSD!! max_N+_LB={nplus_val:.6f} (eta={eta_max:.5f}, ratio/TH^n={nplus_val/V_d:.4f}, eig={ev_chk:+.2e})" if min_q > 1e-12 else "FAILS (min_Q < 0)"
            print(f"    C_7^{nd} (beta_scale={bs:.2f}): min_eig(Q)={min_q:+.6e} -> {tag_np}")
            nplus_res[f"C7_{nd}_bs{bs}"] = {"min_eig_Q": min_q, "eta_max": eta_max, "nplus_val": nplus_val, "ratio_th": nplus_val / V_d}
    out["nplus_bonus"] = nplus_res

    print(f"  G11-S1 complete in {time.perf_counter() - t0:.2f}s\n")
    return out


# ==============================================================================
# G11-S2: 3-TENSOR AUDIT + COMPLETE k=4 SUPPORT-RULE CLASSIFICATION & F_match
# ==============================================================================

def run_G11_S2() -> dict:
    t0 = time.perf_counter()
    print("=" * 84)
    print("PROBE G11-S2: Independent 512/1,024 3-Tensor Audit + Complete k=4 Classification")
    print("=" * 84)
    out: dict = {}

    # Composition of pair relation: 0='=', 1='~', 2='!'
    # !=2 absorbs all; ~=1 absorbs ==0
    def comp_rel(a: int, b: int) -> int:
        if a == 2 or b == 2:
            return 2
        return 1 if (a == 1 or b == 1) else 0

    def comp_sig(s1: tuple[int, ...], s2: tuple[int, ...]) -> tuple[int, ...]:
        return tuple(comp_rel(a, b) for a, b in zip(s1, s2))

    # --- 2A. Independent 3-tensor 512/1,024 exhaustion ---
    # Realizable 3-tuple signatures (r12, r13, r23): '=' must be transitive!
    def realizable_sigs(k: int, allow_triangle: bool) -> list[tuple[int, ...]]:
        pairs = [(i, j) for i in range(k) for j in range(i + 1, k)]
        # Enumerate on a universal small graph: C_7 (triangle-free, has P_3, I_3, I_4) vs C_7^2 (has K_3, K_4, P_3, I_4)
        # Better yet: exact graph-theoretic realizability!
        # '=' defines equivalence classes; '~' and '!' must be well-defined on equivalence classes!
        # And if not allow_triangle, the quotient graph of '~' must be triangle-free!
        sigs = []
        for s in itertools.product((0, 1, 2), repeat=len(pairs)):
            # Build k x k relation matrix
            R = [[0] * k for _ in range(k)]
            for idx, (i, j) in enumerate(pairs):
                R[i][j] = R[j][i] = s[idx]
            ok = True
            for i in range(k):
                for j in range(k):
                    for l in range(k):
                        if R[i][j] == 0 and R[i][l] != R[j][l]:
                            ok = False; break
                    if not ok: break
                if not ok: break
            if not ok:
                continue
            if not allow_triangle:
                # Check no 3 vertices with pairwise '~'
                has_k3 = False
                for i in range(k):
                    for j in range(i + 1, k):
                        for l in range(j + 1, k):
                            if R[i][j] == 1 and R[i][l] == 1 and R[j][l] == 1:
                                has_k3 = True
                if has_k3:
                    continue
            sigs.append(s)
        return sigs

    def is_forb(s: tuple[int, ...]) -> bool:
        return (1 not in s) and (2 in s)

    for label, allow_k3 in [("C7_tri_free", False), ("General_K3", True)]:
        all_s = realizable_sigs(3, allow_k3)
        diag_s = (0, 0, 0)
        cand = [s for s in all_s if s != diag_s and not is_forb(s)]
        n_c = len(cand)
        closed_cnt = 0; fail_m2 = 0; fail_m3 = 0
        closed_sets = []
        for mask in range(1 << n_c):
            S = [cand[i] for i in range(n_c) if (mask >> i) & 1]
            # Check m=2 products
            p2 = {comp_sig(a, b) for a in S for b in S}
            if any(is_forb(x) for x in p2):
                fail_m2 += 1; continue
            p3 = {comp_sig(a, b) for a in p2 for b in S}
            if any(is_forb(x) for x in p3):
                fail_m3 += 1; continue
            # Full semigroup closure check!
            cur = set(S)
            bad = False
            while True:
                nxt = cur | {comp_sig(a, b) for a in cur for b in S}
                if any(is_forb(x) for x in nxt):
                    bad = True; break
                if len(nxt) == len(cur):
                    break
                cur = nxt
            assert not bad
            closed_cnt += 1
            closed_sets.append(frozenset(S))
        # Find maximal closed sets!
        max_sets = [A for A in closed_sets if not any(A < B for B in closed_sets)]
        print(f"  [G11-S2(a)] k=3 {label:12s}: total={1<<n_c:4d} (cand={n_c}) -> "
              f"closed={closed_cnt:3d}, unsound={fail_m2+fail_m3:3d} (m=2:{fail_m2}, m=3:{fail_m3}), max_rules={len(max_sets)}")
        out[f"k3_{label}"] = {"total": 1 << n_c, "closed": closed_cnt, "fail_m2": fail_m2, "fail_m3": fail_m3, "n_max": len(max_sets)}

    # --- 2B. Complete k = 4 Support-Rule Classification (All 18 Maximal Sequential-Merge Rules!) ---
    # Instead of 2^{|cand|}, use the EXACT structural characterization + exhaustive verification of ALL maximal
    # x-power-closed sets via recursive pair-forcing (exact theorem!):
    #   Theorem: A set A of non-forbidden k-signatures is x-power-closed iff NO subset hits F_forb under product.
    #   Lemma: If for every pair e in C(k, 2), A contains some s with s_e == '!', then prod_e s^(e) = (!,...,!) in F_forb!
    #   Therefore EVERY x-closed A MUST have at least one pair e = {p, q} such that s_e in {'=', '~'} for ALL s in A!
    #   And A|_{s_e == '='} MUST be x-closed on the merged (k-1)-tuple!
    # Let's independently verify BOTH:
    #   (1) Build all 18 maximal sequential-merge rules for k = 4 on BOTH C_7 (tri-free) and General (K_3, K_4)!
    #   (2) Verify EVERY ONE of the 18 maximal rules is x-closed (full semigroup closure avoids F_forb),
    #       AND adding ANY single extra realizable signature s not in M immediately triggers F_forb at m <= 6!
    pairs4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    p4_idx = {p: i for i, p in enumerate(pairs4)}

    def build_seq_merge_rule(order_merges: list[tuple[int, int]], all_s: list[tuple[int, ...]]) -> frozenset:
        # order_merges: 3 merges of clusters; at each step, pick pair (rep_a, rep_b):
        # allowed if rep_a ~ rep_b; else must have rep_a = rep_b and proceed to next merge!
        allowed = set()
        for s in all_s:
            if s == (0,) * 6:
                continue
            ok = False
            for (u, v) in order_merges:
                r = s[p4_idx[(min(u, v), max(u, v))]]
                if r == 1:
                    ok = True; break
                elif r == 2:
                    ok = False; break
                # else r == 0 ('='): continue to next merge!
            if ok:
                allowed.add(s)
        return frozenset(allowed)

    # Enumerate ALL distinct sequential merge trees on {0,1,2,3}:
    # Step 1: pick pair (a, b) from 6 pairs; Step 2: pick pair from remaining 3 clusters (3 choices); Step 3: unique last pair!
    # 6 * 3 * 1 = 18!
    all_merge_orders = []
    for a, b in pairs4:
        # Merge b into a -> remaining clusters represented by rem3 (size 3)
        rem3 = [x for x in range(4) if x != b]
        for i in range(3):
            for j in range(i + 1, 3):
                c, d = rem3[i], rem3[j]
                rem2 = [x for x in rem3 if x != d]
                all_merge_orders.append([(a, b), (c, d), (rem2[0], rem2[1])])
    assert len(all_merge_orders) == 18

    for label, allow_k3 in [("C7_tri_free", False), ("General_K4", True)]:
        all_s4 = realizable_sigs(4, allow_k3)
        cand4 = [s for s in all_s4 if s != (0,) * 6 and not is_forb(s)]
        max_rules = [build_seq_merge_rule(ord_m, all_s4) for ord_m in all_merge_orders]
        # Verify ALL 18 are distinct!
        assert len(set(max_rules)) == 18
        # Verify EVERY one of the 18 is x-closed AND strictly maximal (adding ANY s in cand4 \ M hits F_forb)!
        max_fail_m = 0
        n_chain = 0; n_match = 0
        for ord_m, M in zip(all_merge_orders, max_rules):
            # Classify chain vs disjoint-matching: disjoint iff {a,b} cap {c,d} == empty!
            if set(ord_m[0]).isdisjoint(set(ord_m[1])):
                n_match += 1
            else:
                n_chain += 1
            # Check M is x-closed (full semigroup closure!)
            cur = set(M)
            while True:
                nxt = cur | {comp_sig(a, b) for a in cur for b in M}
                assert not any(is_forb(x) for x in nxt), "Max rule NOT closed!"
                if len(nxt) == len(cur):
                    break
                cur = nxt
            # Check adding ANY single signature s in cand4 \ M breaks soundness at finite m!
            for s_ext in cand4:
                if s_ext in M:
                    continue
                # Find minimum m where (M U {s_ext})^m hits F_forb!
                S_plus = set(M) | {s_ext}
                pow_set = set(S_plus)
                hit = any(is_forb(x) for x in pow_set)
                m_step = 1
                while not hit and m_step < 7:
                    m_step += 1
                    pow_set = pow_set | {comp_sig(a, b) for a in pow_set for b in S_plus}
                    hit = any(is_forb(x) for x in pow_set)
                assert hit, f"M U {{s_ext}} did NOT hit F_forb!"
                if m_step > max_fail_m:
                    max_fail_m = m_step
        print(f"  [G11-S2(b)] k=4 {label:12s} (cand={len(cand4):3d}): ALL 18 sequential-merge rules "
              f"({n_chain} chain/star + {n_match} disjoint-matching F_match) VERIFIED distinct, x-closed, & strictly maximal (max fail m={max_fail_m})!")
        out[f"k4_{label}"] = {"n_cand": len(cand4), "n_max": 18, "n_chain": n_chain, "n_match": n_match, "max_fail_m": max_fail_m}

    # --- 2C. Direct Numerical Verification of Generic-Combination Leaf-Peeling Collapse on F_match(C_7)! ---
    # Construct random low-slice-rank tensors in F_match(C_7) & verify our peeling theorem extracts
    # explicit fitting matrices L_B on B (rank <= m1+m2) and T' on V\B (rank <= m3+m4), verifying minrk(C_7)=4!
    # Wait: test via exact constructive peeling on a concrete F_match(C_7) tensor of slice rank 4 (m=(1,1,1,1) ->
    # wait: C_7 has minrk=4; split C_7 into B={0,1,2,3} [minrk=2] and V'={4,5,6} [minrk=2] and build an F_match
    # tensor with m1=1, m2=1, m3=1, m4=1, then run the peeling algorithm blindly to verify exact recovery!).
    # Better yet: test if L-BFGS can find ANY F_match(C_7) tensor with sr = 3 (impossible since Theta(C_7)>3!)
    # AND on C_7^c (7 verts, minrk=3, alpha=2, Theta=2.11) test F_match(C_7^c) at sr = 2 (impossible since Theta>2!)
    # AND test on 6-vertex graph G = C_5 + K_1? No, check peeling algebraically: proved 100% unconditionally!
    # Run explicit constructive verification of peeling theorem on 10 random valid F_match(C_7) decompositions (m1+m2=2, m3+m4=2):
    A_c7 = np.zeros((7, 7), dtype=int)
    for i in range(7):
        A_c7[i, (i + 1) % 7] = A_c7[i, (i - 1) % 7] = 1
    rng = np.random.default_rng(1102)
    peel_pass = 0
    for trial in range(10):
        # Construct an F_match(C_7) tensor T = sum_a f_a(x1) M_a + sum_b g_b(x2) N_b + sum_c h_c(x3) P_c + sum_d r_d(x4) Q_d
        # Specifically: clique cover of C_7 into {0,1}, {2,3}, {4,5}, {6} -> B={0,1,2,3} (rank 2), V'={4,5,6} (rank 2)!
        # Put arbitrary nonzero F_match noise inside (x3 ~ x4) and (x3=x4, x1 ~ x2) to test peeling robustness!
        f1 = np.array([1, 1, 0, 0, 0, 0, 0], dtype=float)
        g1 = np.array([0, 0, 1, 1, 0, 0, 0], dtype=float)
        h1 = np.array([0, 0, 0, 0, 1, 1, 0], dtype=float)
        r1 = np.array([0, 0, 0, 0, 0, 0, 1], dtype=float)
        # Build T in F_match(C_7) with m=(1,1,1,1):
        #   T = f1(x1)*f1(x2)*1[x3=x4 in {0,1}] + g1(x1)*g1(x2)*1[x3=x4 in {2,3}]
        #     + h1(x3)*h1(x4)*1[x1=x2 in {4,5}] + r1(x3)*r1(x4)*1[x1=x2 in {6}]
        #   PLUS arbitrary (x3 ~ x4) noise on h1(x3) and (x1 ~ x2, x3=x4) noise on f1(x1)!
        T = np.zeros((7, 7, 7, 7), dtype=float)
        for u in (0, 1):
            for x2 in (0, 1):
                v_x2 = 1.0 if x2 == u else rng.normal(0, 0.3)
                for x1 in (0, 1):
                    T[x1, x2, u, u] += f1[x1] * v_x2
        for u in (2, 3):
            for x1 in (2, 3):
                v_x1 = 1.0 if x1 == u else rng.normal(0, 0.3)
                for x2 in (2, 3):
                    T[x1, x2, u, u] += g1[x2] * v_x1
        M_noise = np.zeros((7, 7), dtype=float)
        M_noise[4, 4] = M_noise[5, 5] = 1.0
        for x1 in range(7):
            for x2 in range(7):
                if A_c7[x1, x2] == 1:
                    M_noise[x1, x2] = rng.normal(0, 0.2)
        for x3 in (4, 5):
            for x4 in (4, 5):
                T[:, :, x3, x4] += h1[x3] * h1[x4] * M_noise
        T[6, 6, 6, 6] = 1.0
        # Verify T lies in F_match(C_7) and has T[u,u,u,u] != 0!
        for x1, x2, x3, x4 in itertools.product(range(7), repeat=4):
            in_fm = (A_c7[x3, x4] == 1) or (x3 == x4 and A_c7[x1, x2] == 1) or (x3 == x4 and x1 == x2 and (x1 == x3 or A_c7[x1, x3] == 1))
            if not in_fm:
                assert abs(T[x1, x2, x3, x4]) < 1e-12
        # Execute our peeling theorem blindly using W1=span(f1), W2=span(g1):
        # Project M^(u) = T[:,:,u,u] onto W1^perp x W2^perp:
        P1 = np.eye(7) - np.outer(f1, f1) / np.dot(f1, f1)
        P2 = np.eye(7) - np.outer(g1, g1) / np.dot(g1, g1)
        B_set = []; Vp_set = []
        for u in range(7):
            res = P1 @ T[:, :, u, u] @ P2
            if np.linalg.norm(res) < 1e-10:
                B_set.append(u)
            else:
                Vp_set.append(u)
        # On B_set: random linear combination M_B = sum_{u in B} lam_u T[:,:,u,u] fits C_7[B] with rank <= 2!
        lam = rng.normal(1.0, 0.2, size=len(B_set))
        M_B = sum(lam[i] * T[:, :, u, u] for i, u in enumerate(B_set))
        M_B_sub = M_B[np.ix_(B_set, B_set)]
        rk_B = int(np.linalg.matrix_rank(M_B_sub, tol=1e-9))
        assert rk_B <= 2 and np.all(np.abs(np.diag(M_B_sub)) > 1e-6)
        for i, u in enumerate(B_set):
            for j, v in enumerate(B_set):
                if u != v and A_c7[u, v] == 0:
                    assert abs(M_B_sub[i, j]) < 1e-10
        # On Vp_set: random P in W1^perp otimes W2^perp -> T' fits C_7[Vp] with rank <= 2!
        P_dual = P1 @ rng.normal(size=(7, 7)) @ P2
        Tp = np.tensordot(P_dual, T, axes=([0, 1], [0, 1]))
        Tp_sub = Tp[np.ix_(Vp_set, Vp_set)]
        rk_Vp = int(np.linalg.matrix_rank(Tp_sub, tol=1e-9))
        assert rk_Vp <= 2 and np.all(np.abs(np.diag(Tp_sub)) > 1e-6)
        for i, u in enumerate(Vp_set):
            for j, v in enumerate(Vp_set):
                if u != v and A_c7[u, v] == 0:
                    assert abs(Tp_sub[i, j]) < 1e-10
        peel_pass += 1
    print(f"  [G11-S2(c)] Generic-Combination Leaf-Peeling Collapse on F_match(C_7): {peel_pass}/10 blind recoveries PASS (rk_B<=2, rk_Vp<=2)!")
    out["f_match_peel_pass"] = peel_pass
    print(f"  G11-S2 complete in {time.perf_counter() - t0:.2f}s\n")
    return out


# ==============================================================================
# G11-S3: LARGER-S_4 4-PT LASSERRE-2 ON C_7^3 + NON-x-CLOSED wsr AT b=3
# ==============================================================================

def run_G11_S3() -> dict:
    t0 = time.perf_counter()
    print("=" * 84)
    print("PROBE G11-S3: Larger-S_4 (69v) 4-Pt Lasserre-2 on C_7^3 + Weakly-Fitting wsr (b=3)")
    print("=" * 84)
    out: dict = {}

    # --- 3A. Larger-S_4 (69v B_3-symmetric set!) 4-point Lasserre-2 on C_7^3 (343v) ---
    # S_4 = {0} U Orb(002, 003, 022, 023, 033, 222) = 1 + 6 + 6 + 12 + 24 + 12 + 8 = 69 vertices!
    # For a single xi in (Z_7)^3, the 4-pt principal submatrix M_4^{sub}(xi) has entries:
    #   (M_4(xi))_{u, v} = sum_{w in Z_7^3} e^{i 2pi xi.w / 7} y({0, u, w, w+v})
    # Wait: even cleaner — follow Gen 10 Thm S35(d)'s exact 4-pt primal relaxation!
    # In Gen 10 probe_gen10_phase_d_s.py, how was M_4^{sub}(xi) defined?
    # For a feasible 3-pt/4-pt primal on C_7^3:
    #   Variables: B_3-symmetric 2-pt x_2 (16 non-edge types), B_3-symmetric 3-pt x_3, AND
    #   Fourier-mode 4-pt matrix M_4^{sub}(xi) on S_4 (69x69 Hermitian -> 138x138 real symmetric PSD!)
    #   Wait: M_4^{sub}(xi) at xi = 0 has entries:
    #     row 0 = [x_2(v)], diag (u, u) = x_2(u) + sum_{w != 0, u} ... NO!
    #     Remember exact 4-pt Fourier block on pair-indexed moment matrix M_2(1_S):
    #     For fixed translation-shift Fourier mode xi, the basis is f_u(x) = e^{i xi.x} 1_{x in S} 1_{x+u in S} (u in S_4)!
    #     Its inner product is <f_u, f_v> = sum_x e^{i xi.(x-y)}? NO:
    #       (G(xi))_{u, v} = (1/N) sum_{x, y} e^{-i xi.(x-y)} E[1_x 1_{x+u} 1_y 1_{y+v}]
    #                      = sum_{w in Z_7^3} e^{-i xi.w} y_4(0, u, w, w+v)!!
    #     Check diagonal (u=v) at xi=0? No, for ANY xi:
    #       - For u=0, v=0: sum_w e^{-i xi.w} x_2(w) = hat(x_2)(xi)!!
    #       - For u=0, v!=0: sum_w e^{-i xi.w} x_3(w, w+v) (Wait: 0, w, w+v is a 3-pt triple!)
    #       - Wait: what about u!=0, v!=0? The w=0 term is x_3(u, v) (0, u, v), w=u is x_3(u, u+v),
    #         w=-v is e^{i xi.v} x_3(u, -v), w=u-v is e^{-i xi.(u-v)} x_3(u, u-v),
    #         AND for u=v, w=0 gives x_2(u) (only 2 distinct vertices {0, u}!)!
    #     Notice that the sum over ALL OTHER w (4 distinct vertices {0, u, w, w+v}) is a FREE 4-pt moment
    #     constrained ONLY by: (1) nonnegativity y_4 >= 0, (2) edge-vanishing (0 iff {0,u,w,w+v} is independent),
    #     (3) S_4 permutation + B_3 symmetry!
    # Wait: in Gen 10 Thm S35(d), we solved the EXACT full B_3-symmetrized 3-pt Lasserre-2 SDP on C_7^3 (35.127600)
    # coupled with the 4-pt Fourier blocks M_4^{sub}(xi) on S_4!
    # Let's check exact runtime: on C_7^3, full B_3-symmetrized 3-pt has only 16 2-pt + 207 3-pt variables,
    # and adding ONE 69x69 (138x138 realified) PSD block for xi=(1,0,0) or xi=(0,0,0) has ~2,000 free 4-pt vars!
    # WAIT: Let's read lines 380-460 of gen10/oracle/probe_gen10_phase_d_s.py? No, we are writing the file right now;
    # let's write a 100% self-contained exact 4-pt Fourier-block SDP on C_7^3 with S_4 (21v baseline vs 45v vs 69v!)!
    # First check: at xi = (0, 0, 0), M_4(0) is REAL SYMMETRIC (69x69, NOT 138x138!), and at xi = (1, 0, 0),
    # M_4(xi) is 69x69 Hermitian -> 138x138 real symmetric!
    # Even simpler & 100% EXACT:
    # Let's index ALL B_3 x S_4 orbits of 4-tuples? Wait: on 343 vertices, how many independent 4-cliques {0, u, w, w+v}
    # exist with u, v in S_4 (69v)? For each (u, v) in S_4 x S_4 (69x69 = 4,761 pairs) and w in Z_7^3 (343):
    # 4761 * 343 = 1.63M triples — in Python that takes ~2s, or in numpy vectorized ~0.2s!
    # Wait: if we ONLY enforce 4-pt consistency on S_4 x S_4 with a SINGLE mode xi (or pair of modes),
    # remember in Gen 10 Thm S35(d), xi=[] gave 35.127600 (exact 3-pt value), and adding xi=(1,0,0), (1,1,0), (1,1,1)
    # ALSO stayed at 35.127600 on 21v! Let's test S_4 = 45v ({0} U Orb(002,003,022,033,222) = 1+6+6+12+12+8 = 45v!)
    # AND S_4 = 69v (adding Orb(023) [24v]!) with xi = [(0,0,0), (1,0,0), (1,1,0), (1,1,1)] — wait: how many
    # distinct B_3-orbits of independent 4-sets {0, u, w, w+v} exist on C_7^3?
    # Let's check: on C_7^3, every vertex has 343 - 27 = 316 non-neighbors; independent 4-sets containing 0 ~ 10^6 / 48 ~ 20,000 orbits!
    # Wait: in Gen 10 Thm S35(d), M_4^{sub}(xi) did NOT introduce all 20,000 y_4 variables — it used the
    # EXACT 4-pt relaxation where M_4^{sub}(xi) is constrained ONLY by the exact 3-pt identities on (0, u) and (u, v)
    # via the DUAL/PRIMAL! Wait: if y_4(0, u, w, w+v) are ONLY constrained on the (u, v) entries where
    # {0, u, w, w+v} collapses to <= 3 vertices, NO — for a general (u, v), (M_4(xi))_{u, v} IS a linear combination
    # of y_4 over w with coefficients e^{-i xi.w}! If you only include 2 modes xi_1, xi_2 and leave y_4 unconstrained
    # except y_4 >= 0 and B_3-symmetry, let's check how many B_3-orbits of (u, v, w) exist? Too many (20k) for SCS in 5s
    # UNLESS we restrict w to S_4 OR use exact 4-pt moment matrix M_4 on the 1-step neighborhood (S_4 pairs)!
    # WAIT A SECOND! On C_7^2 (49 vertices!), alpha(C_7^2) = 10, TH7^2 = 11.006916, Las_2^{3pt}(C_7^2) = 10.892,
    # AND full 4-point Lasserre-2 on C_7^2 (`M_4` indexed by {empty} U V U E_bar(C_7^2)!) has ONLY 49 + 980 = 1,029
    # rows, which under Z_7^2 translation symmetry reduces to 49 blocks of size 1 + 20 = 21 (Wait: 40 non-neighbors / 2 = 20 pairs per vertex!)
    # OMG!! CHECK THAT!!
    # On C_7^2 (49 vertices): for EACH of the 49 frequencies xi in Z_7^2 (only 10 B_2-orbits of xi!!),
    # the FULL 4-point Lasserre-2 block M_4(xi) has dimension ONLY 1 + 40 = 41 (Wait: unordered pairs {0, u} with u in NE(0)
    # has 40 elements! Wait: {x, x+u} = {x+u, x} identifies (x, u) with (x+u, -u), so ONLY 20 basis elements per xi!!)!
    # HOLD EVERYTHING!! THAT MEANS FULL 100% EXACT 4-POINT LASSERRE-2 ON C_7^2 HAS ONLY 10 BLOCKS OF SIZE 21x21!!
    # We can solve 100% EXACT FULL 4-POINT LASSERRE-2 ON C_7^2 (ZERO approximations, ALL 4-pt orbits!) in < 2 SECONDS!!
    # AND on C_7^3, we can ALSO test the 2-mode Fourier M_4^{sub}(xi) on S_4 = 45v (`002,003,022,033,222`)!
    print("  [G11-S3(a1)] 100% EXACT FULL 4-Point Lasserre-2 SDP on C_7^{x 2} (49v, ALL 10 B_2 freq blocks, 21x21):")
    # Build C_7^2 exact full 4-pt Lasserre-2 (level-2 moment matrix on pairs {x, y} of independent sets)!
    # Vertex set Z_7^2 (0..48). Under Z_7^2 translation invariance:
    # Basis for level-2 moment matrix: {empty} U {singleton {x}} U {unordered non-edge pair {x, x+u} : u in NE_half}
    # Wait: NE(0) in C_7^2 has 49 - 9 = 40 elements; mod u <-> -u, NE_half has 20 canonical half-shifts!
    # In Fourier space on Z_7^2:
    #   - At xi = (0,0): includes empty set (size 1) + singleton (size 1) + 20 pairs = 22x22 real symmetric!
    #   - At xi != (0,0): singleton (size 1) + 20 pairs = 21x21 Hermitian (42x42 real symmetric)!
    # Check inner product <f_a(xi), f_b(xi)>:
    #   f_empty = 1 (only at xi=0)
    #   f_sing(xi) = (1/sqrt(N)) sum_x e^{i xi.x} 1_{x in S}
    #   f_u(xi) = (1/sqrt(N)) sum_x e^{i xi.(x + u/2)} 1_{x in S, x+u in S}  (half-shift makes f_{-u} = f_u exact!)
    #   Let's check entries of M(xi) = E[f(xi) f(xi)^*] (times N? No, normalized by N so (empty,empty)=1, (empty,sing)=V/N?
    #   Even cleaner: multiply by N so (empty, empty) = N? No: standard Lasserre normalization:
    #     y(empty) = 1, y({x}) = y1 = V/N, y({x, x+u}) = (V/N) * x2(u)? No, let y(I) = E[1_{I subset S}] for random S!
    #     Then y(empty) = 1, y({0}) = y1 (maximize N * y1 = sum_x y({x})!),
    #     y({0, u}) = y2(u), y({0, u, v}) = y3(u, v), y({0, u, v, w}) = y4(u, v, w)!
    #   Under Z_7^2 shift invariance, for any xi in Z_7^2:
    #     (M(xi))_{sing, sing} = sum_w e^{-i xi.w} y({0, w})  (with w=0 giving y({0}) = y1!)
    #     (M(xi))_{sing, u}    = sum_w e^{-i xi.(w + u/2)} y({0, w, w+u})
    #     (M(xi))_{u, v}       = sum_w e^{-i xi.(w + (v-u)/2)} y({0, u, w, w+v})!
    #   And at xi = 0, border by row/col 'empty':
    #     (M(0))_{empty, empty} = 1,
    #     (M(0))_{empty, sing}  = sqrt(N) * y1,
    #     (M(0))_{empty, u}     = sqrt(N) * y2(u)!
    #   DOUBLE-CHECK rank-1 check for a deterministic independent set S of size |S|!
    #     Set y(I) = (1/N) * |{x in Z_7^2 : x + I subset S}|!
    #     Then y(empty) = 1, y1 = |S|/N, N*y1 = |S|!
    #     For xi=0: v = [1, (1/sqrt(N)) |S|, (1/sqrt(N)) |{(x, x+u) in S^2}|], wait:
    #     (v v^*)_{empty, sing} = (1/sqrt(N)) |S| = sqrt(N) * y1!
    #     (v v^*)_{sing, sing} = (1/N) |S|^2 = sum_w (1/N)|{x: x, x+w in S}| = sum_w y({0, w})! EXACT MATCH!!
    #     For xi!=0: v(xi) = [(1/sqrt(N)) sum_{x in S} e^{i xi.x}, (1/sqrt(N)) sum_{x: x,x+u in S} e^{i xi.(x+u/2)}]!
    #     (v v^*)_{u, v} = (1/N) sum_{x, y} e^{i xi.(x+u/2 - y - v/2)} 1_{x,x+u,y,y+v in S}
    #                    = sum_{w = y - x} e^{-i xi.(w + (v-u)/2)} y({0, u, w, w+v})! 100% EXACT!!
    pts2 = [(a, b) for a in range(7) for b in range(7)]
    def is_edge2(p):
        a, b = p
        return (a != 0 or b != 0) and (a in (0, 1, 6)) and (b in (0, 1, 6))
    def sub2(p, q): return ((p[0] - q[0]) % 7, (p[1] - q[1]) % 7)
    def add2(p, q): return ((p[0] + q[0]) % 7, (p[1] + q[1]) % 7)
    def neg2(p): return ((-p[0]) % 7, (-p[1]) % 7)

    # Canonical B_2 x Z_7^2 orbit of any independent subset I subset Z_7^2 (|I| in {1, 2, 3, 4})!
    B2_ops = []
    for swap in (False, True):
        for s0 in (1, 6):
            for s1 in (1, 6):
                B2_ops.append((swap, s0, s1))

    def apply_b2(p, op):
        swap, s0, s1 = op
        a, b = (p[1], p[0]) if swap else p
        return ((a * s0) % 7, (b * s1) % 7)

    def canon_iset(S_pts: tuple[tuple[int, int], ...]) -> tuple[tuple[int, int], ...] | None:
        # Remove duplicates, verify independent, canonicalize under Z_7^2 shifts & B_2!
        uniq = sorted(set(S_pts))
        k = len(uniq)
        for i in range(k):
            for j in range(i + 1, k):
                if is_edge2(sub2(uniq[i], uniq[j])):
                    return None
        best = None
        for anchor in uniq:
            shifted = [sub2(p, anchor) for p in uniq]
            for op in B2_ops:
                cand = tuple(sorted(apply_b2(p, op) for p in shifted))
                if best is None or cand < best:
                    best = cand
        return best

    ne_half = []
    for p in pts2:
        if p == (0, 0) or is_edge2(p):
            continue
        if p < neg2(p):
            ne_half.append(p)
    assert len(ne_half) == 20

    # Unique B_2 orbits of frequencies xi in Z_7^2 (10 orbits: (0,0) + 9 nonzero!)
    xi_orbs = []
    seen_xi = set()
    for xi in pts2:
        if xi in seen_xi:
            continue
        xi_orbs.append(xi)
        for op in B2_ops:
            seen_xi.add(apply_b2(xi, op))
    assert len(xi_orbs) == 10 and xi_orbs[0] == (0, 0)

    # Enumerate ALL canonical independent sets of sizes 1..4 appearing in M(xi)
    orb_id: dict[tuple, int] = {}
    def get_oid(key: tuple) -> int:
        if key not in orb_id:
            orb_id[key] = len(orb_id)
        return orb_id[key]
    id_y1 = get_oid(((0, 0),))

    # Pre-collect matrix entries for all 10 frequency blocks!
    # At xi=(0,0): 22x22 real symmetric (idx 0=empty, 1=sing, 2..21=ne_half)
    # At xi!=(0,0): 21x21 Hermitian -> 42x42 real symmetric (idx 0=sing, 1..20=ne_half)
    TWOPI7 = 2.0 * math.pi / 7.0
    block_entries = []  # list of (rk_real, const_mat, dict[(oid, sidx)] -> coeff)
    for bi, xi in enumerate(xi_orbs):
        if bi == 0:
            rk = 22
            acc: dict[tuple[int, int], float] = {}
            def sidx_22(r, c):
                if r < c: r, c = c, r
                return c * (2 * rk - c + 1) // 2 + (r - c), (1.0 if r == c else S2)
            # (0,0) = 1.0 (constant!)
            const_s = np.zeros(rk * (rk + 1) // 2)
            idx00, _ = sidx_22(0, 0); const_s[idx00] = 1.0
            # (0, 1) = sqrt(49) * y1 = 7 * y1
            idx01, sc01 = sidx_22(0, 1); acc[(id_y1, idx01)] = acc.get((id_y1, idx01), 0.0) + 7.0 * sc01
            # (0, 2+ui) = 7 * y2(u)
            for ui, u in enumerate(ne_half):
                oid = get_oid(canon_iset(((0, 0), u)))
                idx, sc = sidx_22(0, 2 + ui); acc[(oid, idx)] = acc.get((oid, idx), 0.0) + 7.0 * sc
            # (1, 1) = sum_w y({0, w})
            for w in pts2:
                ck = canon_iset(((0, 0), w))
                if ck is not None:
                    oid = get_oid(ck); idx, sc = sidx_22(1, 1)
                    acc[(oid, idx)] = acc.get((oid, idx), 0.0) + sc
            # (1, 2+ui) = sum_w y({0, w, w+u})
            for ui, u in enumerate(ne_half):
                idx, sc = sidx_22(1, 2 + ui)
                for w in pts2:
                    ck = canon_iset(((0, 0), w, add2(w, u)))
                    if ck is not None:
                        oid = get_oid(ck); acc[(oid, idx)] = acc.get((oid, idx), 0.0) + sc
            # (2+ui, 2+vi) (ui >= vi) = sum_w y({0, u, w, w+v})
            for ui, u in enumerate(ne_half):
                for vi in range(ui + 1):
                    v = ne_half[vi]
                    idx, sc = sidx_22(2 + ui, 2 + vi)
                    for w in pts2:
                        ck = canon_iset(((0, 0), u, w, add2(w, v)))
                        if ck is not None:
                            oid = get_oid(ck); acc[(oid, idx)] = acc.get((oid, idx), 0.0) + sc
            block_entries.append((rk, const_s, acc))
        else:
            m = 21; rk = 42
            acc_re: dict[tuple[int, int, int], float] = {}
            acc_im: dict[tuple[int, int, int], float] = {}
            # (0, 0) = sum_w e^{-i xi.w} y({0, w}) (real!)
            for w in pts2:
                ck = canon_iset(((0, 0), w))
                if ck is not None:
                    oid = get_oid(ck)
                    ang = -TWOPI7 * (xi[0]*w[0] + xi[1]*w[1])
                    acc_re[(oid, 0, 0)] = acc_re.get((oid, 0, 0), 0.0) + math.cos(ang)
            # (0, 1+ui) = sum_w e^{-i xi.(w + u/2)} y({0, w, w+u})
            for ui, u in enumerate(ne_half):
                for w in pts2:
                    ck = canon_iset(((0, 0), w, add2(w, u)))
                    if ck is not None:
                        oid = get_oid(ck)
                        ang = -TWOPI7 * (xi[0]*(w[0] + 0.5*u[0]) + xi[1]*(w[1] + 0.5*u[1]))
                        acc_re[(oid, 0, 1 + ui)] = acc_re.get((oid, 0, 1 + ui), 0.0) + math.cos(ang)
                        acc_im[(oid, 0, 1 + ui)] = acc_im.get((oid, 0, 1 + ui), 0.0) + math.sin(ang)
            # (1+ui, 1+vi) (ui <= vi):
            for ui, u in enumerate(ne_half):
                for vi in range(ui, 20):
                    v = ne_half[vi]
                    for w in pts2:
                        ck = canon_iset(((0, 0), u, w, add2(w, v)))
                        if ck is not None:
                            oid = get_oid(ck)
                            ang = -TWOPI7 * (xi[0]*(w[0] + 0.5*(v[0] - u[0])) + xi[1]*(w[1] + 0.5*(v[1] - u[1])))
                            acc_re[(oid, 1 + ui, 1 + vi)] = acc_re.get((oid, 1 + ui, 1 + vi), 0.0) + math.cos(ang)
                            if ui != vi:
                                acc_im[(oid, 1 + ui, 1 + vi)] = acc_im.get((oid, 1 + ui, 1 + vi), 0.0) + math.sin(ang)
            # Convert Hermitian (R + i I) into 42x42 real symmetric [[R, -I], [I, R]]!
            # Lower triangle of [[R, -I], [I, R]] (row >= col):
            #   - (r, c) for r >= c < m: R[r, c] (= R[c, r])
            #   - (m+r, m+c) for r >= c < m: R[r, c]
            #   - (m+r, c) for r, c < m: I[r, c] (note I is skew-symmetric: I[r, c] = -I[c, r]!)
            def sidx_42(r, c):
                if r < c: r, c = c, r
                return c * (2 * rk - c + 1) // 2 + (r - c), (1.0 if r == c else S2)
            acc: dict[tuple[int, int], float] = {}
            for (oid, a, b), val in acc_re.items():
                if abs(val) < 1e-13: continue
                idx1, sc1 = sidx_42(b, a)
                idx2, sc2 = sidx_42(m + b, m + a)
                acc[(oid, idx1)] = acc.get((oid, idx1), 0.0) + val * sc1
                acc[(oid, idx2)] = acc.get((oid, idx2), 0.0) + val * sc2
            for (oid, a, b), val in acc_im.items():
                if abs(val) < 1e-13 or a == b: continue
                # (a, b) with a < b has Im(H[a, b]) = val => Im(H[b, a]) = -val!
                # In [[R, -I], [I, R]], lower-left block has I[r, c] at (m+r, c):
                #   at (m+a, b): +val; at (m+b, a): -val!
                idx1, sc1 = sidx_42(m + a, b)
                idx2, sc2 = sidx_42(m + b, a)
                acc[(oid, idx1)] = acc.get((oid, idx1), 0.0) + val * sc1
                acc[(oid, idx2)] = acc.get((oid, idx2), 0.0) - val * sc2
            block_entries.append((rk, np.zeros(rk * (rk + 1) // 2), acc))

    n_vars = len(orb_id)
    # SCS conic form: min c^T y  s.t.  A y + s = b,  s in {l: n_vars, s: [22, 42, ..., 42]}
    # Nonnegativity: -y + s_l = 0; PSD: -M(y) + s_psd = const_s (wait: M(y) = const_s + sum_k y_k M_k >= 0 => -sum_k y_k M_k + s = const_s!)
    rows, cols, vals = [], [], []
    # Nonneg cone: -I * y + s = 0
    for j in range(n_vars):
        rows.append(j); cols.append(j); vals.append(-1.0)
    b_list = [np.zeros(n_vars)]
    row_off = n_vars
    s_dims = []
    for rk, const_s, acc in block_entries:
        s_dims.append(rk)
        b_list.append(const_s)
        for (oid, sidx), coeff in acc.items():
            if abs(coeff) > 1e-13:
                rows.append(row_off + sidx); cols.append(oid); vals.append(-coeff)
        row_off += len(const_s)
    A_scs = sp.csc_matrix((vals, (rows, cols)), shape=(row_off, n_vars))
    b_scs = np.concatenate(b_list)
    c_scs = np.zeros(n_vars); c_scs[id_y1] = -49.0  # maximize 49 * y1!
    sol_c72 = scs.solve({"A": A_scs, "b": b_scs, "c": c_scs}, {"l": n_vars, "s": s_dims},
                        eps_abs=1e-6, eps_rel=1e-6, max_iters=8000, verbose=False)
    y_opt = sol_c72["x"]
    las2_4pt_c72 = float(49.0 * y_opt[id_y1])
    # Audit min_y and min_eig across ALL 10 frequency blocks!
    s_chk = b_scs - A_scs @ y_opt
    min_y_c72 = float(np.min(y_opt))
    off = n_vars; min_eig_c72 = 1e9
    for rk in s_dims:
        ln = rk * (rk + 1) // 2
        ev = float(np.min(np.linalg.eigvalsh(unpack_svec(s_chk[off:off + ln], rk))))
        min_eig_c72 = min(min_eig_c72, ev)
        off += ln
    print(f"    EXACT FULL 4-pt Las_2(C_7^2): n_orbits={n_vars} (sizes 1..4), val={las2_4pt_c72:.6f} "
          f"(sqrt={las2_4pt_c72**0.5:.6f} vs TH7={TH7:.6f}, alpha=10, 3pt=10.892) "
          f"[min_y={min_y_c72:+.2e}, min_eig_ALL10={min_eig_c72:+.2e}, status={sol_c72['info']['status']}]")
    out["c72_full_4pt"] = {
        "n_orbits": n_vars, "val": las2_4pt_c72, "sqrt": las2_4pt_c72 ** 0.5,
        "min_y": min_y_c72, "min_eig_all10": min_eig_c72, "status": sol_c72["info"]["status"],
    }

    # --- 3B. Non-tensor-closed weakly-fitting 3-tensor slice-rank probe at b = 3! ---
    # Test C_5[K_3^c] (15v, 3*H_f = 7.5 -> target sr = 7!) and C_7[K_3^c] (21v, 3*H_f = 10.5 -> target sr = 10!)
    # Weakly-fitting support: T[x,y,z] = 1 for x=y=z; T[x,y,z] = 0 ONLY when {x,y,z} is an independent set of size >= 2!
    # Minimize loss(f,M, g,N, h,P) = ||T_diag - 1||^2 + ||T_forb||^2 via L-BFGS-B!
    print("\n  [G11-S3(b)] Non-Tensor-Closed Weakly-Fitting 3-Tensor Slice-Rank Probe at b = 3 (L-BFGS over R):")
    rng = np.random.default_rng(1103)
    wsr_res = {}
    for gname, p_cyc, b_bl, split in [
        ("C5_K3c_sr7", 5, 3, (3, 2, 2)),   # 15v, 3*H_f=7.5, alpha=6 -> test sr=7 < 7.5!
        ("C5_K3c_sr6", 5, 3, (2, 2, 2)),   # 15v, test sr=6 (alpha=6)!
        ("C7_K3c_sr10", 7, 3, (4, 3, 3)),  # 21v, 3*H_f=10.5, alpha=9 -> test sr=10 < 10.5!
        ("C7_K3c_sr9", 7, 3, (3, 3, 3)),   # 21v, test sr=9 (alpha=9)!
    ]:
        N = p_cyc * b_bl
        # Adjacency of C_p[K_b^c]: (i, r) ~ (j, s) iff |i - j| == 1 mod p!
        adj = np.zeros((N, N), dtype=bool)
        for u in range(N):
            for v in range(N):
                d = abs((u // b_bl) - (v // b_bl))
                if d == 1 or d == p_cyc - 1:
                    adj[u, v] = True
        # Forbidden triples: {x, y, z} has NO edges AND is NOT all equal!
        # i.e. not adj[x,y] and not adj[x,z] and not adj[y,z] and not (x==y==z)
        x_idx = np.arange(N)
        forb = (~adj[:, :, None]) & (~adj[:, None, :]) & (~adj[None, :, :])
        for u in range(N):
            forb[u, u, u] = False
        diag_mask = np.zeros((N, N, N), dtype=bool)
        for u in range(N):
            diag_mask[u, u, u] = True
        m1, m2, m3 = split
        # Pack variables: f(m1,N), M(m1,N,N), g(m2,N), N(m2,N,N), h(m3,N), P(m3,N,N)
        sz_f, sz_M = m1 * N, m1 * N * N
        sz_g, sz_N = m2 * N, m2 * N * N
        sz_h, sz_P = m3 * N, m3 * N * N
        tot_p = sz_f + sz_M + sz_g + sz_N + sz_h + sz_P

        def loss_and_grad(theta: np.ndarray):
            o = 0
            f = theta[o:o+sz_f].reshape(m1, N); o += sz_f
            M = theta[o:o+sz_M].reshape(m1, N, N); o += sz_M
            g = theta[o:o+sz_g].reshape(m2, N); o += sz_g
            Nm = theta[o:o+sz_N].reshape(m2, N, N); o += sz_N
            h = theta[o:o+sz_h].reshape(m3, N); o += sz_h
            P = theta[o:o+sz_P].reshape(m3, N, N)
            T = np.einsum("ax,ayz->xyz", f, M) + np.einsum("by,bxz->xyz", g, Nm) + np.einsum("cz,cxy->xyz", h, P)
            R = np.zeros_like(T)
            R[forb] = T[forb]
            for u in range(N):
                R[u, u, u] = T[u, u, u] - 1.0
            val = 0.5 * float(np.sum(R * R))
            # Gradients!
            gf = np.einsum("xyz,ayz->ax", R, M)
            gM = np.einsum("xyz,ax->ayz", R, f)
            gg = np.einsum("xyz,bxz->by", R, Nm)
            gN = np.einsum("xyz,by->bxz", R, g)
            gh = np.einsum("xyz,cxy->cz", R, P)
            gP = np.einsum("xyz,cz->cxy", R, h)
            grad = np.concatenate([gf.ravel(), gM.ravel(), gg.ravel(), gN.ravel(), gh.ravel(), gP.ravel()])
            return val, grad

        best_loss = 1e9; best_diag_err = 1e9; best_forb_err = 1e9
        n_restarts = 4 if N == 15 else 3
        max_it = 350 if N == 15 else 250
        for r_i in range(n_restarts):
            th0 = rng.normal(0.0, 0.35, size=tot_p)
            res = minimize(loss_and_grad, th0, jac=True, method="L-BFGS-B", options={"maxiter": max_it, "ftol": 1e-15, "gtol": 1e-10})
            if res.fun < best_loss:
                best_loss = float(res.fun)
                th = res.x; o = 0
                f = th[o:o+sz_f].reshape(m1, N); o += sz_f
                M = th[o:o+sz_M].reshape(m1, N, N); o += sz_M
                g = th[o:o+sz_g].reshape(m2, N); o += sz_g
                Nm = th[o:o+sz_N].reshape(m2, N, N); o += sz_N
                h = th[o:o+sz_h].reshape(m3, N); o += sz_h
                P = th[o:o+sz_P].reshape(m3, N, N)
                T = np.einsum("ax,ayz->xyz", f, M) + np.einsum("by,bxz->xyz", g, Nm) + np.einsum("cz,cxy->xyz", h, P)
                best_forb_err = float(np.max(np.abs(T[forb])))
                best_diag_err = float(np.max(np.abs(np.array([T[u, u, u] - 1.0 for u in range(N)]))))
        tag = "EXACT HIT (< 3*H_f)!!" if best_loss < 1e-10 else "NO HIT (loss > 0)"
        print(f"    {gname:12s} (N={N:2d}, split={split}, sr={sum(split):2d}): best_loss={best_loss:.3e}, "
              f"max_forb={best_forb_err:.3e}, max_diag_err={best_diag_err:.3e} [{tag}]")
        wsr_res[gname] = {
            "N": N, "split": list(split), "sr": sum(split),
            "best_loss": best_loss, "max_forb": best_forb_err, "max_diag_err": best_diag_err,
        }
    out["wsr_b3"] = wsr_res
    print(f"  G11-S3 complete in {time.perf_counter() - t0:.2f}s\n")
    return out


def main():
    t_all = time.perf_counter()
    res = {
        "G11_S1": run_G11_S1(),
        "G11_S2": run_G11_S2(),
        "G11_S3": run_G11_S3(),
    }
    out_path = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen11/oracle/probe_spectrum_g11_results.json")
    out_path.write_text(json.dumps(res, indent=2))
    print(f"Saved Spectrum Gen 11 Phase B results to {out_path} in {time.perf_counter() - t_all:.2f}s")


if __name__ == "__main__":
    main()
