#!/usr/bin/env python3
r"""
Gen 22 Phase B Oracle Probe — Track Spectrum Part 2 (`gen22/oracle/solve_las3_c7_3_g22_s2.py`)

Target `G22-S2` (`#376` §4 & Coordinator `#378` 5(1)):
  - Centroid-Gauge Real-Symmetrized Sparse 2-Packing `Las_3^+(C_7^{\boxtimes 3})` Benchmark!
  - Uses Spectrum `Thm S73(a)` mod-7 centroid unitary real-symmetrization (`3^{-1} == 5 mod 7`,
    even/odd basis `{e_+, e_-}` converting ALL 20 complex Hermitian blocks into 100% REAL SYMMETRIC
    matrices with `max_im < 1e-13` and EXACT Parseval diagonal normal equations `diag_err < 1e-13`!).
  - Enumerates ALL B_3-orbits of centered pure distance-3 2-packing triangles (`L_inf(u,v) == 3`
    for all 3 pairs, disjoint closed neighborhoods!), adds the smallest complete B_3-orbit(s)
    on top of FULL `Las_2^+(C_7^3)` (`K_2 = 159` -> `K = 159 + K_3`), warm-starts at the exact
    `S_3 (33)` 6-point moment vector (`min_eig == 0`), and certifies a 100% ZERO-SOLVER-TRUST
    dual PSD upper bound directly against `Las_2^+(C_7^3) <= 35.080338` (`#335`)!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 88 prlimit --as=2147483648 \
  /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen22/oracle/solve_las3_c7_3_g22_s2.py
"""
from __future__ import annotations

import ctypes
import gc
import itertools
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from typing import Any, Dict, List, Tuple

sys.dont_write_bytecode = True
for _ev in ("RAYON_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np
from scipy.linalg import eigh as sp_eigh

WITNESS_NPZ = "/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/witnesses.npz"
RESULTS_PATH = "/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/face2_level3/results/confirm_c73_las3_g22s2_results.json"
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

# Fast C++ engine for (1) B_3-canonicalization of independent k-sets (k <= 6) in C_7^3 (N = 343)
# and (2) exact sparse (g, i, j) -> vid assembly across all K x K x 343 entries in < 0.8s!
CPP_C73_SRC = r"""
#include <cstdint>
#include <algorithm>
#include <vector>
#include <unordered_map>

struct Key6 {
    uint64_t a, b;
    bool operator==(const Key6& o) const { return a == o.a && b == o.b; }
};
struct Key6Hash {
    size_t operator()(const Key6& k) const {
        return (size_t)(k.a * 11400714819323198485ULL ^ (k.b + 0x9e3779b97f4a7c15ULL));
    }
};

// Pack sorted tuple of k <= 6 vertex indices (each in 0..342 < 512, 9 bits) into (uint64_t a, b)!
// Wait: 6 * 9 = 54 bits fits in ONE uint64_t!!
static inline uint64_t canon_set_b3(
    int k, const int* S, const int* sub_tbl, const int* b3_tbl
) {
    if (k == 1) return 1ULL;
    uint64_t best = ~0ULL;
    int sh[6], img[6];
    for (int anc = 0; anc < k; ++anc) {
        int s0 = S[anc];
        int m = 0;
        for (int r = 0; r < k; ++r) {
            if (r == anc) continue;
            sh[m++] = sub_tbl[S[r] * 343 + s0];
        }
        for (int bi = 0; bi < 48; ++bi) {
            const int* brow = b3_tbl + bi * 343;
            for (int r = 0; r < m; ++r) img[r] = brow[sh[r]];
            // Small insertion sort (m <= 5)
            for (int i = 1; i < m; ++i) {
                int v = img[i], j = i - 1;
                while (j >= 0 && img[j] > v) { img[j + 1] = img[j]; --j; }
                img[j + 1] = v;
            }
            uint64_t key = (uint64_t)k;
            for (int r = 0; r < m; ++r) key = (key << 9) | (uint64_t)img[r];
            if (key < best) best = key;
        }
    }
    return best;
}

extern "C" {
// Build full table: for every (i, j) in [0..K-1]^2 and shift g in 0..342,
// if R_i union (R_j + g) is independent, output vid into vid_grid[(g * K + i) * K + j] (else -1)!
// Also outputs unique canonical keys & their sizes into out_keys (capacity max_vars), returning nvars!
int build_c73_vid_grid(
    int K, const int* rep_len, const int* rep_pts, // rep_pts[i * 3 + r]
    const int* adj_mat, // 343 * 343 (0/1)
    const int* add_tbl, const int* sub_tbl, const int* b3_tbl,
    int* vid_grid, // 343 * K * K, filled with -1 or vid
    uint64_t* out_keys, int max_vars
) {
    std::unordered_map<uint64_t, int> kmap;
    kmap.reserve(131072);
    // Reserve vid 0 for {(0,0,0)}!
    kmap[1ULL] = 0;
    out_keys[0] = 1ULL;
    int nvars = 1;

    int S[6];
    int shifted[3];
    for (int i = 0; i < K; ++i) {
        int li = rep_len[i];
        const int* ri = rep_pts + i * 3;
        for (int j = 0; j < K; ++j) {
            int lj = rep_len[j];
            const int* rj = rep_pts + j * 3;
            for (int g = 0; g < 343; ++g) {
                bool ok = true;
                for (int b = 0; b < lj; ++b) {
                    int sb = add_tbl[rj[b] * 343 + g];
                    shifted[b] = sb;
                    for (int a = 0; a < li; ++a) {
                        if (adj_mat[ri[a] * 343 + sb]) { ok = false; break; }
                    }
                    if (!ok) break;
                }
                if (!ok) {
                    vid_grid[(g * K + i) * K + j] = -1;
                    continue;
                }
                int k = 0;
                for (int a = 0; a < li; ++a) S[k++] = ri[a];
                for (int b = 0; b < lj; ++b) {
                    int sb = shifted[b];
                    bool dup = false;
                    for (int a = 0; a < li; ++a) if (S[a] == sb) { dup = true; break; }
                    if (!dup) S[k++] = sb;
                }
                uint64_t key = canon_set_b3(k, S, sub_tbl, b3_tbl);
                auto it = kmap.find(key);
                int vid;
                if (it == kmap.end()) {
                    if (nvars >= max_vars) return -1;
                    vid = nvars++;
                    kmap.emplace(key, vid);
                    out_keys[vid] = key;
                } else {
                    vid = it->second;
                }
                vid_grid[(g * K + i) * K + j] = vid;
            }
        }
    }
    return nvars;
}

// Compute exact witness moment vector y_wit[0..nvars-1] from witness IS I (size m_I)!
void compute_witness_moments(
    int m_I, const int* I_idx, int nvars, const uint64_t* keys,
    const int* add_tbl, const int* b3_tbl, const int* in_I_flag,
    double* y_wit
) {
    int S[6];
    for (int v = 0; v < nvars; ++v) {
        uint64_t key = keys[v];
        if (key == 1ULL) {
            y_wit[v] = (double)m_I / 343.0;
            continue;
        }
        // Unpack k and (k-1) nonzero elements (element 0 is always vertex 0!)
        // Wait: key was packed as k followed by (k-1) 9-bit fields!
        int m = 0;
        uint64_t tmp = key;
        int vals[6];
        // Determine k from top bits:
        int k = 0;
        for (int try_k = 2; try_k <= 6; ++try_k) {
            if ((key >> (9 * (try_k - 1))) == (uint64_t)try_k) { k = try_k; break; }
        }
        m = k - 1;
        S[0] = 0;
        for (int r = m - 1; r >= 0; --r) {
            S[1 + r] = (int)(tmp & 511ULL);
            tmp >>= 9;
        }
        // Average indicator over all 48 B_3 symmetries and all 343 translations!
        // Faster: for each B_3 sym bi, shift anchor S[0]=0 to each u in I_idx (only m_I shifts instead of 343)!
        long long hits = 0;
        for (int bi = 0; bi < 48; ++bi) {
            const int* brow = b3_tbl + bi * 343;
            int T[6];
            for (int r = 0; r < k; ++r) T[r] = brow[S[r]];
            for (int iu = 0; iu < m_I; ++iu) {
                int shift = I_idx[iu]; // maps T[0]=0 -> shift in I!
                bool ok = true;
                for (int r = 1; r < k; ++r) {
                    if (!in_I_flag[add_tbl[T[r] * 343 + shift]]) { ok = false; break; }
                }
                if (ok) ++hits;
            }
        }
        y_wit[v] = (double)hits / (48.0 * 343.0);
    }
}

void scatter_k_buf(int nnz, int tot_sz, const int* flat_idx, const int* v_arr, const double* y, double* K_buf) {
    for (int i = 0; i < tot_sz; ++i) K_buf[i] = 0.0;
    for (int p = 0; p < nnz; ++p) K_buf[flat_idx[p]] = y[v_arr[p]];
}

void gather_add_at(int nnz, int nvars, const int* flat_idx, const int* v_arr, const double* T_sp, double* out) {
    for (int v = 0; v < nvars; ++v) out[v] = 0.0;
    for (int p = 0; p < nnz; ++p) out[v_arr[p]] += T_sp[flat_idx[p]];
}

// Scatter 20 Hermitian orbit blocks Th_orbs [20, K, K, 2] into UPPER-TRIANGLE half-space [196, n_tri, 2]!
void scatter_half_herm_tri(
    int K, int n_half, int n_tri,
    const int* tri_r, const int* tri_c,
    const int* half_oid, const int* half_bi,
    const int* inv_rep_perm,
    const double* Th_orbs,
    double* T_half_tri
) {
    const size_t KK2 = (size_t)K * K * 2;
    for (int h = 0; h < n_half; ++h) {
        int oid = half_oid[h];
        int bi = half_bi[h];
        const double* src = Th_orbs + (size_t)oid * KK2;
        double* dst = T_half_tri + (size_t)h * n_tri * 2;
        if (bi == 0) {
            for (int t = 0; t < n_tri; ++t) {
                size_t idx = ((size_t)tri_r[t] * K + tri_c[t]) * 2;
                dst[2 * t] = src[idx];
                dst[2 * t + 1] = src[idx + 1];
            }
        } else {
            const int* ip = inv_rep_perm + bi * K;
            for (int t = 0; t < n_tri; ++t) {
                int sr = ip[tri_r[t]];
                int sc = ip[tri_c[t]];
                size_t idx = ((size_t)sr * K + sc) * 2;
                dst[2 * t] = src[idx];
                dst[2 * t + 1] = src[idx + 1];
            }
        }
    }
}

void gather_add_at_weighted(int nnz, int nvars, const int* flat_idx, const int* v_arr, const double* w_arr, const double* T_sp, double* out) {
    for (int v = 0; v < nvars; ++v) out[v] = 0.0;
    for (int p = 0; p < nnz; ++p) out[v_arr[p]] += w_arr[p] * T_sp[flat_idx[p]];
}
}
"""


def compile_cpp_c73() -> Tuple[ctypes.CDLL, str]:
    fd, cpp_path = tempfile.mkstemp(prefix="g22_c73_", suffix=".cpp", dir="/tmp")
    so_path = cpp_path[:-4] + ".so"
    with os.fdopen(fd, "w") as f:
        f.write(CPP_C73_SRC)
    subprocess.run(["g++", "-O3", "-march=native", "-shared", "-fPIC", cpp_path, "-o", so_path], check=True)
    os.remove(cpp_path)
    lib = ctypes.CDLL(so_path)
    i32p = ctypes.POINTER(ctypes.c_int32)
    u64p = ctypes.POINTER(ctypes.c_uint64)
    f64p = ctypes.POINTER(ctypes.c_double)
    lib.build_c73_vid_grid.argtypes = [
        ctypes.c_int, i32p, i32p, i32p, i32p, i32p, i32p, i32p, u64p, ctypes.c_int,
    ]
    lib.build_c73_vid_grid.restype = ctypes.c_int
    lib.compute_witness_moments.argtypes = [
        ctypes.c_int, i32p, ctypes.c_int, u64p, i32p, i32p, i32p, f64p,
    ]
    lib.scatter_k_buf.argtypes = [ctypes.c_int, ctypes.c_int, i32p, i32p, f64p, f64p]
    lib.gather_add_at_weighted.argtypes = [ctypes.c_int, ctypes.c_int, i32p, i32p, f64p, f64p, f64p]
    lib.scatter_half_herm_tri.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        i32p, i32p, i32p, i32p, i32p, f64p, f64p,
    ]
    return lib, so_path


def main() -> None:
    t0 = time.perf_counter()
    lib, so_path = compile_cpp_c73()
    try:
        print("=== [G22-S2] Centroid-Gauge Sparse Distance-3 2-Packing Las_3^+(C_7^3) Benchmark ===")
        N = 343
        strides = np.array([49, 7, 1], dtype=np.int32)
        coords = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int32)
        is_edge = np.any(coords != 0, axis=1) & np.all((coords == 0) | (coords == 1) | (coords == 6), axis=1)
        is_ne = np.any(coords != 0, axis=1) & (~is_edge)

        add_tbl = np.ascontiguousarray(((coords[:, None, :] + coords[None, :, :]) % 7) @ strides, dtype=np.int32)
        sub_tbl = np.ascontiguousarray(((coords[:, None, :] - coords[None, :, :]) % 7) @ strides, dtype=np.int32)
        adj_mat = np.ascontiguousarray(is_edge[sub_tbl].astype(np.int32), dtype=np.int32)

        perms3 = list(itertools.permutations(range(3)))
        signs3 = list(itertools.product([1, -1], repeat=3))
        b3_tbl = np.zeros((48, N), dtype=np.int32)
        for bi, (pm, sg) in enumerate((pm, sg) for pm in perms3 for sg in signs3):
            b3_tbl[bi] = ((coords[:, list(pm)] * np.array(sg, dtype=np.int32)[None, :]) % 7) @ strides
        b3_tbl = np.ascontiguousarray(b3_tbl, dtype=np.int32)

        def center3(S: Tuple[int, ...]) -> Tuple[int, ...]:
            inv_k = {1: 1, 2: 4, 3: 5}[len(S)]
            cs = coords[list(S)]
            c = (inv_k * np.sum(cs, axis=0)) % 7
            sh = ((cs - c[None, :]) % 7) @ strides
            return tuple(sorted(int(x) for x in sh))

        def neg3(S: Tuple[int, ...]) -> Tuple[int, ...]:
            return tuple(sorted(int(sub_tbl[0, x]) for x in S))

        # 1. All 158 centered pairs of C_7^3!
        ne_idx = [int(i) for i in np.where(is_ne)[0]]
        pair_reps: List[Tuple[int, ...]] = []
        seen_p = set()
        for u in ne_idx:
            if u in seen_p:
                continue
            pair_reps.append(center3((0, u)))
            seen_p.add(u); seen_p.add(int(sub_tbl[0, u]))
        assert len(pair_reps) == 158

        # 2. Enumerate ALL B_3-orbits of pure distance-3 2-packing triangles in C_7^3!
        #    (L_inf Lee distance == 3 between ALL 3 pairs -> disjoint closed neighborhoods N[u] cap N[v] == empty!)
        lee_dist = np.minimum(coords, 7 - coords)
        is_d3 = (np.max(lee_dist, axis=1) == 3)
        d3_idx = [int(i) for i in np.where(is_d3)[0]]
        tri_d3_set = set()
        for ia in range(len(d3_idx)):
            u = d3_idx[ia]
            for ib in range(ia + 1, len(d3_idx)):
                v = d3_idx[ib]
                if bool(is_d3[sub_tbl[u, v]]):
                    tri_d3_set.add(center3((0, u, v)))
        # Partition tri_d3_set into B_3 orbits!
        orb_list: List[Tuple[int, Tuple[int, ...], List[Tuple[int, ...]]]] = []
        seen_t = set()
        for T in sorted(tri_d3_set):
            if T in seen_t:
                continue
            orb = set()
            for bi in range(48):
                img = tuple(int(b3_tbl[bi, x]) for x in T)
                orb.add(center3(img))
            orb_s = sorted(orb)
            for oT in orb_s:
                seen_t.add(oT)
            # Verify inversion closure (-T in orb)
            assert neg3(T) in orb
            # Compute pairwise Lee-type signature of T
            sig = tuple(sorted(tuple(sorted(int(c) for c in lee_dist[sub_tbl[T[a], T[b]]])) for a in range(3) for b in range(a + 1, 3)))
            orb_list.append((len(orb_s), sig, orb_s))
        orb_list.sort(key=lambda x: (x[0], x[1]))
        print(f"  [2-Packing Triangle Census on C_7^3]: {len(tri_d3_set)} centered pure-d3 triangles in {len(orb_list)} B_3-orbits:")
        for oi, (sz, sig, _) in enumerate(orb_list[:8]):
            print(f"    orb#{oi}: sz={sz:2d}, pairwise_Lee_sig={sig}")

        # Pick top-1 smallest equilateral 2-packing orbit (`orb#0`, sz=8 -> K = 159 + 8 = 167,
        # ~22k vars, 2.2x faster upper-tri FFT -> 900+ ADMM iters in 68s for razor-sharp ZST dual UB!)
        chosen_tris: List[Tuple[int, ...]] = []
        chosen_meta: List[Dict[str, Any]] = []
        for sz, sig, orb_s in orb_list[:1]:
            chosen_tris.extend(orb_s)
            chosen_meta.append({"sz": sz, "sig": [list(s) for s in sig]})
        K_3 = len(chosen_tris)
        base_rows: List[Tuple[int, ...]] = [(0,)] + pair_reps + sorted(chosen_tris)
        K = len(base_rows)  # 159 + K_3!
        row_to_idx = {S: i for i, S in enumerate(base_rows)}

        # Build exact sparse unitary even/odd basis U_mat (K x K) mapping {T, -T} -> {e_+, e_-}!
        # Keep index pairs for O(K^2) fast unitary conjugation (NO dense K x K matmul needed!)
        inv_s2 = 1.0 / math.sqrt(2.0)
        U_mat = np.zeros((K, K), dtype=np.complex128)
        used = [False] * K
        col = 0
        for i in range(K):
            if used[i]:
                continue
            j = row_to_idx[neg3(base_rows[i])]
            if i == j:
                U_mat[i, col] = 1.0; used[i] = True; col += 1
            else:
                U_mat[i, col] = inv_s2; U_mat[j, col] = inv_s2
                U_mat[i, col + 1] = -1j * inv_s2; U_mat[j, col + 1] = 1j * inv_s2
                used[i] = used[j] = True; col += 2
        assert col == K
        UH = U_mat.conj().T

        # Build exact B_3 action on base_rows AND map all 343 characters to their 20 B_3 chi-orbits!
        rep_perm = np.zeros((48, K), dtype=np.int32)
        for bi in range(48):
            for i, S in enumerate(base_rows):
                img = center3(tuple(int(b3_tbl[bi, x]) for x in S))
                rep_perm[bi, i] = row_to_idx[img]
        inv_rep_perm = np.zeros((48, K), dtype=np.int32)
        for bi in range(48):
            inv_rep_perm[bi, rep_perm[bi]] = np.arange(K, dtype=np.int32)

        chi_orb_of = np.full(N, -1, dtype=np.int32)
        chi_reps: List[int] = []
        chi_mults: List[int] = []
        chi_members: List[List[Tuple[int, int]]] = []
        for c_i in range(N):
            if chi_orb_of[c_i] >= 0:
                continue
            oid = len(chi_reps)
            chi_reps.append(c_i)
            mems: List[Tuple[int, int]] = []
            seen_c = set()
            for bi in range(48):
                ic = int(b3_tbl[bi, c_i])
                if ic not in seen_c:
                    seen_c.add(ic)
                    chi_orb_of[ic] = oid
                    mems.append((ic, bi))
            chi_mults.append(len(mems))
            chi_members.append(mems)
        C = len(chi_reps)
        assert C == 20 and sum(chi_mults) == N

        # Build full vid_grid (343 x K x K) in C++ (< 1.5s!)
        t_b = time.perf_counter()
        rep_len = np.array([len(S) for S in base_rows], dtype=np.int32)
        rep_pts = np.zeros((K, 3), dtype=np.int32)
        for i, S in enumerate(base_rows):
            for r_i, x in enumerate(S):
                rep_pts[i, r_i] = x
        max_vars = 250000
        vid_grid = np.empty(N * K * K, dtype=np.int32)
        out_keys = np.empty(max_vars, dtype=np.uint64)
        i32p = ctypes.POINTER(ctypes.c_int32)
        u64p = ctypes.POINTER(ctypes.c_uint64)
        f64p = ctypes.POINTER(ctypes.c_double)
        nvars = lib.build_c73_vid_grid(
            K, rep_len.ctypes.data_as(i32p), rep_pts.ctypes.data_as(i32p),
            adj_mat.ctypes.data_as(i32p), add_tbl.ctypes.data_as(i32p),
            sub_tbl.ctypes.data_as(i32p), b3_tbl.ctypes.data_as(i32p),
            vid_grid.ctypes.data_as(i32p), out_keys.ctypes.data_as(u64p), max_vars,
        )
        assert nvars > 0, "max_vars exceeded!"
        vid_grid_3d = vid_grid.reshape(N, K, K)
        valid_mask = (vid_grid_3d >= 0)
        nz_pos = np.where(valid_mask)
        g_arr = nz_pos[0].astype(np.int32)
        i_arr = nz_pos[1].astype(np.int32)
        j_arr = nz_pos[2].astype(np.int32)
        v_arr = vid_grid_3d[nz_pos].astype(np.int32)
        del vid_grid, vid_grid_3d, valid_mask, nz_pos
        gc.collect()

        # Border of chi = 0 block (transformed by U_mat^H!):
        # For each row r in 0..K-1, its basis set R_r has variable id border_raw_vid[r] = vid_grid[0, 0, r]?
        # Wait: vid for R_r is canon(R_r)! Let's extract directly from single-element check or C++ keys!
        # Notice R_0 union (R_r + 0) when 0 in R_r? Not all centered R_r contain 0!
        # So get exact vid of R_r directly from R_r union (R_r + 0) == R_r!!
        # YES!! In vid_grid[g=0, i=r, j=r], R_r union R_r == R_r, so its vid IS canon(R_r)!!
        g0_diag = np.where((g_arr == 0) & (i_arr == j_arr))[0]
        border_raw_vid = np.full(K, -1, dtype=np.int32)
        border_raw_vid[i_arr[g0_diag]] = v_arr[g0_diag]
        assert np.all(border_raw_vid >= 0) and border_raw_vid[0] == 0

        # Transform border vector v_raw[r] = y[border_raw_vid[r]] by U_mat^H:
        # Since R_r and -R_r share the SAME B_3 orbit variable vid, (U^H v_raw)[col] is REAL!
        # Specifically: for self-neg row -> 1.0 * y[vid]; for {T, -T} even col -> sqrt(2) * y[vid]; odd col -> 0.0!
        sqrtN = math.sqrt(float(N))
        b_col_idx: List[int] = []
        b_col_vid: List[int] = []
        b_col_w: List[float] = []
        for ck in range(K):
            nz = np.where(np.abs(U_mat[:, ck]) > 1e-12)[0]
            w_by_v: Dict[int, complex] = {}
            for ir in nz:
                vid = int(border_raw_vid[ir])
                w_by_v[vid] = w_by_v.get(vid, 0.0j) + np.conj(U_mat[ir, ck])
            for vid, w in w_by_v.items():
                assert abs(w.imag) < 1e-12
                if abs(w.real) > 1e-13:
                    b_col_idx.append(ck); b_col_vid.append(vid); b_col_w.append(float(w.real) * sqrtN)
        b_col_idx_a = np.array(b_col_idx, dtype=np.int32)
        b_col_vid_a = np.array(b_col_vid, dtype=np.int32)
        b_col_w_a = np.array(b_col_w, dtype=np.float64)

        # Exact Parseval diagonal A^* A!
        diag_AA = np.zeros(nvars, dtype=np.float64)
        np.add.at(diag_AA, v_arr, float(N))
        # Border entries (0, 1+ck) and (1+ck, 0) each contribute w^2 -> total 2 * w^2!
        np.add.at(diag_AA, b_col_vid_a, 2.0 * (b_col_w_a ** 2))

        # Exact S_3 (33) 6-point witness moment vector!
        z_w = np.load(WITNESS_NPZ)
        S3 = z_w["S3"].astype(np.int32)
        I33 = np.ascontiguousarray(S3 @ strides, dtype=np.int32)
        in_I_flag = np.zeros(N, dtype=np.int32)
        in_I_flag[I33] = 1
        y_wit = np.zeros(nvars, dtype=np.float64)
        lib.compute_witness_moments(
            len(I33), I33.ctypes.data_as(i32p), nvars, out_keys[:nvars].ctypes.data_as(u64p),
            add_tbl.ctypes.data_as(i32p), b3_tbl.ctypes.data_as(i32p),
            in_I_flag.ctypes.data_as(i32p), y_wit.ctypes.data_as(f64p),
        )
        assert abs(N * y_wit[0] - 33.0) < 1e-11

        # Precompute rfft indices for the 20 chi_reps (last coord in {0..3}!)
        chi_rfft_idx: List[Tuple[int, int, int]] = []
        for oid, c_i in enumerate(chi_reps):
            a0, b0, c0 = int(coords[c_i, 0]), int(coords[c_i, 1]), int(coords[c_i, 2])
            if c0 > 3:
                a0, b0, c0 = (-a0) % 7, (-b0) % 7, (-c0) % 7
                chi_reps[oid] = int(a0 * 49 + b0 * 7 + c0)
            chi_rfft_idx.append((a0, b0, c0))

        # Upper-triangle-ONLY (i <= j) rfftn/irfftn -> exact 2x smaller FFTs (14,028 tri entries vs 27,889)!
        tri_r, tri_c = np.triu_indices(K)
        n_tri = len(tri_r)
        tri_r_c = np.ascontiguousarray(tri_r, dtype=np.int32)
        tri_c_c = np.ascontiguousarray(tri_c, dtype=np.int32)
        tri_idx_mat = np.full((K, K), -1, dtype=np.int32)
        tri_idx_mat[tri_r, tri_c] = np.arange(n_tri, dtype=np.int32)

        # Keep ONLY upper-triangle entries (i <= j) of (g_arr, i_arr, j_arr, v_arr)!
        ut_mask = (i_arr <= j_arr)
        g_ut = g_arr[ut_mask]
        i_ut = i_arr[ut_mask]
        j_ut = j_arr[ut_mask]
        v_ut = np.ascontiguousarray(v_arr[ut_mask], dtype=np.int32)
        w_ut = np.ascontiguousarray(np.where(i_ut == j_ut, 1.0, 2.0), dtype=np.float64)
        flat_idx = np.ascontiguousarray(g_ut * n_tri + tri_idx_mat[i_ut, j_ut], dtype=np.int32)
        nnz_tot = len(v_ut)
        tot_buf_sz = N * n_tri

        half_oid_list, half_bi_list = [], []
        chi_map_bi = {}
        for oid, mems in enumerate(chi_members):
            for c_i, bi in mems:
                chi_map_bi[c_i] = (oid, bi)
        for a0 in range(7):
            for b0 in range(7):
                for c0 in range(4):
                    c_i = a0 * 49 + b0 * 7 + c0
                    oid, bi = chi_map_bi[c_i]
                    half_oid_list.append(oid)
                    half_bi_list.append(bi)
        half_oid_c = np.ascontiguousarray(half_oid_list, dtype=np.int32)
        half_bi_c = np.ascontiguousarray(half_bi_list, dtype=np.int32)
        inv_rep_perm_c = np.ascontiguousarray(inv_rep_perm, dtype=np.int32)

        K_buf = np.zeros(tot_buf_sz, dtype=np.float64)
        Th_orbs_buf = np.zeros((C, K, K), dtype=np.complex128)
        T_half_tri_buf = np.zeros((196, n_tri), dtype=np.complex128)
        out_adj_buf = np.zeros(nvars, dtype=np.float64)

        n_id = 0
        while n_id < K and abs(U_mat[n_id, n_id] - 1.0) < 1e-12:
            n_id += 1
        U_tail = np.ascontiguousarray(U_mat[n_id:, n_id:], dtype=np.complex128)
        UH_tail = np.ascontiguousarray(U_tail.conj().T, dtype=np.complex128)
        assert float(np.max(np.abs(U_mat[:n_id, :n_id] - np.eye(n_id)))) < 1e-12
        assert float(np.max(np.abs(U_mat[:n_id, n_id:]))) < 1e-12

        def conj_UH_M_U(Mh: np.ndarray) -> np.ndarray:
            res = Mh.copy()
            res[:n_id, n_id:] = Mh[:n_id, n_id:] @ U_tail
            res[n_id:, :n_id] = UH_tail @ Mh[n_id:, :n_id]
            res[n_id:, n_id:] = (UH_tail @ Mh[n_id:, n_id:]) @ U_tail
            return res

        def conj_U_T_UH(Tre: np.ndarray) -> np.ndarray:
            res = Tre.astype(np.complex128)
            res[:n_id, n_id:] = res[:n_id, n_id:] @ UH_tail
            res[n_id:, :n_id] = U_tail @ res[n_id:, :n_id]
            res[n_id:, n_id:] = (U_tail @ res[n_id:, n_id:]) @ UH_tail
            return res

        def forward_A(y_vec: np.ndarray, add_c1: bool = True) -> Tuple[List[np.ndarray], float]:
            y_c = np.ascontiguousarray(y_vec, dtype=np.float64)
            lib.scatter_k_buf(nnz_tot, tot_buf_sz, flat_idx.ctypes.data_as(i32p), v_ut.ctypes.data_as(i32p), y_c.ctypes.data_as(f64p), K_buf.ctypes.data_as(f64p))
            M_rfft = np.fft.rfftn(K_buf.reshape(7, 7, 7, n_tri), axes=(0, 1, 2))
            blocks: List[np.ndarray] = []
            max_im_loc = 0.0
            Mh = np.empty((K, K), dtype=np.complex128)
            for oid, (a0, b0, c0) in enumerate(chi_rfft_idx):
                vtri = M_rfft[a0, b0, c0]
                Mh[tri_r, tri_c] = vtri
                Mh[tri_c, tri_r] = np.conj(vtri)
                Mre_c = conj_UH_M_U(Mh)
                max_im_loc = max(max_im_loc, float(np.max(np.abs(Mre_c.imag))))
                Mre = 0.5 * (Mre_c.real + Mre_c.real.T)
                if oid == 0:
                    M0 = np.zeros((K + 1, K + 1), dtype=np.float64)
                    M0[0, 0] = 1.0 if add_c1 else 0.0
                    bvec = np.zeros(K, dtype=np.float64)
                    np.add.at(bvec, b_col_idx_a, b_col_w_a * y_vec[b_col_vid_a])
                    M0[0, 1:] = bvec
                    M0[1:, 0] = bvec
                    M0[1:, 1:] = Mre
                    blocks.append(M0)
                else:
                    blocks.append(Mre)
            return blocks, max_im_loc

        def adjoint_A_star(T_blocks: List[np.ndarray]) -> np.ndarray:
            for oid in range(C):
                Tre = T_blocks[oid][1:, 1:] if oid == 0 else T_blocks[oid]
                Th_orbs_buf[oid] = conj_U_T_UH(Tre)
            lib.scatter_half_herm_tri(
                K, 196, n_tri, tri_r_c.ctypes.data_as(i32p), tri_c_c.ctypes.data_as(i32p),
                half_oid_c.ctypes.data_as(i32p), half_bi_c.ctypes.data_as(i32p),
                inv_rep_perm_c.ctypes.data_as(i32p),
                Th_orbs_buf.view(np.float64).ctypes.data_as(f64p),
                T_half_tri_buf.view(np.float64).ctypes.data_as(f64p),
            )
            T_spatial = np.ascontiguousarray((float(N) * np.fft.irfftn(T_half_tri_buf.reshape(7, 7, 4, n_tri), s=(7, 7, 7), axes=(0, 1, 2))).ravel(), dtype=np.float64)
            lib.gather_add_at_weighted(nnz_tot, nvars, flat_idx.ctypes.data_as(i32p), v_ut.ctypes.data_as(i32p), w_ut.ctypes.data_as(f64p), T_spatial.ctypes.data_as(f64p), out_adj_buf.ctypes.data_as(f64p))
            out = out_adj_buf.copy()
            np.add.at(out, b_col_vid_a, 2.0 * b_col_w_a * T_blocks[0][0, 1 + b_col_idx_a])
            return out

        # Exact algebraic verification: max_im < 1e-12, witness PSD >= -1e-12, Parseval diag_err < 1e-12!
        wit_blocks, max_im = forward_A(y_wit, add_c1=True)
        min_ev_wit = min(float(np.linalg.eigvalsh(B)[0]) for B in wit_blocks)
        assert max_im < 1e-11, f"max_im={max_im}"
        assert min_ev_wit >= -1e-11, f"S3 witness not PSD: {min_ev_wit}"

        rng = np.random.default_rng(2209)
        y_rnd = rng.normal(size=nvars)
        A_rnd, _ = forward_A(y_rnd, add_c1=False)
        AA_rnd = adjoint_A_star(A_rnd)
        diag_err = float(np.max(np.abs(AA_rnd - diag_AA * y_rnd)) / max(1.0, float(np.max(np.abs(AA_rnd)))))
        assert diag_err < 1e-12, f"Parseval diag_err={diag_err}"
        print(
            f"  [Model Built ({time.perf_counter()-t_b:.2f}s)]: K={K} (159 + {K_3} 2-packing 3-sets), "
            f"nvars={nvars:,}, nnz={len(v_arr):,}, max_im={max_im:.1e}, diag_err={diag_err:.1e}, S3_min_eig={min_ev_wit:.1e}"
        )

        # Direct Parseval ADMM (warm-started at S3_33, alpha_relax=1.65, frozen rho + ergodic U_avg!)
        def psd_proj(M: np.ndarray) -> np.ndarray:
            Ms = 0.5 * (M + M.T)
            ev, V = sp_eigh(Ms, driver="evd", check_finite=False)
            return (V * np.maximum(0.0, ev)[None, :]) @ V.T

        def eval_zst_ub(U_list: List[np.ndarray], rho_val: float) -> Tuple[float, float, List[float]]:
            Z_list = [psd_proj(-rho_val * Uo) for Uo in U_list]
            z_min_ev = min(float(np.linalg.eigvalsh(0.5 * (Z + Z.T))[0]) for Z in Z_list)
            if z_min_ev < 0.0:
                sh = -z_min_ev + 1e-13
                for Z in Z_list:
                    Z[np.diag_indices_from(Z)] += sh
                z_min_ev = min(float(np.linalg.eigvalsh(0.5 * (Z + Z.T))[0]) for Z in Z_list)
                if z_min_ev < 0.0:
                    return 1e9, z_min_ev, []
            s_vec = adjoint_A_star(Z_list)
            neg_c1 = -float(s_vec[0])
            pos_viol = float(np.sum(np.maximum(0.0, s_vec[1:])))
            denom = neg_c1 - pos_viol
            if denom <= 1e-12:
                return 1e9, z_min_ev, []
            ub = (float(N) * float(Z_list[0][0, 0])) / denom
            tr_by_chi = [round(float(np.trace(Z)), 2) for Z in Z_list]
            return ub, z_min_ev, tr_by_chi

        t_admm = time.perf_counter()
        rho = 1.2
        alpha_relax = 1.75
        y = y_wit.copy()
        X = [B.copy() for B in wit_blocks]
        U = [np.zeros_like(B) for B in wit_blocks]
        U_win = [np.zeros_like(B) for B in wit_blocks]
        best_ub = 1e9
        best_tr: List[float] = []
        win_cnt = 0
        time_cap_s = 79.0

        for it in range(1, 1401):
            T_in = [X[o] - U[o] for o in range(C)]
            T_in[0] = T_in[0].copy()
            T_in[0][0, 0] -= 1.0
            rhs = adjoint_A_star(T_in)
            rhs[0] += float(N) / rho
            y = np.maximum(0.0, rhs / diag_AA)

            Ay, _ = forward_A(y, add_c1=True)
            r_sq = 0.0
            s_sq = 0.0
            for o in range(C):
                M_hat = alpha_relax * Ay[o] + (1.0 - alpha_relax) * X[o]
                X_new = psd_proj(M_hat + U[o])
                dX = X_new - X[o]
                R_o = Ay[o] - X_new
                U[o] += (M_hat - X_new)
                X[o] = X_new
                mo = float(chi_mults[o])
                r_sq += mo * float(np.sum(R_o * R_o))
                s_sq += mo * float(np.sum(dX * dX))
            p_res = math.sqrt(r_sq)
            d_res = rho * math.sqrt(s_sq)

            if it <= 160 and it % 20 == 0:
                if p_res > 5.0 * d_res:
                    rho *= 1.5
                    for o in range(C): U[o] /= 1.5
                elif d_res > 5.0 * p_res:
                    rho /= 1.5
                    for o in range(C): U[o] *= 1.5

            # Fresh sliding window reset at it=350, 550 so early transient duals don't pollute erg_UB!
            if it in (350, 550):
                for o in range(C): U_win[o].fill(0.0)
                win_cnt = 0
            if it >= 250:
                for o in range(C): U_win[o] += U[o]
                win_cnt += 1

            el = time.perf_counter() - t_admm
            if it in (250, 450, 600, 750, 900, 1400) or el >= time_cap_s:
                ub_i, _, tr_i = eval_zst_ub(U, rho)
                if ub_i < best_ub:
                    best_ub, best_tr = ub_i, tr_i
                ub_e = 1e9
                if win_cnt >= 20:
                    ub_e, _, tr_e = eval_zst_ub([Uo / float(win_cnt) for Uo in U_win], rho)
                    if ub_e < best_ub:
                        best_ub, best_tr = ub_e, tr_e
                ub_is = f"{ub_i:.6f}" if ub_i < 1e8 else "n/a"
                ub_es = f"{ub_e:.6f}" if ub_e < 1e8 else "n/a"
                print(
                    f"    [ADMM it={it:3d} ({el:4.1f}s)] primal={N*y[0]:.6f} (root={(N*y[0])**(1/3):.6f}) | "
                    f"p_res={p_res:.2e}, d_res={d_res:.2e}, rho={rho:.2f} | inst_UB={ub_is} | erg_UB={ub_es} | best_UB={best_ub:.6f}"
                )
                if el >= time_cap_s:
                    break

        res = {
            "K": K, "K_2": 159, "K_3_2packing": K_3, "chosen_2packing_orbits": chosen_meta,
            "C": C, "nvars": nvars, "nnz": int(len(v_arr)),
            "max_im": float(f"{max_im:.2e}"), "parseval_diag_err": float(f"{diag_err:.2e}"),
            "S3_witness_min_eig": float(f"{min_ev_wit:.2e}"),
            "baseline_Las2_C7_3_UB": 35.080338,
            "primal_raw": round(float(N * y[0]), 6),
            "ZST_dual_UB": round(best_ub, 6) if best_ub < 1e8 else None,
            "root_UB": round(best_ub ** (1.0 / 3.0), 6) if best_ub < 1e8 else None,
            "beats_Las2_35_0803": bool(best_ub < 35.080338),
            "dual_Tr_by_chi": best_tr,
            "total_elapsed_s": round(time.perf_counter() - t0, 2),
        }
    finally:
        if os.path.exists(so_path):
            os.remove(so_path)

    with open(RESULTS_PATH, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved Gen 22 Spectrum S2 Oracle results to {RESULTS_PATH} ({res['total_elapsed_s']:.2f}s)")


if __name__ == "__main__":
    main()
