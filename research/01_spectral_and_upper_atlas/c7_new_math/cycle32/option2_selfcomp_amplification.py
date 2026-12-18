#!/usr/bin/env python3
"""
Cycle 32 - Step 2: Option 2 Self-Complementary Amplification on H_p x C_7^k
Implements and independently verifies:
  J_tau = union_{u in V(H_p)} P_u x P_{tau(sigma(u))} in C_7^{2k}
for any self-complementary vertex-transitive H_p (sigma: H_p -> complement(H_p))
and any independent set I in H_p x C_7^k, achieving |J| >= ceil(|I|^2 / p).

Tests:
  1. C_5 x C_7 (35 verts -> alpha(C_7^2) >= 10)
  2. C_5 x C_7^2 (245 verts -> alpha(C_7^4))
  3. P_13 x C_7^2 (637 verts -> alpha(C_7^4))
  4. C_5 x C_7^3 (1,715 verts, vartheta = 81.655 -> lifts to C_7^6! Target >= 78 -> 1217, rate 3.2663)
"""

import ctypes
import itertools
import json
import math
import os
import subprocess
import time
from collections import Counter
from pathlib import Path
import numpy as np

THETA_C7 = (7.0 * math.cos(math.pi / 7.0)) / (1.0 + math.cos(math.pi / 7.0))
CERT_DIR = Path("/home/callard/shannon/external/c7_proof_bundle/certificates")
OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle32")


def compile_c_helper():
    c_path = OUT_DIR / "search_mis.c"
    so_path = OUT_DIR / "libsearch_mis.so"
    subprocess.run(
        ["gcc", "-pipe", "-O3", "-march=native", "-fPIC", "-shared", str(c_path), "-o", str(so_path)],
        env={**os.environ, "TMPDIR": str(OUT_DIR)},
        check=True,
    )
    lib = ctypes.CDLL(str(so_path))
    lib.run_mis_ils.argtypes = [
        ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint64),
        ctypes.c_int, ctypes.c_int, ctypes.c_uint64,
        ctypes.POINTER(ctypes.c_int),
    ]
    lib.run_mis_ils.restype = ctypes.c_int
    lib.run_mis_from_seed.argtypes = [
        ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.c_int), ctypes.c_int,
        ctypes.c_int, ctypes.c_uint64,
        ctypes.POINTER(ctypes.c_int),
    ]
    lib.run_mis_from_seed.restype = ctypes.c_int
    return lib


def adj_c5():
    A = np.zeros((5, 5), dtype=np.int8)
    for i in range(5):
        A[i, (i + 1) % 5] = 1
        A[i, (i - 1) % 5] = 1
    sigma = [int((2 * u) % 5) for u in range(5)]
    aut = [[int((u + s) % 5) for u in range(5)] for s in range(5)]
    return A, sigma, aut


def adj_paley13():
    # Quadratic residues mod 13: 1, 3, 4, 9, 10, 12
    qr = {pow(x, 2, 13) for x in range(1, 13)}
    A = np.zeros((13, 13), dtype=np.int8)
    for i in range(13):
        for j in range(13):
            if i != j and ((i - j) % 13) in qr:
                A[i, j] = 1
    # 2 is a quadratic non-residue mod 13 -> sigma(u) = 2u mod 13 is anti-isomorphism!
    sigma = [int((2 * u) % 13) for u in range(13)]
    aut = [[int((u + s) % 13) for u in range(13)] for s in range(13)]
    return A, sigma, aut


def adj_c7_pow(k):
    pts = np.array(list(itertools.product(range(7), repeat=k)), dtype=int)
    d = np.abs(pts[:, None, :] - pts[None, :, :])
    d = np.minimum(d, 7 - d)
    adj = (d.max(axis=-1) <= 1).astype(np.int8)
    np.fill_diagonal(adj, 0)
    return pts, adj


def adj_strong_prod(A, B):
    nA, nB = A.shape[0], B.shape[0]
    IA = A.astype(np.int8) + np.eye(nA, dtype=np.int8)
    IB = B.astype(np.int8) + np.eye(nB, dtype=np.int8)
    return (np.kron(IA, IB) - np.eye(nA * nB, dtype=np.int8)).astype(np.int8)


def to_bitset(adj):
    N = adj.shape[0]
    W = (N + 63) // 64
    bs = np.zeros((N, W), dtype=np.uint64)
    for i in range(N):
        nz = np.where(adj[i] > 0)[0]
        for j in nz:
            bs[i, j >> 6] |= np.uint64(1 << (j & 63))
    return bs, W


def verify_indep_adj(verts, adj):
    v = np.array(verts, dtype=int)
    assert len(v) == len(set(v.tolist())), "Duplicate vertices!"
    sub = adj[np.ix_(v, v)]
    assert np.all(sub == 0), "Edge found inside claimed independent set!"


def verify_c7k_pts_indep(pts):
    """100% independent verification directly from Z_7^k coordinates (without trusting adj matrix)."""
    # Deduplicate check
    N = len(pts)
    tup_set = set(map(tuple, pts.tolist()))
    assert len(tup_set) == N, f"Duplicate points in lifted set: {len(tup_set)} != {N}"
    # Pairwise check in Z_7^k
    for i in range(N):
        d = np.abs(pts[i + 1:] - pts[i])
        d = np.minimum(d, 7 - d)
        assert np.all(d.max(axis=1) >= 2), f"Conflict detected at row {i}!"


def lift_selfcomp(verts_prod, p, nG, g_pts, sigma, aut_list):
    """
    Given independent set verts_prod in V(H_p x G), slice by u in 0..p-1,
    pick best tau in aut_list maximizing |J_tau| = sum_u |P_u| * |P_{tau(sigma(u))}|,
    and construct explicit coordinates in C_7^{2k}.
    """
    slices = [[] for _ in range(p)]
    for v in verts_prod:
        u = v // nG
        x = v % nG
        slices[u].append(x)

    best_tau = None
    best_size = -1
    for tau in aut_list:
        sz = sum(len(slices[u]) * len(slices[tau[sigma[u]]]) for u in range(p))
        if sz > best_size:
            best_size = sz
            best_tau = tau

    # Verify theoretical guarantee |J| >= ceil(|I|^2 / p)
    M = len(verts_prod)
    assert best_size >= (M * M + p - 1) // p

    lifted_pts = []
    for u in range(p):
        Pu = slices[u]
        Qv = slices[best_tau[sigma[u]]]
        for x in Pu:
            gx = g_pts[x]
            for y in Qv:
                gy = g_pts[y]
                lifted_pts.append(np.concatenate([gx, gy]))
    lifted_arr = np.array(lifted_pts, dtype=int)
    verify_c7k_pts_indep(lifted_arr)
    return lifted_arr, [len(s) for s in slices], slices


def solve_graph(lib, A_H, sigma_H, aut_H, k_c7, name, n_restarts=40, n_ils=800, seed_lists=None):
    p = A_H.shape[0]
    g_pts, A_G = adj_c7_pow(k_c7)
    nG = len(g_pts)
    A_prod = adj_strong_prod(A_H, A_G)
    N = A_prod.shape[0]
    bs, W = to_bitset(A_prod)
    bs_ptr = bs.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64))
    out_buf = (ctypes.c_int * N)()

    t0 = time.time()
    best_verts = []

    # Random ILS restarts
    sz = lib.run_mis_ils(N, W, bs_ptr, n_restarts, n_ils, 20261203 + k_c7 * 100 + p, out_buf)
    best_verts = [int(out_buf[i]) for i in range(sz)]

    # Structured seeds if provided
    if seed_lists:
        for s_idx, sverts in enumerate(seed_lists):
            s_arr = (ctypes.c_int * len(sverts))(*sverts)
            sz2 = lib.run_mis_from_seed(N, W, bs_ptr, s_arr, len(sverts), max(400, n_ils // 2), 9991 + s_idx, out_buf)
            if sz2 > len(best_verts):
                best_verts = [int(out_buf[i]) for i in range(sz2)]

    dt = time.time() - t0
    verify_indep_adj(best_verts, A_prod)
    lifted_pts, slice_lens, slices = lift_selfcomp(best_verts, p, nG, g_pts, sigma_H, aut_H)
    M = len(best_verts)
    Jsz = len(lifted_pts)
    rate_2k = Jsz ** (1.0 / (2 * k_c7))
    ratio_th = Jsz / (THETA_C7 ** (2 * k_c7))
    print(
        f"[{name}] N={N:4d}: found |I|={M:3d} (slices={slice_lens}) -> "
        f"LIFTED C_7^{2*k_c7}: |J|={Jsz:4d} (ceil(M^2/{p})={(M*M+p-1)//p}), "
        f"rate={rate_2k:.5f}, ratio/th={ratio_th:.5f} [{dt:.2f}s] VERIFIED!"
    )
    return {
        "name": name, "N": N, "p": p, "k_c7": k_c7,
        "M": M, "slice_lens": slice_lens,
        "lifted_J": Jsz, "rate_2k": rate_2k, "ratio_theta": ratio_th,
        "best_verts": best_verts,
    }


def make_c5_c7_3_seeds():
    """
    Construct structured seeds for C_5 x C_7^3 (1,715 vertices):
      1. 5 copies of I_3 (33) shifted along Z_7^3 (keeping maximal greedy union)
      2. Continuous-torus lattices in T_{2.5} x T_{3.5}^3 floored to Z_5 x Z_7^3!
         Note: in Z_5 x Z_7^3, 5 vertices x 343 = 1715; target vartheta = 81.655!
    """
    pts3 = np.array(json.load(open(CERT_DIR / "witness_k3_33.json"))["words"], dtype=int)
    def idx3(v):
        return int(v[0] * 49 + v[1] * 7 + v[2])

    seeds = []
    rng = np.random.default_rng(77)
    # Seed 1: Shifted I_3 copies across C_5 with cyclic step s in Z_7^3
    # Actually only non-adjacent C_5 vertices need separation,Wait: in C_5 x G,
    # adjacent C_5 vertices u, u+1 MUST be completely separated in C_7^3!
    # Look at u=0,2: they are non-adjacent in C_5, so P_0 and P_2 CAN overlap!
    # Try: put full I_3 on u=0 (33), shift of I_3 on u=2? Look: u=0 and u=2 are NON-ADJACENT!
    # Wait: if we put I_3 at u=0 and I_3 at u=2 (66 vertices!), then u=1 is blocked by BOTH 0 and 2,
    # u=3 is blocked by 2, u=4 is blocked by 0 -> gives 33 + 33 + remaining!
    # Let's add 15 seeds of (I_3 on u=0, I_3 + v on u=2) plus 15 seeds of lattice in T_5 x T_7^3!
    for s in range(15):
        v = rng.integers(0, 7, size=3)
        s_verts = [idx3(p) for p in pts3] + [2 * 343 + idx3((p + v) % 7) for p in pts3]
        seeds.append(s_verts)

    # Seed 2: 4D Lattice-floored seeds in Z_5 x Z_7^3 (cyclic lattices in [0, 5) x [0, 7)^3)
    # In T_5 x T_7^3, conflict box has width 2 in every coordinate (since 5/2 = 2.5 -> |dx|_5 <= 1 -> < 2; |dy|_7 <= 1 -> < 2)!
    # So cyclic lattice generated by (5/M * g0, 7/M * g1, 7/M * g2, 7/M * g3) for M in 76..86, floored!
    _, A_G3 = adj_c7_pow(3)
    A_c5, _, _ = adj_c5()
    A_full = adj_strong_prod(A_c5, A_G3)
    for M in [78, 80, 82, 85]:
        for _ in range(5):
            g0 = int(rng.integers(1, M))
            g1, g2, g3 = [int(x) for x in rng.integers(1, M, size=3)]
            t = np.arange(M)
            c0 = np.floor(((t * g0) % M) * (5.0 / M) + rng.random()).astype(int) % 5
            c1 = np.floor(((t * g1) % M) * (7.0 / M) + rng.random()).astype(int) % 7
            c2 = np.floor(((t * g2) % M) * (7.0 / M) + rng.random()).astype(int) % 7
            c3 = np.floor(((t * g3) % M) * (7.0 / M) + rng.random()).astype(int) % 7
            verts = (c0 * 343 + c1 * 49 + c2 * 7 + c3).tolist()
            # Filter greedily to valid independent set
            kept = []
            for v in verts:
                if all(A_full[v, u] == 0 and v != u for u in kept):
                    kept.append(v)
            seeds.append(kept)
    return seeds


def analyze_5_slice_anatomy(res_dict):
    print("\n--- 5-Slice Anatomy of Best C_5 x C_7^3 Independent Set ---")
    verts = res_dict["best_verts"]
    nG = 343
    slices = [[] for _ in range(5)]
    for v in verts:
        u = v // nG
        x = v % nG
        pt = (x // 49, (x % 49) // 7, x % 7)
        slices[u].append(pt)
    for u in range(5):
        arr = np.array(slices[u], dtype=int)
        # Check pairwise intersections with other slices
        overlaps = [len(set(slices[u]) & set(slices[w])) for w in range(5)]
        # Check max translation overlap with I_3 (33)
        pts3 = np.array(json.load(open(CERT_DIR / "witness_k3_33.json"))["words"], dtype=int)
        s3 = set(map(tuple, pts3.tolist()))
        max_shift_ov = 0
        for sh in itertools.product(range(7), repeat=3):
            sh_set = {tuple((p[t] + sh[t]) % 7 for t in range(3)) for p in pts3}
            ov = len(sh_set & set(slices[u]))
            if ov > max_shift_ov:
                max_shift_ov = ov
        print(f"  Slice P_{u} (|P_{u}|={len(slices[u]):2d}): overlaps={overlaps}, max_shift_ov_with_I3={max_shift_ov}")


def main():
    lib = compile_c_helper()
    print("=" * 72)
    print("CYCLE 32 STEP 2: Self-Complementary Amplification Search & Verification")
    print("=" * 72)

    A5, s5, aut5 = adj_c5()
    A13, s13, aut13 = adj_paley13()

    r1 = solve_graph(lib, A5, s5, aut5, 1, "C_5 x C_7", n_restarts=20, n_ils=200)
    r2 = solve_graph(lib, A5, s5, aut5, 2, "C_5 x C_7^2", n_restarts=40, n_ils=800)
    r3 = solve_graph(lib, A13, s13, aut13, 2, "P_13 x C_7^2", n_restarts=40, n_ils=800)

    # Thorough deep search on C_5 x C_7^3 (1,715 vertices)!
    seeds = make_c5_c7_3_seeds()
    print(f"\nRunning deep ILS on C_5 x C_7^3 (1,715 verts) with 120 restarts x 2500 ILS + {len(seeds)} structured seeds...")
    r4 = solve_graph(lib, A5, s5, aut5, 3, "C_5 x C_7^3", n_restarts=120, n_ils=2500, seed_lists=seeds)
    analyze_5_slice_anatomy(r4)

    # Save JSON summary (without bulky full vertex lists for small file, except keep best C_5 x C_7^3!)
    out = {
        "C5_x_C7": {k: v for k, v in r1.items() if k != "best_verts"},
        "C5_x_C7_2": {k: v for k, v in r2.items() if k != "best_verts"},
        "P13_x_C7_2": {k: v for k, v in r3.items() if k != "best_verts"},
        "C5_x_C7_3": r4,
    }
    out_path = OUT_DIR / "option2_selfcomp_results.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved Step 2 results to {out_path}")


if __name__ == "__main__":
    main()
