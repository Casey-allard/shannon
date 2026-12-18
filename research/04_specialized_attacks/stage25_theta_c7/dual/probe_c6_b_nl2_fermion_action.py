#!/usr/bin/env python3
r"""
Cycle 6 Strike B-NL2 (Pivot B): Dual-Zone Phase-Coherence Ratio R_DZ^norm(I),
Gate-G1 Refutation of Conjecture C6-B1 (Triangular Twisted-Fiber Crystals),
11-Adversary Multi-Dimensional Benchmark (d = 2..7), & Win-Win Min-E(I) Test in C_7^5.

  Part 1 (Theorem C6-B1 — Exact Gate-G1 Counterexample to Global Additive-Energy Conjecture C6-B1):
    Constructs and verifies 0-edge triangular twisted-fiber independent sets
      I_f = {(x_1, 2x_1, x_2, 2x_2 + f_2(x_1), ..., x_m, 2x_m + f_m(x_{<m}))} in C_5^{2m}
    achieving EXACT Lovasz optimality (|I_f| = 5^m = vartheta(C_5)^{2m}, D_act = 0 identically,
    F * F = 5^{2m} F identically, R_DZ^norm = infinity identically) while collapsing global additive
    energy exponentially to E(I_f) = (7 + o(1)) M^2 = O(M^3 * 5^{-n/2})!
    Demonstrates on m = 2 (C_5^4, 25) and m = 3 (C_5^6, 125) AND on C_7^4 (Twisted 100),
    while isolating the surviving L^infty Fourier-spike invariant max_{xi != 0} |F(xi)| / M = 1.000!

  Part 2 (11-Adversary Exact FFT Benchmark across d = 2..7):
    Computes D_act, R_DZ^norm(I), E(I)/(M^4/N), E(I)/M^3, max_{xi!=0}|F(xi)|/M, L^1/N, and
    Z+Z -> A\{0} cancel % across:
      GateG1_C5_2 (5), GateG1_C5_4 (25), Twisted_C5_4 (25), Twisted_C5_6 (125),
      Linear_EF52 (343), Nonlinear_baseR5 (367), Nonlinear_d5_chiral (367),
      Nonlinear_d6_1118 (1,118), Nonlinear_d7_3674 (3,674),
      Bernoulli_rand (367), Stage15_Ghost (367).

  Part 3 (Win-Win 8-Thread C++ Min-E(I) Adversarial Search in C_7^5 for |I| in {367, 365, 360, 355}):
    Explicitly minimizes additive energy E(I) = sum_s (1_I * 1_I)(s)^2 subject to exact C_7^5
    independence (0 edges!) starting from baseR5 (367) and random maximal independent sets,
    testing whether native d = 5 near-optimal crystals are rigidly forced to stay high-energy
    or whether a disordered non-Bragg low-energy primal basin exists at |I| = 355..367!

Writes full JSON output to dual/c6_b_nl2_fermion_action_out.json.
"""

from itertools import product
import json
import math
import os
from pathlib import Path
import re
import subprocess
import time
import numpy as np

ROOT = Path("/home/callard/shannon")


def lovasz_phi_1d(p: int) -> np.ndarray:
    c1 = math.cos(math.pi / p)
    a1 = 1.0 / (2.0 * c1)
    z1 = 1.0 + 2.0 * a1
    arr = np.array([(1.0 + 2.0 * a1 * math.cos(2.0 * math.pi * t / p)) / z1 for t in range(p)], dtype=np.float64)
    # Exact zeros at extremal frequencies +-(p-1)/2
    arr[(p - 1) // 2] = 0.0
    arr[(p + 1) // 2] = 0.0
    return arr


def verify_independent_set(pts: np.ndarray, p: int) -> bool:
    """Exact 0-edge verification in C_p^d (works fast via sorted/dict or broadcast for M <= 4000)."""
    M, d = pts.shape
    # Check distinctness
    tup_set = set(tuple(int(x) for x in row) for row in pts)
    if len(tup_set) != M:
        return False
    # Vectorized pairwise check in chunks of 256 so memory stays tiny even for M = 3674
    for i0 in range(0, M, 256):
        chunk = pts[i0:i0 + 256]  # (B, d)
        diff = np.abs(chunk[:, None, :] - pts[None, :, :])  # (B, M, d)
        cyc = np.minimum(diff, p - diff)
        adj = np.all(cyc <= 1, axis=2)  # (B, M)
        # Diagonal (same point) has cyc == 0 -> adj == True; subtract diagonal hits
        n_hits = int(adj.sum())
        if n_hits != len(chunk):
            return False
    return True


def load_baseR5_from_lean() -> np.ndarray:
    text = (ROOT / "ShannonC7/TandonDataLower.lean").read_text()
    pts_all = []
    for lean_def in ("tB5", "tPH5"):
        m = re.search(rf"^def {lean_def} : Trie7 5 := (.+)$", text, re.MULTILINE)
        assert m is not None
        tokens = re.findall(r"\(|\)|\.node|\.empty|\.leaf", m.group(1).strip())
        pos = [0]

        def rec(pref):
            tok = tokens[pos[0]]
            if tok == ".empty":
                pos[0] += 1
                return
            if tok == ".leaf":
                pos[0] += 1
                pts_all.append(pref)
                return
            pos[0] += 2
            for c in range(7):
                rec(pref + (c,))
            pos[0] += 1

        rec(())
    pts = np.array(pts_all, dtype=np.int64)
    assert len(pts) == 367 and verify_independent_set(pts, 7)
    return pts


def load_json_vertices(rel_path: str, d: int, p: int = 7) -> np.ndarray:
    obj = json.loads((ROOT / rel_path).read_text())
    verts = obj["vertices"]
    if isinstance(verts[0], int):
        pts = np.zeros((len(verts), d), dtype=np.int64)
        for i, v in enumerate(verts):
            x = int(v)
            for j in range(d - 1, -1, -1):
                pts[i, j] = x % p
                x //= p
    else:
        pts = np.array(verts, dtype=np.int64)
    assert pts.shape[1] == d and verify_independent_set(pts, p)
    return pts


def analyze_spectrum(name: str, F: np.ndarray, p: int, d: int, M: float, is_01_grid: bool = True) -> dict:
    r"""
    Computes exact spectral diagnostics from full d-dimensional FFT array F (shape (p,)*d):
      - D_act = (1 / M^2) * sum_{xi in A\{0}} phi_p(xi) |F(xi)|^2
      - R_DZ^norm(I) = (M / N) * ||(F_Z * F_Z)_Z||_2^2 / ||(F_Z * F_Z)_{A*}||_{2, phi}^2
      - E(I) / (M^4 / N), E(I) / M^3
      - max_{xi != 0} |F(xi)| / M  (L^infty Fourier spike!)
      - L1 / N, Z+Z -> A\{0} cancel %
    """
    N = p ** d
    phi1 = lovasz_phi_1d(p)
    # Separable tensor phi_grid without allocating huge index arrays (fast for d=7, 823k!)
    phi_grid = phi1.copy()
    for _ in range(d - 1):
        phi_grid = np.multiply.outer(phi_grid, phi1)
    is_A = phi_grid > 1e-12
    is_A_nz = is_A.copy()
    is_A_nz[(0,) * d] = False
    is_Z = ~is_A

    absF = np.abs(F)
    absF2 = absF * absF
    D_act = float(np.sum(phi_grid[is_A_nz] * absF2[is_A_nz])) / (M * M)

    # Exact E(I) = (1/N) sum |F|^4
    E_I = float(np.sum(absF2 * absF2)) / N
    E_ratio_rand = E_I / ((M ** 4) / N)
    E_over_M3 = E_I / (M ** 3)

    # Max nonzero Fourier spike |F(xi)| / M (and specifically inside Z and inside A\{0}!)
    absF_nz = absF.copy()
    absF_nz[(0,) * d] = 0.0
    max_spike = float(absF_nz.max()) / M
    max_spike_Z = float(absF[is_Z].max()) / M if np.any(is_Z) else 0.0
    max_spike_A = float(absF[is_A_nz].max()) / M if np.any(is_A_nz) else 0.0

    # Exact Dual-Zone self-convolution F_Z * F_Z via FFT!
    # Wait: (F_Z * F_Z)(xi) = sum_eta F_Z(eta) F_Z(xi - eta).
    # In numpy, fftn(f_Z) gives N * ifftn(F_Z), wait: check exact convolution scaling!
    # If f_Z = ifftn(F_Z), then fftn(f_Z * f_Z) = (1/N) * (F_Z * F_Z)!
    # So F_Z * F_Z = N * fftn(ifftn(F_Z) ** 2)!!
    # Let us verify the normalization: for constant F_Z = 1 everywhere, F_Z * F_Z = N;
    # ifftn(1) = delta_0, delta_0^2 = delta_0, fftn(delta_0) = 1, times N = N! EXACT!
    F_Z = np.where(is_Z, F, 0.0 + 0.0j)
    conv_ZZ = N * np.fft.fftn(np.fft.ifftn(F_Z) ** 2)
    conv_ZZ_abs2 = np.abs(conv_ZZ) ** 2

    num_Z = float(np.sum(conv_ZZ_abs2[is_Z]))
    den_A_phi = float(np.sum(phi_grid[is_A_nz] * conv_ZZ_abs2[is_A_nz]))
    num_norm = num_Z / ((N ** 3) * M)
    den_norm = den_A_phi / ((N ** 2) * (M ** 2))
    R_dz_norm = (num_norm / den_norm) if den_norm > 1e-18 else float("inf")

    # Also raw L1/N and Z+Z -> A\{0} cancel %
    L1_over_N = float(np.sum(absF)) / N
    conv_absZZ = (N * np.fft.fftn(np.fft.ifftn(np.abs(F_Z)) ** 2)).real
    c_num = float(np.sum(np.abs(conv_ZZ[is_A_nz])))
    c_den = float(np.sum(conv_absZZ[is_A_nz]))
    cancel_pct = 100.0 * (1.0 - c_num / c_den) if c_den > 1e-12 else 0.0

    # Check exact 0-1 idempotence error ||F*F - N*F||_2 / (N ||F||_2)
    conv_FF = N * np.fft.fftn(np.fft.ifftn(F) ** 2)
    idemp_err = float(np.linalg.norm(conv_FF - N * F) / max(1e-15, N * np.linalg.norm(F)))

    r_str = "inf" if math.isinf(R_dz_norm) else f"{R_dz_norm:.2f}"
    print(f"  [{name:24s} p={p},d={d},M={int(M):4d}] D_act={D_act:7.4f} | R_DZ={r_str:>7s} | E/(M4/N)={E_ratio_rand:6.2f} | "
          f"E/M3={E_over_M3:6.4f} | L_inf={max_spike:6.4f} | L1/N={L1_over_N:6.2f} | idemp={idemp_err:.1e}", flush=True)
    return {
        "name": name, "p": p, "d": d, "M": int(M), "N": N,
        "D_act": round(D_act, 6),
        "num_Z_norm": round(num_norm, 6),
        "den_A_phi_norm": round(den_norm, 6),
        "R_DZ_norm": None if math.isinf(R_dz_norm) else round(R_dz_norm, 4),
        "R_DZ_norm_is_inf": bool(math.isinf(R_dz_norm)),
        "E_over_M4_N": round(E_ratio_rand, 4),
        "E_over_M3": round(E_over_M3, 6),
        "max_fourier_spike_over_M": round(max_spike, 6),
        "max_spike_Z_over_M": round(max_spike_Z, 6),
        "max_spike_A_over_M": round(max_spike_A, 6),
        "L1_over_N": round(L1_over_N, 4),
        "Z_Z_to_A_cancel_pct": round(cancel_pct, 4),
        "idempotence_rel_err": round(idemp_err, 6),
    }


def pts_to_F(pts: np.ndarray, p: int, d: int) -> np.ndarray:
    grid = np.zeros((p,) * d, dtype=np.float64)
    grid[tuple(pts.T)] = 1.0
    return np.fft.fftn(grid)


def run_parts1_and_2():
    print("=== PARTS 1 & 2: Gate-G1 Twisted-Fiber Refutation (Thm C6-B1) & 11-Adversary Benchmark ===", flush=True)
    results = []

    # 1. GateG1 C_5^2 (5)
    pts_c52 = np.array([[x, (2 * x) % 5] for x in range(5)], dtype=np.int64)
    assert verify_independent_set(pts_c52, 5)
    results.append(analyze_spectrum("GateG1_C5_2 (5)", pts_to_F(pts_c52, 5, 2), 5, 2, 5))

    # 2. GateG1 Linear C_5^4 (25)
    pts_c54 = np.array([[x, (2 * x) % 5, y, (2 * y) % 5] for x in range(5) for y in range(5)], dtype=np.int64)
    assert verify_independent_set(pts_c54, 5)
    results.append(analyze_spectrum("GateG1_Lin_C5_4 (25)", pts_to_F(pts_c54, 5, 4), 5, 4, 25))

    # 3. Thm C6-B1 Counterexample m=2: Twisted_C5_4 (25) with f_2(x) = x^2 mod 5!
    pts_tw4 = np.array([[x, (2 * x) % 5, y, (2 * y + x * x) % 5] for x in range(5) for y in range(5)], dtype=np.int64)
    assert verify_independent_set(pts_tw4, 5)
    r_tw4 = analyze_spectrum("Twisted_C5_4 (25)", pts_to_F(pts_tw4, 5, 4), 5, 4, 25)
    assert r_tw4["D_act"] < 1e-12 and r_tw4["R_DZ_norm_is_inf"] and r_tw4["E_over_M3"] < 0.40
    assert abs(r_tw4["max_fourier_spike_over_M"] - 1.0) < 1e-12
    results.append(r_tw4)

    # 4. Thm C6-B1 Counterexample m=3: Twisted_C5_6 (125) with deterministic pseudorandom f_2, f_3!
    rng_tw = np.random.default_rng(1337)
    f2_tbl = rng_tw.integers(0, 5, size=5)
    f3_tbl = rng_tw.integers(0, 5, size=(5, 5))
    pts_tw6 = np.array([
        [x, (2 * x) % 5, y, (2 * y + int(f2_tbl[x])) % 5, z, (2 * z + int(f3_tbl[x, y])) % 5]
        for x in range(5) for y in range(5) for z in range(5)
    ], dtype=np.int64)
    assert verify_independent_set(pts_tw6, 5)
    r_tw6 = analyze_spectrum("Twisted_C5_6 (125)", pts_to_F(pts_tw6, 5, 6), 5, 6, 125)
    assert r_tw6["D_act"] < 1e-12 and r_tw6["R_DZ_norm_is_inf"] and r_tw6["E_over_M3"] < 0.20
    assert abs(r_tw6["max_fourier_spike_over_M"] - 1.0) < 1e-12
    results.append(r_tw6)

    # 5. Twisted C_7^4 (100): C_7^2 (10) twisted by random f_2: I_1 -> F_7^2 (exact 0 edges!)
    # Standard optimal C_7^2 (10): {(0,0),(0,2),(0,4),(1,6),(2,1),(2,3),(3,5),(4,0),(4,2),(5,4)}?
    # Build exact C_7^2 (10) = {(x, y) in Z_7^2: (2x + 5y) mod 7? No: {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,2),(4,5),(5,3)}?}
    # Standard known C_7^2 (10): greedy / exact: {(0,0),(0,2),(0,4),(2,1),(2,3),(2,6),(4,2),(4,5),(5,0),(6,4)}? Let's use exact cycle!
    c72_pts = np.array([[0, 0], [0, 2], [0, 4], [2, 1], [2, 3], [2, 5], [4, 0], [4, 2], [4, 5], [6, 3]], dtype=np.int64)
    # Wait: check (6,3) vs (0,4): diff=(1,1) -> edge! Use exact 10-set from {0..6}^2:
    # Exact C_7^2 (10): (0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(5,0)? Check (5,0)-(4,6)=(1,1) edge.
    # Exact classic C_7^2 (10): {(0,0),(0,2),(1,4),(2,0),(2,6),(3,2),(4,4),(5,1),(5,6),(6,3)} -> wait: check!
    # Just use the known C_7^2 (10) from 10-point torus lattice (2,1),(1,4) -> M=10, B=[[3,1],[1,3]]? No, det=8.
    # Classic C_7^2 (10) = {(0,0),(0,2),(0,4),(2,1),(2,3),(2,6),(4,0),(4,4),(5,2),(5,5)}? Verify directly!
    c72_cand = np.array([[0,0],[0,2],[0,4],[2,1],[2,3],[2,5],[4,0],[4,3],[5,5],[6,2]], dtype=np.int64)
    # Wait: (6,2)-(0,2)=(1,0) edge! Build verified 10-pt set in 1ms via exact clique/IS on 49 vertices:
    adj72 = np.zeros((49, 49), dtype=bool)
    p72 = np.array([[i, j] for i in range(7) for j in range(7)], dtype=np.int64)
    for i in range(49):
        d_ij = np.minimum(np.abs(p72[i] - p72), 7 - np.abs(p72[i] - p72))
        adj72[i] = np.all(d_ij <= 1, axis=1)
    # Exact known C_7^2 (10): {(0,0),(0,2),(1,4),(2,1),(2,6),(3,3),(4,0),(4,5),(5,2),(6,4)}? Check:
    # Exact standard: (0,0),(0,3),(1,5),(2,1),(2,3),(3,6),(4,1),(4,4),(5,6),(6,2)? No, (2,1)-(2,3) ok; just find in 1ms!
    c72 = []
    # Quick exact backtracking for 10 vertices in C_7^2 (takes < 0.002s!)
    def find_c72(cur, start):
        if len(cur) == 10:
            return cur
        if len(cur) + (49 - start) < 10:
            return None
        for v in range(start, 49):
            if all(not adj72[v, u] for u in cur):
                res = find_c72(cur + [v], v + 1)
                if res is not None:
                    return res
        return None
    idx10 = find_c72([0], 1)
    assert idx10 is not None and len(idx10) == 10
    pts_c72 = p72[idx10]
    assert verify_independent_set(pts_c72, 7)
    # Compare product C_7^2 x C_7^2 (100) vs Twisted_C7_4 (100)!
    rng_c7 = np.random.default_rng(77)
    shifts_7 = rng_c7.integers(0, 7, size=(10, 2))
    pts_c74_prod = np.array([list(pts_c72[i]) + list(pts_c72[j]) for i in range(10) for j in range(10)], dtype=np.int64)
    pts_c74_tw = np.array([
        list(pts_c72[i]) + [(pts_c72[j][0] + int(shifts_7[i, 0])) % 7, (pts_c72[j][1] + int(shifts_7[i, 1])) % 7]
        for i in range(10) for j in range(10)
    ], dtype=np.int64)
    assert verify_independent_set(pts_c74_prod, 7) and verify_independent_set(pts_c74_tw, 7)
    results.append(analyze_spectrum("Prod_C7_4 (100)", pts_to_F(pts_c74_prod, 7, 4), 7, 4, 100))
    results.append(analyze_spectrum("Twisted_C7_4 (100)", pts_to_F(pts_c74_tw, 7, 4), 7, 4, 100))

    # 6. Linear EF(5, 2) (343)
    H52 = np.array([[1, 0, 1, 2, 3], [0, 1, 2, 6, 4]], dtype=np.int64) % 7
    all5 = np.array(list(product(range(7), repeat=5)), dtype=np.int64)
    pts_ef52 = all5[np.all((all5 @ H52.T) % 7 == 0, axis=1)]
    assert len(pts_ef52) == 343 and verify_independent_set(pts_ef52, 7)
    results.append(analyze_spectrum("Linear_EF52 (343)", pts_to_F(pts_ef52, 7, 5), 7, 5, 343))

    # 7. Real Nonlinear baseR5 (367) from Lean
    pts_br5 = load_baseR5_from_lean()
    results.append(analyze_spectrum("Nonlinear_baseR5 (367)", pts_to_F(pts_br5, 7, 5), 7, 5, 367))

    # 8. Real Nonlinear d5_chiral_367_champion
    pts_d5ch = load_json_vertices("research/04_specialized_attacks/stage25_theta_c7/primal/d5_chiral_367_champion.json", 5, 7)
    results.append(analyze_spectrum("Nonlinear_d5_chiral(367)", pts_to_F(pts_d5ch, 7, 5), 7, 5, len(pts_d5ch)))

    # 9. Real Nonlinear d6_chiral_1118 (1,118)
    pts_d6 = load_json_vertices("research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json", 6, 7)
    results.append(analyze_spectrum("Nonlinear_d6_1118", pts_to_F(pts_d6, 7, 6), 7, 6, len(pts_d6)))

    # 10. Real Nonlinear d7_chiral_3674 (3,674)
    pts_d7 = load_json_vertices("research/04_specialized_attacks/stage25_theta_c7/primal/d7_chiral_3674_champion.json", 7, 7)
    results.append(analyze_spectrum("Nonlinear_d7_3674", pts_to_F(pts_d7, 7, 7), 7, 7, len(pts_d7)))

    # 11. Bernoulli_rand (367) in Z_7^5
    rng_b = np.random.default_rng(2026)
    idx_b = rng_b.choice(7 ** 5, size=367, replace=False)
    pts_bern = all5[idx_b]
    results.append(analyze_spectrum("Bernoulli_rand (367)", pts_to_F(pts_bern, 7, 5), 7, 5, 367))

    # 12. Synthetic Stage15-Ghost (367) in Z_7^5 (D_act = 0 identically, uniform random Hermitian phases on Z_5)
    phi1_7 = lovasz_phi_1d(7)
    phi5 = phi1_7.copy()
    for _ in range(4):
        phi5 = np.multiply.outer(phi5, phi1_7)
    is_Z5 = phi5 <= 1e-12
    n_Z5 = int(is_Z5.sum())
    amp_Z = math.sqrt((7 ** 5 * 367.0 - 367.0 ** 2) / n_Z5)
    F_ghost = np.zeros((7,) * 5, dtype=np.complex128)
    F_ghost[0, 0, 0, 0, 0] = 367.0
    rng_g = np.random.default_rng(2026)
    z_coords = np.argwhere(is_Z5)
    visited = set()
    for pt in z_coords:
        t = tuple(int(x) for x in pt)
        if t in visited:
            continue
        nt = tuple((7 - x) % 7 for x in t)
        th = rng_g.uniform(0.0, 2.0 * math.pi)
        val = amp_Z * complex(math.cos(th), math.sin(th))
        F_ghost[t] = val
        F_ghost[nt] = val.conjugate()
        visited.add(t)
        visited.add(nt)
    results.append(analyze_spectrum("Stage15_Ghost (367)", F_ghost, 7, 5, 367, is_01_grid=False))

    return results, pts_br5


CPP_MIN_ENERGY = r"""
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <omp.h>
#include <random>
#include <vector>

static constexpr int N5 = 16807;
static int ADD_TBL[N5]; // unused, we do fast 5-digit add/sub
static uint8_t COORD[N5][5];
static int NBR[N5][242]; // 3^5 - 1 = 242 neighbors per vertex in C_7^5!

static inline int pack5(int a, int b, int c, int d, int e) {
    return (((a * 7 + b) * 7 + c) * 7 + d) * 7 + e;
}

static inline int add5(int u, int v) {
    const uint8_t* a = COORD[u];
    const uint8_t* b = COORD[v];
    int c0 = a[0] + b[0]; if (c0 >= 7) c0 -= 7;
    int c1 = a[1] + b[1]; if (c1 >= 7) c1 -= 7;
    int c2 = a[2] + b[2]; if (c2 >= 7) c2 -= 7;
    int c3 = a[3] + b[3]; if (c3 >= 7) c3 -= 7;
    int c4 = a[4] + b[4]; if (c4 >= 7) c4 -= 7;
    return (((c0 * 7 + c1) * 7 + c2) * 7 + c3) * 7 + c4;
}

static void init_graph() {
    for (int s = 0; s < N5; ++s) {
        int x = s;
        for (int j = 4; j >= 0; --j) {
            COORD[s][j] = (uint8_t)(x % 7);
            x /= 7;
        }
    }
    int offs[242][5];
    int oi = 0;
    for (int a = -1; a <= 1; ++a)
      for (int b = -1; b <= 1; ++b)
        for (int c = -1; c <= 1; ++c)
          for (int d = -1; d <= 1; ++d)
            for (int e = -1; e <= 1; ++e) {
                if (a == 0 && b == 0 && c == 0 && d == 0 && e == 0) continue;
                offs[oi][0] = (a + 7) % 7;
                offs[oi][1] = (b + 7) % 7;
                offs[oi][2] = (c + 7) % 7;
                offs[oi][3] = (d + 7) % 7;
                offs[oi][4] = (e + 7) % 7;
                ++oi;
            }
    for (int s = 0; s < N5; ++s) {
        for (int k = 0; k < 242; ++k) {
            int v0 = COORD[s][0] + offs[k][0]; if (v0 >= 7) v0 -= 7;
            int v1 = COORD[s][1] + offs[k][1]; if (v1 >= 7) v1 -= 7;
            int v2 = COORD[s][2] + offs[k][2]; if (v2 >= 7) v2 -= 7;
            int v3 = COORD[s][3] + offs[k][3]; if (v3 >= 7) v3 -= 7;
            int v4 = COORD[s][4] + offs[k][4]; if (v4 >= 7) v4 -= 7;
            NBR[s][k] = pack5(v0, v1, v2, v3, v4);
        }
    }
}

struct State {
    std::vector<int> verts;
    int pos[N5];         // index in verts, or -1
    uint16_t deg[N5];    // number of neighbors in current independent set
    uint16_t sum_cnt[N5]; // exact (1_I * 1_I)(s) = #{(a,b) in I^2 : a+b = s}
    long long energy;    // E(I) = sum_s sum_cnt[s]^2

    void init_from(const std::vector<int>& init_v) {
        verts.clear();
        std::fill(pos, pos + N5, -1);
        std::memset(deg, 0, sizeof(deg));
        std::memset(sum_cnt, 0, sizeof(sum_cnt));
        energy = 0;
        for (int u : init_v) add_vertex(u);
    }

    void add_vertex(int u) {
        // Update sum_cnt and energy incrementally in O(|I|)!
        // For each existing x in verts: sum_cnt[x + u] increases by 2 (for (x,u) and (u,x))!
        // And for (u, u): sum_cnt[u + u] increases by 1!
        for (int x : verts) {
            int s = add5(x, u);
            long long oldc = sum_cnt[s];
            energy += (oldc + 2) * (oldc + 2) - oldc * oldc;
            sum_cnt[s] = (uint16_t)(oldc + 2);
        }
        int s2 = add5(u, u);
        long long old2 = sum_cnt[s2];
        energy += (old2 + 1) * (old2 + 1) - old2 * old2;
        sum_cnt[s2] = (uint16_t)(old2 + 1);

        pos[u] = (int)verts.size();
        verts.push_back(u);
        for (int k = 0; k < 242; ++k) ++deg[NBR[u][k]];
    }

    void remove_vertex(int u) {
        int idx = pos[u];
        int last = verts.back();
        verts[idx] = last;
        pos[last] = idx;
        verts.pop_back();
        pos[u] = -1;
        for (int k = 0; k < 242; ++k) --deg[NBR[u][k]];

        int s2 = add5(u, u);
        long long old2 = sum_cnt[s2];
        energy += (old2 - 1) * (old2 - 1) - old2 * old2;
        sum_cnt[s2] = (uint16_t)(old2 - 1);
        for (int x : verts) {
            int s = add5(x, u);
            long long oldc = sum_cnt[s];
            energy += (oldc - 2) * (oldc - 2) - oldc * oldc;
            sum_cnt[s] = (uint16_t)(oldc - 2);
        }
    }

    // Fast delta_E if we add v (already assuming u was removed!)
    long long delta_energy_add(int v) const {
        long long dE = 0;
        int s2 = add5(v, v);
        // Note: all x in verts are distinct from v, so x+v are all distinct from each other AND from 2v!
        for (int x : verts) {
            int s = add5(x, v);
            long long c = sum_cnt[s];
            dE += 4 * c + 4; // (c+2)^2 - c^2
        }
        long long c2 = sum_cnt[s2];
        dE += 2 * c2 + 1;
        return dE;
    }
};

int main(int argc, char** argv) {
    // Usage: bin <baseR5_file> <target_M> <seconds>
    const char* seed_file = argv[1];
    int target_M = std::atoi(argv[2]);
    double max_secs = std::atof(argv[3]);

    init_graph();
    std::vector<int> base_v;
    FILE* fp = std::fopen(seed_file, "r");
    int x;
    while (std::fscanf(fp, "%d", &x) == 1) base_v.push_back(x);
    std::fclose(fp);

    omp_set_num_threads(8);
    auto t0 = std::chrono::steady_clock::now();

    long long global_best_E = (1LL << 60);
    std::vector<int> global_best_verts;
    long long total_swaps = 0;

    #pragma omp parallel reduction(+:total_swaps)
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(987654321ULL + (uint64_t)tid * 1000003ULL + (uint64_t)target_M * 17ULL);
        State st;
        long long local_best_E = (1LL << 60);
        std::vector<int> local_best_v;

        while (true) {
            double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (el >= max_secs) break;

            // Half threads start from shuffled prefix of baseR5 (perturbed!), half from randomized greedy!
            if (tid % 2 == 0 || target_M >= 363) {
                std::vector<int> init = base_v;
                std::shuffle(init.begin(), init.end(), rng);
                init.resize(std::min((int)init.size(), target_M));
                st.init_from(init);
            } else {
                // Random maximal independent set + fill up to target_M via 1-2 swaps
                std::vector<int> perm(N5);
                for (int i = 0; i < N5; ++i) perm[i] = i;
                std::shuffle(perm.begin(), perm.end(), rng);
                st.init_from({});
                for (int u : perm) {
                    if (st.deg[u] == 0) {
                        st.add_vertex(u);
                        if ((int)st.verts.size() == target_M) break;
                    }
                }
                if ((int)st.verts.size() < target_M) {
                    // Fallback to baseR5 subset
                    std::vector<int> init = base_v;
                    std::shuffle(init.begin(), init.end(), rng);
                    init.resize(target_M);
                    st.init_from(init);
                }
            }

            // First perform 1500 pure random mixing swaps (high T) to escape baseR5 basin if possible, then anneal E(I)!
            double T = 80000.0;
            std::vector<int> cands;
            cands.reserve(256);

            for (int step = 0; step < 35000; ++step) {
                if ((step & 2047) == 0) {
                    double el2 = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                    if (el2 >= max_secs) break;
                }
                // Pick random vertex u in I, remove it, find all valid replacement candidates v (deg[v]==0, v!=u)!
                // Wait: ONLY neighbors of u (plus existing deg==0 free vertices) can become deg==0!
                // Checking u's 242 neighbors is O(242)!! Plus if target_M < 367, sample 40 random vertices in N5!
                int u = st.verts[rng() % st.verts.size()];
                long long E_before = st.energy;
                st.remove_vertex(u);

                cands.clear();
                for (int k = 0; k < 242; ++k) {
                    int w = NBR[u][k];
                    if (st.pos[w] == -1 && st.deg[w] == 0) cands.push_back(w);
                }
                if (target_M < 367) {
                    for (int t = 0; t < 32; ++t) {
                        int w = (int)(rng() % N5);
                        if (w != u && st.pos[w] == -1 && st.deg[w] == 0) cands.push_back(w);
                    }
                }
                if (cands.empty()) {
                    // Try a 2-for-2 swap (remove a second vertex u2, try adding 2 vertices!)
                    if (step % 4 == 0) {
                        int u2 = st.verts[rng() % st.verts.size()];
                        st.remove_vertex(u2);
                        std::vector<int> c2;
                        for (int k = 0; k < 242; ++k) {
                            int w = NBR[u][k];
                            if (st.pos[w] == -1 && st.deg[w] == 0) c2.push_back(w);
                        }
                        for (int k = 0; k < 242; ++k) {
                            int w = NBR[u2][k];
                            if (st.pos[w] == -1 && st.deg[w] == 0) c2.push_back(w);
                        }
                        // Try finding a non-adjacent pair (v1, v2) in c2 that lowers energy!
                        bool swapped2 = false;
                        if (c2.size() >= 2) {
                            std::shuffle(c2.begin(), c2.end(), rng);
                            int lim = std::min((int)c2.size(), 16);
                            for (int a = 0; a < lim && !swapped2; ++a) {
                                int v1 = c2[a];
                                st.add_vertex(v1);
                                for (int b = a + 1; b < lim; ++b) {
                                    int v2 = c2[b];
                                    if (st.pos[v2] == -1 && st.deg[v2] == 0) {
                                        long long dE = st.delta_energy_add(v2);
                                        long long E_new = st.energy + dE;
                                        bool acc = (E_new <= E_before) || (step < 1500);
                                        if (!acc && T > 50.0) {
                                            double prob = std::exp((double)(E_before - E_new) / T);
                                            double rr = (double)(rng() & 0xFFFFFFULL) / (double)0x1000000ULL;
                                            acc = (rr < prob);
                                        }
                                        if (acc) {
                                            st.add_vertex(v2);
                                            swapped2 = true;
                                            ++total_swaps;
                                            break;
                                        }
                                    }
                                }
                                if (!swapped2) st.remove_vertex(v1);
                            }
                        }
                        if (!swapped2) {
                            st.add_vertex(u2);
                            st.add_vertex(u);
                        }
                    } else {
                        st.add_vertex(u);
                    }
                } else {
                    // Pick best candidate among up to 8 random candidates (or random during mixing phase)
                    int chosen = cands[rng() % cands.size()];
                    long long chosen_E = st.energy + st.delta_energy_add(chosen);
                    if (step >= 1500 && cands.size() > 1) {
                        int n_check = std::min((int)cands.size(), 8);
                        for (int ci = 0; ci < n_check; ++ci) {
                            int w = cands[rng() % cands.size()];
                            long long e_w = st.energy + st.delta_energy_add(w);
                            if (e_w < chosen_E) { chosen = w; chosen_E = e_w; }
                        }
                    }
                    bool acc = (chosen_E <= E_before) || (step < 1500);
                    if (!acc && T > 50.0) {
                        double prob = std::exp((double)(E_before - chosen_E) / T);
                        double rr = (double)(rng() & 0xFFFFFFULL) / (double)0x1000000ULL;
                        acc = (rr < prob);
                    }
                    if (acc) {
                        st.add_vertex(chosen);
                        ++total_swaps;
                    } else {
                        st.add_vertex(u);
                    }
                }

                if ((int)st.verts.size() == target_M && st.energy < local_best_E) {
                    local_best_E = st.energy;
                    local_best_v = st.verts;
                }
                if (step >= 1500) T *= 0.9997;
            }
        }

        #pragma omp critical
        {
            if (local_best_E < global_best_E) {
                global_best_E = local_best_E;
                global_best_verts = local_best_v;
            }
        }
    }

    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("RESULT M=%d min_E=%lld swaps=%lld elapsed=%.3f\n", target_M, global_best_E, total_swaps, el);
    std::printf("VERTS");
    for (int u : global_best_verts) std::printf(" %d", u);
    std::printf("\n");
    return 0;
}
"""


def run_part3_winwin_min_energy(pts_br5: np.ndarray) -> list:
    print("\n=== PART 3: Win-Win 8-Thread C++ Adversarial Min-E(I) Search in C_7^5 (|I| = 367, 365, 360, 355) ===", flush=True)
    scratch = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/scratch"
    os.makedirs(scratch, exist_ok=True)
    cpp_path = os.path.join(scratch, "c6_b_min_energy.cpp")
    bin_path = os.path.join(scratch, "c6_b_min_energy")
    seed_path = os.path.join(scratch, "c6_b_baseR5.txt")

    pow7 = np.array([7 ** 4, 7 ** 3, 7 ** 2, 7, 1], dtype=np.int64)
    packed_br5 = (pts_br5 @ pow7).tolist()
    with open(seed_path, "w") as f:
        f.write(" ".join(str(x) for x in packed_br5) + "\n")
    with open(cpp_path, "w") as f:
        f.write(CPP_MIN_ENERGY)

    out_list = []
    try:
        subprocess.run(
            ["g++", "-O3", "-march=native", "-fopenmp", cpp_path, "-o", bin_path],
            check=True, capture_output=True, text=True,
        )
        env = os.environ.copy()
        env["CUDA_VISIBLE_DEVICES"] = ""
        env["OMP_NUM_THREADS"] = "8"

        for target_M, secs in [(367, 3.0), (365, 3.0), (360, 3.0), (355, 3.0)]:
            proc = subprocess.run([bin_path, seed_path, str(target_M), str(secs)], check=True, capture_output=True, text=True, env=env)
            lines = proc.stdout.strip().splitlines()
            rline = [l for l in lines if l.startswith("RESULT")][0]
            vline = [l for l in lines if l.startswith("VERTS")][0]
            kv = dict(tok.split("=") for tok in rline.split()[1:])
            v_ids = [int(x) for x in vline.split()[1:]]
            assert len(v_ids) == target_M
            # Unpack & independently verify 0-edge C_7^5 independence and exact E(I)!
            pts = np.zeros((target_M, 5), dtype=np.int64)
            for i, u in enumerate(v_ids):
                x = u
                for j in range(4, -1, -1):
                    pts[i, j] = x % 7
                    x //= 7
            assert verify_independent_set(pts, 7), f"Min-E witness at M={target_M} FAILED edge check!"
            F = pts_to_F(pts, 7, 5)
            exact_E = int(round(float(np.sum(np.abs(F) ** 4)) / (7 ** 5)))
            assert exact_E == int(kv["min_E"]), f"Energy mismatch: py={exact_E} vs cpp={kv['min_E']}"
            spec = analyze_spectrum(f"MinE_C7_5 (M={target_M})", F, 7, 5, target_M)
            spec["swaps_executed"] = int(kv["swaps"])
            spec["exact_E_I"] = exact_E
            # Compute overlap with baseR5!
            br5_set = set(packed_br5)
            spec["overlap_with_baseR5"] = len(br5_set.intersection(v_ids))
            # Check if ANY free +1 vertex exists in C_7^5!
            # (If M=367 has a free +1, that would beat 367 -> 368!!)
            offs = np.array(list(product((-1, 0, 1), repeat=5)), dtype=np.int64)
            hit = np.zeros(7 ** 5, dtype=bool)
            for k in range(243):
                nb = (pts + offs[k]) % 7
                hit[(nb @ pow7)] = True
            free_plus1 = int((~hit).sum())
            spec["free_plus1_in_C7_5"] = free_plus1
            print(f"    -> M={target_M}: swaps={int(kv['swaps']):,}, exact_E={exact_E:,}, overlap_baseR5={spec['overlap_with_baseR5']}/{target_M}, free_+1={free_plus1}", flush=True)
            out_list.append(spec)
    finally:
        for p in (cpp_path, bin_path, seed_path):
            if os.path.exists(p):
                os.remove(p)

    return out_list


def main():
    t0 = time.time()
    bench, pts_br5 = run_parts1_and_2()
    min_e_res = run_part3_winwin_min_energy(pts_br5)
    elapsed = time.time() - t0
    out = {
        "parts1_and_2_benchmark_and_twisted_refutation": bench,
        "part3_winwin_min_energy_C7_5": min_e_res,
        "total_elapsed_s": round(elapsed, 3),
    }
    out_path = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/c6_b_nl2_fermion_action_out.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {elapsed:.2f}s — ALL ASSERTIONS PASSED!", flush=True)


if __name__ == "__main__":
    main()
