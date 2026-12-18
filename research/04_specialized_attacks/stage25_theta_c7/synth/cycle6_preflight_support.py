#!/usr/bin/env python3
r"""
Cycle 6 Immediate Cross-Track Support (Zero-Shared-Code, CPU-only, <= 4T):
  Part 1 (Strike C1 Support for @primal-architect):
    EXACT 4,747,561,509,943-vertex (7^15) free-+1 scan of ALL 6 letters + unconstrained
    I_H(15) and X_15 of S3b(baseR5) in C_7^{⊠15}, using exact 6-bit hit-signature tensoring
    directly from ShannonC7/{TandonDataLower, LayeredSubstLower}.lean!
    Also computes exact S3b(baseR5) letter weights, Vec4 signature of B_15, and exact
    Wave26 sensitivity of S3b(baseR5)!
  Part 2 (Pivot B NL-2 Red-Team for @dual-theorist):
    Benchmarks the quantitative Theorem C5-1 Fermion-Sign L^1 action N_-(I),
    min-shift N_-^min(I), ||F_hat||_1 / p^d, Z+Z->A\{0} cancellation, and L1-L2-L4 Holder
    bound across Gate G1 (C_5^2, C_5^4), linear EF(5,2), baseR5 (367), d=6 (1,118),
    Bernoulli random set (M=367), and synthetic Stage-15 Spectral Ghost!
"""

from __future__ import annotations

import itertools
import json
import math
import re
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

ROOT = Path("/home/callard/shannon")
SYNTH_DIR = ROOT / "research/04_specialized_attacks/stage25_theta_c7/synth"
N5 = 7 ** 5
POW7 = np.array([7 ** 4, 7 ** 3, 7 ** 2, 7, 1], dtype=np.int64)
LETTERS = ["B", "N", "A", "D", "H", "V"]
L2I = {L: i for i, L in enumerate(LETTERS)}

# Exact T3bList from ShannonC7/LayeredSubstLower.lean lines 551-561
T3B_LIST: Dict[str, List[Tuple[str, str, str]]] = {
    "B": [
        ("B", "B", "B"), ("B", "H", "A"), ("N", "A", "V"), ("N", "D", "H"), ("N", "V", "D"),
        ("A", "B", "H"), ("A", "H", "N"), ("A", "H", "D"), ("D", "B", "V"), ("D", "V", "N"),
        ("D", "V", "D"), ("H", "N", "D"), ("H", "D", "N"), ("H", "D", "D"), ("V", "N", "A"),
        ("V", "A", "B"), ("V", "D", "A"),
    ],
    "N": [
        ("B", "V", "D"), ("N", "N", "N"), ("N", "V", "A"), ("A", "N", "H"), ("A", "D", "H"),
        ("A", "H", "N"), ("D", "N", "V"), ("D", "D", "H"), ("D", "H", "N"), ("H", "V", "D"),
    ],
    "A": [("N", "B", "A"), ("N", "A", "N"), ("A", "B", "B"), ("A", "A", "V"), ("A", "H", "A")],
    "D": [("N", "B", "D"), ("N", "D", "N"), ("D", "B", "B"), ("D", "A", "V"), ("D", "H", "A")],
    "H": [("N", "N", "H"), ("N", "H", "N"), ("H", "N", "N"), ("H", "V", "V")],
    "V": [("N", "N", "V"), ("N", "V", "N"), ("V", "N", "N"), ("V", "V", "V")],
}

# Exact H_6 separation from ShannonC7/LayeredSubstLower.lean lines 395-403:
#   B sep H, V  | N sep A, D, H, V | A sep N, D, H | D sep N, A, V | H sep B, N, A | V sep B, N, D
# So in TandonDataLower.lean: A = tXV5 (19, sep from H), D = tXH5 (26, sep from V)!
H6_MUST_AVOID = {
    "B": ["B", "H", "V"],
    "N": ["N", "A", "D", "H", "V"],
    "A": ["A", "N", "D", "H"],
    "D": ["D", "N", "A", "V"],
    "H": ["H", "B", "N", "A"],
    "V": ["V", "B", "N", "D"],
}


def load_baseR5_from_lean() -> Dict[str, np.ndarray]:
    text = (ROOT / "ShannonC7/TandonDataLower.lean").read_text()
    name_map = {"B": "tB5", "H": "tPH5", "V": "tPV5", "N": "tX05", "A": "tXV5", "D": "tXH5"}
    sets = {}
    for letter, lean_def in name_map.items():
        m = re.search(rf"^def {lean_def} : Trie7 5 := (.+)$", text, re.MULTILINE)
        tokens = re.findall(r"\(|\)|\.node|\.empty|\.leaf", m.group(1).strip())
        pos = [0]
        pts = []

        def rec(pref):
            tok = tokens[pos[0]]
            if tok == ".empty":
                pos[0] += 1
                return
            if tok == ".leaf":
                pos[0] += 1
                pts.append(pref)
                return
            pos[0] += 2
            for c in range(7):
                rec(pref + (c,))
            pos[0] += 1

        rec(())
        sets[letter] = np.array(pts, dtype=np.int64)
    return sets


def part1_exact_15d_s3b_scan(sets5: Dict[str, np.ndarray]) -> Dict:
    t0 = time.perf_counter()
    # 1. Build 6-bit hit-signature sig[u] in 0..63 for all 16,807 vertices u in C_7^5!
    # bit i is 1 iff u in N[LETTERS[i]]
    all_c = np.zeros((N5, 5), dtype=np.int64)
    tmp = np.arange(N5, dtype=np.int64)
    for j in range(5):
        all_c[:, j] = (tmp // POW7[j]) % 7
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int64)  # (243, 5)

    sig = np.zeros(N5, dtype=np.int32)
    sizes5 = {L: int(len(sets5[L])) for L in LETTERS}
    for bit_i, L in enumerate(LETTERS):
        # Mark all closed neighbors of sets5[L]
        pts = sets5[L]  # (M, 5)
        hit = np.zeros(N5, dtype=bool)
        for k in range(243):
            nb = (pts + offs[k]) % 7
            hit[(nb @ POW7)] = True
        sig[hit] |= (1 << bit_i)

    uniq_sigs, sig_counts = np.unique(sig, return_counts=True)
    n_active_sigs = len(uniq_sigs)
    # Verify sum of counts == 16807
    assert int(sig_counts.sum()) == N5

    # Exact letter sizes of S3b(baseR5)
    s3b_sizes = {
        L: sum(sizes5[a] * sizes5[b] * sizes5[c] for (a, b, c) in T3B_LIST[L])
        for L in LETTERS
    }
    # Check exact 15D sizes
    # For any target set of letters (e.g. H6_MUST_AVOID[L]), a triple (u, v, w) in (C_7^5)^3
    # is FREE (avoids N[union of all blocks in target_letters]) iff NO block (X, Y, Z) in target_letters
    # has (u in N[X] AND v in N[Y] AND w in N[Z])!
    # Vectorized over ALL n_active_sigs^3 signature triples (only ~40^3 = 64k triples!):
    S_u = uniq_sigs[:, None, None]  # (K, 1, 1)
    S_v = uniq_sigs[None, :, None]  # (1, K, 1)
    S_w = uniq_sigs[None, None, :]  # (1, 1, K)
    W_u = sig_counts.astype(np.int64)

    def exact_free_15d(target_letters: List[str]) -> Tuple[int, List[Tuple[int, int, int, int]]]:
        blocked = np.zeros((n_active_sigs, n_active_sigs, n_active_sigs), dtype=bool)
        for L in target_letters:
            for (X, Y, Z) in T3B_LIST[L]:
                bx = 1 << L2I[X]
                by = 1 << L2I[Y]
                bz = 1 << L2I[Z]
                blocked |= ((S_u & bx) != 0) & ((S_v & by) != 0) & ((S_w & bz) != 0)
        free_mask = ~blocked
        # Exact 64-bit integer count! (7^15 = 4.75e12 fits easily in int64, max 9.22e18!)
        free_idx = np.argwhere(free_mask)
        total = 0
        examples = []
        for i, j, k in free_idx:
            cnt = int(W_u[i]) * int(W_u[j]) * int(W_u[k])
            total += cnt
            if len(examples) < 5:
                examples.append((int(uniq_sigs[i]), int(uniq_sigs[j]), int(uniq_sigs[k]), cnt))
        return total, examples

    free_15d = {}
    free_examples = {}
    for L in LETTERS:
        tot, ex = exact_free_15d(H6_MUST_AVOID[L])
        free_15d[f"S3b_{L}15"] = tot
        if tot > 0:
            free_examples[f"S3b_{L}15"] = ex

    # Also unconstrained I_H(15) = B_15 ∪ H_15, I_V(15) = B_15 ∪ V_15, X_15 = N_15 ∪ A_15 ∪ D_15
    for name, lets in [
        ("unconstrained_IH15", ["B", "H"]),
        ("unconstrained_IV15", ["B", "V"]),
        ("unconstrained_X15", ["N", "A", "D"]),
    ]:
        tot, ex = exact_free_15d(lets)
        free_15d[name] = tot
        if tot > 0:
            free_examples[name] = ex

    # ALSO compute exact Vec4 signature (avoid N_15 / avoid A_15 ∪ D_15) of B_15!
    # Wait: for each 5D letter L in {B,N,A,D,H,V}, compute the histogram of sig[u] for u in sets5[L]!
    letter_sig_hist = {}
    sig_to_pos = {int(s): idx for idx, s in enumerate(uniq_sigs)}
    for L in LETTERS:
        pts_idx = (sets5[L] @ POW7)
        h = np.zeros(n_active_sigs, dtype=np.int64)
        for s_val in sig[pts_idx]:
            h[sig_to_pos[int(s_val)]] += 1
        letter_sig_hist[L] = h

    # Compute which signature triples hit N_15 and which hit A_15 ∪ D_15!
    hit_N15 = np.zeros((n_active_sigs, n_active_sigs, n_active_sigs), dtype=bool)
    for (X, Y, Z) in T3B_LIST["N"]:
        hit_N15 |= ((S_u & (1 << L2I[X])) != 0) & ((S_v & (1 << L2I[Y])) != 0) & ((S_w & (1 << L2I[Z])) != 0)
    hit_AD15 = np.zeros((n_active_sigs, n_active_sigs, n_active_sigs), dtype=bool)
    for L in ("A", "D"):
        for (X, Y, Z) in T3B_LIST[L]:
            hit_AD15 |= ((S_u & (1 << L2I[X])) != 0) & ((S_v & (1 << L2I[Y])) != 0) & ((S_w & (1 << L2I[Z])) != 0)

    # Exact Vec4 distribution of B_15: v0=(!N,!AD), v1=(!N,AD), v2=(N,!AD), v3=(N,AD)
    vec4_B15 = [0, 0, 0, 0]
    for (X, Y, Z) in T3B_LIST["B"]:
        hx, hy, hz = letter_sig_hist[X], letter_sig_hist[Y], letter_sig_hist[Z]
        w3 = hx[:, None, None] * hy[None, :, None] * hz[None, None, :]
        vec4_B15[0] += int(w3[(~hit_N15) & (~hit_AD15)].sum())
        vec4_B15[1] += int(w3[(~hit_N15) & hit_AD15].sum())
        vec4_B15[2] += int(w3[hit_N15 & (~hit_AD15)].sum())
        vec4_B15[3] += int(w3[hit_N15 & hit_AD15].sum())
    assert sum(vec4_B15) == s3b_sizes["B"]

    # Also check how many vertices of B_15 avoid N[N_15] vs S2a/Wave26!
    avoid_N_B15 = vec4_B15[0] + vec4_B15[1]

    return {
        "total_15d_vertices_scanned": 7 ** 15,
        "num_nonempty_5d_hit_signatures": int(n_active_sigs),
        "s3b_letter_sizes": s3b_sizes,
        "s3b_IH15_size": s3b_sizes["B"] + s3b_sizes["H"],
        "s3b_X15_size": s3b_sizes["N"] + s3b_sizes["A"] + s3b_sizes["D"],
        "s3b_IH15_root15": (s3b_sizes["B"] + s3b_sizes["H"]) ** (1.0 / 15.0),
        "s3b_X15_root15": (s3b_sizes["N"] + s3b_sizes["A"] + s3b_sizes["D"]) ** (1.0 / 15.0),
        "free_plus1_counts_all_4_75T": free_15d,
        "free_examples_sig_triples": free_examples,
        "B15_vec4": vec4_B15,
        "B15_avoid_N15": avoid_N_B15,
        "B15_avoid_N15_pct": round(100.0 * avoid_N_B15 / s3b_sizes["B"], 4),
        "elapsed_sec": round(time.perf_counter() - t0, 4),
    }


def part2_nl2_fermion_sign_adversaries(sets5: Dict[str, np.ndarray]) -> Dict:
    t0 = time.perf_counter()

    def analyze_indicator(name: str, grid: np.ndarray, p: int) -> Dict:
        d = grid.ndim
        N = p ** d
        M = int(round(float(grid.sum())))
        F = np.fft.fftn(grid)
        # Pick shift t in I that minimizes N_-(I - t)! (For small M <= 400 or sample 50 shifts)
        pts = np.argwhere(grid > 0.5)
        # Ensure 0 in I by shifting by pts[0], and test up to 30 translations t in I for min N_-
        sample_shifts = pts[:min(len(pts), 25)]
        coords = np.indices((p,) * d, dtype=np.int16)
        min_N_neg = float("inf")
        max_N_neg = 0.0
        for t in sample_shifts:
            # Phase shift F_t(xi) = F(xi) * exp(+2pi i xi.t / p)
            dot = np.zeros((p,) * d, dtype=np.int32)
            for j in range(d):
                dot += coords[j] * int(t[j])
            Ft = F * np.exp(2j * np.pi * (dot % p) / p)
            neg_mass = float(np.sum(np.maximum(0.0, -Ft.real)))
            if neg_mass < min_N_neg:
                min_N_neg = neg_mass
            if neg_mass > max_N_neg:
                max_N_neg = neg_mass

        L1_abs = float(np.sum(np.abs(F)))
        E_I = float(np.sum(np.abs(F) ** 4) / N)
        # Holder L1-L2-L4 lower bound on ||F||_1 (for non-zero freqs):
        l2_nz = float(np.sum(np.abs(F) ** 2) - M * M)
        l4_nz = float(np.sum(np.abs(F) ** 4) - M ** 4)
        holder_L1_lb = M + ((l2_nz ** 1.5) / math.sqrt(max(1e-30, l4_nz)))

        # Z + Z -> A\{0} destructive cancellation!
        if p == 5:
            is_act = np.all((coords != 2) & (coords != 3), axis=0)
        else:
            is_act = np.all((coords != 3) & (coords != 4), axis=0)
        is_zero = np.all(coords == 0, axis=0)
        is_A_nz = is_act & (~is_zero)
        is_Z = ~is_act
        F_Z = np.where(is_Z, F, 0.0)
        conv_ZZ = np.fft.ifftn(np.fft.fftn(F_Z) ** 2)
        conv_absZZ = np.fft.ifftn(np.fft.fftn(np.abs(F_Z)) ** 2).real
        num_c = float(np.sum(np.abs(conv_ZZ[is_A_nz])))
        den_c = float(np.sum(conv_absZZ[is_A_nz]))
        cancel_pct = 100.0 * (1.0 - num_c / den_c) if den_c > 1e-12 else 0.0
        # Also ratio of |conv_ZZ| on A\{0} to |conv_AA + 2 conv_AZ|!
        # Since F*F = N*F, on A\{0}: conv_ZZ + 2*conv_AZ + conv_AA = N*F_A!
        # Check L2 norm of conv_ZZ on A\{0} vs N * ||F_A||_2!
        l2_convZZ_A = float(np.sqrt(np.sum(np.abs(conv_ZZ[is_A_nz]) ** 2)))
        l2_N_FA = float(N * np.sqrt(np.sum(np.abs(F[is_A_nz]) ** 2)))

        return {
            "name": name, "p": p, "d": d, "M": M,
            "L1_over_N": round(L1_abs / N, 4),
            "Holder_L1_lb_over_N": round(holder_L1_lb / N, 4),
            "min_N_neg_over_N": round(min_N_neg / N, 4),
            "max_N_neg_over_N": round(max_N_neg / N, 4),
            "E_over_M4_N": round(E_I / ((M ** 4) / N), 4),
            "Z_Z_to_A_cancel_pct": round(cancel_pct, 4),
            "Z_Z_to_A_abs_mass_over_NM": round(den_c / (N * M), 4),
            "l2_convZZ_over_N_FA": round(l2_convZZ_A / max(1e-15, l2_N_FA), 4),
        }

    results = []
    # 1. Gate G1: C_5^2 (5) & C_5^4 (25)
    g52 = np.zeros((5, 5))
    for x in range(5): g52[x, (2 * x) % 5] = 1.0
    results.append(analyze_indicator("GateG1_C5_2 (5)", g52, 5))
    g54 = np.multiply.outer(g52, g52)
    results.append(analyze_indicator("GateG1_C5_4 (25)", g54, 5))

    # 2. Linear EF(5,2) in C_7^5 (size 343): {(x,y,z, 2x+3y+..., ...)} -> check ker of [[1,0,1,2,3],[0,1,2,1,5]]?
    # Use exact EF(5,2) parity check from Cycle 5 dual audit: H = [[1,0,1,2,3],[0,1,4,2,6]]? Let's find W quickly!
    H_ef = None
    for a0 in range(1, 7):
        for a1 in range(1, 7):
            for a2 in range(1, 7):
                H = np.array([[1, 0, 1, 2, 3], [0, 1, a0, a1, a2]], dtype=np.int64)
                # Check W = ker(H) has no vector in {0,+-1}^5 \ {0}
                xs = np.array(list(itertools.product((0, 1, 6), repeat=5)), dtype=np.int64)
                syn = (xs @ H.T) % 7
                if int(np.sum(np.all(syn == 0, axis=1))) == 1:
                    H_ef = H
                    break
            if H_ef is not None: break
        if H_ef is not None: break
    g_lin = np.zeros((7,) * 5)
    for pt in itertools.product(range(7), repeat=5):
        v = np.array(pt)
        if np.all((H_ef @ v) % 7 == 0):
            g_lin[pt] = 1.0
    results.append(analyze_indicator("Linear_EF52 (343)", g_lin, 7))

    # 3. Real nonlinear champion: baseR5 (367, d=5)
    g_br5 = np.zeros((7,) * 5)
    for arr in (sets5["B"], sets5["H"]):
        for row in arr:
            g_br5[tuple(row)] = 1.0
    results.append(analyze_indicator("Nonlinear_baseR5 (367)", g_br5, 7))

    # 4. Real d=6 nonlinear champion (1,118): load from primal/ if present, else skip
    c6_path = ROOT / "research/04_specialized_attacks/stage25_theta_c7/primal/c7_6_chiral_champion.json"
    if c6_path.exists():
        d6 = json.loads(c6_path.read_text())
        verts6 = d6.get("vertices") or d6.get("S")
        if verts6 and len(verts6) == 1118:
            g6 = np.zeros((7,) * 6)
            for row in verts6:
                g6[tuple(row)] = 1.0
            results.append(analyze_indicator("Nonlinear_d6_1118", g6, 7))

    # 5. Bernoulli random set of EXACT baseR5 size M=367 in Z_7^5!
    rng = np.random.default_rng(2026)
    idx_rand = rng.choice(N5, size=367, replace=False)
    g_bern = np.zeros(N5, dtype=np.float64)
    g_bern[idx_rand] = 1.0
    g_bern = g_bern.reshape((7,) * 5)
    results.append(analyze_indicator("Bernoulli_rand (367)", g_bern, 7))

    # 6. Synthetic Stage-15 Spectral Ghost in Z_7^5 (EXACT Lovasz 2-pt spectrum: F_A = 0, uniform random phases on Z_5!):
    # Set F(0) = 367, F(xi in A\{0}) = 0, |F(xi in Z)| = sqrt((7^5*367 - 367^2) / |Z_5|) with Hermitian random phases!
    coords5 = np.indices((7,) * 5, dtype=np.int8)
    is_act5 = np.all((coords5 != 3) & (coords5 != 4), axis=0)
    is_Z5 = ~is_act5
    n_Z5 = int(is_Z5.sum())
    amp_Z = math.sqrt((N5 * 367.0 - 367.0 ** 2) / n_Z5)
    # Build Hermitian random phases on Z_5
    phases = np.zeros((7,) * 5, dtype=np.complex128)
    z_pts = np.argwhere(is_Z5)
    for pt in z_pts:
        t = tuple(int(x) for x in pt)
        nt = tuple((-int(x)) % 7 for x in pt)
        if t < nt:
            ph = np.exp(1j * rng.uniform(0.0, 2.0 * np.pi))
            phases[t] = ph
            phases[nt] = np.conj(ph)
    F_ghost = np.where(is_Z5, amp_Z * phases, 0.0 + 0.0j)
    F_ghost[(0, 0, 0, 0, 0)] = 367.0
    # Compute ghost's L1, N_-, and Z+Z->A\{0} cancellation!
    is_A_nz5 = is_act5 & (~np.all(coords5 == 0, axis=0))
    F_gZ = np.where(is_Z5, F_ghost, 0.0)
    conv_gZZ = np.fft.ifftn(np.fft.fftn(F_gZ) ** 2)
    conv_gabs = np.fft.ifftn(np.fft.fftn(np.abs(F_gZ)) ** 2).real
    g_cancel = 100.0 * (1.0 - float(np.sum(np.abs(conv_gZZ[is_A_nz5]))) / float(np.sum(conv_gabs[is_A_nz5])))
    # Check ghost's {0,1}-integrality violation in spatial domain!
    f_ghost_space = np.fft.ifftn(F_ghost).real
    results.append({
        "name": "Stage15_SpectralGhost (M=367)",
        "p": 7, "d": 5, "M": 367,
        "L1_over_N": round(float(np.sum(np.abs(F_ghost))) / N5, 4),
        "min_N_neg_over_N": round(float(np.sum(np.maximum(0.0, -F_ghost.real))) / N5, 4),
        "Z_Z_to_A_cancel_pct": round(g_cancel, 4),
        "spatial_min_max": [round(float(f_ghost_space.min()), 4), round(float(f_ghost_space.max()), 4)],
        "integrality_L2_err": round(float(np.sqrt(np.mean((f_ghost_space ** 2 - f_ghost_space) ** 2))), 4),
    })

    return {"adversaries": results, "elapsed_sec": round(time.perf_counter() - t0, 3)}


def main():
    print("=== CYCLE 6 IMMEDIATE CROSS-TRACK SUPPORT (ZERO-SHARED-CODE) ===", flush=True)
    sets5 = load_baseR5_from_lean()
    p1 = part1_exact_15d_s3b_scan(sets5)
    print("\n--- PART 1: EXACT 4,747,561,509,943-VERTEX S3b(baseR5) 15D SCAN ---", flush=True)
    print(f"  Nonempty 5D hit-signatures: {p1['num_nonempty_5d_hit_signatures']} / 64 ({p1['elapsed_sec']}s)", flush=True)
    print(f"  S3b(baseR5) sizes: {p1['s3b_letter_sizes']}", flush=True)
    print(f"  I_H(15) = {p1['s3b_IH15_size']:,d} (r15={p1['s3b_IH15_root15']:.9f}) | X_15 = {p1['s3b_X15_size']:,d} (r15={p1['s3b_X15_root15']:.9f})", flush=True)
    print(f"  B_15 Vec4 = {p1['B15_vec4']} (avoid_N15 = {p1['B15_avoid_N15']:,d} = {p1['B15_avoid_N15_pct']}%)", flush=True)
    print("  EXACT FREE +1 COUNTS ACROSS ALL 4,747,561,509,943 VERTICES OF C_7^{15}:", flush=True)
    for k, v in p1["free_plus1_counts_all_4_75T"].items():
        print(f"    {k:22s}: {v:>15,d}", flush=True)
    if p1["free_examples_sig_triples"]:
        print(f"  Free examples (sig_u, sig_v, sig_w, count): {p1['free_examples_sig_triples']}", flush=True)

    p2 = part2_nl2_fermion_sign_adversaries(sets5)
    print("\n--- PART 2: NL-2 FERMION-SIGN L^1 ACTION ADVERSARY BENCHMARK ---", flush=True)
    for r in p2["adversaries"]:
        print(f"  {r['name']:30s} | L1/N={r['L1_over_N']:7.3f} | N_-/N={r['min_N_neg_over_N']:7.3f} | Z+Z->A cancel={r['Z_Z_to_A_cancel_pct']:6.2f}% | extra={ {k:v for k,v in r.items() if k in ('Holder_L1_lb_over_N','E_over_M4_N','l2_convZZ_over_N_FA','integrality_L2_err')} }", flush=True)

    out = {"part1_15d_s3b": p1, "part2_nl2_adversaries": p2}
    out_path = SYNTH_DIR / "cycle6_preflight_support_out.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path}", flush=True)


if __name__ == "__main__":
    main()
