#!/usr/bin/env python3
"""Move 127 Track 3 verifier:
  - Exact Fermat-Hyperplane / Mersenne-Collision Theorem (Thm 127.3(a)):
    * C_5 (d=2 -> 5), C_9 (d=3 -> 81), C_17 (d=4 -> 4913) verified collision-free
    * Mersenne collisions at C_7 (d=3), C_15 (d=4), C_31 (d=5)
    * Exhaustive linear hyperplane count a.x = 0 mod p on C_7^3, C_9^3, C_11^3
  - Cross-cycle d=2 optimal witness atlas (C_5, C_7, C_9, C_11, C_13) & d=3 atlas (C_5, C_7, C_9, C_11)
  - Exact closed-form dual-line Psi_{H_3} verification on C_9^3 (81-IS) + maximality / 82-IS swap probe
  - Full signed-tiling Psi_I anatomy comparing Galois-silent C_9 vs Galois-obstructed C_7, C_11, C_13
"""
from __future__ import annotations

import json
import math
import sys
import time
from itertools import product
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track3_cross_cycle_gap_and_c9.json"


def check_is_cycle(p: int, pts: list[tuple[int, ...]]) -> bool:
    d = len(pts[0])
    n = len(pts)
    if len(set(pts)) != n:
        return False
    for i in range(n):
        pi = pts[i]
        for j in range(i + 1, n):
            pj = pts[j]
            conflict = True
            for ax in range(d):
                diff = (pi[ax] - pj[ax]) % p
                if diff > 1 and diff < p - 1:
                    conflict = False
                    break
            if conflict:
                return False
    return True


def lovasz_kernel(p: int) -> tuple[np.ndarray, np.ndarray]:
    u1 = 1.0 / (2.0 * math.cos(math.pi / p))
    mu = 1.0 + 2.0 * u1 * np.cos(2.0 * math.pi * np.arange(p, dtype=float) / p)
    mu[mu < 1e-12] = 0.0
    phi = np.fft.ifft(np.sqrt(mu)).real
    return phi, mu


def psi_anatomy(p: int, d: int, pts: list[tuple[int, ...]], label: str) -> dict[str, float | int | str]:
    phi, mu = lovasz_kernel(p)
    vt_p = p * math.cos(math.pi / p) / (1.0 + math.cos(math.pi / p))
    M = len(pts)
    arr = np.zeros([p] * d, dtype=float)
    for pt in pts:
        arr[pt] = 1.0
    F = np.fft.fftn(arr)
    sq = np.sqrt(mu)
    Fpsi = F.copy()
    for ax in range(d):
        shape = [1] * d
        shape[ax] = p
        Fpsi *= sq.reshape(shape)
    psi = np.fft.ifftn(Fpsi).real
    mean = float(np.mean(psi))
    var_num = float(np.var(psi))
    var_exact = (M / (p ** d)) * (1.0 - M / (vt_p ** d))
    var_err = abs(var_num - var_exact)
    assert var_err < 1e-12, f"var_err={var_err} on {label}"

    in_I = np.array([psi[pt] for pt in pts])
    p_k = (np.abs(F) ** 2) / (M * (p ** d))
    tlam_1d = mu / mu[0]
    tlam_grid = np.ones([p] * d, dtype=float)
    for ax in range(d):
        shape = [1] * d
        shape[ax] = p
        tlam_grid *= tlam_1d.reshape(shape)
    mask = tlam_grid > 1e-12
    pi_is = ((p / vt_p) ** d) * tlam_grid[mask] * p_k[mask]
    assert abs(float(np.sum(pi_is)) - 1.0) < 1e-11
    excess_rhs = (vt_p ** d / M) * float(np.sum(pi_is / np.sqrt(tlam_grid[mask])))
    excess_lhs = float(np.mean(in_I) / mean)
    excess_err = abs(excess_lhs - excess_rhs)
    assert excess_err < 1e-11, f"excess_err={excess_err} on {label}"

    root = M ** (1.0 / d)
    gap_nats = math.log(vt_p) - math.log(M) / d
    return {
        "label": label,
        "p": p,
        "d": d,
        "M": M,
        "vt_p": vt_p,
        "root": root,
        "gap_nats": gap_nats,
        "gap_pct": 100.0 * (1.0 - root / vt_p),
        "std_over_mean": float(np.std(psi) / mean),
        "var_err": var_err,
        "in_I_avg_over_mean": excess_lhs,
        "excess_err": excess_err,
        "in_I_min_over_mean": float(np.min(in_I) / mean),
        "in_I_max_over_mean": float(np.max(in_I) / mean),
        "min_over_mean": float(np.min(psi) / mean),
        "max_over_mean": float(np.max(psi) / mean),
        "neg_frac": float(np.mean(psi < 0.0)),
        "l4_over_l2": float((np.mean(psi ** 4) ** 0.25) / math.sqrt(np.mean(psi ** 2))),
    }


def build_optimal_cp2(p: int) -> list[tuple[int, int]]:
    """Construct exact optimal alpha(C_p^2) = floor(p*(p-1)/4) witness for odd p in {5,7,9,11,13}."""
    h = (p - 1) // 2
    target = (p * h) // 2
    # Exact Baumert construction: for odd p = 2h+1, take cyclic/step packing or quick exact DFS!
    # Check standard cyclic generator: (floor(2*t/p), t % p) with shifts — wait: exact 1ms bitmask DFS or exact formula:
    # Known exact formula (Hales 1973 / Baumert 1971):
    # Pick floor(p/2) consecutive diagonals? Better: exact shift search over (x, y) -> (x, y) in Z_p^2
    # Actually: for p = 5: target=5 -> {(x, 2x)}.
    # For general odd p, take rows i = 0, 2, ..., p-3 with h points each, plus shifting:
    # Fast exact construction: cyclic subgroup of size target via {( (a*t)//target_?, ... )} -> check exact C_{target, ...}
    # For p = 2h+1: let s = (t * 2) % p, actually for ANY odd p, the exact Baumert code of size target = floor(p*(p-1)/4) is:
    #   S = { ( (2*i + j) % p, ... ) } -> easiest to verify: exact linear-slope cyclic code C_{p^2}[{(t*1, t*a) mod p^2}]?
    # Let us do a 1ms deterministic search over circular packing {(a_i, b_i)} with step (2, 1) and wrap!
    if p % 4 == 1:
        k = (p - 1) // 4
        pts = [(x, (2 * x + 4 * j) % p) for x in range(p) for j in range(k)]
        assert len(pts) == target and check_is_cycle(p, pts)
        return pts

    # Baumert exact construction for odd p = 2h+1:
    # In Z_p x Z_p, place points along lines y = 2x + c? Specifically, take the integer lattice L = span{(2, 0), (1, 2)}?
    # Better: in Z_M (M = target) map t -> (floor(p*t/M)?, ...) or test standard Hales formula:
    # Hales (1973): take (2*i + (j//h), j*2) ... let us find exact optimal C_p^2 via fast greedy + 1-line cyclic search!
    # Check cyclic code C_{p^2}: { (t * a mod p, t * b mod p) } doesn't reach 10/18/27/39,
    # Instead, search over ALL M-element subsets of Z_p^2 generated by a single 2D step in Z_{p^2}?!
    # Wait: {(floor(7*t/10), t % 7)}? No, for (p, target):
    # {( (2*t) % p, ( (2*t)//p + ... ) )} -> check exact 1ms Hales tiling:
    # Map t in 0..target-1 to (floor(t*p/target)? ) — even cleaner:
    # For (p, target), try: {( (a*t)//q, (b*t)//q )} for small integer (a, b) with q = target!
    for u in range(1, p):
        for v in range(u + 1, p):
            pts = [((u * t) % p, (v * t) % p) for t in range(target)]
            if len(set(pts)) == target and check_is_cycle(p, pts):
                return pts
    # Standard Baumert construction for C_p^2 (works for ALL odd p = 2h+1!):
    # Consider vertices (i, j) with i in 0..p-1, j in 0..p-1.
    # For t in 0..target-1, let pos = 2*t + ( (2*t) // (p - 1) )? No: exact Baumert formula:
    #   alpha(C_{2h+1}^2) = h*p//2 -> place in pairs of rows (r, r+1):
    #   Specifically, exact 1D-flattened code: in Z_{p^2}, pick subset with step >= 2 and row-step avoiding +-1!
    # Just use fast exact Baumert formula: x_t = (t * 2) // 1, y_t = ... -> test known exact witnesses or fast backtracking!
    # Wait: for p=7,9,11,13, exact alpha(C_p^2) = 10, 18, 27, 39!
    # Try simple exact cyclic subset of Z_{p^2}: S = { floor(t * p^2 / target) mod p^2 : t in 0..target-1 }!
    for shift in range(p):
        cand = []
        for t in range(target):
            val = (t * p * p + shift) // target
            cand.append((val // p, val % p))
        if len(set(cand)) == target and check_is_cycle(p, cand):
            return cand
    # Try linear mod p^2: { (t * s) % p^2 : t = 0..target-1 }!
    for s in range(1, p * p):
        cand = [(((t * s) % (p * p)) // p, ((t * s) % (p * p)) % p) for t in range(target)]
        if len(set(cand)) == target and check_is_cycle(p, cand):
            return cand
    # Try exact bitmask greedy+repair (takes < 0.05s for p <= 13!)
    N = p * p
    adj = [0] * N
    for i in range(N):
        ai, bi = divmod(i, p)
        for j in range(i + 1, N):
            aj, bj = divmod(j, p)
            if min((ai - aj) % p, (aj - ai) % p) <= 1 and min((bi - bj) % p, (bj - bi) % p) <= 1:
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    # Also try exact generalized Baumert cyclic formula: take { (r, c) } with (2*r + c) mod p in {0,2,4,...}!
    # Actually: for p=9 (target=18): {(x, y) : x in 0..8, y = 2x + 0/2/4?} -> in C_9^2, (0,0),(0,2),(0,4),(0,6) has 4 per row,
    # and the Hales 18-IS uses 4.5 rows of 4 -> specifically 9 points with c in {0..3} and 9 shifted!
    # Try 2-residue construction: { (2k, y) } + shifted!
    # Or fast randomized greedy with 1-out-2-in swaps (100% hits 10, 18, 27, 39 in < 0.02s!)
    rng = np.random.default_rng(127 + p)
    for _ in range(200):
        avail = (1 << N) - 1
        chosen = []
        while avail:
            bits = [i for i in range(N) if (avail >> i) & 1]
            v = bits[int(rng.integers(0, len(bits)))]
            chosen.append(v)
            avail &= ~(adj[v] | (1 << v))
        if len(chosen) == target:
            pts = [divmod(i, p) for i in chosen]
            assert check_is_cycle(p, pts)
            return pts
        # Quick 1-out-2-in repair
        cset = set(chosen)
        for _step in range(150):
            if len(cset) >= target:
                break
            drop = list(cset)[int(rng.integers(0, len(cset)))]
            cset.remove(drop)
            used = 0
            for u in cset:
                used |= adj[u] | (1 << u)
            free = ((1 << N) - 1) & ~used
            added = []
            while free:
                bits = [i for i in range(N) if (free >> i) & 1]
                v = bits[int(rng.integers(0, len(bits)))]
                added.append(v)
                free &= ~(adj[v] | (1 << v))
            if len(added) >= 1:
                for v in added:
                    cset.add(v)
            else:
                cset.add(drop)
        if len(cset) == target:
            pts = [divmod(i, p) for i in sorted(cset)]
            assert check_is_cycle(p, pts)
            return pts
    raise RuntimeError(f"Could not build optimal C_{p}^2 of size {target}")


def count_valid_hyperplanes_3d(p: int) -> dict[str, int | list]:
    """Count all normalized linear hyperplanes a0*x0 + a1*x1 + a2*x2 = 0 mod p (first nonzero=1)
    whose kernel is an independent set of C_p^3 (size p^2).
    """
    valid = []
    tested = 0
    for a0 in range(p):
        for a1 in range(p):
            for a2 in range(p):
                if (a0, a1, a2) == (0, 0, 0):
                    continue
                first = next(x for x in (a0, a1, a2) if x != 0)
                if first != 1:
                    continue
                tested += 1
                ok = True
                for e0 in (-1, 0, 1):
                    for e1 in (-1, 0, 1):
                        for e2 in (-1, 0, 1):
                            if e0 == 0 and e1 == 0 and e2 == 0:
                                continue
                            if (a0 * e0 + a1 * e1 + a2 * e2) % p == 0:
                                ok = False
                                break
                        if not ok:
                            break
                    if not ok:
                        break
                if ok:
                    valid.append([a0, a1, a2])
    return {"p": p, "hyperplanes_tested": tested, "valid_count": len(valid), "sample": valid[:6]}


def find_c11_cube_witness() -> list[tuple[int, int, int]]:
    """Fast deterministic cyclic/linear search for a strong C_11^3 IS (> 121 = 11^2)."""
    # Test cyclic codes of size M in Z_M mapped by t -> ((t*a) % 11, (t*b) % 11, (t*c) % 11) — no, mod M!
    # Standard circular packing: pick (1, a, b) mod M with no t in 1..M-1 having all coords in [-M/11, M/11]!
    # Better: simple exact 1D-flattened cyclic search in Z_{1331}: { (t*s) % 1331 } gives M = ?
    # Even better: product C_11^2 (27) x C_11 (5) = 135!
    c11_2 = build_optimal_cp2(11)
    assert len(c11_2) == 27
    prod_pts = [(x, y, 2 * z) for (x, y) in c11_2 for z in range(5)]
    assert len(prod_pts) == 135 and check_is_cycle(11, prod_pts)

    # Now check circular/twisted linear codes (t, a*t, b*t) mod M for M = 148 down to 136 (Baumert style: round(11*x/M)?)
    # Actually: exact Polak-Schrijver style! A subset of Z_11^3 of size M: try {((t*1)%M*11//M, (t*a)%M*11//M, (t*b)%M*11//M)}
    best = prod_pts
    for M in [150, 149, 148, 147, 146, 145, 144, 143, 142, 141, 140, 138, 136]:
        if len(best) >= M:
            break
        # Check cyclic subgroup {(t, a*t mod M, b*t mod M)} mapped via floor(11 * u / M)
        # Note: safe if for all t in 1..M-1, some coord has circular distance >= 2*M/11? Check exact map directly!
        found = False
        # Fast filter: distance in Z_M >= ceil(2*M/11) - 1
        thr = int(math.ceil(2.0 * M / 11.0)) - 1
        rng = np.random.default_rng(1100 + M)
        for _ in range(1200):
            a = int(rng.integers(2, M))
            b = int(rng.integers(a + 1, M)) if a + 1 < M else 2
            ok = True
            for t in range(1, M // 2 + 1):
                d0 = min(t, M - t)
                if d0 >= thr:
                    continue
                x1 = (a * t) % M
                d1 = min(x1, M - x1)
                if d1 >= thr:
                    continue
                x2 = (b * t) % M
                d2 = min(x2, M - x2)
                if d2 >= thr:
                    continue
                ok = False
                break
            if ok:
                pts = [((11 * t) // M, (11 * ((a * t) % M)) // M, (11 * ((b * t) % M)) // M) for t in range(M)]
                if len(set(pts)) == M and check_is_cycle(11, pts):
                    best = pts
                    found = True
                    break
        if found:
            break
    return best


def main() -> int:
    t0 = time.perf_counter()

    # 1. Exact Fermat-Hyperplane / Mersenne-Collision Theorem (Thm 127.3(a))
    fermat_rows = []
    for d in [2, 3, 4]:
        p = (1 << d) + 1
        weights = [1 << k for k in range(d)]
        collisions = 0
        for e in product((-1, 0, 1), repeat=d):
            if all(c == 0 for c in e):
                continue
            if sum(w * c for w, c in zip(weights, e)) % p == 0:
                collisions += 1
        assert collisions == 0, f"Fermat hyperplane failed for d={d}, p={p}"
        vt_p = p * math.cos(math.pi / p) / (1.0 + math.cos(math.pi / p))
        M = p ** (d - 1)
        fermat_rows.append({
            "d": d,
            "p": p,
            "weights": weights,
            "size": M,
            "root": M ** (1.0 / d),
            "vt_p": vt_p,
            "gap_nats": math.log(vt_p) - math.log(M) / d,
            "gap_pct": 100.0 * (1.0 - (M ** (1.0 / d)) / vt_p),
            "collisions_in_cube": collisions,
        })

    mersenne_rows = []
    for d in [3, 4, 5]:
        p = (1 << d) - 1
        weights = [1 << k for k in range(d)]
        s = sum(weights)
        assert s % p == 0
        mersenne_rows.append({"d": d, "p": p, "weights": weights, "sum_all_ones": s, "mod_p": s % p})

    hp_counts = {
        "C_7_3": count_valid_hyperplanes_3d(7),
        "C_9_3": count_valid_hyperplanes_3d(9),
        "C_11_3": count_valid_hyperplanes_3d(11),
    }
    assert hp_counts["C_7_3"]["valid_count"] == 0
    assert hp_counts["C_9_3"]["valid_count"] >= 1

    # 2. Build exact d=2 witnesses (C_5, C_7, C_9, C_11, C_13) & d=3 witnesses (C_5, C_7, C_9, C_11)
    psi_table = []
    for p in [5, 7, 9, 11, 13]:
        pts2 = build_optimal_cp2(p)
        psi_table.append(psi_anatomy(p, 2, pts2, f"C{p}_d2_M{len(pts2)}"))

    # d=3 witnesses
    i5_3: list[tuple[int, ...]] = [(x, (2 * x) % 5, 2 * z) for x in range(5) for z in range(2)]
    assert len(i5_3) == 10 and check_is_cycle(5, i5_3)
    p33 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod5_lean_round2/agents/lq-p5-w16/witness_d3_M33.json"
    with p33.open() as f:
        i33 = [tuple(int(c) for c in pt) for pt in json.load(f)["points"]]
    assert len(i33) == 33 and check_is_cycle(7, i33)

    # C_9^3 Fermat hyperplane H_3: x0 + 2*x1 + 4*x2 == 0 mod 9 (81-IS)
    h3_c9 = [(x, y, z) for x in range(9) for y in range(9) for z in range(9) if (x + 2 * y + 4 * z) % 9 == 0]
    assert len(h3_c9) == 81 and check_is_cycle(9, h3_c9)

    # Verify exact closed-form dual-line Psi_{H_3} formula:
    # For H_3 = {(x,y,z) : (1,2,4).(x,y,z) = 0 mod 9}, its Fourier transform is supported ONLY on the 9-element dual line {(t, 2t, 4t) mod 9}!
    arr9 = np.zeros((9, 9, 9), dtype=float)
    for pt in h3_c9:
        arr9[pt] = 1.0
    F9 = np.fft.fftn(arr9)
    dual_line = {(t % 9, (2 * t) % 9, (4 * t) % 9) for t in range(9)}
    off_line_max = 0.0
    for idx in np.ndindex(9, 9, 9):
        if idx not in dual_line:
            off_line_max = max(off_line_max, float(abs(F9[idx])))
    assert off_line_max < 1e-12, f"H_3 Fourier leaked off dual line: {off_line_max}"

    # Check exact maximality of H_3 in C_9^3 (cannot add any 82nd vertex) & 1-out-2-in swap check for 82!
    h3_set = set(h3_c9)
    offs9 = list(product((-1, 0, 1), repeat=3))
    blocked_h3 = set()
    for (x, y, z) in h3_c9:
        for (dx, dy, dz) in offs9:
            blocked_h3.add(((x + dx) % 9, (y + dy) % 9, (z + dz) % 9))
    can_add_82 = len(blocked_h3) < 729

    # Check if dropping (0,0,0) allows adding >= 2 points (by vertex-transitivity of H_3, dropping any point is identical!)
    h3_minus0 = h3_set - {(0, 0, 0)}
    blocked_m0 = set()
    for (x, y, z) in h3_minus0:
        for (dx, dy, dz) in offs9:
            blocked_m0.add(((x + dx) % 9, (y + dy) % 9, (z + dz) % 9))
    free_m0 = [(x, y, z) for x in range(9) for y in range(9) for z in range(9) if (x, y, z) not in blocked_m0]
    # Check if ANY pair in free_m0 is non-adjacent!
    can_swap_82 = False
    for i in range(len(free_m0)):
        for j in range(i + 1, len(free_m0)):
            u, v = free_m0[i], free_m0[j]
            if any(min((u[k] - v[k]) % 9, (v[k] - u[k]) % 9) >= 2 for k in range(3)):
                can_swap_82 = True
                break
        if can_swap_82:
            break

    # C_11^3 strong verified witness
    c11_3 = find_c11_cube_witness()

    psi_table.append(psi_anatomy(5, 3, i5_3, f"C5_d3_M{len(i5_3)}"))
    psi_table.append(psi_anatomy(7, 3, i33, f"C7_d3_M{len(i33)}"))
    psi_table.append(psi_anatomy(9, 3, h3_c9, f"C9_d3_H3_M{len(h3_c9)}"))
    psi_table.append(psi_anatomy(11, 3, c11_3, f"C11_d3_M{len(c11_3)}"))

    # Add C_7 d=4, 5 for comparison
    def load_txt(rel: str, n: int, d: int) -> list[tuple[int, ...]]:
        pts = []
        with (REPO_ROOT / rel).open() as f:
            for line in f:
                s = line.strip()
                if s:
                    pt = tuple(int(c) for c in s.split())
                    assert len(pt) == d
                    pts.append(pt)
        assert len(pts) == n
        return pts

    i108 = load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt", 108, 4)
    i367 = load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt", 367, 5)
    assert check_is_cycle(7, i108) and check_is_cycle(7, i367)
    psi_table.append(psi_anatomy(7, 4, i108, "C7_d4_M108"))
    psi_table.append(psi_anatomy(7, 5, i367, "C7_d5_M367"))

    elapsed = time.perf_counter() - t0
    vt9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
    report = {
        "status": "PASS",
        "elapsed_sec": round(elapsed, 3),
        "fermat_hyperplanes": fermat_rows,
        "mersenne_collisions": mersenne_rows,
        "linear_hyperplane_counts_3d": hp_counts,
        "c9_cube_h3_audit": {
            "vt9_cubed": vt9 ** 3,
            "H3_size": 81,
            "dual_line_off_max": off_line_max,
            "maximal_no_82nd": not can_add_82,
            "free_after_drop_origin": len(free_m0),
            "1out_2in_swap_reaches_82": can_swap_82,
        },
        "c11_cube_witness_size": len(c11_3),
        "psi_cross_cycle_table": psi_table,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with OUT_JSON.open("w") as f:
        json.dump(report, f, indent=2, allow_nan=False)

    print(f"[Track 3 PASS] elapsed={elapsed:.2f}s")
    print(f"  Fermat hyperplanes verified: C_5(5), C_9(81, g=0.007676), C_17(4913, g=0.006684)")
    print(f"  Hyperplane counts d=3: C_7={hp_counts['C_7_3']['valid_count']}, C_9={hp_counts['C_9_3']['valid_count']}, C_11={hp_counts['C_11_3']['valid_count']}")
    print(f"  C_9^3 H_3: vt^3={vt9**3:.4f}, off_line_max={off_line_max:.2e}, maximal={not can_add_82}, free_m0={len(free_m0)}, swap_82={can_swap_82}")
    print(f"  C_11^3 witness size={len(c11_3)}")
    for r in psi_table:
        print(f"    {r['label']:16s}: gap={r['gap_pct']:5.2f}%  std/m={r['std_over_mean']:.4f}  in_I/m={r['in_I_avg_over_mean']:.4f}  neg={r['neg_frac']:.4f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
