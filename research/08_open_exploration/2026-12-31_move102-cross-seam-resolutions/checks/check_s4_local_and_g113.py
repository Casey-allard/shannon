#!/usr/bin/env python3
"""Independent verifier for Move 102 S4 (LOCAL_CHECKS, B131, G113, Q_H).

Verifies:
  1. Q^1 forbidden graph alpha(Q_{nu=0}) = 10 = alpha(C_7^2) and alpha(G_Q) = 4.
  2. Sidon n=4 check b=(0,1,2,4) vs n=5 failure (25 canonical shifts in ker h cap {-1,0,1}^5).
  3. Thm B2: K_9 holonomy on T_Delta^2 with |B_D| = 168.
  4. Thm B4: explicit S_9 <= Q^9 (496v, 122,760 pairs, 0 zero-shift, 0 cross-edges, 45 edges/comp).
  5. G113: exact 14 signed lines of size 7 in C_7 boxtimes bar(C_7) & d >= 9 threshold arithmetic.
  6. I_108 / I_367 exact independence + 3-point coordinate fiber count = 0 from repo seed files.
  7. calibration_suite.py selftest.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from collections import Counter
from pathlib import Path

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.calibration_suite import THETA_LOWER_CHAMPAGNE, run_selftest  # noqa: E402

B0 = {(a, b) for a in (0, 1, 6) for b in (0, 1, 6)} - {(0, 0)}
Bp = {(a, b) for a in (4, 5, 6) for b in (3, 4, 5)}
Bm = {(a, b) for a in (1, 2, 3) for b in (2, 3, 4)}
DQ = B0 | Bp | Bm


def nu_edge(x: tuple[int, int], y: tuple[int, int]) -> int | None:
    d = ((y[0] - x[0]) % 7, (y[1] - x[1]) % 7)
    if d in B0:
        return 0
    if d in Bp:
        return 1
    if d in Bm:
        return -1
    return None


def max_is_bitmask(adj: list[int]) -> int:
    n = len(adj)
    best = 0

    def rec(avail: int, cur: int) -> None:
        nonlocal best
        if cur + avail.bit_count() <= best:
            return
        if avail == 0:
            best = max(best, cur)
            return
        lsb = avail & -avail
        idx = lsb.bit_length() - 1
        rem = avail ^ lsb
        rec(rem & ~adj[idx], cur + 1)
        rec(rem, cur)

    rec((1 << n) - 1, 0)
    return best


def check_q1_and_sidon() -> dict:
    pts = [(a, b) for a in range(7) for b in range(7)]
    adj_nu0 = [0] * 49
    adj_gq = [0] * 49
    for i in range(49):
        for j in range(i + 1, 49):
            d = ((pts[j][0] - pts[i][0]) % 7, (pts[j][1] - pts[i][1]) % 7)
            if d in B0:
                adj_nu0[i] |= 1 << j
                adj_nu0[j] |= 1 << i
            if d in DQ:
                adj_gq[i] |= 1 << j
                adj_gq[j] |= 1 << i
    alpha_nu0 = max_is_bitmask(adj_nu0)
    alpha_gq = max_is_bitmask(adj_gq)
    assert alpha_nu0 == 10, f"alpha_nu0={alpha_nu0}"
    assert alpha_gq == 4, f"alpha_gq={alpha_gq}"

    # Sidon n=4 b=(0,1,2,4) vs n=5 failure
    def canonical_ker_shifts(n: int) -> list[tuple[int, ...]]:
        seen: set[tuple[int, ...]] = set()
        for s in itertools.product([-1, 0, 1], repeat=n):
            if any(s) and (sum(s) % 7 == 0):
                neg = tuple(-x for x in s)
                seen.add(min(s, neg))
        return sorted(seen)

    shifts4 = canonical_ker_shifts(4)
    b4 = (0, 1, 2, 4)
    for s in shifts4:
        assert sum(b4[i] * s[i] for i in range(4)) % 7 != 0

    shifts5 = canonical_ker_shifts(5)
    assert len(shifts5) == 25, f"Expected 25 canonical shifts at n=5, got {len(shifts5)}"
    b5_works = False
    for b in itertools.product(range(7), repeat=5):
        if all(sum(b[i] * s[i] for i in range(5)) % 7 != 0 for s in shifts5):
            b5_works = True
            break
    assert not b5_works, "Sidon n=5 unexpectedly succeeded"

    return {
        "alpha_Q_nu0": alpha_nu0,
        "alpha_G_Q": alpha_gq,
        "sidon_n4_shifts": len(shifts4),
        "sidon_n5_shifts": len(shifts5),
        "sidon_n5_single_b_exists": b5_works,
    }


def check_thm_b2_and_b4() -> dict:
    # Thm B2: K_9 holonomy on D = {(0,0)} x T_Delta^2 with h = (1,0,0)
    Td = [(0, 0), (4, 5), (2, 3)]
    for i in range(3):
        j = (i + 1) % 3
        assert nu_edge(Td[i], Td[j]) == 1

    D = [((0, 0), x, y) for x in Td for y in Td]
    assert len(D) == 9
    edge_shifts: list[tuple[int, int, int]] = []
    for i in range(9):
        for j in range(i + 1, 9):
            s = []
            for k in range(3):
                if D[i][k] == D[j][k]:
                    s.append(0)
                else:
                    nv = nu_edge(D[i][k], D[j][k])
                    assert nv is not None, f"Missing edge in K_9 at {(i, j)}"
                    s.append(nv)
            assert s[0] == 0  # in G_h for h=(1,0,0)
            edge_shifts.append((s[0], s[1], s[2]))
    assert len(edge_shifts) == 36
    B_D = [b for b in itertools.product(range(7), repeat=3) if all((b[0] * s[0] + b[1] * s[1] + b[2] * s[2]) % 7 != 0 for s in edge_shifts)]
    assert (0, 1, 2) in B_D
    assert len(B_D) == 168, f"Expected |B_D|=168, got {len(B_D)}"

    # Thm B4: S_9 <= Q^9 (496v, 122,760 pairs, 0 zero-shift, 0 cross-edges, 45 edges/component)
    W1 = [(4, 5), (6, 5), (6, 3), (1, 4)]
    for i in range(4):
        for j in range(i + 1, 4):
            assert nu_edge(W1[i], W1[j]) is None
    W1_2 = list(itertools.product(W1, repeat=2))
    zs = [z for z in itertools.product([0, 1], repeat=4) if any(z)]
    assert len(W1_2) == 16 and len(zs) == 15

    verts: list[tuple[tuple[int, int], ...]] = []
    sigmas: list[tuple[int, ...]] = []
    for uidx, u in enumerate(W1_2):
        sigma = tuple(1 if ((uidx >> k) & 1) == 0 else -1 for k in range(4))
        sigmas.append(sigma)
        # Center
        verts.append(((0, 0),) + u + ((0, 0),) * 4 + ((0, 0), (0, 0)))
        for k_idx, z in enumerate(zs):
            w_tail = W1_2[k_idx]
            r1 = tuple(((sigma[j] * Td[1][0]) % 7, (sigma[j] * Td[1][1]) % 7) if z[j] else (0, 0) for j in range(4))
            r2 = tuple(((sigma[j] * Td[2][0]) % 7, (sigma[j] * Td[2][1]) % 7) if z[j] else (0, 0) for j in range(4))
            verts.append(((0, 0),) + u + r1 + w_tail)
            verts.append(((0, 0),) + u + r2 + w_tail)

    assert len(verts) == 496
    assert len(set(verts)) == 496
    pairs_checked = 0
    zero_shift = 0
    cross_edges = 0
    comp_edges = [0] * 16
    for i in range(496):
        ci = i // 31
        vi = verts[i]
        b_u = (0, 0, 0) + sigmas[ci] + (0, 0)
        for j in range(i + 1, 496):
            cj = j // 31
            vj = verts[j]
            pairs_checked += 1
            s_vec = []
            adj = True
            for coord in range(9):
                if vi[coord] == vj[coord]:
                    s_vec.append(0)
                else:
                    nv = nu_edge(vi[coord], vj[coord])
                    if nv is None:
                        adj = False
                        break
                    s_vec.append(nv)
            if adj:
                if all(x == 0 for x in s_vec):
                    zero_shift += 1
                if ci != cj:
                    cross_edges += 1
                else:
                    comp_edges[ci] += 1
                    assert s_vec[0] == 0
                    assert sum(b_u[k] * s_vec[k] for k in range(9)) % 7 != 0

    assert pairs_checked == 122760
    assert zero_shift == 0
    assert cross_edges == 0
    assert set(comp_edges) == {45}

    return {
        "ThmB2_K9_BD_size": len(B_D),
        "ThmB4_S9_vertices": len(verts),
        "ThmB4_pairs_checked": pairs_checked,
        "ThmB4_zero_shift": zero_shift,
        "ThmB4_cross_edges": cross_edges,
        "ThmB4_edges_per_component": 45,
    }


def check_g113_and_seed_fibers() -> dict:
    # 1. Exhaustive enumeration of all maximum IS in C_7 boxtimes bar(C_7) (49v)
    # Two vertices (u1, y1) != (u2, y2) are adjacent in C_7 boxtimes bar(C_7) iff:
    #   du in {0, 1, 6} AND dy in {0, 2, 3, 4, 5}
    pts = [(u, y) for u in range(7) for y in range(7)]
    adj = [0] * 49
    for i in range(49):
        u1, y1 = pts[i]
        for j in range(i + 1, 49):
            u2, y2 = pts[j]
            du = (u2 - u1) % 7
            dy = (y2 - y1) % 7
            if du in (0, 1, 6) and dy in (0, 2, 3, 4, 5):
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    alpha_prod = max_is_bitmask(adj)
    assert alpha_prod == 7

    # Collect all size-7 IS
    size7_sets: list[tuple[int, ...]] = []

    def enum_7(avail: int, chosen: list[int]) -> None:
        if len(chosen) + avail.bit_count() < 7:
            return
        if len(chosen) == 7:
            size7_sets.append(tuple(chosen))
            return
        if avail == 0:
            return
        lsb = avail & -avail
        idx = lsb.bit_length() - 1
        rem = avail ^ lsb
        enum_7(rem & ~adj[idx], chosen + [idx])
        enum_7(rem, chosen)

    enum_7((1 << 49) - 1, [])
    assert len(size7_sets) == 14, f"Expected 14 size-7 IS, got {len(size7_sets)}"
    expected_lines = set()
    for sgn in (1, -1):
        for c in range(7):
            line = tuple(sorted(u * 7 + ((sgn * u + c) % 7) for u in range(7)))
            expected_lines.add(line)
    assert set(size7_sets) == expected_lines

    # 2. G113 d >= 9 threshold arithmetic at t = THETA_LOWER_CHAMPAGNE (and Ocean 3.258858884021)
    for t in (THETA_LOWER_CHAMPAGNE, 3.258858884021):
        for d in range(1, 9):
            need = (7.0 / t) * (d + (t ** 5) - 367.0)
            cap = (7 * d) // 3
            assert cap <= need, f"Unexpectedly passed at d={d}, t={t}: cap={cap} > need={need}"
        need_9 = (7.0 / t) * (9 + (t ** 5) - 367.0)
        cap_9 = (7 * 9) // 3  # 21
        assert cap_9 == 21 and cap_9 > need_9, f"d=9 threshold failed: cap={cap_9} <= need={need_9}"

    # 3. I_108 and I_367 exact independence + 3-point coordinate fiber count == 0
    seeds_dir = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
    def load_seed(fname: str, dim: int, expected_size: int) -> list[tuple[int, ...]]:
        words: list[tuple[int, ...]] = []
        for line in (seeds_dir / fname).read_text(encoding="utf-8").splitlines():
            line = line.strip()
            if not line:
                continue
            w = tuple(int(tok) for tok in line.split())
            assert len(w) == dim and all(0 <= x < 7 for x in w)
            words.append(w)
        assert len(words) == expected_size, f"Expected {expected_size} words in {fname}, got {len(words)}"
        # Verify exact independence in C_7^dim
        for i in range(len(words)):
            for j in range(i + 1, len(words)):
                assert any(min((words[i][k] - words[j][k]) % 7, (words[j][k] - words[i][k]) % 7) >= 2 for k in range(dim))
        # Count 3-point coordinate fibers across all coordinates
        three_pt_fibers = 0
        for coord in range(dim):
            cnt = Counter(w[:coord] + w[coord + 1 :] for w in words)
            for sz in cnt.values():
                assert sz <= 3
                if sz == 3:
                    three_pt_fibers += 1
        assert three_pt_fibers == 0, f"Expected 0 3-pt fibers in {fname}, got {three_pt_fibers}"
        return words

    load_seed("d4_M108.txt", 4, 108)
    load_seed("d5_M367.txt", 5, 367)

    # 4. Twisted Z_7-quotient orbit independence on C_7^k boxtimes bar(C_7) (k=2)
    # g_a: (x1, x2, u, y) -> (x1+a1, x2+a2, u+1, y+1) mod 7; distinct orbit elements shift u by d!=0 and y by d!=0.
    # For any d in {1..6}, either u-shift d in {2,3,4,5} (C_7 non-edge) or d in {1,6} (then y-shift in {1,6}, bar(C_7) non-edge)!
    for a1, a2 in [(0, 0), (1, 2), (3, 5)]:
        for x1, x2, u0, y0 in [(0, 0, 0, 0), (2, 4, 3, 1)]:
            orb = [((x1 + t * a1) % 7, (x2 + t * a2) % 7, (u0 + t) % 7, (y0 + t) % 7) for t in range(7)]
            for i in range(7):
                for j in range(i + 1, 7):
                    du = (orb[j][2] - orb[i][2]) % 7
                    dy = (orb[j][3] - orb[i][3]) % 7
                    is_c7_adj = du in (0, 1, 6)
                    is_c7bar_adj = dy in (0, 2, 3, 4, 5)
                    assert not (is_c7_adj and is_c7bar_adj)

    return {
        "C7_x_C7bar_alpha": alpha_prod,
        "signed_lines_count": len(size7_sets),
        "d8_impossible_need": round((7.0 / 3.258858884021) * (8 + 3.258858884021 ** 5 - 367.0), 6),
        "d9_threshold_need": round((7.0 / 3.258858884021) * (9 + 3.258858884021 ** 5 - 367.0), 6),
        "d9_cap": 21,
        "I_108_3pt_fibers": 0,
        "I_367_3pt_fibers": 0,
        "twisted_Z7_orbit_independent_verified": True,
    }


def main() -> int:
    cal = run_selftest()
    assert cal["status"] == "PASS"
    q_res = check_q1_and_sidon()
    b_res = check_thm_b2_and_b4()
    g_res = check_g113_and_seed_fibers()
    out = {
        "status": "PASS",
        "calibration_selftest": cal,
        "q1_and_sidon": q_res,
        "thm_b2_and_b4": b_res,
        "g113_and_seed_fibers": g_res,
    }
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
