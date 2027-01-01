#!/usr/bin/env python3
"""Standalone verifier for Move 113 Track 1 (S1 Upper):
Discrete Z_7 Bianchi Vortex-Membrane Dichotomy on (U_3(j), chi_j).

Strictly single-threaded local execution (`python3 -B -W error`), zero multiprocessing,
zero sympy/ortools, dense float64 matrices strictly capped at N <= 500, sparse tuple
checks for I_108, I_367, d6_1109, C5_tree7, C5_tree9, d=20 C_5 RADIUS tree, and
C_9^{boxtimes 3} (729v), outputting `data/track1_bianchi_membranes.json` (`allow_nan=False`).
"""
from __future__ import annotations

import itertools
import json
import math
import re
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

if not __debug__:
    raise RuntimeError("Run without -O")

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.calibration_suite import (  # noqa: E402
    THETA_C5,
    THETA_LOWER_CHAMPAGNE,
    VARTHETA_C7,
    VARTHETA_C7_COMP,
    VARTHETA_G27,
    W32_C7C_MAX,
    W32_C7C_MIN,
    build_complement,
    build_cycle,
    build_g27,
    c5_nonlinear_keyed_flat_4d,
    check_w32_window,
    lovasz_vartheta_sdp,
    run_selftest,
    verify_independent_set,
)

DENSE_CAP = 500
BASELINE_COMMIT = "37d5b3be8ada7072bc632b28751b10f4e14fda31"
MOVE113_DIR = next(
    (ROOT / "research" / "08_open_exploration").glob("*_move113-bianchi-membranes-directsum-sl-plotkin")
)
DATA_PATH = MOVE113_DIR / "data" / "track1_bianchi_membranes.json"

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
THETA_LOWER_OCEAN = 3.258858884021
ALPHA_C7 = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367}
ALPHA_C5 = {1: 2, 2: 5, 3: 10, 4: 25, 5: 50}
M7_CENTERS = {tuple(sorted((a, (a + 2) % 7, (a + 4) % 7))): (a + 2) % 7 for a in range(7)}

# Exact Move 113 Track 1 discrete witnesses in C_7^{boxtimes 3}
PTS30_VFREE_H1 = [
    (0, 0, 0), (0, 1, 4), (0, 3, 2), (0, 3, 4), (0, 6, 3),
    (1, 1, 2), (1, 2, 0), (1, 4, 6), (1, 5, 1), (1, 6, 5),
    (2, 0, 0), (2, 2, 4), (2, 4, 4), (3, 0, 5), (3, 1, 2),
    (3, 3, 1), (3, 5, 1), (3, 6, 3), (4, 2, 4), (4, 3, 6),
    (4, 5, 6), (5, 0, 5), (5, 1, 0), (5, 1, 2), (5, 3, 1),
    (5, 4, 3), (5, 6, 2), (6, 3, 6), (6, 5, 0), (6, 5, 5),
]

PTS32_GLOBAL_LIFT = [
    (0, 3, 6), (0, 5, 1), (0, 5, 6), (1, 0, 0), (1, 0, 2),
    (1, 2, 4), (1, 4, 4), (2, 0, 4), (2, 2, 0), (2, 2, 2),
    (2, 4, 0), (2, 4, 2), (3, 3, 5), (3, 5, 5), (3, 6, 0),
    (3, 6, 2), (4, 0, 4), (4, 1, 1), (4, 1, 6), (4, 2, 3),
    (4, 3, 1), (4, 4, 3), (5, 3, 6), (5, 5, 1), (5, 5, 6),
    (6, 0, 0), (6, 0, 5), (6, 1, 2), (6, 2, 4), (6, 3, 1),
    (6, 4, 4), (6, 6, 3),
]

PTS12_AX0_VORTEX = [
    ((chi + dx) % 7, z1, z2)
    for (z1, z2, chi) in [(0, 0, 0), (2, 0, 2), (2, 2, 4), (0, 2, 6)]
    for dx in (-2, 0, 2)
]


def _dense_check(arr: np.ndarray) -> np.ndarray:
    assert all(dim <= DENSE_CAP for dim in arr.shape), f"Dense shape {arr.shape} exceeds cap {DENSE_CAP}"
    return arr


def _reject_nonfinite(tok: str) -> None:
    raise ValueError(f"Non-finite JSON token: {tok}")


def s7_signed(x: int) -> int:
    x %= 7
    return x - 7 if x > 3 else x


def verify_cycle_product_is_sparse(pts: list[tuple[int, ...]], q: int) -> None:
    """Zero-conflict check for C_q^{boxtimes d} using sparse tuple arithmetic."""
    assert len(pts) == len(set(pts)), "Duplicate vertices in independent set"
    arr = np.asarray(pts, dtype=np.int16)
    m, _ = arr.shape
    for i in range(m - 1):
        diff = np.abs(arr[i + 1 :] - arr[i]) % q
        cyc = np.minimum(diff, q - diff)
        if np.any(np.all(cyc <= 1, axis=1)):
            raise AssertionError(f"Strong-product conflict at index {i} on C_{q}")


def _parse_lean_trie7(txt: str, def_name: str, expected_d: int | None = None) -> list[tuple[int, ...]]:
    m = re.search(
        rf"def {re.escape(def_name)}\s*:\s*Trie7\s*(\d+)\s*:=\s*(.*?)(?:\n\n|\ntheorem|\ndef|\nprivate)",
        txt,
        re.S,
    )
    assert m is not None, f"Missing {def_name}"
    d = int(m.group(1))
    if expected_d is not None:
        assert d == expected_d
    toks = re.findall(r"\.node|\.empty|\.leaf|\(|\)", m.group(2))
    pos = 0

    def parse(depth: int) -> list[tuple[int, ...]]:
        nonlocal pos
        if toks[pos] == "(":
            pos += 1
            res = parse(depth)
            assert toks[pos] == ")"
            pos += 1
            return res
        t = toks[pos]
        pos += 1
        if t == ".empty":
            return []
        if t == ".leaf":
            assert depth == 0
            return [()]
        if t == ".node":
            out: list[tuple[int, ...]] = []
            for digit in range(7):
                for suf in parse(depth - 1):
                    out.append((digit,) + suf)
            return out
        raise ValueError(t)

    res = parse(d)
    assert pos == len(toks)
    return res


def exact_fraction_rank(mat: list[list[int]]) -> int:
    rows, cols = len(mat), len(mat[0])
    M = [[Fraction(x) for x in r] for r in mat]
    r = 0
    for c in range(cols):
        piv = next((i for i in range(r, rows) if M[i][c] != 0), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = Fraction(1, 1) / M[r][c]
        for j in range(c, cols):
            M[r][j] *= inv
        for i in range(rows):
            if i != r and M[i][c] != 0:
                fac = M[i][c]
                for j in range(c, cols):
                    M[i][j] -= fac * M[r][j]
        r += 1
        if r == rows:
            break
    return r


def load_benchmarks() -> dict[str, tuple[int, int, list[tuple[int, ...]]]]:
    lean_small = (ROOT / "ShannonC7" / "SmallPowers.lean").read_text(encoding="utf-8")
    lean_pow6 = (ROOT / "ShannonC7" / "Pow6Lower.lean").read_text(encoding="utf-8")

    I3 = [(0,), (2,), (4,)]
    I10 = [(0, 0), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 6), (4, 1), (5, 3), (6, 5)]
    I33 = _parse_lean_trie7(lean_small, "c7Pow3Trie", 3)
    I108 = _parse_lean_trie7(lean_small, "c7Pow4Trie", 4)
    I367 = [(s,) + suf for s in range(7) for suf in _parse_lean_trie7(lean_small, f"ps367Slice{s}", 4)]
    d6_1109 = [(s,) + suf for s in range(7) for suf in _parse_lean_trie7(lean_pow6, f"d6_1109_Slice{s}", 5)]
    assert len(I33) == 33 and len(I108) == 108 and len(I367) == 367 and len(d6_1109) == 1109

    C5_2 = [(u, (2 * u) % 5) for u in range(5)]
    C5_4_KF = c5_nonlinear_keyed_flat_4d()
    C5_tree5 = [
        (u, (2 * u) % 5, (v + u * u) % 5, (2 * v + (u % 2)) % 5, t)
        for u in range(5)
        for v in range(5)
        for t in (0, 2)
    ]
    C5_tree7 = [
        (u, (2 * u) % 5, (v + u * u) % 5, (2 * v + (u % 2)) % 5, (w + (v % 2)) % 5, (2 * w + (u % 2)) % 5, t)
        for u in range(5)
        for v in range(5)
        for w in range(5)
        for t in (0, 2)
    ]
    C5_tree9 = [
        (
            u,
            (2 * u) % 5,
            (v + u * u) % 5,
            (2 * v + (u % 2)) % 5,
            (w + (v % 2)) % 5,
            (2 * w + (u % 2)) % 5,
            (z + (w % 2)) % 5,
            (2 * z + (v % 2)) % 5,
            t,
        )
        for u in range(5)
        for v in range(5)
        for w in range(5)
        for z in range(5)
        for t in (0, 2)
    ]

    bms = {
        "C7_1_I3": (7, 1, I3),
        "C7_2_I10": (7, 2, I10),
        "C7_3_I33": (7, 3, I33),
        "C7_4_I108": (7, 4, I108),
        "C7_5_I367": (7, 5, I367),
        "C7_6_1109": (7, 6, d6_1109),
        "C5_2": (5, 2, C5_2),
        "C5_4_KF": (5, 4, C5_4_KF),
        "C5_tree5": (5, 5, C5_tree5),
        "C5_tree7": (5, 7, C5_tree7),
        "C5_tree9": (5, 9, C5_tree9),
    }
    for _, (q, _, pts) in bms.items():
        verify_cycle_product_is_sparse(pts, q)
    return bms


def verify_calibration_controls(bms: dict[str, tuple[int, int, list[tuple[int, ...]]]]) -> dict:
    selftest = run_selftest()
    assert selftest["status"] == "PASS"

    A5 = _dense_check(build_cycle(5))
    A7 = _dense_check(build_cycle(7))
    _, G27 = build_g27()
    _dense_check(G27)

    for m in range(1, 7):
        Km_bar = _dense_check(np.zeros((m, m), dtype=np.int8))
        assert abs(lovasz_vartheta_sdp(Km_bar) - float(m)) < 1e-6

    P6 = _dense_check(np.zeros((6, 6), dtype=np.int8))
    for i in range(5):
        P6[i, i + 1] = P6[i + 1, i] = 1
    f_p6 = [0, 0, 1, 1, 2, 2]
    for i in range(6):
        for j in range(i + 1, 6):
            if P6[i, j] == 0:
                assert f_p6[i] != f_p6[j]
    ok_p6, _ = verify_independent_set(P6, [0, 2, 4])
    assert ok_p6
    vt_p6 = lovasz_vartheta_sdp(P6)
    assert abs(vt_p6 - 3.0) < 1e-6

    qr17 = {(x * x) % 17 for x in range(1, 17)}
    P17_a = _dense_check(
        np.array([[1 if (i != j and ((i - j) % 17) in qr17) else 0 for j in range(17)] for i in range(17)], dtype=np.int8)
    )
    idx8 = [0, 1, 3, 4, 5, 8, 13, 16]
    H8 = _dense_check(build_complement(P17_a[np.ix_(idx8, idx8)]))
    f_h8_c7 = [0, 3, 1, 4, 6, 2, 2, 5]
    for i in range(8):
        for j in range(i + 1, 8):
            if H8[i, j] == 0:
                u, v = f_h8_c7[i], f_h8_c7[j]
                assert u != v and A7[u, v] == 0
    vt_h8 = lovasz_vartheta_sdp(H8)
    assert abs(vt_h8 - 3.30169434) < 1e-5

    rk_g27 = exact_fraction_rank((np.eye(27, dtype=int) - G27.astype(int)).tolist())
    assert rk_g27 == 7
    vt_g27 = lovasz_vartheta_sdp(G27)
    assert abs(vt_g27 - VARTHETA_G27) < 1e-6

    w32_ep = check_w32_window(VARTHETA_C7, VARTHETA_C7_COMP, THETA_C5)
    w32_strict = check_w32_window(3.28, 7.0 / 3.28, THETA_C5)
    assert w32_ep["product_ge_7"] and w32_ep["c5_sound"] and w32_strict["c7c_in_W32_3_window"]

    paley_cal = {}
    for p in (13, 17):
        qr = {(x * x) % p for x in range(1, p)}
        Ap = _dense_check(
            np.array([[1 if (i != j and ((i - j) % p) in qr) else 0 for j in range(p)] for i in range(p)], dtype=np.int8)
        )
        g_nr = next(a for a in range(2, p) if a not in qr)
        I_p2 = [(x, (g_nr * x) % p) for x in range(p)]
        for i in range(p):
            for j in range(i + 1, p):
                x1, y1 = I_p2[i]
                x2, y2 = I_p2[j]
                adj_x = (x1 == x2) or (Ap[x1, x2] == 1)
                adj_y = (y1 == y2) or (Ap[y1, y2] == 1)
                assert not (adj_x and adj_y)
        vt_pp = lovasz_vartheta_sdp(Ap)
        assert abs(vt_pp - math.sqrt(p)) < 1e-6
        paley_cal[f"P_{p}"] = {"vt_base": round(vt_pp, 6), "alpha_sq": len(I_p2)}

    I_64 = [(a, b, c) for a in (0, 2, 4, 6) for b in (0, 2, 4, 6) for c in (0, 2, 4, 6)]
    verify_cycle_product_is_sparse(I_64, 9)
    assert len(I_64) == 64
    I_c9 = [(1, 1, 0), (8, 0, 1), (0, 8, 8), (8, 1, 8)]
    verify_cycle_product_is_sparse(I_c9, 9)
    u1_9 = 1.0 / (2.0 * math.cos(math.pi / 9.0))
    grid9 = np.zeros((9, 9, 9), dtype=np.float64)
    for pt in I_c9:
        grid9[pt] = 1.0
    l1_9 = np.array([1.0 + 2.0 * u1_9 * math.cos(2.0 * math.pi * k / 9.0) for k in range(9)])
    c9_0, c9_1, c9_2 = np.meshgrid(np.arange(9), np.arange(9), np.arange(9), indexing="ij")
    psi_9 = np.real(np.fft.ifftn(np.fft.fftn(grid9) * (l1_9[c9_0] * l1_9[c9_1] * l1_9[c9_2])))
    assert abs(float(psi_9[0, 0, 0]) - 1.0) < 1e-12

    v5_20_1 = sum(math.comb(20, j) * (2 ** (20 - j)) * (3 ** j) for j in range(2))
    mu_d20 = (5 ** 10) * v5_20_1 / (5 ** 20)
    assert mu_d20 == 32505856 / 9765625 and mu_d20 > 1.0

    assert abs(lovasz_vartheta_sdp(A5) - THETA_C5) < 1e-6

    return {
        "selftest": selftest,
        "K_m_bar_1_to_6_ok": True,
        "vartheta_P6": round(vt_p6, 8),
        "vartheta_H8": round(vt_h8, 8),
        "haemers_Q_rank_G27": rk_g27,
        "vartheta_G27": round(vt_g27, 8),
        "paley_controls": paley_cal,
        "c9_pow3_I64_size": len(I_64),
        "c9_pow3_psi0_eq_1_err": float(abs(float(psi_9[0, 0, 0]) - 1.0)),
        "c5_tree_sizes": {k: len(bms[k][2]) for k in ("C5_tree5", "C5_tree7", "C5_tree9")},
        "c5_radius_tree_d20_mu_exact": "32505856/9765625",
        "c5_radius_tree_d20_mu": round(mu_d20, 6),
        "w32_3_endpoint": w32_ep,
        "w32_3_strict_probe": w32_strict,
    }


def analyze_bianchi_complex(name: str, q: int, n: int, pts: list[tuple[int, ...]]) -> dict:
    """Exact sparse verification of (U_3(j), chi_j), 2D plaquettes, 3D Bianchi cubes,
    global height lifts, weak-wall incidence, and sharpened C=6 bounds."""
    M = len(pts)
    alpha_1 = 3 if q == 7 else 2
    tot_N = Counter()
    k_hist = Counter()
    plaq_tot = 0
    plaq_nz = 0
    weak_wall_vortices = 0
    has_k1_vortices = 0
    k0_only_vortices = 0
    vortices_bdry_touching = 0
    vortices_interior_full = 0
    cubes_tot = 0
    cubes_nz_bdry = 0
    cube_face_nz_hist = Counter()
    bianchi_violations = 0
    p1_4_violations = 0
    lift_fail_axes = 0
    max_height_span = 0
    u3_sizes = []
    eps_axes = []
    loop_witnesses = []

    for j in range(n):
        other = [k for k in range(n) if k != j]
        boxes = defaultdict(list)
        for p in pts:
            oth = [p[k] for k in other]
            for mask in range(1 << (n - 1)):
                boxes[tuple((oth[t] - ((mask >> t) & 1)) % q for t in range(n - 1))].append(p)
        N_j = Counter()
        U3: dict[tuple[int, ...], tuple[int, list[tuple[int, ...]]]] = {}
        for u, plist in boxes.items():
            cnt = len(plist)
            assert cnt <= alpha_1
            N_j[cnt] += 1
            tot_N[cnt] += 1
            if cnt == 3 and q == 7:
                vals = tuple(sorted(p[j] for p in plist))
                U3[u] = (M7_CENTERS[vals], plist)
        u3_sizes.append(len(U3))
        denom_j = (2 ** (n - 1)) * M
        if q == 7:
            eps_j = (2 * N_j[1] + 2 * N_j[2]) / denom_j
            F_j_half = 2.0 - eps_j
            assert abs((3 * N_j[3] - N_j[1]) - denom_j * (F_j_half - 1.0)) < 1e-11
        else:
            eps_j = N_j[1] / denom_j
            F_j_half = 1.0 - eps_j
            assert (2 * N_j[2] + N_j[1]) == denom_j
        eps_axes.append(round(eps_j, 6))

        if q == 7:
            # Edges, wall counts k, and global integer height lift BFS
            adj = defaultdict(list)
            for u, (chi, plist) in U3.items():
                for a in range(n - 1):
                    v = list(u)
                    v[a] = (v[a] + 1) % 7
                    v_t = tuple(v)
                    if v_t in U3:
                        k_sh = sum(1 for p in plist if p[other[a]] == v_t[a])
                        k_hist[k_sh] += 1
                        dchi = (U3[v_t][0] - chi) % 7
                        if k_sh >= 1 and dchi in (1, 6):
                            p1_4_violations += 1
                        if k_sh >= 2 and dchi not in (0, 2, 5):
                            p1_4_violations += 1
                        if k_sh == 3 and dchi != 0:
                            p1_4_violations += 1
                        d_signed = s7_signed(U3[v_t][0] - chi)
                        step = tuple(1 if t == a else 0 for t in range(n - 1))
                        adj[u].append((v_t, d_signed, step))
                        adj[v_t].append((u, -d_signed, tuple(-x for x in step)))

            seen: dict[tuple[int, ...], tuple[int, tuple[int, ...]]] = {}
            lift_ok = True
            axis_loop = None
            for start in U3:
                if start in seen:
                    continue
                seen[start] = (0, (0,) * (n - 1))
                q_bfs = [start]
                comp_h = [0]
                idx = 0
                while idx < len(q_bfs):
                    cur = q_bfs[idx]
                    idx += 1
                    h_cur, w_cur = seen[cur]
                    for nxt, d_sgn, st in adj[cur]:
                        nh = h_cur + d_sgn
                        nw = tuple(w_cur[t] + st[t] for t in range(n - 1))
                        if nxt not in seen:
                            seen[nxt] = (nh, nw)
                            q_bfs.append(nxt)
                            comp_h.append(nh)
                        elif seen[nxt][0] != nh:
                            lift_ok = False
                            if axis_loop is None:
                                axis_loop = {
                                    "axis": j,
                                    "holonomy": nh - seen[nxt][0],
                                    "winding": [nw[t] - seen[nxt][1][t] for t in range(n - 1)],
                                }
                max_height_span = max(max_height_span, max(comp_h) - min(comp_h))
            if not lift_ok:
                lift_fail_axes += 1
                if axis_loop is not None:
                    loop_witnesses.append(axis_loop)

            # 2D plaquettes w(square) in {-7, 0, +7}
            pw: dict[tuple[tuple[int, ...], int, int], int] = {}
            if n >= 3:
                for u, (c00, _) in U3.items():
                    for a1, a2 in itertools.combinations(range(n - 1), 2):
                        u10 = list(u)
                        u10[a1] = (u10[a1] + 1) % 7
                        u10_t = tuple(u10)
                        u01 = list(u)
                        u01[a2] = (u01[a2] + 1) % 7
                        u01_t = tuple(u01)
                        u11 = list(u10)
                        u11[a2] = (u11[a2] + 1) % 7
                        u11_t = tuple(u11)
                        if u10_t in U3 and u01_t in U3 and u11_t in U3:
                            w = (
                                s7_signed(U3[u10_t][0] - c00)
                                + s7_signed(U3[u11_t][0] - U3[u10_t][0])
                                + s7_signed(U3[u01_t][0] - U3[u11_t][0])
                                + s7_signed(c00 - U3[u01_t][0])
                            )
                            assert w in (-7, 0, 7)
                            pw[(u, a1, a2)] = w
                            plaq_tot += 1
                            if w != 0:
                                plaq_nz += 1
                                ks = [
                                    sum(1 for p in U3[u][1] if p[other[a1]] == u10_t[a1]),
                                    sum(1 for p in U3[u10_t][1] if p[other[a2]] == u11_t[a2]),
                                    sum(1 for p in U3[u01_t][1] if p[other[a1]] == u11_t[a1]),
                                    sum(1 for p in U3[u][1] if p[other[a2]] == u01_t[a2]),
                                ]
                                if min(ks) <= 1:
                                    weak_wall_vortices += 1
                                if 1 in ks:
                                    has_k1_vortices += 1
                                else:
                                    k0_only_vortices += 1
                                # Check adjacent 3D cubes
                                if n >= 4:
                                    full_adj = 0
                                    for a3 in range(n - 1):
                                        if a3 == a1 or a3 == a2:
                                            continue
                                        for sh in (0, -1):
                                            cu = list(u)
                                            cu[a3] = (cu[a3] + sh) % 7
                                            b1, b2, b3 = sorted((a1, a2, a3))
                                            ok8 = True
                                            for mask8 in range(8):
                                                vv = cu[:]
                                                if mask8 & 1:
                                                    vv[b1] = (vv[b1] + 1) % 7
                                                if mask8 & 2:
                                                    vv[b2] = (vv[b2] + 1) % 7
                                                if mask8 & 4:
                                                    vv[b3] = (vv[b3] + 1) % 7
                                                if tuple(vv) not in U3:
                                                    ok8 = False
                                                    break
                                            if ok8:
                                                full_adj += 1
                                    if full_adj < 2 * (n - 3):
                                        vortices_bdry_touching += 1
                                    else:
                                        vortices_interior_full += 1

            # 3D cubes Discrete Bianchi Identity
            if n >= 4:
                for u in U3:
                    for a1, a2, a3 in itertools.combinations(range(n - 1), 3):
                        u1 = list(u)
                        u1[a1] = (u1[a1] + 1) % 7
                        u1_t = tuple(u1)
                        u2 = list(u)
                        u2[a2] = (u2[a2] + 1) % 7
                        u2_t = tuple(u2)
                        u3 = list(u)
                        u3[a3] = (u3[a3] + 1) % 7
                        u3_t = tuple(u3)
                        u123 = list(u1)
                        u123[a2] = (u123[a2] + 1) % 7
                        u123[a3] = (u123[a3] + 1) % 7
                        u123_t = tuple(u123)
                        keys = [
                            (u3_t, a1, a2),
                            (u, a1, a2),
                            (u2_t, a1, a3),
                            (u, a1, a3),
                            (u1_t, a2, a3),
                            (u, a2, a3),
                        ]
                        if u123_t in U3 and all(k in pw for k in keys):
                            cubes_tot += 1
                            faces = [
                                pw[(u3_t, a1, a2)],
                                -pw[(u, a1, a2)],
                                -pw[(u2_t, a1, a3)],
                                pw[(u, a1, a3)],
                                pw[(u1_t, a2, a3)],
                                -pw[(u, a2, a3)],
                            ]
                            if sum(faces) != 0:
                                bianchi_violations += 1
                            nz_f = sum(1 for f in faces if f != 0)
                            assert nz_f % 2 == 0
                            cube_face_nz_hist[nz_f] += 1
                            if nz_f > 0:
                                cubes_nz_bdry += 1

    assert p1_4_violations == 0
    assert bianchi_violations == 0
    if q == 5:
        assert tot_N[3] == 0 and plaq_tot == 0 and cubes_tot == 0
    if q == 7 and plaq_nz > 0:
        assert weak_wall_vortices == plaq_nz

    denom = (2 ** (n - 1)) * M * n
    if q == 7:
        eps = (2 * tot_N[1] + 2 * tot_N[2]) / denom
        F_half = 2.0 - eps
    else:
        eps = tot_N[1] / denom
        F_half = 1.0 - eps
    p2 = 3 * tot_N[3] / denom

    # Verify sharpened Cross-Axis Weak-Wall Vortex Bound (C = 6) for q = 7, n >= 3
    vortex_c6_ub = None
    rho_v_nom = None
    rho_v_full = None
    rho_v_full_ub = None
    if q == 7 and n >= 3:
        vortex_c6_ub = 6.0 * n * (n - 1) * (n - 2) * (2 ** (n - 2)) * M * eps
        assert plaq_nz <= vortex_c6_ub + 1e-9
        p_nom = (1.0 / 3.0) * n * (n - 1) * (n - 2) * (2 ** (n - 2)) * M
        rho_v_nom = plaq_nz / p_nom
        assert rho_v_nom <= 18.0 * eps + 1e-9
        if plaq_tot > 0:
            rho_v_full = plaq_nz / plaq_tot
        if eps < 0.25:
            p_full_lb = (1.0 / 12.0) * (1.0 - 4.0 * eps) * n * (n - 1) * (n - 2) * (2 ** (n - 2)) * M
            assert plaq_tot >= p_full_lb - 1e-9
            rho_v_full_ub = (72.0 * eps) / (1.0 - 4.0 * eps)
            if rho_v_full is not None:
                assert rho_v_full <= rho_v_full_ub + 1e-9

    return {
        "q": q,
        "n": n,
        "M": M,
        "rate": round(M ** (1.0 / n), 6),
        "F_half": round(F_half, 6),
        "eps": round(eps, 6),
        "eps_axes": eps_axes,
        "p2": round(p2, 6),
        "N_counts": {"N1": tot_N[1], "N2": tot_N[2], "N3": tot_N[3]},
        "U3_sizes": u3_sizes,
        "k_wall_hist": {str(k): v for k, v in sorted(k_hist.items())},
        "plaquettes_total": plaq_tot,
        "plaquettes_nz": plaq_nz,
        "weak_wall_vortices_k_le_1": weak_wall_vortices,
        "vortices_has_k1": has_k1_vortices,
        "vortices_k0_only": k0_only_vortices,
        "vortices_bdry_touching": vortices_bdry_touching,
        "vortices_interior_full": vortices_interior_full,
        "cubes_total": cubes_tot,
        "cubes_nz_bdry": cubes_nz_bdry,
        "cube_face_nz_hist": {str(k): v for k, v in sorted(cube_face_nz_hist.items())},
        "bianchi_violations": bianchi_violations,
        "lift_fail_axes": lift_fail_axes,
        "max_height_span": max_height_span,
        "loop_witnesses": loop_witnesses[:3],
        "vortex_c6_ub": round(vortex_c6_ub, 4) if vortex_c6_ub is not None else None,
        "rho_v_nom": round(rho_v_nom, 6) if rho_v_nom is not None else None,
        "rho_v_nom_ub_18eps": round(18.0 * eps, 6) if rho_v_nom is not None else None,
        "rho_v_full": round(rho_v_full, 6) if rho_v_full is not None else None,
        "rho_v_full_ub": round(rho_v_full_ub, 6) if rho_v_full_ub is not None else None,
    }


def verify_exhaustive_c6_lemmas() -> dict:
    """Exhaustive arithmetic checks of the sharpened C=6 Cross-Axis Weak-Wall lemmas."""
    # 1. Exhaustive 7-ring check: max Type 1 (k=1) edges == 2, and k in {1,2} => defect box
    max_k1_edges = 0
    for a in itertools.product(range(4), repeat=7):
        c = [a[t] + a[(t + 1) % 7] for t in range(7)]
        if any(x > 3 for x in c):
            continue
        k1_edges = sum(1 for t in range(7) if c[t] == 3 and c[(t + 1) % 7] == 3 and a[(t + 1) % 7] == 1)
        k12_edges = sum(1 for t in range(7) if c[t] == 3 and c[(t + 1) % 7] == 3 and a[(t + 1) % 7] in (1, 2))
        if k12_edges > 0:
            assert any(x in (1, 2) for x in c)
        max_k1_edges = max(max_k1_edges, k1_edges)
    assert max_k1_edges == 2

    # 2. Exhaustive Type 0 (k=0, d_tilde != 0) check: S_0 | S_1 hits all 7 windows {t, t+1}
    for c0 in range(7):
        S0 = {(c0 - 2) % 7, c0, (c0 + 2) % 7}
        for c1 in range(7):
            if c1 == c0:
                continue
            S1 = {(c1 - 2) % 7, c1, (c1 + 2) % 7}
            U = S0 | S1
            assert all((t in U) or ((t + 1) % 7 in U) for t in range(7))

    # 3. Exhaustive check of 9-point two-edge column A_3 = {0, 2, 4}: forces >= 2 defect windows
    # Wait: if a_0=a_2=a_4=3 and not all S_0=S_2=S_4, then N[S_0]=Z_7 blocks slices 1,3,5,6,
    # leaving exactly 9 points in the column (sum c_i = 18) and >= 1 point in every window => >= 2 defects!
    min_defects_two_type0 = 7
    for c0, c2, c4 in itertools.product(range(7), repeat=3):
        if c0 == c2 or c2 == c4:
            continue
        S = {
            0: {(c0 - 2) % 7, c0, (c0 + 2) % 7},
            2: {(c2 - 2) % 7, c2, (c2 + 2) % 7},
            4: {(c4 - 2) % 7, c4, (c4 + 2) % 7},
        }
        ci = [sum(len(S[x] & {t, (t + 1) % 7}) for x in (0, 2, 4)) for t in range(7)]
        assert all(1 <= v <= 3 for v in ci) and sum(ci) == 18
        defs = sum(1 for v in ci if v in (1, 2))
        assert defs >= 2
        min_defects_two_type0 = min(min_defects_two_type0, defs)

    return {
        "max_type1_k1_edges_per_7ring": max_k1_edges,
        "all_chi_pairs_hit_all_7_windows": True,
        "min_defects_when_two_type0_edges_in_column": min_defects_two_type0,
        "C1_type1_factor": 4,
        "C0_type0_factor": 2,
        "C_total_factor": 6,
    }


def main() -> int:
    bms = load_benchmarks()
    cal = verify_calibration_controls(bms)

    # Verify Move 113 discrete witnesses
    verify_cycle_product_is_sparse(PTS30_VFREE_H1, 7)
    verify_cycle_product_is_sparse(PTS32_GLOBAL_LIFT, 7)
    verify_cycle_product_is_sparse(PTS12_AX0_VORTEX, 7)

    I3 = bms["C7_1_I3"][2]
    I10 = bms["C7_2_I10"][2]
    I10_sq = [a + b for a in I10 for b in I10]
    I3_x_I10 = [a + b for a in I3 for b in I10]
    I3_sq_x_I10 = [a + b + c for a in I3 for b in I3 for c in I10]
    phi3 = {0: 0, 2: 1, 4: 2}
    T_MDS_I3_3 = [(a, b, c) for a in (0, 2, 4) for b in (0, 2, 4) for c in (0, 2, 4) if (phi3[a] + phi3[b] + phi3[c]) % 3 == 0]
    T_MDS_I10_2 = [I10[i] + I10[j] for i in range(10) for j in range(10) if (i + j) % 10 == 0]
    for extra in (I10_sq, I3_x_I10, I3_sq_x_I10, T_MDS_I3_3, T_MDS_I10_2):
        verify_cycle_product_is_sparse(extra, 7)

    # Run Bianchi / U_3(j) complex audit across all benchmarks and test families
    complex_audit = {}
    for name in (
        "C7_1_I3", "C7_2_I10", "C7_3_I33", "C7_4_I108", "C7_5_I367", "C7_6_1109",
        "C5_2", "C5_4_KF", "C5_tree5", "C5_tree7", "C5_tree9",
    ):
        q, n, pts = bms[name]
        complex_audit[name] = analyze_bianchi_complex(name, q, n, pts)

    family_audit = {
        "PTS30_VFREE_H1": analyze_bianchi_complex("PTS30_VFREE_H1", 7, 3, PTS30_VFREE_H1),
        "PTS32_GLOBAL_LIFT": analyze_bianchi_complex("PTS32_GLOBAL_LIFT", 7, 3, PTS32_GLOBAL_LIFT),
        "PTS12_AX0_VORTEX": analyze_bianchi_complex("PTS12_AX0_VORTEX", 7, 3, PTS12_AX0_VORTEX),
        "I10_sq": analyze_bianchi_complex("I10_sq", 7, 4, I10_sq),
        "I3_x_I10": analyze_bianchi_complex("I3_x_I10", 7, 3, I3_x_I10),
        "I3_sq_x_I10": analyze_bianchi_complex("I3_sq_x_I10", 7, 4, I3_sq_x_I10),
        "T_MDS_I3_3": analyze_bianchi_complex("T_MDS_I3_3", 7, 3, T_MDS_I3_3),
        "T_MDS_I10_2": analyze_bianchi_complex("T_MDS_I10_2", 7, 4, T_MDS_I10_2),
    }

    # Explicit structural assertions on key families
    assert complex_audit["C7_3_I33"]["cubes_total"] == 0 and complex_audit["C7_3_I33"]["bianchi_violations"] == 0
    for c5_name in ("C5_2", "C5_4_KF", "C5_tree5", "C5_tree7", "C5_tree9"):
        assert complex_audit[c5_name]["cubes_total"] == 0
        assert complex_audit[c5_name]["plaquettes_total"] == 0
        assert complex_audit[c5_name]["N_counts"]["N3"] == 0
    assert complex_audit["C7_4_I108"]["cubes_total"] == 42 and complex_audit["C7_4_I108"]["cubes_nz_bdry"] == 34
    assert complex_audit["C7_5_I367"]["cubes_total"] == 1428 and complex_audit["C7_5_I367"]["cubes_nz_bdry"] == 1148
    assert complex_audit["C7_6_1109"]["cubes_total"] == 45008 and complex_audit["C7_6_1109"]["cubes_nz_bdry"] == 16329

    assert family_audit["PTS30_VFREE_H1"]["plaquettes_nz"] == 0 and family_audit["PTS30_VFREE_H1"]["lift_fail_axes"] == 3
    assert family_audit["PTS32_GLOBAL_LIFT"]["plaquettes_nz"] == 0 and family_audit["PTS32_GLOBAL_LIFT"]["lift_fail_axes"] == 0
    assert family_audit["PTS12_AX0_VORTEX"]["eps_axes"][0] == 0.0 and family_audit["PTS12_AX0_VORTEX"]["eps_axes"][1] > 1.0 and family_audit["PTS12_AX0_VORTEX"]["plaquettes_nz"] == 1
    assert family_audit["I10_sq"]["cubes_total"] == 420 and family_audit["I10_sq"]["plaquettes_nz"] == 0 and family_audit["I10_sq"]["lift_fail_axes"] == 0
    assert family_audit["T_MDS_I3_3"]["N_counts"]["N3"] == 0 and family_audit["T_MDS_I3_3"]["eps"] == 2.0
    assert family_audit["T_MDS_I10_2"]["N_counts"]["N3"] == 0 and family_audit["T_MDS_I10_2"]["eps"] == 2.0

    # Check {0,2,4}^{(1-lam)n} x I_{10}^m G-a slope invariance & zero vortices
    slope_i10 = math.log(math.sqrt(10.0) / 3.0) / 0.10
    assert abs(slope_i10 - 0.52680258) < 1e-6
    assert family_audit["I3_x_I10"]["eps"] == round(0.10 * (2.0 / 3.0), 6)
    assert family_audit["I3_sq_x_I10"]["eps"] == 0.05

    c6_lemmas = verify_exhaustive_c6_lemmas()

    claims = [
        {
            "id": "M113.T1.1",
            "rigor": "proved (written proof, independently reviewed)",
            "verified": True,
            "summary": (
                "Exact Discrete Z_7 Gauge Field & 3D Cube Bianchi Identity on (U_3(j), chi_j): "
                "w(square) in {-7, 0, +7} and sum_{square in d(c)} w(square) = 0 in Z on every full 3D cube "
                "for all n >= 4 (since 7 is odd => d_tilde(-x) = -d_tilde(x)), forcing even nonzero face counts "
                "{0,2,4,6} and forbidding interior vortex-membrane termination inside U_3(j)."
            ),
        },
        {
            "id": "M113.T1.2",
            "rigor": "computer-assisted (exact arithmetic)",
            "verified": True,
            "summary": (
                "Exact Bianchi & Weak-Wall Certification: 0 violations across 0/0 cubes on I_3..I_33 and all C_5 "
                "controls (C5_2, C5_4_KF, C5_tree5/7/9 with N_3=0, p_2=0), plus nontrivial positive 3D cubes on "
                "I_108 (42 cubes, 34 active), I_367 (1428, 1148), d6_1109 (45008, 16329), and I_10^2 (420, 0) "
                "with 0 violations and 100% weak-wall (k<=1) vortices on I_33..d6_1109."
            ),
        },
        {
            "id": "M113.T1.3",
            "rigor": "refuted",
            "verified": True,
            "summary": (
                "Vortex-Free Branch Refutations: (a) w === 0 does NOT force a global integer height lift "
                "(30-pt C_7^3 witness has 0 nonzero plaquettes across all 3 axes yet +-7 staircase toroidal holonomy "
                "on all 3 axes); (b) global height lifts on all n axes do NOT lock rate <= 3 (I_10^{otimes m} "
                "at sqrt(10)=3.162278 and 32-pt C_7^3 global-lift witness at 32^{1/3}=3.174802 > 3)."
            ),
        },
        {
            "id": "M113.T1.4",
            "rigor": "proved (written proof, independently reviewed)",
            "verified": True,
            "summary": (
                "Sharpened Cross-Axis Weak-Wall Vortex Bound (C = 6): every nonzero vortex plaquette contains a k=1 "
                "edge (<= 2 per 7-ring, forcing >= 1 N_1 U N_2 defect on axis j) or a k=0, d_tilde != 0 edge "
                "(S_0 U S_1 hits all 7 windows, injective column-window charging on axis i with multiplicity <= 1). "
                "Yields sum_j |V(j)| <= 6 n(n-1)(n-2) 2^{n-2} |I_n| eps, rho_V^{nom} <= 18 eps, and "
                "rho_V^{full} <= 72 eps / (1 - 4 eps) for eps < 1/4."
            ),
        },
        {
            "id": "M113.T1.5",
            "rigor": "proved (written proof, independently reviewed)",
            "verified": True,
            "summary": (
                "Benchmark Tax Audit & Surviving G-a / Theta < vartheta_7 Obstructions: T_MDS(B, L) (L >= 2) has "
                "U_3 = empty and maximal eps = 2.0; I_10^{otimes m} (eps=0.10) and {0,2,4}^{(1-lam)n} x I_10^m "
                "(eps=0.10*lam, rate 3 e^{0.526803 eps}) evade vortices at w===0; straight periodic vortex tubes "
                "are impossible (sum c_j <= 20 < 21); sparse Bianchi-closed membrane gases (rho_V = Theta(eps)) "
                "and globally height-liftable families at eps = O(delta) remain open obstructions."
            ),
        },
    ]

    payload = {
        "status": "PASS",
        "track": "Track 1",
        "baseline_commit": BASELINE_COMMIT,
        "calibration_controls": cal,
        "claims": claims,
        "results": {
            "complex_audit": complex_audit,
            "family_audit": family_audit,
            "c6_exhaustive_lemmas": c6_lemmas,
            "g_a_i10_slope": round(slope_i10, 6),
            "witnesses": {
                "PTS30_VFREE_H1": {"vertices": [list(p) for p in PTS30_VFREE_H1], "moduli": [7, 7, 7]},
                "PTS32_GLOBAL_LIFT": {"vertices": [list(p) for p in PTS32_GLOBAL_LIFT], "moduli": [7, 7, 7]},
                "PTS12_AX0_VORTEX": {"vertices": [list(p) for p in PTS12_AX0_VORTEX], "moduli": [7, 7, 7]},
                "T_MDS_I3_3": {"vertices": [list(p) for p in T_MDS_I3_3], "moduli": [7, 7, 7]},
            },
        },
    }

    DATA_PATH.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(payload, indent=2, allow_nan=False) + "\n"
    json.loads(text, parse_constant=_reject_nonfinite)
    DATA_PATH.write_text(text, encoding="utf-8")
    print(f"Track 1 PASS: wrote {DATA_PATH} ({len(text)} bytes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
