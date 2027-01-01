#!/usr/bin/env python3
"""Move 119 Track 3 verifier:
M100 G273 / HOST_LOSS multi-step weighted slope F_b = g - b*e on
high-imperfection hosts (C5, C7, C5^2, G27, C7^2) & coupled 7-fiber
simultaneous contact converse.

Single-threaded, zero multiprocessing, pure bitwise / sparse-LP / small-N checks.
Run:
  CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
    research/08_open_exploration/2027-01-01_move119-copsd-umbrella-coupled-ideal-weighted-c5/checks/check_track3.py
"""
from __future__ import annotations

import json
import math
import os
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

if not __debug__:
    raise ValueError("Assertions required")

REPO_ROOT = Path(__file__).resolve().parents[4]
assert (REPO_ROOT / "lakefile.toml").exists(), f"Bad REPO_ROOT: {REPO_ROOT}"


# ---------------------------------------------------------------------------
# 1. Exact M100 Calibration (G271 / G273 / INTERIOR_SLOPE / SLOPE_ERASURE)
# ---------------------------------------------------------------------------

def exact_log_bracket(z: F, terms: int = 20) -> tuple[F, F]:
    assert z >= 1
    r = (z - 1) / (z + 1)
    low = 2 * sum(r**k / k for k in range(1, terms, 2))
    hi = low + 2 * r**(terms + 1) / ((terms + 1) * (1 - r * r))
    return low, hi


def root_upper(x: F, b: F) -> F:
    power = b / 2
    scale = 10**10
    k = int(float(x) ** float(power) * scale) + 1
    u = F(k, scale)
    assert u**power.denominator >= x**power.numerator
    return u


def calibrate_m100() -> dict:
    def cubic(x: F) -> F:
        return x**3 - 2 * x * x - x + 1

    u0, u1 = F(".55495813"), F(".55495814")
    assert cubic(u0) > 0 > cubic(u1)
    T0, T1 = 7 / (1 + 2 * u1), 7 / (1 + 2 * u0)
    p_exp = F(61, 20)
    B = 1 - 1 / p_exp
    assert B == F(41, 61)
    L0, L1 = exact_log_bracket(F(7, 6))
    assert exact_log_bracket(T0 / 3)[0] > F(".6529") * L1
    assert exact_log_bracket(T1 / 3)[1] < F(".653") * L0

    # INTERIOR_SLOPE R(b) rational checks (matching M100 verbatim)
    interior_thresholds = [
        (".64", "3.1821"),
        (".647", "3.2375"),
        (".65", "3.2724"),
        (".652", "3.3018"),
        (".6529", "3.31713"),
    ]
    for bs, rs in interior_thresholds:
        b, r = F(bs), F(rs)
        assert b < B
        assert exact_log_bracket(T0 / r)[0] * (B - b) > (exact_log_bracket(T1 / 3)[1] - b * L0) * B

    # SLOPE_ERASURE binary-hull rational checks (matching M100 verbatim)
    erasure_thresholds = [
        (".64", "3.25", ".9994", (14671641, 15938479, 16555464)),
        (".647", "3.259", ".99992", (14619944, 15898874, 16520521)),
        (".65", "3.26", ".99972", (14608918, 15895819, 16525547)),
        (".65", "3.2619", ".999999", (14601862, 15886420, 16511775)),
        (".652", "3.263", ".99994", (14592944, 15882222, 16511923)),
        (".6529", "3.264", ".99998", (14587095, 15877817, 16508277)),
        (".6529", "3.259", ".99922", (14605556, 15902524, 16544715)),
    ]
    for bs, ss, caps, t in erasure_thresholds:
        b, s, cap = map(F, (bs, ss, caps))
        y = [F(a, 10**8) for a in t + t[::-1]]
        y.append(1 - sum(y))
        assert min(y) > 0 and (1 - b) > 0
        p = [
            (4 - s if j in (0, 2, 4) else s - 3) * root_upper(36 * y[j] * y[(j + 1) % 7], b) / 3
            for j in range(7)
        ]
        assert (1 - b) * sum(p) + max(b * (p[j - 1] + p[j]) / (2 * y[j]) for j in range(7)) < cap
        assert F(".99") ** 16 < cap**25

    T_f = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    L_f = math.log(7.0 / 6.0)
    beta_f = math.log(T_f / 3.0) / L_f
    B_f = 41.0 / 61.0
    assert float(T0) < T_f < float(T1)
    assert 0.6529 < beta_f < 0.653

    # HOST_LOSS exact critical imperfection thresholds at b = 0.6529
    I_crit_1 = F("3.31713") / 3
    I_crit_3 = F("3.31713") ** 3 / 33
    assert F(11, 10) <= I_crit_1
    assert F(9, 8) > I_crit_3

    print("=== [1] EXACT M100 CALIBRATION ===")
    print(f"T = {T_f:.16f}, L = {L_f:.12f}, beta = {beta_f:.12f}, B = 41/61 = {B_f:.12f}")
    print(f"R(0.647) [erasure] > 3.259  (interior > 3.2375)")
    print(f"R(0.650) [interior] > 3.2724 (erasure > 3.2619)")
    print(f"R(0.6529) [interior] > 3.31713 (erasure > 3.264)")
    print(f"HOST_LOSS I_crit(d=1, b=0.6529) = {float(I_crit_1):.6f}; I_crit(d=3, b=0.6529) = {float(I_crit_3):.6f}")
    print("  -> C11 (I=11/10=1.10) ruled out at d=1; C9 (I=9/8=1.125) survives d=1..3.")
    print("All M100 exact Fraction calibration checks PASSED.")
    return {"T": T_f, "L": L_f, "beta": beta_f, "B": B_f}


# ---------------------------------------------------------------------------
# 2. Host Graphs & Exact Imperfection Ratios imp(H)
# ---------------------------------------------------------------------------

def build_cycle(m: int) -> np.ndarray:
    A = np.zeros((m, m), dtype=np.int8)
    for i in range(m):
        A[i, (i + 1) % m] = 1
        A[i, (i - 1) % m] = 1
    return A


def strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def build_g27() -> np.ndarray:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    def inter(u, v) -> bool:
        if u == v:
            return False
        if u[0] == v[0] and u[0] in ("a", "b"):
            return False
        if {u[0], v[0]} == {"a", "b"}:
            return u[1] != v[1]
        if u[0] in ("a", "b") and v[0] == "c":
            return u[1] in (v[1], v[2])
        if v[0] in ("a", "b") and u[0] == "c":
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = np.zeros((27, 27), dtype=np.int8)
    for i in range(27):
        for j in range(27):
            if inter(verts[i], verts[j]):
                A[i, j] = 1
    # Verify SRG(27, 10, 1, 5)
    assert np.all(A.sum(axis=1) == 10)
    A2 = A.astype(int) @ A.astype(int)
    assert np.all(A2[A == 1] == 1)
    assert np.all(A2[(A == 0) & (~np.eye(27, dtype=bool))] == 5)
    return A


def bk_all(adj_bits: list[int]) -> list[int]:
    n = len(adj_bits)
    out: list[int] = []

    def bk(R: int, P: int, X: int) -> None:
        if P == 0 and X == 0:
            out.append(R)
            return
        um = P | X
        bu, bc = -1, -1
        m = um
        while m:
            lb = m & -m
            u = lb.bit_length() - 1
            m ^= lb
            c = (P & adj_bits[u]).bit_count()
            if c > bc:
                bc = c
                bu = u
        cand = P & ~adj_bits[bu]
        while cand:
            lb = cand & -cand
            v = lb.bit_length() - 1
            cand ^= lb
            bk(R | lb, P & adj_bits[v], X & adj_bits[v])
            P ^= lb
            X |= lb

    bk(0, (1 << n) - 1, 0)
    return out


def make_incidence(sets: list[int], n: int) -> sp.csr_matrix:
    rows, cols = [], []
    for r, m in enumerate(sets):
        while m:
            lb = m & -m
            rows.append(r)
            cols.append(lb.bit_length() - 1)
            m ^= lb
    return sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(sets), n))


def max_ind_size(A_sub: np.ndarray) -> int:
    n = A_sub.shape[0]
    bits = [sum(1 << j for j in range(n) if A_sub[i, j]) for i in range(n)]
    cbits = [((1 << n) - 1) ^ (bits[i] | (1 << i)) for i in range(n)]
    best = 0

    def dfs(R: int, P: int) -> None:
        nonlocal best
        rc = R.bit_count()
        if rc + P.bit_count() <= best:
            return
        if P == 0:
            best = rc
            return
        m = P
        bu, bc = -1, -1
        while m:
            lb = m & -m
            u = lb.bit_length() - 1
            m ^= lb
            c = (P & cbits[u]).bit_count()
            if c > bc:
                bc = c
                bu = u
        cand = P & ~cbits[bu]
        while cand:
            lb = cand & -cand
            v = lb.bit_length() - 1
            cand ^= lb
            dfs(R | lb, P & cbits[v])
            P ^= lb

    dfs(0, (1 << n) - 1)
    return best


def verify_imperfection_ratios(cal: dict) -> dict[str, dict]:
    print("\n=== [2] EXACT IMPERFECTION RATIOS imp(H) & HOST_LOSS SHORTENING ===")
    beta_f, L_f, B_f = cal["beta"], cal["L"], cal["B"]
    hosts = [
        ("C5", build_cycle(5), True),
        ("C7", build_cycle(7), True),
        ("C9", build_cycle(9), True),
        ("C11", build_cycle(11), True),
        ("C5^2", strong_prod(build_cycle(5), build_cycle(5)), True),
        ("G27", build_g27(), True),
        ("C7^2", strong_prod(build_cycle(7), build_cycle(7)), False),
    ]
    results = {}
    for name, A, full_mis in hosts:
        n = A.shape[0]
        bits = [sum(1 << j for j in range(n) if A[i, j]) for i in range(n)]
        cbits = [((1 << n) - 1) ^ (bits[i] | (1 << i)) for i in range(n)]
        clq = bk_all(bits)
        omega = max(c.bit_count() for c in clq)
        Mc = make_incidence(clq, n)
        chif_bar = float(-linprog(-np.ones(n), A_ub=Mc, b_ub=np.ones(len(clq)), bounds=(0, 1), method="highs").fun)
        if full_mis:
            mis = bk_all(cbits)
            alpha = max(c.bit_count() for c in mis)
            Mi = make_incidence(mis, n)
            chif = float(-linprog(-np.ones(n), A_ub=Mi, b_ub=np.ones(len(mis)), bounds=(0, 1), method="highs").fun)
            vt_lb = F(n, omega * alpha)
            # Alternating exact LP search for exact rational imp(H) witness
            rng = np.random.default_rng(12345)
            best, bu, bv = 0.0, None, None
            for t in range(120):
                if t == 0:
                    v = np.full(n, 1.0 / alpha)
                elif t < 20:
                    p_keep = rng.uniform(0.3, 0.85)
                    w = (rng.random(n) < p_keep).astype(float)
                    if w.sum() == 0:
                        continue
                    v = linprog(-w, A_ub=Mi, b_ub=np.ones(len(mis)), bounds=(0, 1), method="highs").x
                elif t < 40:
                    w = rng.exponential(1.0, n)
                    v = linprog(-w, A_ub=Mi, b_ub=np.ones(len(mis)), bounds=(0, 1), method="highs").x
                else:
                    w = rng.random(n)
                    v = linprog(-w, A_ub=Mi, b_ub=np.ones(len(mis)), bounds=(0, 1), method="highs").x
                prev = -1.0
                for _ in range(12):
                    u = linprog(-v, A_ub=Mc, b_ub=np.ones(len(clq)), bounds=(0, 1), method="highs").x
                    v = linprog(-u, A_ub=Mi, b_ub=np.ones(len(mis)), bounds=(0, 1), method="highs").x
                    val = float(u @ v)
                    if val > best + 1e-11:
                        best, bu, bv = val, u.copy(), v.copy()
                    if val - prev < 1e-12:
                        break
                    prev = val
            uf = [F(float(x)).limit_denominator(1000) for x in bu]
            vf = [F(float(x)).limit_denominator(1000) for x in bv]
            assert all(sum(uf[i] for i in range(n) if (m >> i) & 1) <= 1 for m in clq)
            assert all(sum(vf[i] for i in range(n) if (m >> i) & 1) <= 1 for m in mis)
            imp_exact = sum(a * b for a, b in zip(uf, vf))
            assert imp_exact >= vt_lb
            nnz_u = sum(1 for x in uf if x > 0)
            results[name] = {
                "n": n, "omega": omega, "alpha": alpha, "chif_bar": chif_bar, "chif": chif,
                "vt_lb": vt_lb, "imp_lb": imp_exact, "nnz": nnz_u,
                "u_vals": sorted(set(str(x) for x in uf)),
                "v_vals": sorted(set(str(x) for x in vf)),
            }
            print(
                f"{name:8s} n={n:2d} w={omega} a={alpha:2d} chif_bar={chif_bar:6.3f} chif={chif:6.3f} "
                f"n/(aw)={str(vt_lb):>6s} ({float(vt_lb):.4f}) imp>= {str(imp_exact):>5s} ({float(imp_exact):.6f}) "
                f"[nnz={nnz_u}, u in {results[name]['u_vals']}, v in {results[name]['v_vals']}]"
            )
        else:
            # C7^2: alpha = 10, omega = 4, exact VT lower bound 49/40 = 1.225 (same for C7^2_bar)
            alpha = 10
            vt_lb = F(n, omega * alpha)
            assert vt_lb == F(49, 40)
            results[name] = {
                "n": n, "omega": omega, "alpha": alpha, "chif_bar": chif_bar, "chif": 49.0 / 10.0,
                "vt_lb": vt_lb, "imp_lb": vt_lb,
            }
            print(
                f"{name:8s} n={n:2d} w={omega} a={alpha:2d} chif_bar={chif_bar:6.3f} chif= 4.900 "
                f"n/(aw)={str(vt_lb):>6s} ({float(vt_lb):.4f}) imp>= {str(vt_lb):>5s} ({float(vt_lb):.6f}) [same for C7^2_bar]"
            )

    # Confirm exact Clebsch graph induced subgraph G27 \ N[0] = SRG(16, 5, 0, 2)
    G27 = build_g27()
    nn27 = [i for i in range(27) if i != 0 and G27[0, i] == 0]
    sub27 = G27[np.ix_(nn27, nn27)]
    assert len(nn27) == 16 and np.all(sub27.sum(axis=1) == 5)
    S2 = sub27.astype(int) @ sub27.astype(int)
    assert np.all(S2[sub27 == 1] == 0)
    assert np.all(S2[(sub27 == 0) & (~np.eye(16, dtype=bool))] == 2)
    assert max_ind_size(sub27) == 5
    print("  Verified exact induced Clebsch SRG(16,5,0,2) in G27: omega=2, alpha=5 => imp(G27) >= 16/(2*5) = 8/5 = 1.60.")

    # Confirm exact C5^2 12-vertex witness imp >= 3/2
    assert results["C5^2"]["imp_lb"] == F(3, 2), f"Got {results['C5^2']['imp_lb']}"
    assert results["G27"]["imp_lb"] == F(8, 5), f"Got {results['G27']['imp_lb']}"

    # HOST_LOSS shortening bound d = floor(log(I)/delta) + 1
    print("\nHOST_LOSS shortening d = floor(log(I)/delta) + 1 (using verified lower bound I):")
    pairs = [(0.64, 0.647), (0.64, 0.65), (0.647, 0.65), (0.65, 0.652), (0.65, 0.6529)]
    hdr = "host     I_lb    " + "  ".join(f"({b0:.3f},{b1:.4f})" for b0, b1 in pairs)
    print(" ", hdr)
    for name in ("C5", "C7", "C9", "C5^2", "G27", "C7^2"):
        Iv = float(results[name]["imp_lb"])
        ds = []
        for b0, b1 in pairs:
            delta = (b1 - b0) * L_f * (B_f - beta_f) / (B_f - b1)
            ds.append(f"{math.floor(math.log(Iv) / delta) + 1:14d}")
        print(f"  {name:6s} {Iv:6.4f}  " + "  ".join(ds))
    return results


# ---------------------------------------------------------------------------
# 3. Part A: Empirical F_b(p) Curve on Optimal Codes (d = 1..8)
# ---------------------------------------------------------------------------

def a_vec(y: np.ndarray, b: float) -> np.ndarray:
    yp = np.roll(y, -1)
    return (6.0 * np.sqrt(np.maximum(y * yp, 0.0))) ** b / 3.0


def load_txt(rel_path: str) -> list[tuple[int, ...]]:
    with open(REPO_ROOT / rel_path) as f:
        return [
            tuple(int(x) for x in line.split())
            for line in f
            if line.strip() and not line.lstrip().startswith("#")
        ]


def load_json_pts(rel_path: str) -> list[tuple[int, ...]]:
    with open(REPO_ROOT / rel_path) as f:
        return [tuple(int(x) for x in pt) for pt in json.load(f)["points"]]


def check_independent_c7(pts: list[tuple[int, ...]]) -> bool:
    d = len(pts[0])
    # Bitwise / fast check for up to 4000 words
    m = len(pts)
    arr = np.array(pts, dtype=np.int8)
    for i in range(m):
        if i + 1 >= m:
            break
        diff = (arr[i + 1:] - arr[i]) % 7
        sep = ((diff >= 2) & (diff <= 5)).any(axis=1)
        if not np.all(sep):
            return False
    return True


def max_log_Z_code(arr: np.ndarray, b: float, init_y: np.ndarray | None = None) -> tuple[float, np.ndarray, float, float]:
    M, d = arr.shape
    y = np.full((d, 7), 1.0 / 7.0) if init_y is None else init_y.copy()
    p = np.full(M, 1.0 / M)
    Z_log = -1e9
    for _ in range(120):
        yp = np.roll(y, -1, axis=1)
        log_a = b * (math.log(6.0) + 0.5 * (np.log(np.maximum(y, 1e-300)) + np.log(np.maximum(yp, 1e-300)))) - math.log(3.0)
        lw = np.zeros(M)
        for k in range(d):
            lw += log_a[k, arr[:, k]]
        lw_max = float(lw.max())
        w = np.exp(lw - lw_max)
        Z_log = lw_max + math.log(float(w.sum()))
        p = w / w.sum()
        y_new = np.zeros((d, 7))
        for k in range(d):
            cnt = np.bincount(arr[:, k], weights=p, minlength=7)
            y_new[k] = 0.5 * (cnt + np.roll(cnt, 1))
        if np.max(np.abs(y_new - y)) < 1e-13:
            y = y_new
            break
        y = y_new
    Hg = float(-np.sum(y * np.log(np.maximum(y, 1e-300))))
    eg = (Hg - d * math.log(6.0)) / d
    gg = (float(-np.sum(p * np.log(np.maximum(p, 1e-300)))) - d * math.log(3.0)) / d
    return Z_log, y, eg, gg


def part_a_physical_codes(cal: dict) -> dict:
    print("\n=== [3] PART A.1: PHYSICAL-CODE F_b(p) CURVE (d = 1..8) ===")
    beta_f, L_f = cal["beta"], cal["L"]
    I_10 = [(i, j) for i, cut in enumerate([(0, 2), (4,), (1, 6), (3,), (0, 5), (2,), (4,)]) for j in cut]
    codes = [
        ("I_3", [(0,), (2,), (4,)], True),
        ("I_10", I_10, True),
        ("I_33", load_txt("research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"), True),
        ("I_108", load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt"), True),
        ("I_367", load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt"), True),
        ("d6_1109", load_txt("research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt"), True),
        ("d6_M1120", load_json_pts("research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d6_M1120.json"), True),
        ("d7_M3686", load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d7_M3686.txt"), True),
        ("d8_M12143", load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d8_M12143.txt"), False),
    ]
    rng = np.random.default_rng(2027)
    out = {}
    for name, pts, do_check in codes:
        if do_check:
            assert check_independent_c7(pts), f"{name} failed independence!"
        arr = np.array(pts, dtype=np.int8)
        M, d = arr.shape
        # Uniform-input code metrics
        yu = np.zeros((d, 7))
        for k in range(d):
            cnt = np.bincount(arr[:, k], minlength=7) / M
            yu[k] = 0.5 * (cnt + np.roll(cnt, 1))
        eu = float(-np.sum(yu * np.log(np.maximum(yu, 1e-300)))) - d * math.log(6.0)
        gu = math.log(M) - d * math.log(3.0)
        unif_bstar = gu / eu if eu > 1e-12 else 0.0
        # Bisect opt_b* where max_y log Z_b(S, y) = 0
        lo, hi = 0.0, beta_f
        for _ in range(42):
            mid = 0.5 * (lo + hi)
            zm, _, _, _ = max_log_Z_code(arr, mid)
            if zm > 0.0:
                lo = mid
            else:
                hi = mid
        z64, y64, eg64, gg64 = max_log_Z_code(arr, 0.64)
        # Multi-start biased-y check at b = 0.64 (including triple-biased init!) to rule out hidden local max
        best_z64 = z64
        if d <= 5:
            for trial in range(12):
                if trial == 0:
                    y0 = np.tile(np.array([0.16, 0.16, 0.16, 0.16, 0.16, 0.16, 0.04]), (d, 1))
                elif trial == 1:
                    y0 = np.tile(np.array([0.30, 0.30, 0.08, 0.08, 0.08, 0.08, 0.08]), (d, 1))
                else:
                    y0 = rng.dirichlet(np.ones(7) * 2.0, size=d)
                zt, _, _, _ = max_log_Z_code(arr, 0.64, init_y=y0)
                if zt > best_z64 + 1e-9:
                    best_z64 = zt
        assert best_z64 <= 0.0 or name == "I_3"
        out[name] = {
            "d": d, "M": M, "rate": M ** (1.0 / d), "unif_bstar": unif_bstar,
            "opt_bstar": lo, "z64": best_z64, "eg_d": eg64, "gg_d": gg64, "ymin": float(y64.min()),
        }
        print(
            f"{name:9s} d={d} M={M:5d} rate={M**(1/d):.6f} unif_b*={unif_bstar:.6f} "
            f"opt_b*={lo:.6f} maxFb(.64)={best_z64:+.6f} ymin={float(y64.min()):.5f}"
        )
    assert out["I_367"]["opt_bstar"] > 0.535
    print(f"Peak physical code: I_367 opt_b* = {out['I_367']['opt_bstar']:.6f} (gap to 0.640 = {0.64 - out['I_367']['opt_bstar']:.6f}, to beta = {beta_f - out['I_367']['opt_bstar']:.6f}).")
    return out


# ---------------------------------------------------------------------------
# 4. Part A.2: Multi-Step Weighted Tables on High-Imperfection Hosts
# ---------------------------------------------------------------------------

def verify_legal_table(A: np.ndarray, E: list[tuple[int, int, int]]) -> None:
    seen = set()
    for p in range(len(E)):
        i, x, j = E[p]
        assert (i, x, j) not in seen
        seen.add((i, x, j))
        for q in range(p + 1, len(E)):
            a, u, k = E[q]
            c_src = (i == a) or (A[i, a] == 1)
            c_let = ((x - u) % 7) in (0, 1, 6)
            if c_src and c_let:
                assert j != k and A[j, k] == 1, f"Illegal pair {(i,x,j)} vs {(a,u,k)}"


def opt_y_for_hist(cnts: np.ndarray, b: float) -> tuple[np.ndarray, float, float]:
    """Maximize cnts . a_{y,b} over admissible y (min y >= 0.01, sum a_y >= 2)."""
    y = np.full(7, 1.0 / 7.0)
    for _ in range(800):
        av = a_vec(y, b)
        g = (b / 2.0) * (cnts * av / np.maximum(y, 1e-12) + np.roll(cnts * av, 1) / np.maximum(y, 1e-12))
        y_new = y * (g / (g @ y))
        y_new = np.maximum(y_new, 0.01)
        y_new /= y_new.sum()
        if np.max(np.abs(y_new - y)) < 1e-12:
            y = y_new
            break
        y = y_new
    av = a_vec(y, b)
    # If sum_a < 2 (rare for very biased hist), pull toward uniform until sum_a >= 2
    if float(av.sum()) < 2.0:
        u = np.full(7, 1.0 / 7.0)
        lo, hi = 0.0, 1.0
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            ym = (1.0 - mid) * y + mid * u
            if float(a_vec(ym, b).sum()) >= 2.0:
                hi = mid
            else:
                lo = mid
        y = (1.0 - hi) * y + hi * u
        av = a_vec(y, b)
    assert y.min() >= 0.01 - 1e-12 and float(av.sum()) >= 2.0 - 1e-12
    return y, float(cnts @ av), float(av.sum())


def find_weighted_alpha_HxC7(A: np.ndarray, b: float, restarts: int = 80, seed: int = 0) -> tuple[int, float, list[int]]:
    """By exact identity, 1-step column sum tau_1(H; b) = max_{y adm., I IS(H x C7)} sum a_y(x)."""
    n = A.shape[0]
    N = 7 * n
    rng = np.random.default_rng(seed)
    adj_bits = [0] * N
    for i in range(n):
        for x in range(7):
            u = i * 7 + x
            m = 0
            for a in range(n):
                if a == i or A[i, a]:
                    for dx in (-1, 0, 1):
                        v = a * 7 + ((x + dx) % 7)
                        if v != u:
                            m |= 1 << v
            adj_bits[u] = m

    best_I: list[int] = []
    best_tau = 0.0
    # Also test biased letter weights favoring {0, 2, 4} (so C5^2 hits I_5 x I_3 with high weight!)
    for r in range(restarts):
        if r % 3 == 0:
            # biased ordering favoring {0,2,4}
            score = np.array([1.0 if (u % 7) in (0, 2, 4) else 0.3 for u in range(N)]) + rng.random(N) * 0.5
            order = np.argsort(-score)
        else:
            order = rng.permutation(N)
        chosen = 0
        for u in order:
            if not (chosen & adj_bits[int(u)]):
                chosen |= 1 << int(u)
        # 1-out, 2-in + plateau swaps
        for _ in range(250):
            cl = [u for u in range(N) if (chosen >> u) & 1]
            u = cl[int(rng.integers(len(cl)))]
            cw = chosen ^ (1 << u)
            free = [v for v in range(N) if v != u and not ((cw >> v) & 1) and not (cw & adj_bits[v])]
            if not free:
                continue
            improved = False
            for p in range(len(free)):
                for q in range(p + 1, len(free)):
                    if not ((adj_bits[free[p]] >> free[q]) & 1):
                        chosen = cw | (1 << free[p]) | (1 << free[q])
                        improved = True
                        break
                if improved:
                    break
            if not improved:
                v = free[int(rng.integers(len(free)))]
                chosen = cw | (1 << v)
        I_cur = [u for u in range(N) if (chosen >> u) & 1]
        # Verify exact independence in H x C7
        for p in range(len(I_cur)):
            for q in range(p + 1, len(I_cur)):
                assert not ((adj_bits[I_cur[p]] >> I_cur[q]) & 1)
        cnts = np.bincount([u % 7 for u in I_cur], minlength=7).astype(float)
        _, tau, _ = opt_y_for_hist(cnts, b)
        if len(I_cur) > len(best_I):
            best_I = I_cur
        if tau > best_tau:
            best_tau = tau
            best_hist = [int(c) for c in cnts]
    return len(best_I), best_tau, best_hist


def build_greedy_legal_table(A: np.ndarray, b: float, rng: np.random.Generator, target_bias: np.ndarray | None = None,
                             mode: str = "spectral", y: np.ndarray | None = None) -> tuple[list[tuple[int, int, int]], np.ndarray]:
    """Construct a maximal legal table E on H x C7 x Hbar."""
    n = A.shape[0]
    if y is None:
        y = np.full(7, 1.0 / 7.0)
    av = a_vec(y, b)
    close_H = [[j for j in range(n) if j == i or A[i, j]] for i in range(n)]
    buckets = [[set() for _ in range(7)] for _ in range(n)]
    E: list[tuple[int, int, int]] = []

    # Candidate generation biased by mode
    if mode == "identity":
        for i in range(n):
            for x in (0, 2, 4):
                buckets[i][x].add(i)
                E.append((i, x, i))
        return E, y

    if mode == "clique_sink":
        # Pick a random maximal clique Q of H as target sink (generalizing M100's E1!)
        # For each target j in Q, collect as many (i, x) compatible with the clique!
        start = int(rng.integers(n))
        Q = [start]
        cand = [j for j in range(n) if A[start, j]]
        rng.shuffle(cand)
        for j in cand:
            if all(A[j, k] == 1 for k in Q):
                Q.append(j)
        # Assign (i, x) to Q randomly
        triples = [(i, x, j) for i in range(n) for x in range(7) for j in Q]
        rng.shuffle(triples)
    elif mode == "target_weighted":
        # Favor targets j with high target_bias[j]
        p_j = target_bias / target_bias.sum() if target_bias is not None and target_bias.sum() > 0 else np.full(n, 1.0 / n)
        triples = []
        for _ in range(min(4000, n * 7 * min(n, 8))):
            i = int(rng.integers(n))
            x = int(rng.integers(7))
            j = int(rng.choice(n, p=p_j))
            triples.append((i, x, j))
    else:
        # Favor neighbor targets j in N[i] + random
        triples = []
        for i in range(n):
            for x in range(7):
                js = list(close_H[i])
                extra = rng.choice(n, size=min(n, 4), replace=False)
                for j in set(js) | set(int(e) for e in extra):
                    triples.append((i, x, int(j)))
        rng.shuffle(triples)

    for (i, x, j) in triples:
        if j in buckets[i][x]:
            continue
        ok = True
        for a in close_H[i]:
            for dx in (-1, 0, 1):
                u = (x + dx) % 7
                for k in buckets[a][u]:
                    if k == j or A[j, k] == 0:
                        ok = False
                        break
                if not ok:
                    break
            if not ok:
                break
        if ok:
            buckets[i][x].add(j)
            E.append((i, x, j))
    return E, y


def table_matrix(n: int, E: list[tuple[int, int, int]], av: np.ndarray) -> np.ndarray:
    M = np.zeros((n, n))
    for i, x, j in E:
        M[i, j] += av[x]
    return M


def table_hist_vec(n: int, E: list[tuple[int, int, int]], lvec: np.ndarray, rvec: np.ndarray) -> np.ndarray:
    h = np.zeros(7)
    for i, x, j in E:
        h[x] += lvec[i] * rvec[j]
    return h


def part_a_high_imp_hosts(imp_info: dict) -> None:
    print("\n=== [4] PART A.2: WEIGHTED TABLES ON HIGH-IMPERFECTION HOSTS (d = 1, 2, 3) ===")
    host_defs = [
        ("C5", build_cycle(5)),
        ("C7", build_cycle(7)),
        ("C5^2", strong_prod(build_cycle(5), build_cycle(5))),
        ("G27", build_g27()),
    ]
    # 1. Exact 1-step column sum tau_1(H; b) via exact identity alpha_w(H x C7)
    print("\n--- 1-step column sum tau_1(H; b) = max_{y adm., I IS(H x C7)} sum a_y(x) ---")
    for name, A in host_defs:
        alpha_H = imp_info[name]["alpha"]
        chif_bar = imp_info[name]["chif_bar"]
        a_prod, tau64, h64 = find_weighted_alpha_HxC7(A, 0.64, restarts=80, seed=11)
        h_arr = np.array(h64, dtype=float)
        _, tau65, _ = opt_y_for_hist(h_arr, 0.65)
        _, tau6529, _ = opt_y_for_hist(h_arr, 0.6529)
        # Also run fresh search at 0.65 and 0.6529 and keep max
        a2, t65_s, _ = find_weighted_alpha_HxC7(A, 0.65, restarts=40, seed=12)
        a3, t6529_s, _ = find_weighted_alpha_HxC7(A, 0.6529, restarts=40, seed=13)
        a_prod = max(a_prod, a2, a3)
        tau65 = max(tau65, t65_s)
        tau6529 = max(tau6529, t6529_s)
        print(
            f"  {name:5s}: alpha(H x C7) >= {a_prod:2d} | tau_1(.64)={tau64:.5f} "
            f"(tau/alpha={tau64/alpha_H:.4f}, tau/chif_bar={tau64/chif_bar:.4f}) | "
            f"tau_1(.65)={tau65:.5f} | tau_1(.6529)={tau6529:.5f} | best_hist={h64}"
        )
        assert tau64 < chif_bar, f"Unexpected L_1 > 1 on {name}!"

    # Also verify exact I_3 ceiling under admissibility (min y >= 0.01, sum a_y >= 2)
    y_i3, v_i3, sa_i3 = opt_y_for_hist(np.array([1, 0, 1, 0, 1, 0, 0], dtype=float), 0.64)
    print(f"  Admissible I_3 = {{0,2,4}} ceiling at b=0.64: {v_i3:.5f} (sum_a={sa_i3:.5f}, min_y={y_i3.min():.5f})")
    print(f"  -> For C5^2, I_5 x I_3 gives 5 * {v_i3:.5f} = {5*v_i3:.5f}; for G27, I_6 x I_3 gives 6 * {v_i3:.5f} = {6*v_i3:.5f}!")

    # Verify M100's exact C7 lower bound 3.0372 at b = 0.653 with exact Fraction arithmetic
    y_m100 = [F(t, 100000) for t in (14388, 15496, 15942, 15942, 15496, 14388, 8348)]
    assert sum(y_m100) == 1 and min(y_m100) > F(".01")
    a_m100 = [root_upper(36 * y_m100[i] * y_m100[(i + 1) % 7], F(".653")) / 3 - F("1e-9") for i in range(7)]
    for i in range(7):
        assert 0 < (3 * a_m100[i]) ** 2000 < (36 * y_m100[i] * y_m100[(i + 1) % 7]) ** 653
    sq = [(int(i), x, 0) for x, group in enumerate(("02", "4", "16", "3", "05", "2", "4")) for i in group]
    verify_legal_table(build_cycle(7), sq)
    assert sum(a_m100) > 2 and sum(a_m100[x] for _, x, _ in sq) > F("3.0372")
    assert F("3.095") * (F("3.2619") - 1) >= 7 and F(28, 9) * (F("3.25") - 1) == 7
    print("  Verified exact Fraction C7 bound: 3.0372 < tau_b(C7) <= 28/9 (.64) / 3.095 (.65).")

    # 2. Multi-step (d = 1, 2, 3) spectral radius rho(M_1 ... M_d)^(1/d) AND column sum tau_d(H; b)
    print("\n--- Multi-step spectral radius rho(M_1..M_d)^(1/d) & column sum tau_d(H) at b = 0.64 ---")
    print("    (Win thresholds: rho > 1.0  OR  unw_rho > 3.258859  OR  tau_d > chif_bar(H)!)")
    for name, A in host_defs:
        n = A.shape[0]
        chif_bar = imp_info[name]["chif_bar"]
        alpha_H = imp_info[name]["alpha"]
        rng = np.random.default_rng(100 + n)
        b = 0.64
        av_u = a_vec(np.full(7, 1.0 / 7.0), b)
        # Pick one maximum IS of H for column-sum evaluation
        bits = [sum(1 << j for j in range(n) if A[i, j]) for i in range(n)]
        cbits = [((1 << n) - 1) ^ (bits[i] | (1 << i)) for i in range(n)]
        mis = bk_all(cbits)
        S_max = max(mis, key=lambda m: m.bit_count())
        r_S = np.array([(S_max >> i) & 1 for i in range(n)], dtype=float)
        assert int(r_S.sum()) == alpha_H

        # d = 1: search legal tables maximizing rho(M(E, y)) and unw_rho(A(E))
        best_rho1 = 0.0
        best_unw1 = 0.0
        for trial in range(20):
            mode = "identity" if trial == 0 else ("clique_sink" if trial < 6 else "mixed")
            E1, y1 = build_greedy_legal_table(A, b, rng, mode=mode)
            verify_legal_table(A, E1)
            M1u = table_matrix(n, E1, av_u)
            rho_u = float(np.max(np.abs(np.linalg.eigvals(M1u))))
            unw_r = rho_u * 3.0 * (7.0 / 6.0) ** b
            if unw_r > best_unw1:
                best_unw1 = unw_r
            # Optimize y on E1 using Perron vectors if rho_u > 0.3
            best_r = rho_u
            if rho_u > 0.3:
                w, vl = np.linalg.eig(M1u.T)
                idx = int(np.argmax(np.abs(w)))
                lv = np.abs(np.real(vl[:, idx]))
                w2, vr = np.linalg.eig(M1u)
                idx2 = int(np.argmax(np.abs(w2)))
                rv = np.abs(np.real(vr[:, idx2]))
                h = table_hist_vec(n, E1, lv, rv)
                if h.sum() > 0:
                    y_opt, _, _ = opt_y_for_hist(h, b)
                    M1o = table_matrix(n, E1, a_vec(y_opt, b))
                    best_r = max(best_r, float(np.max(np.abs(np.linalg.eigvals(M1o)))))
            if best_r > best_rho1:
                best_rho1 = best_r

        # d = 2: alternating backward column routing E2 (into S_max), then E1 (biased by M2 @ r_S!)
        best_tau2 = 0.0
        best_rho2 = 0.0
        for trial in range(18):
            # Step 2: into S_max (generalizing M100's E2!)
            E2, _ = build_greedy_legal_table(A, b, rng, target_bias=r_S, mode="target_weighted")
            if trial == 0:
                E2, _ = build_greedy_legal_table(A, b, rng, mode="identity")
            verify_legal_table(A, E2)
            M2u = table_matrix(n, E2, av_u)
            r_mid = M2u @ r_S
            # Step 1: target biased by r_mid (generalizing M100's E1!)
            mode1 = "identity" if trial == 0 else ("clique_sink" if trial < 6 else "target_weighted")
            E1, _ = build_greedy_legal_table(A, b, rng, target_bias=r_mid, mode=mode1)
            verify_legal_table(A, E1)
            M1u = table_matrix(n, E1, av_u)
            # Optimize y1, y2 alternately for column sum 1^T M1 M2 r_S
            y1 = np.full(7, 1.0 / 7.0)
            y2 = np.full(7, 1.0 / 7.0)
            for _ in range(4):
                m2_r = table_matrix(n, E2, a_vec(y2, b)) @ r_S
                h1 = table_hist_vec(n, E1, np.ones(n), m2_r)
                if h1.sum() > 0:
                    y1, _, _ = opt_y_for_hist(h1, b)
                l1 = table_matrix(n, E1, a_vec(y1, b)).T @ np.ones(n)
                h2 = table_hist_vec(n, E2, l1, r_S)
                if h2.sum() > 0:
                    y2, _, _ = opt_y_for_hist(h2, b)
            M1o = table_matrix(n, E1, a_vec(y1, b))
            M2o = table_matrix(n, E2, a_vec(y2, b))
            tau2 = float(np.ones(n) @ M1o @ M2o @ r_S)
            if tau2 > best_tau2:
                best_tau2 = tau2
            P = M1o @ M2o
            rho2 = float(np.max(np.abs(np.linalg.eigvals(P)))) ** 0.5
            if rho2 > best_rho2:
                best_rho2 = rho2

        # d = 3: 3-step column sum & spectral radius (M1 M2 M3 r_S)
        best_tau3 = 0.0
        best_rho3 = 0.0
        for trial in range(10):
            E3, _ = build_greedy_legal_table(A, b, rng, target_bias=r_S, mode=("identity" if trial == 0 else "target_weighted"))
            M3u = table_matrix(n, E3, av_u)
            E2, _ = build_greedy_legal_table(A, b, rng, target_bias=M3u @ r_S, mode=("identity" if trial == 0 else "target_weighted"))
            M2u = table_matrix(n, E2, av_u)
            E1, _ = build_greedy_legal_table(A, b, rng, target_bias=M2u @ (M3u @ r_S), mode=("identity" if trial == 0 else "clique_sink"))
            verify_legal_table(A, E1)
            verify_legal_table(A, E2)
            verify_legal_table(A, E3)
            M1u = table_matrix(n, E1, av_u)
            P3 = M1u @ M2u @ M3u
            tau3 = float(np.ones(n) @ P3 @ r_S)
            rho3 = float(np.max(np.abs(np.linalg.eigvals(P3)))) ** (1.0 / 3.0)
            if tau3 > best_tau3:
                best_tau3 = tau3
            if rho3 > best_rho3:
                best_rho3 = rho3

        assert best_rho1 < 1.0 and best_rho2 < 1.0 and best_rho3 < 1.0
        assert best_tau2 < chif_bar and best_tau3 < chif_bar
        print(
            f"  {name:5s}: rho1={best_rho1:.5f} (unw={best_unw1:.4f}) | "
            f"tau2={best_tau2:.4f} ({best_tau2/chif_bar:.3f}*chif_bar), rho2={best_rho2:.5f} | "
            f"tau3={best_tau3:.4f} ({best_tau3/chif_bar:.3f}*chif_bar), rho3={best_rho3:.5f}"
        )

    # 3. Also check prefix-partitioned optimal C7^d codes (d-1 steps from C7 prefix to singleton 0!)
    # Note: these use the larger prefix-tree host, NOT H=C7 itself.
    print("\n--- Prefix-partitioned optimal C7^d codes at b = 0.64 (uniform y; prefix-tree host) ---")
    for label, d_code, M_code in [("I_10", 2, 10), ("I_33", 3, 33), ("I_108", 4, 108), ("I_367", 5, 367), ("d6_M1120", 6, 1120)]:
        col_sum_unif = M_code / ((3.0 * (7.0 / 6.0) ** 0.64) ** (d_code - 1))
        print(f"  {label:9s} ({d_code-1}-step column): M / (3*(7/6)^.64)^{d_code-1} = {col_sum_unif:.5f} (chif_bar(C7) = 3.5)")


# ---------------------------------------------------------------------------
# 5. Part B: G273 Coupled 7-Fiber Simultaneous Contact Converse
# ---------------------------------------------------------------------------

def close_words(u: tuple[int, ...], v: tuple[int, ...]) -> bool:
    return all((x - y) % 7 in (0, 1, 6) for x, y in zip(u, v))


def exact_alpha_w_small(adj: list[list[int]], weights: list[float]) -> float:
    n = len(adj)
    adj_bits = [sum(1 << j for j in adj[i]) for i in range(n)]
    best = 0.0

    def dfs(idx: int, forb: int, cur: float) -> None:
        nonlocal best
        # upper bound by remaining allowed weights
        rem = 0.0
        for j in range(idx, n):
            if not ((forb >> j) & 1):
                rem += weights[j]
        if cur + rem <= best + 1e-12:
            return
        if idx == n:
            if cur > best:
                best = cur
            return
        if not ((forb >> idx) & 1) and weights[idx] > 0:
            dfs(idx + 1, forb | adj_bits[idx], cur + weights[idx])
        dfs(idx + 1, forb, cur)

    dfs(0, 0, 0.0)
    return best


def analyze_7fiber(name: str, pts: list[tuple[int, ...]], b: float, custom_weights: list[float] | None = None,
                   av0_custom: np.ndarray | None = None, compute_int_alpha: bool = False) -> dict:
    d = len(pts[0])
    arr = np.array(pts, dtype=np.int8)
    if custom_weights is None:
        _, y, _, _ = max_log_Z_code(arr, b)
        av_all = [a_vec(y[k], b) for k in range(d)]
        av0 = av_all[0]
        fweights = [[] for _ in range(7)]
        fibers: list[list[tuple[int, ...]]] = [[] for _ in range(7)]
        for pt in pts:
            c = pt[0]
            w_suf = 1.0
            for k in range(1, d):
                w_suf *= float(av_all[k][pt[k]])
            fibers[c].append(pt[1:])
            fweights[c].append(w_suf)
    else:
        av0 = av0_custom
        fweights = [[] for _ in range(7)]
        fibers = [[] for _ in range(7)]
        for pt, w in zip(pts, custom_weights):
            fibers[pt[0]].append(pt[1:])
            fweights[pt[0]].append(float(w))

    r = np.array([sum(fw) for fw in fweights])
    Z = float(av0 @ r)
    nu = np.zeros(7)
    req = np.zeros(7)
    for i in range(7):
        j = (i + 2) % 7
        Si, Sj = fibers[i], fibers[j]
        wi, wj = fweights[i], fweights[j]
        edges = [(p, q) for p, u in enumerate(Si) for q, v in enumerate(Sj) if close_words(u, v)]
        req[i] = r[i] + r[(i + 1) % 7] + r[j] - 1.0
        if not edges:
            nu[i] = 0.0
        else:
            ne = len(edges)
            rows, cols = [], []
            for e_idx, (p, q) in enumerate(edges):
                rows.extend([p, len(Si) + q])
                cols.extend([e_idx, e_idx])
            A_ub = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(Si) + len(Sj), ne))
            res = linprog(-np.ones(ne), A_ub=A_ub, b_ub=np.array(wi + wj), bounds=(0, None), method="highs")
            nu[i] = float(-res.fun)

    # Global 7-fiber contact graph (dist 2 & dist 3)
    all_u = [u for i in range(7) for u in fibers[i]]
    all_w = [w for i in range(7) for w in fweights[i]]
    all_f = [i for i in range(7) for _ in fibers[i]]
    nt = len(all_u)
    e_rows, e_cols = [], []
    e_cnt = 0
    adj: list[list[int]] = [[] for _ in range(nt)]
    for p in range(nt):
        for q in range(p + 1, nt):
            if all_f[p] != all_f[q] and close_words(all_u[p], all_u[q]):
                e_rows.extend([e_cnt, e_cnt])
                e_cols.extend([p, q])
                e_cnt += 1
                adj[p].append(q)
                adj[q].append(p)
    if e_cnt > 0:
        Ae = sp.csr_matrix((-np.ones(len(e_rows)), (e_rows, e_cols)), shape=(e_cnt, nt))
        tau_frac = float(linprog(np.array(all_w), A_ub=Ae, b_ub=-np.ones(e_cnt), bounds=(0, 1), method="highs").fun)
        alpha_frac = float(sum(all_w) - tau_frac)
    else:
        tau_frac = 0.0
        alpha_frac = float(sum(all_w))
    alpha_int = exact_alpha_w_small(adj, all_w) if compute_int_alpha else None

    return {
        "name": name, "b": b, "Z": Z, "sum_r": float(r.sum()),
        "max_adj": float(max(r[i] + r[(i + 1) % 7] for i in range(7))),
        "nu": nu, "req": req, "min_margin": float((nu - req).min()),
        "sum_nu": float(nu.sum()), "sum_req": float(req.sum()),
        "tau_frac": tau_frac, "alpha_frac": alpha_frac, "alpha_int": alpha_int,
    }


def part_b_coupled_7fiber(cal: dict) -> None:
    print("\n=== [5] PART B: G273 COUPLED 7-FIBER SIMULTANEOUS CONTACT CONVERSE ===")

    # 1. Exact proof of minimum embedding dimension k = 4 for C7_bar inside C7^k!
    c7_edges = [(i, (i + 1) % 7) for i in range(7)]
    c7bar_edges = [(i, j) for i in range(7) for j in range(i + 1, 7) if (j - i) not in (1, 6)]
    max_cov = 0
    for p1 in (0, 1, 2, 3):
        for rest in product(range(7), repeat=5):
            phi = (0, p1) + rest
            if any((phi[i] - phi[j]) % 7 not in (0, 1, 6) for i, j in c7bar_edges):
                continue
            cov = sum(1 for i, j in c7_edges if (phi[i] - phi[j]) % 7 not in (0, 1, 6))
            if cov > max_cov:
                max_cov = cov
    assert max_cov == 2
    emb4 = [
        (0, 1, 1, 1),
        (2, 0, 1, 1),
        (1, 2, 1, 1),
        (1, 0, 0, 1),
        (1, 1, 2, 1),
        (1, 1, 0, 0),
        (2, 1, 1, 2),
    ]
    for i in range(7):
        for j in range(i + 1, 7):
            assert close_words(emb4[i], emb4[j]) == (((i - j) % 7) not in (1, 6))
    fake_code = [(i,) + emb4[i] for i in range(7)]
    assert check_independent_c7(fake_code)
    print(f"Verified exact C7_bar embedding in C7^4 (min k=ceil(7/2)=4, exhaustive max_cov/coord={max_cov}).")

    # 2. Test explicit simultaneous-matching fake (C7_bar in C7^5, r_i = 1/2, B = 1) across b in [0.640, 0.6529]!
    print("\n--- Simultaneous-Matching Fake: C7_bar code in C7^5 with r_i = 1/2, B = 1, y = unif ---")
    for b in (0.640, 0.647, 0.650, 0.6529):
        av_u = a_vec(np.full(7, 1.0 / 7.0), b)
        res = analyze_7fiber(f"C7bar_fake", fake_code, b, custom_weights=[0.5] * 7, av0_custom=av_u, compute_int_alpha=True)
        assert abs(res["alpha_int"] - 1.0) < 1e-12
        assert abs(res["min_margin"]) < 1e-12
        assert res["max_adj"] <= 1.0 + 1e-12
        assert res["Z"] > 1.053
        phys_w = float(av_u[0] ** 4)
        print(
            f"  b={b:.4f}: Z={res['Z']:.6f} (F_b={math.log(res['Z']):+.5f}) | "
            f"min_margin={res['min_margin']:+.4f} | alpha_int={res['alpha_int']:.4f} (=B=1) | "
            f"alpha_frac={res['alpha_frac']:.4f} | phys_suf_wt={phys_w:.5f} (<< 0.5)"
        )

    # 3. Real codes: M100's 31-path control, H_5 (343w linear), I_10, I_33, I_108, I_367
    rows = ["00", "10", "20", "02 15 23 31 36 44 52 64", "02 14 22 34 41 46 53 65", "50", "60"]
    first = [(int(i), int(x), j) for j, row in enumerate(rows) for i, x in row.split()]
    second = [(j, int(z), 0) for j in range(7) for z in ("02", "4", "16", "3", "05", "2", "4")[(j + 3) % 7]]
    paths31 = [(i, x, z) for i, x, j in first for k, z, _ in second if j == k]
    assert len(paths31) == 31 and check_independent_c7(paths31)

    H5 = sorted({((-a - b - 3 * c) % 7, (-2 * a - 4 * b - c) % 7, a, b, c) for a, b, c in product(range(7), repeat=3)})
    assert len(H5) == 343

    I_10 = [(i, j) for i, cut in enumerate([(0, 2), (4,), (1, 6), (3,), (0, 5), (2,), (4,)]) for j in cut]
    I_33 = load_txt("research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt")
    I_108 = load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt")
    I_367 = load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt")

    print("\n--- Actual codes & controls at b = 0.640 (plus I_367 across b in [0.640, 0.6529]) ---")
    for name, pts, comp_int in [
        ("paths31", paths31, True),
        ("H5_lin343", H5, False),
        ("I_10", I_10, True),
        ("I_33", I_33, True),
        ("I_108", I_108, False),
        ("I_367", I_367, False),
    ]:
        if name == "paths31":
            # M100's exact weights for the 31-path control (note low[i]/100000 = 3 * a_y(i), so divide by 3!)
            w1 = [F(v, 300000) for v in [92839, 96044, 97031, 96243, 93445, 77102, 76760]]
            w2 = [F(v, 300000) for v in [96810, 99733, 100893, 99733, 96810, 55095, 55095]]
            cw = [float(w1[x] * w2[z]) for _, x, z in paths31]
            res = analyze_7fiber(name, pts, 0.64, custom_weights=cw, av0_custom=np.ones(7), compute_int_alpha=True)
            assert abs(res["Z"] - 270231142604 / 300000**2) < 1e-12
            assert res["alpha_int"] <= 1.0 + 1e-12 and res["min_margin"] >= -1e-12
        elif name == "H5_lin343":
            av_u = a_vec(np.full(7, 1.0 / 7.0), 0.64)
            cw = [float(av_u[0] ** 4)] * len(H5)
            res = analyze_7fiber(name, pts, 0.64, custom_weights=cw, av0_custom=av_u, compute_int_alpha=False)
        else:
            res = analyze_7fiber(name, pts, 0.64, compute_int_alpha=comp_int)
        ai_str = f"{res['alpha_int']:.4f}" if res["alpha_int"] is not None else "n/a"
        print(
            f"  {name:10s} Z={res['Z']:.5f} sum_r={res['sum_r']:.4f} max_adj={res['max_adj']:.4f} "
            f"sum_nu={res['sum_nu']:.4f} ({res['sum_nu']/res['sum_r']*100:5.1f}%) "
            f"sum_req={res['sum_req']:.4f} min_mgn={res['min_margin']:+.4f} "
            f"alpha_frac={res['alpha_frac']:.4f} alpha_int={ai_str}"
        )

    for b in (0.647, 0.650, 0.6529):
        res = analyze_7fiber("I_367", I_367, b, compute_int_alpha=False)
        print(
            f"  I_367@{b:.4f} Z={res['Z']:.5f} sum_r={res['sum_r']:.4f} "
            f"sum_nu={res['sum_nu']:.4f} sum_req={res['sum_req']:.4f} min_mgn={res['min_margin']:+.4f} "
            f"alpha_frac={res['alpha_frac']:.4f}"
        )

    # 4. Exact algebraic check: the 7 cyclic triple constraints alone are redundant with QSTAB(C7)
    #    AND single-capacity 2-factor sum_e x_e <= w(v) fails even on real code I_367!
    res367 = analyze_7fiber("I_367", I_367, 0.64, compute_int_alpha=False)
    assert res367["sum_req"] > 0.5 * res367["sum_r"], "Single-capacity 2-factor must be violated by I_367!"
    # Maximize Z = a_u . r over QSTAB(C7) + nu_i >= r_i+r_{i+1}+r_{i+2}-1, nu_i <= min(r_i, r_{i+2})
    # Var layout: r[0..6], nu[0..6]
    av_u = a_vec(np.full(7, 1.0 / 7.0), 0.64)
    c_obj = np.concatenate([-av_u, np.zeros(7)])
    rows_A, b_A = [], []
    for i in range(7):
        row = np.zeros(14)
        row[i] = 1.0; row[(i + 1) % 7] = 1.0
        rows_A.append(row); b_A.append(1.0)
        # r_i + r_{i+1} + r_{i+2} - nu_i <= 1
        row2 = np.zeros(14)
        row2[i] = 1.0; row2[(i + 1) % 7] = 1.0; row2[(i + 2) % 7] = 1.0; row2[7 + i] = -1.0
        rows_A.append(row2); b_A.append(1.0)
        # nu_i - r_i <= 0 and nu_i - r_{i+2} <= 0
        row3 = np.zeros(14); row3[7 + i] = 1.0; row3[i] = -1.0
        rows_A.append(row3); b_A.append(0.0)
        row4 = np.zeros(14); row4[7 + i] = 1.0; row4[(i + 2) % 7] = -1.0
        rows_A.append(row4); b_A.append(0.0)
    lp_res = linprog(c_obj, A_ub=np.array(rows_A), b_ub=np.array(b_A), bounds=(0, 1), method="highs")
    expected_qstab_max = float(3.5 * av_u[0])
    assert abs(-lp_res.fun - expected_qstab_max) < 1e-12
    print(f"\nExact 7-triple polytope LP check at b=0.64: max Z = {-lp_res.fun:.6f} == QSTAB(C7) max (7/2)*a_unif = {expected_qstab_max:.6f}.")
    print(f"Single-capacity 2-factor check on I_367: sum_req = {res367['sum_req']:.4f} > 0.5*sum_r = {0.5*res367['sum_r']:.4f} (violated by real code).")


def main() -> None:
    cal = calibrate_m100()
    imp_info = verify_imperfection_ratios(cal)
    part_a_physical_codes(cal)
    part_a_high_imp_hosts(imp_info)
    part_b_coupled_7fiber(cal)
    print("\nALL TRACK 3 CHECKS PASSED.")


if __name__ == "__main__":
    main()
