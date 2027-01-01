#!/usr/bin/env python3
"""Move 126 Track 2 verifier:
  - Heterogeneous Tensor Legendre-Lovasz hierarchy LL_n(G) (Theorem 126.2)
    * Orbit association scheme cross-checked against full p^d FFT
    * Explicit counter-model elimination: Move 117 p_mix/p_3comp & Move 118/119 B_2
    * Calibration C_5^{1..3} = 2, 5, 5^{3/2}
    * C_7^{1..4} LP + iterative cutting-plane tightening on C_7^2
    * Flat survivor B_3 & non-product random weight sanity check
    * H_2^fiber LP (C1-C6) vs (C1-C6 + LL) at n=2,3,4
  - Lovasz Signed-Tiling Wavefunction Psi_I = 1_I * phi_n (Theorem 126.3)
  - Nonlinear 3-Point Shift-Intersection Fejer-Lovasz Coupling (Theorem 126.4)
"""
from __future__ import annotations

import json
import math
import sys
import time
from itertools import combinations_with_replacement, permutations
from math import factorial
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog, minimize

REPO_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track2_legendre_hierarchy_and_wavefunction.json"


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


def build_i10_c7() -> list[tuple[int, int]]:
    pts49 = [(a, b) for a in range(7) for b in range(7)]
    adj = [0] * 49
    for i in range(49):
        for j in range(49):
            if i == j:
                continue
            d0 = min((pts49[i][0] - pts49[j][0]) % 7, (pts49[j][0] - pts49[i][0]) % 7)
            d1 = min((pts49[i][1] - pts49[j][1]) % 7, (pts49[j][1] - pts49[i][1]) % 7)
            if max(d0, d1) <= 1:
                adj[i] |= 1 << j
    sol: list[list[tuple[int, int]] | None] = [None]

    def dfs(cur: list[int], avail: int) -> None:
        if sol[0] is not None:
            return
        if len(cur) == 10:
            sol[0] = [pts49[i] for i in cur]
            return
        if len(cur) + avail.bit_count() < 10:
            return
        while avail:
            lsb = avail & -avail
            v = lsb.bit_length() - 1
            avail ^= lsb
            dfs(cur + [v], avail & ~adj[v])
            if sol[0] is not None:
                return

    dfs([0], ((1 << 49) - 1) & ~1 & ~adj[0])
    assert sol[0] is not None
    return sol[0]


def load_c7_witnesses() -> dict[str, tuple[int, list[tuple[int, ...]]]]:
    i3: list[tuple[int, ...]] = [(0,), (2,), (4,)]
    i10: list[tuple[int, ...]] = build_i10_c7()

    p33 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod5_lean_round2/agents/lq-p5-w16/witness_d3_M33.json"
    with p33.open() as f:
        w33 = json.load(f)
    i33 = [tuple(int(c) for c in pt) for pt in w33["points"]]

    def load_txt(rel: str, expected_len: int, expected_d: int) -> list[tuple[int, ...]]:
        path = REPO_ROOT / rel
        pts = []
        with path.open() as f:
            for line in f:
                s = line.strip()
                if not s:
                    continue
                parts = s.split() if " " in s else list(s)
                pt = tuple(int(c) for c in parts)
                assert len(pt) == expected_d
                pts.append(pt)
        assert len(pts) == expected_len
        return pts

    i108 = load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt", 108, 4)
    i367 = load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt", 367, 5)
    out = {"I_3": (1, i3), "I_10": (2, i10), "I_33": (3, i33), "I_108": (4, i108), "I_367": (5, i367)}
    for name, (d, pts) in out.items():
        assert check_is_cycle(7, pts), f"Invalid witness {name}"
    return out


def vt_weighted_graph(adj: np.ndarray, w: np.ndarray, tol: float = 1e-10) -> float:
    n = adj.shape[0]
    w = np.asarray(w, dtype=float)
    assert w.shape == (n,) and np.all(w >= -1e-15)
    s = np.sqrt(np.maximum(w, 0.0))
    Wmat = np.outer(s, s)
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    edges = np.argwhere(np.triu(adj, k=1) == 1)
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(Wmat, X))), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol, max_iter=500)
    assert prob.status == cp.OPTIMAL, f"CLARABEL status={prob.status}"
    return float(prob.value)


def sym_to_full(p: int, w_sym: tuple[float, ...]) -> np.ndarray:
    h = (p - 1) // 2
    assert len(w_sym) == h + 1
    out = np.zeros(p, dtype=float)
    out[0] = w_sym[0]
    for j in range(1, h + 1):
        out[j] = w_sym[j]
        out[p - j] = w_sym[j]
    return out


def build_orbit_scheme(p: int, n: int) -> tuple[list[tuple[int, ...]], np.ndarray, np.ndarray]:
    h = (p - 1) // 2
    orbits: list[tuple[int, ...]] = []

    def gen(idx: int, rem: int, cur: list[int]) -> None:
        if idx == h:
            orbits.append(tuple(cur + [rem]))
            return
        for c in range(rem + 1):
            gen(idx + 1, rem - c, cur + [c])

    gen(0, n, [])
    sizes = []
    for r in orbits:
        sz = factorial(n)
        for j, c in enumerate(r):
            sz //= factorial(c)
            if j > 0:
                sz *= 2 ** c
        sizes.append(sz)
    sizes_arr = np.array(sizes, dtype=float)
    C1 = np.array([[math.cos(2.0 * math.pi * j * m / p) for m in range(h + 1)] for j in range(h + 1)])
    mult = [1] + [2] * h
    o2i = {o: i for i, o in enumerate(orbits)}
    M = len(orbits)
    K = np.zeros((M, M), dtype=float)
    for ki, ka in enumerate(orbits):
        dp: dict[tuple[int, ...], float] = {(0,) * (h + 1): 1.0}
        for j, cnt in enumerate(ka):
            for _ in range(cnt):
                ndp: dict[tuple[int, ...], float] = {}
                for st, val in dp.items():
                    for m in range(h + 1):
                        nst = list(st)
                        nst[m] += 1
                        nst_t = tuple(nst)
                        ndp[nst_t] = ndp.get(nst_t, 0.0) + val * mult[m] * C1[j, m]
                dp = ndp
        for zo, val in dp.items():
            K[ki, o2i[zo]] = val
    return orbits, sizes_arr, K


def cross_check_scheme_fft(p: int, d: int, pts: list[tuple[int, ...]]) -> float:
    h = (p - 1) // 2
    orbits, sizes, K = build_orbit_scheme(p, d)
    o2i = {o: i for i, o in enumerate(orbits)}
    arr = np.zeros([p] * d, dtype=float)
    for pt in pts:
        arr[pt] = 1.0
    M = len(pts)
    F = np.fft.fftn(arr)
    pk_full = (np.abs(F) ** 2) / (M * (p ** d))
    ac_full = np.fft.ifftn(np.abs(F) ** 2).real / M

    # Orbit-average A(z) and p(k)
    a_orb = np.zeros(len(orbits))
    p_orb = np.zeros(len(orbits))
    cnt = np.zeros(len(orbits))
    for idx in np.ndindex(*([p] * d)):
        r = [0] * (h + 1)
        for c in idx:
            r[min(c, p - c)] += 1
        oi = o2i[tuple(r)]
        a_orb[oi] += ac_full[idx]
        p_orb[oi] += pk_full[idx]
        cnt[oi] += 1.0
    assert np.allclose(cnt, sizes)
    a_orb /= sizes
    p_orb /= sizes
    p_from_K = (K @ a_orb) / (p ** d)
    err = float(np.max(np.abs(p_from_K - p_orb)))
    assert err < 1e-13, f"Krawtchouk vs FFT error {err} on C_{p}^{d}"
    return err


def sym_prod_eval(ws: list[tuple[float, ...]], orbit: tuple[int, ...]) -> float:
    types: list[int] = []
    for t, c in enumerate(orbit):
        types.extend([t] * c)
    n = len(types)
    tot = 0.0
    cnt = 0
    for perm in permutations(range(n)):
        pr = 1.0
        for j in range(n):
            pr *= ws[j][types[perm[j]]]
        tot += pr
        cnt += 1
    return tot / cnt


def orbit_autocorr_from_code(p: int, d: int, pts: list[tuple[int, ...]], orbits: list[tuple[int, ...]], sizes: np.ndarray) -> np.ndarray:
    h = (p - 1) // 2
    o2i = {o: i for i, o in enumerate(orbits)}
    counts = np.zeros(len(orbits), dtype=float)
    M = len(pts)
    for x in pts:
        for y in pts:
            r = [0] * (h + 1)
            for ax in range(d):
                diff = (x[ax] - y[ax]) % p
                r[min(diff, p - diff)] += 1
            counts[o2i[tuple(r)]] += 1.0
    return counts / (M * sizes)


def lovasz_kernel(p: int) -> tuple[np.ndarray, np.ndarray]:
    u1 = 1.0 / (2.0 * math.cos(math.pi / p))
    ks = np.arange(p, dtype=float)
    mu = 1.0 + 2.0 * u1 * np.cos(2.0 * math.pi * ks / p)
    mu[mu < 1e-12] = 0.0
    phi = np.fft.ifft(np.sqrt(mu)).real
    return phi, mu


def compute_psi(p: int, d: int, pts: list[tuple[int, ...]]) -> tuple[np.ndarray, np.ndarray]:
    _, mu = lovasz_kernel(p)
    arr = np.zeros([p] * d, dtype=float)
    for pt in pts:
        arr[pt] = 1.0
    F = np.fft.fftn(arr)
    sq = np.sqrt(mu)
    for ax in range(d):
        shape = [1] * d
        shape[ax] = p
        F *= sq.reshape(shape)
    psi = np.fft.ifftn(F).real
    return psi, mu


def three_ap_coupling(p: int, d: int, pts: list[tuple[int, ...]], vt_p: float) -> dict[str, float | int]:
    """Verify 2*(|I|/vt_p^d)*A_I(z)^2 <= A_I(z) + A_3(z) over all valid non-edge shifts z with z, 2z not in E_d."""
    M = len(pts)
    pt_set = set(pts)
    # Count pair differences z != 0 with z, 2z not in E_d
    def is_edge(vec: tuple[int, ...]) -> bool:
        for c in vec:
            t = c if c <= p - c else p - c
            if t > 1:
                return False
        return any(c != 0 for c in vec)

    pair_counts: dict[tuple[int, ...], int] = {}
    for x in pts:
        for y in pts:
            if x == y:
                continue
            z = tuple((y[ax] - x[ax]) % p for ax in range(d))
            pair_counts[z] = pair_counts.get(z, 0) + 1

    vt_d = vt_p ** d
    pref = 2.0 * M / vt_d
    violations = 0
    checked_shifts = 0
    max_ratio = 0.0
    max_gap_info: dict[str, float] = {}
    nonzero_a3_shifts = 0

    for z, cnt in pair_counts.items():
        if is_edge(z):
            continue
        z2 = tuple((2 * z[ax]) % p for ax in range(d))
        if is_edge(z2):
            continue
        checked_shifts += 1
        a_z = cnt / M
        # A_3(z) = |{x in I : x+z in I and x+2z in I}| / M
        t_cnt = 0
        for x in pts:
            xz = tuple((x[ax] + z[ax]) % p for ax in range(d))
            if xz in pt_set:
                x2z = tuple((x[ax] + z2[ax]) % p for ax in range(d))
                if x2z in pt_set:
                    t_cnt += 1
        a3_z = t_cnt / M
        if t_cnt > 0:
            nonzero_a3_shifts += 1
        lhs = pref * (a_z ** 2)
        rhs = a_z + a3_z
        if lhs > rhs + 1e-12:
            violations += 1
        ratio = lhs / rhs if rhs > 0 else 0.0
        if ratio > max_ratio:
            max_ratio = ratio
            max_gap_info = {"A_z": a_z, "A3_z": a3_z, "lhs": lhs, "rhs": rhs}

    assert violations == 0, f"Thm 126.4 violation on C_{p}^{d} M={M}"
    return {
        "M": M,
        "checked_shifts": checked_shifts,
        "nonzero_a3_shifts": nonzero_a3_shifts,
        "violations": violations,
        "max_ratio": max_ratio,
        "tightest": max_gap_info,
    }


def main() -> int:
    t0 = time.perf_counter()
    A5 = cs.build_cycle(5)
    A7 = cs.build_cycle(7)
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    mu_7 = [1.0 + 2.0 * u1_7 * math.cos(2.0 * math.pi * m / 7.0) for m in range(4)]
    tlam_7 = [mu_7[m] / mu_7[0] for m in range(3)]
    p0_7 = 1.0 / mu_7[0]
    vt7 = cs.VARTHETA_C7
    vt5 = cs.THETA_C5

    # Load witnesses
    i5_2: list[tuple[int, ...]] = [(x, (2 * x) % 5) for x in range(5)]
    i5_4_lin: list[tuple[int, ...]] = [(a, b, (2 * a) % 5, (2 * b) % 5) for a in range(5) for b in range(5)]
    i5_4_kf: list[tuple[int, ...]] = cs.c5_nonlinear_keyed_flat_4d()
    c7_w = load_c7_witnesses()

    # 1. Cross-check orbit scheme K against full p^d FFT
    fft_errs = {
        "C5_2": cross_check_scheme_fft(5, 2, i5_2),
        "C7_1": cross_check_scheme_fft(7, 1, c7_w["I_3"][1]),
        "C7_2": cross_check_scheme_fft(7, 2, c7_w["I_10"][1]),
        "C7_3": cross_check_scheme_fft(7, 3, c7_w["I_33"][1]),
    }

    # 2. Explicit counter-model eliminations (Thm 126.2(b))
    # 2a. Move 117 p_mix and p_3comp against plateau cut w = (1, 0.5, 1, 1, 1, 1, 0.5), vt = 3
    q_star = np.array([p0_7, 0.0, 0.0, 0.5 * (1.0 - p0_7), 0.5 * (1.0 - p0_7), 0.0, 0.0])
    A_qstar = (7.0 * np.fft.ifft(q_star).real)
    # Check A_{q^*} = (1, 0, 2*p0_7*..., ...) and sum_z A_{q^*}(z) w(z) = vt7!
    w_plat = np.array([1.0, 0.5, 1.0, 1.0, 1.0, 1.0, 0.5])
    val_qstar_plat = float(np.dot(A_qstar, w_plat))
    assert abs(val_qstar_plat - vt7) < 1e-12

    q1 = np.array([0.0, 0.5 / mu_7[1], 0.0, 0.5 * (1.0 - 1.0 / mu_7[1]), 0.5 * (1.0 - 1.0 / mu_7[1]), 0.0, 0.5 / mu_7[1]])
    A_q1 = 7.0 * np.fft.ifft(q1).real
    gamma0 = (p0_7 * mu_7[2]) / (p0_7 * mu_7[2] - A_q1[3])
    q_g0 = (1.0 - gamma0) * q_star + gamma0 * q1
    A_qg0 = 7.0 * np.fft.ifft(q_g0).real
    val_qg0_plat = float(np.dot(A_qg0, w_plat))

    g_ocean = 0.01788479
    eta_target_hi = 0.0978347
    alpha_mix = eta_target_hi / gamma0
    pmix_rows = []
    n_cross_pmix = None
    for n in range(1, 21):
        # sum_{z} A_mix(z) w_plat^{otimes n}(z) = (1-alpha) * val_qstar^n + alpha * val_qg0^n
        lhs = (1.0 - alpha_mix) * (val_qstar_plat ** n) + alpha_mix * (val_qg0_plat ** n)
        ratio = lhs / (3.0 ** n)
        if n_cross_pmix is None and ratio > 1.0:
            n_cross_pmix = n
        pmix_rows.append({"n": n, "lhs": lhs, "rhs": 3.0 ** n, "ratio": ratio})
    assert n_cross_pmix is not None

    # 3-comp mixture at g_ocean: e^{-ng} q^* + w_L q_{gL} + w_H q_{g0}
    gamma_L = 1.0 - math.exp(-g_ocean)
    q_gL = (1.0 - gamma_L) * q_star + gamma_L * q1
    val_qgL_plat = float(np.dot(7.0 * np.fft.ifft(q_gL).real, w_plat))
    p3comp_rows = []
    for n in [1, 2, 5, 10, 20, 50]:
        w_star = math.exp(-n * g_ocean)
        w_H = (eta_target_hi - (1.0 - w_star) * gamma_L) / (gamma0 - gamma_L)
        w_L = 1.0 - w_star - w_H
        lhs = w_star * (val_qstar_plat ** n) + w_L * (val_qgL_plat ** n) + w_H * (val_qg0_plat ** n)
        p3comp_rows.append({"n": n, "w_star": w_star, "w_L": w_L, "w_H": w_H, "ratio": lhs / (3.0 ** n)})

    # 2b. Move 118/119 B_2 explicitly against {+-3}^2 clique cut u = v = (0,0,0,1), vt = 1
    B2 = np.zeros((7, 7), dtype=float)
    B2[0, 0] = p0_7 ** 2
    for s1 in (1, 6):
        for s3 in (3, 4):
            B2[s1, s3] = 0.5 * (p0_7 ** 2) * u1_7
            B2[s3, s1] = 0.5 * (p0_7 ** 2) * u1_7
    for s2 in (2, 5):
        for s3 in (3, 4):
            B2[s2, s3] = 0.5 * (p0_7 ** 2) * (u1_7 ** 2)
            B2[s3, s2] = 0.5 * (p0_7 ** 2) * (u1_7 ** 2)
    assert abs(float(np.sum(B2)) - 1.0) < 1e-14
    A_B2 = 49.0 * np.fft.ifft2(B2).real
    assert abs(A_B2[0, 1]) < 1e-13 and abs(A_B2[1, 1]) < 1e-13
    assert float(np.min(A_B2)) > -1e-13
    b2_clique_33_sum = float(A_B2[3, 3] + A_B2[3, 4] + A_B2[4, 3] + A_B2[4, 4])
    assert b2_clique_33_sum > 1.14, f"Unexpected B_2 clique sum: {b2_clique_33_sum}"

    # 3. Calibration: C_5^{1..3} heterogeneous Legendre-Lovasz LP
    w_pool_5 = [
        (1, 0, 0), (0, 1, 0), (0, 0, 1),
        (1, 0, 1), (1, 1, 0), (0, 1, 1),
        (1, 0.5, 1), (1, 1, 0.5), (0.5, 1, 1), (1, 1, 1),
        (1, 0.2, 1.5), (1.5, 0.8, 0.4),
    ]
    vt_5 = [vt_weighted_graph(A5, sym_to_full(5, w)) for w in w_pool_5]
    c5_ll_rows = []
    for n in [1, 2, 3]:
        orbits, sizes, K = build_orbit_scheme(5, n)
        M = len(orbits)
        idx0 = orbits.index((n, 0, 0))
        ll_rows = []
        ll_rhs = []
        for comb in combinations_with_replacement(range(len(w_pool_5)), n):
            ws = [w_pool_5[i] for i in comb]
            rhs = 1.0
            for i in comb:
                rhs *= vt_5[i]
            row = np.array([sizes[idx] * sym_prod_eval(ws, r) for idx, r in enumerate(orbits)])
            ll_rows.append(row)
            ll_rhs.append(rhs)
        A_ub = np.vstack([-K, K - sizes[None, :], np.array(ll_rows)])
        b_ub = np.concatenate([np.zeros(2 * M), np.array(ll_rhs)])
        A_eq = []
        b_eq = []
        for i, r in enumerate(orbits):
            if i == idx0:
                row = np.zeros(M)
                row[i] = 1.0
                A_eq.append(row)
                b_eq.append(1.0)
            elif r[2] == 0 and r[1] >= 1:
                row = np.zeros(M)
                row[i] = 1.0
                A_eq.append(row)
                b_eq.append(0.0)
        res = linprog(-sizes, A_ub=A_ub, b_ub=b_ub, A_eq=np.array(A_eq), b_eq=np.array(b_eq), bounds=(0, 1), method="highs")
        assert res.success
        val = float(-res.fun)
        c5_ll_rows.append({"n": n, "ll_lp": val, "root": val ** (1.0 / n), "sqrt5": vt5})
        if n >= 2:
            assert abs(val - vt5 ** n) < 1e-6
        else:
            assert abs(val - 2.0) < 1e-8

    # 4. C_7^{1..4} Heterogeneous Legendre-Lovasz LP + iterative cutting-plane tightening on C_7^2
    w_pool_7 = [
        (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1),
        (1, 0, 1, 1), (1, 0, 1, 0), (1, 0, 0, 1),
        (0, 1, 1, 1), (0, 1, 0, 1), (0, 1, 1, 0), (0, 0, 1, 1),
        (1, 0.5, 1, 1), (1, 0.8, 1, 1), (1, 1, 1, 1),
        (1.5, 1.312, 0.889, 0.55), (0.5, 0.688, 1.111, 1.45),
        (1.5, 0.889, 0.55, 1.312), (0.5, 1.111, 1.45, 0.688),
        (1.5, 0.55, 1.312, 0.889), (0.5, 1.45, 0.688, 1.111),
    ]
    vt_cache_7: dict[tuple[float, ...], float] = {}

    def get_vt7(ws: tuple[float, ...]) -> float:
        key = tuple(round(float(x), 8) for x in ws)
        if key not in vt_cache_7:
            vt_cache_7[key] = vt_weighted_graph(A7, sym_to_full(7, ws), tol=1e-10)
        return vt_cache_7[key]

    vt_7 = [get_vt7(w) for w in w_pool_7]

    c7_ll_rows = []
    b3_summary: dict[str, float | list] = {}
    sol_c7_n2 = None
    orbits2 = sizes2 = K2 = None
    ll_rows_2: list[np.ndarray] = []
    ll_rhs_2: list[float] = []
    A_eq_2 = b_eq_2 = None
    A_ub_base_2 = None

    for n in [1, 2, 3, 4]:
        orbits, sizes, K = build_orbit_scheme(7, n)
        M = len(orbits)
        idx0 = orbits.index((n, 0, 0, 0))
        pool_idx = list(range(len(w_pool_7))) if n <= 3 else [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 14]
        ll_rows = []
        ll_rhs = []
        for comb in combinations_with_replacement(pool_idx, n):
            ws = [w_pool_7[i] for i in comb]
            rhs = 1.0
            for i in comb:
                rhs *= vt_7[i]
            row = np.array([sizes[idx] * sym_prod_eval(ws, r) for idx, r in enumerate(orbits)])
            ll_rows.append(row)
            ll_rhs.append(rhs)
        A_ub_base = np.vstack([-K, K - sizes[None, :]])
        A_ub = np.vstack([A_ub_base, np.array(ll_rows)])
        b_ub = np.concatenate([np.zeros(2 * M), np.array(ll_rhs)])
        A_eq = []
        b_eq = []
        for i, r in enumerate(orbits):
            if i == idx0:
                row = np.zeros(M)
                row[i] = 1.0
                A_eq.append(row)
                b_eq.append(1.0)
            elif r[2] == 0 and r[3] == 0 and r[1] >= 1:
                row = np.zeros(M)
                row[i] = 1.0
                A_eq.append(row)
                b_eq.append(0.0)
        A_eq_arr = np.array(A_eq)
        b_eq_arr = np.array(b_eq)
        res = linprog(-sizes, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq_arr, b_eq=b_eq_arr, bounds=(0, 1), method="highs")
        assert res.success
        val = float(-res.fun)
        c7_ll_rows.append({
            "n": n,
            "ncuts": len(ll_rows),
            "ll_lp": val,
            "vt7_n": vt7 ** n,
            "root": val ** (1.0 / n),
            "gap_below_vt7": vt7 - val ** (1.0 / n),
        })
        if n == 2:
            sol_c7_n2 = res.x.copy()
            orbits2, sizes2, K2 = orbits, sizes, K
            ll_rows_2 = ll_rows
            ll_rhs_2 = ll_rhs
            A_eq_2, b_eq_2 = A_eq_arr, b_eq_arr
            A_ub_base_2 = A_ub_base
        if n == 3:
            nz = []
            max_nz = 0.0
            for r, v in zip(orbits, res.x):
                if r != (3, 0, 0, 0) and v > 1e-6:
                    max_nz = max(max_nz, float(v))
                    nz.append({"orbit": list(r), "a": float(v)})
            b3_summary = {"val": val, "max_nonzero_A": max_nz, "support": nz}
            assert abs(val - vt7 ** 3) < 1e-6
        if n == 4:
            assert abs(val - vt7 ** 4) < 1e-6

    # Iterative cutting-plane tightening on C_7^2
    assert sol_c7_n2 is not None and orbits2 is not None and sizes2 is not None and K2 is not None
    assert A_eq_2 is not None and b_eq_2 is not None and A_ub_base_2 is not None
    a_i10 = orbit_autocorr_from_code(7, 2, c7_w["I_10"][1], orbits2, sizes2)
    rng = np.random.default_rng(126)
    cp_history = [{"round": 0, "ll_lp": float(np.dot(sizes2, sol_c7_n2)), "root": float(np.dot(sizes2, sol_c7_n2)) ** 0.5, "cuts_added": 0}]
    a_cur = sol_c7_n2.copy()

    def build_pair_row(u: tuple[float, ...], v: tuple[float, ...]) -> np.ndarray:
        row = np.zeros(len(orbits2))
        for idx, r in enumerate(orbits2):
            types = []
            for t, cnt in enumerate(r):
                types.extend([t] * cnt)
            t1, t2 = types
            row[idx] = sizes2[idx] * 0.5 * (u[t1] * v[t2] + u[t2] * v[t1])
        return row

    extra_cuts = 0
    for rnd in range(1, 7):
        # Fast candidate scan (35 random + structured pairs) to pick top seed
        best_ratio = 1.0
        best_uv = None
        cand_pairs: list[tuple[np.ndarray, np.ndarray]] = []
        # Structured perturbations around boundary cliques/stars
        for u0 in [(0, 0, 1, 1), (1, 0.5, 1, 1), (1, 0, 1, 0), (1, 0, 0, 1), (1, 0.8, 1, 1), (0, 0, 0, 1), (1, 1, 0, 0)]:
            v0 = rng.uniform(0.0, 2.0, size=4)
            cand_pairs.append((np.array(u0, dtype=float), v0))
        for _ in range(30):
            cand_pairs.append((rng.uniform(0.0, 2.0, size=4), rng.uniform(0.0, 2.0, size=4)))

        # Pre-evaluate ratio quickly and refine top 2 with Nelder-Mead (bounded to [0, 2])
        scored = []
        for u_arr, v_arr in cand_pairs:
            ut = tuple(float(x) for x in u_arr)
            vt_t = tuple(float(x) for x in v_arr)
            vu = get_vt7(ut)
            vv = get_vt7(vt_t)
            if vu * vv < 1e-12:
                continue
            rval = float(np.dot(build_pair_row(ut, vt_t), a_cur)) / (vu * vv)
            scored.append((rval, np.concatenate([u_arr, v_arr])))
        scored.sort(key=lambda x: x[0], reverse=True)

        added_this = 0
        for _, x0 in scored[:2]:
            def obj(x: np.ndarray) -> float:
                xc = np.clip(x, 0.0, 2.0)
                if np.max(xc[:4]) < 1e-4 or np.max(xc[4:]) < 1e-4:
                    return 0.0
                ut = tuple(float(z) for z in xc[:4])
                vt_t = tuple(float(z) for z in xc[4:])
                vu = get_vt7(ut)
                vv = get_vt7(vt_t)
                return -float(np.dot(build_pair_row(ut, vt_t), a_cur)) / (vu * vv)

            opt = minimize(obj, x0, method="Nelder-Mead", options={"maxfev": 60, "xatol": 1e-2, "fatol": 1e-4})
            xc = np.clip(opt.x, 0.0, 2.0)
            ratio = -float(opt.fun)
            if ratio > 1.0 + 1e-6:
                ut = tuple(float(z) for z in xc[:4])
                vt_t = tuple(float(z) for z in xc[4:])
                row = build_pair_row(ut, vt_t)
                rhs = get_vt7(ut) * get_vt7(vt_t)
                # Verify real I_10 obeys the cut!
                assert float(np.dot(row, a_i10)) <= rhs + 1e-9
                ll_rows_2.append(row)
                ll_rhs_2.append(rhs)
                added_this += 1
                extra_cuts += 1
                if ratio > best_ratio:
                    best_ratio = ratio
                    best_uv = (list(np.round(ut, 4)), list(np.round(vt_t, 4)))

        if added_this == 0:
            break
        A_ub_new = np.vstack([A_ub_base_2, np.array(ll_rows_2)])
        b_ub_new = np.concatenate([np.zeros(2 * len(orbits2)), np.array(ll_rhs_2)])
        res2 = linprog(-sizes2, A_ub=A_ub_new, b_ub=b_ub_new, A_eq=A_eq_2, b_eq=b_eq_2, bounds=(0, 1), method="highs")
        assert res2.success
        a_cur = res2.x.copy()
        val2 = float(-res2.fun)
        assert val2 >= 10.0 - 1e-9, f"Bug: LL_2(C_7) dropped below alpha(C_7^2)=10: {val2}"
        cp_history.append({
            "round": rnd,
            "ll_lp": val2,
            "root": val2 ** 0.5,
            "cuts_added": added_this,
            "max_viol_ratio": best_ratio,
            "uv": best_uv,
        })

    # 5. Non-product random weight sanity check: vt(G, W) >= vt(G) * mean(W) (200 trials, incl. C_7^2 49-dim)
    A7_sq = cs.strong_product(A7, A7)
    min_ratio_c7 = float("inf")
    for _ in range(150):
        w = rng.uniform(0.0, 2.0, size=7)
        val = vt_weighted_graph(A7, w, tol=1e-9)
        min_ratio_c7 = min(min_ratio_c7, val / (vt7 * float(np.mean(w))))
    min_ratio_c7sq = float("inf")
    for _ in range(50):
        w = rng.uniform(0.0, 2.0, size=49)
        val = vt_weighted_graph(A7_sq, w, tol=1e-8)
        min_ratio_c7sq = min(min_ratio_c7sq, val / ((vt7 ** 2) * float(np.mean(w))))
    assert min_ratio_c7 >= 1.0 - 1e-8
    assert min_ratio_c7sq >= 1.0 - 1e-7

    # 6. H_2^fiber LP (C1-C6) vs (C1-C6 + Heterogeneous LL) at n=2,3,4
    eta_min = 0.0294890
    h2_rows = []
    for n in [2, 3, 4]:
        orbits, sizes, K = build_orbit_scheme(7, n)
        M = len(orbits)
        idx0 = orbits.index((n, 0, 0, 0))
        A_eq = []
        b_eq = []
        for i, r in enumerate(orbits):
            if i == idx0:
                row = np.zeros(M); row[i] = 1.0; A_eq.append(row); b_eq.append(1.0)
            elif r[2] == 0 and r[3] == 0 and r[1] >= 1:
                row = np.zeros(M); row[i] = 1.0; A_eq.append(row); b_eq.append(0.0)
        A_eq.append(sizes.copy()); b_eq.append((vt7 ** n) * math.exp(-n * g_ocean))
        eta_row = np.zeros(M)
        h2_obj = np.zeros(M)
        for ki, r in enumerate(orbits):
            if r[3] == 0:
                tl = (tlam_7[1] ** r[1]) * (tlam_7[2] ** r[2])
                coeff = (sizes[ki] * tl) / (vt7 ** n)
                eta_row += coeff * ((r[1] + r[2]) / n) * K[ki]
                h2_obj += coeff * ((r[1] * (1.0 - tlam_7[1]) + r[2] * (1.0 - tlam_7[2])) / n) * K[ki]
        A_ub_base = np.vstack([-K, K - sizes[None, :], -eta_row[None, :]])
        b_ub_base = np.concatenate([np.zeros(2 * M), [-eta_min]])
        res_base = linprog(h2_obj, A_ub=A_ub_base, b_ub=b_ub_base, A_eq=np.array(A_eq), b_eq=np.array(b_eq), bounds=(0, 1), method="highs")
        assert res_base.success

        pool_idx = list(range(16)) if n <= 3 else list(range(12))
        ll_rows = []
        ll_rhs = []
        for comb in combinations_with_replacement(pool_idx, n):
            ws = [w_pool_7[i] for i in comb]
            rhs = 1.0
            for i in comb:
                rhs *= vt_7[i]
            ll_rows.append(np.array([sizes[idx] * sym_prod_eval(ws, r) for idx, r in enumerate(orbits)]))
            ll_rhs.append(rhs)
        res_ll = linprog(
            h2_obj,
            A_ub=np.vstack([A_ub_base, np.array(ll_rows)]),
            b_ub=np.concatenate([b_ub_base, np.array(ll_rhs)]),
            A_eq=np.array(A_eq),
            b_eq=np.array(b_eq),
            bounds=(0, 1),
            method="highs",
        )
        assert res_ll.success
        h2_rows.append({
            "n": n,
            "h2_base": float(res_base.fun),
            "h2_with_ll": float(res_ll.fun),
            "gap": float(res_ll.fun - res_base.fun),
        })

    # 7. Lovasz signed-tiling wavefunction Psi_I = 1_I * phi_n (Thm 126.3)
    kernel_rows = []
    for p in [5, 7, 9, 11, 13]:
        phi, mu = lovasz_kernel(p)
        conv = np.fft.ifft(np.fft.fft(phi) ** 2).real
        g1 = np.fft.ifft(mu).real
        conv_err = float(np.max(np.abs(conv - g1)))
        assert conv_err < 1e-13
        l2 = float(np.linalg.norm(phi))
        assert abs(l2 - 1.0) < 1e-13
        vt_p = p * math.cos(math.pi / p) / (1.0 + math.cos(math.pi / p))
        h = (p - 1) // 2
        tail_signs = [1 if phi[j] > 0 else -1 for j in range(h + 1)]
        expected_signs = [1, 1] + [(-1) ** (j - 1) for j in range(2, h + 1)]
        assert tail_signs == expected_signs, f"Sign mismatch C_{p}: {tail_signs} vs {expected_signs}"
        kernel_rows.append({
            "p": p,
            "phi_0_to_h": [float(phi[j]) for j in range(h + 1)],
            "conv_err": conv_err,
            "l2_norm": l2,
            "l1_over_sum": float(np.sum(np.abs(phi)) / np.sum(phi)),
            "self_spike_ratio": float(phi[0] / math.sqrt(vt_p / p)),
            "tail_signs": tail_signs,
        })

    psi_rows = []
    for cname, p, d, pts in [
        ("C5_2", 5, 2, i5_2),
        ("C5_4_lin", 5, 4, i5_4_lin),
        ("C5_4_kf", 5, 4, i5_4_kf),
        ("C7_I3", 7, 1, c7_w["I_3"][1]),
        ("C7_I10", 7, 2, c7_w["I_10"][1]),
        ("C7_I33", 7, 3, c7_w["I_33"][1]),
        ("C7_I108", 7, 4, c7_w["I_108"][1]),
        ("C7_I367", 7, 5, c7_w["I_367"][1]),
    ]:
        psi, mu = compute_psi(p, d, pts)
        M = len(pts)
        vt_p = p * math.cos(math.pi / p) / (1.0 + math.cos(math.pi / p))
        mean = float(np.mean(psi))
        var_num = float(np.var(psi))
        var_exact = (M / (p ** d)) * (1.0 - M / (vt_p ** d))
        var_err = abs(var_num - var_exact)
        assert var_err < 1e-12, f"Var err {var_err} on {cname}"
        in_I = np.array([psi[pt] for pt in pts])
        if p == 5:
            assert float(np.std(psi)) < 1e-14, f"C5 non-flat on {cname}"

        # Exact codeword-excess identity: E_{x in I}[Psi_I(x)] / E_u[Psi_I(u)] = (vt_p^d / M) * E_{pi_IS}[tlam^{-1/2}]
        arr = np.zeros([p] * d, dtype=float)
        for pt in pts:
            arr[pt] = 1.0
        F = np.fft.fftn(arr)
        p_k = (np.abs(F) ** 2) / (M * (p ** d))
        # Build tlam grid
        tlam_1d = mu / mu[0]
        tlam_grid = np.ones([p] * d, dtype=float)
        for ax in range(d):
            shape = [1] * d
            shape[ax] = p
            tlam_grid *= tlam_1d.reshape(shape)
        # pi_IS(k) = p(k) * tlam(k) / p0_p^d = (p / vt_p)^d * tlam(k) * p(k)  (supported on tlam > 0)
        mask = tlam_grid > 1e-12
        pi_is = ((p / vt_p) ** d) * tlam_grid[mask] * p_k[mask]
        assert abs(float(np.sum(pi_is)) - 1.0) < 1e-12
        excess_rhs = (vt_p ** d / M) * float(np.sum(pi_is / np.sqrt(tlam_grid[mask])))
        excess_lhs = float(np.mean(in_I) / mean)
        excess_err = abs(excess_lhs - excess_rhs)
        assert excess_err < 1e-12, f"Excess err {excess_err} on {cname}"

        psi_rows.append({
            "code": cname,
            "p": p,
            "d": d,
            "M": M,
            "mean": mean,
            "std_over_mean": float(np.std(psi) / mean),
            "var_err": var_err,
            "excess_lhs": excess_lhs,
            "excess_rhs": excess_rhs,
            "excess_err": excess_err,
            "in_I_min_over_mean": float(np.min(in_I) / mean),
            "in_I_max_over_mean": float(np.max(in_I) / mean),
            "min_over_mean": float(np.min(psi) / mean),
            "max_over_mean": float(np.max(psi) / mean),
            "neg_frac": float(np.mean(psi < 0.0)),
            "l4_over_l2": float((np.mean(psi ** 4) ** 0.25) / math.sqrt(np.mean(psi ** 2))),
        })

    # 8. Nonlinear 3-point shift-intersection Fejer-Lovasz coupling (Thm 126.4)
    ap3_rows = {
        "C5_2": three_ap_coupling(5, 2, i5_2, vt5),
        "C7_I10": three_ap_coupling(7, 2, c7_w["I_10"][1], vt7),
        "C7_I33": three_ap_coupling(7, 3, c7_w["I_33"][1], vt7),
        "C7_I108": three_ap_coupling(7, 4, c7_w["I_108"][1], vt7),
        "C7_I367": three_ap_coupling(7, 5, c7_w["I_367"][1], vt7),
    }

    elapsed = time.perf_counter() - t0
    report = {
        "status": "PASS",
        "elapsed_sec": round(elapsed, 3),
        "fft_crosscheck_max_err": fft_errs,
        "counter_model_eliminations": {
            "p_mix_qstar_plat_val": val_qstar_plat,
            "p_mix_n_cross": n_cross_pmix,
            "p_mix_ratio_base": val_qstar_plat / 3.0,
            "p_mix_table": pmix_rows,
            "p_3comp_table": p3comp_rows,
            "B2_clique_33_sum": b2_clique_33_sum,
            "B2_clique_violation_pct": 100.0 * (b2_clique_33_sum - 1.0),
        },
        "c5_ll_calibration": c5_ll_rows,
        "c7_ll_table": c7_ll_rows,
        "c7_n2_cutting_planes": cp_history,
        "b3_flat_survivor": b3_summary,
        "random_nonproduct_weight_min_ratios": {
            "C7_150_trials": min_ratio_c7,
            "C7sq_50_trials": min_ratio_c7sq,
        },
        "h2_fiber_lp_comparison": h2_rows,
        "lovasz_kernel_table": kernel_rows,
        "psi_wavefunction_table": psi_rows,
        "three_ap_coupling": ap3_rows,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with OUT_JSON.open("w") as f:
        json.dump(report, f, indent=2, allow_nan=False)

    print(f"[Track 2 PASS] elapsed={elapsed:.2f}s")
    print(f"  Krawtchouk vs FFT max err: {fft_errs}")
    print(f"  p_mix plateau violation: base={val_qstar_plat/3.0:.6f}, crosses 1.0 at n={n_cross_pmix}, n=20 ratio={pmix_rows[-1]['ratio']:.4f}")
    print(f"  B_2 {{+-3}}^2 clique cut: {b2_clique_33_sum:.6f} > 1.0 (+{100*(b2_clique_33_sum-1):.2f}%)")
    print(f"  C_7^2 cutting-plane LL_2: {cp_history[0]['ll_lp']:.8f} -> {cp_history[-1]['ll_lp']:.8f} (root {cp_history[-1]['root']:.8f}, extra cuts={extra_cuts})")
    print(f"  Non-product vt(G,W)/(vt(G)*mean(W)) min: C_7={min_ratio_c7:.6f}, C_7^2={min_ratio_c7sq:.6f}")
    print(f"  Psi_I max var_err={max(r['var_err'] for r in psi_rows):.2e}, max excess_err={max(r['excess_err'] for r in psi_rows):.2e}")
    print(f"  Thm 126.4 3-AP coupling max_ratio: " + ", ".join(f"{k}:{v['max_ratio']:.4f}" for k, v in ap3_rows.items()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
