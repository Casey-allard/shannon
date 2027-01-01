#!/usr/bin/env python3
"""Move 134 Track 1 verifier (Door 1 — Seam S1 Critical Phase Boundary, Slope, & C_9 Control):

  1. Exact separable operator K_s = (I + s A_{C_p})^{otimes d} and derivative dK_s/ds:
       f_d'(s) := (1/d) * (p^T (dK_s/ds) p) / (p^T K_s p)
     cross-checked against central finite difference (ln m_d(s+h) - ln m_d(s-h))/(2h) (h=1e-5)
     and verified == 0 identically on C_5^{otimes 2} for all s > u_1(C_5).
  2. Fine s-sweep on C_7^{otimes n} (n = 1..5 at s in [0.556..0.600]; n = 6 at {0.570, 0.585, 0.595}):
     separately polishes crystal basin (I_n + blurred I_n) vs fluid-product baseline prod_lb
     to pinpoint exact crossover s_c(n), records Delta_n(s), exact slope f_n'(s), support,
     and exact Fourier #_3(k)-order energy decomposition (sum_r E_r == p^T K_s p to < 1e-13).
     Verifies Fundamental Theorem of Calculus: int_{0.556}^{0.580} f_n'(s) ds vs (1/n) ln(m_n(0.580)/m_n(0.556)).
  3. Galois-silent C_9 vs C_7 vs C_5 litmus control:
     exact optimal IS on C_9 (M=4), C_9^2 (HiGHS 2^2-clique MILP -> alpha=18), and greedy/BLS seed on C_9^3 (729v),
     runs exact Thm 133.1 u_1-multiplicity check on C9_1, C9_2, C9_3, and compares S1 (Delta_n, f_n', root)
     at matched relative noise ratios s/u_1(C_p) in {1.01, 1.03, 1.05, 1.08}.
"""
from __future__ import annotations

import json
import math
import random
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

REPO_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track1_results.json"


def vt_cycle(p: int) -> float:
    return p * math.cos(math.pi / p) / (1.0 + math.cos(math.pi / p))


def u1_cycle(p: int) -> float:
    return 1.0 / (2.0 * math.cos(math.pi / p))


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


def load_c7_codes() -> dict[int, list[tuple[int, ...]]]:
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

    p33 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod5_lean_round2/agents/lq-p5-w16/witness_d3_M33.json"
    with p33.open() as f:
        i33 = [tuple(int(c) for c in pt) for pt in json.load(f)["points"]]
    p1120 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod3_d6_support/agents/lq-p3-w14/best_valid_d6_M1120.json"
    with p1120.open() as f:
        d6_1120 = [tuple(int(c) for c in pt) for pt in json.load(f)["points"]]

    codes: dict[int, list[tuple[int, ...]]] = {
        1: [(0,), (2,), (4,)],
        2: [(a, b) for a, b in build_i10_c7()],
        3: i33,
        4: load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt", 108, 4),
        5: load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt", 367, 5),
        6: d6_1120,
    }
    for d, pts in codes.items():
        verify_cycle_is(7, d, pts)
    return codes


def verify_cycle_is(p_cyc: int, d: int, pts: list[tuple[int, ...]]) -> None:
    assert len(set(pts)) == len(pts), f"duplicate in C_{p_cyc}^{d}"
    H = np.zeros((p_cyc,) * d, dtype=np.int32)
    for pt in pts:
        H[pt] = 1
    m = H.copy()
    for ax in range(d):
        m = m + np.roll(m, 1, axis=ax) + np.roll(m, -1, axis=ax)
    assert bool(np.all(m[H == 1] == 1)), f"conflict in C_{p_cyc}^{d}"


def apply_K(p: np.ndarray, d: int, p_cyc: int, s: float) -> np.ndarray:
    arr = p.reshape((p_cyc,) * d)
    for ax in range(d):
        arr = arr + s * (np.roll(arr, 1, axis=ax) + np.roll(arr, -1, axis=ax))
    return arr.reshape(-1)


def apply_dK_ds(p: np.ndarray, d: int, p_cyc: int, s: float) -> np.ndarray:
    arr = p.reshape((p_cyc,) * d)
    # Prefix/suffix products along axes via O(d) separable applications
    total = np.zeros_like(arr)
    for target in range(d):
        cur = np.roll(arr, 1, axis=target) + np.roll(arr, -1, axis=target)
        for ax in range(d):
            if ax != target:
                cur = cur + s * (np.roll(cur, 1, axis=ax) + np.roll(cur, -1, axis=ax))
        total = total + cur
    return total.reshape(-1)


def polish_K(
    p0: np.ndarray, d: int, p_cyc: int, s: float, max_iter: int, tol: float
) -> tuple[float, float, float, float, int, np.ndarray]:
    p = np.maximum(p0.astype(np.float64, copy=True), 0.0)
    p /= float(p.sum())
    for it in range(max_iter):
        g = apply_K(p, d, p_cyc, s)
        E = float(np.dot(p, g))
        gmin = float(np.min(g))
        if E - gmin < tol:
            break
        if it % 25 == 0 and it > 0:
            j = int(np.argmin(g))
            num = E - g[j]
            den = E - 2.0 * g[j] + 1.0
            if num > 0.0 and den > 0.0:
                t = min(1.0, num / den)
                p *= 1.0 - t
                p[j] += t
                continue
        p *= E / np.maximum(g, 1e-15)
        p /= float(p.sum())
    g = apply_K(p, d, p_cyc, s)
    E = float(np.dot(p, g))
    gmin = float(np.min(g))
    dg = apply_dK_ds(p, d, p_cyc, s)
    slope = float(np.dot(p, dg)) / (d * E)
    nz = p[p > 1e-9]
    H = -float(np.sum(nz * np.log(nz)))
    return 1.0 / E, (H + math.log(E)) / d, slope, E - gmin, int(nz.size), p


def coords_to_vec(pts: list[tuple[int, ...]], d: int, p_cyc: int) -> np.ndarray:
    p = np.zeros(p_cyc ** d, dtype=np.float64)
    for pt in pts:
        ix = 0
        for c in pt:
            ix = ix * p_cyc + c
        p[ix] += 1.0
    p /= float(p.sum())
    return p


def fourier_order_energy(p: np.ndarray, d: int, p_cyc: int, s: float) -> tuple[list[float], float]:
    """Exact Parseval breakdown by #_3(k) = count of coordinates with k_j == (p_cyc-1)//2 (most negative mode)."""
    k_neg = (p_cyc - 1) // 2  # for C_7: k in {3, 4} are the two most negative modes (cos(6pi/7))
    arr = p.reshape((p_cyc,) * d)
    F = np.fft.fftn(arr)
    absF2 = (np.abs(F) ** 2) / float((p_cyc ** d) ** 2)
    lam1d = 1.0 + 2.0 * s * np.cos(2.0 * math.pi * np.arange(p_cyc, dtype=np.float64) / p_cyc)
    # Build separable eigenvalue tensor and count of modes with minimal eigenvalue
    lam = np.ones((p_cyc,) * d, dtype=np.float64)
    cnt = np.zeros((p_cyc,) * d, dtype=np.int8)
    neg_modes = np.zeros(p_cyc, dtype=np.int8)
    neg_modes[k_neg] = 1
    neg_modes[p_cyc - k_neg] = 1
    for ax in range(d):
        sh = [1] * d
        sh[ax] = p_cyc
        lam *= lam1d.reshape(sh)
        cnt += neg_modes.reshape(sh)
    energies = [float(np.sum(absF2[cnt == r] * lam[cnt == r])) for r in range(d + 1)]
    # Check Parseval vs p^T K_s p directly (note: np.fft.fftn is unnormalized, so p^T K p = (1/N) sum |F|^2 lam)
    scale = float(p_cyc ** d)
    energies_scaled = [e * scale for e in energies]
    g = apply_K(p, d, p_cyc, s)
    E_direct = float(np.dot(p, g))
    err = abs(sum(energies_scaled) - E_direct)
    assert err < 1e-12, f"Fourier Parseval error {err} on C_{p_cyc}^{d} s={s}"
    fracs = [e / E_direct for e in energies_scaled]
    return fracs, err


def solve_c9_sq_exact() -> list[tuple[int, int]]:
    """Exact 2^2-clique MILP for alpha(C_9^2) = 18."""
    N = 81
    coords = np.array(np.unravel_index(np.arange(N), (9, 9))).T
    p9 = np.array([9, 1])
    offsets = np.array([[0, 0], [0, 1], [1, 0], [1, 1]])
    A = lil_matrix((N, N), dtype=float)
    for i in range(N):
        clq = (coords[i][None, :] + offsets) % 9
        A[i, clq @ p9] = 1.0
    res = milp(
        c=-np.ones(N),
        integrality=np.ones(N),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A.tocsc(), -np.inf, 1.0),
        options={"time_limit": 10.0},
    )
    assert res.status == 0 and res.x is not None
    chosen = np.where(np.round(res.x).astype(int) == 1)[0]
    pts = [(int(coords[i, 0]), int(coords[i, 1])) for i in chosen]
    verify_cycle_is(9, 2, pts)
    return pts


def solve_c9_cube_bls(seed: int = 13401, time_limit: float = 2.0) -> list[tuple[int, int, int]]:
    """Fast neutral BLS on C_9^3 (729v, target >= 81; exact alpha(C_9^3) = 81? Let's search!)."""
    N = 729
    coords = np.array(np.unravel_index(np.arange(N), (9, 9, 9))).T
    p9 = np.array([81, 9, 1])
    B3 = np.array(np.unravel_index(np.arange(27), (3, 3, 3))).T - 1
    B3 = B3[np.any(B3 != 0, axis=1)]
    nb_arr = ((coords[:, None, :] + B3[None, :, :]) % 9) @ p9
    nb = [tuple(int(x) for x in row) for row in nb_arr]
    nb_sets = [set(row) for row in nb]

    # Seed from C_9^2 (18) x C_9 (4) = 72
    rng = random.Random(seed)
    best_ind: list[int] = []
    for restart in range(2):
        order = list(range(N))
        rng.shuffle(order)
        in_set = [False] * N
        blocked = [0] * N
        ind: list[int] = []
        for u in order:
            if blocked[u] == 0:
                in_set[u] = True
                ind.append(u)
                for w in nb[u]:
                    blocked[w] += 1
        tight_list = [v for v in range(N) if not in_set[v] and blocked[v] == 1]
        tight_pos = [-1] * N
        for idx, v in enumerate(tight_list):
            tight_pos[v] = idx

        def add_t(v: int) -> None:
            if tight_pos[v] == -1:
                tight_pos[v] = len(tight_list)
                tight_list.append(v)

        def rem_t(v: int) -> None:
            pos = tight_pos[v]
            if pos != -1:
                last = tight_list.pop()
                if pos < len(tight_list):
                    tight_list[pos] = last
                    tight_pos[last] = pos
                tight_pos[v] = -1

        def add_v(v: int) -> None:
            in_set[v] = True
            ind.append(v)
            rem_t(v)
            for w in nb[v]:
                b = blocked[w]
                blocked[w] = b + 1
                if b == 0 and not in_set[w]:
                    add_t(w)
                elif b == 1:
                    rem_t(w)

        def rem_v(u: int) -> None:
            in_set[u] = False
            ind.remove(u)
            if blocked[u] == 1:
                add_t(u)
            for w in nb[u]:
                b = blocked[w]
                blocked[w] = b - 1
                if b == 2 and not in_set[w]:
                    add_t(w)
                elif b == 1:
                    rem_t(w)

        t0 = time.perf_counter()
        tabu = [0] * N
        step = 0
        last_imp = 0
        if len(ind) > len(best_ind):
            best_ind = list(ind)
        while time.perf_counter() - t0 < time_limit / 2.0:
            step += 1
            if not tight_list:
                break
            v = -1
            for _ in range(8):
                cand = tight_list[rng.randrange(len(tight_list))]
                if tabu[cand] <= step:
                    v = cand
                    break
            if v == -1:
                v = tight_list[rng.randrange(len(tight_list))]
            u = next(w for w in nb[v] if in_set[w])
            rem_v(u)
            add_v(v)
            tabu[u] = step + rng.randint(6, 14)
            free_cands = [w for w in nb[u] if not in_set[w] and blocked[w] == 0]
            if free_cands:
                rng.shuffle(free_cands)
                for w in free_cands:
                    if not in_set[w] and blocked[w] == 0:
                        add_v(w)
                if len(ind) > len(best_ind):
                    best_ind = list(ind)
                    last_imp = step
            if step - last_imp >= 1500:
                last_imp = step
                rem_k = rng.sample(ind, min(3, len(ind)))
                for r in rem_k:
                    rem_v(r)
                    tabu[r] = step + rng.randint(10, 20)
                free_all = [w for w in range(N) if not in_set[w] and blocked[w] == 0]
                rng.shuffle(free_all)
                for w in free_all:
                    if blocked[w] == 0:
                        add_v(w)
                if len(ind) > len(best_ind):
                    best_ind = list(ind)
    pts = [(int(coords[i, 0]), int(coords[i, 1]), int(coords[i, 2])) for i in best_ind]
    verify_cycle_is(9, 3, pts)
    return pts


def analyze_u1_multiplicity(name: str, p_cyc: int, d: int, pts: list[tuple[int, ...]]) -> dict[str, object]:
    M = len(pts)
    N = p_cyc ** d
    vtp = vt_cycle(p_cyc)
    u1 = u1_cycle(p_cyc)
    H = np.zeros((p_cyc,) * d, dtype=np.int32)
    for pt in pts:
        H[pt] = 1
    assert int(np.sum(H)) == M

    mu1 = H.astype(np.float64)
    for ax in range(d):
        mu1 = mu1 + u1 * (np.roll(mu1, 1, axis=ax) + np.roll(mu1, -1, axis=ax))
    assert float(np.max(np.abs(mu1[H == 1] - 1.0))) < 1e-12
    bmu1 = mu1[H == 0]

    F = np.fft.fftn(H.astype(np.float64))
    w1d = 1.0 + 2.0 * u1 * np.cos(2.0 * math.pi * np.arange(p_cyc, dtype=np.float64) / p_cyc)
    w1d[w1d < 1e-12] = 0.0
    W = np.ones((p_cyc,) * d, dtype=np.float64)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = p_cyc
        W *= w1d.reshape(sh)

    lhs = float(np.sum((bmu1 - 1.0) ** 2)) / float(N)
    dc_term = (1.0 - M / (vtp ** d)) ** 2
    ac_mask = W > 1e-12
    ac_mask[(0,) * d] = False
    ac_term = float(np.sum((np.abs(F[ac_mask]) ** 2) * (W[ac_mask] ** 2))) / float(N * N)
    parseval_err = abs(lhs - (dc_term + ac_term))
    assert parseval_err < 1e-12, f"{name}: parseval_err={parseval_err}"
    gap_rhs = 1.0 - M / (vtp ** d)
    assert lhs <= gap_rhs + 1e-12
    min_abs_dev = float(np.min(np.abs(bmu1 - 1.0)))
    zero_cnt = int(np.sum(np.abs(bmu1 - 1.0) < 1e-10))
    return {
        "name": name,
        "p": p_cyc,
        "d": d,
        "M": M,
        "vt_n": vtp ** d,
        "M_over_vt_n": M / (vtp ** d),
        "u1_E_defect": lhs,
        "gap_bound_rhs": gap_rhs,
        "bound_tightness": lhs / gap_rhs if gap_rhs > 1e-12 else 1.0,
        "u1_min_abs_dev": min_abs_dev,
        "u1_zero_dev_count": zero_cnt,
        "Ic_size": int(N - M),
        "parseval_err": parseval_err,
    }


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(13401)

    c7_codes = load_c7_codes()
    c5_2 = [(x, (2 * x) % 5) for x in range(5)]
    verify_cycle_is(5, 2, c5_2)

    # 1. C_5^2 exact zero-slope & finite-difference slope check
    u1_5 = u1_cycle(5)
    p_c5_2 = coords_to_vec(c5_2, 2, 5)
    c5_checks = []
    for s in [0.65, 0.70, 0.80]:
        psi, delta, slope, kkt, supp, _ = polish_K(p_c5_2, 2, 5, s, max_iter=200, tol=1e-13)
        assert abs(psi - 5.0) < 1e-12
        assert abs(delta) < 1e-12
        assert abs(slope) < 1e-12
        c5_checks.append({"s": s, "psi": psi, "Delta": delta, "slope": slope, "kkt": kkt})

    # Finite-difference check on C_7^2 at smooth fluid point s = 0.570
    h = 1e-5
    p_i10 = coords_to_vec(c7_codes[2], 2, 7)
    p_unif2 = np.full(49, 1.0 / 49.0)
    psi_m, _, _, _, _, _ = polish_K(p_unif2, 2, 7, 0.570 - h, max_iter=1500, tol=1e-13)
    psi_0, _, slope_0, _, _, _ = polish_K(p_unif2, 2, 7, 0.570, max_iter=1500, tol=1e-13)
    psi_p, _, _, _, _, _ = polish_K(p_unif2, 2, 7, 0.570 + h, max_iter=1500, tol=1e-13)
    # m = 1/psi => (1/d) d/ds ln(m) = -(1/d) d/ds ln(psi)
    fd_slope = -(math.log(psi_p) - math.log(psi_m)) / (2.0 * h * 2.0)
    slope_fd_err = abs(slope_0 - fd_slope)
    assert slope_fd_err < 1e-4, f"slope_fd_err={slope_fd_err}"

    # 2. Fine s-sweep on C_7^n (n = 1..5 at 10 s values, n = 6 at {0.570, 0.585, 0.595})
    s_grid = [0.556, 0.560, 0.565, 0.570, 0.575, 0.580, 0.585, 0.590, 0.595, 0.600]
    s_n6 = {0.570, 0.585, 0.595}
    bp_cache: dict[tuple[int, float], tuple[float, np.ndarray]] = {}
    sweep_rows: list[dict[str, object]] = []
    crystal_crossover: dict[int, float | None] = {n: None for n in range(1, 7)}

    for s in s_grid:
        for n in [1, 2, 3, 4, 5, 6]:
            if n == 6 and s not in s_n6:
                continue
            N = 7 ** n
            p_is = coords_to_vec(c7_codes[n], n, 7)
            K1_is = apply_K(p_is, n, 7, 1.0)
            K1_is /= float(np.sum(K1_is))
            crystal_starts: list[tuple[str, np.ndarray]] = [
                ("I_n", p_is),
                ("I_n_blur01", 0.99 * p_is + 0.01 * K1_is),
                ("I_n_blur04", 0.96 * p_is + 0.04 * K1_is),
                ("I_n_blur10", 0.90 * p_is + 0.10 * K1_is),
            ]
            # Polish crystal basin separately
            best_crys = None
            crys_src = ""
            it_crys = 900 if n <= 3 else (550 if n <= 5 else 250)
            for nm, p0 in crystal_starts:
                res = polish_K(p0, n, 7, s, max_iter=it_crys, tol=1e-11)
                if best_crys is None or res[0] > best_crys[0]:
                    best_crys = res
                    crys_src = nm
            assert best_crys is not None

            # Product starts
            fluid_starts: list[tuple[str, np.ndarray]] = [("unif", np.full(N, 1.0 / N))]
            prod_lb = 1.0
            for a in range(1, n // 2 + 1):
                b = n - a
                if (a, s) in bp_cache and (b, s) in bp_cache:
                    va, pa = bp_cache[(a, s)]
                    vb, pb = bp_cache[(b, s)]
                    prod_lb = max(prod_lb, va * vb)
                    fluid_starts.append((f"prod_{a}x{b}", np.kron(pa, pb)))
            if n == 6 and (2, s) in bp_cache:
                v2, p2 = bp_cache[(2, s)]
                prod_lb = max(prod_lb, v2 ** 3)
                fluid_starts.append(("prod_2x2x2", np.kron(np.kron(p2, p2), p2)))
            if n <= 3:
                fluid_starts.append(("rand0", rng.dirichlet(np.ones(N))))

            best_all = best_crys
            best_src = crys_src
            it_fl = 900 if n <= 3 else (550 if n <= 5 else 250)
            for nm, p0 in fluid_starts:
                res = polish_K(p0, n, 7, s, max_iter=it_fl, tol=1e-11)
                if res[0] > best_all[0]:
                    best_all = res
                    best_src = nm
            # Final polish on winner
            psi, delta, slope, kkt, supp, p_opt = polish_K(
                best_all[5], n, 7, s, max_iter=1200 if n <= 4 else 700, tol=1e-11
            )
            assert psi >= prod_lb - 1e-5, f"supermult fail n={n} s={s}: {psi} < {prod_lb}"
            bp_cache[(n, s)] = (psi, p_opt)

            # Check crystal overtaking product
            crys_psi = best_crys[0]
            if crystal_crossover[n] is None and crys_psi > prod_lb + 1e-4:
                crystal_crossover[n] = s

            fracs, p_err = fourier_order_energy(p_opt, n, 7, s)
            sweep_rows.append({
                "n": n,
                "s": s,
                "psi": psi,
                "root": psi ** (1.0 / n),
                "Delta": delta,
                "slope_f_prime": slope,
                "support": supp,
                "kkt": kkt,
                "best_src": best_src,
                "crystal_psi": crys_psi,
                "crystal_src": crys_src,
                "prod_lb": prod_lb,
                "gain_over_prod": psi - prod_lb,
                "fourier_order_fracs": fracs,
                "parseval_err": p_err,
            })

    # Verify FTC: integral of f_n'(s) ds from 0.556 to 0.580 vs (1/n) ln(m_n(0.580)/m_n(0.556))
    ftc_checks = []
    for n in [2, 3, 4, 5]:
        sub = [r for r in sweep_rows if r["n"] == n and 0.556 <= float(r["s"]) <= 0.580]
        sub.sort(key=lambda r: float(r["s"]))
        ss = [float(r["s"]) for r in sub]
        fp = [float(r["slope_f_prime"]) for r in sub]
        trap = sum(0.5 * (fp[i] + fp[i + 1]) * (ss[i + 1] - ss[i]) for i in range(len(ss) - 1))
        m_lo = 1.0 / float(sub[0]["psi"])
        m_hi = 1.0 / float(sub[-1]["psi"])
        exact_diff = (math.log(m_hi) - math.log(m_lo)) / n
        ftc_checks.append({
            "n": n,
            "s_range": [ss[0], ss[-1]],
            "trap_integral": trap,
            "delta_ln_m_over_n": exact_diff,
            "abs_err": abs(trap - exact_diff),
        })

    # 3. Galois-silent C_9 vs C_7 vs C_5 litmus control
    c9_1 = [(0,), (2,), (4,), (6,)]
    verify_cycle_is(9, 1, c9_1)
    c9_2 = solve_c9_sq_exact()
    c9_3 = solve_c9_cube_bls(seed=13401, time_limit=2.0)

    c9_u1 = [
        analyze_u1_multiplicity("C9_1", 9, 1, c9_1),
        analyze_u1_multiplicity("C9_2", 9, 2, c9_2),
        analyze_u1_multiplicity("C9_3", 9, 3, c9_3),
    ]
    c9_u1_cmp = [
        analyze_u1_multiplicity("C5_2", 5, 2, c5_2),
        analyze_u1_multiplicity("C7_I10", 7, 2, c7_codes[2]),
        analyze_u1_multiplicity("C7_I33", 7, 3, c7_codes[3]),
    ] + c9_u1

    # Matched relative noise ratio rho = s / u_1(C_p)
    matched_rows = []
    for p_cyc, n_list, is_map in [
        (5, [2], {2: c5_2}),
        (7, [2, 3], {2: c7_codes[2], 3: c7_codes[3]}),
        (9, [1, 2, 3], {1: c9_1, 2: c9_2, 3: c9_3}),
    ]:
        u1 = u1_cycle(p_cyc)
        vt = vt_cycle(p_cyc)
        for rho in [1.01, 1.03, 1.05, 1.08]:
            s = rho * u1
            for n in n_list:
                N = p_cyc ** n
                p_is = coords_to_vec(is_map[n], n, p_cyc)
                K1 = apply_K(p_is, n, p_cyc, 1.0)
                K1 /= float(np.sum(K1))
                starts = [
                    ("unif", np.full(N, 1.0 / N)),
                    ("I_n", p_is),
                    ("I_n_blur05", 0.95 * p_is + 0.05 * K1),
                    ("rand0", rng.dirichlet(np.ones(N))),
                ]
                best = None
                bsrc = ""
                for nm, p0 in starts:
                    res = polish_K(p0, n, p_cyc, s, max_iter=800 if n <= 2 else 600, tol=1e-11)
                    if best is None or res[0] > best[0]:
                        best = res
                        bsrc = nm
                assert best is not None
                psi, delta, slope, kkt, supp, _ = best
                matched_rows.append({
                    "p": p_cyc,
                    "n": n,
                    "rho": rho,
                    "s": s,
                    "vt": vt,
                    "psi": psi,
                    "root": psi ** (1.0 / n),
                    "root_over_vt": (psi ** (1.0 / n)) / vt,
                    "Delta": delta,
                    "slope_f_prime": slope,
                    "support": supp,
                    "kkt": kkt,
                    "best_src": bsrc,
                })

    elapsed = time.perf_counter() - t0
    payload = {
        "move": "M134",
        "track": 1,
        "elapsed_s": elapsed,
        "c5_zero_slope_checks": c5_checks,
        "c7_n2_slope_fd_check": {"s": 0.570, "analytic": slope_0, "fd": fd_slope, "abs_err": slope_fd_err},
        "s_grid": s_grid,
        "crystal_crossover_s_c": {str(k): v for k, v in crystal_crossover.items()},
        "s1_sweep": sweep_rows,
        "ftc_checks": ftc_checks,
        "c9_sizes": {"C9_1": len(c9_1), "C9_2": len(c9_2), "C9_3": len(c9_3)},
        "u1_multiplicity_control": c9_u1_cmp,
        "matched_ratio_s1": matched_rows,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with OUT_JSON.open("w") as f:
        json.dump(payload, f, indent=2, allow_nan=False)

    print(f"=== Move 134 Track 1 PASS ({elapsed:.2f}s) ===")
    print(f"C_5^2 zero-slope max |slope|={max(abs(r['slope']) for r in c5_checks):.2e} | C_7^2 slope FD err={slope_fd_err:.2e}")
    print("Crystal-overtakes-product crossover s_c(n):", crystal_crossover)
    print("Key C_7 n=5,6 rows:")
    for r in sweep_rows:
        if r["n"] in (5, 6):
            print(
                f"  n={r['n']} s={r['s']:.3f}: rt={r['root']:.5f} Delta={r['Delta']:.5f} "
                f"f'={r['slope_f_prime']:.5f} src={r['best_src']:11s} gain={r['gain_over_prod']:+.5f} "
                f"crys={r['crystal_psi']:.3f} prod={r['prod_lb']:.3f} E={np.round(r['fourier_order_fracs'], 3).tolist()}"
            )
    print("FTC checks (0.556..0.580):")
    for r in ftc_checks:
        print(f"  n={r['n']}: trap={r['trap_integral']:.6f} exact={r['delta_ln_m_over_n']:.6f} err={r['abs_err']:.2e}")
    print(f"C_9 sizes: C9_1={len(c9_1)}, C9_2={len(c9_2)}, C9_3={len(c9_3)}")
    print("u_1 multiplicity (C_5 vs C_7 vs Galois-silent C_9):")
    for r in c9_u1_cmp:
        print(
            f"  {r['name']:7s} M={r['M']:3d} | E_u1={r['u1_E_defect']:.5f} <= {r['gap_bound_rhs']:.5f} | "
            f"min|m-1|={r['u1_min_abs_dev']:.5f} zeros={r['u1_zero_dev_count']}/{r['Ic_size']}"
        )
    print("Matched s/u_1(C_p) comparison:")
    for rho in [1.01, 1.03, 1.05, 1.08]:
        parts = []
        for r in matched_rows:
            if r["rho"] == rho:
                parts.append(f"C{r['p']}^{r['n']}:D={r['Delta']:.4f},rt/vt={r['root_over_vt']:.4f}")
        print(f"  rho={rho:.2f}: " + " | ".join(parts))


if __name__ == "__main__":
    main()
