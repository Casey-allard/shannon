#!/usr/bin/env python3
"""Move 135 Track 1 (Door 1 — Seam S1 Exact m_s(w) KKT Instability & Permutation-Averaged L_{u_1}-Gram Telescoping):

  Part 1A: Exact m_s(w) KKT instability law & deep-s blur curve (s in [u_1, 0.95])
    - Loads C5_2, C5_4_lin, C5_4_kf, C7_I3..d6_M1120, C9_1 (4), C9_2 (18 exact MILP), C9_3 (76 BLS).
    - Verifies C_5 codes have |V_<(I; s)| = 0 for all s >= u_1(C_5), while every C_7 code has
      m=1 > 0 => min_{w not in I} m_s(w) <= s < 1 for all s < 1 (s_KKT = 1.0).
    - Records deep-s blur polish gain Psi_blur(I_n; s)/M, Delta_blur, f'_blur on C7_I10..I367.
  Part 1B: Exact permutation-averaged p x p slice-Gram telescoping R_n(p) = prod_{j=1}^n Lambda_j(p)
    - Caches E(S) = p_S^T L_{u_1}^{otimes |S|} p_S for all 2^n <= 64 subsets S subseteq [n],
      giving exact S_n-averages over all n! <= 720 orderings in milliseconds!
    - Verifies prod_j Lambda_j == vt_p^n p^T L_{u_1}^{otimes n} p to < 1e-12.
    - Decomposes forbidden-mode leakage of slice Gram matrix G^{(j)} (on C_7: modes {+-1, +-2})
      and quantifies dense-prefix (p^j <= M) vs sparse-suffix (p^j > M) contribution to n * g_n.
"""
from __future__ import annotations

import itertools
import json
import math
import random
import sys
import time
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


def verify_cycle_is(p_cyc: int, d: int, pts: list[tuple[int, ...]]) -> None:
    assert len(set(pts)) == len(pts)
    H = np.zeros((p_cyc,) * d, dtype=np.int32)
    for pt in pts:
        H[pt] = 1
    m = H.copy()
    for ax in range(d):
        m = m + np.roll(m, 1, axis=ax) + np.roll(m, -1, axis=ax)
    assert bool(np.all(m[H == 1] == 1))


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


def solve_c9_sq_exact() -> list[tuple[int, int]]:
    N = 81
    coords = np.array(np.unravel_index(np.arange(N), (9, 9))).T
    p9 = np.array([9, 1])
    offsets = np.array([[0, 0], [0, 1], [1, 0], [1, 1]])
    A = lil_matrix((N, N), dtype=float)
    for i in range(N):
        A[i, ((coords[i][None, :] + offsets) % 9) @ p9] = 1.0
    res = milp(
        c=-np.ones(N),
        integrality=np.ones(N),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A.tocsc(), -np.inf, 1.0),
        options={"time_limit": 10.0},
    )
    assert res.status == 0 and res.x is not None
    pts = [(int(coords[i, 0]), int(coords[i, 1])) for i in range(N) if res.x[i] > 0.5]
    verify_cycle_is(9, 2, pts)
    return pts


def solve_c9_cube_bls(seed: int = 13401, time_limit: float = 1.5) -> list[tuple[int, int, int]]:
    N = 729
    coords = np.array(np.unravel_index(np.arange(N), (9, 9, 9))).T
    p9 = np.array([81, 9, 1])
    B3 = np.array(np.unravel_index(np.arange(27), (3, 3, 3))).T - 1
    B3 = B3[np.any(B3 != 0, axis=1)]
    nb = [tuple(int(x) for x in row) for row in (((coords[:, None, :] + B3[None, :, :]) % 9) @ p9)]
    rng = random.Random(seed)
    best: list[int] = []
    for _ in range(2):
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
        tight = [v for v in range(N) if not in_set[v] and blocked[v] == 1]
        tpos = [-1] * N
        for idx, v in enumerate(tight):
            tpos[v] = idx

        def add_t(v: int) -> None:
            if tpos[v] == -1:
                tpos[v] = len(tight)
                tight.append(v)

        def rem_t(v: int) -> None:
            pos = tpos[v]
            if pos != -1:
                last = tight.pop()
                if pos < len(tight):
                    tight[pos] = last
                    tpos[last] = pos
                tpos[v] = -1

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
        if len(ind) > len(best):
            best = list(ind)
        while time.perf_counter() - t0 < time_limit / 2.0:
            step += 1
            if not tight:
                break
            v = -1
            for _t in range(8):
                cand = tight[rng.randrange(len(tight))]
                if tabu[cand] <= step:
                    v = cand
                    break
            if v == -1:
                v = tight[rng.randrange(len(tight))]
            u = next(w for w in nb[v] if in_set[w])
            rem_v(u)
            add_v(v)
            tabu[u] = step + rng.randint(6, 14)
            free_c = [w for w in nb[u] if not in_set[w] and blocked[w] == 0]
            if free_c:
                rng.shuffle(free_c)
                for w in free_c:
                    if not in_set[w] and blocked[w] == 0:
                        add_v(w)
                if len(ind) > len(best):
                    best = list(ind)
                    last_imp = step
            if step - last_imp >= 1500:
                last_imp = step
                for r in rng.sample(ind, min(3, len(ind))):
                    rem_v(r)
                    tabu[r] = step + rng.randint(10, 20)
                fa = [w for w in range(N) if not in_set[w] and blocked[w] == 0]
                rng.shuffle(fa)
                for w in fa:
                    if blocked[w] == 0:
                        add_v(w)
                if len(ind) > len(best):
                    best = list(ind)
    pts = [(int(coords[i, 0]), int(coords[i, 1]), int(coords[i, 2])) for i in best]
    verify_cycle_is(9, 3, pts)
    return pts


def load_all_codes() -> list[tuple[str, int, int, list[tuple[int, ...]]]]:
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

    c5_2 = [(x, (2 * x) % 5) for x in range(5)]
    c5_4_lin = [a + b for a in c5_2 for b in c5_2]
    c5_4_kf = [tuple(int(c) for c in pt) for pt in cs.c5_nonlinear_keyed_flat_4d()]
    c9_1 = [(0,), (2,), (4,), (6,)]
    c9_2 = solve_c9_sq_exact()
    c9_3 = solve_c9_cube_bls()

    codes = [
        ("C5_2", 5, 2, c5_2),
        ("C5_4_lin", 5, 4, c5_4_lin),
        ("C5_4_kf", 5, 4, c5_4_kf),
        ("C7_I3", 7, 1, [(0,), (2,), (4,)]),
        ("C7_I10", 7, 2, [(a, b) for a, b in build_i10_c7()]),
        ("C7_I33", 7, 3, i33),
        ("C7_I108", 7, 4, load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt", 108, 4)),
        ("C7_I367", 7, 5, load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt", 367, 5)),
        ("C7_d6_M1120", 7, 6, d6_1120),
        ("C9_1", 9, 1, c9_1),
        ("C9_2", 9, 2, c9_2),
        ("C9_3", 9, 3, c9_3),
    ]
    for nm, p_cyc, d, pts in codes:
        verify_cycle_is(p_cyc, d, pts)
    return codes


def apply_K(p: np.ndarray, d: int, p_cyc: int, s: float) -> np.ndarray:
    arr = p.reshape((p_cyc,) * d)
    for ax in range(d):
        arr = arr + s * (np.roll(arr, 1, axis=ax) + np.roll(arr, -1, axis=ax))
    return arr.reshape(-1)


def apply_dK_ds(p: np.ndarray, d: int, p_cyc: int, s: float) -> np.ndarray:
    arr = p.reshape((p_cyc,) * d)
    total = np.zeros_like(arr)
    for target in range(d):
        cur = np.roll(arr, 1, axis=target) + np.roll(arr, -1, axis=target)
        for ax in range(d):
            if ax != target:
                cur = cur + s * (np.roll(cur, 1, axis=ax) + np.roll(cur, -1, axis=ax))
        total = total + cur
    return total.reshape(-1)


def polish_K(p0: np.ndarray, d: int, p_cyc: int, s: float, max_iter: int = 800, tol: float = 1e-11) -> tuple[float, float, float, int, np.ndarray]:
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
    dg = apply_dK_ds(p, d, p_cyc, s)
    slope = float(np.dot(p, dg)) / (d * E)
    nz = p[p > 1e-9]
    H = -float(np.sum(nz * np.log(nz)))
    return 1.0 / E, (H + math.log(E)) / d, slope, int(nz.size), p


def kkt_instability_row(name: str, p_cyc: int, d: int, pts: list[tuple[int, ...]]) -> dict[str, object]:
    M = len(pts)
    N = p_cyc ** d
    u1 = u1_cycle(p_cyc)
    vt = vt_cycle(p_cyc)
    H = np.zeros((p_cyc,) * d, dtype=np.int32)
    for pt in pts:
        H[pt] = 1
    # Unweighted box multiplicity m(w) (s = 1)
    m1_arr = H.copy()
    for ax in range(d):
        m1_arr = m1_arr + np.roll(m1_arr, 1, axis=ax) + np.roll(m1_arr, -1, axis=ax)
    m1_cnt = int(np.sum(m1_arr[H == 0] == 1))
    s_mean = u1 + 0.5 * (1.0 + 2.0 * u1) * (vt / (M ** (1.0 / d)) - 1.0)
    s_list = sorted({u1, 0.56, 0.58, 0.60, 0.65, 0.70, 0.80, 0.90, 0.95}) if p_cyc == 7 else [u1, 0.65, 0.75, 0.85, 0.95]
    per_s = []
    for s in s_list:
        ms = apply_K(H.astype(np.float64).reshape(-1), d, p_cyc, s).reshape((p_cyc,) * d)
        bm = ms[H == 0]
        under = bm < 1.0 - 1e-12
        if p_cyc == 5:
            assert int(np.sum(under)) == 0, f"Unexpected under-covered vertex on {name} at s={s}"
        per_s.append({
            "s": s,
            "under_frac": float(np.sum(under)) / float(N - M),
            "under_count": int(np.sum(under)),
            "mean_deficit": float(np.mean(1.0 - bm[under])) if np.any(under) else 0.0,
            "min_ms": float(np.min(bm)),
        })
    return {
        "name": name,
        "p": p_cyc,
        "d": d,
        "M": M,
        "box_m1_count": m1_cnt,
        "s_KKT_exact": u1 if m1_cnt == 0 and p_cyc == 5 else (1.0 if m1_cnt > 0 else None),
        "s_mean_theory": s_mean,
        "per_s": per_s,
    }


def gram_telescoping_analysis(name: str, p_cyc: int, d: int, p_vec: np.ndarray, M: int | None) -> dict[str, object]:
    """Exact permutation-averaged p x p slice-Gram telescoping via cached subset energies E(S)."""
    u1 = u1_cycle(p_cyc)
    vt = vt_cycle(p_cyc)
    arr = p_vec.reshape((p_cyc,) * d)
    assert abs(float(arr.sum()) - 1.0) < 1e-12

    # Cache E(mask) = p_S^T L_{u_1}^{otimes |S|} p_S for ALL 2^d subsets S
    E_cache: dict[int, float] = {0: 1.0}
    for mask in range(1, 1 << d):
        axes_keep = [ax for ax in range(d) if (mask >> ax) & 1]
        axes_sum = tuple(ax for ax in range(d) if not ((mask >> ax) & 1))
        marg = np.sum(arr, axis=axes_sum) if axes_sum else arr
        k = len(axes_keep)
        Km = apply_K(marg.reshape(-1), k, p_cyc, u1)
        E_cache[mask] = float(np.dot(marg.reshape(-1), Km))

    # Exact total log gap n * g_n = ln(vt^d * E_full)
    R_full = (vt ** d) * E_cache[(1 << d) - 1]
    assert R_full >= 1.0 - 1e-12
    total_ln_R = math.log(max(R_full, 1.0))

    # Exact S_n statistics for ln Lambda_j (j = 1..d)
    step_vals: list[list[float]] = [[] for _ in range(d)]
    for perm in itertools.permutations(range(d)):
        mask = 0
        prod_lam = 1.0
        for j, ax in enumerate(perm):
            prev_E = E_cache[mask]
            mask |= 1 << ax
            new_E = E_cache[mask]
            lam_j = vt * new_E / prev_E
            assert lam_j >= 1.0 - 1e-12, f"{name}: lam_j={lam_j} < 1 at step {j+1}"
            prod_lam *= lam_j
            step_vals[j].append(math.log(max(lam_j, 1.0)))
        assert abs(prod_lam - R_full) < 1e-10 * max(1.0, R_full), f"{name}: prod={prod_lam} vs {R_full}"

    # Compute exact Fourier-mode leakage of slice Gram G^{(j)} along natural ordering (last axis at each step j)
    L1d = np.eye(p_cyc, dtype=np.float64)
    for i in range(p_cyc):
        L1d[i, (i + 1) % p_cyc] = u1
        L1d[i, (i - 1) % p_cyc] = u1
    # Eigenvalues of vt * L1d - J: on C_p, lam_k = vt*(1 + 2*u1*cos(2pi k/p)) - p*delta_{k,0}
    w_excess = np.array([
        vt * (1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * k / p_cyc)) - (p_cyc if k == 0 else 0.0)
        for k in range(p_cyc)
    ], dtype=np.float64)
    # Verify ideal kernel modes (<= 1e-12)
    # Compute exact Gram G^{(j)} for prefix [0..j-1] (last coord = j-1)
    gram_steps = []
    for j in range(1, d + 1):
        axes_sum = tuple(range(j, d))
        marg = np.sum(arr, axis=axes_sum) if axes_sum else arr
        # Reshape to (p^{j-1}, p)
        Q = marg.reshape(p_cyc ** (j - 1), p_cyc)
        if j == 1:
            LQ = Q
        else:
            # Apply L_{u_1}^{otimes(j-1)} column-wise
            LQ = np.zeros_like(Q)
            for b in range(p_cyc):
                LQ[:, b] = apply_K(Q[:, b], j - 1, p_cyc, u1)
        G = Q.T @ LQ  # p_cyc x p_cyc PSD slice Gram!
        # Check exact identity
        lam_nat = vt * float(np.sum(L1d * G)) / float(np.sum(G))
        # DFT of G (circulant average g_r = (1/p) sum_a G[a, (a+r)%p])
        g_circ = np.array([float(np.mean([G[a, (a + r) % p_cyc] for a in range(p_cyc)])) for r in range(p_cyc)])
        g_hat = np.real(np.fft.fft(g_circ))  # >= 0 since G is PSD!
        # Exact numerator excess: vt * <L1d, G> - <J, G> = sum_k w_excess[k] * g_hat[k]
        num_ex = float(np.sum(w_excess * g_hat))
        den_j = float(np.sum(G))
        assert abs((1.0 + num_ex / den_j) - lam_nat) < 1e-11
        # Forbidden-mode leakage (modes with w_excess[k] > 1e-9)
        forb_mask = w_excess > 1e-9
        # Normalize against total non-DC energy sum_{k!=0} g_hat[k]
        non_dc = float(np.sum(g_hat[1:]))
        forb_e = float(np.sum(g_hat[forb_mask])) if np.any(forb_mask) else 0.0
        vals = step_vals[j - 1]
        gram_steps.append({
            "step_j": j,
            "dense_prefix": (M is not None) and (p_cyc ** j <= M),
            "ln_lam_mean": float(np.mean(vals)),
            "ln_lam_min": float(np.min(vals)),
            "ln_lam_max": float(np.max(vals)),
            "share_of_total_gap": (float(np.mean(vals)) / total_ln_R) if total_ln_R > 1e-12 else 0.0,
            "natural_forb_mode_frac": (forb_e / non_dc) if non_dc > 1e-14 else 0.0,
        })

    if p_cyc == 5:
        assert total_ln_R < 1e-12, f"Expected exact 0 gap on {name}, got {total_ln_R}"
    dense_share = sum(s["share_of_total_gap"] for s in gram_steps if s["dense_prefix"])
    sparse_share = sum(s["share_of_total_gap"] for s in gram_steps if not s["dense_prefix"])
    return {
        "name": name,
        "p": p_cyc,
        "d": d,
        "M": M,
        "R_full": R_full,
        "total_ln_R": total_ln_R,
        "rate_gap_g_n": total_ln_R / d,
        "dense_prefix_share": dense_share,
        "sparse_suffix_share": sparse_share,
        "steps": gram_steps,
    }


def main() -> None:
    t0 = time.perf_counter()
    codes = load_all_codes()

    # Part 1A: KKT instability law
    kkt_rows = [kkt_instability_row(nm, p_cyc, d, pts) for nm, p_cyc, d, pts in codes]

    # Deep-s blur polish on C_7 I_10, I_33, I_108, I_367
    blur_rows = []
    by_name = {nm: pts for nm, _, _, pts in codes}
    for nm, d in [("C7_I10", 2), ("C7_I33", 3), ("C7_I108", 4), ("C7_I367", 5)]:
        pts = by_name[nm]
        M = len(pts)
        p_is = np.zeros(7 ** d, dtype=np.float64)
        for pt in pts:
            ix = 0
            for c in pt:
                ix = ix * 7 + c
            p_is[ix] = 1.0 / M
        K1 = apply_K(p_is, d, 7, 1.0)
        K1 /= float(np.sum(K1))
        p_blur = 0.90 * p_is + 0.10 * K1
        for s in [0.60, 0.65, 0.70, 0.80, 0.90]:
            psi, delta, slope, supp, _ = polish_K(p_blur, d, 7, s, max_iter=600 if d <= 4 else 400, tol=1e-11)
            blur_rows.append({
                "name": nm,
                "d": d,
                "M": M,
                "s": s,
                "psi_blur": psi,
                "psi_over_M": psi / M,
                "Delta_blur": delta,
                "slope_blur": slope,
                "support": supp,
            })

    # Part 1B: Exact permutation-averaged slice-Gram telescoping
    gram_rows = []
    for nm, p_cyc, d, pts in codes:
        p_vec = np.zeros(p_cyc ** d, dtype=np.float64)
        for pt in pts:
            ix = 0
            for c in pt:
                ix = ix * p_cyc + c
            p_vec[ix] = 1.0 / len(pts)
        gram_rows.append(gram_telescoping_analysis(nm, p_cyc, d, p_vec, len(pts)))

    # Also run Gram telescoping on S1 fluid minimizer p_5*(0.58)
    p_i367 = np.zeros(7 ** 5, dtype=np.float64)
    for pt in by_name["C7_I367"]:
        ix = 0
        for c in pt:
            ix = ix * 7 + c
        p_i367[ix] = 1.0 / 367.0
    p_i10 = np.zeros(49, dtype=np.float64)
    for pt in by_name["C7_I10"]:
        p_i10[pt[0] * 7 + pt[1]] = 0.1
    K1_2 = apply_K(p_i10, 2, 7, 1.0)
    K1_2 /= float(K1_2.sum())
    _, _, _, _, p2_058 = polish_K(0.90 * p_i10 + 0.10 * K1_2, 2, 7, 0.58, max_iter=1000)
    p_i3 = np.zeros(7, dtype=np.float64)
    for pt in by_name["C7_I3"]:
        p_i3[pt[0]] = 1.0 / 3.0
    _, _, _, _, p1_058 = polish_K(p_i3, 1, 7, 0.58, max_iter=800)
    p5_fluid = np.kron(np.kron(p2_058, p2_058), p1_058)
    gram_rows.append(gram_telescoping_analysis("S1_p5_fluid_0.58", 7, 5, p5_fluid, None))

    elapsed = time.perf_counter() - t0
    payload = {
        "move": "M135",
        "track": 1,
        "elapsed_s": elapsed,
        "part_1a_kkt_instability": kkt_rows,
        "part_1a_deep_blur": blur_rows,
        "part_1b_gram_telescoping": gram_rows,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with OUT_JSON.open("w") as f:
        json.dump(payload, f, indent=2, allow_nan=False)

    print(f"=== Move 135 Track 1 PASS ({elapsed:.2f}s) ===")
    print("Part 1A KKT instability:")
    for r in kkt_rows:
        s06 = next((x["under_frac"] for x in r["per_s"] if abs(x["s"] - 0.60) < 1e-6), None)
        s06s = f"{s06:.3f}" if s06 is not None else "n/a"
        print(f"  {r['name']:11s} M={r['M']:4d} m1={r['box_m1_count']:3d} s_KKT={r['s_KKT_exact']} s_mean={r['s_mean_theory']:.4f} under(0.60)={s06s}")
    print("Part 1A Deep-s blur on C7_I367:")
    for r in blur_rows:
        if r["name"] == "C7_I367":
            print(f"  s={r['s']:.2f}: psi/M={r['psi_over_M']:.5f} Delta={r['Delta_blur']:.5f} slope={r['slope_blur']:.5f} supp={r['support']}")
    print("Part 1B Exact S_n-averaged L_{u_1}-Gram telescoping:")
    for r in gram_rows:
        shares = [round(s["share_of_total_gap"], 3) for s in r["steps"]]
        print(
            f"  {r['name']:16s} lnR={r['total_ln_R']:.5f} g_n={r['rate_gap_g_n']:.5f} | "
            f"dense={r['dense_prefix_share']:.3f} sparse={r['sparse_suffix_share']:.3f} | step_shares={shares}"
        )


if __name__ == "__main__":
    main()
