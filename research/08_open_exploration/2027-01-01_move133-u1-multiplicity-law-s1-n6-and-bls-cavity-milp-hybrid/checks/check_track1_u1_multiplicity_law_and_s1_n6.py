#!/usr/bin/env python3
"""Move 133 Track 1 verifier:
  - Theorem 133.1 (Exact Lovasz u_1-Multiplicity Parseval Law & Defect-to-Gap Bound):
      For any odd cycle C_p, any d >= 1, and any independent set I subset Z_p^d of size M,
      let m_{u_1}(w) := (1_I * (I + u_1 A_{C_p})^{otimes d})(w). Then:
        (a) Exact Parseval Identity:
              (1/p^d) sum_{w not in I} (m_{u_1}(w) - 1)^2
                = (1 - M/vt_p^d)^2 + (1/p^{2d}) sum_{k in S_A} |F(k)|^2 w_hat(k)^2
        (b) Exact All-d Defect-to-Gap Bound (since 0 <= w_hat(k) <= p^d/vt_p^d & 1_I^T K 1_I = M):
              (1/p^d) sum_{w not in I} (m_{u_1}(w) - 1)^2 <= 1 - M/vt_p^d
        (c) Galois Quantization Gap on C_7 vs C_5:
              min_{w not in I} |m_{u_1}(w) - 1| = 0 identically on C5_2/lin/kf (u_1 + u_1^2 = 1),
              vs strictly > 0 on 100% of w not in I across all 6 C_7 codes (I_3..d6_M1120)!
        (d) Exact discrete minimum distance delta_min(d, m_max) = min |sum c_r u_1^r - 1|
              for c_r in Z_{>=0}, 1 <= sum c_r <= m_max (d = 1..6, m_max in {2,4,6,8,10}).
  - Theorem 133.2 (Narrow S1 Window Extension to n = 6 at s in {0.56, 0.58, 0.60}):
      Tests whether n = 6 breaks the n = 2 fluid tensor products (21^3 at s=0.56, 20^3 at s=0.58)
      or keeps Delta_6(s) bounded away from 0, with exact supermultiplicativity check!
"""
from __future__ import annotations

import json
import math
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track1_results.json"

VT7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
U1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))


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


def load_all_codes() -> list[tuple[str, int, int, list[tuple[int, ...]]]]:
    i3: list[tuple[int, ...]] = [(0,), (2,), (4,)]
    i10: list[tuple[int, ...]] = [(a, b) for a, b in build_i10_c7()]
    p33 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod5_lean_round2/agents/lq-p5-w16/witness_d3_M33.json"
    with p33.open() as f:
        i33 = [tuple(int(c) for c in pt) for pt in json.load(f)["points"]]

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
    p1120 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod3_d6_support/agents/lq-p3-w14/best_valid_d6_M1120.json"
    with p1120.open() as f:
        d6_1120 = [tuple(int(c) for c in pt) for pt in json.load(f)["points"]]

    c5_2: list[tuple[int, ...]] = [(x, (2 * x) % 5) for x in range(5)]
    c5_4_lin: list[tuple[int, ...]] = [a + b for a in c5_2 for b in c5_2]
    c5_4_kf: list[tuple[int, ...]] = [tuple(int(c) for c in pt) for pt in cs.c5_nonlinear_keyed_flat_4d()]
    return [
        ("C5_2", 5, 2, c5_2),
        ("C5_4_lin", 5, 4, c5_4_lin),
        ("C5_4_kf", 5, 4, c5_4_kf),
        ("C7_I3", 7, 1, i3),
        ("C7_I10", 7, 2, i10),
        ("C7_I33", 7, 3, i33),
        ("C7_I108", 7, 4, i108),
        ("C7_I367", 7, 5, i367),
        ("C7_d6_M1120", 7, 6, d6_1120),
    ]


def analyze_u1_multiplicity(name: str, p: int, d: int, pts: list[tuple[int, ...]]) -> dict[str, object]:
    M = len(pts)
    N = p ** d
    vtp = vt_cycle(p)
    u1 = u1_cycle(p)
    H = np.zeros([p] * d, dtype=np.int32)
    for pt in pts:
        H[pt] = 1
    assert int(np.sum(H)) == M

    # Box multiplicity m(w) (s = 1)
    m = H.copy()
    for ax in range(d):
        m = m + np.roll(m, 1, axis=ax) + np.roll(m, -1, axis=ax)
    assert bool(np.all(m[H == 1] == 1)), f"{name} is not independent!"
    bm = m[H == 0]
    cm = Counter(bm.tolist())

    # Lovasz u_1-weighted multiplicity m_{u_1}(w)
    mu1 = H.astype(np.float64)
    for ax in range(d):
        mu1 = mu1 + u1 * (np.roll(mu1, 1, axis=ax) + np.roll(mu1, -1, axis=ax))
    assert float(np.max(np.abs(mu1[H == 1] - 1.0))) < 1e-13
    bmu1 = mu1[H == 0]

    # Exact Parseval verification via d-D FFT
    F = np.fft.fftn(H.astype(np.float64))
    w1d = 1.0 + 2.0 * u1 * np.cos(2.0 * math.pi * np.arange(p, dtype=np.float64) / p)
    w1d[w1d < 1e-12] = 0.0
    W = np.ones([p] * d, dtype=np.float64)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = p
        W *= w1d.reshape(sh)

    lhs = float(np.sum((bmu1 - 1.0) ** 2)) / float(N)
    dc_term = (1.0 - M / (vtp ** d)) ** 2
    ac_mask = W > 1e-12
    ac_mask[(0,) * d] = False
    ac_term = float(np.sum((np.abs(F[ac_mask]) ** 2) * (W[ac_mask] ** 2))) / float(N * N)
    rhs = dc_term + ac_term
    parseval_err = abs(lhs - rhs)
    assert parseval_err < 1e-13, f"{name}: parseval_err={parseval_err}"

    # Exact all-d defect-to-gap bound: lhs <= 1 - M/vt_p^d
    gap_rhs = 1.0 - M / (vtp ** d)
    assert lhs <= gap_rhs + 1e-13, f"{name}: defect bound violated {lhs} > {gap_rhs}"

    min_abs_dev = float(np.min(np.abs(bmu1 - 1.0)))
    zero_dev_count = int(np.sum(np.abs(bmu1 - 1.0) < 1e-10))
    if p == 5:
        assert min_abs_dev < 1e-12, f"Expected exact C_5 tiling on {name}, got {min_abs_dev}"
    else:
        assert zero_dev_count == 0 and min_abs_dev > 0.0, f"Unexpected exact u_1=1 hit on {name}!"

    return {
        "name": name,
        "p": p,
        "d": d,
        "M": M,
        "vt_n": vtp ** d,
        "M_over_vt_n": M / (vtp ** d),
        "box_mean_m": float(np.mean(bm)),
        "box_var_m": float(np.var(bm)),
        "box_m1_count": int(cm.get(1, 0)),
        "box_m2_count": int(cm.get(2, 0)),
        "box_max_m": int(np.max(bm)),
        "u1_E_defect": lhs,
        "u1_dc_term": dc_term,
        "u1_ac_term": ac_term,
        "parseval_err": parseval_err,
        "gap_bound_rhs": gap_rhs,
        "bound_tightness": lhs / gap_rhs if gap_rhs > 1e-12 else 1.0,
        "u1_var_Ic": float(np.var(bmu1)),
        "u1_min_abs_dev": min_abs_dev,
        "u1_zero_dev_count": zero_dev_count,
        "u1_max_val": float(np.max(bmu1)),
    }


def discrete_u1_min_distance_table() -> list[dict[str, object]]:
    """Exact min |sum_{r=1}^d c_r u_1^r - 1| for c_r in Z_{>=0}, 1 <= sum c_r <= m_max."""
    rows = []
    for d in range(1, 7):
        pows = [U1_7 ** r for r in range(1, d + 1)]
        row: dict[str, object] = {"d": d}
        for m_max in [2, 4, 6, 8, 10]:
            # Exact DP over reachable sums (rounded? No, use exact integer coefficients via recursion/branch prune)
            # Represent states as tuples (sum_float, count) pruned to values in [0, 1.8]
            best = float("inf")
            # For exactness without explosion, represent sum in Q(u_1) or pruned float rounded?
            # Since u_1^r has distinct values, keep set of exact coefficient tuples at m_max <= 10?
            # At d=6, m_max=10, C(16,6)=8008 total — tiny! Enumerate exact sorted values via DP on (rem_m, idx).
            vals: dict[tuple[int, ...], float] = {(0,) * d: 0.0}
            for _ in range(m_max):
                nvals: dict[tuple[int, ...], float] = {}
                for tup, sv in vals.items():
                    if sv >= 1.65:
                        continue
                    for r in range(d):
                        nv = sv + pows[r]
                        if nv <= 1.65:
                            diff = abs(nv - 1.0)
                            if diff < best:
                                best = diff
                            if nv < 1.0 + best:
                                nt = list(tup)
                                nt[r] += 1
                                nvals[tuple(nt)] = nv
                vals = nvals
                if not vals:
                    break
            assert best > 1e-12
            row[f"m_max_{m_max}"] = best
        rows.append(row)
    return rows


def apply_K(p: np.ndarray, d: int, s: float) -> np.ndarray:
    arr = p.reshape((7,) * d)
    for ax in range(d):
        arr = arr + s * (np.roll(arr, 1, axis=ax) + np.roll(arr, -1, axis=ax))
    return arr.reshape(-1)


def polish_K(p0: np.ndarray, d: int, s: float, max_iter: int, tol: float) -> tuple[float, float, float, int, np.ndarray]:
    p = np.maximum(p0.astype(np.float64, copy=True), 0.0)
    p /= float(p.sum())
    for it in range(max_iter):
        g = apply_K(p, d, s)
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
    g = apply_K(p, d, s)
    E = float(np.dot(p, g))
    gmin = float(np.min(g))
    nz = p[p > 1e-9]
    H = -float(np.sum(nz * np.log(nz)))
    return 1.0 / E, (H + math.log(E)) / d, E - gmin, int(nz.size), p


def coords_to_vec(pts: list[tuple[int, ...]], d: int) -> np.ndarray:
    p = np.zeros(7 ** d, dtype=np.float64)
    for pt in pts:
        ix = 0
        for c in pt:
            ix = ix * 7 + c
        p[ix] += 1.0
    p /= float(p.sum())
    return p


def run_s1_n6(codes: list[tuple[str, int, int, list[tuple[int, ...]]]]) -> list[dict[str, object]]:
    by_name = {nm: pts for nm, _, _, pts in codes}
    rng = np.random.default_rng(13301)
    out = []
    for s in [0.56, 0.58, 0.60]:
        # Build exact optimal p_1, p_2, p_3, p_5 via same warm-starts as M132
        bp: dict[int, np.ndarray] = {}
        bv: dict[int, float] = {}
        for n in [1, 2, 3, 5]:
            N = 7 ** n
            is_pts = {1: by_name["C7_I3"], 2: by_name["C7_I10"], 3: by_name["C7_I33"], 5: by_name["C7_I367"]}[n]
            starts: list[np.ndarray] = [np.full(N, 1.0 / N), coords_to_vec(is_pts, n)]
            for a in range(1, n // 2 + 1):
                b = n - a
                if a in bp and b in bp:
                    starts.append(np.kron(bp[a], bp[b]))
            if n <= 3:
                for _ in range(3):
                    starts.append(rng.dirichlet(np.ones(N)))
            else:
                starts.append(rng.dirichlet(np.ones(N)))
            best = None
            for p0 in starts:
                res = polish_K(p0, n, s, max_iter=1000 if n <= 3 else 600, tol=1e-11)
                if best is None or res[0] > best[0]:
                    best = res
            assert best is not None
            bp[n] = best[4]
            bv[n] = best[0]

        # Now n = 6 with full product + d6_M1120 + I33^2 + random starts!
        N6 = 7 ** 6
        i33_sq = [a + b for a in by_name["C7_I33"] for b in by_name["C7_I33"]]
        starts6: list[tuple[str, np.ndarray]] = [
            ("prod_2x2x2", np.kron(np.kron(bp[2], bp[2]), bp[2])),
            ("prod_1x5", np.kron(bp[1], bp[5])),
            ("prod_3x3", np.kron(bp[3], bp[3])),
            ("d6_M1120", coords_to_vec(by_name["C7_d6_M1120"], 6)),
            ("I33xI33", coords_to_vec(i33_sq, 6)),
            ("unif", np.full(N6, 1.0 / N6)),
            ("rand0", rng.dirichlet(np.ones(N6))),
        ]
        # Also blurred d6_M1120
        d6_p = coords_to_vec(by_name["C7_d6_M1120"], 6)
        d6_blur = 0.96 * d6_p + 0.04 * (apply_K(d6_p, 6, 1.0) / float(np.sum(apply_K(d6_p, 6, 1.0))))
        starts6.append(("d6_M1120_blur", d6_blur))

        prod_lb = max(bv[2] ** 3, bv[1] * bv[5], bv[3] ** 2)
        best6 = None
        best_src = ""
        for nm, p0 in starts6:
            res = polish_K(p0, 6, s, max_iter=350, tol=1e-10)
            if best6 is None or res[0] > best6[0]:
                best6 = res
                best_src = nm
        assert best6 is not None
        psi6, delta6, kkt6, supp6, _ = polish_K(best6[4], 6, s, max_iter=1000, tol=1e-10)
        assert psi6 >= prod_lb - 1e-6, f"Supermult failed at n=6, s={s}: {psi6} < {prod_lb}"
        out.append({
            "s": s,
            "n": 6,
            "psi_6": psi6,
            "root_6": psi6 ** (1.0 / 6.0),
            "Delta_6": delta6,
            "support": supp6,
            "kkt": kkt6,
            "best_src": best_src,
            "prod_2x2x2": bv[2] ** 3,
            "prod_1x5": bv[1] * bv[5],
            "prod_3x3": bv[3] ** 2,
            "gain_over_prod": psi6 - prod_lb,
            "root_2": bv[2] ** 0.5,
            "root_5": bv[5] ** 0.2,
        })
    return out


def main() -> None:
    t0 = time.perf_counter()
    codes = load_all_codes()
    u1_rows = [analyze_u1_multiplicity(nm, p, d, pts) for nm, p, d, pts in codes]
    dmin_tbl = discrete_u1_min_distance_table()
    s1_n6 = run_s1_n6(codes)
    elapsed = time.perf_counter() - t0

    payload = {
        "move": "M133",
        "track": 1,
        "elapsed_s": elapsed,
        "prior_art_citations": [
            "research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track1_cograph/cograph_bls.cpp",
            "research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track3_highdim/track3_solver.cpp",
            "Move 114 Galois Non-Tiling ({psi_u1 = 1} = I_n) & Move 129 Thm 129.2 Psi_I-splitting law",
            "Move 132 Thm 132.2 (S1 Delta_n(s) crossover at (0.58, 0.60])",
        ],
        "theorem_133_1_u1_multiplicity": u1_rows,
        "theorem_133_1_discrete_u1_distance": dmin_tbl,
        "theorem_133_2_s1_n6": s1_n6,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with OUT_JSON.open("w") as f:
        json.dump(payload, f, indent=2, allow_nan=False)

    print(f"=== Move 133 Track 1 PASS ({elapsed:.2f}s) ===")
    print("Lovasz u_1-Multiplicity Parseval Law & Galois Quantization Gap:")
    for r in u1_rows:
        print(
            f"  {r['name']:11s} M={r['M']:4d} | var_m={r['box_var_m']:6.3f} m1={r['box_m1_count']:3d} max={r['box_max_m']:2d} | "
            f"E_u1={r['u1_E_defect']:.5f} <= {r['gap_bound_rhs']:.5f} (tight={r['bound_tightness']:.3f}) | "
            f"min|m-1|={r['u1_min_abs_dev']:.5f} (zeros={r['u1_zero_dev_count']}) | p_err={r['parseval_err']:.1e}"
        )
    print("Discrete u_1 min distance |sum c_r u_1^r - 1| on C_7:")
    for row in dmin_tbl:
        print(f"  d={row['d']}: " + " ".join(f"m<={k.split('_')[-1]}:{row[k]:.4e}" for k in row if k.startswith("m_max_")))
    print("Narrow S1 window n = 6:")
    for r in s1_n6:
        print(
            f"  s={r['s']:.2f}: Psi_6={r['psi_6']:.4f} (rt={r['root_6']:.5f}) | Delta_6={r['Delta_6']:.5f} | "
            f"supp={r['support']:4d} src={r['best_src']} (gain_prod={r['gain_over_prod']:+.6f}) | kkt={r['kkt']:.2e}"
        )


if __name__ == "__main__":
    main()
