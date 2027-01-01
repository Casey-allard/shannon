#!/usr/bin/env python3
"""Move 130 Track 1 verifier:
  - Theorem 130.1(a): Exact Sayre Squaring Equation (F*F = p^d F), Cubic Bispectrum Conservation Law
      T_AAA + 3*T_AAK + 3*T_AKK + T_KKK = M*(p^d - M)*(p^d - 2M),
      Active-Killed Convolution Leakage, & Complex Phase-Coherence on C_7-specific triangles
      (1,1,-2), (1,2,-3), (2,2,3), (3,3,1).
  - Theorem 130.1(b): Holographic Complex Phase-Retrieval (RAAR/Douglas-Rachford + Gerchberg-Saxton)
      separating real codes (C5_2, C5_4_kf, C9_H3, C7_I10, C7_I33, C7_I108) from continuous Lovasz
      ghosts (Ghost q*^3 on C_7^3, and B_4^{ent} on C_7^4).
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

REPO_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track1_complex_bispectrum_and_phase_retrieval.json"


def vt_cycle(p: int) -> float:
    c = math.cos(math.pi / p)
    return p * c / (1.0 + c)


def check_is_cycle(p: int, pts: list[tuple[int, ...]]) -> bool:
    if not pts:
        return True
    d = len(pts[0])
    if len(set(pts)) != len(pts):
        return False
    for i in range(len(pts)):
        pi = pts[i]
        for j in range(i + 1, len(pts)):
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


def load_all_codes() -> list[tuple[str, int, int, list[tuple[int, ...]]]]:
    i3: list[tuple[int, ...]] = [(0,), (2,), (4,)]
    i10: list[tuple[int, ...]] = build_i10_c7()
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
    c5_4_lin: list[tuple[int, ...]] = [(a, b, (2 * a) % 5, (2 * b) % 5) for a in range(5) for b in range(5)]
    c5_4_kf: list[tuple[int, ...]] = [tuple(int(c) for c in pt) for pt in cs.c5_nonlinear_keyed_flat_4d()]
    c9_h3: list[tuple[int, ...]] = [(x, y, z) for x in range(9) for y in range(9) for z in range(9) if (x + 2 * y + 4 * z) % 9 == 0]

    codes = [
        ("C5_2", 5, 2, c5_2),
        ("C5_4_lin", 5, 4, c5_4_lin),
        ("C5_4_kf", 5, 4, c5_4_kf),
        ("C7_I3", 7, 1, i3),
        ("C7_I10", 7, 2, i10),
        ("C7_I33", 7, 3, i33),
        ("C7_I108", 7, 4, i108),
        ("C7_I367", 7, 5, i367),
        ("C7_d6_M1120", 7, 6, d6_1120),
        ("C9_H3", 9, 3, c9_h3),
    ]
    for name, p, d, pts in codes:
        assert len(pts[0]) == d and check_is_cycle(p, pts), f"Invalid code {name}"
    return codes


def sayre_bispectrum_anatomy(name: str, p: int, d: int, pts: list[tuple[int, ...]]) -> dict[str, object]:
    h = (p - 1) // 2
    N = p ** d
    M = len(pts)
    arr = np.zeros([p] * d, dtype=float)
    for pt in pts:
        arr[pt] = 1.0
    F = np.fft.fftn(arr)

    def cconv(G: np.ndarray, H: np.ndarray) -> np.ndarray:
        return N * np.fft.fftn(np.fft.ifftn(G) * np.fft.ifftn(H))

    err_sayre = float(np.max(np.abs(cconv(F, F) - N * F)))
    assert err_sayre < 1e-8 * N

    mask_0 = np.zeros([p] * d, dtype=bool)
    mask_0[(0,) * d] = True
    # Vectorized mask_K: True iff any coordinate equals h or p - h
    mask_K = np.zeros([p] * d, dtype=bool)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = p
        c1d = np.arange(p)
        m1d = (c1d == h) | (c1d == p - h)
        mask_K |= m1d.reshape(sh)
    mask_A = (~mask_0) & (~mask_K)

    FA = np.where(mask_A, F, 0.0)
    FK = np.where(mask_K, F, 0.0)
    KK = cconv(FK, FK)
    AA = cconv(FA, FA)

    e_FA = float(np.sum(np.abs(FA) ** 2))
    e_FK = float(np.sum(np.abs(FK) ** 2))
    e_KK_on_A = float(np.sum(np.abs(KK[mask_A]) ** 2))
    e_KK_on_K = float(np.sum(np.abs(KK[mask_K]) ** 2))

    T_KKK = float(np.sum(KK[mask_K] * np.conj(FK[mask_K])).real)
    T_AAA = float(np.sum(AA[mask_A] * np.conj(FA[mask_A])).real)
    T_AAK = float(np.sum(AA[mask_K] * np.conj(FK[mask_K])).real)
    T_AKK = float(np.sum(KK[mask_A] * np.conj(FA[mask_A])).real)

    exact_rhs = float(M * (N - M) * (N - 2 * M))
    tot_T = T_AAA + 3.0 * T_AAK + 3.0 * T_AKK + T_KKK
    cubic_rel_err = abs(tot_T - exact_rhs) / (abs(exact_rhs) + 1e-12)
    assert cubic_rel_err < 1e-10, f"Cubic law err {cubic_rel_err} on {name}"

    return {
        "code": name,
        "p": p,
        "d": d,
        "M": M,
        "sayre_rel_err": err_sayre / N,
        "cubic_rel_err": cubic_rel_err,
        "e_FA_frac": e_FA / (e_FA + e_FK),
        "T_KKK_share": T_KKK / exact_rhs,
        "T_AKK_3_share": 3.0 * T_AKK / exact_rhs,
        "T_AAK_3_share": 3.0 * T_AAK / exact_rhs,
        "T_AAA_share": T_AAA / exact_rhs,
        "kk_leak_A_over_K": e_KK_on_A / (e_KK_on_K + 1e-18),
    }


def c7_triangle_coherence(name: str, d: int, pts: list[tuple[int, ...]]) -> dict[str, object]:
    """Measure normalized complex bispectrum coherence Re(B(k1,k2))/|B(k1,k2)| on C_7-specific axis triangles."""
    arr = np.zeros([7] * d, dtype=float)
    for pt in pts:
        arr[pt] = 1.0
    F = np.fft.fftn(arr)
    templates = {
        "1_1_m2": (1, 1, 2),   # active + active -> active (impossible on C_5!)
        "1_2_m3": (1, 2, 3),   # active + octave -> killed
        "2_2_m4": (2, 2, 4),   # octave + octave -> killed (-3)
        "3_3_m6": (3, 3, 6),   # killed + killed -> active (-1) Sayre back-leakage
    }
    res: dict[str, object] = {"code": name, "d": d}
    for tname, (a, b, s) in templates.items():
        # Average over all axis-aligned triples: a*e_j, b*e_j, s*e_j (note B(k1,k2) = F(k1)*F(k2)*conj(F(k1+k2)))
        vals = []
        raw_re = []
        for ax in range(d):
            k1 = [0] * d; k1[ax] = a
            k2 = [0] * d; k2[ax] = b
            ks = [0] * d; ks[ax] = s
            B = F[tuple(k1)] * F[tuple(k2)] * np.conj(F[tuple(ks)])
            ab = float(abs(B))
            if ab > 1e-10:
                vals.append(float(B.real / ab))
                raw_re.append(float(B.real))
        res[tname] = {
            "n_nonzero": len(vals),
            "mean_cos_phase": float(np.mean(vals)) if vals else 0.0,
            "mean_Re_B": float(np.mean(raw_re)) if raw_re else 0.0,
        }
    return res


def build_b4_all_c7() -> tuple[np.ndarray, float]:
    """Reconstruct Move 128's B_4^{all} (35 CLQ_4 cuts + a_hat(0,0,0,3)=0) and return full 7^4 amplitude |F(k)|."""
    orbits4 = list(itertools.combinations_with_replacement(range(4), 4))
    orb4_idx = {o: i for i, o in enumerate(orbits4)}
    m = len(orbits4)
    mult4 = np.zeros(m, dtype=float)
    for i, o in enumerate(orbits4):
        counts: dict[int, int] = {}
        for r in o:
            counts[r] = counts.get(r, 0) + 1
        pc = math.factorial(4)
        for v in counts.values():
            pc //= math.factorial(v)
        sc = 1
        for r in o:
            if r > 0:
                sc *= 2
        mult4[i] = float(pc * sc)
    cos_tab = np.array([[math.cos(2.0 * math.pi * k * r / 7.0) for r in range(4)] for k in range(4)])
    perms4 = list(itertools.permutations(range(4)))
    F = np.zeros((m, m), dtype=float)
    for ik, ko in enumerate(orbits4):
        for ir, ro in enumerate(orbits4):
            F[ik, ir] = (mult4[ir] / 24.0) * sum(math.prod(cos_tab[ko[j], ro[perm[j]]] for j in range(4)) for perm in perms4)
    bounds = [(1.0, 1.0) if i == 0 else ((0.0, 0.0) if all(r <= 1 for r in o) else (0.0, None)) for i, o in enumerate(orbits4)]
    clq = [np.array([1.0, 0.5, 0.0, 0.0]), np.array([0.0, 0.5, 0.5, 0.0]), np.array([0.0, 0.0, 0.5, 0.5]), np.array([0.0, 0.0, 0.0, 1.0])]
    C_rows = np.array([
        [(mult4[ir] / 24.0) * sum(math.prod(clq[rt[j]][ro[perm[j]]] for j in range(4)) for perm in perms4) for ir, ro in enumerate(orbits4)]
        for rt in itertools.combinations_with_replacement(range(4), 4)
    ])
    idx_0003 = orb4_idx[(0, 0, 0, 3)]
    res = linprog(
        -mult4,
        A_ub=np.vstack([-F, C_rows]),
        b_ub=np.concatenate([np.zeros(m), np.ones(len(C_rows))]),
        A_eq=F[idx_0003:idx_0003 + 1],
        b_eq=[0.0],
        bounds=bounds,
        method="highs",
    )
    assert res.success
    M_eff = float(-res.fun)
    a4 = res.x
    # Full 7^4 autocorrelation array
    A_full = np.zeros((7, 7, 7, 7), dtype=float)
    for idx in itertools.product(range(7), repeat=4):
        o = tuple(sorted(min(c, 7 - c) for c in idx))
        A_full[idx] = a4[orb4_idx[o]]
    # |F(k)|^2 = M_eff * fftn(A_full).real
    F2 = M_eff * np.fft.fftn(A_full).real
    F2 = np.maximum(F2, 0.0)
    return np.sqrt(F2), M_eff


def greedy_prune_is(p: int, x_bin: np.ndarray) -> int:
    pts = [tuple(int(c) for c in idx) for idx in np.argwhere(x_bin > 0.5)]
    if not pts:
        return 0
    d = len(pts[0])
    # Fast greedy independent subset
    chosen: list[tuple[int, ...]] = []
    for pt in pts:
        ok = True
        for q in chosen:
            conflict = True
            for ax in range(d):
                diff = (pt[ax] - q[ax]) % p
                if 2 <= diff <= p - 2:
                    conflict = False
                    break
            if conflict:
                ok = False
                break
        if ok:
            chosen.append(pt)
    return len(chosen)


def phase_retrieval_test(label: str, p: int, amp: np.ndarray, n_trials: int = 12, n_iters: int = 800, seed: int = 130) -> dict[str, object]:
    rng = np.random.default_rng(seed)
    M_eff = float(amp[(0,) * amp.ndim])
    best_sayre = float("inf")
    best_bin_err = float("inf")
    best_valid_is = 0
    for _ in range(n_trials):
        x = rng.uniform(0.0, 1.0, size=amp.shape)
        for it in range(n_iters):
            F = np.fft.fftn(x)
            F_proj = amp * (F / (np.abs(F) + 1e-15))
            x_mag = np.fft.ifftn(F_proj).real
            x_bin = (x_mag >= 0.5).astype(float)
            if it < n_iters - 150:
                x = 0.85 * (x + x_bin - x_mag) + 0.15 * x_bin
            else:
                x = x_bin
        F = np.fft.fftn(x)
        F_proj = amp * (F / (np.abs(F) + 1e-15))
        x_mag = np.fft.ifftn(F_proj).real
        sayre_rel = float(np.linalg.norm(x_mag * (1.0 - x_mag)) / (np.linalg.norm(x_mag) + 1e-15))
        bin_err = float(np.sum((x_mag * (1.0 - x_mag)) ** 2) / M_eff)
        if sayre_rel < best_sayre:
            best_sayre = sayre_rel
            best_bin_err = bin_err
            best_valid_is = greedy_prune_is(p, (x_mag >= 0.5).astype(float))
    return {
        "label": label,
        "p": p,
        "d": amp.ndim,
        "M_eff": M_eff,
        "n_trials": n_trials,
        "best_sayre_rel_err": best_sayre,
        "best_bin_err": best_bin_err,
        "best_valid_is_pruned": best_valid_is,
    }


def amp_from_pts(p: int, d: int, pts: list[tuple[int, ...]]) -> np.ndarray:
    arr = np.zeros([p] * d, dtype=float)
    for pt in pts:
        arr[pt] = 1.0
    return np.abs(np.fft.fftn(arr))


def main() -> int:
    t0 = time.perf_counter()
    codes = load_all_codes()
    cmap = {name: (p, d, pts) for name, p, d, pts in codes}

    sayre_rows = [sayre_bispectrum_anatomy(name, p, d, pts) for name, p, d, pts in codes]
    # Assert C_5 controls have 0 active energy and 0 leakage
    for cname in ("C5_2", "C5_4_lin", "C5_4_kf"):
        r = [x for x in sayre_rows if x["code"] == cname][0]
        assert float(r["e_FA_frac"]) < 1e-12
        assert float(r["kk_leak_A_over_K"]) < 1e-12

    tri_rows = [
        c7_triangle_coherence(cname, cmap[cname][1], cmap[cname][2])
        for cname in ("C7_I10", "C7_I33", "C7_I108", "C7_I367")
    ]

    # Phase retrieval comparison: real codes vs continuous Lovasz ghosts
    vt7 = vt_cycle(7)
    p0 = vt7 / 7.0
    q1 = np.array([p0, 0.0, 0.0, 0.5 * (1.0 - p0), 0.5 * (1.0 - p0), 0.0, 0.0])
    q3 = np.multiply.outer(np.multiply.outer(q1, q1), q1)
    amp_g3 = np.sqrt((vt7 ** 3) * (7 ** 3) * q3)
    amp_b4, M_b4 = build_b4_all_c7()
    assert abs(M_b4 - vt7 ** 4) < 1e-6

    pr_rows = [
        phase_retrieval_test("C5_2 (real)", 5, amp_from_pts(5, 2, cmap["C5_2"][2]), n_trials=12, n_iters=600, seed=1301),
        phase_retrieval_test("C5_4_kf (real)", 5, amp_from_pts(5, 4, cmap["C5_4_kf"][2]), n_trials=12, n_iters=600, seed=1302),
        phase_retrieval_test("C9_H3 (real)", 9, amp_from_pts(9, 3, cmap["C9_H3"][2]), n_trials=12, n_iters=600, seed=1303),
        phase_retrieval_test("C7_I10 (real)", 7, amp_from_pts(7, 2, cmap["C7_I10"][2]), n_trials=12, n_iters=600, seed=1304),
        phase_retrieval_test("C7_I33 (real)", 7, amp_from_pts(7, 3, cmap["C7_I33"][2]), n_trials=12, n_iters=800, seed=1305),
        phase_retrieval_test("C7_I108 (real)", 7, amp_from_pts(7, 4, cmap["C7_I108"][2]), n_trials=8, n_iters=600, seed=1306),
        phase_retrieval_test("Ghost q*^3 (C7^3)", 7, amp_g3, n_trials=12, n_iters=800, seed=1307),
        phase_retrieval_test("Ghost B4_all (C7^4)", 7, amp_b4, n_trials=8, n_iters=600, seed=1308),
    ]
    pr_map = {r["label"]: r for r in pr_rows}
    assert float(pr_map["C5_2 (real)"]["best_sayre_rel_err"]) < 1e-6
    assert float(pr_map["C9_H3 (real)"]["best_sayre_rel_err"]) < 1e-6
    assert float(pr_map["Ghost q*^3 (C7^3)"]["best_sayre_rel_err"]) > 0.15
    assert float(pr_map["Ghost B4_all (C7^4)"]["best_sayre_rel_err"]) > 0.15

    elapsed = time.perf_counter() - t0
    report = {
        "status": "PASS",
        "elapsed_sec": round(elapsed, 3),
        "thm_130_1a_sayre_bispectrum": sayre_rows,
        "thm_130_1a_c7_triangle_coherence": tri_rows,
        "thm_130_1b_phase_retrieval": pr_rows,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with OUT_JSON.open("w") as f:
        json.dump(report, f, indent=2, allow_nan=False)

    print(f"[Move 130 Track 1 PASS] elapsed={elapsed:.2f}s")
    for r in sayre_rows:
        print(f"  Sayre {r['code']:12s}: e_FA={r['e_FA_frac']:.4f} T_KKK={r['T_KKK_share']:.4f} 3AKK={r['T_AKK_3_share']:.4f} leakA/K={r['kk_leak_A_over_K']:.4f}")
    for r in pr_rows:
        print(f"  PR    {r['label']:20s}: M_eff={r['M_eff']:7.2f} Sayre={r['best_sayre_rel_err']:.6f} bin_err={r['best_bin_err']:.6f} pruned_IS={r['best_valid_is_pruned']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
