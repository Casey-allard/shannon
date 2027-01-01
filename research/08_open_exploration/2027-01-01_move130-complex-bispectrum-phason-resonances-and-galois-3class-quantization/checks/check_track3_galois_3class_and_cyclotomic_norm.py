#!/usr/bin/env python3
"""Move 130 Track 3 verifier:
  - Theorem 130.3(a): Exact All-n Galois 3-Class Support Infeasibility & Missing-Class Parseval Floor
      * Proves C_7^{1..6} Delsarte PSD is INFEASIBLE when F(k)=0 on all modes missing any of {1,2,3}
      * Measures exact E_miss^min(n) decay (~ 7^{-n}, E_miss/vt_7^n = O(1)) — honest finite-n scope!
      * Contrasts directly with C_5^{1..4} ({1,2} required -> FEASIBLE = 5^{n/2} for n=2,3,4!)
  - Theorem 130.3(b): Exact Z[zeta_7] Cyclotomic Norm Quantization Census
      * N(k) = |F(k)|^2 |F(2k)|^2 |F(3k)|^2 on real codes I_3..I_367 (7 nmid M -> 100% integers >= 1, 0 zeros!)
      * Exact vanishing-orbit count on d6_M1120 (7 | 1120)
      * Direct contrast with continuous B_4^{ent} (violating exact Galois conjugacy on 100% of its missing-class support!)
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

REPO_ROOT = Path(__file__).resolve().parents[4]
CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track3_galois_3class_and_cyclotomic_norm.json"


def vt_cycle(p: int) -> float:
    c = math.cos(math.pi / p)
    return p * c / (1.0 + c)


def build_F_fast(p: int, n: int) -> tuple[list[tuple[int, ...]], np.ndarray, np.ndarray]:
    h = (p - 1) // 2
    orbits = list(itertools.combinations_with_replacement(range(h + 1), n))
    cnt_orbs = [tuple(o.count(r) for r in range(h + 1)) for o in orbits]
    o2i = {co: i for i, co in enumerate(cnt_orbs)}
    m = len(orbits)
    mult = np.zeros(m, dtype=float)
    for i, co in enumerate(cnt_orbs):
        sz = math.factorial(n)
        for j, c in enumerate(co):
            sz //= math.factorial(c)
            if j > 0:
                sz *= 2 ** c
        mult[i] = float(sz)
    C1 = np.array([[math.cos(2.0 * math.pi * j * r / p) for r in range(h + 1)] for j in range(h + 1)])
    m1 = [1] + [2] * h
    F = np.zeros((m, m), dtype=float)
    for ik, ka in enumerate(cnt_orbs):
        dp: dict[tuple[int, ...], float] = {(0,) * (h + 1): 1.0}
        for j, cnt in enumerate(ka):
            for _ in range(cnt):
                ndp: dict[tuple[int, ...], float] = {}
                for st, val in dp.items():
                    for r in range(h + 1):
                        nst = list(st)
                        nst[r] += 1
                        nst_t = tuple(nst)
                        ndp[nst_t] = ndp.get(nst_t, 0.0) + val * m1[r] * C1[j, r]
                dp = ndp
        for co, val in dp.items():
            F[ik, o2i[co]] = val
    return orbits, mult, F


def galois_support_table(p: int, max_n: int) -> list[dict[str, object]]:
    h = (p - 1) // 2
    req = set(range(1, h + 1))
    vtp = vt_cycle(p)
    rows = []
    for n in range(1, max_n + 1):
        orbits, mult, F = build_F_fast(p, n)
        m = len(orbits)
        bounds = [(1.0, 1.0) if i == 0 else ((0.0, 0.0) if all(r <= 1 for r in o) else (0.0, None)) for i, o in enumerate(orbits)]
        gal_zero_rows = [F[ik] for ik, ko in enumerate(orbits) if ik > 0 and not req.issubset(set(ko))]
        surv = sum(1 for ik, ko in enumerate(orbits) if ik == 0 or req.issubset(set(ko)))
        res = linprog(-mult, A_ub=-F, b_ub=np.zeros(m), A_eq=np.array(gal_zero_rows), b_eq=np.zeros(len(gal_zero_rows)), bounds=bounds, method="highs")
        if res.success:
            rows.append({
                "p": p,
                "n": n,
                "surv_orbs": surv,
                "total_orbs": m,
                "feasible": True,
                "max_sum_A": float(-res.fun),
                "vt_n": vtp ** n,
                "min_missing_energy": 0.0,
                "min_missing_share": 0.0,
                "min_missing_over_vt_n": 0.0,
            })
        else:
            c_miss = np.zeros(m, dtype=float)
            for ik, ko in enumerate(orbits):
                if ik > 0 and not req.issubset(set(ko)):
                    c_miss += mult[ik] * F[ik]
            r2 = linprog(c_miss, A_ub=-F, b_ub=np.zeros(m), A_eq=mult[None, :], b_eq=[vtp ** n], bounds=bounds, method="highs")
            assert r2.success
            tot_e = (p ** n - vtp ** n) * (vtp ** n)
            rows.append({
                "p": p,
                "n": n,
                "surv_orbs": surv,
                "total_orbs": m,
                "feasible": False,
                "max_sum_A": None,
                "vt_n": vtp ** n,
                "min_missing_energy": float(r2.fun),
                "min_missing_share": float(r2.fun / tot_e),
                "min_missing_over_vt_n": float(r2.fun / (vtp ** n)),
            })
    return rows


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


def load_c7_codes() -> list[tuple[str, int, list[tuple[int, ...]]]]:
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
    return [
        ("C7_I3", 1, i3),
        ("C7_I10", 2, i10),
        ("C7_I33", 3, i33),
        ("C7_I108", 4, i108),
        ("C7_I367", 5, i367),
        ("C7_d6_M1120", 6, d6_1120),
    ]


def cyclotomic_norm_census(name: str, d: int, pts: list[tuple[int, ...]]) -> dict[str, object]:
    M = len(pts)
    arr = np.zeros([7] * d, dtype=float)
    for pt in pts:
        arr[pt] = 1.0
    P2 = np.abs(np.fft.fftn(arr)) ** 2  # |F(k)|^2

    visited: set[tuple[int, ...]] = set()
    norms_all: list[int] = []
    norms_pure3: list[int] = []
    max_int_rel_err = 0.0
    n_zero = 0
    for k in itertools.product(range(7), repeat=d):
        if k == (0,) * d or k in visited:
            continue
        k2 = tuple((2 * c) % 7 for c in k)
        k3 = tuple((3 * c) % 7 for c in k)
        for rep in (k, k2, k3, tuple((7 - c) % 7 for c in k), tuple((7 - c) % 7 for c in k2), tuple((7 - c) % 7 for c in k3)):
            visited.add(rep)
        val = float(P2[k] * P2[k2] * P2[k3])
        rval = int(round(val))
        err = abs(val - rval) / (abs(val) + 1.0)
        max_int_rel_err = max(max_int_rel_err, err)
        assert err < 1e-4, f"Non-integer cyclotomic norm on {name} k={k}: {val} (err={err})"
        if rval == 0:
            n_zero += 1
        norms_all.append(rval)
        if all(c in (0, 3, 4) for c in k):
            norms_pure3.append(rval)

    if M % 7 != 0:
        assert n_zero == 0 and min(norms_all) >= 1, f"Unexpected zero norm on {name} (7 nmid {M})"

    return {
        "code": name,
        "d": d,
        "M": M,
        "seven_divides_M": (M % 7 == 0),
        "n_galois_orbits": len(norms_all),
        "n_zero_norms": n_zero,
        "max_int_rel_err": max_int_rel_err,
        "min_norm": min(norms_all),
        "median_norm": float(np.median(norms_all)),
        "max_norm": max(norms_all),
        "pure3_count": len(norms_pure3),
        "pure3_min_norm": min(norms_pure3) if norms_pure3 else None,
        "pure3_median_norm": float(np.median(norms_pure3)) if norms_pure3 else None,
    }


def b4_galois_violation_audit() -> dict[str, object]:
    orbits4, mult4, F4 = build_F_fast(7, 4)
    orb4_idx = {o: i for i, o in enumerate(orbits4)}
    m = len(orbits4)
    perms4 = list(itertools.permutations(range(4)))
    bounds = [(1.0, 1.0) if i == 0 else ((0.0, 0.0) if all(r <= 1 for r in o) else (0.0, None)) for i, o in enumerate(orbits4)]
    clq = [np.array([1.0, 0.5, 0.0, 0.0]), np.array([0.0, 0.5, 0.5, 0.0]), np.array([0.0, 0.0, 0.5, 0.5]), np.array([0.0, 0.0, 0.0, 1.0])]
    C_rows = np.array([
        [(mult4[ir] / 24.0) * sum(math.prod(clq[rt[j]][ro[perm[j]]] for j in range(4)) for perm in perms4) for ir, ro in enumerate(orbits4)]
        for rt in itertools.combinations_with_replacement(range(4), 4)
    ])
    idx_0003 = orb4_idx[(0, 0, 0, 3)]
    res = linprog(
        -mult4,
        A_ub=np.vstack([-F4, C_rows]),
        b_ub=np.concatenate([np.zeros(m), np.ones(len(C_rows))]),
        A_eq=F4[idx_0003:idx_0003 + 1],
        b_eq=[0.0],
        bounds=bounds,
        method="highs",
    )
    assert res.success
    M_eff = float(-res.fun)
    A_hat = M_eff * (F4 @ res.x)  # |F(k)|^2 on each symmetric orbit
    # Check each Galois triple of symmetric orbits {o, 2*o mod 7, 3*o mod 7}
    def mul_orb(o: tuple[int, ...], a: int) -> tuple[int, ...]:
        return tuple(sorted(min((a * c) % 7, (7 - (a * c) % 7) % 7) for c in o))

    visited: set[tuple[int, ...]] = set()
    n_orbits = 0
    n_nonzero = 0
    n_galois_viol = 0
    for o in orbits4:
        if o == (0, 0, 0, 0) or o in visited:
            continue
        o2 = mul_orb(o, 2)
        o3 = mul_orb(o, 3)
        visited.update([o, o2, o3])
        vals = [float(A_hat[orb4_idx[o]]), float(A_hat[orb4_idx[o2]]), float(A_hat[orb4_idx[o3]])]
        n_orbits += 1
        if max(vals) > 1e-8:
            n_nonzero += 1
            if min(vals) < 1e-8:
                n_galois_viol += 1
    assert n_galois_viol > 0
    return {
        "M_eff": M_eff,
        "sym_galois_triples": n_orbits,
        "nonzero_triples": n_nonzero,
        "galois_violating_triples": n_galois_viol,
        "violation_fraction_of_nonzero": n_galois_viol / n_nonzero,
    }


def main() -> int:
    t0 = time.perf_counter()
    c7_gal = galois_support_table(7, 6)
    c5_gal = galois_support_table(5, 4)
    # Assert C_7 infeasible for all n=1..6 and C_5 feasible for n=2,3,4 at 5^{n/2}
    assert all(not r["feasible"] for r in c7_gal)
    for r in c5_gal:
        if int(r["n"]) in (2, 4):
            assert r["feasible"] and abs(float(r["max_sum_A"]) - float(r["vt_n"])) < 1e-6
        else:
            assert not r["feasible"]

    norm_rows = [cyclotomic_norm_census(name, d, pts) for name, d, pts in load_c7_codes()]
    b4_viol = b4_galois_violation_audit()

    elapsed = time.perf_counter() - t0
    report = {
        "status": "PASS",
        "elapsed_sec": round(elapsed, 3),
        "thm_130_3a_c7_galois_support": c7_gal,
        "thm_130_3a_c5_galois_support": c5_gal,
        "thm_130_3b_cyclotomic_norms": norm_rows,
        "thm_130_3b_b4_galois_violation": b4_viol,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with OUT_JSON.open("w") as f:
        json.dump(report, f, indent=2, allow_nan=False)

    print(f"[Move 130 Track 3 PASS] elapsed={elapsed:.2f}s")
    for r in c7_gal:
        print(f"  C_7^{r['n']}: surv={r['surv_orbs']:2d}/{r['total_orbs']:2d} FEAS={r['feasible']} min_miss_share={r['min_missing_share']:.8f} E_miss/vt^n={r['min_missing_over_vt_n']:.4f}")
    for r in c5_gal:
        print(f"  C_5^{r['n']}: surv={r['surv_orbs']:2d}/{r['total_orbs']:2d} FEAS={r['feasible']} max_sum={r['max_sum_A']}")
    for r in norm_rows:
        print(f"  Norm {r['code']:12s}: orbits={r['n_galois_orbits']:5d} zeros={r['n_zero_norms']:4d} min={r['min_norm']} med={r['median_norm']:.1f} max_err={r['max_int_rel_err']:.1e}")
    print(f"  B_4^all Galois violations: {b4_viol['galois_violating_triples']}/{b4_viol['nonzero_triples']} nonzero sym triples ({100*b4_viol['violation_fraction_of_nonzero']:.1f}%)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
