#!/usr/bin/env python3
"""Move 136 Track 3 (Theorem 136.3 — Adversarial C_5^6 Nonlinear Switching & C_7 Anti-Mixture Coherence Firewall):

  Part 3A: Adversarial attempt to break Conjecture 120.3 (min_s Var_{S+s}(Z_0) >= 0.12 * 6 = 0.72)
    on C_5^6 (125-ISs) via exact zero-conflict nonlinear 2D-fiber switching!
    Starts from I_1^{otimes 3} and multiple non-product linear [6,3]_5 ISs, performs hundreds of
    valid 2D-fiber switches while verifying size 125 and 0 conflicts, and evaluates EXACT
    min_s Var_{S+s}(Z_0) over ALL 15,625 shifts via 5^6-FFT weight-2 polynomial!
  Part 3B: Exact {0,1} Anti-Mixture Coherence Firewall separating real codes from Move 117's p_mix:
    - Verifies exact coherent-vs-incoherent decomposition on disjoint unions I = I_A sqcup I_B
      extracted from C7_I10, I_33, I_108, I_367:
        p_I(k) - p_inc(k) = (2 / (|I| * 7^n)) * Re(F_A(k) * conj(F_B(k)))  (verified < 1e-13!)
        with strict DC jump p_I(0) > p_inc(0).
    - Quantifies exact Boolean autocorrelation non-integrality gap of p_mix at n = 2..10:
        min_{M in Z} |M * A_mix(2 e_1) - round(M * A_mix(2 e_1))| at M = round(vt_7^n e^{-n g})
        and verifies non-integrality against actual I_10, I_33, I_108, I_367 (exact integer gap = 0.0!).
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

REPO_ROOT = Path(__file__).resolve().parents[4]
CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track3_results.json"

U1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
P0 = VT7 / 7.0
MU1 = 1.0 + 2.0 * U1_7 * math.cos(2.0 * math.pi / 7.0)
MU2 = 1.0 + 2.0 * U1_7 * math.cos(4.0 * math.pi / 7.0)
LAM1 = MU1 / (1.0 + 2.0 * U1_7)
LAM2 = MU2 / (1.0 + 2.0 * U1_7)
A_Q1_3 = (1.0 / MU1) * math.cos(6.0 * math.pi / 7.0) + (1.0 - 1.0 / MU1) * math.cos(18.0 * math.pi / 7.0)
GAMMA0 = LAM2 / (LAM2 - A_Q1_3)
ETA_TARGET = 0.0978347
ALPHA_MIX = ETA_TARGET / GAMMA0


def all_c5_2_is() -> list[frozenset[tuple[int, int]]]:
    out = []
    for k in (2, 3):
        for s in range(5):
            out.append(frozenset((x, (k * x + s) % 5) for x in range(5)))
    return out


C5_2_ALL = all_c5_2_is()


def verify_c5_6_fast(pts: list[tuple[int, ...]]) -> None:
    assert len(pts) == 125 and len(set(pts)) == 125
    arr = np.array(pts, dtype=np.int8)
    for i in range(125):
        d = np.abs(arr[i] - arr[i + 1:])
        cd = np.minimum(d, 5 - d)
        if cd.shape[0] > 0:
            assert bool(np.all(np.max(cd, axis=1) >= 2))


def exact_c5_6_metrics(pts: list[tuple[int, ...]]) -> tuple[float, float, float, float]:
    """Exact (min_s Var(Z0), mean_s Var(Z0), max_s Var(Z0), W2) over ALL 15,625 shifts of C_5^6."""
    arr = np.array(pts, dtype=np.int8)
    m = 6
    H = np.zeros((5,) * m, dtype=np.float64)
    for r in arr:
        H[tuple(int(x) for x in r)] = 1.0 / 125.0
    F = np.fft.fftn(H)
    F2 = np.zeros_like(F)
    W2 = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            for a in (1, 2, 3, 4):
                for b in (1, 2, 3, 4):
                    idx = [0] * m
                    idx[i] = a
                    idx[j] = b
                    t = tuple(idx)
                    F2[t] = F[t]
    # Exact W2 = sum_{i,j} (|U_ij|^2 + |V_ij|^2) * 2
    W5 = np.exp(2j * math.pi / 5.0)
    for i in range(m):
        for j in range(m):
            if i == j:
                continue
            u = np.mean(W5 ** ((arr[:, i] - 2 * arr[:, j]) % 5))
            v = np.mean(W5 ** ((arr[:, i] + 2 * arr[:, j]) % 5))
            W2 += 2.0 * (abs(u) ** 2 + abs(v) ** 2)
    # Unordered pairs i < j => multiply by 2.0 for ordered sum_{i != j} cov_s(i, j)!
    poly = np.real(np.fft.ifftn(F2)) * (5 ** m)
    var_all = 0.16 * m + (2.0 * poly) / 25.0
    z0_0 = np.sum(arr == 0, axis=1)
    assert abs(float(var_all[(0,) * m]) - float(np.var(z0_0))) < 1e-11
    return float(np.min(var_all)), float(np.mean(var_all)), float(np.max(var_all)), float(W2)


def find_nonprod_linear_c5_6_list(count: int, seed: int) -> list[list[tuple[int, ...]]]:
    xs = np.array(list(itertools.product(range(5), repeat=3)), dtype=np.int8)
    rng = random.Random(seed)
    seen = set()
    out = []
    for _ in range(50000):
        if len(out) >= count:
            break
        A = np.array([[rng.randrange(5) for _ in range(3)] for _ in range(3)], dtype=np.int8)
        if np.any(np.count_nonzero(A, axis=1) < 2) or np.any(np.count_nonzero(A, axis=0) < 2):
            continue
        key = tuple(int(x) for x in A.ravel())
        if key in seen:
            continue
        ys = (xs @ A.T) % 5
        d_x = np.minimum(xs, 5 - xs)
        d_y = np.minimum(ys, 5 - ys)
        ok_rows = np.maximum(np.max(d_x, axis=1), np.max(d_y, axis=1)) >= 2
        ok_rows[0] = True
        if np.all(ok_rows):
            seen.add(key)
            pts = [tuple(int(v) for v in np.concatenate([xs[i], ys[i]])) for i in range(125)]
            out.append(pts)
    return out


def try_random_2d_fiber_switch(pts: list[tuple[int, ...]], rng: random.Random) -> tuple[list[tuple[int, ...]], bool]:
    """Pick a random pair of coords (a, b); if fibers of size 5 exist, switch one to another valid C_5^2 IS."""
    a, b = sorted(rng.sample(range(6), 2))
    rest = [c for c in range(6) if c not in (a, b)]
    by_r: dict[tuple[int, ...], set[tuple[int, int]]] = {}
    for p in pts:
        rk = tuple(p[c] for c in rest)
        by_r.setdefault(rk, set()).add((p[a], p[b]))
    fib5_keys = [rk for rk, s in by_r.items() if len(s) == 5]
    if not fib5_keys:
        return pts, False
    rk = fib5_keys[rng.randrange(len(fib5_keys))]
    cur_f = frozenset(by_r[rk])
    # Collect forbidden neighborhood in (a, b) from other fibers within L_inf <= 1 in rest
    nb_pts: set[tuple[int, int]] = set()
    for ok, os in by_r.items():
        if ok == rk:
            continue
        if all(min((rk[i] - ok[i]) % 5, (ok[i] - rk[i]) % 5) <= 1 for i in range(4)):
            nb_pts |= os
    cands = [cf for cf in C5_2_ALL if cf != cur_f]
    rng.shuffle(cands)
    for cf in cands:
        ok = True
        for u0, u1 in cf:
            for v0, v1 in nb_pts:
                if min((u0 - v0) % 5, (v0 - u0) % 5) <= 1 and min((u1 - v1) % 5, (v1 - u1) % 5) <= 1:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            new_pts = []
            for ok_k, os in by_r.items():
                use = cf if ok_k == rk else os
                for u0, u1 in use:
                    full = [0] * 6
                    for idx_r, c in enumerate(rest):
                        full[c] = ok_k[idx_r]
                    full[a] = u0
                    full[b] = u1
                    new_pts.append(tuple(full))
            return new_pts, True
    return pts, False


def part_3a_switching() -> dict[str, object]:
    rng = random.Random(13630)
    i1 = [(x, (2 * x) % 5) for x in range(5)]
    prod_pts = [a + b + c for a in i1 for b in i1 for c in i1]
    np_list = find_nonprod_linear_c5_6_list(4, seed=13631)

    seeds = [("prod_I1x3", prod_pts)] + [(f"nonprod_{i}", p) for i, p in enumerate(np_list)]
    results = []
    global_min_var_z0 = 999.0
    global_min_info = None
    total_switches = 0

    for label, init_pts in seeds:
        verify_c5_6_fast(init_pts)
        cur = list(init_pts)
        cur_min, cur_mean, cur_max, cur_w2 = exact_c5_6_metrics(cur)
        best_min, best_w2, best_pts = cur_min, cur_w2, list(cur)
        accepted = 0
        for _ in range(100):
            cand, did = try_random_2d_fiber_switch(cur, rng)
            if not did:
                continue
            total_switches += 1
            c_min, _, _, c_w2 = exact_c5_6_metrics(cand)
            # Adversarial accept: accept if strictly lower or equal min_s Var(Z0) (or with small prob for plateau mixing)
            if c_min <= cur_min + 1e-12 or rng.random() < 0.15:
                cur = cand
                cur_min = c_min
                cur_w2 = c_w2
                accepted += 1
                if c_min < best_min - 1e-12:
                    best_min = c_min
                    best_w2 = c_w2
                    best_pts = list(cur)
        verify_c5_6_fast(best_pts)
        if best_min < global_min_var_z0:
            global_min_var_z0 = best_min
            global_min_info = {"seed": label, "min_var_z0": best_min, "W2": best_w2}
        results.append({
            "seed": label,
            "init_min_var_z0": cur_min if accepted == 0 else exact_c5_6_metrics(init_pts)[0],
            "init_W2": exact_c5_6_metrics(init_pts)[3],
            "best_min_var_z0": best_min,
            "best_W2": best_w2,
            "accepted_switches": accepted,
        })
    return {
        "total_valid_switches": total_switches,
        "seed_results": results,
        "global_min_var_z0": global_min_var_z0,
        "global_min_per_m": global_min_var_z0 / 6.0,
        "breaks_0_72": global_min_var_z0 < 0.72 - 1e-9,
        "global_min_info": global_min_info,
    }


def load_c7_codes_3b() -> list[tuple[str, int, list[tuple[int, ...]]]]:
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
    p33 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod5_lean_round2/agents/lq-p5-w16/witness_d3_M33.json"
    with p33.open() as f:
        i33 = [tuple(int(c) for c in pt) for pt in json.load(f)["points"]]
    return [
        ("C7_I10", 2, sol[0]),
        ("C7_I33", 3, i33),
        ("C7_I108", 4, load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt", 108, 4)),
        ("C7_I367", 5, load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt", 367, 5)),
    ]


def part_3b_coherence_firewall() -> dict[str, object]:
    codes = load_c7_codes_3b()
    union_checks = []
    for name, d, pts in codes:
        M = len(pts)
        N = 7 ** d
        # Split by coordinate 0 in {0,1,2} vs {3,4,5,6}
        A_pts = [p for p in pts if p[0] <= 2]
        B_pts = [p for p in pts if p[0] >= 3]
        assert len(A_pts) + len(B_pts) == M and len(A_pts) > 0 and len(B_pts) > 0
        HA = np.zeros((7,) * d, dtype=np.float64)
        HB = np.zeros((7,) * d, dtype=np.float64)
        for p in A_pts:
            HA[p] = 1.0
        for p in B_pts:
            HB[p] = 1.0
        FA = np.fft.fftn(HA)
        FB = np.fft.fftn(HB)
        FI = FA + FB
        p_I = (np.abs(FI) ** 2) / (M * N)
        p_A = (np.abs(FA) ** 2) / (len(A_pts) * N)
        p_B = (np.abs(FB) ** 2) / (len(B_pts) * N)
        p_inc = (len(A_pts) / M) * p_A + (len(B_pts) / M) * p_B
        cross = 2.0 * np.real(FA * np.conj(FB)) / (M * N)
        coh_err = float(np.max(np.abs((p_I - p_inc) - cross)))
        assert coh_err < 1e-13
        dc_jump = float(p_I[(0,) * d] - p_inc[(0,) * d])
        expected_dc = (2.0 * len(A_pts) * len(B_pts)) / (M * N)
        assert abs(dc_jump - expected_dc) < 1e-14
        # Exact autocorrelation integrality on I vs non-integrality gap!
        auto_I = np.real(np.fft.ifftn(p_I * (M * N)))
        int_err_I = float(np.max(np.abs(auto_I - np.round(auto_I))))
        assert int_err_I < 1e-10
        union_checks.append({
            "name": name,
            "M": M,
            "M_A": len(A_pts),
            "M_B": len(B_pts),
            "coherence_identity_err": coh_err,
            "dc_jump": dc_jump,
            "l1_coherence": float(np.sum(np.abs(cross))),
            "true_code_int_err": int_err_I,
        })

    # Quantify Move 117 p_mix Boolean autocorrelation non-integrality gap at n = 2..10
    pmix_int = []
    for n in range(2, 11):
        p0_mix = (1.0 - ALPHA_MIX) * (P0 ** n) + ALPHA_MIX * (((1.0 - GAMMA0) * P0) ** n)
        M_eff = p0_mix * (7 ** n)
        M_int = round(M_eff)
        # Exact single-coord distance-2 entry A_mix(2 e_1)
        A_2e1 = (1.0 - ALPHA_MIX) * (LAM1 ** n) + ALPHA_MIX * (U1_7 ** n)
        val_real = M_int * A_2e1
        frac_gap = abs(val_real - round(val_real))
        pmix_int.append({
            "n": n,
            "M_eff": M_eff,
            "M_int": int(M_int),
            "A_mix_2e1": A_2e1,
            "M_int_times_A": val_real,
            "integrality_gap": frac_gap,
        })
    return {"disjoint_union_coherence": union_checks, "pmix_nonintegrality": pmix_int}


def main() -> None:
    t0 = time.perf_counter()
    res_3a = part_3a_switching()
    res_3b = part_3b_coherence_firewall()
    elapsed = time.perf_counter() - t0

    payload = {
        "move": "M136",
        "track": 3,
        "elapsed_s": elapsed,
        "part_3a_c5_6_switching": res_3a,
        "part_3b_coherence_firewall": res_3b,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with OUT_JSON.open("w") as f:
        json.dump(payload, f, indent=2, allow_nan=False)

    print(f"=== Move 136 Track 3 PASS ({elapsed:.2f}s) ===")
    print(f"3A C_5^6 switching: total_valid={res_3a['total_valid_switches']} global_min_Var(Z0)={res_3a['global_min_var_z0']:.6f} (per m={res_3a['global_min_per_m']:.6f}, breaks_0.72={res_3a['breaks_0_72']})")
    for r in res_3a["seed_results"]:
        print(f"  {r['seed']:12s}: init={r['init_min_var_z0']:.4f} (W2={r['init_W2']:.2f}) -> best={r['best_min_var_z0']:.4f} (W2={r['best_W2']:.2f}) acc={r['accepted_switches']}")
    print("3B Coherent-vs-incoherent firewall:")
    for r in res_3b["disjoint_union_coherence"]:
        print(f"  {r['name']:8s} ({r['M_A']}+{r['M_B']}={r['M']}): coh_err={r['coherence_identity_err']:.1e} dc_jump={r['dc_jump']:.5f} L1_coh={r['l1_coherence']:.4f} int_err={r['true_code_int_err']:.1e}")
    print("3B p_mix non-integrality at M_round * A_mix(2e_1):")
    for r in res_3b["pmix_nonintegrality"]:
        print(f"  n={r['n']:2d}: M_int={r['M_int']:6d} M*A={r['M_int_times_A']:.5f} gap={r['integrality_gap']:.5f}")


if __name__ == "__main__":
    main()
