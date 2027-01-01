#!/usr/bin/env python3
"""Move 127 Track 2 verifier:
  - Kleinian complex lattice Z[omega] (omega = (1 + i*sqrt(7))/2):
    * Exact algebraic identities, period-3 base-omega residue law (all 512 length-9 strings)
    * Exact minimum squared norm per residue class mod i*sqrt(7)
    * Non-linear base-omega digit-rule codes (Fibonacci-Zeckendorf, weight-mod-r) & norm-packing
    * Kleinian lift anatomy of real C_7 witnesses (I_3..I_367) vs Gaussian Z[i] lift of C_5
  - 7-adic ultrametric Cantor-set T_inf = {-1,0,1}^N & Frostman ball / Riesz s-energy law:
    * Universal ball bound verified across all d! perms (I_3..I_108) & 20 perms (I_367) + C_5 controls
    * Prefix tree counts, branching ratios, valuation histograms, and Riesz s-energy I_s^{(7)}
"""
from __future__ import annotations

import json
import math
import sys
import time
from itertools import permutations
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track2_kleinian_and_7adic.json"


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
    out = {"I_3": (1, i3), "I_10": (2, i10), "I_33": (3, i33), "I_108": (4, i108), "I_367": (5, i367)}
    for name, (_, pts) in out.items():
        assert check_is_cycle(7, pts), f"Invalid witness {name}"
    return out


# Kleinian integer z = a*omega + b*omega_bar, omega = (1 + i*sqrt(7))/2
# Note: 1 = omega + omega_bar -> (1, 1); omega = (1, 0); omega_bar = (0, 1); i*sqrt(7) = (1, -1)
def k_add(u: tuple[int, int], v: tuple[int, int]) -> tuple[int, int]:
    return (u[0] + v[0], u[1] + v[1])


def k_mul(u: tuple[int, int], v: tuple[int, int]) -> tuple[int, int]:
    # Using omega^2 = omega - 2 = -1*omega - 2*omega_bar, omega*omega_bar = 2 = (2,2), omega_bar^2 = -2*omega - 1*omega_bar
    # Direct in complex numbers then convert? Exact integer algebra:
    # Let (x, y) represent x + y*omega! (Much simpler!)
    raise NotImplementedError


def kw_mul(u: tuple[int, int], v: tuple[int, int]) -> tuple[int, int]:
    # Basis {1, omega}: omega^2 = omega - 2
    x1, y1 = u
    x2, y2 = v
    return (x1 * x2 - 2 * y1 * y2, x1 * y2 + y1 * x2 + y1 * y2)


def kw_norm(u: tuple[int, int]) -> int:
    # |x + y*omega|^2 = x^2 + x*y + 2*y^2
    x, y = u
    return x * x + x * y + 2 * y * y


def kw_proj(u: tuple[int, int]) -> int:
    # omega = 4 mod i*sqrt(7)
    x, y = u
    return (x + 4 * y) % 7


def greedy_mis_subset(p: int, candidates: list[tuple[int, ...]], rng: np.random.Generator, trials: int = 10) -> tuple[int, list[tuple[int, ...]]]:
    uniq = sorted(set(candidates))
    if not uniq:
        return 0, []
    d = len(uniq[0])
    # Cap candidate pool size if huge for speed
    if len(uniq) > 400:
        uniq = uniq[:400]
    n = len(uniq)
    # Build conflict adjacency lists (fast for n <= 400)
    nbrs = [[] for _ in range(n)]
    for i in range(n):
        pi = uniq[i]
        for j in range(i + 1, n):
            pj = uniq[j]
            conflict = True
            for ax in range(d):
                diff = (pi[ax] - pj[ax]) % p
                if diff > 1 and diff < p - 1:
                    conflict = False
                    break
            if conflict:
                nbrs[i].append(j)
                nbrs[j].append(i)
    best: list[int] = []
    for t in range(trials):
        order = list(range(n))
        if t == 0:
            order.sort(key=lambda i: len(nbrs[i]))
        else:
            rng.shuffle(order)
        blocked = [False] * n
        chosen: list[int] = []
        for v in order:
            if not blocked[v]:
                chosen.append(v)
                blocked[v] = True
                for u in nbrs[v]:
                    blocked[u] = True
        if len(chosen) > len(best):
            best = chosen
    pts = [uniq[i] for i in best]
    assert check_is_cycle(p, pts)
    return len(pts), pts


def frostman_and_riesz(p: int, d: int, pts: list[tuple[int, ...]], s_vals: list[float], perms: list[tuple[int, ...]], exact_alpha: dict[int, int]) -> dict:
    M = len(pts)
    vt_p = p * math.cos(math.pi / p) / (1.0 + math.cos(math.pi / p))
    ball_violations = 0
    max_ball_ratio = 0.0
    for perm in perms:
        for k in range(d + 1):
            counts: dict[tuple[int, ...], int] = {}
            for pt in pts:
                pref = tuple(pt[perm[j]] for j in range(k))
                counts[pref] = counts.get(pref, 0) + 1
            mx = max(counts.values())
            ub_vt = vt_p ** (d - k)
            if mx > ub_vt + 1e-9:
                ball_violations += 1
            max_ball_ratio = max(max_ball_ratio, mx / ub_vt)
            if (d - k) in exact_alpha:
                assert mx <= exact_alpha[d - k], f"Exact ball violation on p={p}, d={d}, k={k}: {mx} > {exact_alpha[d-k]}"
    assert ball_violations == 0

    # Natural ordering (0, 1, ..., d-1) prefix counts & valuation histogram
    prefix_counts = [len({pt[:k] for pt in pts}) for k in range(1, d + 1)]
    branching = [prefix_counts[k] / prefix_counts[k - 1] for k in range(1, d)]
    v_hist = [0] * d
    for i in range(M):
        pi = pts[i]
        for j in range(i + 1, M):
            pj = pts[j]
            for k in range(d):
                if pi[k] != pj[k]:
                    v_hist[k] += 1
                    break
    tot_pairs = M * (M - 1) // 2
    v_fracs = [c / tot_pairs for c in v_hist]
    haar_fracs = [(p - 1) / (p ** (k + 1)) for k in range(d)]

    riesz = {}
    for s in s_vals:
        energy = 0.0
        for k in range(d):
            # Both (i, j) and (j, i)
            energy += 2.0 * v_hist[k] * (p ** (s * k))
        riesz[f"s={s:.4f}"] = energy / (M * M)

    return {
        "M": M,
        "perms_checked": len(perms),
        "ball_violations": ball_violations,
        "max_ball_ratio_to_vt": max_ball_ratio,
        "prefix_counts": prefix_counts,
        "branching": branching,
        "v_fracs": v_fracs,
        "haar_fracs": haar_fracs,
        "riesz_energy": riesz,
    }


def main() -> int:
    t0 = time.perf_counter()
    rng = np.random.default_rng(127)

    # 1. Exact Kleinian lattice identities & period-3 base-omega residue law
    # Verify omega^2 - omega + 2 = 0, |omega|^2 = 2, 2 = omega*omega_bar, (i*sqrt(7))^2 = -7
    omega = (0, 1)
    omega_bar = (1, -1)  # 1 - omega = (1 - i*sqrt(7))/2
    i_sqrt7 = (-1, 2)    # 2*omega - 1 = i*sqrt(7)
    assert kw_mul(omega, omega) == (-2, 1)
    assert kw_norm(omega) == 2 and kw_norm(omega_bar) == 2
    assert kw_mul(omega, omega_bar) == (2, 0)
    assert kw_mul(i_sqrt7, i_sqrt7) == (-7, 0)
    assert kw_proj(omega) == 4 and kw_proj(omega_bar) == 4 and kw_proj(i_sqrt7) == 0

    # Check Period-3 Base-omega Residue Law across ALL 2^9 = 512 length-9 binary strings!
    pows_omega = [(1, 0)]
    for _ in range(8):
        pows_omega.append(kw_mul(pows_omega[-1], omega))
    for mask in range(512):
        zx, zy = 0, 0
        rhs = 0
        for k in range(9):
            if (mask >> k) & 1:
                zx += pows_omega[k][0]
                zy += pows_omega[k][1]
                rhs = (rhs + pow(4, k % 3, 7)) % 7
        assert kw_proj((zx, zy)) == rhs

    # Exact minimum Kleinian squared norm per residue class mod i*sqrt(7)
    min_norm_by_res: dict[int, tuple[int, tuple[int, int]]] = {}
    for x in range(-6, 7):
        for y in range(-6, 7):
            r = kw_proj((x, y))
            nrm = kw_norm((x, y))
            if r not in min_norm_by_res or nrm < min_norm_by_res[r][0]:
                min_norm_by_res[r] = (nrm, (x, y))
    expected_min_norms = {0: 0, 1: 1, 2: 4, 3: 2, 4: 2, 5: 4, 6: 1}
    for r, exp_n in expected_min_norms.items():
        assert min_norm_by_res[r][0] == exp_n, f"Res {r}: {min_norm_by_res[r]} vs {exp_n}"

    # 2. Non-linear Kleinian base-omega digit-rule codes on C_7^2, C_7^3, C_7^4
    # Build base-omega strings of length L obeying Fibonacci (no adjacent 1s)
    def fib_res_list(L: int) -> list[int]:
        out = []
        for mask in range(1 << L):
            if mask & (mask >> 1):
                continue
            val = sum(pow(4, k % 3, 7) for k in range(L) if (mask >> k) & 1) % 7
            out.append(val)
        return out

    # Also build Kleinian ball/Voronoi projections: {z in Z[omega] : |z|^2 <= R}
    kleinian_rules = []
    # (a) Base-omega Fibonacci parity-coupled pairs/triples (L=4,5,6)
    fib_L5 = [(mask, sum(pow(4, k % 3, 7) for k in range(5) if (mask >> k) & 1) % 7, mask.bit_count())
              for mask in range(1 << 5) if not (mask & (mask >> 1))]
    # Test non-linear coupling: Hamming weight sum == 0 mod 2 or mod 3!
    for mod_w in [2, 3]:
        cands2 = [(a[1], b[1]) for a in fib_L5 for b in fib_L5 if (a[2] + b[2]) % mod_w == 0]
        m2, _ = greedy_mis_subset(7, cands2, rng, trials=12)
        kleinian_rules.append({"rule": f"fib_L5_wt_mod{mod_w}", "d": 2, "pool": len(set(cands2)), "best_M": m2, "known_opt": 10})

    # (b) Kleinian norm-3D ball packing in C_7^2, C_7^3, C_7^4: greedy picking points with max pairwise Kleinian norm
    def kleinian_norm_greedy(d: int, min_norm: int) -> int:
        # Pack points in Z_7^d whose minimum-norm Kleinian difference satisfies sum |z_j|^2 >= min_norm
        # (For d=2,3 enumerate; for d=4 sample pool of 350 and greedy)
        norm_lut = [expected_min_norms[r] for r in range(7)]
        if d <= 3:
            pts_all = [tuple(int(c) for c in np.unravel_index(i, [7] * d)) for i in range(7 ** d)]
        else:
            idxs = rng.choice(7 ** d, size=350, replace=False)
            pts_all = [tuple(int(c) for c in np.unravel_index(int(i), [7] * d)) for i in idxs]
        chosen: list[tuple[int, ...]] = []
        for p_cand in pts_all:
            ok = True
            for q in chosen:
                conflict = True
                sq_nrm = 0
                for ax in range(d):
                    df = (p_cand[ax] - q[ax]) % 7
                    if df > 1 and df < 6:
                        conflict = False
                    sq_nrm += norm_lut[df]
                if conflict or sq_nrm < min_norm:
                    ok = False
                    break
            if ok:
                chosen.append(p_cand)
        assert check_is_cycle(7, chosen)
        return len(chosen)

    for d, known in [(2, 10), (3, 33), (4, 108)]:
        for mn in [3, 4, 5, 6]:
            if d == 4 and mn > 6:
                continue
            m_k = kleinian_norm_greedy(d, mn)
            kleinian_rules.append({"rule": f"kleinian_norm_ge_{mn}", "d": d, "best_M": m_k, "known_opt": known})

    # (c) Base-omega digit-rule in C_7^3: pairs (m1, m2, m3) with m1^m2^m3 == 0 (XOR in base-omega binary!)
    # Check mask len 4 (81? no 16 values) with XOR==0 mod? Even better: 3-bit strings (8 elems -> 0..7)
    bit3 = [(m, sum(pow(4, k % 3, 7) for k in range(3) if (m >> k) & 1) % 7) for m in range(8)]
    cands3_xor = [(a[1], b[1], c[1]) for a in bit3 for b in bit3 for c in bit3 if (a[0] ^ b[0] ^ c[0]) == 0]
    m3_xor, _ = greedy_mis_subset(7, cands3_xor, rng, trials=12)
    kleinian_rules.append({"rule": "base_omega_3bit_xor0", "d": 3, "pool": len(set(cands3_xor)), "best_M": m3_xor, "known_opt": 33})

    # 3. Kleinian lift anatomy of real C_7 witnesses (I_3..I_367) vs Gaussian Z[i] lift of C_5
    c7_w = load_c7_witnesses()
    norm_lut7 = [expected_min_norms[r] for r in range(7)]
    # Gaussian Z[i] lift of Z_5: 0->0, +-1->1, +-2->2 (since 2 = (1+i)(1-i) has norm 2, Wait: 2+i = 0 mod (2+i), so 2 = -i has norm 1!
    # CHECK: in Z[i] / (2+i) = Z_5, i = -2 = 3 mod 5, so ALL 4 nonzero residues {+-1, +-2 = +-i} have norm 1!!)
    norm_lut5 = [0, 1, 1, 1, 1]

    def norm_anatomy(p: int, d: int, pts: list[tuple[int, ...]], lut: list[int]) -> dict[str, float]:
        M = len(pts)
        vals = []
        for i in range(M):
            pi = pts[i]
            for j in range(i + 1, M):
                pj = pts[j]
                vals.append(sum(lut[(pi[ax] - pj[ax]) % p] for ax in range(d)))
        arr = np.array(vals, dtype=float)
        unif_mean = d * float(np.mean(lut))
        return {
            "d": d,
            "M": M,
            "mean_norm_sq": float(arr.mean()),
            "unif_mean_norm_sq": unif_mean,
            "ratio_to_unif": float(arr.mean() / unif_mean),
            "min_norm_sq": int(arr.min()),
            "max_norm_sq": int(arr.max()),
            "mean_per_coord": float(arr.mean() / d),
        }

    i5_2: list[tuple[int, ...]] = [(x, (2 * x) % 5) for x in range(5)]
    i5_4_lin: list[tuple[int, ...]] = [(a, b, (2 * a) % 5, (2 * b) % 5) for a in range(5) for b in range(5)]
    i5_4_kf: list[tuple[int, ...]] = cs.c5_nonlinear_keyed_flat_4d()

    kleinian_anatomy = {
        name: norm_anatomy(7, d, pts, norm_lut7) for name, (d, pts) in c7_w.items()
    }
    gaussian_c5_anatomy = {
        "C5_2": norm_anatomy(5, 2, i5_2, norm_lut5),
        "C5_4_lin": norm_anatomy(5, 4, i5_4_lin, norm_lut5),
        "C5_4_kf": norm_anatomy(5, 4, i5_4_kf, norm_lut5),
    }

    # 4. 7-adic ultrametric Cantor-set T_inf & Frostman ball / Riesz s-energy law (Thm 127.2(b))
    dim_T_inf = math.log(3.0) / math.log(7.0)
    log7_vt7 = math.log(cs.VARTHETA_C7) / math.log(7.0)
    s_vals_7 = [0.3, 0.5, dim_T_inf, 0.6, log7_vt7]
    exact_alpha_7 = {0: 1, 1: 3, 2: 10, 3: 33}
    frostman_7 = {}
    for name, (d, pts) in c7_w.items():
        if d <= 4:
            perms = list(permutations(range(d)))
        else:
            # 20 deterministic permutations for d=5
            perms = [tuple(int(c) for c in rng.permutation(d)) for _ in range(20)]
        frostman_7[name] = frostman_and_riesz(7, d, pts, s_vals_7, perms, exact_alpha_7)

    # 5-adic Frostman controls
    exact_alpha_5 = {0: 1, 1: 2, 2: 5, 3: 10, 4: 25}
    frostman_5 = {
        "C5_2": frostman_and_riesz(5, 2, i5_2, [0.3, 0.5], list(permutations(range(2))), exact_alpha_5),
        "C5_4_lin": frostman_and_riesz(5, 4, i5_4_lin, [0.3, 0.5], list(permutations(range(4))), exact_alpha_5),
        "C5_4_kf": frostman_and_riesz(5, 4, i5_4_kf, [0.3, 0.5], list(permutations(range(4))), exact_alpha_5),
    }

    elapsed = time.perf_counter() - t0
    report = {
        "status": "PASS",
        "elapsed_sec": round(elapsed, 3),
        "kleinian_identities": {
            "omega_sq": [-2, 1],
            "norm_omega": 2,
            "norm_i_sqrt7": 7,
            "period3_law_512_checked": True,
            "min_norm_by_res": {str(r): {"norm_sq": v[0], "rep_1_omega": list(v[1])} for r, v in sorted(min_norm_by_res.items())},
        },
        "kleinian_nonlinear_rules": kleinian_rules,
        "kleinian_anatomy_c7": kleinian_anatomy,
        "gaussian_anatomy_c5": gaussian_c5_anatomy,
        "seven_adic_constants": {
            "dim_H_T_inf": dim_T_inf,
            "log7_vartheta_C7": log7_vt7,
            "log7_ocean": math.log(3.258858884021) / math.log(7.0),
            "sum_dim_ocean_plus_T": math.log(3.258858884021) / math.log(7.0) + dim_T_inf,
        },
        "frostman_7adic": frostman_7,
        "frostman_5adic_controls": frostman_5,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with OUT_JSON.open("w") as f:
        json.dump(report, f, indent=2, allow_nan=False)

    print(f"[Track 2 PASS] elapsed={elapsed:.2f}s")
    print(f"  Kleinian period-3 law (512/512 strings) & min norms {{0:0, +-1:1, +-3:2, +-2:4}} verified.")
    print("  Kleinian lift mean |z|^2 / d (unif=2.000): " + ", ".join(f"{k}:{v['mean_per_coord']:.3f}" for k, v in kleinian_anatomy.items()))
    print("  7-adic Frostman ball violations = 0 across all perms; I_367 prefix_counts=" + str(frostman_7["I_367"]["prefix_counts"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
