#!/usr/bin/env python3
"""Move 8a (S1): Matrix-free d=2..6 (I_10, I_33, I_108, I_367, I_1120) S_lt1
defect-gas extensiveness & L_n(s) + g_n(s) = ln(vartheta) - (1/n)ln|I_n| audit.

Strictly single-threaded, sequential, zero multiprocessing,
ZERO dense matrices > 343 x 343 (100% pure Kronecker matvec + 3^d sparse-column FW),
< 30 MB RAM.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[2]
OUT_PATH = HERE / "move8a_results.json"

ORBITS_C7_3 = REPO_ROOT / "search/upper/c7_cube_33_orbits.txt"
I108_A_PATH = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt"
I108_B_PATH = REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"
I367_SEED_PATH = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt"
I367_POOL_PATH = REPO_ROOT / "research/02_discovery_stages/stage20/engines/c2_highport_367_pool.json"
I1120_PATH = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d6_M1120.json"

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
R_060 = 0.60 / U1_C7
RATIOS = [1.04, R_060, 1.12]


def build_W1(s: float) -> np.ndarray:
    W = np.eye(7, dtype=np.float64)
    for i in range(7):
        W[i, (i + 1) % 7] = s
        W[i, (i - 1) % 7] = s
    return W


def kron_mv(x: np.ndarray, W1: np.ndarray, d: int) -> np.ndarray:
    y = x.reshape((7,) * d)
    for ax in range(d):
        y = np.tensordot(W1, y, axes=([1], [ax]))
        y = np.moveaxis(y, 0, ax)
    return y.reshape(-1)


def precompute_offsets(d: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    off = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int64)
    hw = np.count_nonzero(off, axis=1).astype(np.int64)
    pow7 = np.array([7 ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    return off, hw, pow7


def decode_idx(idx: int, d: int) -> np.ndarray:
    c = np.empty(d, dtype=np.int64)
    for j in range(d - 1, -1, -1):
        c[j] = idx % 7
        idx //= 7
    return c


def decode_many(indices: np.ndarray, d: int) -> np.ndarray:
    out = np.empty((len(indices), d), dtype=np.int64)
    rem = indices.copy()
    for j in range(d - 1, -1, -1):
        out[:, j] = rem % 7
        rem //= 7
    return out


def verify_is_kron(vs: list[int], d: int) -> np.ndarray:
    """Verify exact 0-conflict independence and return exterior closed-deg vector."""
    N = 7 ** d
    assert len(set(vs)) == len(vs), f"duplicate vertices in d={d} witness"
    ind = np.zeros(N, dtype=np.float64)
    ind[vs] = 1.0
    deg_closed = np.rint(kron_mv(ind, build_W1(1.0), d)).astype(np.int64)
    assert np.all(deg_closed[vs] == 1), f"conflict detected in d={d} witness!"
    return deg_closed


def find_i10_c7_2() -> list[int]:
    rows, cols = [], []
    k = 0
    for a in range(7):
        for b in range(7):
            for da in (0, 1):
                for db in (0, 1):
                    v = ((a + da) % 7) * 7 + ((b + db) % 7)
                    rows.append(k)
                    cols.append(v)
            k += 1
    A = csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(k, 49))
    res = milp(
        c=-np.ones(49),
        integrality=np.ones(49, dtype=int),
        bounds=Bounds(np.zeros(49), np.ones(49)),
        constraints=LinearConstraint(A, -np.inf, np.ones(k)),
        options={"presolve": True},
    )
    assert res.status == 0 and res.x is not None
    vs = np.flatnonzero(res.x > 0.5).tolist()
    assert len(vs) == 10
    verify_is_kron(vs, 2)
    return vs


def load_c7_3_orbits(targets: tuple[int, ...]) -> dict[int, list[int]]:
    out: dict[int, list[int]] = {}
    with ORBITS_C7_3.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            oid = int(parts[0])
            if oid not in targets:
                continue
            slices = [int(parts[3 + z], 16) for z in range(7)]
            vs = []
            for x in range(7):
                m = slices[x]
                for i in range(49):
                    if (m >> i) & 1:
                        vs.append(x * 49 + i)
            assert len(vs) == 33
            verify_is_kron(vs, 3)
            out[oid] = vs
    assert set(out.keys()) == set(targets)
    return out


def tuples_to_indices(pts: list[list[int]] | list[tuple[int, ...]], d: int) -> list[int]:
    pow7 = [7 ** (d - 1 - j) for j in range(d)]
    return [sum(int(c) * p for c, p in zip(pt, pow7)) for pt in pts]


def load_txt_witness(path: Path, d: int) -> list[int]:
    pts = []
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line:
                pts.append([int(x) for x in line.split()])
    vs = tuples_to_indices(pts, d)
    verify_is_kron(vs, d)
    return vs


def compute_lambda_mf(
    p: np.ndarray,
    d: int,
    s: float,
    m: float,
    off: np.ndarray,
    hw: np.ndarray,
    pow7: np.ndarray,
) -> float:
    act = np.flatnonzero(p > 1e-13)
    p_act = p[act]
    c_act = decode_many(act, d)
    total_w = 0.0
    total_ea = 0.0
    for k in range(len(off)):
        hd = int(hw[k])
        uw = s ** hd
        yi = ((c_act + off[k]) % 7) @ pow7
        ws = float(np.dot(p_act, p[yi]) * uw)
        total_w += ws
        total_ea += ws * hd
    assert abs(total_w - m) < 1e-8, f"Lambda m mismatch: {total_w} vs {m}"
    return (total_ea / total_w) / d


def pairwise_fw_mf(
    p0: np.ndarray,
    d: int,
    s: float,
    W1: np.ndarray,
    off: np.ndarray,
    hw: np.ndarray,
    pow7: np.ndarray,
    dom: np.ndarray | None,
    max_iter: int,
    tol: float,
) -> dict:
    """100% matrix-free sparse-column pairwise Frank-Wolfe solver."""
    col_w = s ** hw
    p = np.maximum(0.0, p0.copy())
    p /= p.sum()
    Wp = kron_mv(p, W1, d)

    dom_mode = dom is not None
    n_iter = 0
    converged = False
    for it in range(1, max_iter + 1):
        n_iter = it
        if dom_mode:
            assert dom is not None
            p_sub = p[dom]
            W_sub = Wp[dom]
            act_sub = p_sub > 1e-13
            i_min_loc = int(np.argmin(W_sub))
            i_max_loc = int(np.argmax(np.where(act_sub, W_sub, -np.inf)))
            i_min = int(dom[i_min_loc])
            i_max = int(dom[i_max_loc])
        else:
            act = p > 1e-13
            i_min = int(np.argmin(Wp))
            i_max = int(np.argmax(np.where(act, Wp, -np.inf)))

        gap = float(Wp[i_max] - Wp[i_min])
        if gap < tol:
            converged = True
            break

        c_min = decode_idx(i_min, d)
        c_max = decode_idx(i_max, d)
        diff = np.abs(c_min - c_max)
        cdist = np.minimum(diff, 7 - diff)
        if int(cdist.max()) <= 1:
            hd = int(np.count_nonzero(cdist))
            w_ij = s ** hd
        else:
            w_ij = 0.0
        denom = 2.0 - 2.0 * w_ij
        pmax = float(p[i_max])
        t = min(pmax, gap / denom) if denom > 1e-16 else pmax
        if t <= 1e-15:
            break

        p[i_min] += t
        p[i_max] -= t
        if p[i_max] < 1e-15:
            p[i_max] = 0.0

        nbr_min = ((c_min + off) % 7) @ pow7
        nbr_max = ((c_max + off) % 7) @ pow7
        Wp[nbr_min] += t * col_w
        Wp[nbr_max] -= t * col_w

        if it % 2000 == 0:
            p /= p.sum()
            Wp = kron_mv(p, W1, d)

    p /= p.sum()
    Wp = kron_mv(p, W1, d)
    m = float(np.dot(p, Wp))
    act_full = p > 1e-13
    kkt_full = float(Wp[act_full].max() - Wp.min())
    if dom_mode:
        assert dom is not None
        kkt_dom = float(Wp[act_full].max() - Wp[dom].min())
    else:
        kkt_dom = kkt_full
    return {
        "p": p,
        "m": m,
        "n_iter": n_iter,
        "converged": converged,
        "kkt_dom": kkt_dom,
        "kkt_full": kkt_full,
        "supp_size": int(np.sum(p > 1e-8)),
        "supp_nz": int(np.sum(p > 1e-14)),
    }


def summarize_solution(
    sol: dict,
    vs: list[int],
    d: int,
    s: float,
    off: np.ndarray,
    hw: np.ndarray,
    pow7: np.ndarray,
) -> dict:
    p = sol["p"]
    m = sol["m"]
    alpha = len(vs)
    delta_tot = math.log(VT_C7) - math.log(alpha) / d
    n_g_n = math.log(1.0 / (alpha * m))
    g_n = n_g_n / d
    L_n = math.log((VT_C7 ** d) * m) / d
    assert L_n >= -1e-12, f"negative L_n={L_n}"
    assert abs(L_n + g_n - delta_tot) < 1e-12, f"identity fail: {L_n}+{g_n}!={delta_tot}"
    lam = compute_lambda_mf(p, d, s, m, off, hw, pow7)

    supp_set = set(np.flatnonzero(p > 1e-8).tolist())
    vs_set = set(vs)
    cap_I = len(supp_set & vs_set)
    mass_I = float(p[vs].sum())
    nz = np.flatnonzero(p > 1e-14)
    weights = [float(x) for x in p[nz]]
    assert abs(sum(weights) - 1.0) < 1e-10, f"sparse weight sum drift: {sum(weights)}"

    return {
        "m": m,
        "delta_tot": delta_tot,
        "g_n": g_n,
        "n_g_n": n_g_n,
        "L_n": L_n,
        "Lambda_n": lam,
        "supp_size": sol["supp_size"],
        "supp_nz": len(nz),
        "cap_I": cap_I,
        "vac_I": alpha - cap_I,
        "defects": len(supp_set - vs_set),
        "mass_I": mass_I,
        "kkt_dom": sol["kkt_dom"],
        "kkt_full": sol["kkt_full"],
        "n_iter": sol["n_iter"],
        "converged": sol["converged"],
        "sparse_p": {
            "indices": [int(i) for i in nz],
            "weights": weights,
        },
    }


def fw_params_for_d(d: int) -> tuple[int, float]:
    if d <= 4:
        return 25000, 1e-9
    if d == 5:
        return 25000, 1e-8
    return 15000, 1e-7


def scan_i367_pool() -> tuple[dict, tuple[int, list[int]], tuple[int, list[int]]]:
    with I367_POOL_PATH.open("r", encoding="utf-8") as f:
        crystals = json.load(f)["crystals"]
    assert len(crystals) == 126
    W1_1 = build_W1(1.0)
    W1_060 = build_W1(0.60)

    deg1s, deg2s, slt1s, minhs = [], [], [], []
    min_pick: tuple[tuple[int, float, int], list[int]] | None = None
    max_pick: tuple[tuple[int, float, int], list[int]] | None = None
    N = 7 ** 5
    for idx, c in enumerate(crystals):
        vs = [int(v) for v in c["verts"]]
        assert len(vs) == 367 and len(set(vs)) == 367
        ind = np.zeros(N, dtype=np.float64)
        ind[vs] = 1.0
        deg_c = np.rint(kron_mv(ind, W1_1, 5)).astype(np.int64)
        assert np.all(deg_c[vs] == 1), f"pool crystal {idx} has conflict"
        mask = np.ones(N, dtype=bool)
        mask[vs] = False
        degs_out = deg_c[mask]
        d1 = int(np.sum(degs_out == 1))
        d2 = int(np.sum(degs_out == 2))
        h_out = kron_mv(ind, W1_060, 5)[mask]
        n_lt1 = int(np.sum(h_out < 1.0 - 1e-12))
        min_h = float(h_out.min())
        deg1s.append(d1)
        deg2s.append(d2)
        slt1s.append(n_lt1)
        minhs.append(min_h)

        # min_deg1: lowest deg1, tie-break highest min_h, lowest idx
        k_min = (d1, -min_h, idx)
        if min_pick is None or k_min < min_pick[0]:
            min_pick = (k_min, vs)
        # max_deg1: highest deg1, tie-break lowest min_h, lowest idx
        k_max = (-d1, min_h, idx)
        if max_pick is None or k_max < max_pick[0]:
            max_pick = (k_max, vs)

    assert min_pick is not None and max_pick is not None
    min_idx = min_pick[0][2]
    max_idx = max_pick[0][2]
    summary = {
        "n_crystals": len(crystals),
        "deg1": {"min": int(min(deg1s)), "median": float(np.median(deg1s)), "max": int(max(deg1s)), "count_eq0": int(sum(1 for x in deg1s if x == 0))},
        "deg2": {"min": int(min(deg2s)), "median": float(np.median(deg2s)), "max": int(max(deg2s))},
        "S_lt1_060": {"min": int(min(slt1s)), "median": float(np.median(slt1s)), "max": int(max(slt1s))},
        "min_h_060": {"min": float(min(minhs)), "median": float(np.median(minhs)), "max": float(max(minhs))},
        "picked_min_deg1": {"pool_index": min_idx, "deg1": deg1s[min_idx], "deg2": deg2s[min_idx], "S_lt1_060": slt1s[min_idx], "min_h_060": minhs[min_idx]},
        "picked_max_deg1": {"pool_index": max_idx, "deg1": deg1s[max_idx], "deg2": deg2s[max_idx], "S_lt1_060": slt1s[max_idx], "min_h_060": minhs[max_idx]},
    }
    print(
        f"[I_367 126-pool] deg1 min/med/max={summary['deg1']['min']}/{summary['deg1']['median']}/{summary['deg1']['max']} "
        f"(eq0={summary['deg1']['count_eq0']}) | |S<1(0.60)|={summary['S_lt1_060']['min']}/{summary['S_lt1_060']['median']:.0f}/{summary['S_lt1_060']['max']} "
        f"| min_h={summary['min_h_060']['min']:.5f}/{summary['min_h_060']['median']:.5f}/{summary['min_h_060']['max']:.5f} "
        f"| picked min={min_idx}(d1={deg1s[min_idx]}) max={max_idx}(d1={deg1s[max_idx]})",
        flush=True,
    )
    return summary, (min_idx, min_pick[1]), (max_idx, max_pick[1])


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(202612238)

    # Load all witnesses
    i10 = find_i10_c7_2()
    orbs3 = load_c7_3_orbits((467, 928, 503))
    i108_a = load_txt_witness(I108_A_PATH, 4)
    with I108_B_PATH.open("r", encoding="utf-8") as f:
        i108_b = tuples_to_indices(json.load(f)["vertices"], 4)
    verify_is_kron(i108_b, 4)

    i367_seed = load_txt_witness(I367_SEED_PATH, 5)
    pool_summary, (min_pidx, i367_min), (max_pidx, i367_max) = scan_i367_pool()

    with I1120_PATH.open("r", encoding="utf-8") as f:
        i1120 = tuples_to_indices(json.load(f)["points"], 6)
    verify_is_kron(i1120, 6)

    witnesses = [
        {"name": "I_10", "d": 2, "vs": i10, "source": "exact MILP on C_7^2 49-square cliques", "pool_index": None},
        {"name": "I_33_orb467", "d": 3, "vs": orbs3[467], "source": "search/upper/c7_cube_33_orbits.txt (orb 467)", "pool_index": 467},
        {"name": "I_33_orb928", "d": 3, "vs": orbs3[928], "source": "search/upper/c7_cube_33_orbits.txt (orb 928)", "pool_index": 928},
        {"name": "I_33_orb503", "d": 3, "vs": orbs3[503], "source": "search/upper/c7_cube_33_orbits.txt (orb 503)", "pool_index": 503},
        {"name": "I_108_a", "d": 4, "vs": i108_a, "source": str(I108_A_PATH.relative_to(REPO_ROOT)), "pool_index": None},
        {"name": "I_108_b", "d": 4, "vs": i108_b, "source": str(I108_B_PATH.relative_to(REPO_ROOT)), "pool_index": None},
        {"name": "I_367_seed", "d": 5, "vs": i367_seed, "source": str(I367_SEED_PATH.relative_to(REPO_ROOT)), "pool_index": None},
        {"name": "I_367_min_deg1", "d": 5, "vs": i367_min, "source": str(I367_POOL_PATH.relative_to(REPO_ROOT)), "pool_index": min_pidx},
        {"name": "I_367_max_deg1", "d": 5, "vs": i367_max, "source": str(I367_POOL_PATH.relative_to(REPO_ROOT)), "pool_index": max_pidx},
        {"name": "I_1120", "d": 6, "vs": i1120, "source": str(I1120_PATH.relative_to(REPO_ROOT)), "pool_index": None},
    ]

    offsets_cache = {d: precompute_offsets(d) for d in (2, 3, 4, 5, 6)}
    results: dict[str, dict] = {}

    for w in witnesses:
        name = w["name"]
        d = w["d"]
        vs = w["vs"]
        N = 7 ** d
        off, hw, pow7 = offsets_cache[d]
        max_iter, tol = fw_params_for_d(d)
        alpha = len(vs)
        delta_tot = math.log(VT_C7) - math.log(alpha) / d

        deg_closed = verify_is_kron(vs, d)
        mask = np.ones(N, dtype=bool)
        mask[vs] = False
        degs_out = deg_closed[mask]
        d1 = int(np.sum(degs_out == 1))
        d2 = int(np.sum(degs_out == 2))
        d3 = int(np.sum(degs_out == 3))
        print(f"\n=== {name} (d={d}, |I|={alpha}, N={N}, delta_tot={delta_tot:.6f}, d1={d1}, d2={d2}, d3={d3}) ===", flush=True)

        ind = np.zeros(N, dtype=np.float64)
        ind[vs] = 1.0
        by_ratio = {}
        for r in RATIOS:
            s = r * U1_C7
            sk = f"{r:.6f}"
            W1 = build_W1(s)
            h_all = kron_mv(ind, W1, d)
            h_out = h_all[mask]
            out_idx = np.flatnonzero(mask)
            s_lt1 = out_idx[h_out < 1.0 - 1e-12]
            min_h = float(h_out.min())
            dom = np.concatenate([np.array(vs, dtype=np.int64), s_lt1])

            # 1-layer restricted FW from 2 seeds
            p_unif_I = ind / alpha
            seeds_1L = [p_unif_I]
            if len(s_lt1) > 0:
                p_mix = p_unif_I * 0.85
                p_mix[s_lt1] += 0.15 / len(s_lt1)
                seeds_1L.append(p_mix)
            best_1L = None
            for s0 in seeds_1L:
                cand = pairwise_fw_mf(s0, d, s, W1, off, hw, pow7, dom, max_iter=max_iter, tol=tol)
                if best_1L is None or cand["m"] < best_1L["m"]:
                    best_1L = cand
            assert best_1L is not None
            sum_1L = summarize_solution(best_1L, vs, d, s, off, hw, pow7)

            # Unconstrained full-7^d flow warm-started from best 1L
            unc = pairwise_fw_mf(best_1L["p"], d, s, W1, off, hw, pow7, None, max_iter=max_iter, tol=tol)
            sum_unc = summarize_solution(unc, vs, d, s, off, hw, pow7)

            entry = {
                "r": r,
                "s": s,
                "S_lt1_count": int(len(s_lt1)),
                "S_lt1_per_I": float(len(s_lt1) / alpha),
                "min_h": min_h,
                "one_layer": sum_1L,
                "unconstrained": sum_unc,
            }

            # Extra unconstrained non-I multi-start on I_108_a (check if bulk detaches from I_108!)
            if name == "I_108_a":
                extra_seeds = [np.full(N, 1.0 / N)]
                for _ in range(3):
                    extra_seeds.append(rng.dirichlet(np.full(N, 0.4)))
                best_ext = None
                for es in extra_seeds:
                    cand = pairwise_fw_mf(es, d, s, W1, off, hw, pow7, None, max_iter=max_iter, tol=tol)
                    if best_ext is None or cand["m"] < best_ext["m"]:
                        best_ext = cand
                assert best_ext is not None
                sum_ext = summarize_solution(best_ext, vs, d, s, off, hw, pow7)
                entry["extra_unconstrained_multistart"] = sum_ext
                print(
                    f"  r={r:.4f} s={s:.5f} |S<1|={len(s_lt1):5d} ({len(s_lt1)/alpha:5.2f}x) min_h={min_h:.5f} "
                    f"| 1L: m={sum_1L['m']:.7f} g={sum_1L['g_n']:.5f} ng={sum_1L['n_g_n']:.5f} L={sum_1L['L_n']:.5f} supp={sum_1L['supp_size']} kkt_f={sum_1L['kkt_full']:.2e} "
                    f"| unc: m={sum_unc['m']:.7f} supp={sum_unc['supp_size']} kkt={sum_unc['kkt_full']:.2e} "
                    f"| ext: m={sum_ext['m']:.7f} capI={sum_ext['cap_I']} supp={sum_ext['supp_size']} kkt={sum_ext['kkt_full']:.2e}",
                    flush=True,
                )
            else:
                print(
                    f"  r={r:.4f} s={s:.5f} |S<1|={len(s_lt1):5d} ({len(s_lt1)/alpha:5.2f}x) min_h={min_h:.5f} "
                    f"| 1L: m={sum_1L['m']:.7f} g={sum_1L['g_n']:.5f} ng={sum_1L['n_g_n']:.5f} L={sum_1L['L_n']:.5f} Lam={sum_1L['Lambda_n']:.4f} supp={sum_1L['supp_size']} mI={sum_1L['mass_I']:.3f} kkt_d={sum_1L['kkt_dom']:.2e} kkt_f={sum_1L['kkt_full']:.2e} "
                    f"| unc: m={sum_unc['m']:.7f} ng={sum_unc['n_g_n']:.5f} L={sum_unc['L_n']:.5f} supp={sum_unc['supp_size']} kkt={sum_unc['kkt_full']:.2e}",
                    flush=True,
                )
            by_ratio[sk] = entry

        results[name] = {
            "d": d,
            "alpha": alpha,
            "N": N,
            "delta_tot": delta_tot,
            "source": w["source"],
            "pool_index": w["pool_index"],
            "deg1": d1,
            "deg2": d2,
            "deg3": d3,
            "by_ratio": by_ratio,
        }

    # Build concise scaling summary at s=0.60 (R_060)
    rk060 = f"{R_060:.6f}"
    scaling_060 = []
    for name in [w["name"] for w in witnesses]:
        rec = results[name]
        rr = rec["by_ratio"][rk060]
        ol = rr["one_layer"]
        un = rr["unconstrained"]
        scaling_060.append({
            "name": name,
            "d": rec["d"],
            "alpha": rec["alpha"],
            "delta_tot": rec["delta_tot"],
            "deg1": rec["deg1"],
            "S_lt1_per_I": rr["S_lt1_per_I"],
            "1L_m": ol["m"],
            "1L_g_n": ol["g_n"],
            "1L_n_g_n": ol["n_g_n"],
            "1L_L_n": ol["L_n"],
            "1L_Lam_n": ol["Lambda_n"],
            "1L_supp": ol["supp_size"],
            "1L_mass_I": ol["mass_I"],
            "unc_m": un["m"],
            "unc_g_n": un["g_n"],
            "unc_n_g_n": un["n_g_n"],
            "unc_L_n": un["L_n"],
            "unc_Lam_n": un["Lambda_n"],
            "unc_supp": un["supp_size"],
        })

    elapsed = time.perf_counter() - t0
    payload = {
        "meta": {
            "move": "move8a",
            "elapsed_sec": elapsed,
            "U1_C7": U1_C7,
            "VT_C7": VT_C7,
            "R_060": R_060,
            "ratios": RATIOS,
        },
        "I_367_pool_summary": pool_summary,
        "witnesses": results,
        "scaling_060": scaling_060,
    }
    OUT_PATH.write_text(json.dumps(payload, allow_nan=False, separators=(",", ":")), encoding="utf-8")
    size_kb = OUT_PATH.stat().st_size / 1024.0
    print(f"\n[DONE] Saved {OUT_PATH} ({size_kb:.1f} KB) in {elapsed:.2f} s", flush=True)


if __name__ == "__main__":
    main()
