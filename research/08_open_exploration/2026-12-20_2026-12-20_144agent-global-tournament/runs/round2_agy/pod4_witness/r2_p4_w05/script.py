#!/usr/bin/env python3
"""Reproducible exact verification, C5-factorization audit, and HiGHS MILP
optimality proofs for d=8 record witness d8_stage21_12143.txt (M=12,143 in C_7^8).

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

HERE = Path(__file__).resolve().parent
TOURN = HERE.parents[3]
D8_PATH = TOURN / "runs/round1/pod4_witness/data/d8_stage21_12143.txt"
SEED_D5_PATH = TOURN / "runs/round1/pod4_witness/data/seed_d5_367.txt"


def load_coords(path: Path, dim: int) -> list[tuple[int, ...]]:
    pts: list[tuple[int, ...]] = []
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            vals = tuple(int(tok) for tok in s.split())
            if len(vals) != dim or not all(0 <= v < 7 for v in vals):
                raise ValueError(f"Bad row in {path}: {s!r}")
            pts.append(vals)
    return pts


def double_verify_d8(pts: list[tuple[int, ...]]) -> dict:
    arr = np.array(pts, dtype=np.int8)
    powers = 7 ** np.arange(7, -1, -1, dtype=np.int64)
    n_total = 7 ** 8

    # Method 1: 2^8-cube packing disjointness
    cube = np.zeros(n_total, dtype=np.uint8)
    offsets = np.array([[(mask >> b) & 1 for b in range(8)] for mask in range(256)], dtype=np.int8)
    for off in offsets:
        np.add.at(cube, ((arr + off) % 7) @ powers, 1)
    m1_max = int(cube.max())
    m1_coll = int((cube > 1).sum())
    m1_cov = int((cube > 0).sum())

    # Method 2: separable 1D cyclic dilation + unique-owner map for deg==1
    occ = np.zeros((7,) * 8, dtype=np.uint8)
    occ[tuple(arr.T)] = 1
    deg = occ.astype(np.uint16)
    nbr_sum = np.zeros((7,) * 8, dtype=np.uint32)
    nbr_sum[tuple(arr.T)] = np.arange(1, len(arr) + 1, dtype=np.uint32)
    for ax in range(8):
        deg = np.roll(deg, -1, axis=ax) + deg + np.roll(deg, 1, axis=ax)
        nbr_sum = np.roll(nbr_sum, -1, axis=ax) + nbr_sum + np.roll(nbr_sum, 1, axis=ax)

    d1 = np.argwhere((deg == 1) & (occ == 0))
    owners = nbr_sum[tuple(d1.T)] - 1
    by_owner: dict[int, list[tuple[int, ...]]] = defaultdict(list)
    for v, o in zip(d1, owners.tolist()):
        by_owner[int(o)].append(tuple(int(c) for c in v))

    def adj8(a: tuple[int, ...], b: tuple[int, ...]) -> bool:
        return all(min((a[t] - b[t]) % 7, (b[t] - a[t]) % 7) <= 1 for t in range(8))

    swap_1to2 = 0
    for vs in by_owner.values():
        for i in range(len(vs)):
            for j in range(i + 1, len(vs)):
                if not adj8(vs[i], vs[j]):
                    swap_1to2 += 1

    ok = (
        len(pts) == len(set(pts))
        and m1_max == 1
        and m1_coll == 0
        and int(deg[occ == 1].min()) == 1
        and int(deg[occ == 1].max()) == 1
    )
    return {
        "M": len(pts),
        "unique": len(set(pts)),
        "rate": float(len(pts) ** (1.0 / 8.0)),
        "exact_ok": ok,
        "method1_cube_packing": {
            "max_count": m1_max,
            "collisions": m1_coll,
            "covered": m1_cov,
            "total": n_total,
            "coverage_fraction": m1_cov / n_total,
        },
        "method2_separable_dilation": {
            "occ_min_deg": int(deg[occ == 1].min()),
            "occ_max_deg": int(deg[occ == 1].max()),
            "uncovered_deg0": int((deg == 0).sum()),
            "maximal": int((deg == 0).sum()) == 0,
            "deg1_noncode": len(d1),
            "deg2_noncode": int(((deg == 2) & (occ == 0)).sum()),
            "owners_ge2_priv": sum(1 for vs in by_owner.values() if len(vs) >= 2),
            "max_priv_per_owner": max(len(vs) for vs in by_owner.values()),
            "exact_1to2_swaps": swap_1to2,
        },
        "by_owner_priv": {int(k): len(v) for k, v in by_owner.items()},
    }


def verify_catalyst_file(path: Path) -> dict:
    pairs: list[tuple[int, int, int, int]] = []
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            a, u0, u1, u2 = (int(t) for t in s.split())
            pairs.append((a, u0, u1, u2))
    conflicts = 0
    for i in range(len(pairs)):
        a, u0, u1, u2 = pairs[i]
        for j in range(i + 1, len(pairs)):
            b, v0, v1, v2 = pairs[j]
            dc = min((a - b) % 5, (b - a) % 5)
            if dc == 1:
                continue
            if (
                min((u0 - v0) % 7, (v0 - u0) % 7) <= 1
                and min((u1 - v1) % 7, (v1 - u1) % 7) <= 1
                and min((u2 - v2) % 7, (v2 - u2) % 7) <= 1
            ):
                conflicts += 1
    counts = [sum(1 for a, *_ in pairs if a == k) for k in range(5)]
    return {
        "file": path.name,
        "size": len(pairs),
        "counts": counts,
        "conflicts": conflicts,
        "valid": conflicts == 0,
        "n0_plus_n3": counts[0] + counts[3],
        "n1_plus_n2_plus_n4": counts[1] + counts[2] + counts[4],
        "sym8_score_359_8": 359 * (counts[0] + counts[3]) + 8 * (counts[1] + counts[2] + counts[4]),
        "exact_w341_score": 341 * counts[0] + 26 * counts[1] + 8 * counts[2] + 359 * counts[3] + 8 * counts[4],
    }


def exact_all_deg_milp(W_fix: list[tuple[int, ...]], W_sw: list[tuple[int, ...]], w_s2: int, w_s4_loss: int) -> dict:
    pow7 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
    offs = np.array([[(k // (3 ** d)) % 3 - 1 for d in range(5)] for k in range(243)], dtype=np.int8)

    def occ_mat(W: list[tuple[int, ...]]) -> np.ndarray:
        pts = np.array(W, dtype=np.int8)
        m = np.zeros((16807, len(W)), dtype=np.float32)
        for i, p in enumerate(pts):
            m[((p[None, :] + offs) % 7) @ pow7, i] = 1.0
        return m

    A_sw = occ_mat(W_sw)
    A_fix = occ_mat(W_fix)
    sw_idx = np.array(W_sw, dtype=np.int32) @ pow7
    C = A_fix[sw_idx, :]
    B = A_sw @ C
    self_conf = np.sum(A_fix * B, axis=1)
    is_in_sw = np.zeros(16807, dtype=bool)
    is_in_sw[sw_idx] = True
    kept_v = np.where((~is_in_sw) & (self_conf == 0))[0]
    ny = len(kept_v)
    degs = sorted(np.sum(A_sw[kept_v], axis=1).astype(int).tolist())

    kept_coords = np.zeros((ny, 5), dtype=np.int8)
    t = kept_v.copy()
    for d in range(4, -1, -1):
        kept_coords[:, d] = t % 7
        t //= 7
    Bk = B[kept_v]
    Fk = A_fix[kept_v]
    cross = (Bk @ Fk.T) + (Fk @ Bk.T)
    y_pairs: list[tuple[int, int]] = []
    for j in range(ny):
        for k in range(j + 1, ny):
            d = np.abs(kept_coords[j] - kept_coords[k])
            if np.all(np.minimum(d, 7 - d) <= 1) or cross[j, k] > 0:
                y_pairs.append((j, k))
    used_x = np.where(np.sum(A_sw[kept_v], axis=0) > 0)[0]
    nx = len(used_x)
    rows = [(nx + j, ii) for j in range(ny) for ii, i in enumerate(used_x) if A_sw[kept_v[j], i] > 0]
    nvar = nx + ny
    A_sp = lil_matrix((len(rows) + len(y_pairs), nvar), dtype=np.float64)
    ub = np.zeros(len(rows) + len(y_pairs), dtype=np.float64)
    lb = np.full(len(rows) + len(y_pairs), -np.inf, dtype=np.float64)
    for r, (yj, xi) in enumerate(rows):
        A_sp[r, yj] = 1.0
        A_sp[r, xi] = -1.0
        ub[r] = 0.0
    for idx, (j, k) in enumerate(y_pairs):
        r = len(rows) + idx
        A_sp[r, nx + j] = 1.0
        A_sp[r, nx + k] = 1.0
        ub[r] = 1.0
    c = np.array([float(w_s4_loss)] * nx + [-float(w_s2)] * ny, dtype=np.float64)
    res = milp(c=c, integrality=np.ones(nvar), bounds=Bounds(0, 1), constraints=LinearConstraint(A_sp.tocsc(), lb, ub))
    if res.status != 0 or res.x is None:
        raise RuntimeError(f"MILP failed: status={res.status} msg={res.message}")
    obj = int(round(-res.fun))
    xv = np.rint(res.x[:nx]).astype(int)
    yv = np.rint(res.x[nx:]).astype(int)
    return {
        "status": int(res.status),
        "self_conflict_free_non_Wsw": ny,
        "deg_Wsw": degs,
        "opt_gain": obj,
        "implied_M": 12111 + obj,
        "size_S4": int(xv.sum()),
        "size_S2": int(yv.sum()),
    }


def main() -> int:
    pts = load_coords(D8_PATH, 8)
    dv = double_verify_d8(pts)
    by_owner_priv = dv.pop("by_owner_priv")

    # C5 factorization audit
    by3: dict[tuple[int, ...], set[tuple[int, ...]]] = defaultdict(set)
    for p in pts:
        by3[p[:3]].add(p[3:])
    distinct: dict[frozenset[tuple[int, ...]], int] = {}
    label_of: dict[tuple[int, ...], int] = {}
    for k, fs in sorted(by3.items()):
        fz = frozenset(fs)
        if fz not in distinct:
            distinct[fz] = len(distinct)
        label_of[k] = distinct[fz]
    inv = {v: sorted(k) for k, v in distinct.items()}
    S0, S1, S2, S3, S4 = inv[1], inv[0], inv[3], inv[2], inv[4]
    WA = sorted(set(S0) | set(S1))
    WB = sorted(set(S3) | set(S4))
    WC = sorted(set(S3) | set(S2))
    names = {0: "S1_26", 1: "S0_341", 2: "S3_359", 3: "S2_8", 4: "S4_8", 5: "S3uS4_367"}
    priv_by_state: Counter[str] = Counter()
    for owner_idx, cnt in by_owner_priv.items():
        priv_by_state[names[label_of[pts[owner_idx][:3]]]] += cnt

    # Exact MILPs
    milp_wa_fix = exact_all_deg_milp(WA, WB, w_s2=10, w_s4_loss=6)
    milp_wa_fix_alt_cat = exact_all_deg_milp(WA, WB, w_s2=13, w_s4_loss=9)
    milp_wb_fix = exact_all_deg_milp(WB, WA, w_s2=10, w_s4_loss=6)

    # Check |N[S4] cap N[S2]|
    def nbr_mask5(S: list[tuple[int, ...]]) -> np.ndarray:
        occ = np.zeros((7,) * 5, dtype=np.uint8)
        for p in S:
            occ[p] = 1
        d = occ.copy()
        for ax in range(5):
            d = (np.roll(d, -1, axis=ax) + d + np.roll(d, 1, axis=ax)).astype(np.uint8)
        return d > 0

    B_mask = nbr_mask5(S4) & nbr_mask5(S2)
    wa_occ = np.zeros((7,) * 5, dtype=np.uint8)
    for p in WA:
        wa_occ[p] = 1
    assert int((wa_occ & B_mask).sum()) == 0

    # Verify saved catalyst files
    cats = []
    for cname in ("best_catalyst.txt", "cat_sym8.txt"):
        p = HERE / cname
        if p.exists():
            cats.append(verify_catalyst_file(p))

    out = {
        "agent": "r2_p4_w05",
        "baseline_verification": dv,
        "c5_factorization": {
            "num_3d_prefixes": len(by3),
            "num_active_pairs": 70,
            "state_sizes": {"S0": len(S0), "S1": len(S1), "S2": len(S2), "S3": len(S3), "S4": len(S4)},
            "state_counts_cat_5_5_10_28_22": [5, 5, 10, 28, 22],
            "WA_size": len(WA),
            "WB_size": len(WB),
            "WC_size": len(WC),
            "WA_cap_WB": len(set(WA) & set(WB)),
            "WB_cap_WC": len(set(WB) & set(WC)),
            "forbidden_N_S4_cap_N_S2_size": int(B_mask.sum()),
            "WA_hits_forbidden": int((wa_occ & B_mask).sum()),
            "priv_deg1_by_owner_state": dict(priv_by_state),
        },
        "exact_all_16807_milps": {
            "WA_fix_WB_sw_cat_5_5_10_28_22": milp_wa_fix,
            "WA_fix_WB_sw_cat_6_6_13_27_18": milp_wa_fix_alt_cat,
            "WB_fix_WA_sw_cat_5_5_10_28_22": milp_wb_fix,
        },
        "verified_new_catalysts": cats,
        "prior_campaign_cpp_results_summary": {
            "exact_2to3_scan_d8": {"deg2_noncode": 41279, "unique_pairs": 32793, "max_nc": 10, "skipped_gt64": 0, "wins": 0},
            "direct_d8_lns": {"outer_iters": 40000, "plateau_moves": 24021, "big_accepts": 12105, "best_M": 12143},
            "core_residual_5470v_168260e": {
                "core_size": 11757,
                "shell_size": 386,
                "warm_2x2.5M_best": 386,
                "rand_2x2.5M_best": [380, 384],
            },
            "wa_wb_1swap_pair_scan_milp": {"swA": 10, "swB": 7, "pairs_checked": 70, "best_M": 12143},
            "shell_slice_milps_20s_cap": {
                "rel_S1": {"free": 301, "comps": 39, "M": 12143},
                "rel_S2": {"free": 264, "comps": 21, "M": 12143},
                "rel_S4": {"free": 1640, "comps": 5, "M": 12143},
                "rel_S1_S2": {"free": 818, "comps": 1, "M": 12143},
                "rel_S2_S4": {"free": 3824, "comps": 5, "M": 12143},
                "rel_S1_S4": {"free": 2662, "comps": 1, "M": 12143},
            },
            "catalyst_sa_discoveries": {
                "unweighted_alpha_C5xC7_3_lb": 72,
                "sym8_359_8_8_359_8_best": {"score": 12159, "sz": 72, "counts": [17, 12, 11, 16, 16]},
                "alt_12143_catalyst": {"score": 12143, "sz": 70, "counts": [6, 6, 13, 27, 18]},
                "push_27_best": {"score": 12144, "sz": 71, "counts": [11, 10, 12, 22, 16]},
                "push_17_best": {"score": 12144, "sz": 70, "counts": [11, 10, 14, 22, 13]},
            },
        },
        "new_record_found": False,
        "best_verified_M": 12143,
    }
    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
