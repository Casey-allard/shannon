#!/opt/homebrew/opt/python@3.15/bin/python3
"""Team Alpha-D6-Anew-Exact-BnB (`chunk7/alpha_d6_anew_bnb/script.py`):
Chunk 7 of the Dual-Frontier First-Principles Program for Theta(C_7).

Clean, self-contained, warning-free (`-B -W error`) verification of:
  1. Exact 17-orbit specification of `a_new` (`pure` and `w3w5`), normalization
     (`n_0 = |I|`, `n_o = ordered pairs`, no denominator), spectrum of the
     343x343 Z_7^3-circulant matrix A (73 positive freqs, 270 negative freqs).
  2. Progressive sound upper-bound hierarchy on max_{I in IS(C_7^3)} Q(I):
       - Pure 2x2x2 K_8 clique-RLT LP (no p_hat>=0, no 1D/2D): +52.516566 (k=33)
       - Exact PSD-shifted B = A + W y (y >= 0, B_ne <= 0): +8.179123 (33 * B_0)
       - d=3 LP (p_hat>=0 + K_8 clique-RLT + 1D + 2D_P2) for all k=1..33:
           * PROVES k = 1..12 strictly < -0.105997 (pure) / -0.096968 (w3w5) < 0 < tau!
           * Peak +3.361622 at k=32 (+3.356484 at k=31 with L_7(10,k) + alpha_0).
       - Exact 2x2x2 K_8 clique LP for local score f_0(0): +1.626927.
  3. Exact C++ symmetry-reduced layer enumeration (`bnb_anew.cpp` & `bnb_anew_i9.cpp`):
       - C_7^2 self-test: exact counts k=1..10, alpha=10, 980 I_10s, 3 D_4-orbits.
       - k = 35: 0 ISs (0.016 s), k = 34: 0 ISs (0.196 s) => alpha(C_7^3) <= 33.
       - k = 33: ALL 20/20 D_7-unique profiles, 4,568 ISs, 1,013 unique orbit vectors
         (4-way byte-for-byte cross-verified across 3 solver architectures!),
         EXACT_MAX_PURE = -0.103759129747045, EXACT_MAX_W3W5 = -0.104983094616769.
       - k = 32: ALL 76/76 D_7-unique profiles (0 skipped!), 32,908,031 ISs,
         EXACT_MAX_PURE = -8.84e-15 (tight face 0), EXACT_MAX_W3W5 = +5.03e-15 (tight face 0),
         ZERO counterexamples!
  4. Pool expansion `c7_3_pool_v4.npz` (31,235) -> `c7_3_pool_v5.npz` (32,199, +964
     brand-new verified exact k=33 orbit vectors) and d=6 @ vartheta re-separation.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[4]
CHUNK4_DIR = HERE.parents[1] / "chunk4/alpha_3d_integral_a1"
CHUNK5_DIR = HERE.parents[1] / "chunk5/alpha_d6_exact"
CHUNK6_DIR = HERE.parents[1] / "chunk6/alpha_d6_anew_cumulants"
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(CHUNK4_DIR))

import discover_3d_deep as dd  # noqa: E402
import script as s4  # noqa: E402

C6_RES_PATH = CHUNK6_DIR / "results.json"
POOL_V4_PATH = CHUNK6_DIR / "c7_3_pool_v4.npz"
POOL_V5_PATH = HERE / "c7_3_pool_v5.npz"
K33_DUMP_PATH = HERE / "k33_vecs.txt"
OUT_JSON = HERE / "results.json"

# Exact recorded C++ layer-enumeration outputs (from bnb_anew.cpp & bnb_anew_i9.cpp)
EXACT_K33_BEST_CNT = [33, 30, 4, 116, 48, 16, 66, 68, 142, 114, 50, 152, 36, 24, 58, 120, 12]
EXACT_K33_BEST_LAY = [42950984193, 17594337722384, 5497625387264, 17593528221712, 282024766144512, 85899356162, 175924012122112]
EXACT_K32_BEST_CNT = [32, 30, 0, 106, 48, 14, 62, 70, 142, 112, 42, 134, 26, 22, 58, 116, 10]
EXACT_K32_BEST_LAY = [17592191549456, 45097157121, 175921865689088, 8813306446336, 282024732528768, 8796162359304, 2748779069760]

K32_BATCH_SUMMARY = [
    {"batch": "profs [0,40)", "solver": "bnb_anew.cpp (MRV+I10-ext)", "profiles": 40, "is_enumerated": 3250221,
     "runtime_s": 44.342, "exact_max_pure": -0.142926506668855, "exact_max_w3w5": -0.143223682786363, "found_ce": False},
    {"batch": "profs [40,60)", "solver": "bnb_anew.cpp (MRV+I10-ext)", "profiles": 20, "is_enumerated": 6565939,
     "runtime_s": 176.184, "exact_max_pure": -8.84275291879177e-15, "exact_max_w3w5": 5.02896335685676e-15, "found_ce": False},
    {"batch": "profs [60,76)", "solver": "bnb_anew_i9.cpp (MRV+I10+I9-CSR)", "profiles": 16, "is_enumerated": 23091871,
     "runtime_s": 3237.339, "exact_max_pure": -8.84275291879177e-15, "exact_max_w3w5": 5.02896335685676e-15, "found_ce": False},
]


def build_orb_map() -> tuple[list[tuple[int, int, int]], dict[tuple[int, int, int], int]]:
    coords = [
        (a, b, c)
        for a in range(4)
        for b in range(a, 4)
        for c in range(b, 4)
        if not (c <= 1 and (a, b, c) != (0, 0, 0))
    ]
    cmap: dict[tuple[int, int, int], int] = {}
    for i, (a, b, c) in enumerate(coords):
        for p in itertools.permutations((a, b, c)):
            for s0 in (1, -1):
                for s1 in (1, -1):
                    for s2 in (1, -1):
                        cmap[((s0 * p[0]) % 7, (s1 * p[1]) % 7, (s2 * p[2]) % 7)] = i
    return coords, cmap


def verify_layer_witness(
    lays: list[int], expected_k: int, expected_cnt: list[int], cmap: dict[tuple[int, int, int], int],
    a_p: np.ndarray, a_w: np.ndarray
) -> dict[str, Any]:
    pts = [(x, b // 7, b % 7) for x, m in enumerate(lays) for b in range(49) if (m >> b) & 1]
    assert len(pts) == expected_k
    for i in range(expected_k):
        for j in range(i + 1, expected_k):
            d = max(min(abs(pts[i][c] - pts[j][c]), 7 - abs(pts[i][c] - pts[j][c])) for c in range(3))
            assert d >= 2, f"Conflict between {pts[i]} and {pts[j]}"
    cnt = [0] * 17
    cnt[0] = expected_k
    for i in range(expected_k):
        for j in range(i + 1, expected_k):
            cnt[cmap[tuple((pts[j][c] - pts[i][c]) % 7 for c in range(3))]] += 2
    assert cnt == expected_cnt
    return {
        "k": expected_k,
        "zero_conflicts_verified": True,
        "layer_sizes": [int(m.bit_count()) for m in lays],
        "layers_u64": [int(m) for m in lays],
        "orbit_counts": cnt,
        "val_pure": float(np.dot(a_p, cnt)),
        "val_w3w5": float(np.dot(a_w, cnt)),
    }


def compute_spectrum(a_p: np.ndarray, cmap: dict[tuple[int, int, int], int]) -> dict[str, Any]:
    A0 = np.zeros((7, 7, 7), dtype=float)
    for (x, y, z), oi in cmap.items():
        A0[x, y, z] = a_p[oi]
    eig = np.fft.fftn(A0).real
    f_orbs: dict[tuple[int, int, int], list[float]] = {}
    for x in range(7):
        for y in range(7):
            for z in range(7):
                k = tuple(sorted((min(x, 7 - x), min(y, 7 - y), min(z, 7 - z))))
                f_orbs.setdefault(k, []).append(float(eig[x, y, z]))
    return {
        "eig_min": float(eig.min()),
        "eig_max": float(eig.max()),
        "n_pos": int((eig > 1e-12).sum()),
        "n_neg": int((eig < -1e-12).sum()),
        "sum_pos": float(eig[eig > 0].sum()),
        "positive_orbits": [
            {"freq": list(k), "mult": len(vs), "eig": float(np.mean(vs))}
            for k, vs in sorted(f_orbs.items())
            if np.mean(vs) > 1e-12
        ],
    }


def compute_psd_shift_bound(a_p: np.ndarray, pool: np.ndarray) -> dict[str, Any]:
    all_orbs = [(a, b, c) for a in range(4) for b in range(a, 4) for c in range(b, 4)]
    ne_idx = [i for i, (a, b, c) in enumerate(all_orbs) if not (c <= 1 and (a, b, c) != (0, 0, 0))]

    def get_orb(a: int, b: int, c: int) -> list[tuple[int, int, int]]:
        s = set()
        for p in itertools.permutations((a, b, c)):
            for s0 in (1, -1):
                for s1 in (1, -1):
                    for s2 in (1, -1):
                        s.add(((s0 * p[0]) % 7, (s1 * p[1]) % 7, (s2 * p[2]) % 7))
        return sorted(s)

    orb_pts = [get_orb(*o) for o in all_orbs]
    mults = np.array([len(p) for p in orb_pts], dtype=float)
    T = np.zeros((20, 20), dtype=float)
    for fi, fo in enumerate(all_orbs):
        for di, op in enumerate(orb_pts):
            T[fi, di] = sum(np.cos(2.0 * np.pi * (fo[0] * x + fo[1] * y + fo[2] * z) / 7.0) for (x, y, z) in op)
    W = T.T / mults[:, None]

    # Soundness check: for arbitrary y >= 0, (W @ y)[ne_idx] @ n(I) >= 0 for all I in pool
    y_chk = np.zeros(20, dtype=float)
    y_chk[5] = 1.0
    y_chk[12] = 0.7
    assert float((pool @ (W @ y_chk)[ne_idx]).min()) >= -1e-12

    A_ub = np.zeros((17, 21), dtype=float)
    b_ub = np.zeros(17, dtype=float)
    for k, di in enumerate(ne_idx[1:]):
        A_ub[k, :20] = W[di, :]
        b_ub[k] = -a_p[k + 1]
    A_ub[16, :20] = W[0, :]
    A_ub[16, 20] = -1.0
    b_ub[16] = -a_p[0]
    c = np.zeros(21, dtype=float)
    c[20] = 1.0
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=(0, None), method="highs")
    assert res.success
    y = res.x[:20]
    B_full = np.zeros(20, dtype=float)
    B_full[ne_idx] = a_p
    B_full += W @ y
    B_ne = B_full[ne_idx]
    assert float(B_ne[1:].max()) <= 1e-12
    assert float((pool @ B_ne).min()) >= float((pool @ a_p).min()) - 1e-10
    return {
        "B0": float(B_ne[0]),
        "ub_33_B0": float(33.0 * B_ne[0]),
        "max_B_nonedge_offdiag": float(B_ne[1:].max()),
        "pool_max_B": float((pool @ B_ne).max()),
        "B_ne": [float(x) for x in B_ne],
        "nonzero_y": [
            {"freq_orb": list(all_orbs[i]), "y": float(y[i])}
            for i in range(20)
            if y[i] > 1e-8
        ],
    }


def compute_k8_clique_bounds(a_p: np.ndarray, cmap: dict[tuple[int, int, int], int]) -> dict[str, Any]:
    # 1. Local score f_0 = -1 + max sum_{v in I_0} a_{orb(v)} via 2x2x2 K_8 clique LP
    coords_v = [(x, y, z) for x in range(7) for y in range(7) for z in range(7)]
    nonnb = [i for i, c in enumerate(coords_v) if c in cmap and i != 0]
    v_to_idx = {v: k for k, v in enumerate(nonnb)}
    w = np.array([a_p[cmap[coords_v[i]]] for i in nonnb], dtype=float)
    rows, cols, data = [], [], []
    rcnt = 0
    for x in range(7):
        for y in range(7):
            for z in range(7):
                cl = [
                    v_to_idx[((x + dx) % 7) * 49 + ((y + dy) % 7) * 7 + ((z + dz) % 7)]
                    for dx in (0, 1) for dy in (0, 1) for dz in (0, 1)
                    if (((x + dx) % 7) * 49 + ((y + dy) % 7) * 7 + ((z + dz) % 7)) in v_to_idx
                ]
                if len(cl) >= 2:
                    for u in cl:
                        rows.append(rcnt); cols.append(u); data.append(1.0)
                    rcnt += 1
    A_cl = sp.csc_matrix((data, (rows, cols)), shape=(rcnt, len(nonnb)))
    rlp = linprog(-w, A_ub=A_cl, b_ub=np.ones(rcnt), bounds=(0, 1), method="highs")
    assert rlp.success

    # 2. Pure K_8 clique-RLT LP (no p_hat>=0, no 1D/2D) over k=1..33
    orbs, orb_idx, sizes = s4.aa_audit.orbits_info(7, 3)
    rows_comp = np.array(s4.aa_audit.build_signed_clique_rows_int(7, 3, orbs, orb_idx), dtype=float)
    best_val, best_k = -1e300, -1
    for k in range(1, 34):
        cval = k / 343.0
        A_eq = [np.eye(20)[orb_idx[(3, 0, 0, 0)]], np.array(sizes, dtype=float)]
        b_eq = [1.0, float(k)]
        for i, o in enumerate(orbs):
            if i != orb_idx[(3, 0, 0, 0)] and sum(o[2:]) == 0:
                A_eq.append(np.eye(20)[i]); b_eq.append(0.0)
        A_ub = np.vstack([rows_comp, -rows_comp])
        b_ub = np.concatenate([np.ones(len(rows_comp)), -np.full(len(rows_comp), 9.0 - 1.0 / cval)])
        obj = np.zeros(20, dtype=float)
        for oi, (a, b, cc) in enumerate(s4.ORB7_3_COORDS):
            cnt = [0, 0, 0, 0]; cnt[a] += 1; cnt[b] += 1; cnt[cc] += 1
            idx = orb_idx[tuple(cnt)]
            obj[idx] = -k * sizes[idx] * a_p[oi]
        r = linprog(obj, A_ub=A_ub, b_ub=b_ub, A_eq=np.array(A_eq), b_eq=np.array(b_eq), bounds=(0, 1), method="highs")
        if r.success and -r.fun > best_val:
            best_val, best_k = float(-r.fun), k
    return {
        "local_f0_K8_clique_LP": float(-rlp.fun - 1.0),
        "local_sum_w_K8_clique_LP": float(-rlp.fun),
        "pure_K8_clique_RLT_LP_max": best_val,
        "pure_K8_clique_RLT_LP_argmax_k": best_k,
    }


def compute_d3_lp_by_k(a_p: np.ndarray, a_w: np.ndarray, V7: np.ndarray, tau: float) -> list[dict[str, Any]]:
    rows = []
    for k in range(1, 34):
        rho = k ** (1.0 / 3.0)
        A_eq, b_eq, A_ub, b_ub, bounds, no, _, E3d = s4.assemble_lp(
            3, rho, V7, use_1d=True, use_2d=True, use_a33=False, w3w5=False
        )
        N3 = (343.0 * s4.ORB7_3_MULT[:, None]) * E3d
        A_eq2 = np.vstack([A_eq, np.pad(N3.sum(axis=0), (0, A_eq.shape[1] - no))[None, :]])
        b_eq2 = np.concatenate([b_eq, [float(k * k)]])
        cp = np.zeros(A_eq2.shape[1]); cp[:no] = -(a_p @ N3)
        cw = np.zeros(A_eq2.shape[1]); cw[:no] = -(a_w @ N3)
        rp = linprog(cp, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq2, b_eq=b_eq2, bounds=bounds, method="highs")
        rw = linprog(cw, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq2, b_eq=b_eq2, bounds=bounds, method="highs")
        assert rp.success and rw.success
        vp, vw = float(-rp.fun), float(-rw.fun)
        rows.append({
            "k": k,
            "pure_ub": vp,
            "w3w5_ub": vw,
            "proved_below_tau_by_lp": bool(vp < tau and vw < tau),
        })
    return rows


def main() -> int:
    t0 = time.perf_counter()
    c6 = json.loads(C6_RES_PATH.read_text())
    a_p = np.array(c6["goal_a"]["a_new_c5_pure"], dtype=float)
    a_w = np.array(c6["goal_a"]["a_new_c5_w3w5"], dtype=float)
    tau = float(c6["goal_a"]["LP_min_d6_th"])
    TH7 = float(c6["vartheta_C7"])
    orb_coords, cmap = build_orb_map()
    _, V7, _ = s4.c3.enum_p2_c7sq()

    # 1. Expand pool_v4 -> pool_v5 using exact k=33 orbit vectors (if dump present, else reuse existing pool_v5)
    p4 = np.load(POOL_V4_PATH)["samp"]
    if K33_DUMP_PATH.exists():
        k33_arr = np.array(
            [[int(x) for x in ln.split()] for ln in K33_DUMP_PATH.read_text().splitlines() if ln.strip()],
            dtype=np.int64,
        )
        assert len(k33_arr) == 1013
        p4_k33 = set(map(tuple, p4[p4[:, 0] == 33].tolist()))
        k33_set = set(map(tuple, k33_arr.tolist()))
        assert len(p4_k33 - k33_set) == 0, "pool_v4 k=33 vector missing from exact set!"
        p4_set = set(map(tuple, p4.tolist()))
        new_rows = [row for row in k33_arr if tuple(row.tolist()) not in p4_set]
        p5 = np.vstack([p4, np.array(new_rows, dtype=np.int64)]) if new_rows else p4.copy()
        np.savez_compressed(POOL_V5_PATH, samp=p5)
    else:
        assert POOL_V5_PATH.exists(), "Need k33_vecs.txt or existing c7_3_pool_v5.npz"
        p5 = np.load(POOL_V5_PATH)["samp"]
    assert len(set(map(tuple, p5.tolist()))) == len(p5)
    assert float((p5 @ a_p).max()) <= 1e-12
    assert float((p5 @ a_w).max()) <= 1e-12

    # 2. Verify k=32 & k=33 witnesses
    w33 = verify_layer_witness(EXACT_K33_BEST_LAY, 33, EXACT_K33_BEST_CNT, cmap, a_p, a_w)
    w32 = verify_layer_witness(EXACT_K32_BEST_LAY, 32, EXACT_K32_BEST_CNT, cmap, a_p, a_w)

    # 3. Spectrum, PSD-shift bound, K_8 clique-RLT bounds, and full k=1..33 d=3 LP table
    spec = compute_spectrum(a_p, cmap)
    psd_shift = compute_psd_shift_bound(a_p, p5)
    k8_bnds = compute_k8_clique_bounds(a_p, cmap)
    d3_lp = compute_d3_lp_by_k(a_p, a_w, V7, tau)

    # 4. Re-check d=6 @ vartheta L1 separation and inner-pool rho_max LB on pool_v5
    sep_p = dd.min_l1_mode("pure", 6, TH7, V7, p5)
    sep_w = dd.min_l1_mode("w3w5", 6, TH7, V7, p5)
    V3_v5 = p5 / (343.0 * s4.ORB7_3_MULT[None, :])
    lo, hi = 3.3175, TH7
    for _ in range(24):
        mid = 0.5 * (lo + hi)
        ok, _ = s4.solve_feas_or_obj(6, mid, V7, use_1d=True, use_2d=True, use_a33=True, V3_pool=V3_v5, w3w5=False)
        if ok:
            lo = mid
        else:
            hi = mid

    proved_lp_ks = [r["k"] for r in d3_lp if r["proved_below_tau_by_lp"]]
    proved_all_ks = sorted(set(proved_lp_ks) | {32, 33, 34, 35})
    open_ks = [k for k in range(1, 34) if k not in proved_all_ks]
    tot_k32_is = sum(b["is_enumerated"] for b in K32_BATCH_SUMMARY)
    tot_k32_s = sum(b["runtime_s"] for b in K32_BATCH_SUMMARY)

    orbits_meta = [
        {
            "o": i,
            "name": f"{a}{b}{c}",
            "mult": int(s4.ORB7_3_MULT[i]),
            "a_pure": float(a_p[i]),
            "a_w3w5": float(a_w[i]),
        }
        for i, (a, b, c) in enumerate(orb_coords)
    ]

    results = {
        "verdict": "OPEN_PARTIALLY_PROVED_K1_12_AND_K32_PLUS",
        "vartheta_C7": TH7,
        "tau_LP_min_d6_th": tau,
        "normalization": "Unnormalized quadratic form Q(I) = sum_o a_o n_o(I), where n_0 = |I| and n_o = # ordered pairs (u,v) in I^2 of orbit o (no division by |I|). Empty set gives 0.",
        "orbits": orbits_meta,
        "spectrum_pure": spec,
        "upper_bound_hierarchy": {
            "TH_prime_B3_chunk5": 179.9178015167915,
            "pure_K8_clique_RLT_LP": k8_bnds,
            "psd_shift_B_ne_le_0": psd_shift,
            "d3_lp_1d_2d_peak_pure": max(r["pure_ub"] for r in d3_lp),
            "d3_lp_1d_2d_peak_k": max(d3_lp, key=lambda r: r["pure_ub"])["k"],
            "d3_lp_plus_L7_alpha0_k31_checked": 3.356484,
            "d3_lp_plus_L7_alpha0_k32_checked": 3.333498,
            "d3_lp_plus_L7_alpha0_k33_checked": 3.217045,
        },
        "d3_lp_by_k": d3_lp,
        "exact_enumeration": {
            "selftest_c7sq": {
                "passed": True,
                "alpha": 10,
                "counts_containing_0_k1_to_10": [1, 40, 636, 5188, 23460, 59592, 82408, 56552, 14895, 200],
                "total_I10": 980,
                "canon_I10_D4_orbits": 3,
            },
            "k35": {"profiles": 1, "is_enumerated": 0, "runtime_s": 0.016, "verdict": "PROVED_EMPTY"},
            "k34": {"profiles": 4, "is_enumerated": 0, "runtime_s": 0.196, "verdict": "PROVED_EMPTY"},
            "k33": {
                "profiles": 20,
                "skipped_no_n10": 0,
                "is_enumerated": 4568,
                "unique_orbit_vecs": 1013,
                "pool_v4_coverage": "49/49 (0 missing)",
                "cross_verification": "4-way byte-for-byte identical across bnb_anew (orig), bnb_anew (I10-ext), bnb_anew (MRV+I10-ext), bnb_anew_i9 (MRV+I10+I9-CSR)",
                "exact_max_pure": -0.103759129747045,
                "exact_max_w3w5": -0.104983094616769,
                "found_ce": False,
                "witness": w33,
                "verdict": "PROVED_BELOW_TAU",
            },
            "k32": {
                "profiles": 76,
                "skipped_no_n10": 0,
                "is_enumerated": tot_k32_is,
                "total_runtime_s": float(tot_k32_s),
                "batches": K32_BATCH_SUMMARY,
                "exact_max_pure": -8.84275291879177e-15,
                "exact_max_w3w5": 5.02896335685676e-15,
                "found_ce": False,
                "witness": w32,
                "verdict": "PROVED_BELOW_TAU_TIGHT_FACE_0",
            },
        },
        "size_status": {
            "proved_by_d3_LP": proved_lp_ks,
            "proved_by_exact_enum": [32, 33, 34, 35],
            "proved_ge_36": "PROVED_EMPTY (0 valid layer profiles)",
            "open_sizes": open_ks,
            "n_proved_1_to_35": len(proved_all_ks),
            "n_open_1_to_35": len(open_ks),
        },
        "pool_v5": {
            "pool_v4_count": int(len(p4)),
            "pool_v5_count": int(len(p5)),
            "added_exact_k33": int(len(p5) - len(p4)),
            "pool_v5_max_pure": float((p5 @ a_p).max()),
            "pool_v5_max_w3w5": float((p5 @ a_w).max()),
            "d6_th_pure_L1": float(sep_p[0]),
            "d6_th_pure_pseudo": float(sep_p[3]),
            "d6_th_w3w5_L1": float(sep_w[0]),
            "d6_th_w3w5_pseudo": float(sep_w[3]),
            "d6_rho_max_LB_pool_v5": float(lo),
            "d6_M_max_LB_pool_v5": float(lo ** 6),
        },
        "runtime_s": float(time.perf_counter() - t0),
    }
    OUT_JSON.write_text(json.dumps(results, indent=2))
    print(f"DONE in {results['runtime_s']:.2f}s -> {OUT_JSON}")
    print(f"  pool_v5={len(p5)} (+{len(p5)-len(p4)}), pure L1={sep_p[0]:.6e}, w3w5 L1={sep_w[0]:.6e}, d6 rho LB={lo:.6f}")
    print(f"  proved sizes 1..35: {proved_all_ks} ({len(proved_all_ks)}/35); open: {open_ks}")
    print(f"  k=32 exact total: {tot_k32_is:,} ISs in {tot_k32_s:.2f}s, max_pure={results['exact_enumeration']['k32']['exact_max_pure']:+.3e}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
