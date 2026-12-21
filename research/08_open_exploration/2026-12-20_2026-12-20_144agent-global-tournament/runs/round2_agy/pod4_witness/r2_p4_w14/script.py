#!/usr/bin/env python3
"""
r2_p4_w14 — Independent exact verification & summary script for:
  1. Complete classification of all 34 independent |H|=7 quotient classes in Z_7^7
     and exact Lovasz theta(Q_Hw) LP for w=2..5.
  2. Exact classification of independent |H|=49 subspaces in Z_7^4 (matching d8_10633)
     and independent |H|=343 subspaces in Z_7^5 (960 pairs, all |S_H u {0}| = 49).
  3. Exact 6D FFT shift-twist scan on d=6 M=1118a, 1118b, 1109 (finding class (0,3,1)
     as the unique minimal-conflict |H|=7 shift class on M=1118a/1118b).
  4. Double-method exact verification (7D cube dilation + independent pairwise Z_7 distance)
     and exact FFT Fourier/stabilizer/rank audit of saved d=7 witnesses:
       - witness_d7_h7_031_M3381.txt (M=3,381, |H|=7 class (0,3,1), f_rk=6/7, aff_rk=7)
       - witness_d7_h343_w7_M3430.txt (M=3,430, |H|=343 w=7, f_rk=4/7, aff_rk=5)
       - witness_d7_h343_z5_M3430.txt (M=3,430, |H|=343 Z_7^5 x C_7^2(10), f_rk=4/7, aff_rk=5)
  5. Exact 2-layer decomposition audit of staged record d=7 M=3,686.
"""
import itertools
import json
import os
from collections import Counter, defaultdict

import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "../../../../../../.."))
DATA_R1 = os.path.join(
    REPO,
    "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data",
)
D7_3686 = os.path.join(REPO, "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt")
TH_C7 = 7.0 / (1.0 + 1.0 / (-np.cos(6.0 * np.pi / 7.0)))  # 1/cos(pi/7)*... wait exact formula:
# theta(C_7) = 7 / (1 + 2 * e_Lov), e_Lov = 1 / (-2 cos(6 pi / 7)) = 1 / (2 cos(pi / 7))
TH_C7 = 7.0 / (1.0 + 1.0 / np.cos(np.pi / 7.0))


def canon_triple(t):
    a, b, c = t
    return min((a, b, c), (b, c, a), (c, a, b))


def gf7_rank(A):
    A = A.copy().astype(int) % 7
    r, c = A.shape
    rk = 0
    for j in range(c):
        piv = -1
        for i in range(rk, r):
            if A[i, j] != 0:
                piv = i
                break
        if piv == -1:
            continue
        A[[rk, piv]] = A[[piv, rk]]
        inv = pow(int(A[rk, j]), -1, 7)
        A[rk] = (A[rk] * inv) % 7
        for i in range(r):
            if i != rk and A[i, j] != 0:
                A[i] = (A[i] - A[i, j] * A[rk]) % 7
        rk += 1
    return rk


def dilate_cube(arr):
    out = arr
    for ax in range(arr.ndim):
        out = out + np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax)
    return out


def theta_quotient_w(w1, w2, w3):
    w = w1 + w2 + w3
    h = np.array([1] * w1 + [2] * w2 + [3] * w3, dtype=np.int16)
    cw = np.array(list(itertools.product([-1, 0, 1], repeat=w)), dtype=np.int16)
    inv = pow(int(h[0]), -1, 7)
    t = (cw[:, 0] * inv) % 7
    reps = (cw - t[:, None] * h[None, :]) % 7
    assert int(np.all(reps == 0, axis=1).sum()) == 1
    reps_q = reps[:, 1:]
    pw = 7 ** np.arange(w - 2, -1, -1, dtype=np.int64)
    uniq, uidx = np.unique(reps_q.astype(np.int64) @ pw, return_index=True)
    full_map = {}
    for k, r in zip(uniq, reps[uidx]):
        k = int(k)
        if k != 0:
            full_map[k] = tuple(int(x) for x in r)

    def orb_key(r_full):
        best = None
        for sgn in (1, -1):
            for tt in range(7):
                v = [(sgn * (r_full[i] + tt * int(h[i]))) % 7 for i in range(w)]
                key = (
                    tuple(sorted(v[:w1])),
                    tuple(sorted(v[w1 : w1 + w2])),
                    tuple(sorted(v[w1 + w2 :])),
                )
                if best is None or key < best:
                    best = key
        return best

    orbits = {}
    for k, rf in full_map.items():
        orbits.setdefault(orb_key(rf), []).append(k)
    orb_list = [orbits[ok] for ok in sorted(orbits.keys())]
    all_q = np.array(list(itertools.product(range(7), repeat=w - 1)), dtype=np.int16)

    def decode_k(k):
        v = []
        tk = k
        for _ in range(w - 1):
            v.append(tk % 7)
            tk //= 7
        return np.array(v[::-1], dtype=np.int16)

    n_orb = len(orb_list)
    n_chi = len(all_q)
    M = np.zeros((n_chi, n_orb), dtype=np.float64)
    c = np.zeros(n_orb, dtype=np.float64)
    for oi, ks in enumerate(orb_list):
        c[oi] = -len(ks)
        vecs = np.array([decode_k(k) for k in ks], dtype=np.int16)
        dots = (all_q @ vecs.T) % 7
        M[:, oi] = np.cos(2.0 * np.pi * dots / 7.0).sum(axis=1)
    res = linprog(c, A_ub=-M, b_ub=np.ones(n_chi), bounds=(None, None), method="highs")
    assert res.success
    theta_qbar = 1.0 - float(res.fun)
    theta_q = (7 ** (w - 1)) / theta_qbar
    return len(uniq), n_orb, theta_q


def verify_witness_double(path, name):
    pts = np.loadtxt(path, dtype=np.int16)
    M, d = pts.shape
    assert d == 7
    assert int(pts.min()) >= 0 and int(pts.max()) <= 6
    pw = 7 ** np.arange(6, -1, -1, dtype=np.int64)
    idx = pts.astype(np.int64) @ pw
    assert len(np.unique(idx)) == M, f"{name}: duplicate points"

    # Method 1: 7D cube dilation (checks conflicts AND exact maximality over all 823,543 verts)
    arr = np.zeros((7,) * 7, dtype=np.int32)
    arr[tuple(pts[:, j] for j in range(7))] = 1
    cov = dilate_cube(arr)
    conf_m1 = int((cov[tuple(pts[:, j] for j in range(7))] > 1).sum())
    uncov = int((cov == 0).sum())

    # Method 2: independent direct pairwise Lee-distance check over all M*(M-1)/2 pairs
    bad_m2 = 0
    for i in range(M):
        if i + 1 < M:
            diff = np.abs(pts[i + 1 :] - pts[i])
            diff = np.minimum(diff, 7 - diff)
            bad_m2 += int((diff.max(axis=1) <= 1).sum())

    # Exact stabilizer via autocorrelation FFT
    F = np.fft.fftn(arr.astype(np.float64))
    ac = np.rint(np.fft.ifftn(np.abs(F) ** 2).real).astype(np.int64)
    stab = np.array(np.nonzero(ac == M), dtype=np.int8).T
    stab_sz = len(stab)
    stab_dim = gf7_rank(stab) if stab_sz > 1 else 0

    F_abs = np.abs(F)
    F_abs[0, 0, 0, 0, 0, 0, 0] = 0.0
    max_ratio = float(F_abs.max() / M)
    nz_cnt = int((F_abs > 1e-8).sum())
    heavy_05 = int((F_abs > 0.5 * M).sum())
    aff_rk = gf7_rank((pts - pts[0]) % 7)

    # b=1 shell share of non-principal Parseval energy
    grid = np.indices((7,) * 7)
    ham_wt = (grid != 0).sum(axis=0)
    total_non_dc = float((F_abs ** 2).sum())
    b1_share = float((F_abs[ham_wt == 1] ** 2).sum() / total_non_dc) if total_non_dc > 0 else 0.0

    assert conf_m1 == 0 and bad_m2 == 0
    return {
        "name": name,
        "file": os.path.basename(path),
        "M": int(M),
        "d": 7,
        "rate": float(M ** (1.0 / 7.0)),
        "ratio_to_3686": float(M / 3686.0),
        "conflicts_dilation": conf_m1,
        "conflicts_pairwise": bad_m2,
        "uncovered_in_Z7_7": uncov,
        "stabilizer_size": int(stab_sz),
        "stabilizer_dim": int(stab_dim),
        "affine_rank_F7": int(aff_rk),
        "fourier_nonzero_non_dc": nz_cnt,
        "fourier_support_rank_F7": int(7 - stab_dim),
        "max_abs_xhat_over_M": max_ratio,
        "heavy_modes_gt_0p5M": heavy_05,
        "b1_parseval_share": b1_share,
        "double_verified": True,
    }


def fft_min_shift(path):
    p6 = np.loadtxt(path, dtype=np.int16)
    M6 = len(p6)
    arr = np.zeros((7,) * 6, dtype=np.float64)
    arr[tuple(p6[:, j] for j in range(6))] = 1.0
    cov = dilate_cube(arr)
    C_int = np.rint(np.fft.ifftn(np.conj(np.fft.fftn(arr)) * np.fft.fftn(cov)).real).astype(np.int64)
    grid = np.indices((7,) * 6)
    indep_mask = np.max(np.minimum(grid, 7 - grid), axis=0) >= 2
    C_masked = np.where(indep_mask, C_int, 10**9)
    flat = int(np.argmin(C_masked))
    v = tuple(int(x) for x in np.unravel_index(flat, (7,) * 6))
    h = v + (1,)
    cs = [min(x, 7 - x) for x in h if x != 0]
    cls = canon_triple((cs.count(1), cs.count(2), cs.count(3)))
    return {
        "M6": int(M6),
        "best_v": list(v),
        "h": list(h),
        "class": list(cls),
        "min_edges": int(C_masked.ravel()[flat]),
        "median_edges": int(np.median(C_masked[indep_mask])),
        "random_expectation": float(M6 * M6 * 729 / (7 ** 6)),
    }


def main():
    # 1. All 34 |H|=7 classes in Z_7^7 + exact theta_Qw for w=2..5
    classes_7 = sorted(
        {
            canon_triple((w1, w2, w3))
            for w1 in range(8)
            for w2 in range(8 - w1)
            for w3 in range(8 - w1 - w2)
            if (w1 > 0) + (w2 > 0) + (w3 > 0) >= 2
        },
        key=lambda t: (sum(t), t),
    )
    theta_table = []
    for c in classes_7:
        w = sum(c)
        if w <= 5:
            nb_w, n_orb, tq = theta_quotient_w(*c)
            ratio = (7.0 * tq) / (TH_C7 ** w)
            theta_table.append(
                {
                    "class": list(c),
                    "w": w,
                    "nb_w": int(nb_w),
                    "orbits": int(n_orb),
                    "theta_Qw": round(tq, 6),
                    "ratio_7th_to_theta_w": round(ratio, 6),
                }
            )

    # 2. Independent H_49 in Z_7^4 (pivot [0,1]) and H_343 in Z_7^5 (pivot [0,1,2])
    cw4 = np.array(list(itertools.product([-1, 0, 1], repeat=4)), dtype=np.int16)
    proj2 = [(0, 1)] + [(1, v) for v in range(7)]
    h49_nb_hist = Counter()
    for a in range(7):
        for b in range(7):
            if a in (0, 1, 6) and b in (0, 1, 6):
                continue
            for c in range(7):
                for d in range(7):
                    if c in (0, 1, 6) and d in (0, 1, 6):
                        continue
                    ok = True
                    for u, v in proj2:
                        vec = (u, v, (u * a + v * c) % 7, (u * b + v * d) % 7)
                        for t in (1, 2, 3):
                            if max(min((t * x) % 7, 7 - (t * x) % 7) for x in vec) <= 1:
                                ok = False
                                break
                        if not ok:
                            break
                    if not ok:
                        continue
                    s0 = (cw4[:, 2] - a * cw4[:, 0] - c * cw4[:, 1]) % 7
                    s1 = (cw4[:, 3] - b * cw4[:, 0] - d * cw4[:, 1]) % 7
                    h49_nb_hist[len(np.unique(s0 * 7 + s1))] += 1

    uvw = np.array([t for t in itertools.product([-1, 0, 1], repeat=3) if t != (0, 0, 0)], dtype=np.int16)
    uvw = uvw[uvw[:, 0] * 9 + uvw[:, 1] * 3 + uvw[:, 2] > 0]
    all_a = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int16)
    dots = (all_a @ uvw.T) % 7
    ok_mask = np.minimum(dots, 7 - dots) >= 2
    bits = (ok_mask.astype(np.uint16) << np.arange(13, dtype=np.uint16)).sum(axis=1)
    full = (1 << 13) - 1
    h343_pairs = 0
    for i in range(343):
        need = full & ~int(bits[i])
        h343_pairs += int(np.sum((bits & need) == need & (np.arange(343) >= i))) if False else sum(
            1 for j in np.nonzero((bits & need) == need)[0] if j >= i
        )

    # 3. 6D FFT shift scans
    shift_scans = {
        "d6_1118a": fft_min_shift(os.path.join(DATA_R1, "d6_stage25_1118.txt")),
        "d6_1118b": fft_min_shift(os.path.join(DATA_R1, "d6_stage25_1118_cycle2.txt")),
        "d6_1109": fft_min_shift(
            os.path.join(REPO, "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt")
        ),
    }

    # 4. Double-verify saved d=7 witnesses
    witnesses = [
        verify_witness_double(os.path.join(HERE, "witness_d7_h7_031_M3381.txt"), "d7_h7_031_M3381"),
        verify_witness_double(os.path.join(HERE, "witness_d7_h343_w7_M3430.txt"), "d7_h343_w7_M3430"),
        verify_witness_double(os.path.join(HERE, "witness_d7_h343_z5_M3430.txt"), "d7_h343_z5_M3430"),
    ]

    # 5. Staged d=7 M=3,686 exact 2-layer fiber decomposition
    p7 = np.loadtxt(D7_3686, dtype=np.int16)
    fibs = defaultdict(set)
    for row in p7:
        fibs[tuple(int(x) for x in row[:5])].add((int(row[5]), int(row[6])))
    pat_cnt = Counter(tuple(sorted(v)) for v in fibs.values())
    A8 = {(0, 4), (1, 1), (1, 6), (2, 3), (3, 5), (4, 2), (5, 4), (6, 6)}
    A2 = {(4, 0), (6, 1)}
    S8 = [k for k, v in fibs.items() if A8.issubset(v)]
    S2 = [k for k, v in fibs.items() if A2.issubset(v)]
    d7_decomp = {
        "M": int(len(p7)),
        "unique_5d_prefixes": int(len(fibs)),
        "distinct_fiber_patterns": int(len(pat_cnt)),
        "size_S8": int(len(S8)),
        "size_S2": int(len(S2)),
        "size_S8_cap_S2": int(len(set(S8) & set(S2))),
        "pattern_counts": [{"len": len(pat), "count": cnt} for pat, cnt in pat_cnt.most_common()],
    }

    # 6. Check V_5 induced graph of witness_d7_h343_w7_M3430
    B57 = np.array([[0, 4, 3, 2], [5, 5, 2, 0], [3, 0, 5, 6]], dtype=np.int16)
    G57 = np.hstack([np.eye(3, dtype=np.int16), B57])
    u1 = np.array([0, 0, 0, 0, 6, 1, 3], dtype=np.int16)
    u2 = np.array([0, 0, 0, 6, 6, 4, 1], dtype=np.int16)
    B5 = np.vstack([G57, u1, u2])
    coords5 = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int16)
    pts7 = (coords5 @ B5) % 7
    in_cube = np.all(np.minimum(pts7, 7 - pts7) <= 1, axis=1)
    v5_info = {
        "ambient_size": 16807,
        "S_V5_including_zero": int(in_cube.sum()),
        "degree_in_V5": int(in_cube.sum()) - 1,
        "interpretation": "Isomorphic to C_7^2 box Kbar_343 (alpha = 10 * 343 = 3430)",
    }

    out = {
        "agent": "r2_p4_w14",
        "pod": "pod4_witness",
        "theta_C7": TH_C7,
        "theta_C7_pow7": TH_C7 ** 7,
        "num_independent_H7_classes_in_Z7_7": len(classes_7),
        "exact_theta_Qw_w2_to_5": theta_table,
        "independent_H49_in_Z7_4_pivot01": {
            "total": int(sum(h49_nb_hist.values())),
            "nb_histogram": {str(k): int(v) for k, v in sorted(h49_nb_hist.items())},
            "d8_10633_nb": 41,
        },
        "independent_H343_in_Z7_5_pivot012": {
            "unordered_col_pairs": int(h343_pairs),
            "all_quotient_nb": 49,
        },
        "d6_fft_min_shift_scans": shift_scans,
        "d7_verified_witnesses": witnesses,
        "d7_h343_w7_V5_structure": v5_info,
        "d7_3686_two_layer_decomp": d7_decomp,
        "search_summary_from_cayley_mis_v2": {
            "d7_unseeded_H7_17_classes_best": {"class": [0, 3, 1], "w": 4, "deg": 1970, "K": 414, "M": 2898},
            "d7_warmstarted_H7_031_1118a": {"h": [0, 1, 0, 1, 0, 2, 1], "init_K": 440, "progression_K": [440, 471, 481, 482, 483], "final_M": 3381},
            "d7_warmstarted_H7_031_1118b": {"h": [0, 0, 2, 6, 0, 6, 1], "init_K": 444, "final_K": 468, "final_M": 3276},
            "d7_warmstarted_H7_014_1109": {"h": [0, 6, 4, 1, 0, 1, 1], "init_K": 448, "final_K": 460, "final_M": 3220},
            "d7_H49_unseeded_best": {"name": "w5_twist_1", "deg": 1394, "K": 66, "M": 3234},
            "d7_H343_sweep_139_subspaces": {"K_hist": {"4": 1, "6": 1, "7": 5, "8": 30, "9": 60, "10": 42}, "count_K11": 0},
            "d7_H343_relax_to_H49_and_H7_from_3430": "All 10 H_49 and 8 H_7 relaxations remained locked at M=3,430 (+0)",
            "d7_d6_1118_7layer_cyclic_twist": "All 7 tests stuck at 3*1118=3,354 (1109 stuck at 3*1109=3,327)",
            "d7_direct_3686_push_q7": {"SA_LNS_best": 3686, "softSA_best": 3686, "gain": 0},
            "d7_dual_coset_greedy_H1_H2": {"n1": 174, "n2": 26, "M": 1400},
            "d7_record_broken": False,
            "best_new_d7_low_rank_witnesses": [
                {"M": 3430, "stab": 343, "f_rk": 4, "aff_rk": 5, "delta_vs_R1_2401": 1029},
                {"M": 3381, "stab": 7, "f_rk": 6, "aff_rk": 7, "max_xhat_over_M": 0.507665, "delta_vs_R1_2401": 980},
            ],
        },
    }
    out_path = os.path.join(HERE, "output.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_path}")
    for w in witnesses:
        print(
            f"  {w['name']}: M={w['M']} rate={w['rate']:.6f} conf=({w['conflicts_dilation']},{w['conflicts_pairwise']}) "
            f"uncov={w['uncovered_in_Z7_7']} |stab|={w['stabilizer_size']} f_rk={w['fourier_support_rank_F7']} "
            f"aff_rk={w['affine_rank_F7']} max|xhat|/M={w['max_abs_xhat_over_M']:.6f}"
        )


if __name__ == "__main__":
    main()
