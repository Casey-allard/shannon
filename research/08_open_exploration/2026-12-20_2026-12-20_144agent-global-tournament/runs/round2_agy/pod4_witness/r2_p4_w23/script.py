#!/usr/bin/env python3
"""r2_p4_w23: Independent audit and persistence of p4_w09's claimed d=7 M=3,674 witness.

Reproduces p4_w09's exact deterministic lift pipeline from the staged read-only
witness_wa_c2_d7_func_from3670.txt, independently triple-verifies zero conflicts
(pure-Python tuple-hash shifts, numpy occupancy shifts, and direct pairwise L_inf
torus distance across all 6,747,301 pairs), checks maximality (uncovered vertices),
checks non-function-graph and Fourier invariants, verifies exact integer overlap d
without FFT, persists canonical coordinate files, and compares against staged
d=7 M=3,670 and M=3,686 records.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import time
from collections import Counter, defaultdict, deque
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[6]
P_3670 = REPO / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt"
P_3686 = REPO / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt"
P_367 = REPO / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"
P_W09_OUT = REPO / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4_w09/output.json"

N5 = 7**5
N7 = 7**7
POWS5 = np.array([7**i for i in range(4, -1, -1)], dtype=np.int32)
POWS7 = np.array([7**i for i in range(6, -1, -1)], dtype=np.int64)
SHIFTS5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int32)
COORDS5 = np.zeros((N5, 5), dtype=np.int8)
_tmp = np.arange(N5, dtype=np.int32)
for _i in range(4, -1, -1):
    COORDS5[:, _i] = _tmp % 7
    _tmp //= 7
NBR_TBL5 = np.zeros((N5, len(SHIFTS5)), dtype=np.int32)
for _j, _sh in enumerate(SHIFTS5):
    NBR_TBL5[:, _j] = ((COORDS5.astype(np.int32) + _sh) % 7) @ POWS5


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_pts(pts: list[tuple[int, ...]]) -> str:
    text = "".join(" ".join(str(x) for x in p) + "\n" for p in sorted(pts))
    return sha256_bytes(text.encode("utf-8"))


def load_txt(path: Path) -> list[tuple[int, ...]]:
    pts = []
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append(tuple(int(x) for x in s.split()))
    return pts


def idx5_of(pts) -> list[int]:
    return sorted(
        int(p[0] * POWS5[0] + p[1] * POWS5[1] + p[2] * POWS5[2] + p[3] * POWS5[3] + p[4] * POWS5[4])
        for p in pts
    )


def c5(v: int) -> tuple[int, ...]:
    return tuple(int(x) for x in COORDS5[v])


def is_adj(a: tuple[int, ...], b: tuple[int, ...]) -> bool:
    return a != b and all(min((a[i] - b[i]) % 7, (b[i] - a[i]) % 7) <= 1 for i in range(len(a)))


def is_indep(pts: list[tuple[int, ...]]) -> bool:
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            if is_adj(pts[i], pts[j]):
                return False
    return True


def apply_g(pts: set[tuple[int, ...]], perm, signs, sh) -> set[tuple[int, ...]]:
    return {tuple((signs[i] * p[perm[i]] + sh[i]) % 7 for i in range(5)) for p in pts}


def flip_axes(arr: np.ndarray, signs: tuple[int, ...]) -> np.ndarray:
    out = arr
    for i, s in enumerate(signs):
        if s == -1:
            out = np.take(out, (0, 6, 5, 4, 3, 2, 1), axis=i)
    return out


def bfs_1swap_component(init_sorted: list[int]) -> list[tuple[tuple[int, ...], dict[int, list[int]]]]:
    init = tuple(init_sorted)
    seen = {init}
    q = deque([init])
    states = []
    while q:
        state = q.popleft()
        in_S = np.zeros(N5, dtype=bool)
        deg = np.zeros(N5, dtype=np.int16)
        arr = np.array(state, dtype=np.int32)
        in_S[arr] = True
        for v in arr:
            deg[NBR_TBL5[v]] += 1
        ext = np.where((~in_S) & (deg == 1))[0]
        by_p: dict[int, list[int]] = defaultdict(list)
        for qv in ext:
            ns = NBR_TBL5[qv]
            pv = int(ns[np.where(in_S[ns])[0][0]])
            by_p[pv].append(int(qv))
        states.append((state, dict(by_p)))
        for pv, qs in by_p.items():
            for qv in qs:
                nxt = tuple(sorted((set(state) - {pv}) | {qv}))
                if nxt not in seen:
                    seen.add(nxt)
                    q.append(nxt)
    return states


def bipartite_colorings(pairs: list[tuple[int, int]]) -> list[tuple[int, list[int], list[int]]]:
    k = len(pairs)
    pts_q = [c5(q) for _, q in pairs]
    adj_q = [0] * k
    for i in range(k):
        for j in range(i + 1, k):
            if is_adj(pts_q[i], pts_q[j]):
                adj_q[i] |= 1 << j
                adj_q[j] |= 1 << i
    color = [-1] * k
    comps = []
    for i in range(k):
        if color[i] != -1:
            continue
        comp = [i]
        color[i] = 0
        stack = [i]
        while stack:
            u = stack.pop()
            m = adj_q[u]
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                if color[v] == -1:
                    color[v] = 1 - color[u]
                    comp.append(v)
                    stack.append(v)
                elif color[v] == color[u]:
                    return []
        comps.append(comp)
    out = []
    for cmask in range(1 << (len(comps) - 1)):
        s = list(color)
        for ci, comp in enumerate(comps):
            if (cmask >> ci) & 1:
                for u in comp:
                    s[u] = 1 - s[u]
        p1 = [pairs[i][s[i]] for i in range(k)]
        p2 = [pairs[i][1 - s[i]] for i in range(k)]
        out.append((cmask, p1, p2))
    return out


def build_r2_lift(
    A_core: list[int],
    B_core: list[int],
    f_set: list[int],
    P: list[int],
    P1: list[int],
    P2: list[int],
) -> list[tuple[int, ...]]:
    I8 = [(0, 4), (1, 1), (1, 6), (2, 3), (3, 5), (4, 2), (5, 4), (6, 6)]
    C_B = [(4, 0), (6, 1)]
    C_f = [(3, 0), (6, 2)]
    S_both = [(4, 2), (0, 5), (1, 3), (3, 4), (5, 5)]
    S_B = [(0, 0), (5, 0)]
    S_f = [(2, 1), (2, 6), (6, 3)]
    # Exact C_7^2 template sanity assertions
    assert len(I8) == 8 and len(C_B) == 2 and len(C_f) == 2
    assert len(S_both) == 5 and len(S_B) == 2 and len(S_f) == 3
    assert is_indep(I8 + C_B), "I8 U C_B not independent"
    assert is_indep(I8 + C_f), "I8 U C_f not independent"
    assert is_indep(S_both + S_B + S_f), "S10 not independent"
    pts = []
    for c in I8:
        pts.extend(c5(v) + c for v in A_core)
    for c in C_B:
        pts.extend(c5(v) + c for v in B_core)
    for c in C_f:
        pts.extend(c5(v) + c for v in f_set)
    for c in S_both:
        pts.extend(c5(v) + c for v in P)
    for c in S_B:
        pts.extend(c5(v) + c for v in P1)
    for c in S_f:
        pts.extend(c5(v) + c for v in P2)
    return pts


def scan_d14_fft(W_idx: list[int], forb_entries: list[tuple[int, np.ndarray]]) -> dict:
    G = np.zeros((7,) * 5, dtype=np.float64)
    for v in W_idx:
        G[c5(v)] = 1.0
    G_F = np.fft.fftn(G)
    forb_Fs = [(cm, np.fft.fftn(arr)) for cm, arr in forb_entries]
    best_by_c = {cm: {"min_d": 999, "min_d_float": 999.0, "max_round_err": 0.0, "witness": None, "ties": 0} for cm, _ in forb_entries}
    for perm in itertools.permutations(range(5)):
        Gp = np.transpose(G_F, perm)
        for signs in itertools.product((1, -1), repeat=5):
            Gps_conj = np.conj(flip_axes(Gp, signs))
            for cm, fF in forb_Fs:
                corr = np.fft.ifftn(fF * Gps_conj).real
                mn_f = float(corr.min())
                mn = int(round(mn_f))
                err = abs(mn_f - mn)
                info = best_by_c[cm]
                if err > info["max_round_err"]:
                    info["max_round_err"] = err
                if mn < info["min_d"]:
                    sh = tuple(int(x) for x in np.unravel_index(int(np.argmin(corr)), (7,) * 5))
                    info["min_d"] = mn
                    info["min_d_float"] = mn_f
                    info["witness"] = {"perm": list(perm), "signs": list(signs), "shift": list(sh)}
                    info["ties"] = int(np.sum(np.rint(corr) == mn))
                elif mn == info["min_d"]:
                    info["ties"] += int(np.sum(np.rint(corr) == mn))
    return best_by_c


def verify_method_a_pure_python(pts: list[tuple[int, ...]]) -> dict:
    """Pure-Python tuple hash-set verification over all (3^d - 1)/2 positive shifts."""
    t0 = time.time()
    assert len(pts) > 0
    d = len(pts[0])
    assert all(len(p) == d for p in pts), "inconsistent dimension"
    assert all(0 <= x < 7 for p in pts for x in p), "coord out of range 0..6"
    S = set(pts)
    zero = (0,) * d
    conflicts = 0
    example = None
    for sh in itertools.product((-1, 0, 1), repeat=d):
        if sh <= zero:
            continue
        for p in S:
            q = tuple((p[i] + sh[i]) % 7 for i in range(d))
            if q in S:
                conflicts += 1
                if example is None:
                    example = (list(p), list(q))
    return {
        "method": "pure_python_tuple_hash_shifts",
        "M": len(pts),
        "d": d,
        "unique": len(S),
        "coord_range_ok": True,
        "conflicts": conflicts,
        "first_conflict": example,
        "elapsed_s": round(time.time() - t0, 3),
    }


def verify_method_b_numpy_occ(pts: list[tuple[int, ...]]) -> dict:
    """Numpy boolean occupancy shift-table check + exact maximality (uncovered vertices)."""
    t0 = time.time()
    arr = np.asarray(pts, dtype=np.int64)
    n, d = arr.shape
    pows = np.array([7**i for i in range(d - 1, -1, -1)], dtype=np.int64)
    ids = arr @ pows
    uniq = int(np.unique(ids).size)
    occ = np.zeros(7**d, dtype=bool)
    occ[ids] = True
    covered = occ.copy()
    conflicts = 0
    zero = (0,) * d
    for sh in itertools.product((-1, 0, 1), repeat=d):
        if sh == zero:
            continue
        sh_arr = np.array(sh, dtype=np.int64)
        nbrs = ((arr + sh_arr) % 7) @ pows
        covered[nbrs] = True
        if sh > zero:
            conflicts += int(np.sum(occ[nbrs]))
    uncovered = int(np.sum(~covered))
    return {
        "method": "numpy_occupancy_shifts_and_maximality",
        "M": int(n),
        "d": int(d),
        "unique": uniq,
        "conflicts": conflicts,
        "covered_vertices": int(np.sum(covered)),
        "total_vertices": int(7**d),
        "uncovered_vertices": uncovered,
        "is_maximal": uncovered == 0,
        "elapsed_s": round(time.time() - t0, 3),
    }


def verify_method_c_pairwise(pts: list[tuple[int, ...]], chunk: int = 256) -> dict:
    """Direct pairwise L_inf torus distance check over all M*(M-1)/2 pairs (no shift table)."""
    t0 = time.time()
    arr = np.asarray(pts, dtype=np.int8)
    n, d = arr.shape
    pairs_checked = 0
    conflicts = 0
    min_linf = 99
    first_conflict = None
    for i0 in range(0, n, chunk):
        i1 = min(n, i0 + chunk)
        A = arr[i0:i1]  # (b, d)
        B = arr[i0:]    # (n - i0, d)
        diff = np.abs(A[:, None, :] - B[None, :, :])
        tor = np.minimum(diff, 7 - diff)
        linf = tor.max(axis=2)  # (b, n - i0)
        # Mask lower triangle and diagonal
        for r in range(i1 - i0):
            linf[r, : r + 1] = 99
        pairs_checked += int((i1 - i0) * (n - i0) - (i1 - i0) * (i1 - i0 + 1) // 2)
        mn = int(linf.min()) if linf.size else 99
        if mn < min_linf:
            min_linf = mn
        bad = np.argwhere(linf <= 1)
        if bad.size:
            conflicts += int(bad.shape[0])
            if first_conflict is None:
                r, c = int(bad[0, 0]), int(bad[0, 1])
                first_conflict = (arr[i0 + r].tolist(), arr[i0 + c].tolist())
    expected_pairs = n * (n - 1) // 2
    assert pairs_checked == expected_pairs, f"{pairs_checked} != {expected_pairs}"
    return {
        "method": "direct_pairwise_linf_torus",
        "M": int(n),
        "d": int(d),
        "pairs_checked": pairs_checked,
        "min_pairwise_linf": min_linf,
        "conflicts": conflicts,
        "first_conflict": first_conflict,
        "elapsed_s": round(time.time() - t0, 3),
    }


def fourier_stats(pts: list[tuple[int, ...]]) -> dict:
    d = len(pts[0])
    M = len(pts)
    grid = np.zeros((7,) * d, dtype=np.float64)
    arr = np.asarray(pts, dtype=np.int64)
    grid[tuple(arr.T)] = 1.0
    F = np.abs(np.fft.fftn(grid))
    # Hamming weight b = number of nonzero entries in chi
    coords = np.indices((7,) * d)
    b = np.sum(coords != 0, axis=0)
    non_dc = b >= 1
    max_norm = float(np.max(F[non_dc]) / M)
    tot_nondc_p2 = float(np.sum(F[non_dc] ** 2))
    by_b = {}
    heavy_b1 = 0
    for k in range(1, d + 1):
        mk = b == k
        p2 = float(np.sum(F[mk] ** 2))
        by_b[str(k)] = round(p2 / tot_nondc_p2, 10)
        if k == 1:
            heavy_b1 = int(np.sum((F[mk] / M) >= 0.5))
    b13 = sum(by_b[str(k)] for k in range(1, min(4, d + 1)))
    return {
        "max_abs_xhat_over_M": round(max_norm, 10),
        "b_parseval_share_nondc": by_b,
        "b1_to_3_share_nondc": round(b13, 10),
        "heavy_b1_count_ge_0p5": heavy_b1,
    }


def slice_histograms(pts: list[tuple[int, ...]]) -> dict:
    d = len(pts[0])
    per_coord = []
    for j in range(d):
        cnt = Counter(p[j] for p in pts)
        per_coord.append([cnt.get(v, 0) for v in range(7)])
    sorted_per_coord = [sorted(h) for h in per_coord]
    all_vals = [v for h in per_coord for v in h]
    return {
        "per_coord": per_coord,
        "sorted_per_coord": sorted_per_coord,
        "min_slice": min(all_vals),
        "max_slice": max(all_vals),
        "max_over_min": round(max(all_vals) / min(all_vals), 6) if min(all_vals) > 0 else None,
    }


def exact_overlap_d(W_pts: set[tuple[int, ...]], P1: list[int], P2: list[int]) -> tuple[int, int, int, list[tuple[int, ...]]]:
    p1_pts = [c5(v) for v in P1]
    p2_pts = [c5(v) for v in P2]
    N1 = {v for v in W_pts if any(v == p or is_adj(v, p) for p in p1_pts)}
    N2 = {v for v in W_pts if any(v == p or is_adj(v, p) for p in p2_pts)}
    inter = sorted(N1 & N2)
    return len(N1), len(N2), len(inter), inter


def main() -> None:
    t0 = time.time()
    for p in (P_3670, P_3686, P_367, P_W09_OUT):
        assert p.exists(), f"missing input: {p}"

    c3670 = load_txt(P_3670)
    c3686 = load_txt(P_3686)
    with P_367.open("r", encoding="utf-8") as f:
        W367_pts = sorted(tuple(int(x) for x in p) for p in json.load(f)["vertices"])
    w09_out = json.loads(P_W09_OUT.read_text(encoding="utf-8"))

    # 1. Extract W5_3670 from staged d=7 M=3670 exactly as p4_w09 did
    fib70: dict[tuple[int, int], set[tuple[int, ...]]] = defaultdict(set)
    for r in c3670:
        fib70[(r[4], r[5])].add((r[0], r[1], r[2], r[3], r[6]))
    W5_3670 = fib70[(0, 2)]
    assert len(W5_3670) == 367
    assert len(c3670) == 3670 and len(c3686) == 3686

    # Check function-graph status of staged 3670
    map4_3670: dict[tuple[int, ...], set[int]] = defaultdict(set)
    for r in c3670:
        map4_3670[(r[0], r[1], r[2], r[3])].add(r[6])
    assert all(len(v) == 1 for v in map4_3670.values())

    # 2. Reproduce exact 1-swap BFS component of W5_3670
    states_70 = bfs_1swap_component(idx5_of(sorted(W5_3670)))
    all_k_70 = Counter(len(bp) for _, bp in states_70)
    bip_k_70 = Counter()
    k5_70 = []
    for idx, (st, bp) in enumerate(states_70):
        pairs = [(p, qs[0]) for p, qs in sorted(bp.items())]
        cols = bipartite_colorings(pairs)
        if cols:
            bip_k_70[len(pairs)] += 1
            if len(pairs) == 5:
                k5_70.append((idx, st, bp, pairs, cols))

    assert len(states_70) == 78
    assert len(k5_70) == 6

    # Pick k5_70[0] exactly as p4_w09/script.py did
    st70_idx, st70, bp70, pairs70, cols70 = k5_70[0]
    st70_pts = sorted(c5(v) for v in st70)
    st70_sha = sha256_pts(st70_pts)
    st70_check_a = verify_method_a_pure_python(st70_pts)
    assert st70_check_a["conflicts"] == 0 and st70_check_a["M"] == 367

    # Also double-check whether any pair has multiple external degree-1 targets
    multi_target_pairs = {str(p): len(qs) for p, qs in sorted(bp70.items()) if len(qs) > 1}

    # Build forbidden arrays for all bipartite colorings of st70
    forb70 = []
    for cm, p1, p2 in cols70:
        h1 = np.zeros(N5, dtype=bool)
        h2 = np.zeros(N5, dtype=bool)
        for v in p1:
            h1[NBR_TBL5[v]] = True
        for v in p2:
            h2[NBR_TBL5[v]] = True
        arr = (h1 & h2).reshape((7,) * 5).astype(np.float64)
        forb70.append((cm, arr, int(arr.sum()), p1, p2))

    # Select best_cm70 identically to p4_w09: min by forbidden set size
    best_cm, best_arr, best_forb_size, P1_70, P2_70 = min(forb70, key=lambda x: float(x[2]))

    # Scan ALL bipartite colorings of st70 over all 64,538,880 elements of D_14^5 x S_5
    # to both reproduce p4_w09's exact twist_g and check whether any other coloring beats d=3.
    scan_all_cols = scan_d14_fft(list(st70), [(cm, arr) for cm, arr, _, _, _ in forb70])
    w70_info = scan_all_cols[best_cm]
    wg70 = w70_info["witness"]
    expected_wg70 = w09_out["direct_lift_from_W5_3670"]["twist_g"]
    exact_twist_match = (wg70 == expected_wg70)

    # Apply twist_g and compute EXACT integer overlap without FFT
    P_70 = [p for p, _ in pairs70]
    st70_set = set(st70_pts)
    WB_70_pts = apply_g(st70_set, tuple(wg70["perm"]), tuple(wg70["signs"]), tuple(wg70["shift"]))
    WB_70 = idx5_of(WB_70_pts)
    n1_sz, n2_sz, d_exact, d_inter = exact_overlap_d(WB_70_pts, P1_70, P2_70)
    assert d_exact == w70_info["min_d"]

    # Construct lift_3674 via exact same build_r2_lift partition
    h1_70 = np.zeros(N5, dtype=bool)
    h2_70 = np.zeros(N5, dtype=bool)
    for v in P1_70:
        h1_70[NBR_TBL5[v]] = True
    for v in P2_70:
        h2_70[NBR_TBL5[v]] = True
    drop_70 = h1_70 & h2_70
    A_core_70 = [v for v in st70 if v not in set(P_70)]
    B_core_70 = [v for v in WB_70 if (not h1_70[v]) and (not drop_70[v])]
    f_70 = [v for v in WB_70 if h1_70[v] and (not drop_70[v])]
    assert len(A_core_70) == 367 - 5
    assert len(B_core_70) + len(f_70) + d_exact == 367
    assert len(f_70) == n1_sz - d_exact

    lift_3674 = sorted(build_r2_lift(A_core_70, B_core_70, f_70, P_70, P1_70, P2_70))
    expected_M = 8 * (367 - 5) + 2 * (367 - d_exact) + 10 * 5
    assert len(lift_3674) == expected_M == 3670 + 2 * (5 - d_exact)

    # 3. Triple independent exact zero-conflict verification of lift_3674
    ver_a = verify_method_a_pure_python(lift_3674)
    ver_b = verify_method_b_numpy_occ(lift_3674)
    ver_c = verify_method_c_pairwise(lift_3674)
    assert ver_a["conflicts"] == 0 and ver_a["unique"] == ver_a["M"] == 3674
    assert ver_b["conflicts"] == 0 and ver_b["unique"] == ver_b["M"] == 3674
    assert ver_c["conflicts"] == 0 and ver_c["min_pairwise_linf"] >= 2

    # 4. Also verify if the other cmask witness (if any beats d=3) exists
    best_across_cols_cm = min(scan_all_cols.keys(), key=lambda c: scan_all_cols[c]["min_d"])
    best_across_cols = {
        "cmask": best_across_cols_cm,
        "min_d": scan_all_cols[best_across_cols_cm]["min_d"],
        "implied_M": 3670 + 2 * (5 - scan_all_cols[best_across_cols_cm]["min_d"]),
        "witness": scan_all_cols[best_across_cols_cm]["witness"],
    }
    col_summary = [
        {
            "cmask": cm,
            "forb_size": fsz,
            "min_d": scan_all_cols[cm]["min_d"],
            "min_d_float": round(scan_all_cols[cm]["min_d_float"], 6),
            "max_round_err": scan_all_cols[cm]["max_round_err"],
            "ties_at_min_d": scan_all_cols[cm]["ties"],
            "implied_M": 3670 + 2 * (5 - scan_all_cols[cm]["min_d"]),
            "witness": scan_all_cols[cm]["witness"],
        }
        for cm, _, fsz, _, _ in forb70
    ]

    # 5. Anatomy checks on persisted lift_3674
    map4_3674: dict[tuple[int, ...], set[int]] = defaultdict(set)
    for r in lift_3674:
        map4_3674[(r[0], r[1], r[2], r[3])].add(r[6])
    multi_x0123 = sum(1 for v in map4_3674.values() if len(v) > 1)
    # Also check all 7 coordinate projections C(7,1) functional checks
    func_checks = {}
    for target in range(7):
        keys = [j for j in range(7) if j != target]
        mp: dict[tuple[int, ...], set[int]] = defaultdict(set)
        for r in lift_3674:
            mp[tuple(r[j] for j in keys)].add(r[target])
        func_checks[f"x{target}_of_others"] = all(len(v) == 1 for v in mp.values())

    fib52_3674: dict[tuple[int, int], int] = Counter((r[5], r[6]) for r in lift_3674)
    fib52_hist = {str(sz): cnt for sz, cnt in sorted(Counter(fib52_3674.values()).items())}

    # 6. Compare against staged d=7 M=3670 and M=3686
    set_3674 = set(lift_3674)
    set_3670 = set(c3670)
    set_3686 = set(c3686)
    slices_3674 = slice_histograms(lift_3674)
    slices_3670 = slice_histograms(c3670)
    slices_3686 = slice_histograms(c3686)
    fft_3674 = fourier_stats(lift_3674)

    # 7. Persist canonical coordinate files inside r2_p4_w23/
    coord_text = "".join(" ".join(str(x) for x in p) + "\n" for p in lift_3674)
    coord_path = HERE / "witness_p4_w09_d7_3674.txt"
    coord_path.write_text(coord_text, encoding="utf-8")

    ids_7 = sorted(
        int(sum(p[i] * int(POWS7[i]) for i in range(7)))
        for p in lift_3674
    )
    ids_text = "".join(f"{vid}\n" for vid in ids_7)
    ids_path = HERE / "witness_p4_w09_d7_3674_ids.txt"
    ids_path.write_text(ids_text, encoding="utf-8")

    st70_text = "".join(" ".join(str(x) for x in p) + "\n" for p in st70_pts)
    st70_path = HERE / "st70_k5_w5_3670_bfs.txt"
    st70_path.write_text(st70_text, encoding="utf-8")

    # Reload persisted file from disk and re-verify SHA-256 + zero conflicts
    reloaded = load_txt(coord_path)
    assert reloaded == lift_3674
    reloaded_sha = sha256_bytes(coord_path.read_bytes())
    ids_sha = sha256_bytes(ids_path.read_bytes())
    st70_file_sha = sha256_bytes(st70_path.read_bytes())

    # Record hashes of all 6 bipartite k=5 states in W5_3670's component for provenance
    k5_states_catalog = [
        {
            "bfs_index": idx,
            "sha256": sha256_pts(sorted(c5(v) for v in st)),
            "num_bipartite_colorings": len(cols),
            "min_forb_size": min(
                sum(
                    1
                    for v in range(N5)
                    if any(v == q or is_adj(c5(v), c5(q)) for q in p1)
                    and any(v == q or is_adj(c5(v), c5(q)) for q in p2)
                )
                for _, p1, p2 in cols
            ) if idx == st70_idx else None,
        }
        for idx, st, _, _, cols in k5_70
    ]

    # Exact rate
    M_val = len(lift_3674)
    rate_val = M_val ** (1.0 / 7.0)

    out = {
        "agent": "r2_p4_w23",
        "pod": "pod4_witness",
        "audit_target": "p4_w09 claimed d=7 M=3674 witness",
        "verdict": "REPRODUCED_VERIFIED_AND_PERSISTED",
        "elapsed_seconds": round(time.time() - t0, 3),
        "source_inputs": {
            "d7_func_3670": {"path": str(P_3670.relative_to(REPO)), "M": len(c3670), "sha256": sha256_bytes(P_3670.read_bytes())},
            "d7_3686": {"path": str(P_3686.relative_to(REPO)), "M": len(c3686), "sha256": sha256_bytes(P_3686.read_bytes())},
            "d5_367": {"path": str(P_367.relative_to(REPO)), "M": len(W367_pts), "sha256": sha256_pts(W367_pts)},
        },
        "reproduction_provenance": {
            "W5_3670_component_states": len(states_70),
            "W5_3670_all_k_hist": {str(k): v for k, v in sorted(all_k_70.items())},
            "W5_3670_bipartite_k_hist": {str(k): v for k, v in sorted(bip_k_70.items())},
            "st70_bfs_index": st70_idx,
            "st70_sha256": st70_sha,
            "st70_d5_pure_python_check": st70_check_a,
            "st70_multi_target_pairs": multi_target_pairs,
            "k5_states_catalog": k5_states_catalog,
            "selected_cmask": best_cm,
            "selected_forb_size": best_forb_size,
            "P_70_coords": [list(c5(v)) for v in P_70],
            "P1_70_coords": [list(c5(v)) for v in P1_70],
            "P2_70_coords": [list(c5(v)) for v in P2_70],
            "p4_w09_expected_twist_g": expected_wg70,
            "reproduced_twist_g": wg70,
            "exact_twist_match": exact_twist_match,
            "fft_min_d": w70_info["min_d"],
            "exact_no_fft_N1_size": n1_sz,
            "exact_no_fft_N2_size": n2_sz,
            "exact_no_fft_overlap_d": d_exact,
            "exact_overlap_vertices_in_WB": [list(p) for p in d_inter],
            "size_identity": f"8*(367-5) + 2*(367-{d_exact}) + 10*5 = {expected_M} = 3670 + 2*(5-{d_exact})",
            "block_sizes": {
                "A_core": len(A_core_70),
                "B_core": len(B_core_70),
                "f_set": len(f_70),
                "P_70": len(P_70),
                "P1_70": len(P1_70),
                "P2_70": len(P2_70),
            },
            "all_colorings_of_st70_fft_scan": col_summary,
            "best_across_all_st70_colorings": best_across_cols,
        },
        "triple_verification_from_disk": {
            "method_a": ver_a,
            "method_b": ver_b,
            "method_c": ver_c,
        },
        "persisted_files": {
            "coords_txt": {"file": coord_path.name, "M": len(reloaded), "sha256": reloaded_sha},
            "ids_txt": {"file": ids_path.name, "M": len(ids_7), "sha256": ids_sha},
            "st70_bfs_txt": {"file": st70_path.name, "M": len(st70_pts), "sha256": st70_file_sha},
        },
        "invariants_3674": {
            "M": M_val,
            "d": 7,
            "rate": round(rate_val, 15),
            "theta_c7_gap": round(3.3176672073940954 - rate_val, 15),
            "delta_vs_3670": M_val - 3670,
            "delta_vs_3686": M_val - 3686,
            "distinct_x0123": len(map4_3674),
            "x6_is_pure_function_of_x0123": multi_x0123 == 0,
            "multi_valued_x0123_count": multi_x0123,
            "any_coord_is_function_of_other_6": func_checks,
            "fiber_size_hist_on_x5_x6": fib52_hist,
            "occupied_x5_x6_fibers": len(fib52_3674),
            "overlap_with_staged_3670": len(set_3674 & set_3670),
            "overlap_with_staged_3686": len(set_3674 & set_3686),
            "slice_hist_3674": slices_3674,
            "same_slice_multiset_as_3670": sorted(slices_3674["sorted_per_coord"]) == sorted(slices_3670["sorted_per_coord"]),
            "same_slice_multiset_as_3686": sorted(slices_3674["sorted_per_coord"]) == sorted(slices_3686["sorted_per_coord"]),
            "fourier_3674": fft_3674,
        },
    }

    (HERE / "output.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "verdict": out["verdict"],
        "elapsed_seconds": out["elapsed_seconds"],
        "st70_bfs_index": st70_idx,
        "st70_sha256": st70_sha[:16],
        "selected_cmask": best_cm,
        "exact_twist_match": exact_twist_match,
        "reproduced_twist_g": wg70,
        "exact_no_fft_overlap_d": d_exact,
        "M": M_val,
        "rate": round(rate_val, 15),
        "conflicts_a_b_c": [ver_a["conflicts"], ver_b["conflicts"], ver_c["conflicts"]],
        "min_pairwise_linf": ver_c["min_pairwise_linf"],
        "uncovered_vertices": ver_b["uncovered_vertices"],
        "is_maximal": ver_b["is_maximal"],
        "coords_sha256": reloaded_sha[:16],
        "multi_valued_x0123_count": multi_x0123,
        "best_across_all_st70_colorings_M": best_across_cols["implied_M"],
        "overlap_3670": len(set_3674 & set_3670),
        "overlap_3686": len(set_3674 & set_3686),
    }, indent=2))


if __name__ == "__main__":
    main()
