#!/usr/bin/env python3
"""p4_w09: d=7 perturbation from M=3670 pure function graph & exact anatomy of M=3686.

Verifies staged d=7 (M=3670, M=3686) and d=5 (M=367) witnesses to zero conflicts,
derives the exact bipartite defect-split lift theorem M = 3670 + 2(k - d) explaining
3686, explores non-function-graph lifts, layer swaps, and D_14^5 x S_5 affine twists
starting from M=3670, and tests rigidity of both the C_7^2 drop-r templates and the
1-for-1 / MILP ball-repack basins.
"""
from __future__ import annotations

import itertools
import json
import random
import time
from collections import Counter, defaultdict, deque
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[6]
P_3670 = REPO / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt"
P_3686 = REPO / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt"
P_367 = REPO / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"

N5 = 7**5
POWS5 = np.array([7**i for i in range(4, -1, -1)], dtype=np.int32)
SHIFTS5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int32)
COORDS5 = np.zeros((N5, 5), dtype=np.int8)
_tmp = np.arange(N5, dtype=np.int32)
for _i in range(4, -1, -1):
    COORDS5[:, _i] = _tmp % 7
    _tmp //= 7
NBR_TBL5 = np.zeros((N5, len(SHIFTS5)), dtype=np.int32)
for _j, _sh in enumerate(SHIFTS5):
    NBR_TBL5[:, _j] = ((COORDS5.astype(np.int32) + _sh) % 7) @ POWS5

ALL49 = [(x, y) for x in range(7) for y in range(7)]


def load_txt(path: Path) -> np.ndarray:
    pts = []
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append(tuple(int(x) for x in s.split()))
    return np.array(pts, dtype=np.int8)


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


def verify_exact(pts: np.ndarray | list[tuple[int, ...]]) -> dict:
    arr = np.asarray(pts, dtype=np.int64)
    n, d = arr.shape
    uniq = len(set(map(tuple, arr.tolist())))
    pows = np.array([7**i for i in range(d - 1, -1, -1)], dtype=np.int64)
    occ = np.zeros(7**d, dtype=bool)
    occ[arr @ pows] = True
    conflicts = 0
    zero = (0,) * d
    for sh in itertools.product((-1, 0, 1), repeat=d):
        if sh <= zero:
            continue
        conflicts += int(np.sum(occ[((arr + np.array(sh, dtype=np.int64)) % 7) @ pows]))
    return {"M": int(n), "d": int(d), "unique": int(uniq), "conflicts": int(conflicts)}


def apply_g(pts: set[tuple[int, ...]], perm, signs, sh) -> set[tuple[int, ...]]:
    return {tuple((signs[i] * p[perm[i]] + sh[i]) % 7 for i in range(5)) for p in pts}


def flip_axes(arr: np.ndarray, signs: tuple[int, ...]) -> np.ndarray:
    out = arr
    for i, s in enumerate(signs):
        if s == -1:
            out = np.take(out, (0, 6, 5, 4, 3, 2, 1), axis=i)
    return out


def top_fft_modes(S: set[tuple[int, ...]], k: int = 10) -> list[tuple[float, tuple[int, ...]]]:
    grid = np.zeros((7,) * 5, dtype=np.float64)
    for p in S:
        grid[p] = 1.0
    F = np.abs(np.fft.fftn(grid))
    idxs = np.argpartition(F.ravel(), -(k + 1))[-(k + 1) :]
    out = []
    for i in idxs:
        chi = tuple(int(c) for c in np.unravel_index(int(i), (7,) * 5))
        if any(chi):
            out.append((round(float(F[chi]), 3), chi))
    out.sort(reverse=True)
    return out[:k]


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
    best_by_c = {cm: {"min_d": 999, "witness": None} for cm, _ in forb_entries}
    hits_le2 = []
    for perm in itertools.permutations(range(5)):
        Gp = np.transpose(G_F, perm)
        for signs in itertools.product((1, -1), repeat=5):
            Gps_conj = np.conj(flip_axes(Gp, signs))
            for cm, fF in forb_Fs:
                corr = np.fft.ifftn(fF * Gps_conj).real
                mn = int(round(float(corr.min())))
                if mn < best_by_c[cm]["min_d"]:
                    sh = tuple(int(x) for x in np.unravel_index(int(np.argmin(corr)), (7,) * 5))
                    best_by_c[cm] = {
                        "min_d": mn,
                        "witness": {"perm": list(perm), "signs": list(signs), "shift": list(sh)},
                    }
                if mn <= 2:
                    sh = tuple(int(x) for x in np.unravel_index(int(np.argmin(corr)), (7,) * 5))
                    hits_le2.append({"d": mn, "cmask": cm, "perm": list(perm), "signs": list(signs), "shift": list(sh)})
    hits_le2.sort(key=lambda x: (x["d"], x["cmask"], x["perm"], x["signs"]))
    return {"best_by_cmask": best_by_c, "hits_d_le_2_count": len(hits_le2), "hits_d_le_2": hits_le2[:12]}


def l1_dist5(a: tuple[int, ...], b: tuple[int, ...]) -> int:
    return sum(min((a[i] - b[i]) % 7, (b[i] - a[i]) % 7) for i in range(5))


def solve_repack(S_list: list[int], forbidden_mask: np.ndarray | None, drop_set: set[int], tl: float = 3.0) -> dict:
    keep = [v for v in S_list if v not in drop_set]
    blocked = np.zeros(N5, dtype=bool)
    for v in keep:
        blocked[NBR_TBL5[v]] = True
    mask = ~blocked if forbidden_mask is None else (~blocked) & (~forbidden_mask)
    cands = np.where(mask)[0]
    m = len(cands)
    if m < len(drop_set):
        return {"best_size": len(keep), "cands": m, "edges": 0, "sym_diff_half": None}
    pos = np.full(N5, -1, dtype=np.int32)
    for i, v in enumerate(cands):
        pos[v] = i
    rows, cols = [], []
    for i, v in enumerate(cands):
        for j in pos[NBR_TBL5[v]]:
            if j > i:
                rows.append(i)
                cols.append(j)
    ne = len(rows)
    if ne == 0:
        sol = keep + cands.tolist()
        return {"best_size": len(sol), "cands": m, "edges": 0, "sym_diff_half": len(set(sol) ^ set(S_list)) // 2}
    r_idx = np.repeat(np.arange(ne, dtype=np.int32), 2)
    c_idx = np.empty(2 * ne, dtype=np.int32)
    c_idx[0::2] = rows
    c_idx[1::2] = cols
    A = csc_matrix((np.ones(2 * ne, dtype=np.float64), (r_idx, c_idx)), shape=(ne, m))
    res = milp(
        c=-np.ones(m),
        integrality=np.ones(m),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A, ub=np.ones(ne)),
        options={"time_limit": tl},
    )
    if res.x is None:
        return {"best_size": None, "cands": m, "edges": ne, "sym_diff_half": None}
    chosen = [int(cands[i]) for i in range(m) if res.x[i] > 0.5]
    sol = keep + chosen
    return {"best_size": len(sol), "cands": m, "edges": ne, "sym_diff_half": len(set(sol) ^ set(S_list)) // 2}


def c72_drop_r_rigidity() -> dict:
    adj2 = {u: {v for v in ALL49 if v == u or is_adj(u, v)} for u in ALL49}

    def max_indep(allowed: list[tuple[int, int]]) -> tuple[int, list[tuple[int, int]]]:
        n = len(allowed)
        non_adj = [0] * n
        for i in range(n):
            u = allowed[i]
            m = 0
            for j in range(i + 1, n):
                if allowed[j] not in adj2[u]:
                    m |= 1 << j
            non_adj[i] = m
        best = [0, []]

        def bt(cand: int, chosen: list[tuple[int, int]]):
            k = len(chosen)
            if k + cand.bit_count() <= best[0]:
                return
            if cand == 0:
                best[0] = k
                best[1] = chosen
                return
            while cand:
                lsb = cand & -cand
                v = lsb.bit_length() - 1
                cand ^= lsb
                if k + 1 + (cand & non_adj[v]).bit_count() <= best[0]:
                    continue
                bt(cand & non_adj[v], chosen + [allowed[v]])

        bt((1 << n) - 1, [])
        return best[0], best[1]

    I10 = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
    out = {}
    for r in (2, 3, 4, 5):
        best_gain = -999
        best_ex = None
        for drop_idx in itertools.combinations(range(10), r):
            I_sub = [I10[i] for i in range(10) if i not in drop_idx]
            C_B = [I10[i] for i in drop_idx]
            NB = set().union(*(adj2[c] for c in C_B))
            NS = set().union(*(adj2[c] for c in I_sub))
            free = [u for u in ALL49 if u not in NS and u not in C_B]
            if len(free) < r:
                continue
            for C_f in itertools.combinations(free, r):
                if not is_indep(list(C_f)):
                    continue
                NF = set().union(*(adj2[c] for c in C_f))
                allowed = [u for u in ALL49 if u not in (NB & NF)]
                sz, sset = max_indep(allowed)
                gain = sz - (10 - r)
                if gain > best_gain:
                    best_gain = gain
                    best_ex = {
                        "S_size": sz,
                        "C_B": [list(x) for x in C_B],
                        "C_f": [list(x) for x in C_f],
                        "split_both_B_f": [
                            sum(1 for u in sset if u not in NB and u not in NF),
                            sum(1 for u in sset if u in NF and u not in NB),
                            sum(1 for u in sset if u in NB and u not in NF),
                        ],
                    }
        out[f"r={r}"] = {"max_gain_multiplier": best_gain, "formula": f"3670 + {best_gain}*k", "example": best_ex}
    return out


def main() -> None:
    t0 = time.time()
    c3670 = load_txt(P_3670)
    c3686 = load_txt(P_3686)
    with P_367.open("r", encoding="utf-8") as f:
        W367_pts = sorted(tuple(int(x) for x in p) for p in json.load(f)["vertices"])

    v3670 = verify_exact(c3670)
    v3686 = verify_exact(c3686)
    v367 = verify_exact(W367_pts)
    assert v3670["M"] == 3670 and v3670["conflicts"] == 0 and v3670["unique"] == 3670
    assert v3686["M"] == 3686 and v3686["conflicts"] == 0 and v3686["unique"] == 3686
    assert v367["M"] == 367 and v367["conflicts"] == 0 and v367["unique"] == 367

    # 1. Anatomy of 3670
    fib70: dict[tuple[int, int], set[tuple[int, ...]]] = defaultdict(set)
    for r in c3670:
        fib70[(int(r[4]), int(r[5]))].add(tuple(int(r[j]) for j in [0, 1, 2, 3, 6]))
    W5_3670 = fib70[(0, 2)]
    map4 = defaultdict(set)
    for r in c3670:
        map4[tuple(int(r[j]) for j in [0, 1, 2, 3])].add(int(r[6]))
    slides_3670 = {
        str(k): {"size": len(v), "pts": [list(p) for p in sorted(v)]}
        for k, v in sorted(fib70.items())
        if len(v) < 367
    }

    # 2. Anatomy of 3686
    fib86: dict[tuple[int, int], set[tuple[int, ...]]] = defaultdict(set)
    for r in c3686:
        fib86[(int(r[5]), int(r[6]))].add(tuple(int(r[j]) for j in range(5)))
    W_A = fib86[(4, 2)]
    A_core = fib86[(0, 4)]
    m8 = W_A - A_core
    sA = fib86[(0, 0)]
    sB = fib86[(2, 1)]
    M5, M3 = m8 & sA, m8 & sB
    X3, Y5 = sA - m8, sB - m8
    B_core = fib86[(4, 0)]
    f20 = fib86[(3, 0)]
    W_B = B_core | f20
    P1 = M5 | X3
    P2 = M3 | Y5
    N_P1 = {v for v in W_B if any(v == p or is_adj(v, p) for p in P1)}
    N_P2 = {v for v in W_B if any(v == p or is_adj(v, p) for p in P2)}
    assert f20 == N_P1 and len(N_P1 & N_P2) == 0
    S10 = sorted([(0, 0), (0, 5), (1, 3), (2, 1), (2, 6), (3, 4), (4, 2), (5, 0), (5, 5), (6, 3)])
    assert is_indep(S10)
    perm_AB = (3, 0, 2, 4, 1)
    signs_AB = (-1, -1, 1, -1, -1)
    sh_AB = (2, 2, 0, 2, 2)
    gWA = apply_g(W_A, perm_AB, signs_AB, sh_AB)

    # 3. Complete 1-swap BFS components
    states_70 = bfs_1swap_component(idx5_of(sorted(W5_3670)))
    states_A = bfs_1swap_component(idx5_of(sorted(W_A)))
    states_B = bfs_1swap_component(idx5_of(sorted(W_B)))

    def comp_summary(states):
        all_k = Counter(len(bp) for _, bp in states)
        bip_k = Counter()
        for _, bp in states:
            pairs = [(p, qs[0]) for p, qs in sorted(bp.items())]
            if bipartite_colorings(pairs):
                bip_k[len(pairs)] += 1
        return {
            "num_states": len(states),
            "all_k_hist": {str(k): v for k, v in sorted(all_k.items())},
            "bipartite_k_hist": {str(k): v for k, v in sorted(bip_k.items())},
        }

    # 4. Direct lift from W5_3670 (pure function graph -> non-function-graph M=3674!)
    k5_70 = [
        (st, bp)
        for st, bp in states_70
        if len(bp) == 5 and bipartite_colorings([(p, qs[0]) for p, qs in sorted(bp.items())])
    ]
    st70, bp70 = k5_70[0]
    pairs70 = [(p, qs[0]) for p, qs in sorted(bp70.items())]
    cols70 = bipartite_colorings(pairs70)
    forb70 = []
    for cm, p1, p2 in cols70:
        h1 = np.zeros(N5, dtype=bool)
        h2 = np.zeros(N5, dtype=bool)
        for v in p1:
            h1[NBR_TBL5[v]] = True
        for v in p2:
            h2[NBR_TBL5[v]] = True
        forb70.append((cm, (h1 & h2).reshape((7,) * 5).astype(np.float64)))
    best_cm70 = min(forb70, key=lambda x: float(x[1].sum()))
    scan70 = scan_d14_fft(list(st70), [best_cm70])
    w70_info = scan70["best_by_cmask"][best_cm70[0]]
    wg70 = w70_info["witness"]
    _, P1_70, P2_70 = [x for x in cols70 if x[0] == best_cm70[0]][0]
    P_70 = [p for p, _ in pairs70]
    WB_70 = idx5_of(apply_g({c5(v) for v in st70}, tuple(wg70["perm"]), tuple(wg70["signs"]), tuple(wg70["shift"])))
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
    lift_3674 = build_r2_lift(A_core_70, B_core_70, f_70, P_70, P1_70, P2_70)
    v_lift_3674 = verify_exact(lift_3674)
    assert v_lift_3674["conflicts"] == 0 and v_lift_3674["M"] == 3670 + 2 * (5 - w70_info["min_d"])

    # 5. Exact W_A basin x W_B basin bipartite scan
    B_mat = np.zeros((len(states_B), N5), dtype=np.float32)
    for jb, (stB, _) in enumerate(states_B):
        B_mat[jb, list(stB)] = 1.0
    best_AB = {"M": 0}
    hits_3686 = 0
    for ia, (stA, bpA) in enumerate(states_A):
        pairsA = [(p, qs[0]) for p, qs in sorted(bpA.items())]
        colsA = bipartite_colorings(pairsA)
        k = len(pairsA)
        for cm, p1, p2 in colsA:
            h1 = np.zeros(N5, dtype=bool)
            h2 = np.zeros(N5, dtype=bool)
            for v in p1:
                h1[NBR_TBL5[v]] = True
            for v in p2:
                h2[NBR_TBL5[v]] = True
            ds = B_mat @ (h1 & h2).astype(np.float32)
            jb = int(np.argmin(ds))
            md = int(round(float(ds[jb])))
            M = 3670 + 2 * (k - md)
            if M == 3686:
                hits_3686 += 1
            if M > best_AB["M"]:
                best_AB = {"M": M, "ia": ia, "jb": jb, "k": k, "d": md, "cmask": cm}

    # 6. Midpoint st31 (k=10): verify exact Z_5 action on P,Q + full 64.5M D_14^5 x S_5 scan on 4 orbit reps
    st31, bp31 = states_A[31]
    stB3, _ = states_B[3]
    pairs31 = [(p, qs[0]) for p, qs in sorted(bp31.items())]
    cols31 = bipartite_colorings(pairs31)
    p31_pts = {c5(p) for p, _ in pairs31}
    q31_pts = {c5(q) for _, q in pairs31}
    st31_pts = {c5(v) for v in st31}
    sig = lambda x: ((x[1] + 2) % 7, (x[2] + 5) % 7, (x[3] + 2) % 7, (x[4] + 5) % 7, (-x[0] + 4) % 7)
    z5_check = {
        "P_preserved": f"{len({sig(p) for p in p31_pts} & p31_pts)}/10",
        "Q_preserved": f"{len({sig(q) for q in q31_pts} & q31_pts)}/10",
        "st31_preserved": f"{len({sig(x) for x in st31_pts} & st31_pts)}/367",
    }
    forb31 = {}
    for cm, p1, p2 in cols31:
        h1 = np.zeros(N5, dtype=bool)
        h2 = np.zeros(N5, dtype=bool)
        for v in p1:
            h1[NBR_TBL5[v]] = True
        for v in p2:
            h2[NBR_TBL5[v]] = True
        forb31[cm] = (h1 & h2).reshape((7,) * 5).astype(np.float64)
    orbit_reps = [0, 2, 3, 10]
    scan31 = scan_d14_fft(list(st31), [(c, forb31[c]) for c in orbit_reps])

    # 7. HiGHS MILP ball-repack on stB3 collisions (cmask=3,7,12,13,15) and on W5_3670
    milp_stB3 = []
    for cm in (3, 7, 12, 13, 15):
        forb_flat = forb31[cm].ravel() > 0.5
        bad_vs = [int(v) for v in stB3 if forb_flat[v]]
        bv = bad_vs[0]
        bc = c5(bv)
        dists = sorted((l1_dist5(bc, c5(u)), u) for u in stB3)
        for K in (30, 45):
            drop = {u for _, u in dists[:K]}
            r = solve_repack(list(stB3), forb_flat, drop, tl=3.0)
            r.update({"cmask": cm, "bv": list(bc), "K": K})
            milp_stB3.append(r)

    rng = random.Random(2026)
    W70_list = idx5_of(sorted(W5_3670))
    milp_W70 = []
    for trial in range(6):
        ctr = c5(W70_list[rng.randrange(len(W70_list))])
        dists = sorted((l1_dist5(ctr, c5(u)), u) for u in W70_list)
        K = 35 if trial < 3 else 45
        drop = {u for _, u in dists[:K]}
        r = solve_repack(W70_list, None, drop, tl=3.0)
        r.update({"trial": trial, "K": K})
        milp_W70.append(r)

    # 8. C_7^2 drop-r template rigidity
    c72_rigidity = c72_drop_r_rigidity()

    out = {
        "agent": "p4_w09",
        "elapsed_seconds": round(time.time() - t0, 3),
        "verified_staged_witnesses": {
            "d7_func_3670": v3670,
            "d7_3686": v3686,
            "d5_367": v367,
        },
        "anatomy_3670": {
            "x6_is_pure_function_of_x0123": all(len(v) == 1 for v in map4.values()),
            "distinct_x0123": len(map4),
            "W5_3670_top_fft": top_fft_modes(W5_3670, 6),
            "slides_from_pure_product": slides_3670,
            "component": comp_summary(states_70),
        },
        "anatomy_3686": {
            "block_sizes": {
                "A_core": len(A_core),
                "B_core": len(B_core),
                "f20": len(f20),
                "M5": len(M5),
                "M3": len(M3),
                "X3": len(X3),
                "Y5": len(Y5),
            },
            "f20_equals_N_WB_of_P1": f20 == N_P1,
            "N_WB_P1_size": len(N_P1),
            "N_WB_P2_size": len(N_P2),
            "N_WB_overlap": len(N_P1 & N_P2),
            "S10_independent_in_C7_sq": is_indep(S10),
            "g_WA_to_WB": {
                "perm": list(perm_AB),
                "signs": list(signs_AB),
                "shift": list(sh_AB),
                "overlap": len(gWA & W_B),
                "in_gWA_not_WB": [list(p) for p in sorted(gWA - W_B)],
                "in_WB_not_gWA": [list(p) for p in sorted(W_B - gWA)],
            },
            "W_A_top_fft": top_fft_modes(W_A, 6),
            "W_B_top_fft": top_fft_modes(W_B, 6),
            "component_WA": comp_summary(states_A),
            "component_WB": comp_summary(states_B),
            "best_WA_x_WB_basin": best_AB,
            "hits_3686_in_basin_scan": hits_3686,
        },
        "direct_lift_from_W5_3670": {
            "k": 5,
            "min_d_over_all_64_5M_D14xS5": w70_info["min_d"],
            "twist_g": wg70,
            "verified_d7_lift": v_lift_3674,
            "gain_over_3670": v_lift_3674["M"] - 3670,
        },
        "st31_midpoint_rigidity": {
            "z5_map_check": z5_check,
            "full_64_5M_D14xS5_scan_orbit_reps": scan31,
            "milp_ball_repack_stB3": milp_stB3,
        },
        "W5_3670_milp_ball_repack": milp_W70,
        "C7_sq_drop_r_template_rigidity": c72_rigidity,
    }
    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": "ok",
        "elapsed_seconds": out["elapsed_seconds"],
        "v3670": v3670,
        "v3686": v3686,
        "lift_from_W5_3670": v_lift_3674,
        "best_WA_x_WB_basin": best_AB,
        "st31_scan_min_d": {str(k): v["min_d"] for k, v in scan31["best_by_cmask"].items()},
        "st31_hits_d_le_2": scan31["hits_d_le_2_count"],
        "milp_stB3_max_size": max(r["best_size"] for r in milp_stB3),
        "milp_W70_max_size": max(r["best_size"] for r in milp_W70),
        "milp_W70_new_codes": sum(1 for r in milp_W70 if r["sym_diff_half"] and r["sym_diff_half"] > 1),
    }, indent=2))


if __name__ == "__main__":
    main()
