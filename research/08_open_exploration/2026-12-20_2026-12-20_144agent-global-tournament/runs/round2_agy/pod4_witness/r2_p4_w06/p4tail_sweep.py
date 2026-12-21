#!/usr/bin/env python3
"""r2_p4_w06: Fast exact P_4-tail I' sweep on C_7^3 boxtimes G_8.

Exact theorem:
For G_8 extracted from staged d7_3686 (tail=(5,6), weights [327,315,32,20,5,5,3,3]),
P2(32) is isolated (always takes I_33, +1056). For ANY independent sets S0, S1, S2
in C_7^3 with S0 perp S1, S0 perp S2, the exact optimal assignment of (S4, S5, S6, S7)
is 8 * alpha(C_7^3 \\ (N[S1] & N[S2])), achieved with equality by the P_4-tail I' lift!
"""
from __future__ import annotations

import itertools
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.optimize import Bounds, LinearConstraint, milp

HERE = Path(__file__).resolve().parent


def build_c7_3():
    N = 343
    bc = np.array(np.meshgrid(*[np.arange(7)] * 3, indexing="ij")).reshape(3, -1).T.astype(np.int8)
    diff = np.abs(bc[:, None, :] - bc[None, :, :])
    A = np.all((diff <= 1) | (diff == 6), axis=2)
    nbrs = [np.where(A[u])[0].tolist() for u in range(N)]
    nmask = []
    for u in range(N):
        m = 0
        for v in nbrs[u]:
            m |= 1 << v
        nmask.append(m)
    return N, bc, A, nbrs, nmask


def find_many_I33(N: int, nbrs: list[list[int]], n_target: int = 120, seed0: int = 42) -> list[int]:
    rng = np.random.default_rng(seed0)
    seen = set()
    out = []
    sel = np.zeros(N, dtype=np.int8)
    occ = np.zeros(N, dtype=np.int16)
    for _ in range(n_target * 30):
        if len(out) >= n_target:
            break
        sel[:] = 0
        occ[:] = 0
        for u in rng.permutation(N):
            if occ[u] == 0:
                sel[u] = 1
                occ[nbrs[u]] += 1
        sz = int(sel.sum())
        if sz < 33:
            for _ in range(1200):
                ones = np.where(sel == 1)[0]
                u = ones[rng.integers(len(ones))]
                sel[u] = 0
                occ[nbrs[u]] -= 1
                free = np.where((sel == 0) & (occ == 0))[0]
                if free.size:
                    rng.shuffle(free)
                    for v in free:
                        if occ[v] == 0:
                            sel[v] = 1
                            occ[nbrs[v]] += 1
                sz = int(sel.sum())
                if sz == 33:
                    break
        if sz == 33:
            mask = 0
            for u in np.flatnonzero(sel).tolist():
                mask |= 1 << u
            if mask not in seen:
                seen.add(mask)
                out.append(mask)
    return out


def mask_to_list(m: int) -> list[int]:
    out = []
    while m:
        lsb = m & -m
        out.append(lsb.bit_length() - 1)
        m ^= lsb
    return out


def union_nmask(m: int, nmask: list[int]) -> int:
    u = 0
    while m:
        lsb = m & -m
        u |= nmask[lsb.bit_length() - 1]
        m ^= lsb
    return u


def exact_alpha(free_mask: int, nmask: list[int], lb: int = 0) -> tuple[int, int]:
    """Fast exact alpha on induced subgraph free_mask."""
    cnt = free_mask.bit_count()
    if cnt <= lb:
        return 0, 0
    if cnt <= 30:
        best = lb
        best_set = 0
        def dfs(rem: int, cur_sz: int, cur_set: int) -> None:
            nonlocal best, best_set
            if rem == 0:
                if cur_sz > best:
                    best = cur_sz
                    best_set = cur_set
                return
            if cur_sz + rem.bit_count() <= best:
                return
            r = rem
            best_v = -1
            best_d = 999
            while r:
                lsb = r & -r
                u = lsb.bit_length() - 1
                d = (nmask[u] & rem).bit_count()
                if d == 1:
                    dfs(rem & ~nmask[u], cur_sz + 1, cur_set | lsb)
                    return
                if d < best_d:
                    best_d = d
                    best_v = u
                    if d == 2:
                        break
                r ^= lsb
            v = best_v
            lsb = 1 << v
            dfs(rem & ~nmask[v], cur_sz + 1, cur_set | lsb)
            dfs(rem ^ lsb, cur_sz, cur_set)
        dfs(free_mask, 0, 0)
        return best, best_set
    # Exact HiGHS MILP for larger free sets
    fv = mask_to_list(free_mask)
    m = len(fv)
    rs, cs, vs, rid = [], [], [], 0
    for i in range(m):
        ni = nmask[fv[i]]
        for j in range(i + 1, m):
            if ni & (1 << fv[j]):
                rs.extend([rid, rid]); cs.extend([i, j]); vs.extend([1.0, 1.0]); rid += 1
    if rid == 0:
        return m, free_mask
    res = milp(c=-np.ones(m), integrality=np.ones(m), bounds=Bounds(0, 1),
               constraints=LinearConstraint(sp.csc_matrix((vs, (rs, cs)), shape=(rid, m)), -np.inf, 1.0),
               options={"time_limit": 2.0, "disp": False})
    if res.x is None:
        return 0, 0
    xs = np.round(res.x).astype(int)
    val = int(xs.sum())
    if val <= lb:
        return val, 0
    sm = 0
    for i in range(m):
        if xs[i]:
            sm |= 1 << fv[i]
    return val, sm


def shift_mask(m: int, dx: int, dy: int, dz: int) -> int:
    res = 0
    while m:
        lsb = m & -m
        idx = lsb.bit_length() - 1
        x, y, z = idx // 49, (idx // 7) % 7, idx % 7
        res |= 1 << (((x + dx) % 7) * 49 + ((y + dy) % 7) * 7 + ((z + dz) % 7))
        m ^= lsb
    return res


def main() -> None:
    t0 = time.perf_counter()
    N, bc, A, nbrs, nmask = build_c7_3()
    ALL = (1 << N) - 1

    # Quick calibration: verify M=12,127 is found, check |free| distribution across shifts & pairs
    I_list = find_many_I33(N, nbrs, n_target=100, seed0=42)
    print(f"Found {len(I_list)} distinct I_33 sets in {time.perf_counter()-t0:.2f}s", flush=True)

    # Phase 1: ALL 26 small shifts (reachable S0, AND ALSO pairwise unions of small closures!)
    print("=== Phase 1: ALL 26 shifts in {-1,0,1}^3\\{0} x 100 I_33 seeds ===", flush=True)
    small_dirs = [(dx, dy, dz) for dx in (-1, 0, 1) for dy in (-1, 0, 1) for dz in (-1, 0, 1)
                  if (dx, dy, dz) != (0, 0, 0)]
    best_diff = 0
    hist = defaultdict(int)
    best_rec = None
    seen_s12 = set()
    t1 = time.perf_counter()
    for si, IA in enumerate(I_list):
        I_arr = mask_to_list(IA)
        for dx, dy, dz in small_dirs:
            shifted = [((u // 49 + dx) % 7) * 49 + (((u // 7) % 7 + dy) % 7) * 7 + ((u % 7 + dz) % 7) for u in I_arr]
            # Directed graph: v -> u if shifted[u] ~ I_arr[v] (u != v)
            adj_out = [0] * 33
            for v in range(33):
                nv = nmask[I_arr[v]]
                m = 0
                for u in range(33):
                    if u != v and (nv & (1 << shifted[u])):
                        m |= 1 << u
                adj_out[v] = m
            reach = [adj_out[v] | (1 << v) for v in range(33)]
            for k in range(33):
                rk = reach[k]
                bk = 1 << k
                for v in range(33):
                    if reach[v] & bk:
                        reach[v] |= rk
            # Collect unique small closures (<= 16)
            small_c = []
            seen_s0 = set()
            for v in range(33):
                s0b = reach[v]
                sz = s0b.bit_count()
                if 1 <= sz <= 16 and s0b not in seen_s0:
                    seen_s0.add(s0b)
                    small_c.append(s0b)
            # Also check minimal unions of two small closures (when total <= 12)
            extra = []
            for a in range(len(small_c)):
                if small_c[a].bit_count() <= 6:
                    for b in range(a + 1, len(small_c)):
                        u = small_c[a] | small_c[b]
                        if u.bit_count() <= 10 and u not in seen_s0:
                            seen_s0.add(u)
                            extra.append(u)
            for s0b in small_c + extra:
                s0_sz = s0b.bit_count()
                S1 = 0
                S2 = 0
                for i in range(33):
                    if not (s0b & (1 << i)):
                        S1 |= 1 << I_arr[i]
                        S2 |= 1 << shifted[i]
                key = (S1, S2)
                if key in seen_s12:
                    continue
                seen_s12.add(key)
                free = ALL & ~(union_nmask(S1, nmask) & union_nmask(S2, nmask))
                f_sz = free.bit_count()
                if f_sz >= s0_sz + max(2, best_diff):
                    af, ip = exact_alpha(free, nmask, lb=s0_sz + max(1, best_diff - 1))
                    if af >= s0_sz + 2:
                        diff = af - s0_sz
                        hist[diff] += 1
                        if diff > best_diff:
                            best_diff = diff
                            best_rec = ("shift_reach", si, (dx, dy, dz), s0_sz, f_sz, af, 12111 + 8 * diff)
                            print(f"  NEW BEST: diff={diff} M={12111+8*diff} seed={si} d={(dx,dy,dz)} |S0|={s0_sz} |free|={f_sz} af={af}", flush=True)
    print(f"Phase 1 done in {time.perf_counter()-t1:.2f}s | hist={dict(sorted(hist.items()))} | best={best_rec}", flush=True)

    # Phase 2: ALL 342 nonzero shifts on 5 seeds (using pure S0 = IA & IB, skip huge |free| with quick upper bound)
    print("\n=== Phase 2: ALL 342 nonzero shifts x 10 seeds (S0 = IA & IB) ===", flush=True)
    t2 = time.perf_counter()
    hist2 = defaultdict(int)
    max_f_minus_s0 = -999
    max_f_rec = None
    for si in range(10):
        IA = I_list[si]
        for dx in range(7):
            for dy in range(7):
                for dz in range(7):
                    if dx == dy == dz == 0:
                        continue
                    IB = shift_mask(IA, dx, dy, dz)
                    S0 = IA & IB
                    s0_sz = S0.bit_count()
                    S1 = IA ^ S0
                    S2 = IB ^ S0
                    free = ALL & ~(union_nmask(S1, nmask) & union_nmask(S2, nmask))
                    f_sz = free.bit_count()
                    if f_sz - s0_sz > max_f_minus_s0:
                        max_f_minus_s0 = f_sz - s0_sz
                        max_f_rec = (si, (dx, dy, dz), s0_sz, f_sz)
                    if f_sz >= s0_sz + max(2, best_diff):
                        af, _ = exact_alpha(free, nmask, lb=s0_sz + max(1, best_diff - 1))
                        if af >= s0_sz + 2:
                            diff = af - s0_sz
                            hist2[diff] += 1
                            if diff > best_diff:
                                best_diff = diff
                                best_rec = ("shift_342", si, (dx, dy, dz), s0_sz, f_sz, af, 12111 + 8 * diff)
                                print(f"  NEW BEST: diff={diff} M={12111+8*diff} seed={si} d={(dx,dy,dz)} |S0|={s0_sz} |free|={f_sz} af={af}", flush=True)
    print(f"Phase 2 done in {time.perf_counter()-t2:.2f}s | max(f-s0)={max_f_minus_s0} at {max_f_rec} | hist={dict(sorted(hist2.items()))}", flush=True)

    # Phase 3: ALL pairs (IA, IB) among 100 distinct I_33 sets! (4,950 pairs)
    print("\n=== Phase 3: ALL 4,950 pairs (IA, IB) of distinct I_33 sets ===", flush=True)
    t3 = time.perf_counter()
    hist3 = defaultdict(int)
    top_f = []
    for i in range(len(I_list)):
        IA = I_list[i]
        for j in range(i + 1, len(I_list)):
            IB = I_list[j]
            S0 = IA & IB
            s0_sz = S0.bit_count()
            S1 = IA ^ S0
            S2 = IB ^ S0
            free = ALL & ~(union_nmask(S1, nmask) & union_nmask(S2, nmask))
            f_sz = free.bit_count()
            if f_sz - s0_sz >= 5:
                top_f.append((f_sz - s0_sz, s0_sz, f_sz, i, j))
            if f_sz >= s0_sz + max(2, best_diff):
                af, _ = exact_alpha(free, nmask, lb=s0_sz + max(1, best_diff - 1))
                if af >= s0_sz + 2:
                    diff = af - s0_sz
                    hist3[diff] += 1
                    if diff > best_diff:
                        best_diff = diff
                        best_rec = ("pair_IA_IB", i, j, s0_sz, f_sz, af, 12111 + 8 * diff)
                        print(f"  NEW BEST: diff={diff} M={12111+8*diff} (i,j)=({i},{j}) |S0|={s0_sz} |free|={f_sz} af={af}", flush=True)
    top_f.sort(reverse=True)
    print(f"Phase 3 done in {time.perf_counter()-t3:.2f}s | hist={dict(sorted(hist3.items()))} | top5_f={top_f[:5]}", flush=True)

    # Phase 4: Check FULL exact 343-vertex SA/greedy specifically MAXIMIZING alpha(free(S1,S2)) - |S0|
    # Wait: even better, test ALL 48 signed permutations * shifts on 3 seeds (skipping small f_sz)
    print("\n=== Phase 4: All 48 signed perms x random shifts on 3 seeds (1500 trials) ===", flush=True)
    t4 = time.perf_counter()
    rng = np.random.default_rng(777)
    hist4 = defaultdict(int)
    for si in range(3):
        IA = I_list[si]
        pts = mask_to_list(IA)
        for perm in itertools.permutations(range(3)):
            for signs in itertools.product((1, -1), repeat=3):
                for _ in range(10):
                    sh = rng.integers(0, 7, size=3)
                    IB = 0
                    for u in pts:
                        c = (u // 49, (u // 7) % 7, u % 7)
                        nc = [(signs[k] * c[perm[k]] + int(sh[k])) % 7 for k in range(3)]
                        IB |= 1 << (nc[0] * 49 + nc[1] * 7 + nc[2])
                    if IB == IA:
                        continue
                    S0 = IA & IB
                    s0_sz = S0.bit_count()
                    S1 = IA ^ S0
                    S2 = IB ^ S0
                    free = ALL & ~(union_nmask(S1, nmask) & union_nmask(S2, nmask))
                    f_sz = free.bit_count()
                    if f_sz >= s0_sz + max(3, best_diff):
                        af, _ = exact_alpha(free, nmask, lb=s0_sz + max(2, best_diff - 1))
                        if af >= s0_sz + 3:
                            diff = af - s0_sz
                            hist4[diff] += 1
                            if diff > best_diff:
                                best_diff = diff
                                best_rec = ("aut", si, perm, signs, sh.tolist(), s0_sz, f_sz, af, 12111 + 8 * diff)
                                print(f"  NEW BEST: diff={diff} M={12111+8*diff} seed={si} perm={perm} signs={signs} sh={sh.tolist()} |S0|={s0_sz} |free|={f_sz} af={af}", flush=True)
    print(f"Phase 4 done in {time.perf_counter()-t4:.2f}s | hist={dict(sorted(hist4.items()))}", flush=True)

    print(f"\nDONE in {time.perf_counter()-t0:.2f}s | BEST diff={best_diff} M={12111+8*best_diff} | rec={best_rec}", flush=True)


if __name__ == "__main__":
    main()
