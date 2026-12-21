#!/usr/bin/env python3
"""Batched float32 rfftn sweep over all D14^5 x S5 symmetries x Z_7^5 shifts x all valid (s0,s2) splits."""
import itertools
import json
import sys
import time
from pathlib import Path
import numpy as np
from scipy.fft import rfftn, irfftn

Q = 7
D = 5
N = Q ** D
POW = np.array([Q ** (D - 1 - j) for j in range(D)], dtype=np.int32)
OFFS = np.array(
    np.meshgrid([-1, 0, 1], [-1, 0, 1], [-1, 0, 1], [-1, 0, 1], [-1, 0, 1], indexing="ij"),
    dtype=np.int8,
).reshape(D, -1).T


def decode(x: int) -> tuple[int, ...]:
    v = []
    for _ in range(D):
        v.append(x % Q)
        x //= Q
    return tuple(reversed(v))


def get_all_splits(W_path: Path):
    W = np.loadtxt(W_path, dtype=np.int8)
    cnt = np.zeros(N, dtype=np.int16)
    for p in W:
        cnt[((p[None, :] + OFFS) % Q) @ POW] += 1
    u_list, v_list = [], []
    for p in W:
        idx = ((p[None, :] + OFFS) % Q) @ POW
        freed = [int(x) for x in idx[cnt[idx] == 1]]
        me = int(p @ POW)
        alts = [x for x in freed if x != me]
        if alts:
            u_list.append(me)
            v_list.append(alts[0])
    m = len(u_list)

    def adj(a: int, b: int) -> bool:
        pa, pb = decode(a), decode(b)
        return max(min(abs(pa[i] - pb[i]), Q - abs(pa[i] - pb[i])) for i in range(D)) <= 1

    # Drop any cross u_i-v_j conflicts
    alive = [True] * m
    for i in range(m):
        if not alive[i]:
            continue
        for j in range(i + 1, m):
            if alive[j] and (adj(u_list[i], v_list[j]) or adj(u_list[j], v_list[i])):
                alive[j] = False
    u_list = [u_list[i] for i in range(m) if alive[i]]
    v_list = [v_list[i] for i in range(m) if alive[i]]
    m = len(u_list)

    g = [[] for _ in range(m)]
    for i in range(m):
        for j in range(i + 1, m):
            if adj(v_list[i], v_list[j]):
                g[i].append(j)
                g[j].append(i)
    comp = [-1] * m
    ccol = [-1] * m
    keep = [True] * m
    nc = 0
    for s in range(m):
        if not keep[s] or comp[s] != -1:
            continue
        comp[s] = nc
        ccol[s] = 0
        stk = [s]
        while stk:
            x = stk.pop()
            for y in g[x]:
                if not keep[y]:
                    continue
                if comp[y] == -1:
                    comp[y] = nc
                    ccol[y] = 1 - ccol[x]
                    stk.append(y)
                elif comp[y] == nc and ccol[y] == ccol[x]:
                    keep[y] = False
        nc += 1
    u_list = [u_list[i] for i in range(m) if keep[i]]
    v_list = [v_list[i] for i in range(m) if keep[i]]
    t_comp = [comp[i] for i in range(m) if keep[i]]
    ccol = [ccol[i] for i in range(m) if keep[i]]
    cmap = {}
    comp = []
    for c in t_comp:
        if c not in cmap:
            cmap[c] = len(cmap)
        comp.append(cmap[c])
    nc = len(cmap)
    m = len(u_list)

    def mk_cov(x: int) -> np.ndarray:
        p = np.array(decode(x), dtype=np.int8)
        mm = np.zeros(N, dtype=bool)
        mm[((p[None, :] + OFFS) % Q) @ POW] = True
        return mm

    cu = [mk_cov(u) for u in u_list]
    cv = [mk_cov(v) for v in v_list]
    out = []
    for t in range(1 << (nc - 1)):
        m0 = np.zeros(N, dtype=bool)
        m2 = np.zeros(N, dtype=bool)
        s0, s2 = [], []
        for i in range(m):
            fl = ((t >> comp[i]) & 1) ^ ccol[i]
            if fl:
                m0 |= cv[i]; m2 |= cu[i]; s0.append(v_list[i]); s2.append(u_list[i])
            else:
                m0 |= cu[i]; m2 |= cv[i]; s0.append(u_list[i]); s2.append(v_list[i])
        both = m0 & m2
        out.append((int(both.sum()), both, s0, s2))
    out.sort(key=lambda x: x[0])
    return W, m, u_list, out


def emit_d7(out_path: Path, W: np.ndarray, Wp_x: np.ndarray, s0: list[int], s1: list[int], s2: list[int], both: np.ndarray):
    s1_set = {decode(x) for x in s1}
    B0 = [tuple(int(x) for x in p) for p in W if tuple(int(x) for x in p) not in s1_set]
    W_all = [tuple(int(x) for x in p) for p in W]
    s0_pts = [decode(x) for x in s0]
    s1_pts = [decode(x) for x in s1]
    s2_pts = [decode(x) for x in s2]

    # Exact filter: drop any Wp_x point lying in `both`
    ns0 = np.zeros(N, dtype=bool)
    for x in s0:
        p = np.array(decode(x), dtype=np.int8)
        ns0[((p[None, :] + OFFS) % Q) @ POW] = True
    B1, s3 = [], []
    dropped = 0
    for p in Wp_x:
        idx = int(p @ POW)
        if both[idx]:
            dropped += 1
            continue
        t = tuple(int(x) for x in p)
        if ns0[idx]:
            s3.append(t)
        else:
            B1.append(t)

    lines = []
    def add(cells, pts):
        for r, c in cells:
            for v in pts:
                lines.append(f"{v[0]} {v[1]} {v[2]} {v[3]} {v[4]} {r} {c}\n")
    add([(0,4),(1,1),(1,6),(2,3),(3,5),(5,4),(6,6)], B0)
    add([(4,2)], W_all)
    add([(4,0),(6,1)], B1)
    add([(3,0),(6,2)], s3)
    add([(0,0),(5,0)], s0_pts)
    add([(0,5),(1,3),(3,4),(5,5)], s1_pts)
    add([(2,1),(2,6),(6,3)], s2_pts)
    out_path.write_text("".join(lines))
    return len(lines), dropped


def main():
    w_prim_path = Path(sys.argv[1])
    w_other_path = Path(sys.argv[2])
    out_path = Path(sys.argv[3])
    max_splits = int(sys.argv[4]) if len(sys.argv) > 4 else 16
    target_M = int(sys.argv[5]) if len(sys.argv) > 5 else 3687

    W_prim, k, s1, splits = get_all_splits(w_prim_path)
    splits = splits[:max_splits]
    need_b = (3670 + 2 * k - target_M) // 2
    print(f"Primary={w_prim_path.name} k={k}, Other={w_other_path.name}, splits={len(splits)}, need b<={need_b} for M>={target_M}", flush=True)

    W_other = np.loadtxt(w_other_path, dtype=np.int8)
    fb_all = [np.conj(rfftn(s[1].reshape((Q,) * D).astype(np.float32))) for s in splits]
    perms = list(itertools.permutations(range(D)))
    all_syms = [(perm, sgn) for perm in perms for sgn in range(32)]

    t0 = time.time()
    best_b = 999
    best_M = 0
    best_info = None
    batch_sz = 128

    for start in range(0, len(all_syms), batch_sz):
        batch = all_syms[start : start + batch_sz]
        B = len(batch)
        grids = np.zeros((B, Q, Q, Q, Q, Q), dtype=np.float32)
        for bi, (perm, sgn) in enumerate(batch):
            Ws = W_other[:, perm].copy()
            for j in range(D):
                if (sgn >> j) & 1:
                    Ws[:, j] = (-Ws[:, j]) % Q
            grids[bi, Ws[:, 0], Ws[:, 1], Ws[:, 2], Ws[:, 3], Ws[:, 4]] = 1.0
        fg = rfftn(grids, axes=(1, 2, 3, 4, 5), workers=2)
        for si, fb in enumerate(fb_all):
            corr = irfftn(fg * fb[None, ...], s=(Q,) * D, axes=(1, 2, 3, 4, 5), workers=2)
            # Fast float screen before exact integer check
            mn_f = float(corr.min())
            if mn_f < best_b - 0.5 or (best_b <= need_b + 3 and mn_f < best_b + 0.5):
                cutoff = min(best_b + 0.5, mn_f + 0.6)
                locs = np.argwhere(corr < cutoff)
                if len(locs) > 20:
                    flat = np.argmin(corr)
                    locs = [np.unravel_index(flat, corr.shape)]
                both = splits[si][1]
                for loc in locs:
                    bi = int(loc[0])
                    tx = [int(x) for x in loc[1:]]
                    perm, sgn = batch[bi]
                    Ws = W_other[:, perm].copy()
                    for j in range(D):
                        if (sgn >> j) & 1:
                            Ws[:, j] = (-Ws[:, j]) % Q
                    for j in range(D):
                        Ws[:, j] = (Ws[:, j] - tx[j]) % Q
                    exact_b = int(both[Ws @ POW].sum())
                    if exact_b < best_b:
                        best_b = exact_b
                        best_M = 3670 + 2 * (k - best_b)
                        best_info = (si, perm, sgn, [(-x) % Q for x in tx])
                        print(f"  [batch {start}] NEW BEST b={best_b} -> M={best_M}! info={best_info}", flush=True)
                        if best_M >= target_M:
                            sz, dr = emit_d7(out_path, W_prim, Ws, splits[si][2], s1, splits[si][3], both)
                            print(f"  *** JACKPOT! WROTE {out_path} with M={sz} (dropped={dr}) in {time.time()-t0:.1f}s! ***", flush=True)
                            if exact_b == 0:
                                return
        if (start // batch_sz) % 10 == 0 and start > 0:
            print(f"  progress {start}/{len(all_syms)} ({time.time()-t0:.1f}s), best_b={best_b} (M={best_M})", flush=True)

    print(f"DONE in {time.time()-t0:.1f}s: best_b={best_b} -> M={best_M}, info={best_info}", flush=True)


if __name__ == "__main__":
    main()
