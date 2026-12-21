#!/usr/bin/env python3
"""Exact local-rigidity audit, Twin-Pair decomposition, HiGHS LNS, and C LNS/SA
starting from staged d=7 witness_wa_c2_d7_from3686.txt (M=3686, targeting >=3687).

Run from repo root or anywhere:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import collections
import json
import math
import os
import pathlib
import subprocess
import tempfile
import time
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

HERE = pathlib.Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[6]
WITNESS_PATH = REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt"
W5_PATH = REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"
OUT_JSON = HERE / "output.json"

POW7 = (7 ** np.arange(6, -1, -1)).astype(np.int32)
SHIFTS7 = np.indices((3,) * 7).reshape(7, -1).T - 1
POW5 = (7 ** np.arange(4, -1, -1)).astype(np.int32)
SHIFTS5 = np.indices((3,) * 5).reshape(5, -1).T - 1
V7 = 7 ** 7
V5 = 7 ** 5


def decode_k(idx, k: int) -> np.ndarray:
    arr = np.asarray(idx, dtype=np.int32)
    out = np.empty((len(arr), k), dtype=np.int8)
    x = arr.copy()
    for j in range(k - 1, -1, -1):
        out[:, j] = x % 7
        x //= 7
    return out


def adj2(u, v) -> bool:
    return min(abs(u[0] - v[0]), 7 - abs(u[0] - v[0])) <= 1 and min(abs(u[1] - v[1]), 7 - abs(u[1] - v[1])) <= 1


def adj5(u, v) -> bool:
    return all(min(abs(u[i] - v[i]), 7 - abs(u[i] - v[i])) <= 1 for i in range(5))


def dist5(u, v) -> int:
    return max(min(abs(u[j] - v[j]), 7 - abs(u[j] - v[j])) for j in range(5))


def count_conflicts(coords: np.ndarray) -> int:
    n = len(coords)
    conf = 0
    for i in range(n):
        d = np.abs(coords[i + 1:] - coords[i])
        d = np.minimum(d, 7 - d)
        conf += int(np.all(d <= 1, axis=1).sum())
    return conf


def has_indep_k(coords: np.ndarray, k: int) -> list[int] | None:
    m = len(coords)
    if m < k:
        return None
    d = np.abs(coords[:, None, :] - coords[None, :, :])
    d = np.minimum(d, 7 - d)
    nonadj = ~np.all(d <= 1, axis=2)
    if k == 2:
        for a in range(m):
            for b in range(a + 1, m):
                if nonadj[a, b]:
                    return [a, b]
        return None
    nm = [0] * m
    for i in range(m):
        for j in range(m):
            if i != j and nonadj[i, j]:
                nm[i] |= 1 << j
    if k == 3:
        for a in range(m):
            t1 = nm[a] & ~((1 << (a + 1)) - 1)
            while t1:
                lb = t1 & -t1
                b = lb.bit_length() - 1
                t1 ^= lb
                cc = t1 & nm[b]
                if cc:
                    return [a, b, (cc & -cc).bit_length() - 1]
        return None
    if k == 4:
        for a in range(m):
            t1 = nm[a] & ~((1 << (a + 1)) - 1)
            if t1.bit_count() < 3:
                continue
            while t1:
                lb = t1 & -t1
                b = lb.bit_length() - 1
                t1 ^= lb
                cb = t1 & nm[b]
                if cb.bit_count() < 2:
                    continue
                t2 = cb
                while t2:
                    lc = t2 & -t2
                    c = lc.bit_length() - 1
                    t2 ^= lc
                    cc = t2 & nm[c]
                    if cc:
                        return [a, b, c, (cc & -cc).bit_length() - 1]
        return None
    raise ValueError(f"unsupported k={k}")


def get_1to1_5d(s_list: list[tuple[int, ...]]) -> list[tuple[tuple[int, ...], tuple[int, ...]]]:
    cov5 = np.zeros(V5, dtype=np.int16)
    s1 = np.zeros(V5, dtype=np.int32)
    sm = np.zeros(V5, dtype=bool)
    for i, x in enumerate(s_list):
        xa = np.array(x, dtype=np.int8)
        sm[int(xa.astype(np.int32) @ POW5)] = True
        nb = ((xa[None, :] + SHIFTS5) % 7).astype(np.int32) @ POW5
        cov5[nb] += 1
        s1[nb] += i
    c1 = np.flatnonzero((cov5 == 1) & (~sm))
    pairs = []
    for v in c1.tolist():
        i = int(s1[v])
        x = v
        coord = [0] * 5
        for j in range(4, -1, -1):
            coord[j] = x % 7
            x //= 7
        pairs.append((s_list[i], tuple(coord)))
    return pairs


def solve_mwis(cand_idx: np.ndarray, dim: int, time_limit: float = 10.0) -> tuple[int, list[int], int]:
    m = len(cand_idx)
    if m == 0:
        return 0, [], 0
    coords = decode_k(cand_idx, dim)
    rows, cols = [], []
    bs = 256
    for i0 in range(0, m, bs):
        i1 = min(i0 + bs, m)
        c1 = coords[i0:i1]
        for j0 in range(i0, m, bs):
            j1 = min(j0 + bs, m)
            c2 = coords[j0:j1]
            d = np.abs(c1[:, None, :] - c2[None, :, :])
            d = np.minimum(d, 7 - d)
            adj = np.all(d <= 1, axis=2)
            if i0 == j0:
                adj = np.triu(adj, 1)
            ii, jj = np.nonzero(adj)
            if len(ii):
                rows.append(ii + i0)
                cols.append(jj + j0)
    if not rows:
        return m, cand_idx.tolist(), 0
    ea = np.concatenate(rows)
    eb = np.concatenate(cols)
    ne = len(ea)
    rr = np.repeat(np.arange(ne, dtype=np.int32), 2)
    cc = np.empty(2 * ne, dtype=np.int32)
    cc[0::2] = ea
    cc[1::2] = eb
    a_mat = csc_matrix((np.ones(2 * ne, dtype=np.float64), (rr, cc)), shape=(ne, m))
    res = milp(
        c=-np.ones(m),
        integrality=np.ones(m),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(a_mat, -np.inf, np.ones(ne)),
        options={"time_limit": time_limit},
    )
    if res.x is None:
        return -1, [], int(res.status)
    sel = np.flatnonzero(np.rint(res.x).astype(int) == 1)
    return len(sel), [int(cand_idx[i]) for i in sel], int(res.status)


def classify_i10_c7sq(p0: list[tuple[int, int]], p1: list[tuple[int, int]], p3: list[tuple[int, int]], i10_1: tuple[tuple[int, int], ...]) -> dict:
    verts = [(i, j) for i in range(7) for j in range(7)]
    non_adj = [0] * 49
    for i in range(49):
        mask = 0
        for j in range(49):
            if i != j and not adj2(verts[i], verts[j]):
                mask |= 1 << j
        non_adj[i] = mask
    sols0: list[int] = []

    def bt(chosen: int, cand: int, need: int) -> None:
        if need == 0:
            sols0.append(chosen)
            return
        if cand.bit_count() < need:
            return
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            cand ^= lsb
            bt(chosen | lsb, cand & non_adj[v], need - 1)

    bt(1, non_adj[0], 9)
    all_i10 = set()
    for m in sols0:
        pts_m = [verts[i] for i in range(49) if (m >> i) & 1]
        for a in range(7):
            for b in range(7):
                all_i10.add(tuple(sorted(((x + a) % 7, (y + b) % 7) for x, y in pts_m)))

    seen = set()
    orbit_sizes = []
    for ind in all_i10:
        if ind in seen:
            continue
        orb = set()
        for s0 in (1, -1):
            for s1 in (1, -1):
                for sw in (0, 1):
                    for a in range(7):
                        for b in range(7):
                            if sw:
                                t_set = tuple(sorted(((s0 * y + a) % 7, (s1 * x + b) % 7) for x, y in ind))
                            else:
                                t_set = tuple(sorted(((s0 * x + a) % 7, (s1 * y + b) % 7) for x, y in ind))
                            orb.add(t_set)
        seen |= orb
        orbit_sizes.append(len(orb))

    i10_0 = tuple(sorted(p0 + p1))
    inter13_zero = []
    for ind in all_i10:
        if ind == i10_0:
            continue
        n_p1 = {v for v in ind if any(adj2(v, e) for e in p1)}
        n_p3 = {v for v in ind if any(adj2(v, e) for e in p3)}
        if not (n_p1 & n_p3):
            inter13_zero.append(ind)
    return {
        "total_size10_indep_sets": len(all_i10),
        "containing_0_0": len(sols0),
        "d14sq_s2_orbit_sizes": sorted(orbit_sizes, reverse=True),
        "count_disjoint_NP1_NP3": len(inter13_zero),
        "unique_is_I10_1": (len(inter13_zero) == 1 and inter13_zero[0] == i10_1),
    }


C_LNS_CODE = r"""
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

#define V 823543
#define DEG 2187

static int shifts[DEG][7];
static uint8_t cov[V];
static uint8_t in_s[V];
static int s_list[5000];
static int s_pos[V];
static int s_sz = 0;

static uint64_t rng = 1234567891234567ULL;
static inline uint64_t xorshift(void) {
    uint64_t x = rng; x ^= x << 13; x ^= x >> 7; x ^= x << 17; return rng = x;
}

static void init_shifts(void) {
    int t = 0;
    for (int a=-1;a<=1;a++) for (int b=-1;b<=1;b++) for (int c=-1;c<=1;c++)
    for (int d=-1;d<=1;d++) for (int e=-1;e<=1;e++) for (int f=-1;f<=1;f++)
    for (int g=-1;g<=1;g++) {
        shifts[t][0]=a; shifts[t][1]=b; shifts[t][2]=c; shifts[t][3]=d;
        shifts[t][4]=e; shifts[t][5]=f; shifts[t][6]=g; t++;
    }
}

static inline void dec7(int v, int c[7]) {
    for (int j=6;j>=0;j--) { c[j] = v % 7; v /= 7; }
}

static inline void add_v(int v) {
    in_s[v] = 1; s_pos[v] = s_sz; s_list[s_sz++] = v;
    int c[7]; dec7(v, c);
    for (int k=0;k<DEG;k++) {
        int idx = ((c[0]+shifts[k][0]+7)%7)*117649 + ((c[1]+shifts[k][1]+7)%7)*16807
                + ((c[2]+shifts[k][2]+7)%7)*2401 + ((c[3]+shifts[k][3]+7)%7)*343
                + ((c[4]+shifts[k][4]+7)%7)*49 + ((c[5]+shifts[k][5]+7)%7)*7
                + ((c[6]+shifts[k][6]+7)%7);
        cov[idx]++;
    }
}

static inline void rem_v(int v) {
    in_s[v] = 0; int p = s_pos[v]; int last = s_list[--s_sz];
    s_list[p] = last; s_pos[last] = p;
    int c[7]; dec7(v, c);
    for (int k=0;k<DEG;k++) {
        int idx = ((c[0]+shifts[k][0]+7)%7)*117649 + ((c[1]+shifts[k][1]+7)%7)*16807
                + ((c[2]+shifts[k][2]+7)%7)*2401 + ((c[3]+shifts[k][3]+7)%7)*343
                + ((c[4]+shifts[k][4]+7)%7)*49 + ((c[5]+shifts[k][5]+7)%7)*7
                + ((c[6]+shifts[k][6]+7)%7);
        cov[idx]--;
    }
}

static inline int adj7(int u, int v) {
    for (int j=0;j<7;j++) {
        int a=u%7, b=v%7; u/=7; v/=7;
        int d=a-b; if(d<0)d=-d; if(d>3)d=7-d;
        if(d>1) return 0;
    }
    return 1;
}

static inline int dist7(int u, int v) {
    int mx = 0;
    for (int j=0;j<7;j++) {
        int a=u%7, b=v%7; u/=7; v/=7;
        int d=a-b; if(d<0)d=-d; if(d>3)d=7-d;
        if(d>mx) mx=d;
    }
    return mx;
}

static int free_list[50000];
static int free_sz = 0;
static uint8_t in_free[V];

static void collect_free_near(const int *rem_arr, int rn) {
    free_sz = 0;
    for (int r=0; r<rn; r++) {
        int c[7]; dec7(rem_arr[r], c);
        for (int k=0;k<DEG;k++) {
            int idx = ((c[0]+shifts[k][0]+7)%7)*117649 + ((c[1]+shifts[k][1]+7)%7)*16807
                    + ((c[2]+shifts[k][2]+7)%7)*2401 + ((c[3]+shifts[k][3]+7)%7)*343
                    + ((c[4]+shifts[k][4]+7)%7)*49 + ((c[5]+shifts[k][5]+7)%7)*7
                    + ((c[6]+shifts[k][6]+7)%7);
            if (cov[idx] == 0 && !in_free[idx]) {
                in_free[idx] = 1;
                if (free_sz < 50000) free_list[free_sz++] = idx;
            }
        }
    }
}

static void greedy_fill_from_free(void) {
    while (free_sz > 0) {
        int j = xorshift() % free_sz;
        int v = free_list[j];
        free_list[j] = free_list[--free_sz];
        in_free[v] = 0;
        if (cov[v] == 0) add_v(v);
    }
}

static int try_1_2_local(const int *check_u, int cn) {
    int fv[32];
    for (int i=0;i<cn;i++) {
        int u = check_u[i];
        if (!in_s[u]) continue;
        int c[7]; dec7(u, c);
        int fc = 0;
        for (int k=0;k<DEG;k++) {
            int idx = ((c[0]+shifts[k][0]+7)%7)*117649 + ((c[1]+shifts[k][1]+7)%7)*16807
                    + ((c[2]+shifts[k][2]+7)%7)*2401 + ((c[3]+shifts[k][3]+7)%7)*343
                    + ((c[4]+shifts[k][4]+7)%7)*49 + ((c[5]+shifts[k][5]+7)%7)*7
                    + ((c[6]+shifts[k][6]+7)%7);
            if (cov[idx] == 1 && idx != u) {
                fv[fc++] = idx;
                if (fc == 32) break;
            }
        }
        for (int a=0;a<fc;a++) for (int b=a+1;b<fc;b++) {
            if (!adj7(fv[a], fv[b])) {
                rem_v(u); add_v(fv[a]); add_v(fv[b]);
                return 1;
            }
        }
    }
    return 0;
}

int main(int argc, char **argv) {
    init_shifts();
    FILE *fi = fopen(argv[1], "r");
    int x, init_arr[5000], init_n = 0;
    while (fscanf(fi, "%d", &x) == 1) init_arr[init_n++] = x;
    fclose(fi);
    for (int i=0;i<init_n;i++) add_v(init_arr[i]);

    int max_iters = atoi(argv[2]);
    rng = 88172645463325252ULL ^ ((uint64_t)atoi(argv[3]) * 2685821657736338717ULL);
    int best_sz = s_sz;
    int best_list[5000];
    memcpy(best_list, s_list, s_sz * sizeof(int));

    int rem_buf[200];
    int n_11_moves = 0, n_lns_iters = 0, n_reset = 0, min_sz_seen = s_sz;

    for (int it=0; it<max_iters; it++) {
        int mode = it % 10;
        if (mode < 6) {
            int steps = 1 + (xorshift() % 5);
            for (int st=0; st<steps; st++) {
                int u = s_list[xorshift() % s_sz];
                int c[7]; dec7(u, c);
                int fv[32], fc = 0;
                for (int k=0;k<DEG;k++) {
                    int idx = ((c[0]+shifts[k][0]+7)%7)*117649 + ((c[1]+shifts[k][1]+7)%7)*16807
                            + ((c[2]+shifts[k][2]+7)%7)*2401 + ((c[3]+shifts[k][3]+7)%7)*343
                            + ((c[4]+shifts[k][4]+7)%7)*49 + ((c[5]+shifts[k][5]+7)%7)*7
                            + ((c[6]+shifts[k][6]+7)%7);
                    if (cov[idx] == 1 && idx != u) {
                        fv[fc++] = idx;
                        if (fc == 32) break;
                    }
                }
                if (fc > 0) {
                    int v = fv[xorshift() % fc];
                    rem_v(u); add_v(v);
                    n_11_moves++;
                }
            }
            continue;
        }
        n_lns_iters++;
        int rn = 0;
        if (mode == 6 || mode == 7) {
            int center = s_list[xorshift() % s_sz];
            for (int i=0;i<s_sz;i++) {
                if (dist7(s_list[i], center) <= 2) {
                    rem_buf[rn++] = s_list[i];
                    if (rn == 40) break;
                }
            }
        } else {
            int k_kick = 2 + (xorshift() % 11);
            for (int i=0;i<k_kick && s_sz>0;i++) rem_buf[rn++] = s_list[xorshift() % s_sz];
        }
        int real_rn = 0;
        for (int i=0;i<rn;i++) {
            if (in_s[rem_buf[i]]) {
                rem_v(rem_buf[i]);
                rem_buf[real_rn++] = rem_buf[i];
            }
        }
        collect_free_near(rem_buf, real_rn);
        greedy_fill_from_free();
        int check_u[200];
        for (int i=0;i<200;i++) check_u[i] = s_list[xorshift() % s_sz];
        try_1_2_local(check_u, 200);
        if (s_sz < min_sz_seen) min_sz_seen = s_sz;
        if (s_sz > best_sz) {
            best_sz = s_sz;
            memcpy(best_list, s_list, s_sz * sizeof(int));
            break;
        }
        if (s_sz < best_sz - 6) {
            while (s_sz > 0) rem_v(s_list[0]);
            for (int i=0;i<best_sz;i++) add_v(best_list[i]);
            n_reset++;
        }
    }
    printf("%d %d %d %d %d\n", best_sz, min_sz_seen, n_11_moves, n_lns_iters, n_reset);
    if (best_sz > 3686) {
        for (int i=0;i<best_sz;i++) printf("%d\n", best_list[i]);
    }
    return 0;
}
"""


def main() -> int:
    t_start = time.time()
    raw_lines = [line.strip() for line in WITNESS_PATH.read_text(encoding="utf-8").splitlines() if line.strip()]
    pts_list = [tuple(map(int, line.split())) for line in raw_lines]
    pts = np.array(pts_list, dtype=np.int8)
    n = len(pts)
    n_unique = len(set(pts_list))
    conflicts = count_conflicts(pts)
    assert n == 3686 and n_unique == 3686 and conflicts == 0

    code_idx = pts.astype(np.int32) @ POW7
    code_mask = np.zeros(V7, dtype=bool)
    code_mask[code_idx] = True

    cov = np.zeros(V7, dtype=np.int16)
    sum1 = np.zeros(V7, dtype=np.int32)
    for i in range(n):
        nb = ((pts[i][None, :] + SHIFTS7) % 7).astype(np.int32) @ POW7
        cov[nb] += 1
        sum1[nb] += i

    uniq_c, cnt_c = np.unique(cov, return_counts=True)
    cov_hist = {int(k): int(v) for k, v in zip(uniq_c, cnt_c)}
    free_count = int((cov == 0).sum())

    # Exact F1 (cov==1)
    cov1_noncode = np.flatnonzero((cov == 1) & (~code_mask))
    f1 = [[int(code_idx[i])] for i in range(n)]
    for v in cov1_noncode.tolist():
        f1[int(sum1[v])].append(v)
    f1_size_dist = dict(sorted(collections.Counter(len(x) for x in f1).items()))

    ham_dist = collections.Counter()
    same_5d = 0
    for i in range(n):
        u = pts[i]
        for v in f1[i][1:]:
            vc = decode_k([v], 7)[0]
            ham_dist[int(np.sum(vc != u))] += 1
            if tuple(vc[:5].tolist()) == tuple(u[:5].tolist()):
                same_5d += 1

    # Exact 1-out/2-in
    moves_1_2 = 0
    for i in range(n):
        if len(f1[i]) >= 2 and has_indep_k(decode_k(f1[i], 7), 2) is not None:
            moves_1_2 += 1

    # Exact F2 (cov==2) and F3 (cov==3)
    cov2_mask = cov == 2
    cov3_mask = cov == 3
    c2_owners: dict[int, list[int]] = collections.defaultdict(list)
    c3_owners: dict[int, list[int]] = collections.defaultdict(list)
    for i in range(n):
        nb = ((pts[i][None, :] + SHIFTS7) % 7).astype(np.int32) @ POW7
        for v in nb[cov2_mask[nb]].tolist():
            c2_owners[v].append(i)
        for v in nb[cov3_mask[nb]].tolist():
            c3_owners[v].append(i)

    both2: dict[tuple[int, int], list[int]] = collections.defaultdict(list)
    adj_b2: dict[int, list[int]] = collections.defaultdict(list)
    for v, owners in c2_owners.items():
        assert len(owners) == 2
        both2[(owners[0], owners[1])].append(v)
    for a, b in both2:
        adj_b2[a].append(b)
        adj_b2[b].append(a)

    tri3: dict[tuple[int, int, int], list[int]] = collections.defaultdict(list)
    for v, owners in c3_owners.items():
        assert len(owners) == 3
        tri3[(owners[0], owners[1], owners[2])].append(v)

    # Exact 2-out/3-in (exhaustive over all C(3686,2) pairs via alpha(F1(u))<=1)
    moves_2_3 = 0
    for (a, b), vb in both2.items():
        pool = f1[a] + f1[b] + vb
        if len(pool) >= 3 and has_indep_k(decode_k(pool, 7), 3) is not None:
            moves_2_3 += 1

    # Exact 3-out/4-in (exhaustive over all C(3686,3) triples via F3 != empty OR F2 2-path)
    moves_3_4_f3 = 0
    for (a, b, c), vt in tri3.items():
        pool = f1[a] + f1[b] + f1[c] + both2.get((a, b), []) + both2.get((a, c), []) + both2.get((b, c), []) + vt
        if len(pool) >= 4 and has_indep_k(decode_k(pool, 7), 4) is not None:
            moves_3_4_f3 += 1

    path_triples: set[tuple[int, int, int]] = set()
    for b, nbs in adj_b2.items():
        if len(nbs) < 2:
            continue
        nbs_s = sorted(nbs)
        for i in range(len(nbs_s)):
            for j in range(i + 1, len(nbs_s)):
                t_key = tuple(sorted((nbs_s[i], b, nbs_s[j])))
                if t_key not in tri3:
                    path_triples.add(t_key)  # type: ignore[arg-type]

    moves_3_4_path = 0
    for a, b, c in path_triples:
        pool = f1[a] + f1[b] + f1[c] + both2.get((a, b), []) + both2.get((a, c), []) + both2.get((b, c), [])
        if len(pool) >= 4 and has_indep_k(decode_k(pool, 7), 4) is not None:
            moves_3_4_path += 1

    # Structural Twin-Pair decomposition in (x5, x6)
    f56: dict[tuple[int, ...], list[tuple[int, tuple[int, int]]]] = collections.defaultdict(list)
    for i, r in enumerate(pts_list):
        f56[tuple(r[:5])].append((i, (r[5], r[6])))
    pats: dict[tuple[tuple[int, int], ...], list[tuple[tuple[int, ...], list[int]]]] = collections.defaultdict(list)
    for k5, v_list in f56.items():
        tv = tuple(sorted(uv for _, uv in v_list))
        pats[tv].append((k5, [i for i, _ in v_list]))
    items = sorted(pats.items(), key=lambda x: -len(x[1]))
    p_sets = [sorted(tv) for tv, _ in items]
    k_sets = [set(k5 for k5, _ in lst) for _, lst in items]
    p0, p1, p3, p4, p5, p6, p7 = p_sets[0], p_sets[1], p_sets[3], p_sets[4], p_sets[5], p_sets[6], p_sets[7]
    sa = sorted(k_sets[0] | k_sets[2] | k_sets[5] | k_sets[6])
    sb = sorted(k_sets[1] | k_sets[2] | k_sets[3])
    pr_a = get_1to1_5d(sa)
    pr_b = get_1to1_5d(sb)
    with W5_PATH.open(encoding="utf-8") as fw:
        w5 = sorted({tuple(v) for v in json.load(fw)["vertices"]})
    pr_w5 = get_1to1_5d(w5)

    i10_1 = tuple(sorted(p5 + p4))
    i10_class = classify_i10_c7sq(p0, p1, p3, i10_1)

    # Exact HiGHS MILP LNS on M=3686 defect zones + small (x5,x6) slices
    def eval_rel(rem_indices: list[int], label: str, tl: float = 10.0) -> dict:
        rem_set = sorted(set(rem_indices))
        cov_t = cov.copy()
        for i in rem_set:
            cov_t[((pts[i][None, :] + SHIFTS7) % 7).astype(np.int32) @ POW7] -= 1
        cand = np.flatnonzero(cov_t == 0)
        t0 = time.time()
        best, sel, st = solve_mwis(cand, 7, time_limit=tl)
        return {
            "label": label,
            "removed": len(rem_set),
            "free_pool": int(len(cand)),
            "exact_best": best,
            "gain": best - len(rem_set),
            "status": st,
            "seconds": round(time.time() - t0, 3),
            "selected": sel if best > len(rem_set) else [],
        }

    k4_7 = [i for idx in (4, 5, 6, 7) for _, ids in items[idx][1] for i in ids]
    k4_7_k3 = k4_7 + [i for _, ids in items[3][1] for i in ids]
    centers8 = [k5 for idx in (5, 6) for k5, _ in items[idx][1]]
    ball1_8 = [i for k5, v_list in f56.items() if any(dist5(k5, c) <= 1 for c in centers8) for i, _ in v_list]

    highs_results = [
        eval_rel(k4_7, "ALL_K4_K7", tl=15.0),
        eval_rel(k4_7_k3, "ALL_K4_K7_K3", tl=20.0),
        eval_rel(ball1_8, "ALL_8_DEFECT_BALL1", tl=20.0),
    ]
    # Also 20 defect-heavy 2D slices
    dset = set(k4_7)
    for i in range(5):
        for j in range(i + 1, 5):
            sl: dict[tuple[int, int], list[int]] = collections.defaultdict(list)
            for idx in range(n):
                sl[(int(pts[idx, i]), int(pts[idx, j]))].append(idx)
            cands = [(k, ids) for k, ids in sl.items() if sum(1 for x in ids if x in dset) >= 3]
            for k, ids in cands[:2]:
                highs_results.append(eval_rel(ids, f"SLICE_{i}_{j}_{k}", tl=5.0))

    # Check swapped SB (9 pairs -> candidate M=3688) exact A_act MILP global optimum
    a_act = [(0, 0), (5, 0), (2, 1), (2, 6), (6, 3)]
    edges_b = [(0, 1), (3, 6), (4, 8), (5, 7)]
    sa_new = set(sa)
    sa_new.remove((6, 0, 6, 4, 5))
    sa_new.add((6, 1, 6, 5, 5))
    sa_new_list = sorted(sa_new)
    n_y = len(sa_new_list)
    req_bits = [[0, 1], [2, 3, 4], [1, 4], [0, 1, 2, 3]]
    nvars = 45 + 5 * n_y
    rows_m, cols_m, vals_m, lb_m, ub_m = [], [], [], [], []
    r_m = 0
    for a, bp in edges_b:
        for bit in range(5):
            rows_m.extend([r_m, r_m])
            cols_m.extend([a * 5 + bit, bp * 5 + bit])
            vals_m.extend([1.0, 1.0])
            lb_m.append(1.0)
            ub_m.append(np.inf)
            r_m += 1
    for yi in range(n_y):
        for o in range(4):
            rows_m.append(r_m)
            cols_m.append(45 + yi * 4 + o)
            vals_m.append(1.0)
        rows_m.append(r_m)
        cols_m.append(45 + 4 * n_y + yi)
        vals_m.append(1.0)
        lb_m.append(1.0)
        ub_m.append(np.inf)
        r_m += 1
    for yi, y in enumerate(sa_new_list):
        yu = [i for i, (u, v) in enumerate(pr_b) if adj5(y, u)]
        yv = [i for i, (u, v) in enumerate(pr_b) if adj5(y, v)]
        for o, rbits in enumerate(req_bits):
            for i in yu:
                for bit in rbits:
                    rows_m.extend([r_m, r_m])
                    cols_m.extend([45 + yi * 4 + o, i * 5 + bit])
                    vals_m.extend([1.0, 1.0])
                    lb_m.append(-np.inf)
                    ub_m.append(1.0)
                    r_m += 1
            for i in yv:
                for bit in rbits:
                    rows_m.extend([r_m, r_m])
                    cols_m.extend([45 + yi * 4 + o, i * 5 + bit])
                    vals_m.extend([1.0, -1.0])
                    lb_m.append(-np.inf)
                    ub_m.append(0.0)
                    r_m += 1
    c_obj = np.zeros(nvars)
    c_obj[45 + 4 * n_y:] = 1.0
    res_swap = milp(
        c=c_obj,
        integrality=np.ones(nvars),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(csc_matrix((vals_m, (rows_m, cols_m)), shape=(r_m, nvars)), lb_m, ub_m),
    )

    # Check if any HiGHS run beat 3686
    best_m = n
    best_source = "staged_from3686"
    for hr in highs_results:
        if hr["gain"] > 0:
            best_m = max(best_m, n + hr["gain"])
            best_source = hr["label"]
        hr.pop("selected", None)

    # Short C LNS/SA sweep inside tempdir (cleaned up automatically)
    t_c = time.time()
    with tempfile.TemporaryDirectory() as td:
        cpath = os.path.join(td, "lns7.c")
        bpath = os.path.join(td, "lns7")
        ipath = os.path.join(td, "w3686.txt")
        with open(cpath, "w", encoding="utf-8") as fc:
            fc.write(C_LNS_CODE)
        np.savetxt(ipath, code_idx, fmt="%d")
        subprocess.check_call(["clang", "-O3", cpath, "-o", bpath])
        out = subprocess.check_output([bpath, ipath, "300", "42"], text=True)
        c_vals = list(map(int, out.strip().splitlines()[0].split()))
        c_lns_summary = {
            "iterations": 300,
            "seed": 42,
            "best_M": c_vals[0],
            "min_M_seen": c_vals[1],
            "plateau_1to1_moves": c_vals[2],
            "lns_kicks": c_vals[3],
            "resets": c_vals[4],
            "seconds": round(time.time() - t_c, 3),
        }
        if c_vals[0] > best_m:
            best_m = c_vals[0]
            best_source = "c_lns_sa"

    # Prior extended C LNS/SA run (same C engine, 3000 iters) recorded separately in README
    output = {
        "agent": "p4_w08",
        "witness_path": str(WITNESS_PATH.relative_to(REPO_ROOT)),
        "verified": {
            "M": n,
            "unique": n_unique,
            "conflicts": conflicts,
            "free_vertices_cov0": free_count,
            "coverage_min": int(uniq_c.min()),
            "coverage_max": int(uniq_c.max()),
            "coverage_hist": cov_hist,
        },
        "exact_local_rigidity": {
            "moves_1out_1in_total": int(len(cov1_noncode)),
            "moves_1out_1in_same_5d": same_5d,
            "moves_1out_1in_diff_5d": int(len(cov1_noncode)) - same_5d,
            "moves_1out_1in_hamming_dist": {str(k): int(v) for k, v in sorted(ham_dist.items())},
            "F1_size_dist_incl_self": {str(k): int(v) for k, v in f1_size_dist.items()},
            "moves_1out_2in_exhaustive": moves_1_2,
            "pairs_total_C_3686_2": math.comb(n, 2),
            "pairs_with_F2_nonempty": len(both2),
            "cov2_vertices": len(c2_owners),
            "moves_2out_3in_exhaustive": moves_2_3,
            "triples_total_C_3686_3": math.comb(n, 3),
            "cov3_vertices": len(c3_owners),
            "triples_with_F3_nonempty": len(tri3),
            "triples_F2_path_F3_empty": len(path_triples),
            "moves_3out_4in_F3_nonempty": moves_3_4_f3,
            "moves_3out_4in_F2_path": moves_3_4_path,
            "moves_3out_4in_exhaustive": moves_3_4_f3 + moves_3_4_path,
        },
        "twin_pair_decomposition": {
            "formula": "3686 = 359*8 + 8*10 + 367*2 = 3670 + 2*8",
            "pattern_counts": {f"P{i}": {"count": len(items[i][1]), "size": len(p_sets[i])} for i in range(len(items))},
            "SA_size": len(sa),
            "SB_size": len(sb),
            "SA_intersection_SB": len(set(sa) & set(sb)),
            "SA_1to1_twin_pairs": len(pr_a),
            "SB_1to1_twin_pairs": len(pr_b),
            "W55555_M367_1to1_twin_pairs": len(pr_w5),
            "C7sq_i10_classification": i10_class,
            "SB_9pair_swap_SA_new_MILP": {
                "active_elements_A_act": a_act,
                "exact_min_bad_vertices": float(res_swap.fun),
                "highs_status": int(res_swap.status),
                "conflict_free_lower_bound_M": 3688 - 2 * int(round(float(res_swap.fun))),
            },
        },
        "exact_highs_lns": {
            "runs": highs_results,
            "max_gain": max(r["gain"] for r in highs_results),
            "all_optimal_status0": all(r["status"] == 0 for r in highs_results),
        },
        "c_lns_sa": c_lns_summary,
        "best_verified_M": best_m,
        "best_source": best_source,
        "target_3687_achieved": best_m >= 3687,
        "total_runtime_seconds": round(time.time() - t_start, 3),
    }
    OUT_JSON.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "best_verified_M": best_m,
        "conflicts": conflicts,
        "moves_1_1": int(len(cov1_noncode)),
        "moves_1_2": moves_1_2,
        "moves_2_3": moves_2_3,
        "moves_3_4": moves_3_4_f3 + moves_3_4_path,
        "highs_max_gain": output["exact_highs_lns"]["max_gain"],
        "swap_min_bad": output["twin_pair_decomposition"]["SB_9pair_swap_SA_new_MILP"]["exact_min_bad_vertices"],
        "c_lns_best": c_lns_summary["best_M"],
        "elapsed": output["total_runtime_seconds"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
