#!/usr/bin/env python3
"""Construct exact full-support |H|=7 quotient witnesses in Z_7^8 for ALL 14
valid canonical B_8 x F_7^* isomorphism classes at K = 1,620, M = 11,340
(M^{1/8} = 3.21237905) via the Exact Upper-Triangular Shear Lift Theorem:
  v = (v_4, w_4) in (F_7^*)^8,
  I_w = U_{(a, b) in C_4 x I_108} ((a, b) + <v>),
  |I_w| = 7 * 15 * 108 = 11,340 (zero conflicts in C_7^{boxtimes 8}).
"""
import os
import sys
import numpy as np
from itertools import product

def canon_prof(vec):
    c = [min(x % 7, (7 - x % 7) % 7) for x in vec]
    p = (c.count(1), c.count(2), c.count(3))
    return min(p, (p[1], p[2], p[0]), (p[2], p[0], p[1]))

def exact_deg_h7(hv):
    cc = [min(x % 7, (7 - x % 7) % 7) for x in hv]
    c1, c2, c3 = cc.count(1), cc.count(2), cc.count(3)
    if c1 == 0:
        return 6560 - (1 << c2)
    if c2 == 0:
        return 6560 - (1 << c3)
    if c3 == 0:
        return 6560 - (1 << c1)
    return 6560

def solve_q4_15(v4, seed=42):
    """Find an exact 15-coset independent set of Q_4(v_4) = C_7^4 / <v_4>."""
    piv = 0
    iv = pow(v4[piv], -1, 7)
    fcs = [1, 2, 3]
    N = 343
    coords = np.array([(x % 7, (x // 7) % 7, x // 49) for x in range(N)], dtype=np.int32)
    offs = set()
    for b in product((-1, 0, 1), repeat=4):
        if any(b):
            t = (b[piv] * iv) % 7
            r = tuple((b[j] - t * v4[j]) % 7 for j in fcs)
            if any(r):
                offs.add(r[0] + 7 * r[1] + 49 * r[2])
    adj = np.zeros((N, N), dtype=bool)
    for o in offs:
        oc = np.array([o % 7, (o // 7) % 7, o // 49], dtype=np.int32)
        nb = (coords + oc) % 7
        nb_id = nb[:, 0] + 7 * nb[:, 1] + 49 * nb[:, 2]
        adj[np.arange(N), nb_id] = True
    rng = np.random.default_rng(seed)
    best = []
    for _ in range(300):
        sel = []
        blocked = np.zeros(N, dtype=bool)
        for u in rng.permutation(N):
            if not blocked[u]:
                sel.append(int(u))
                blocked |= adj[u]
        if len(sel) > len(best):
            best = sel
        if len(best) == 15:
            break
    if len(best) < 15:
        sel = rng.choice(N, size=15, replace=False).tolist()
        in_s = np.zeros(N, dtype=bool); in_s[sel] = True
        conf = adj[sel].sum(axis=0).astype(np.int32)
        tot = int(conf[sel].sum()) // 2
        for _ in range(60000):
            if tot == 0:
                break
            cverts = [u for u in sel if conf[u] > 0]
            u = cverts[int(rng.integers(len(cverts)))]
            cu = int(conf[u])
            sel.remove(u); in_s[u] = False; conf -= adj[u]; tot -= cu
            cand = np.where(~in_s)[0]
            mc = conf[cand].min()
            bs = cand[conf[cand] == mc]
            v = int(bs[int(rng.integers(len(bs)))])
            cv = int(conf[v])
            if cv <= cu or rng.random() < np.exp(-(cv - cu) / 0.5):
                sel.append(v); in_s[v] = True; conf += adj[v]; tot += cv
            else:
                sel.append(u); in_s[u] = True; conf += adj[u]; tot += cu
        assert tot == 0, f"Q4 failed for {v4}, tot={tot}"
        best = sel
    pts4 = []
    for cid in best:
        a = [0, 0, 0, 0]
        t = cid
        for fc in fcs:
            a[fc] = t % 7
            t //= 7
        pts4.append(a)
    # Exact check of Q4 independence (all 15*14/2 pairs * 7 shifts)
    for i in range(15):
        for j in range(i + 1, 15):
            for t in range(7):
                d = [(pts4[j][k] - pts4[i][k] + t * v4[k]) % 7 for k in range(4)]
                assert not all(x in (0, 1, 6) for x in d), f"Q4 conflict i={i} j={j} t={t} d={d}"
    return pts4

def load_d4_108(path):
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith('#'):
                continue
            vals = [int(x) % 7 for x in s.replace(',', ' ').split()]
            if len(vals) == 4:
                pts.append(vals)
    pts = np.array(pts, dtype=np.int8)
    assert pts.shape == (108, 4), f"unexpected shape {pts.shape}"
    # verify 0 conflicts in C_7^4
    for i in range(108):
        d = np.abs(pts[i + 1:] - pts[i])
        assert int(np.all((d <= 1) | (d == 6), axis=1).sum()) == 0
    return pts

def main():
    out_dir = sys.argv[1]
    d4_path = "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/seed_d4_108.txt"
    I108 = load_d4_108(d4_path)
    q4_cache = {
        (2, 2, 2, 3): solve_q4_15([2, 2, 2, 3], 1),
        (2, 3, 3, 3): solve_q4_15([2, 3, 3, 3], 2),
        (1, 2, 3, 3): solve_q4_15([1, 2, 3, 3], 3),
    }
    print("Verified exact Q_4(v_4) K=15 sets for [2,2,2,3], [2,3,3,3], [1,2,3,3] and d=4 M=108!")
    targets = [
        ("h7_1620_071.txt", "q4_2223_w2222_071", (2, 2, 2, 3), [2, 2, 2, 2]),
        ("h7_1620_062.txt", "q4_2223_w2223_062", (2, 2, 2, 3), [2, 2, 2, 3]),
        ("h7_1620_053.txt", "q4_2223_w2233_053", (2, 2, 2, 3), [2, 2, 3, 3]),
        ("h7_1620_044.txt", "q4_2223_w2333_044", (2, 2, 2, 3), [2, 3, 3, 3]),
        ("h7_1620_035.txt", "q4_2333_w2233_035", (2, 3, 3, 3), [2, 2, 3, 3]),
        ("h7_1620_026.txt", "q4_2333_w2333_026", (2, 3, 3, 3), [2, 3, 3, 3]),
        ("h7_1620_017.txt", "q4_2333_w3333_017", (2, 3, 3, 3), [3, 3, 3, 3]),
        ("h7_1620_116.txt", "q4_1233_w3333_116", (1, 2, 3, 3), [3, 3, 3, 3]),
        ("h7_1620_125.txt", "q4_1233_w2333_125", (1, 2, 3, 3), [2, 3, 3, 3]),
        ("h7_1620_134.txt", "q4_1233_w2233_134", (1, 2, 3, 3), [2, 2, 3, 3]),
        ("h7_1620_143.txt", "q4_1233_w2223_143", (1, 2, 3, 3), [2, 2, 2, 3]),
        ("h7_1620_152.txt", "q4_1233_w2222_152", (1, 2, 3, 3), [2, 2, 2, 2]),
        ("h7_1620_224.txt", "q4_1233_w1233_224", (1, 2, 3, 3), [1, 2, 3, 3]),
        ("h7_1620_233.txt", "q4_1233_w1223_233", (1, 2, 3, 3), [1, 2, 2, 3]),
    ]
    seen = set()
    for fname, lbl, v4, w4 in targets:
        hv = list(v4) + w4
        cp = canon_prof(hv)
        assert cp not in seen, f"duplicate profile {cp}"
        seen.add(cp)
        deg = exact_deg_h7(hv)
        piv = 0
        iv = pow(hv[piv], -1, 7)
        fcs7 = list(range(1, 8))
        cs7 = []
        for a4 in q4_cache[v4]:
            for b4 in I108:
                vec = a4 + [int(x) for x in b4]
                mul = (vec[piv] * iv) % 7
                red = [(vec[j] - mul * hv[j]) % 7 for j in range(8)]
                cid7 = 0
                p7 = 1
                for fc in fcs7:
                    cid7 += red[fc] * p7
                    p7 *= 7
                cs7.append(cid7)
        assert len(cs7) == len(set(cs7)) == 1620
        path = os.path.join(out_dir, fname)
        with open(path, 'w') as f:
            f.write(f"# label={lbl} H_size=7 deg={deg} profile={cp} K={len(cs7)} M={7*len(cs7)}\n")
            f.write(f"# v: {' '.join(map(str, hv))}\n")
            f.write(f"# free_cols: {' '.join(map(str, fcs7))}\n")
            for c in cs7:
                f.write(f"{c}\n")
        print(f"WROTE {fname}: prof={cp} deg={deg} K=1620 M=11340 v={hv}")
    print(f"ALL {len(seen)} / 14 valid canonical full-support |H|=7 classes written at K=1,620, M=11,340!")

if __name__ == "__main__":
    main()
