#!/usr/bin/env python3
"""Exact complete Aut((C_7^c)^4) = D_7 wr S_4 overlap finder + 17-crystal-interlocked
seed generator for C_5 x (C_7^c)^4 targeting non-uniform 40 (>=321) and 41/42 (337/353)."""
import json, random
from collections import Counter
from itertools import permutations, product

def enc4(t): return ((t[0]*7 + t[1])*7 + t[2])*7 + t[3]
def dec4(v): return ((v//343)%7, (v//49)%7, (v//7)%7, v%7)

def main():
    d = json.load(open("/home/callard/shannon/research/02_discovery_stages/stage20/engines/witness_wb_c2_c7c_d4_M17.json"))
    A = [tuple(p) for p in d["vertices"]]
    assert len(A) == 17
    A_set = set(A)

    all_pts = [dec4(v) for v in range(2401)]
    coord_ok = [[0] * 7 for _ in range(4)]
    for v, p in enumerate(all_pts):
        bit = 1 << v
        for i in range(4):
            for c in range(7):
                if ((p[i] - c) % 7) not in (1, 6):
                    coord_ok[i][c] |= bit
    nb_mask = [coord_ok[0][p[0]] & coord_ok[1][p[1]] & coord_ok[2][p[2]] & coord_ok[3][p[3]] for p in all_pts]
    FULL = (1 << 2401) - 1

    # EXHAUSTIVE scan over ALL 384 * 2401 = 921,984 elements of D_7 wr S_4!
    interlocks = []
    seen = set()
    ov_hist = Counter()
    for perm in permutations(range(4)):
        for sgn in product([1, -1], repeat=4):
            LA = [tuple((sgn[i] * p[perm[i]]) % 7 for i in range(4)) for p in A]
            cnt = Counter()
            for a in A:
                for b in LA:
                    sh = ((a[0]-b[0])%7, (a[1]-b[1])%7, (a[2]-b[2])%7, (a[3]-b[3])%7)
                    cnt[sh] += 1
            for sh, k in cnt.items():
                if k >= 7 and k < 17:
                    ov_hist[k] += 1
                    B = [tuple((b[i] + sh[i]) % 7 for i in range(4)) for b in LA]
                    B_set = set(B)
                    ov = A_set & B_set
                    S0 = tuple(sorted(enc4(p) for p in ov))
                    S1 = tuple(sorted(enc4(p) for p in A_set - ov))
                    S4 = tuple(sorted(enc4(p) for p in B_set - ov))
                    key = (S0, min(S1, S4), max(S1, S4))
                    if key not in seen:
                        seen.add(key)
                        interlocks.append((k, list(S0), list(S1), list(S4)))

    print(f"EXHAUSTIVE Aut((C_7^c)^4) scan: {len(interlocks)} distinct pairs with 7<=k<=16, hist={dict(sorted(ov_hist.items()))}")

    def max_is_residual(cand_mask, limit_nodes=40000):
        verts = []
        m = cand_mask
        while m:
            lsb = m & -m
            verts.append(lsb.bit_length() - 1)
            m ^= lsb
        n = len(verts)
        if n == 0: return []
        idx_map = {v: i for i, v in enumerate(verts)}
        non_nb = [0] * n
        for i, v in enumerate(verts):
            cm = cand_mask & ~nb_mask[v]
            loc = 0
            while cm:
                lsb = cm & -cm
                loc |= (1 << idx_map[lsb.bit_length() - 1])
                cm ^= lsb
            non_nb[i] = loc
        order = sorted(range(n), key=lambda i: non_nb[i].bit_count(), reverse=True)
        verts = [verts[i] for i in order]
        inv = {old: new for new, old in enumerate(order)}
        non_nb2 = [0] * n
        for new_i, old_i in enumerate(order):
            m = non_nb[old_i]
            loc = 0
            while m:
                lsb = m & -m
                loc |= (1 << inv[lsb.bit_length() - 1])
                m ^= lsb
            non_nb2[new_i] = loc
        non_nb = non_nb2
        best = []
        nodes = [0]
        def bnb(P, cur):
            if len(cur) + P.bit_count() <= len(best): return
            if P == 0: best[:] = cur; return
            if nodes[0] >= limit_nodes: return
            nodes[0] += 1
            rem = P
            while rem:
                if len(cur) + rem.bit_count() <= len(best): return
                lsb = rem & -rem
                i = lsb.bit_length() - 1
                rem ^= lsb
                bnb(rem & non_nb[i], cur + [i])
        bnb((1 << n) - 1, [])
        return [verts[i] for i in best]

    # Sort by highest expected Q0 (k around 8..10 first, then 7, 11..14)
    interlocks.sort(key=lambda x: (abs(x[0] - 8.5), x[0]))
    results = []
    for idx, (k, S0, S1, S4) in enumerate(interlocks[:200]):
        f1 = 0
        for v in S1: f1 |= nb_mask[v]
        f4 = 0
        for v in S4: f4 |= nb_mask[v]
        R2 = FULL & ~f1
        R3 = FULL & ~f4
        sol = max_is_residual(R2 | R3, limit_nodes=30000)
        S2 = [v for v in sol if (R2 >> v) & 1]
        S3 = [v for v in sol if not ((R2 >> v) & 1)]
        tot = len(S0) + len(S1) + len(S2) + len(S3) + len(S4)
        c = [len(S0), len(S1), len(S2), len(S3), len(S4)]
        Q_all = max(c[t]**2 + (c[(t-1)%5]+c[(t+1)%5])*(c[(t-2)%5]+c[(t+2)%5]) for t in range(5))
        results.append((Q_all, tot, c, S0, S1, S2, S3, S4))
        if Q_all >= 321 or tot >= 40:
            print(f"  *** DIRECT HIT #{idx}: k={k} tot={tot} Q_max={Q_all} c={c} ***")

    # Also add 32 single-17-crystal 9+8 / 10+7 split seeds (greedy fill on S2, S3, S4)
    rng = random.Random(21044)
    A_ids = [enc4(p) for p in A]
    for s_idx in range(32):
        perm_a = list(A_ids)
        rng.shuffle(perm_a)
        k0 = 9 if s_idx < 20 else 10
        S0 = perm_a[:k0]
        S1 = perm_a[k0:]
        f0 = 0
        for v in S0: f0 |= nb_mask[v]
        f1 = 0
        for v in S1: f1 |= nb_mask[v]
        # Pick S4 from R4 = FULL & ~f0 (size 7 or 8) via greedy
        R4 = FULL & ~f0
        S4 = max_is_residual(R4, limit_nodes=5000)[:8]
        f4 = 0
        for v in S4: f4 |= nb_mask[v]
        R2 = FULL & ~f1
        R3 = FULL & ~f4
        sol = max_is_residual(R2 | R3, limit_nodes=15000)
        S2 = [v for v in sol if (R2 >> v) & 1]
        S3 = [v for v in sol if not ((R2 >> v) & 1)]
        tot = len(S0) + len(S1) + len(S2) + len(S3) + len(S4)
        c = [len(S0), len(S1), len(S2), len(S3), len(S4)]
        Q_all = max(c[t]**2 + (c[(t-1)%5]+c[(t+1)%5])*(c[(t-2)%5]+c[(t+2)%5]) for t in range(5))
        results.append((Q_all, tot, c, S0, S1, S2, S3, S4))
        if Q_all >= 321 or tot >= 40:
            print(f"  *** 1-CRYSTAL HIT #{s_idx}: tot={tot} Q_max={Q_all} c={c} ***")

    results.sort(key=lambda x: (x[0], x[1]), reverse=True)
    print("Top 10 interlocked/split 17-crystal seeds:")
    seeds = []
    for rank, (qa, tot, c, S0, S1, S2, S3, S4) in enumerate(results[:48]):
        if rank < 10:
            print(f"  #{rank+1}: tot={tot} Q_max={qa} c={c}")
        verts = ([(0, list(dec4(v))) for v in S0] +
                 [(1, list(dec4(v))) for v in S1] +
                 [(2, list(dec4(v))) for v in S2] +
                 [(3, list(dec4(v))) for v in S3] +
                 [(4, list(dec4(v))) for v in S4])
        seeds.append(verts)

    out_path = "/home/callard/shannon/research/02_discovery_stages/stage21/engines/seeds_c5_c7c_d4_interlock17.json"
    with open(out_path, "w") as f:
        json.dump({"graph": "C5 x (C_7^c)^4", "num_seeds": len(seeds), "seeds": seeds}, f)
    print(f"Saved {len(seeds)} seeds -> {out_path}")

if __name__ == "__main__":
    main()
