#!/usr/bin/env python3
"""Build primal C_5 x C_7^4 (108-crystal unbalanced & split) and C_5 x C_7^5
(baseR5 Q_0=134,753 + high-port b=9..15 co-evolution seeds via exact 5D FFT alignment
+ balanced 23x33=759 seeds) for RTX 4090 Strike P1 & P3."""
import json, random
import numpy as np

def dec5(v): return ((v//2401)%7, (v//343)%7, (v//49)%7, (v//7)%7, v%7)
def enc5(t): return t[0]*2401 + t[1]*343 + t[2]*49 + t[3]*7 + t[4]
def dec4(v): return ((v//343)%7, (v//49)%7, (v//7)%7, v%7)
def enc4(t): return t[0]*343 + t[1]*49 + t[2]*7 + t[3]

def close_c7(p, q):
    return all(((p[i] - q[i]) % 7) in (0, 1, 6) for i in range(len(p)))

def verify_c5_c7(verts, d):
    by_a = [[] for _ in range(5)]
    for a, p in verts:
        by_a[a].append(tuple(p))
    for a in range(5):
        p1, p2 = by_a[a], by_a[(a+1)%5]
        for i in range(len(p1)):
            for j in range(i+1, len(p1)):
                if close_c7(p1[i], p1[j]): return False
        for u in p1:
            for v in p2:
                if close_c7(u, v): return False
    return True

def build_d4_seeds():
    s4 = [tuple(map(int, ln.split())) for ln in open("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt") if ln.strip()]
    assert len(s4) == 108
    offs4 = np.array(np.meshgrid(*[[-1,0,1]]*4, indexing="ij")).reshape(4, -1).T
    p7 = np.array([343, 49, 7, 1], dtype=np.int32)
    nv4 = 2401

    # Find 1-tight mates of s4
    cnt = np.zeros(nv4, dtype=np.int16)
    blk = np.zeros(nv4, dtype=np.int32)
    in_s4 = set(enc4(p) for p in s4)
    for si, p in enumerate(s4):
        idx = (((np.asarray(p)[None, :] + offs4) % 7) * p7[None, :]).sum(axis=1)
        cnt[idx] += 1
        blk[idx] += si
    mates = {}
    for v in np.where(cnt == 1)[0]:
        if int(v) not in in_s4:
            mates.setdefault(int(blk[v]), []).append(dec4(int(v)))

    # Build 24 seeds: unbalanced (U0=B, U1=H, U4=V, U2 u U3 <= shifted s4 avoiding F) + balanced splits
    seeds = []
    rng = random.Random(21404)
    # 1) Greedy max independent 1-tight port set on s4
    port_blks = list(mates.keys())
    for trial in range(12):
        rng.shuffle(port_blks)
        S_idx = []
        Q_pts = []
        for bi in port_blks:
            q = rng.choice(mates[bi])
            if all(not close_c7(q, q2) for q2 in Q_pts):
                S_idx.append(bi)
                Q_pts.append(q)
        S_set = set(S_idx)
        B = [s4[i] for i in range(108) if i not in S_set]
        H = [s4[i] for i in S_idx]
        V = Q_pts
        # Mark N[H], N[V]
        h_mask = np.zeros(nv4, dtype=np.bool_)
        v_mask = np.zeros(nv4, dtype=np.bool_)
        for p in H:
            h_mask[(((np.asarray(p)[None, :] + offs4) % 7) * p7[None, :]).sum(axis=1)] = True
        for p in V:
            v_mask[(((np.asarray(p)[None, :] + offs4) % 7) * p7[None, :]).sum(axis=1)] = True
        F = (h_mask & v_mask).reshape(7,7,7,7).astype(np.float64)
        # 4D FFT over all translates of s4 to minimize double-hits!
        X_arr = np.zeros((7,7,7,7), dtype=np.float64)
        for p in s4: X_arr[p] = 1.0
        # hits[sh] = sum_p F[(p+sh)%7] * X[p] = IFFT(FFT(F) * conj(FFT(X)))
        hits = np.rint(np.fft.ifftn(np.fft.fftn(F) * np.conj(np.fft.fftn(X_arr))).real).astype(np.int32)
        best_sh = tuple(int(x) for x in np.unravel_index(np.argmin(hits), (7,7,7,7)))
        Xs = [tuple((p[k] + best_sh[k]) % 7 for k in range(4)) for p in s4]
        U2 = [p for p in Xs if not h_mask[enc4(p)]]
        U3 = [p for p in Xs if h_mask[enc4(p)] and not v_mask[enc4(p)]]
        verts = ([(0, list(p)) for p in B] + [(1, list(p)) for p in H] +
                 [(2, list(p)) for p in U2] + [(3, list(p)) for p in U3] + [(4, list(p)) for p in V])
        assert verify_c5_c7(verts, 4)
        seeds.append(verts)

    # 2) 12 balanced 108-split seeds (split s4 into ~54+54)
    for trial in range(12):
        s_shuf = list(s4)
        rng.shuffle(s_shuf)
        cut = rng.randint(46, 62)
        U0, U1 = s_shuf[:cut], s_shuf[cut:]
        h_mask = np.zeros(nv4, dtype=np.bool_)
        for p in U1:
            h_mask[(((np.asarray(p)[None, :] + offs4) % 7) * p7[None, :]).sum(axis=1)] = True
        b_mask = np.zeros(nv4, dtype=np.bool_)
        for p in U0:
            b_mask[(((np.asarray(p)[None, :] + offs4) % 7) * p7[None, :]).sum(axis=1)] = True
        sh = tuple(rng.randrange(7) for _ in range(4))
        Xs = [tuple((p[k] + sh[k]) % 7 for k in range(4)) for p in s4]
        U2 = [p for p in Xs if not h_mask[enc4(p)]]
        U3 = [p for p in Xs if p not in set(U2)]
        u3_mask = np.zeros(nv4, dtype=np.bool_)
        for p in U3:
            u3_mask[(((np.asarray(p)[None, :] + offs4) % 7) * p7[None, :]).sum(axis=1)] = True
        sh2 = tuple(rng.randrange(7) for _ in range(4))
        Ys = [tuple((p[k] + sh2[k]) % 7 for k in range(4)) for p in s4]
        U4 = [p for p in Ys if not b_mask[enc4(p)] and not u3_mask[enc4(p)]]
        verts = ([(0, list(p)) for p in U0] + [(1, list(p)) for p in U1] +
                 [(2, list(p)) for p in U2] + [(3, list(p)) for p in U3] + [(4, list(p)) for p in U4])
        assert verify_c5_c7(verts, 4)
        seeds.append(verts)

    out = "/home/callard/shannon/research/02_discovery_stages/stage21/engines/seeds_c5_c7_d4_108.json"
    with open(out, "w") as f:
        json.dump({"graph": "C5 x C_7^4", "num_seeds": len(seeds), "seeds": seeds}, f)
    best_q = max((len([1 for a,_ in v if a==0])**2 +
                  (len([1 for a,_ in v if a in (1,4)]) * len([1 for a,_ in v if a in (2,3)])))
                 for v in seeds)
    print(f"Wrote {len(seeds)} C_5 x C_7^4 seeds (max Q_0={best_q}) -> {out}")

def build_d5_coev_seeds():
    # Start from existing baseR5 seeds (16 at Q_0=134,753) + add high-port b=9..15 co-evolution seeds from 126-pool!
    b5_seeds = json.load(open("/home/callard/shannon/research/02_discovery_stages/stage21/engines/seeds_c5_c7_d5_baseR5.json"))["seeds"][:16]
    pool = json.load(open("/home/callard/shannon/research/02_discovery_stages/stage20/engines/c2_highport_367_pool.json"))["crystals"]
    offs5 = np.array(np.meshgrid(*[[-1,0,1]]*5, indexing="ij")).reshape(5, -1).T
    p7 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
    nv5 = 16807

    # Sort pool by t1_ext descending, build top 24 high-port (b=9..15) seeds with 5D FFT aligned X!
    pool_sorted = sorted(pool, key=lambda c: (c["t1_ext"], c["t2_ext"]), reverse=True)
    coev = list(b5_seeds)
    rng = random.Random(21505)

    for ci, crys in enumerate(pool_sorted[:24]):
        pts = [dec5(v) for v in crys["verts"]]
        cnt = np.zeros(nv5, dtype=np.int16)
        blk = np.zeros(nv5, dtype=np.int32)
        in_set = set(crys["verts"])
        for si, p in enumerate(pts):
            idx = (((np.asarray(p)[None, :] + offs5) % 7) * p7[None, :]).sum(axis=1)
            cnt[idx] += 1
            blk[idx] += si
        mates = {}
        for v in np.where(cnt == 1)[0]:
            if int(v) not in in_set:
                mates.setdefault(int(blk[v]), []).append(dec5(int(v)))
        # Pick maximum pairwise-independent 1-tight port set greedily
        best_S, best_Q = [], []
        keys = list(mates.keys())
        for _ in range(8):
            rng.shuffle(keys)
            Si, Qi = [], []
            for bi in keys:
                q = rng.choice(mates[bi])
                if all(not close_c7(q, q2) for q2 in Qi):
                    Si.append(bi); Qi.append(q)
            if len(Si) > len(best_S):
                best_S, best_Q = Si, Qi
        b = len(best_S)
        S_set = set(best_S)
        B = [pts[i] for i in range(367) if i not in S_set]
        H = [pts[i] for i in best_S]
        V = best_Q
        h_mask = np.zeros(nv5, dtype=np.bool_)
        v_mask = np.zeros(nv5, dtype=np.bool_)
        for p in H:
            h_mask[(((np.asarray(p)[None, :] + offs5) % 7) * p7[None, :]).sum(axis=1)] = True
        for p in V:
            v_mask[(((np.asarray(p)[None, :] + offs5) % 7) * p7[None, :]).sum(axis=1)] = True
        F = (h_mask & v_mask).reshape(7,7,7,7,7).astype(np.float64)
        X_arr = np.zeros((7,7,7,7,7), dtype=np.float64)
        for p in pts: X_arr[p] = 1.0
        hits = np.rint(np.fft.ifftn(np.fft.fftn(F) * np.conj(np.fft.fftn(X_arr))).real).astype(np.int32)
        best_sh = tuple(int(x) for x in np.unravel_index(np.argmin(hits), (7,7,7,7,7)))
        min_dh = int(hits[best_sh])
        Xs = [tuple((p[k] + best_sh[k]) % 7 for k in range(5)) for p in pts]
        U2 = [p for p in Xs if not h_mask[enc5(p)]]
        U3 = [p for p in Xs if h_mask[enc5(p)] and not v_mask[enc5(p)]]
        verts = ([(0, list(p)) for p in B] + [(1, list(p)) for p in H] +
                 [(2, list(p)) for p in U2] + [(3, list(p)) for p in U3] + [(4, list(p)) for p in V])
        if ci < 4:
            assert verify_c5_c7(verts, 5)
        Q0 = len(B)**2 + (len(H)+len(V))*(len(U2)+len(U3))
        if ci < 6:
            print(f"  coev #{ci}: t1={crys['t1_ext']} b={b} dh={min_dh} |X|={len(U2)+len(U3)} Q_0={Q0}")
        coev.append(verts)

    out = "/home/callard/shannon/research/02_discovery_stages/stage21/engines/seeds_c5_c7_d5_coev.json"
    with open(out, "w") as f:
        json.dump({"graph": "C5 x C_7^5", "num_seeds": len(coev), "seeds": coev}, f)
    print(f"Wrote {len(coev)} C_5 x C_7^5 co-evolution seeds (16 baseR5 + 24 high-port) -> {out}")

if __name__ == "__main__":
    build_d4_seeds()
    build_d5_coev_seeds()
