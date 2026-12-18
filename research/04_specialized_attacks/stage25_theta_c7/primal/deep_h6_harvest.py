import os
import sys
import json
import time
import itertools
import numpy as np
import cvxpy as cp

LETTERS = ["B", "N", "A", "D", "H", "V"]
SEP_PAIRS = {
    (0, 4), (0, 5),
    (1, 2), (1, 3), (1, 4), (1, 5),
    (2, 3), (2, 4),
    (3, 5),
}
SEP = [[False] * 6 for _ in range(6)]
for u, v in SEP_PAIRS:
    SEP[u][v] = True
    SEP[v][u] = True
H6_EDGES = [(u, v) for u in range(6) for v in range(u + 1, 6) if not SEP[u][v]]

def solve_vartheta_h6(weights):
    w = np.array(weights, dtype=float)
    M = cp.Variable((7, 7), symmetric=True)
    x = M[0, 1:]
    Y = M[1:, 1:]
    constraints = [M >> 0, M[0, 0] == 1, cp.diag(Y) == x]
    for u, v in H6_EDGES:
        constraints.append(Y[u, v] == 0)
    prob = cp.Problem(cp.Maximize(w @ x), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    return float(prob.value), np.array(x.value, dtype=float)

def closed_nbr_set(d, S):
    out = set()
    deltas = list(itertools.product((-1, 0, 1), repeat=d))
    for v in S:
        for dd in deltas:
            out.add(tuple((v[j] + dd[j]) % 7 for j in range(d)))
    return out

def verify_h6(d, ports):
    def conf(a, b):
        for j in range(d):
            dd = abs(a[j] - b[j])
            if dd > 3: dd = 7 - dd
            if dd >= 2: return False
        return True
    for L in range(6):
        P = list(ports[L])
        if len(P) != len(set(P)): return False
        for i in range(len(P)):
            for k in range(i + 1, len(P)):
                if conf(P[i], P[k]): return False
    for L1, L2 in SEP_PAIRS:
        for x in ports[L1]:
            for y in ports[L2]:
                if conf(x, y): return False
    return True

def generate_diverse_max_sets(d, base_I, target_count=300, seed=101):
    """
    Generate diverse size-|base_I| independent sets via BOTH (1,1)-plateau walks AND
    localized (2,2)/(3,3)/(4,4) ruin-and-recreate chains to jump to LARGER h = |I1 \ I2|!
    """
    rng = np.random.default_rng(seed)
    N = 7 ** d
    M = len(base_I)
    p7 = [7 ** j for j in range(d)]
    deltas = list(itertools.product((-1, 0, 1), repeat=d))

    def to_id(v): return sum(int(v[j]) * p7[j] for j in range(d))
    def from_id(u):
        res = []
        for _ in range(d): res.append(int(u % 7)); u //= 7
        return tuple(res)

    nbrs = []
    for u in range(N):
        v = from_id(u)
        nbrs.append([to_id(tuple((v[j] + dd[j]) % 7 for j in range(d))) for dd in deltas])

    base_ids = [to_id(v) for v in base_I]
    found = [list(base_I)]
    seen = {frozenset(base_ids)}

    # Maintain a pool of discovered size-M sets and mutate from the pool!
    pool = [set(base_ids)]

    for attempt in range(target_count * 4):
        if len(found) >= target_count:
            break
        cur = set(pool[rng.integers(len(pool))])
        conf_cnt = [0] * N
        for u in cur:
            for nb in nbrs[u]: conf_cnt[nb] += 1

        # Alternate between plateau walks and local ruin-and-recreate + greedy/1-2 repair!
        mode = attempt % 3
        if mode == 0:
            # Longer plateau walk
            steps = int(rng.choice([3, 6, 12, 20, 40, 80, 150]))
            for _ in range(steps):
                t1 = [u for u in range(N) if conf_cnt[u] == 1 and u not in cur]
                if not t1: break
                y = int(t1[rng.integers(len(t1))])
                x = next(nb for nb in nbrs[y] if nb in cur)
                cur.remove(x)
                for nb in nbrs[x]: conf_cnt[nb] -= 1
                cur.add(y)
                for nb in nbrs[y]: conf_cnt[nb] += 1
        else:
            # Ruin k nearby active vertices and repair back to size M via (1,2) swaps + plateau!
            cur_list = list(cur)
            c0 = cur_list[rng.integers(len(cur_list))]
            v0 = from_id(c0)
            # Collect active vertices at small L_inf distance from c0
            near = []
            for u in cur_list:
                vu = from_id(u)
                dm = max(min(abs(vu[j] - v0[j]), 7 - abs(vu[j] - v0[j])) for j in range(d))
                if dm <= 2: near.append(u)
            rng.shuffle(near)
            k_drop = min(len(near), int(rng.choice([3, 5, 7, 10])))
            for u in near[:k_drop]:
                cur.remove(u)
                for nb in nbrs[u]: conf_cnt[nb] -= 1
            # Greedy refill
            while True:
                fr = [u for u in range(N) if conf_cnt[u] == 0]
                if not fr: break
                y = int(fr[rng.integers(len(fr))])
                cur.add(y)
                for nb in nbrs[y]: conf_cnt[nb] += 1
            # Quick (1,2) repair back to size M
            for _ in range(80):
                if len(cur) >= M: break
                t1 = [u for u in range(N) if conf_cnt[u] == 1 and u not in cur]
                if not t1: break
                # Check if any active x has 2 non-adjacent tight1 neighbors
                by_blk = {}
                upgraded = False
                for y in t1:
                    x = next(nb for nb in nbrs[y] if nb in cur)
                    if x in by_blk:
                        for prev_y in by_blk[x]:
                            if y not in nbrs[prev_y]:
                                cur.remove(x)
                                for nb in nbrs[x]: conf_cnt[nb] -= 1
                                cur.add(prev_y)
                                for nb in nbrs[prev_y]: conf_cnt[nb] += 1
                                cur.add(y)
                                for nb in nbrs[y]: conf_cnt[nb] += 1
                                while True:
                                    fr = [u for u in range(N) if conf_cnt[u] == 0]
                                    if not fr: break
                                    z = int(fr[rng.integers(len(fr))])
                                    cur.add(z)
                                    for nb in nbrs[z]: conf_cnt[nb] += 1
                                upgraded = True
                                break
                        if upgraded: break
                        by_blk[x].append(y)
                    else:
                        by_blk[x] = [y]
                if not upgraded:
                    # Plateau step
                    y = int(t1[rng.integers(len(t1))])
                    x = next(nb for nb in nbrs[y] if nb in cur)
                    cur.remove(x)
                    for nb in nbrs[x]: conf_cnt[nb] -= 1
                    cur.add(y)
                    for nb in nbrs[y]: conf_cnt[nb] += 1

        if len(cur) == M:
            fs = frozenset(cur)
            if fs not in seen:
                seen.add(fs)
                pts = [from_id(u) for u in cur]
                found.append(pts)
                if len(pool) < 80:
                    pool.append(set(cur))

    return found

def deep_fft_h6_harvest(d, base_I, label, n_pool=250, n_pairs=600, n_I3_tmpls=96, seed=77):
    t0 = time.time()
    rng = np.random.default_rng(seed)
    M = len(base_I)
    shape = (7,) * d

    pool = generate_diverse_max_sets(d, base_I, target_count=n_pool, seed=seed)
    print(f"\n=== DEEP MULTI-SEED FFT H_6 HARVEST [{label}] (d={d}, M={M}, pool={len(pool)} distinct M-sets) ===", flush=True)

    # Precompute I3 FFT templates: diverse pool members + signed permutations!
    I3_tmpls = []
    seen_t = set()
    def add_t(T):
        fs = frozenset(T)
        if fs in seen_t: return
        seen_t.add(fs)
        arr = np.zeros(shape, dtype=np.float64)
        for v in T: arr[v] = 1.0
        I3_tmpls.append((T, np.conj(np.fft.fftn(arr))))

    for k in range(min(n_I3_tmpls // 2, len(pool))):
        add_t(pool[k * max(1, len(pool) // max(1, n_I3_tmpls // 2))])
    for _ in range(n_I3_tmpls // 2):
        T0 = pool[rng.integers(min(20, len(pool)))]
        perm = rng.permutation(d)
        sgn = rng.choice([-1, 1], size=d)
        add_t([tuple((int(sgn[j]) * v[perm[j]]) % 7 for j in range(d)) for v in T0])

    # Pair up diverse (I1, I2) from pool with varying h = |I1 \ I2| (targeting h = 2..20!)
    pool_sets = [set(p) for p in pool]
    cand_pairs = []
    seen_p = set()
    # First check all pairs involving first 15 pool sets
    for i in range(min(20, len(pool))):
        for j in range(i + 1, len(pool)):
            h = len(pool_sets[i] - pool_sets[j])
            if 1 <= h <= (12 if d == 3 else 24):
                cand_pairs.append((h, i, j))
    # Sort to get wide spread of h values!
    rng.shuffle(cand_pairs)
    cand_pairs.sort(key=lambda x: (x[0] > (8 if d == 3 else 14), -x[0]))
    if len(cand_pairs) > n_pairs:
        # Keep mix of small, medium, and large h
        small = [p for p in cand_pairs if p[0] <= 4][:n_pairs // 3]
        med = [p for p in cand_pairs if 5 <= p[0] <= 10][:n_pairs // 3]
        big = [p for p in cand_pairs if p[0] > 10][:n_pairs // 3]
        cand_pairs = small + med + big

    print(f"  Testing {len(cand_pairs)} pairs (h range: {min(p[0] for p in cand_pairs)}..{max(p[0] for p in cand_pairs)}) x {len(I3_tmpls)} I3-tmpls...", flush=True)

    best_th = float(M)
    best_a2 = M * M
    best_th_rec = None
    best_a2_rec = None

    for h, i, j in cand_pairs:
        I1_set, I2_set = pool_sets[i], pool_sets[j]
        B = I1_set & I2_set
        H = I1_set - I2_set
        V = I2_set - I1_set
        NH = closed_nbr_set(d, H)
        NV = closed_nbr_set(d, V)
        F = NH & NV

        arr_F = np.zeros(shape, dtype=np.float64)
        for v in F: arr_F[v] = 1.0
        fft_F = np.fft.fftn(arr_F)

        min_hits = M + 1
        best_s = None
        best_T = None
        for T, cfft_T in I3_tmpls:
            corr = np.fft.ifftn(fft_F * cfft_T).real
            fidx = int(np.argmin(corr))
            hits = int(round(corr.flat[fidx]))
            if hits < min_hits:
                min_hits = hits
                best_s = tuple(int(x) for x in np.unravel_index(fidx, shape))
                best_T = T
                if hits == 0:
                    break

        nad = M - min_hits
        a2_val = max(M * M, (M - h) * (M - h) + 2 * h * nad)
        if a2_val > best_a2 or (h > min_hits and min_hits <= 3):
            I3_sh = [tuple((v[k] + best_s[k]) % 7 for k in range(d)) for v in best_T]
            N_set = [v for v in I3_sh if v not in NH and v not in NV]
            A_set = [v for v in I3_sh if v not in NH and v in NV]
            D_set = [v for v in I3_sh if v in NH and v not in NV]
            cnt = [len(B), len(N_set), len(A_set), len(D_set), len(H), len(V)]
            th, _ = solve_vartheta_h6(cnt)
            if th > best_th + 1e-6 or a2_val > best_a2:
                ports = [list(B), N_set, A_set, D_set, list(H), list(V)]
                if verify_h6(d, ports):
                    if th > best_th + 1e-6:
                        best_th = th
                        best_th_rec = (th, cnt, a2_val, ports)
                        print(f"  [NEW th] h={h:2d} hits={min_hits:2d} cnt={cnt} -> th={th:.6f} (r={th**(1/d):.6f}) H6^2={a2_val}", flush=True)
                    if a2_val > best_a2:
                        best_a2 = a2_val
                        best_a2_rec = (th, cnt, a2_val, ports)
                        print(f"  [NEW a2] h={h:2d} hits={min_hits:2d} cnt={cnt} -> th={th:.6f} (r={th**(1/d):.6f}) H6^2={a2_val}", flush=True)

    print(f"  Done in {time.time() - t0:.2f}s. Best th={best_th:.6f} (r={best_th**(1/d):.6f}), best H6^2={best_a2}", flush=True)
    return best_th_rec, best_a2_rec

def check_chirality_full(d, verts):
    shape = (7,) * d
    arr = np.zeros(shape, dtype=np.float64)
    for v in verts: arr[tuple(v)] = 1.0
    f = np.fft.fftn(arr)
    conv = np.fft.ifftn(f * f).real
    raw_ch = int(round(conv[(0,) * d]))
    max_inv = int(round(np.max(conv)))
    min_inv = int(round(np.min(conv)))
    min_idx = tuple(int(x) for x in np.unravel_index(int(np.argmin(conv)), shape))
    return raw_ch, min_inv, max_inv, min_idx

def shift_to_min_chirality(d, verts):
    raw_ch, min_inv, max_inv, c_min = check_chirality_full(d, verts)
    t = tuple((3 * c) % 7 for c in c_min)
    shifted = [tuple((v[j] + t[j]) % 7 for j in range(d)) for v in verts]
    raw2, min2, max2, _ = check_chirality_full(d, shifted)
    assert raw2 == min_inv
    return shifted, raw2, max2

def build_best_h6_product(ports1, ports2):
    pairs_a = [(0,0), (1,5), (3,5), (2,4), (4,1), (4,3), (5,2)]
    pairs_b = [(0,0), (1,4), (3,4), (2,5), (4,1), (4,2), (5,3)]
    def build(ps):
        out = []
        for L1, L2 in ps:
            for u in ports1[L1]:
                for v in ports2[L2]:
                    out.append(tuple(int(x) for x in u) + tuple(int(x) for x in v))
        return out
    wa, wb = build(pairs_a), build(pairs_b)
    return wa if len(wa) >= len(wb) else wb

def verify_indep_fast(d, verts):
    if len(verts) != len(set(verts)): return False
    vset = set(verts)
    deltas = list(itertools.product((-1, 0, 1), repeat=d))
    for v in verts:
        for dd in deltas:
            u = tuple((v[j] + dd[j]) % 7 for j in range(d))
            if u != v and u in vset: return False
    return True

def main():
    primal_dir = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/"
    with open(primal_dir + "c7_d3_chiral_best.json") as f:
        I1_d3 = [tuple(v) for v in json.load(f)["vertices"]]
    with open(primal_dir + "euler_d4_108.json") as f:
        I1_d4 = [tuple(v) for v in json.load(f)["vertices"]]

    r3_th, r3_a2 = deep_fft_h6_harvest(3, I1_d3, "C7_3_deep", n_pool=250, n_pairs=600, n_I3_tmpls=120, seed=333)
    r4_th, r4_a2 = deep_fft_h6_harvest(4, I1_d4, "C7_4_deep", n_pool=200, n_pairs=500, n_I3_tmpls=96,  seed=444)

    # Save upgraded H_6(3) and H_6(4) if better!
    if r3_th:
        with open(primal_dir + "h6_d3_deep_best.json", "w") as f:
            json.dump({"d": 3, "counts": [int(x) for x in r3_th[1]], "vartheta_h6": float(r3_th[0]),
                       "rate": float(r3_th[0]**(1/3)), "h6_pow2": int(r3_th[2]),
                       "ports": {LETTERS[L]: [[int(c) for c in v] for v in r3_th[3][L]] for L in range(6)}}, f, indent=2)
    if r4_th:
        with open(primal_dir + "h6_d4_deep_best.json", "w") as f:
            json.dump({"d": 4, "counts": [int(x) for x in r4_th[1]], "vartheta_h6": float(r4_th[0]),
                       "rate": float(r4_th[0]**(1/4)), "h6_pow2": int(r4_th[2]),
                       "ports": {LETTERS[L]: [[int(c) for c in v] for v in r4_th[3][L]] for L in range(6)}}, f, indent=2)

    print("\n=== ASSEMBLING UPGRADED NON-PRODUCT CHIRAL PORT-COUPLED WITNESSES ===", flush=True)
    cands3 = [c for c in [r3_th, r3_a2] if c is not None]
    cands4 = [c for c in [r4_th, r4_a2] if c is not None]

    # d = 6: H_6(3) x H_6(3)
    best_w6 = None
    best_info6 = None
    for a in cands3:
        for b in cands3:
            w = build_best_h6_product(a[3], b[3])
            if best_w6 is None or len(w) > len(best_w6):
                best_w6 = w; best_info6 = (a[1], b[1])
    if best_w6:
        w6, raw6, max6 = shift_to_min_chirality(6, best_w6)
        ok6 = verify_indep_fast(6, w6)
        p6a, p6b = len(set(v[:3] for v in w6)), len(set(v[3:] for v in w6))
        print(f"  [d=6 H_6(3)xH_6(3)] size={len(w6)} (r={len(w6)**(1/6):.6f}) valid={ok6} raw|S∩-S|={raw6} max_c={max6} ({100*max6/len(w6):.1f}%) proj={p6a}x{p6b}", flush=True)
        if ok6 and len(w6) >= 1093:
            with open(primal_dir + "d6_h6_3x3_chiral_witness.json", "w") as f:
                json.dump({"d": 6, "size": len(w6), "rate": float(len(w6)**(1/6)),
                           "chiral_overlap": raw6, "max_inversion_overlap": max6,
                           "proj_first3": p6a, "proj_last3": p6b,
                           "meta": f"deep H6(3)xH6(3) {best_info6}",
                           "vertices": [[int(c) for c in v] for v in w6]}, f)

    # d = 7: H_6(3) x H_6(4)
    best_w7 = None
    best_info7 = None
    for a in cands3:
        for b in cands4:
            w = build_best_h6_product(a[3], b[3])
            if best_w7 is None or len(w) > len(best_w7):
                best_w7 = w; best_info7 = (a[1], b[1])
    if best_w7:
        w7, raw7, max7 = shift_to_min_chirality(7, best_w7)
        ok7 = verify_indep_fast(7, w7)
        p7a, p7b = len(set(v[:3] for v in w7)), len(set(v[3:] for v in w7))
        print(f"  [d=7 H_6(3)xH_6(4)] size={len(w7)} (r={len(w7)**(1/7):.6f}) valid={ok7} raw|S∩-S|={raw7} max_c={max7} ({100*max7/len(w7):.1f}%) proj={p7a}x{p7b} [+{len(w7)-3430} over chiral 3,430, +{len(w7)-3564} over 33x108!!]", flush=True)
        if ok7 and len(w7) >= 3568:
            with open(primal_dir + "d7_h6_3x4_chiral_witness.json", "w") as f:
                json.dump({"d": 7, "size": len(w7), "rate": float(len(w7)**(1/7)),
                           "chiral_overlap": raw7, "max_inversion_overlap": max7,
                           "proj_first3": p7a, "proj_last4": p7b,
                           "meta": f"deep H6(3)xH6(4) non-product chiral {best_info7}",
                           "vertices": [[int(c) for c in v] for v in w7]}, f)

    # d = 8: H_6(4) x H_6(4) size check
    if cands4:
        b8 = max(c[2] for c in cands4)
        print(f"  [d=8 H_6(4)xH_6(4)] size={b8} (r={b8**(1/8):.6f}, vs 108^2=11664)", flush=True)

if __name__ == "__main__":
    main()
