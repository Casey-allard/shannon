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

def build_graph_struct(d):
    N = 7 ** d
    p7 = [7 ** j for j in range(d)]
    deltas = list(itertools.product((-1, 0, 1), repeat=d))
    coords = []
    for u in range(N):
        t = u; c = []
        for _ in range(d): c.append(t % 7); t //= 7
        coords.append(tuple(c))
    nbrs = []
    for u in range(N):
        v = coords[u]
        nbrs.append([sum(((v[j] + dd[j]) % 7) * p7[j] for j in range(d)) for dd in deltas])
    nbr_sets = [set(nb) for nb in nbrs]
    return N, p7, coords, nbrs, nbr_sets

def repair_I3_avoiding_F(N, nbrs, nbr_sets, init_ids, forb_mask, target_M, rng, max_steps=180):
    """
    Fast DLS repair on the restricted graph C_7^d \ F!
    Starts from FFT-best shifted I3 \ F and repairs lost vertices back toward target_M!
    """
    cur = set(u for u in init_ids if not forb_mask[u])
    conf_cnt = [0] * N
    for u in cur:
        for nb in nbrs[u]: conf_cnt[nb] += 1

    def fill():
        while True:
            fr = [u for u in range(N) if not forb_mask[u] and conf_cnt[u] == 0]
            if not fr: break
            y = int(fr[rng.integers(len(fr))])
            cur.add(y)
            for nb in nbrs[y]: conf_cnt[nb] += 1

    fill()
    best = set(cur)
    if len(best) >= target_M:
        return list(best)

    for st in range(max_steps):
        if len(best) >= target_M:
            break
        t1 = [u for u in range(N) if not forb_mask[u] and conf_cnt[u] == 1 and u not in cur]
        if not t1:
            break
        # Check for any (1,2)-swap!
        by_blk = {}
        upgraded = False
        for y in t1:
            x = next(nb for nb in nbrs[y] if nb in cur)
            if x in by_blk:
                for py in by_blk[x]:
                    if y not in nbr_sets[py]:
                        cur.remove(x)
                        for nb in nbrs[x]: conf_cnt[nb] -= 1
                        cur.add(py)
                        for nb in nbrs[py]: conf_cnt[nb] += 1
                        cur.add(y)
                        for nb in nbrs[y]: conf_cnt[nb] += 1
                        fill()
                        if len(cur) > len(best): best = set(cur)
                        upgraded = True
                        break
                if upgraded: break
                by_blk[x].append(y)
            else:
                by_blk[x] = [y]
        if not upgraded:
            y = int(t1[rng.integers(len(t1))])
            x = next(nb for nb in nbrs[y] if nb in cur)
            cur.remove(x)
            for nb in nbrs[x]: conf_cnt[nb] -= 1
            cur.add(y)
            for nb in nbrs[y]: conf_cnt[nb] += 1
            fill()
            if len(cur) > len(best): best = set(cur)
    return list(best)

def harvest_with_repair(d, base_verts, label, n_pool=250, n_pairs=300, seed=99):
    t0 = time.time()
    rng = np.random.default_rng(seed)
    N, p7, coords, nbrs, nbr_sets = build_graph_struct(d)
    M = len(base_verts)
    shape = (7,) * d
    def to_id(v): return sum(int(v[j]) * p7[j] for j in range(d))

    # Build pool of diverse M-sets (reusing local ruin + plateau)
    base_ids = [to_id(v) for v in base_verts]
    pool = [set(base_ids)]
    seen = {frozenset(base_ids)}
    for att in range(n_pool * 4):
        if len(pool) >= n_pool: break
        cur = set(pool[rng.integers(len(pool))])
        conf_cnt = [0] * N
        for u in cur:
            for nb in nbrs[u]: conf_cnt[nb] += 1
        if att % 2 == 0:
            for _ in range(int(rng.choice([4, 8, 16, 32, 64, 120]))):
                t1 = [u for u in range(N) if conf_cnt[u] == 1 and u not in cur]
                if not t1: break
                y = int(t1[rng.integers(len(t1))])
                x = next(nb for nb in nbrs[y] if nb in cur)
                cur.remove(x)
                for nb in nbrs[x]: conf_cnt[nb] -= 1
                cur.add(y)
                for nb in nbrs[y]: conf_cnt[nb] += 1
        else:
            # Local ruin-and-repair
            clist = list(cur)
            c0 = clist[rng.integers(len(clist))]
            v0 = coords[c0]
            near = [u for u in clist if max(min(abs(coords[u][j]-v0[j]), 7-abs(coords[u][j]-v0[j])) for j in range(d)) <= 2]
            rng.shuffle(near)
            for u in near[:min(len(near), int(rng.choice([3, 5, 8])))]:
                cur.remove(u)
                for nb in nbrs[u]: conf_cnt[nb] -= 1
            cur = set(repair_I3_avoiding_F(N, nbrs, nbr_sets, list(cur), [False]*N, M, rng, max_steps=60))
        if len(cur) == M:
            fs = frozenset(cur)
            if fs not in seen:
                seen.add(fs); pool.append(cur)

    # Precompute I3 FFT templates
    tmpls = []
    for k in range(min(40, len(pool))):
        T = [coords[u] for u in pool[k * max(1, len(pool)//40)]]
        arr = np.zeros(shape, dtype=np.float64)
        for v in T: arr[v] = 1.0
        tmpls.append((T, np.conj(np.fft.fftn(arr))))

    # Collect diverse pairs with h in [2..16]
    pairs = []
    for i in range(min(25, len(pool))):
        for j in range(i + 1, len(pool)):
            h = len(pool[i] - pool[j])
            if 2 <= h <= (10 if d == 3 else 18):
                pairs.append((h, i, j))
    rng.shuffle(pairs)
    # Prioritize medium-to-large h!
    pairs.sort(key=lambda x: -x[0])
    chosen = pairs[:n_pairs // 2] + pairs[len(pairs)//2 : len(pairs)//2 + n_pairs // 2]

    print(f"\n=== FFT + RESTRICTED-DLS REPAIR H_6 HARVEST [{label}] (d={d}, M={M}, pool={len(pool)}, pairs={len(chosen)}) ===", flush=True)

    best_th = float(M)
    best_a2 = M * M
    best_th_rec = None
    best_a2_rec = None

    for h, i, j in chosen:
        B_ids = pool[i] & pool[j]
        H_ids = pool[i] - pool[j]
        V_ids = pool[j] - pool[i]
        NH = set()
        for u in H_ids: NH.update(nbrs[u])
        NV = set()
        for u in V_ids: NV.update(nbrs[u])
        F = NH & NV

        arr_F = np.zeros(shape, dtype=np.float64)
        for u in F: arr_F[coords[u]] = 1.0
        fft_F = np.fft.fftn(arr_F)

        min_hits = M + 1
        best_s = None; best_T = None
        for T, cfft_T in tmpls:
            corr = np.fft.ifftn(fft_F * cfft_T).real
            fidx = int(np.argmin(corr))
            hits = int(round(corr.flat[fidx]))
            if hits < min_hits:
                min_hits = hits
                best_s = tuple(int(x) for x in np.unravel_index(fidx, shape))
                best_T = T
                if hits == 0: break

        # Repair I3 on C_7^d \ F if hits is small!
        I3_init = [to_id(tuple((v[k] + best_s[k]) % 7 for k in range(d))) for v in best_T]
        if min_hits > 0 and min_hits <= h + 4:
            forb = [False] * N
            for u in F: forb[u] = True
            I3_rep = repair_I3_avoiding_F(N, nbrs, nbr_sets, I3_init, forb, M, rng, max_steps=160)
        else:
            I3_rep = [u for u in I3_init if u not in F]

        nad = len(I3_rep)
        a2_val = max(M * M, (M - h) * (M - h) + 2 * h * nad)
        if a2_val > best_a2 or nad > M - h:
            N_ids = [u for u in I3_rep if u not in NH and u not in NV]
            A_ids = [u for u in I3_rep if u not in NH and u in NV]
            D_ids = [u for u in I3_rep if u in NH and u not in NV]
            cnt = [len(B_ids), len(N_ids), len(A_ids), len(D_ids), len(H_ids), len(V_ids)]
            th, _ = solve_vartheta_h6(cnt)
            if th > best_th + 1e-6 or a2_val > best_a2:
                ports = [[coords[u] for u in lst] for lst in (B_ids, N_ids, A_ids, D_ids, H_ids, V_ids)]
                if verify_h6(d, ports):
                    if th > best_th + 1e-6:
                        best_th = th; best_th_rec = (th, cnt, a2_val, ports)
                        print(f"  [NEW th] h={h:2d} fft_hits={min_hits:2d}->NAD={nad:3d} cnt={cnt} -> th={th:.6f} (r={th**(1/d):.6f}) H6^2={a2_val}", flush=True)
                    if a2_val > best_a2:
                        best_a2 = a2_val; best_a2_rec = (th, cnt, a2_val, ports)
                        print(f"  [NEW a2] h={h:2d} fft_hits={min_hits:2d}->NAD={nad:3d} cnt={cnt} -> th={th:.6f} (r={th**(1/d):.6f}) H6^2={a2_val}", flush=True)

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

    r3_th, r3_a2 = harvest_with_repair(3, I1_d3, "C7_3_repaired", n_pool=250, n_pairs=350, seed=313)
    r4_th, r4_a2 = harvest_with_repair(4, I1_d4, "C7_4_repaired", n_pool=180, n_pairs=220, seed=414)

    # Also load previous bests for cross-combination!
    cands3 = [c for c in [r3_th, r3_a2] if c is not None]
    cands4 = [c for c in [r4_th, r4_a2] if c is not None]
    for fn, lst in [("h6_d3_best_theta.json", cands3), ("h6_d4_deep_best.json", cands4)]:
        p = primal_dir + fn
        if os.path.exists(p):
            with open(p) as f:
                d_obj = json.load(f)
            ports = [[tuple(v) for v in d_obj["ports"][L]] for L in LETTERS]
            lst.append((d_obj["vartheta_h6"], d_obj["counts"], d_obj["h6_pow2"], ports))

    # Save best H_6(3) and H_6(4)
    if cands3:
        cands3.sort(key=lambda x: -x[0])
        b3 = cands3[0]
        with open(primal_dir + "h6_d3_champion.json", "w") as f:
            json.dump({"d": 3, "counts": [int(x) for x in b3[1]], "vartheta_h6": float(b3[0]),
                       "rate": float(b3[0]**(1/3)), "h6_pow2": int(b3[2]),
                       "ports": {LETTERS[L]: [[int(c) for c in v] for v in b3[3][L]] for L in range(6)}}, f, indent=2)
    if cands4:
        cands4.sort(key=lambda x: -x[0])
        b4 = cands4[0]
        with open(primal_dir + "h6_d4_champion.json", "w") as f:
            json.dump({"d": 4, "counts": [int(x) for x in b4[1]], "vartheta_h6": float(b4[0]),
                       "rate": float(b4[0]**(1/4)), "h6_pow2": int(b4[2]),
                       "ports": {LETTERS[L]: [[int(c) for c in v] for v in b4[3][L]] for L in range(6)}}, f, indent=2)

    print("\n=== CHAMPION NON-PRODUCT CHIRAL PORT-COUPLED WITNESSES ===", flush=True)
    # Best d=6
    bw6, bi6 = None, None
    for a in cands3:
        for b in cands3:
            w = build_best_h6_product(a[3], b[3])
            if bw6 is None or len(w) > len(bw6): bw6 = w; bi6 = (a[1], b[1])
    if bw6:
        w6, raw6, max6 = shift_to_min_chirality(6, bw6)
        ok6 = verify_indep_fast(6, w6)
        p6a, p6b = len(set(v[:3] for v in w6)), len(set(v[3:] for v in w6))
        print(f"  [CHAMP d=6 H_6(3)xH_6(3)] size={len(w6)} (r={len(w6)**(1/6):.6f}) valid={ok6} raw|S∩-S|={raw6} max_c={max6} ({100*max6/len(w6):.1f}%) proj={p6a}x{p6b}", flush=True)
        if ok6:
            with open(primal_dir + "d6_h6_3x3_champion.json", "w") as f:
                json.dump({"d": 6, "size": len(w6), "rate": float(len(w6)**(1/6)),
                           "chiral_overlap": raw6, "max_inversion_overlap": max6,
                           "proj_first3": p6a, "proj_last3": p6b,
                           "meta": f"champion H6(3)xH6(3) {bi6}",
                           "vertices": [[int(c) for c in v] for v in w6]}, f)

    # Best d=7
    bw7, bi7 = None, None
    for a in cands3:
        for b in cands4:
            w = build_best_h6_product(a[3], b[3])
            if bw7 is None or len(w) > len(bw7): bw7 = w; bi7 = (a[1], b[1])
    if bw7:
        w7, raw7, max7 = shift_to_min_chirality(7, bw7)
        ok7 = verify_indep_fast(7, w7)
        p7a, p7b = len(set(v[:3] for v in w7)), len(set(v[3:] for v in w7))
        print(f"  [CHAMP d=7 H_6(3)xH_6(4)] size={len(w7)} (r={len(w7)**(1/7):.6f}) valid={ok7} raw|S∩-S|={raw7} max_c={max7} ({100*max7/len(w7):.1f}%) proj={p7a}x{p7b} [+{len(w7)-3430} over chiral 3,430!!]", flush=True)
        if ok7:
            with open(primal_dir + "d7_h6_3x4_champion.json", "w") as f:
                json.dump({"d": 7, "size": len(w7), "rate": float(len(w7)**(1/7)),
                           "chiral_overlap": raw7, "max_inversion_overlap": max7,
                           "proj_first3": p7a, "proj_last4": p7b,
                           "meta": f"champion H6(3)xH6(4) non-product chiral {bi7}",
                           "vertices": [[int(c) for c in v] for v in w7]}, f)

    # Best d=8
    bw8, bi8 = None, None
    for a in cands4:
        for b in cands4:
            w = build_best_h6_product(a[3], b[3])
            if bw8 is None or len(w) > len(bw8): bw8 = w; bi8 = (a[1], b[1])
    if bw8:
        print(f"  [CHAMP d=8 H_6(4)xH_6(4)] size={len(bw8)} (r={len(bw8)**(1/8):.6f}, +{len(bw8)-11664} over 108^2) counts={bi8}", flush=True)

if __name__ == "__main__":
    main()
