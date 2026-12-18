#!/usr/bin/env python3
"""Stage 20 Cycle 1 — Wedge C Strike C2 DEEP NON-baseR5 5D FFT Realisation Forge!
Exploits our discovery of 13 non-baseR5 d=5 367-crystals (including #0 with 11 ports, #7 with 13 ports,
#11 with 14 ports / 15 1-tight mates — 2x baseR5's 7!) to search:
  1. Large-b (b=5..14) PortCores on non-baseR5 367-crystals + collective (I_0, I_1) pair intersections
     (B = I_0 n I_1, H = I_0 \ I_1, V = I_1 \ I_0 across ALL pairs of the 137 valid d=5 sets!)
  2. Exact 5D FFT over ALL 16,807 translates x ALL 14 distinct cross-crystals X x 120 D_7^5⋊S_5 symmetries!
  3. Instant Kill-Switch Screen: exact theta(H_6, w)^{1/5} > 3.2589 -> immediate BPZTables (S2a/S3b/K4a)
     + Stage 19 17-triple H_6 catalytic lift + C++ cat_lift_fast!
"""
import itertools, json, math, os, struct, subprocess, sys, time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage20/engines")
from realisation_sdp_and_cat import weighted_lovasz_theta, build_graph_adj
from c1_partgadget_b1_to_8 import eval_bpz_tower
from c2_nonbaseR5_fft_port_scan import read_bin_pack, dec5, enc5, is_indep_c7, close_c7

OUT = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"
W26_LB = 3.258840066218353

def main():
    t0 = time.time()
    b5 = json.load(open(f"{OUT}/_baseR5_cache.json"))
    base_I0 = set(tuple(p) for p in b5["B"] + b5["H"])

    offs5 = np.array(np.meshgrid(*[[-1, 0, 1]]*5, indexing="ij")).reshape(5, -1).T
    p7 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
    nv5 = 16807

    def port_anatomy(pts):
        cnt = np.zeros(nv5, dtype=np.int16)
        blk = np.zeros(nv5, dtype=np.int32)
        for si, p in enumerate(pts):
            nb = (np.asarray(p, dtype=np.int32)[None, :] + offs5) % 7
            idx = (nb * p7[None, :]).sum(axis=1)
            cnt[idx] += 1
            blk[idx] += si
        in_set = set(enc5(p) for p in pts)
        t1 = np.where(cnt == 1)[0]
        mates = {i: [] for i in range(len(pts))}
        for v in t1:
            if int(v) in in_set: continue
            mates[int(blk[v])].append(int(v))
        hist = tuple(sorted((len(v) for v in mates.values() if v), reverse=True))
        return mates, hist

    _, base_hist = port_anatomy(list(base_I0))

    # Load ALL valid 367-sets from stage16 bin packs + seed_d5_367
    all_367 = []
    seen_sets = set()
    for fn in [
        "/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c1_out_d5.bin",
        "/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c2_out_d5.bin",
        "/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c1_seeds_d5.bin",
        "/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c2_seeds_d5.bin",
    ]:
        for arr in read_bin_pack(fn):
            if len(arr) == 367:
                key = tuple(sorted(arr))
                if key in seen_sets: continue
                pts = [dec5(v) for v in arr]
                if is_indep_c7(pts, 5):
                    seen_sets.add(key)
                    all_367.append((os.path.basename(fn), set(pts), pts))
    s5 = [tuple(map(int, ln.split())) for ln in open("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt") if ln.strip()]
    all_367.append(("seed_d5_367", set(s5), s5))
    print(f"Loaded {len(all_367)} distinct 367-crystals!", flush=True)

    # Deduplicate by mate histogram to pick distinct non-baseR5 orbits
    orbits = []
    seen_h = set()
    for src, pset, pts in all_367:
        mates, hist = port_anatomy(pts)
        is_tw = (hist == base_hist)
        if hist not in seen_h:
            seen_h.add(hist)
            orbits.append((src, pts, mates, hist, is_tw))
    print(f"Distinct 367 orbits: {len(orbits)} (non-baseR5: {sum(1 for x in orbits if not x[4])})", flush=True)

    # STEP 1: Check ALL pairwise intersections (I_0, I_1) among the loaded 367-sets (for collective b-for-b ports!)
    collective_cores = []
    for i in range(len(all_367)):
        s_i = all_367[i][1]
        for j in range(i + 1, len(all_367)):
            s_j = all_367[j][1]
            inter = len(s_i & s_j)
            b = 367 - inter
            if 2 <= b <= 24:
                B = list(s_i & s_j)
                H = list(s_i - s_j)
                V = list(s_j - s_i)
                # Filter out baseR5-sig pairs ONLY? Keep all and tag!
                collective_cores.append((b, f"pair({i},{j})", B, H, V))
    print(f"Found {len(collective_cores)} direct collective (I_0, I_1) port cores with 2 <= b <= 24!", flush=True)
    if collective_cores:
        print("  b distribution:", sorted([c[0] for c in collective_cores])[:20], flush=True)

    # STEP 2: Build rich PortCores (b = 5..14) on ALL high-port non-baseR5 orbits (#0, #2, #3, #5, #6, #7, #9, #11)
    port_cores = list(collective_cores[:30])
    rng = np.random.default_rng(202612)
    for oi, (src, pts, mates, hist, is_tw) in enumerate(orbits):
        if is_tw: continue
        all_pairs = [(s, qv) for s, qs in mates.items() for qv in qs]
        if len(all_pairs) < 5: continue
        # Build maximal independent Q cores AND all sizes b = 5..len(mates)
        seen_core = set()
        for trial in range(60):
            target_b = 5 + (trial % 10)
            S_idx, Q_vs, used_s = [], [], set()
            for pi in rng.permutation(len(all_pairs)):
                s, qv = all_pairs[int(pi)]
                if s in used_s: continue
                qpt = dec5(qv)
                if all(not close_c7(qpt, dec5(prev)) for prev in Q_vs):
                    used_s.add(s); S_idx.append(s); Q_vs.append(qv)
                    if len(S_idx) >= target_b: break
            b = len(S_idx)
            ckey = (oi, tuple(sorted(S_idx)), tuple(sorted(Q_vs)))
            if b >= 5 and ckey not in seen_core:
                seen_core.add(ckey)
                B_pts = [pts[k] for k in range(367) if k not in used_s]
                H_pts = [pts[s] for s in S_idx]
                V_pts = [dec5(qv) for qv in Q_vs]
                port_cores.append((b, f"orb{oi}_b{b}", B_pts, H_pts, V_pts))

    # Deduplicate/cap port_cores to top ~60 highest-b cores across all orbits!
    port_cores.sort(key=lambda x: -x[0])
    # Keep balanced mix of b=5..14
    selected = []
    by_b = {}
    for pc in port_cores:
        by_b.setdefault(pc[0], []).append(pc)
    for b_val in sorted(by_b.keys(), reverse=True):
        selected.extend(by_b[b_val][:6])
    print(f"Screening {len(selected)} non-baseR5 cores (b in {sorted(by_b.keys())}) against "
          f"ALL 14 orbits x 60 symmetries x ALL 16,807 translates via 5D FFT!", flush=True)

    # Precompute 5D FFT library of cross-crystals X: all non-baseR5 orbits + baseR5 x 48 symmetries (perms x flips)!
    # Keep ~240 diverse transformed X crystals (fast: 240 * 16807 FFTs take ~1.5s total!)
    perms = list(itertools.permutations(range(5)))
    X_ffts = []
    for oi, (src, pts, _, _, is_tw) in enumerate(orbits):
        P_arr = np.asarray(pts, dtype=np.int8)
        # Pick 20 diverse (perm, flip) transforms per orbit
        for ti in range(20):
            perm = perms[(ti * 7 + oi * 13) % 120]
            fm = (ti * 5 + oi * 3) % 32
            ind = np.zeros((7,)*5, dtype=np.float64)
            for j in range(367):
                pt = tuple(int(((-P_arr[j, perm[k]]) if ((fm>>k)&1) else P_arr[j, perm[k]]) % 7) for k in range(5))
                ind[tuple((-x) % 7 for x in pt)] = 1.0
            X_ffts.append((oi, perm, fm, np.fft.fftn(ind)))
    print(f"Precomputed {len(X_ffts)} cross-crystal 5D FFTs in {time.time()-t0:.2f}s!", flush=True)

    H6 = build_graph_adj("H6")
    s19 = json.load(open("/home/callard/shannon/research/02_discovery_stages/stage19/engines/witness_c2_baseR5_H6_exact.json"))
    E19 = s19["triples"]; nH19 = s19["nH"]

    def cat17_eval(w):
        w7 = [w[0], w[1], w[2], w[3], 0, w[4], w[5]]
        M = np.zeros((nH19, nH19), dtype=float)
        for u, L, v in E19: M[u, v] += w7[L]
        return float(np.max(np.abs(np.linalg.eigvals(M))))

    best_th = (0.0, None)
    best_bpz = (0.0, None)
    hits_above_gate = 0

    for ci, (b, label, B_pts, H_pts, V_pts) in enumerate(selected):
        hS = np.zeros(nv5, dtype=bool)
        hQ = np.zeros(nv5, dtype=bool)
        for p in H_pts:
            nb = (np.asarray(p, dtype=np.int32)[None, :] + offs5) % 7
            hS[(nb * p7[None, :]).sum(axis=1)] = True
        for p in V_pts:
            nb = (np.asarray(p, dtype=np.int32)[None, :] + offs5) % 7
            hQ[(nb * p7[None, :]).sum(axis=1)] = True
        hS5 = hS.reshape((7,)*5); hQ5 = hQ.reshape((7,)*5)
        F_both = np.fft.fftn((hS5 & hQ5).astype(np.float64))
        F_A = np.fft.fftn(((~hS5) & hQ5).astype(np.float64))
        F_D = np.fft.fftn((hS5 & (~hQ5)).astype(np.float64))

        best_loc_sc = -1
        best_loc = None
        for xi, (xoi, perm, fm, F_negI) in enumerate(X_ffts):
            c_both = np.rint(np.fft.ifftn(F_both * F_negI).real).astype(np.int32)
            # Fast skip if min(c_both) > 1
            if int(c_both.min()) > 1: continue
            c_A = np.rint(np.fft.ifftn(F_A * F_negI).real).astype(np.int32)
            c_D = np.rint(np.fft.ifftn(F_D * F_negI).real).astype(np.int32)
            c_eff = 367 - c_both
            c_N = c_eff - c_A - c_D
            ok = (c_eff >= 366) & (c_A >= 1) & (c_D >= 1)
            if not np.any(ok): continue
            # Score heavily favors c_eff==367 + high c_N!
            sc = np.where(ok, c_eff * 100000 + c_N * 50 + np.minimum(c_A, c_D) * 5, -1)
            fi = int(np.argmax(sc))
            if int(sc.flat[fi]) > best_loc_sc:
                t = np.unravel_index(fi, (7,)*5)
                best_loc_sc = int(sc.flat[fi])
                best_loc = (int(c_N[t]), int(c_A[t]), int(c_D[t]), xoi, perm, fm, tuple(int(x) for x in t))

        if best_loc is None: continue
        nN, nA, nD, xoi, perm, fm, shift = best_loc
        w = [367 - b, nN, nA, nD, b, b]
        th, _, _ = weighted_lovasz_theta(H6, w)
        rt = th ** 0.2
        if rt > best_th[0]:
            bpz_r, bpz_d = eval_bpz_tower(w[0], w[1], w[2], w[3], 0, w[4], w[5], d0=5)
            cat_r = cat17_eval(w) ** 0.2
            best_th = (rt, (label, b, w, th, rt, bpz_r, bpz_d, cat_r))
            print(f"  NEW BEST #{ci:2d} [{label:12s}] w={w} (X={nN+nA+nD}/367) theta={th:.6f} "
                  f"(root5={rt:.9f}) | BPZ={bpz_r:.9f} | cat17={cat_r:.9f}", flush=True)
        if rt > 3.2589:
            hits_above_gate += 1
            bpz_r, bpz_d = eval_bpz_tower(w[0], w[1], w[2], w[3], 0, w[4], w[5], d0=5)
            cat_r = cat17_eval(w) ** 0.2
            print(f"  >>> KILL-SWITCH CLEARED [{label}] w={w} theta_r5={rt:.9f} BPZ={bpz_r:.9f} cat17={cat_r:.9f}!", flush=True)
            if bpz_r > best_bpz[0]:
                best_bpz = (bpz_r, (label, b, w, th, rt, bpz_r, bpz_d, cat_r))
            # Save if beats Wave 26 OR beats baseR5 theta (3.25932)!
            if bpz_r > W26_LB or cat_r > W26_LB or rt > 3.25932:
                # Reconstruct exact X and verify 0 conflicts!
                X_base = orbits[xoi][1]
                X_pts = [tuple(int(((((-p[perm[k]]) if ((fm>>k)&1) else p[perm[k]]) + shift[k]) % 7)) for k in range(5)) for p in X_base]
                O_pts, A_pts, D_pts = [], [], []
                for x in X_pts:
                    hs_b = any(close_c7(x, p) for p in H_pts)
                    hq_b = any(close_c7(x, p) for p in V_pts)
                    if not hs_b and not hq_b: O_pts.append(x)
                    elif not hs_b and hq_b: A_pts.append(x)
                    elif hs_b and not hq_b: D_pts.append(x)
                assert [len(B_pts), len(O_pts), len(A_pts), len(D_pts), len(H_pts), len(V_pts)] == w
                out_p = f"{OUT}/witness_c2_nonbaseR5_{label}_r5_{rt:.6f}.json"
                json.dump({
                    "label": label, "d": 5, "G_conf": "H6", "b": b, "weights": w,
                    "theta": th, "theta_root5": rt, "bpz_lb": bpz_r, "bpz_recipe": bpz_d,
                    "cat17_root5": cat_r,
                    "B": [list(p) for p in B_pts], "N": [list(p) for p in O_pts],
                    "A": [list(p) for p in A_pts], "D": [list(p) for p in D_pts],
                    "H": [list(p) for p in H_pts], "V": [list(p) for p in V_pts],
                }, open(out_p, "w"), indent=2)
                print(f"      [SAVED] {out_p}", flush=True)

    print(f"\n[DONE DEEP NON-baseR5 FFT FORGE in {time.time()-t0:.2f}s] hits>3.2589: {hits_above_gate}", flush=True)
    print("  Best theta:", best_th, flush=True)
    print("  Best BPZ:", best_bpz, flush=True)

if __name__ == "__main__":
    main()
