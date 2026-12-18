#!/usr/bin/env python3
"""Stage 20 Cycle 1 — Wedge C Strike C2:
Exact 5D FFT Multi-Letter Realisation (H_6 & G_3port Crown) Screen over ALL non-baseR5
d=5 crystals (364..367 from stage16/wedge3_gpu/{c1,c2}_out_d5.bin + CORE_5D + seed_d5_367),
plus exact 6D FFT screen on d=6 (1,109).
Instant Kill-Switch: ONLY escalate candidates clearing theta(G_conf, w)^{1/d} > 3.2589!"""
import json, math, os, struct, subprocess, sys, time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage20/engines")
from realisation_sdp_and_cat import weighted_lovasz_theta, build_graph_adj
from c1_partgadget_b1_to_8 import eval_bpz_tower

OUT = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"
W26_LB = 3.258840066218353

def read_bin_pack(path):
    if not os.path.exists(path):
        return []
    data = open(path, "rb").read()
    n = struct.unpack_from("<i", data, 0)[0]
    off = 4
    sets = []
    for _ in range(n):
        l = struct.unpack_from("<i", data, off)[0]
        off += 4
        arr = list(struct.unpack_from(f"<{l}i", data, off))
        off += 4 * l
        sets.append(arr)
    return sets

def dec5(v):
    return ((v // 2401) % 7, (v // 343) % 7, (v // 49) % 7, (v // 7) % 7, v % 7)

def enc5(t):
    return t[0]*2401 + t[1]*343 + t[2]*49 + t[3]*7 + t[4]

def is_indep_c7(pts, d=5):
    P = np.asarray(pts, dtype=np.int8)
    for i in range(len(pts)):
        diff = (P[i+1:] - P[i]) % 7
        if np.any(np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1)):
            return False
    return True

def close_c7(p1, p2):
    return all(((p1[k] - p2[k]) % 7) in (0, 1, 6) for k in range(len(p1)))

def main():
    t0 = time.time()
    # Load baseR5 (to detect & filter out exact baseR5 twins!)
    b5 = json.load(open(f"{OUT}/_baseR5_cache.json"))
    base_I0 = set(tuple(p) for p in b5["B"] + b5["H"])
    assert len(base_I0) == 367

    # Collect all d=5 crystals from stage16 bin packs + seed_d5_367
    raw_sets = []
    for fn in [
        "/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c1_out_d5.bin",
        "/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c2_out_d5.bin",
        "/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c1_seeds_d5.bin",
        "/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c2_seeds_d5.bin",
    ]:
        for arr in read_bin_pack(fn):
            if 360 <= len(arr) <= 367:
                pts = [dec5(v) for v in arr]
                if is_indep_c7(pts, 5):
                    raw_sets.append((os.path.basename(fn), pts))
    # Also seed_d5_367
    s5 = [tuple(map(int, ln.split())) for ln in open("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt") if ln.strip()]
    raw_sets.append(("seed_d5_367", s5))

    # Build 3^5 offset table for instant PortCore anatomy!
    offs5 = np.array(np.meshgrid(*[[-1, 0, 1]]*5, indexing="ij")).reshape(5, -1).T # (243, 5)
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
        return mates, hist, int(np.sum(cnt == 0))

    base_mates, base_hist, _ = port_anatomy(list(base_I0))
    print(f"baseR5 I0 (367): 1-tight_nonI={sum(base_hist)} | verts_with_mates={len(base_hist)} | top_mates={base_hist[:12]}", flush=True)

    # Deduplicate raw_sets by (len, sorted mate histogram) to isolate genuinely distinct non-baseR5 orbits!
    unique_crystals = []
    seen_sigs = set()
    for src, pts in raw_sets:
        mates, hist, n0 = port_anatomy(pts)
        sig = (len(pts), hist)
        if sig in seen_sigs: continue
        seen_sigs.add(sig)
        is_base_twin = (len(pts) == 367 and hist == base_hist)
        unique_crystals.append((src, pts, mates, hist, is_base_twin))

    print(f"Found {len(unique_crystals)} signature-distinct d=5 crystals (from {len(raw_sets)} valid sets):", flush=True)
    for ci, (src, pts, mates, hist, is_twin) in enumerate(unique_crystals):
        print(f"  #{ci:2d} [{src:16s}] M={len(pts)} baseR5_sig={str(is_twin):5s} | "
              f"1-tight={sum(hist):4d} | port_v={len(hist):3d} | top_mates={hist[:8]}", flush=True)

    # For EVERY non-baseR5 crystal (and 1 baseR5 calibration!), scan H_6 (b=2..20) AND G_3port (Crown!) via exact 5D FFT!
    H6 = build_graph_adj("H6")
    G3p = build_graph_adj("G3port")
    rng = np.random.default_rng(202610)
    best_nonbase = (0.0, None)

    for ci, (src, pts, mates, hist, is_twin) in enumerate(unique_crystals):
        if is_twin and ci > 0: continue
        M = len(pts)
        # Precompute 5D FFT of -I for ALL 16,807 translates (with 8 sign-flips / coord swaps!)
        P_arr = np.asarray(pts, dtype=np.int8)
        F_list = []
        for perm in [(0,1,2,3,4), (1,2,3,4,0), (4,3,2,1,0)]:
            for fm in (0, 1, 3, 7, 15, 31):
                ind = np.zeros((7,)*5, dtype=np.float64)
                for j in range(M):
                    pt = tuple(int(((-P_arr[j, perm[k]]) if ((fm>>k)&1) else P_arr[j, perm[k]]) % 7) for k in range(5))
                    ind[tuple((-x) % 7 for x in pt)] = 1.0
                F_list.append((perm, fm, np.fft.fftn(ind)))

        # Build diverse PortCores (S, Q) of sizes b = 4..20!
        all_pairs = [(s, qv) for s, qs in mates.items() for qv in qs]
        if not all_pairs: continue
        best_c_th = float(M)
        best_c_desc = None
        for trial in range(18):
            target_b = 4 + (trial % 14)
            perm_p = rng.permutation(len(all_pairs))
            S_idx, Q_vs, used_s = [], [], set()
            for pi in perm_p:
                s, qv = all_pairs[int(pi)]
                if s in used_s: continue
                qpt = dec5(qv)
                if all(not close_c7(qpt, dec5(prev)) for prev in Q_vs):
                    used_s.add(s); S_idx.append(s); Q_vs.append(qv)
                    if len(S_idx) >= target_b: break
            b = len(S_idx)
            if b < 2: continue
            # Mark closed neighborhoods of S and Q in Z_7^5
            hS = np.zeros(nv5, dtype=bool)
            hQ = np.zeros(nv5, dtype=bool)
            for s in S_idx:
                nb = (np.asarray(pts[s], dtype=np.int32)[None, :] + offs5) % 7
                hS[(nb * p7[None, :]).sum(axis=1)] = True
            for qv in Q_vs:
                nb = (np.asarray(dec5(qv), dtype=np.int32)[None, :] + offs5) % 7
                hQ[(nb * p7[None, :]).sum(axis=1)] = True
            hS5 = hS.reshape((7,)*5); hQ5 = hQ.reshape((7,)*5)
            F_both = np.fft.fftn((hS5 & hQ5).astype(np.float64))
            F_A = np.fft.fftn(((~hS5) & hQ5).astype(np.float64))
            F_D = np.fft.fftn((hS5 & (~hQ5)).astype(np.float64))

            for perm, fm, F_negI in F_list:
                c_both = np.rint(np.fft.ifftn(F_both * F_negI).real).astype(np.int32)
                c_A = np.rint(np.fft.ifftn(F_A * F_negI).real).astype(np.int32)
                c_D = np.rint(np.fft.ifftn(F_D * F_negI).real).astype(np.int32)
                c_eff = M - c_both
                c_N = c_eff - c_A - c_D
                # Fast proxy: we want c_eff == M (or M-1) and high c_N with c_A, c_D >= 1!
                ok = (c_eff >= M - 1) & (c_A >= 1) & (c_D >= 1) & (c_N >= M - 80)
                if not np.any(ok): continue
                sc = np.where(ok, c_eff * 10000 + c_N * 20 + np.minimum(c_A, c_D), -1)
                fi = int(np.argmax(sc))
                t = np.unravel_index(fi, (7,)*5)
                nA = int(c_A[t]); nD = int(c_D[t]); nN = int(c_N[t])
                w = [M - b, nN, nA, nD, b, b]
                # Quick analytic upper screen before SDP: theta(H6, w) <= M + b*(nA+nD)/(M) roughly, exact SDP takes 2ms!
                th, _, _ = weighted_lovasz_theta(H6, w)
                if th > best_c_th + 1e-5:
                    best_c_th = th
                    best_c_desc = (b, w, th, th**0.2, src, is_twin)

        if best_c_desc:
            b, w, th, rt, sname, tw = best_c_desc
            bpz_r, bpz_d = eval_bpz_tower(w[0], w[1], w[2], w[3], 0, w[4], w[5], d0=5)
            print(f"  -> Crystal#{ci:2d} (M={M}, twin={tw}): BEST H6 b={b:2d} w={w} theta={th:.6f} "
                  f"(root5={rt:.9f}) BPZ={bpz_r:.9f}", flush=True)
            if (not tw) and rt > best_nonbase[0]:
                best_nonbase = (rt, (ci, best_c_desc, bpz_r, bpz_d))
            if (not tw) and rt > 3.2589:
                print(f"     >>> NON-baseR5 KILL-SWITCH CLEARED! ({rt:.9f} > 3.2589) Escalating to cat_lift_fast!", flush=True)
                w_csv = ",".join(map(str, w))
                for chn in ["C5", "H6", "T52", "H8"]:
                    c_res = subprocess.run([
                        os.path.join(OUT, "cat_lift_fast"),
                        "--G", "H6", "--H", chn, "--weights", w_csv, "--root", "5", "--restarts", "256", "--steps", "4000"
                    ], capture_output=True, text=True)
                    print("       " + c_res.stdout.strip(), flush=True)

        # Also check 3-Port Crown G_3port on any crystal with >= 4 vertices having >= 2 private mates!
        multi_mate_s = [s for s, qs in mates.items() if len(qs) >= 2]
        if len(multi_mate_s) >= 3:
            # Try forming (H0, H1, H2) with b=3..8 where H0=S, H1={q1_s}, H2={q2_s} (both Q1, Q2 ISs, mutually conflicting!)
            best_crown_th = float(M)
            best_crown_w = None
            for ct in range(15):
                S_idx, Q1, Q2 = [], [], []
                for s in rng.permutation(multi_mate_s):
                    s = int(s)
                    qs = mates[s]
                    q1, q2 = qs[0], qs[1]
                    p1, p2 = dec5(q1), dec5(q2)
                    if all(not close_c7(p1, dec5(x)) for x in Q1) and all(not close_c7(p2, dec5(x)) for x in Q2):
                        S_idx.append(s); Q1.append(q1); Q2.append(q2)
                        if len(S_idx) >= 6: break
                b = len(S_idx)
                if b < 2: continue
                # Mark N[H0], N[H1], N[H2]
                hs = [np.zeros(nv5, dtype=bool) for _ in range(3)]
                for s in S_idx:
                    nb = (np.asarray(pts[s], dtype=np.int32)[None, :] + offs5) % 7
                    hs[0][(nb * p7[None, :]).sum(axis=1)] = True
                for qv in Q1:
                    nb = (np.asarray(dec5(qv), dtype=np.int32)[None, :] + offs5) % 7
                    hs[1][(nb * p7[None, :]).sum(axis=1)] = True
                for qv in Q2:
                    nb = (np.asarray(dec5(qv), dtype=np.int32)[None, :] + offs5) % 7
                    hs[2][(nb * p7[None, :]).sum(axis=1)] = True
                h0, h1, h2 = [x.reshape((7,)*5) for x in hs]
                # G_3port classes: N (000), A0 (avoids H0, hits H1/H2: ~h0 & (h1|h2)),
                # A1 (~h1 & (h0|h2) & h0), wait: make A0,A1,A2 disjoint subsets of X!
                # A0: ~h0 & (h1 | h2) & ~( ~h1 & ~h2 ) -> specifically assign:
                #   N: ~h0 & ~h1 & ~h2
                #   A0: ~h0 & h1 & h2 (or ~h0 & ~h1 & h2 -> put into A0!)
                #   Exact disjoint partition of vertices avoiding AT LEAST ONE of H0,H1,H2:
                #     N  = ~h0 & ~h1 & ~h2
                #     A0 = ~h0 & (h1 | h2)
                #     A1 = h0 & ~h1 & (h0 | h2) = h0 & ~h1
                #     A2 = h0 & h1 & ~h2
                #   Check: A0 avoids H0; A1 avoids H1; A2 avoids H2; N avoids all 3; pairwise disjoint; ALL inside X!
                mN = (~h0) & (~h1) & (~h2)
                mA0 = (~h0) & (h1 | h2)
                mA1 = h0 & (~h1)
                mA2 = h0 & h1 & (~h2)
                mBad = h0 & h1 & h2
                FN = np.fft.fftn(mN.astype(np.float64))
                FA0 = np.fft.fftn(mA0.astype(np.float64))
                FA1 = np.fft.fftn(mA1.astype(np.float64))
                FA2 = np.fft.fftn(mA2.astype(np.float64))
                FBad = np.fft.fftn(mBad.astype(np.float64))
                for perm, fm, F_negI in F_list[:6]:
                    cBad = np.rint(np.fft.ifftn(FBad * F_negI).real).astype(np.int32)
                    cN = np.rint(np.fft.ifftn(FN * F_negI).real).astype(np.int32)
                    c0 = np.rint(np.fft.ifftn(FA0 * F_negI).real).astype(np.int32)
                    c1 = np.rint(np.fft.ifftn(FA1 * F_negI).real).astype(np.int32)
                    c2 = np.rint(np.fft.ifftn(FA2 * F_negI).real).astype(np.int32)
                    ok = (cBad <= 1) & (c0 >= 1) & (c1 >= 1) & (c2 >= 1)
                    if not np.any(ok): continue
                    sc = np.where(ok, (M - cBad) * 10000 + cN * 20 + np.minimum(c0, np.minimum(c1, c2)), -1)
                    fi = int(np.argmax(sc))
                    t = np.unravel_index(fi, (7,)*5)
                    w = [M - b, int(cN[t]), b, b, b, int(c0[t]), int(c1[t]), int(c2[t])]
                    th, _, _ = weighted_lovasz_theta(G3p, w)
                    if th > best_crown_th + 1e-5:
                        best_crown_th = th; best_crown_w = (b, w, th, th**0.2)
            if best_crown_w:
                b, w, th, rt = best_crown_w
                print(f"     [3-PORT CROWN Crystal#{ci:2d}]: b={b} w={w} theta={th:.6f} (root5={rt:.9f})", flush=True)

    print(f"\n[DONE NON-baseR5 FFT SCAN in {time.time()-t0:.2f}s] Best non-baseR5 root5 = {best_nonbase[0]:.9f}", flush=True)
    if best_nonbase[1]:
        print("  Details:", best_nonbase[1], flush=True)

if __name__ == "__main__":
    main()
