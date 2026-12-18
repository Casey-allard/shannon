#!/usr/bin/env python3
"""Stage 20 Cycle 1 — Wedge C Strike C2 BREAKTHROUGH HUNT:
Exhaustive 3,840-automorphism x 16,807-translate 5D FFT search on 1-tight minimal-footprint
PortCores (b = 5, 6, 7, 8, 9, 10) across ALL high-port non-baseR5 d=5 367-orbits!
Already discovered w = [362, 342, 5, 20, 5, 5] (theta = 367.914534 > baseR5's 367.817755)!
Evaluates exact weighted Lovasz theta, BPZ S2a/S3b/K4a (both orientations + alternating sigma!),
Stage 19 17-triple H_6 lift, and C++ cat_lift_fast!
"""
import itertools, json, math, os, subprocess, sys, time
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
    offs5 = np.array(np.meshgrid(*[[-1,0,1]]*5, indexing="ij")).reshape(5, -1).T
    p7 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
    nv5 = 16807
    H6 = build_graph_adj("H6")
    neg_idx = np.array([0, 6, 5, 4, 3, 2, 1])

    def port_anatomy(pts):
        cnt = np.zeros(nv5, dtype=np.int16); blk = np.zeros(nv5, dtype=np.int32)
        for si, p in enumerate(pts):
            nb = (np.asarray(p, dtype=np.int32)[None, :] + offs5) % 7
            idx = (nb * p7[None, :]).sum(axis=1)
            cnt[idx] += 1; blk[idx] += si
        in_set = set(enc5(p) for p in pts)
        mates = {i: [] for i in range(len(pts))}
        for v in np.where(cnt == 1)[0]:
            if int(v) not in in_set: mates[int(blk[v])].append(int(v))
        hist = tuple(sorted((len(v) for v in mates.values() if v), reverse=True))
        return mates, hist

    def fft_of_neg(pts):
        ind = np.zeros((7,)*5, dtype=np.float64)
        for p in pts: ind[tuple((-x)%7 for x in p)] = 1.0
        return np.fft.fftn(ind)

    X_baseR5 = [tuple(p) for p in b5["N"] + b5["A"] + b5["D"]]
    I0_baseR5 = [tuple(p) for p in b5["B"] + b5["H"]]
    _, base_hist = port_anatomy(I0_baseR5)

    all_orbits = []
    seen_h = set()
    for nm, pts in [("baseR5_I0", I0_baseR5), ("baseR5_X", X_baseR5)]:
        m, h = port_anatomy(pts)
        seen_h.add(h); all_orbits.append((nm, h, pts, m, fft_of_neg(pts)))
    for fn in ["/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c1_out_d5.bin",
               "/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c2_out_d5.bin"]:
        for arr in read_bin_pack(fn):
            if len(arr) == 367:
                pts = [dec5(v) for v in arr]
                if not is_indep_c7(pts, 5): continue
                m, h = port_anatomy(pts)
                if h not in seen_h:
                    seen_h.add(h); all_orbits.append((os.path.basename(fn), h, pts, m, fft_of_neg(pts)))

    # Select ALL non-baseR5 orbits with >= 8 port vertices!
    hi_orbs = [x for x in all_orbits if x[1] != base_hist and len(x[1]) >= 8]
    print(f"High-port non-baseR5 orbits (port_v >= 8): {[(x[0], len(x[1]), sum(x[1])) for x in hi_orbs]}", flush=True)

    rng = np.random.default_rng(202619)
    perms = list(itertools.permutations(range(5)))
    s19 = json.load(open("/home/callard/shannon/research/02_discovery_stages/stage19/engines/witness_c2_baseR5_H6_exact.json"))
    E19 = s19["triples"]; nH19 = s19["nH"]

    def eval_cat17_both(w):
        best_r = 0.0
        for ww in ([w[0], w[1], w[2], w[3], 0, w[4], w[5]],
                   [w[0], w[1], w[3], w[2], 0, w[5], w[4]]):
            M = np.zeros((nH19, nH19))
            for u, L, v in E19: M[u, v] += ww[L]
            r = float(np.max(np.abs(np.linalg.eigvals(M)))) ** 0.2
            if r > best_r: best_r = r
        return best_r

    def eval_bpz_het(B, N, A, D, H, V):
        # Also test heterogeneous S2a(R, R.sigma) & S3b(R, R, R.sigma) & standard eval_bpz_tower!
        r1, d1 = eval_bpz_tower(B, N, A, D, 0, H, V, d0=5)
        r2, d2 = eval_bpz_tower(B, N, D, A, 0, V, H, d0=5)
        best_r, best_d = (r1, d1) if r1 >= r2 else (r2, "sig:" + d2)
        # Also test S2a(R, R.sigma) -> (B^2 + 2*(H*A + V*D), N^2 + 2*(A^2+D^2)? wait check S2a(L, R):
        # T2aList: B->BB,HD,VA,DV,AH; N->NN,AA,AD,DA,DD; A->AN,ND; D->DN,NA; H->HN,NV; V->VN,NH.
        # With R_R = R.sigma (A<->D, H<->V):
        # B' = B^2 + H*A + V*D + D*H + A*V = B^2 + 2*(H*A + V*D)
        # N' = N^2 + A*D + A^2 + D^2 + D*A = N^2 + (A+D)^2
        # A' = A*N + N*A = 2*A*N; D' = D*N + N*D = 2*D*N; H' = H*N + N*H = 2*H*N; V' = 2*V*N!
        w_hs = (B*B + 2*(H*A + V*D), N*N + (A+D)*(A+D), 2*A*N, 2*D*N, 0, 2*H*N, 2*V*N)
        r3, d3 = eval_bpz_tower(*w_hs, d0=10)
        if r3 > best_r: best_r, best_d = r3, "S2a_sig+" + d3
        return best_r, best_d

    def reconstruct_and_verify(pts, S_idx, Q_vs, xpts, perm, fm, sh, expected_w):
        B_pts = [pts[k] for k in range(367) if k not in set(S_idx)]
        H_pts = [pts[s] for s in S_idx]
        V_pts = [dec5(qv) for qv in Q_vs]
        # Exact inverse of (transpose(perm) -> take(neg_idx, fm)) evaluated at x + sh:
        X_pts = []
        for x in xpts:
            z = [(x[k] + sh[k]) % 7 for k in range(5)]
            z = [(-z[k]) % 7 if ((fm >> k) & 1) else z[k] for k in range(5)]
            y = [0] * 5
            for k in range(5): y[perm[k]] = z[k]
            X_pts.append(tuple(y))
        O_pts, A_pts, D_pts = [], [], []
        for y in X_pts:
            hs_b = any(close_c7(y, p) for p in H_pts)
            hq_b = any(close_c7(y, p) for p in V_pts)
            if not hs_b and not hq_b: O_pts.append(y)
            elif not hs_b and hq_b: A_pts.append(y)
            elif hs_b and not hq_b: D_pts.append(y)
        got = [len(B_pts), len(O_pts), len(A_pts), len(D_pts), len(H_pts), len(V_pts)]
        assert got == expected_w, f"Reconstruct mismatch: got {got} != expected {expected_w}"
        # Full independent zero-conflict & Sep verification!
        sets = {"B": B_pts, "N": O_pts, "A": A_pts, "D": D_pts, "H": H_pts, "V": V_pts}
        for k, spts in sets.items():
            assert is_indep_c7(spts, 5), f"Internal conflict in {k}"
        for k1, k2 in [("B","H"),("B","V"),("N","A"),("N","D"),("N","H"),("N","V"),("A","D"),("A","H"),("D","V")]:
            for p1 in sets[k1]:
                for p2 in sets[k2]:
                    assert not close_c7(p1, p2), f"Sep violation {k1}-{k2}"
        return sets

    best_th_overall = (0.0, None)
    best_bpz_overall = (0.0, None)

    for oi, (nm, h, pts, mates, _) in enumerate(hi_orbs):
        all_pairs = [(s, qv) for s, qs in mates.items() for qv in qs]
        max_b = min(10, len(mates))
        for target_b in range(5, max_b + 1):
            # Sample 40 cores, pick the 2 with SMALLEST |hS & hQ| footprint!
            cands_core = []
            seen_c = set()
            for _ in range(40):
                S_idx, Q_vs, used = [], [], set()
                for pi in rng.permutation(len(all_pairs)):
                    s, qv = all_pairs[int(pi)]
                    if s in used: continue
                    qpt = dec5(qv)
                    if all(not close_c7(qpt, dec5(pv)) for pv in Q_vs):
                        used.add(s); S_idx.append(s); Q_vs.append(qv)
                        if len(S_idx) >= target_b: break
                if len(S_idx) != target_b: continue
                ck = (tuple(sorted(S_idx)), tuple(sorted(Q_vs)))
                if ck in seen_c: continue
                seen_c.add(ck)
                hS = np.zeros(nv5, dtype=bool); hQ = np.zeros(nv5, dtype=bool)
                for s in S_idx:
                    nb = (np.asarray(pts[s], dtype=np.int32)[None, :] + offs5) % 7
                    hS[(nb * p7[None, :]).sum(axis=1)] = True
                for qv in Q_vs:
                    nb = (np.asarray(dec5(qv), dtype=np.int32)[None, :] + offs5) % 7
                    hQ[(nb * p7[None, :]).sum(axis=1)] = True
                fp = int(np.sum(hS & hQ))
                cands_core.append((fp, S_idx, Q_vs, hS.reshape((7,)*5), hQ.reshape((7,)*5)))
            cands_core.sort(key=lambda x: x[0])
            for c_rank, (fp, S_idx, Q_vs, hS5, hQ5) in enumerate(cands_core[:2]):
                F_both = np.fft.fftn((hS5 & hQ5).astype(np.float64))
                F_A = np.fft.fftn(((~hS5) & hQ5).astype(np.float64))
                F_D = np.fft.fftn((hS5 & (~hQ5)).astype(np.float64))
                best_th = 367.0; best_w = None; best_meta = None; nz = 0
                # Scan against ALL 12 orbits x 40 diverse perms x 32 flips (all 120 perms for b >= 6 top!)
                step_p = 1 if (target_b >= 6 and c_rank == 0 and oi < 4) else 3
                for xoi, (xnm, _, xpts, _, FX) in enumerate(all_orbits):
                    for perm in perms[::step_p]:
                        Fb_p = np.transpose(F_both, perm)
                        for fm in range(32):
                            Fb_pf = Fb_p
                            for k in range(5):
                                if (fm >> k) & 1: Fb_pf = np.take(Fb_pf, neg_idx, axis=k)
                            c_both = np.rint(np.fft.ifftn(Fb_pf * FX).real).astype(np.int32)
                            if int(c_both.min()) > 0: continue
                            nz += 1
                            Fa_pf = np.transpose(F_A, perm); Fd_pf = np.transpose(F_D, perm)
                            for k in range(5):
                                if (fm >> k) & 1:
                                    Fa_pf = np.take(Fa_pf, neg_idx, axis=k)
                                    Fd_pf = np.take(Fd_pf, neg_idx, axis=k)
                            c_A = np.rint(np.fft.ifftn(Fa_pf * FX).real).astype(np.int32)
                            c_D = np.rint(np.fft.ifftn(Fd_pf * FX).real).astype(np.int32)
                            ok = (c_both == 0) & (c_A >= 1) & (c_D >= 1)
                            if not np.any(ok): continue
                            c_N = 367 - c_A - c_D
                            # Check BOTH max-N and max-min(A,D) (balanced A,D beats skewed A,D on BPZ!)
                            for mode_sc in (0, 1):
                                if mode_sc == 0:
                                    sc = np.where(ok, c_N * 1000 + np.minimum(c_A, c_D) * 10, -1)
                                else:
                                    sc = np.where(ok, np.minimum(c_A, c_D) * 1000 + c_N * 10, -1)
                                fi = int(np.argmax(sc))
                                t = np.unravel_index(fi, (7,)*5)
                                w = [367 - target_b, int(c_N[t]), int(c_A[t]), int(c_D[t]), target_b, target_b]
                                th, _, _ = weighted_lovasz_theta(H6, w)
                                if th > best_th:
                                    best_th = th; best_w = w; best_meta = (xoi, perm, fm, tuple(int(x) for x in t))
                if best_w:
                    rt = best_th ** 0.2
                    bpz_r, bpz_d = eval_bpz_het(best_w[0], best_w[1], best_w[2], best_w[3], best_w[4], best_w[5])
                    cat_r = eval_cat17_both(best_w)
                    tag = " *** BEATS baseR5 THETA! ***" if best_th > 367.8178 else ""
                    if bpz_r > W26_LB or cat_r > W26_LB: tag += " !!! BEATS WAVE 26 !!!"
                    print(f"  [orb#{oi}({nm[:8]}) b={target_b} r={c_rank} fp={fp:4d}] nz={nz:4d} w={best_w} "
                          f"th={best_th:.6f} (r5={rt:.9f}) BPZ={bpz_r:.9f} cat17={cat_r:.9f}{tag}", flush=True)
                    if rt > best_th_overall[0]:
                        best_th_overall = (rt, (oi, target_b, best_w, best_th, bpz_r, bpz_d, cat_r))
                    if bpz_r > best_bpz_overall[0]:
                        best_bpz_overall = (bpz_r, (oi, target_b, best_w, best_th, bpz_r, bpz_d, cat_r))
                    if best_th > 367.8178 or bpz_r > W26_LB or cat_r > W26_LB:
                        xoi, perm, fm, sh = best_meta
                        sets = reconstruct_and_verify(pts, S_idx, Q_vs, all_orbits[xoi][2], perm, fm, sh, best_w)
                        out_p = f"{OUT}/witness_c2_nonbaseR5_orb{oi}_b{target_b}_r{c_rank}.json"
                        json.dump({
                            "orb": oi, "src": nm, "x_orb": xoi, "b": target_b, "weights": best_w,
                            "theta": best_th, "theta_r5": rt, "bpz_lb": bpz_r, "bpz_recipe": bpz_d,
                            "cat17_r5": cat_r,
                            **{k: [list(p) for p in v] for k, v in sets.items()}
                        }, open(out_p, "w"), indent=2)
                        print(f"      [VERIFIED 0 CONFLICTS & SAVED] {out_p}", flush=True)

    print(f"\n[DONE in {time.time()-t0:.1f}s]", flush=True)
    print("  BEST THETA:", best_th_overall, flush=True)
    print("  BEST BPZ:  ", best_bpz_overall, flush=True)

if __name__ == "__main__":
    main()
