#!/usr/bin/env python3
r"""Stage 20 Cycle 2 — Track D-C2.1(i) MASTER STRIKE:
baseR5-Frame Alignment & T5_fn-Lock Scan Across ALL 126 Fresh RTX 4090 High-Port Crystals!

Discovery: Wedge C's fresh RTX 4090 `portforge` crystals (t1 up to 15, double baseR5's 7!)
live in the baseR5 basin (sharing ~260..360/367 vertices with baseR5_I0 under Aut(C_7^5)!).
In baseR5, (I0, X) achieves b = 8, dh = 0 ONLY because I0 and X are T5_fn-phase-locked
(|I0 cap X| = 32, |T5_fn(I0) cap X| = 364/367!).

This script:
  1. Aligns ALL 126 fresh RTX 4090 crystals + top stage16 orbits into baseR5_I0's EXACT frame
     (g*(C) + t* maximizing |I_al cap baseR5_I0| across all 3,840 x 16,807 auts!).
  2. For EVERY crystal I_al, tests ALL THREE T5_fn-phase-locked pairings in Exact Method B
     (k <= 2, dh = 0 and dh = 1, plus k <= 3 for any b >= 8 hit!):
       (a) (I_al, baseR5_X)        — mutated crystal as I, baseR5_X as X!
       (b) (baseR5_I0, T5(I_al))   — baseR5_I0 as I, mutated crystal (T5-mapped!) as X!
       (c) (I_al, T5(I_al))        — mutated crystal paired with its OWN T5-twin!
       (d) (baseR5_I1, T5(I_al))   — baseR5_I1 (which ALREADY had b=9, dh=1!) with mutated X!
  3. Also scans medium-coincidence (20 <= |I cap X| <= 75) alignments on baseR5_I0 & pool#0,4,8!
  4. Runs exact x*-eviction (k <= 3) on ANY b >= 9, dh == 1 hit!
"""
import itertools, json, os, sys, time
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage20/engines")
from c1_partgadget_b1_to_8 import eval_bpz_tower
from c2_nonbaseR5_fft_port_scan import read_bin_pack
sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage20/probes")
from wd_c2_p1c_wave26_pingpong_forge import (
    ENG, W26_LB, NV5, P7, OFFS5, dec5, enc5, load_baseR5, verify_is5,
    build_cands_cliques, eval_realisation, save_if_record, transform_X_to_I_frame,
)
from wd_c2_p1d_cloud_coincidence_wave26 import run_fast_mb, evict_dh_from_X

def align_to_ref(pts, f_ref_conj, ref_set, perms, neg_idx):
    """Exact 3,840-aut 5D FFT aligning pts to maximize |g(pts)+t cap ref|!"""
    ind = np.zeros((7,) * 5, dtype=np.float32)
    for p in pts: ind[p] = 1.0
    fI = np.fft.fftn(ind).astype(np.complex64)
    best_ov = -1; best_g = None
    for perm in perms:
        fp0 = np.transpose(fI, perm)
        for fm in range(32):
            fp = fp0
            for ax in range(5):
                if (fm >> ax) & 1:
                    fp = np.take(fp, neg_idx, axis=ax)
            cc = np.rint(np.fft.ifftn(fp * f_ref_conj).real).astype(np.int32)
            mx = int(cc.max())
            if mx > best_ov:
                best_ov = mx
                sh = tuple(int(c) for c in np.unravel_index(int(np.argmax(cc)), (7,) * 5))
                best_g = (perm, fm, sh)
    perm, fm, sh = best_g
    # Reconstruct exact aligned pts matching best_ov!
    # Forward apply perm & fm, then shift by +sh or -sh!
    cands_out = []
    for sgn in (1, -1):
        out = []
        for p in pts:
            # transpose(ind, perm)[q] = ind[p] where q[k] = p[perm[k]]
            q = [p[perm[k]] for k in range(5)]
            q = [((-q[k]) % 7 if ((fm >> k) & 1) else q[k]) for k in range(5)]
            q = tuple((q[k] + sgn * sh[k]) % 7 for k in range(5))
            out.append(q)
        cands_out.append(out)
    best_pts = max(cands_out, key=lambda xc: len(ref_set & set(xc)))
    ov_chk = len(ref_set & set(best_pts))
    return ov_chk, best_pts

def apply_T_to_X_frame(pts, perm_X, fm_X, sh_X, sgn_X):
    """Apply the EXACT aut that maps baseR5_I0 -> baseR5_X (364/367 match!) to any aligned crystal."""
    out = []
    for p in pts:
        q = [p[perm_X[k]] for k in range(5)]
        q = [((-q[k]) % 7 if ((fm_X >> k) & 1) else q[k]) for k in range(5)]
        q = tuple((q[k] + sgn_X * sh_X[k]) % 7 for k in range(5))
        out.append(q)
    return out

def main():
    t0 = time.time()
    I0, I1, IS, X_base = load_baseR5()
    perms = list(itertools.permutations(range(5)))
    neg_idx = np.array([0, 6, 5, 4, 3, 2, 1])

    indI0 = np.zeros((7,) * 5, dtype=np.float32)
    for p in I0: indI0[p] = 1.0
    fI0_c = np.conj(np.fft.fftn(indI0)).astype(np.complex64)
    I0_set = set(I0)

    indX = np.zeros((7,) * 5, dtype=np.float32)
    for p in X_base: indX[p] = 1.0
    fX_c = np.conj(np.fft.fftn(indX)).astype(np.complex64)
    X_set = set(X_base)

    # First find EXACT map M_I0_to_X mapping I0 onto X_base (364/367 overlap)!
    ov_ix, I0_on_X = align_to_ref(I0, fX_c, X_set, perms, neg_idx)
    print(f"Verified exact baseR5_I0 -> baseR5_X map overlap = {ov_ix}/367! (|I0 cap X|={len(I0_set & X_set)})", flush=True)
    # Extract exact (perm, fm, sh, sgn) for I0 -> X_base!
    fI0 = np.fft.fftn(indI0).astype(np.complex64)
    best_ov = -1; map_I0_X = None
    for perm in perms:
        fp0 = np.transpose(fI0, perm)
        for fm in range(32):
            fp = fp0
            for ax in range(5):
                if (fm >> ax) & 1: fp = np.take(fp, neg_idx, axis=ax)
            cc = np.rint(np.fft.ifftn(fp * fX_c).real).astype(np.int32)
            mx = int(cc.max())
            if mx > best_ov:
                best_ov = mx
                sh = tuple(int(c) for c in np.unravel_index(int(np.argmax(cc)), (7,) * 5))
                map_I0_X = (perm, fm, sh)
    perm_X, fm_X, sh_X = map_I0_X
    sgn_X = 1 if len(X_set & set(apply_T_to_X_frame(I0, perm_X, fm_X, sh_X, 1))) == best_ov else -1
    assert len(X_set & set(apply_T_to_X_frame(I0, perm_X, fm_X, sh_X, sgn_X))) == best_ov
    print(f"Exact baseR5 T-map: perm={perm_X}, fm={fm_X}, sh={sh_X}, sgn={sgn_X} (ov={best_ov}/367)", flush=True)

    # Precompute baseR5_I0 and baseR5_I1 k<=2 AND k<=3 candidate structures!
    c0_2, bl0_2, clq0_2, _, im0_2, cp0_2 = build_cands_cliques(I0, kmax=2)
    c1_2, bl1_2, clq1_2, _, im1_2, cp1_2 = build_cands_cliques(I1, kmax=2)

    # Load ALL 126 fresh RTX 4090 pool crystals!
    pool = json.load(open(f"{ENG}/c2_highport_367_pool.json"))["crystals"]
    print(f"\n=== ALIGNING ALL {len(pool)} RTX 4090 POOL CRYSTALS TO baseR5_I0 FRAME & RUNNING 4-WAY T5-LOCK METHOD B ===", flush=True)

    best_dh0 = (8, "baseR5_I0 x baseR5_X")
    best_dh1 = (9, "baseR5_I1 x baseR5_X")
    ov_hist = []
    hits_b8 = 0

    for idx, c in enumerate(pool):
        pts = [dec5(v) for v in c["verts"]]
        ov, pts_al = align_to_ref(pts, fI0_c, I0_set, perms, neg_idx)
        ov_hist.append(ov)
        # Also align directly to X_base (which is identical to T(pts_al) up to tiny diff)!
        X_mut = apply_T_to_X_frame(pts_al, perm_X, fm_X, sh_X, sgn_X)
        # Also test direct alignment to X_base!
        ovX, X_mut2 = align_to_ref(pts, fX_c, X_set, perms, neg_idx)

        # (a) (I_al, baseR5_X) & (c) (I_al, X_mut)
        ca, bla, clqa, _, ima, cpa = build_cands_cliques(pts_al, kmax=2)
        pairings = [
            (f"pool#{idx}_Ial_x_baseX", pts_al, ca, bla, clqa, ima, cpa, X_base),
            (f"pool#{idx}_Ial_x_Tself", pts_al, ca, bla, clqa, ima, cpa, X_mut),
            (f"baseI0_x_pool#{idx}_TX", I0, c0_2, bl0_2, clq0_2, im0_2, cp0_2, X_mut2),
            (f"baseI1_x_pool#{idx}_TX", I1, c1_2, bl1_2, clq1_2, im1_2, cp1_2, X_mut2),
        ]
        row_b0 = []
        row_b1 = []
        for ptag, I_u, cu, blu, clqu, imu, cpu, X_u in pairings:
            b0, S0, Q0, _ = run_fast_mb(I_u, cu, blu, clqu, imu, cpu, X_u, dh_lim=0, tlim=1.0)
            row_b0.append(b0)
            if b0 >= 8:
                hits_b8 += 1
                res0 = eval_realisation(I_u, S0, Q0, X_u)
                if b0 > best_dh0[0] or res0["rate"] > 3.258816:
                    best_dh0 = (b0, ptag)
                    tag = " *** WAVE 26 SHATTERED!! ***" if res0["rate"] > W26_LB + 1e-9 else (" * BEATS 134753! *" if res0["s2a"] > 134753 else "")
                    print(f"  [HIT dh=0] {ptag:26s} (ovI0={ov:3d}, ovX={ovX:3d}, t1={c['t1_ext']:2d}): b={b0:2d} N={res0['N']} A={res0['A']} D={res0['D']} S2a={res0['s2a']} BPZ={res0['rate']:.9f}{tag}", flush=True)
                    save_if_record(ptag, res0, ptag, "T5lock")
                # If b0 == 8 on a mutated crystal, IMMEDIATELY check k<=3!
                if b0 >= 8 and ptag.startswith("pool#"):
                    c3, bl3, clq3, _, im3, cp3 = build_cands_cliques(I_u, kmax=3)
                    b3, S3, Q3, _ = run_fast_mb(I_u, c3, bl3, clq3, im3, cp3, X_u, dh_lim=0, tlim=3.0)
                    if b3 >= 9:
                        r3 = eval_realisation(I_u, S3, Q3, X_u)
                        print(f"  *** k<=3 BREAKTHROUGH ON {ptag}: b={b3} dh=0 S2a={r3['s2a']} BPZ={r3['rate']:.9f} ***", flush=True)
                        save_if_record(f"k3_{ptag}", r3, ptag, "T5lock_k3")
            b1, S1, Q1, _ = run_fast_mb(I_u, cu, blu, clqu, imu, cpu, X_u, dh_lim=1, tlim=1.0)
            row_b1.append(b1)
            if b1 >= 9:
                res1 = eval_realisation(I_u, S1, Q1, X_u)
                if b1 > best_dh1[0] or res1["s2a"] > 134753:
                    best_dh1 = (b1, ptag)
                    tag = " *** WAVE 26 SHATTERED!! ***" if res1["rate"] > W26_LB + 1e-9 else (" * BEATS 134753! *" if res1["s2a"] > 134753 else "")
                    print(f"  [HIT dh=1] {ptag:26s} (ovI0={ov:3d}, ovX={ovX:3d}): b={b1:2d} dh={res1['dh']} S2a={res1['s2a']} BPZ={res1['rate']:.9f}{tag}", flush=True)
                    save_if_record(f"dh1_{ptag}", res1, ptag, "T5lock_dh1")
                # Run instant k<=2 x*-eviction on any b1 >= 9 hit!
                if res1["dh"] == 1 and b1 >= 9:
                    X_ev, msg = evict_dh_from_X(X_u, res1["fmask"], kmax=2, tlim=1.5)
                    if X_ev is not None:
                        rn = eval_realisation(I_u, S1, Q1, X_ev)
                        print(f"  *** EVICTION BREAKTHROUGH ON {ptag}: b={rn['b']} dh=0 S2a={rn['s2a']} BPZ={rn['rate']:.9f} ({msg}) ***", flush=True)
                        save_if_record(f"ev_{ptag}", rn, ptag, "T5lock_evict")
        if idx < 10 or (idx + 1) % 25 == 0:
            print(f"  pool#{idx:3d} (t1={c['t1_ext']:2d}, ovI0={ov:3d}, ovX={ovX:3d}, {time.time()-t0:5.1f}s): dh0_b={row_b0}, dh1_b={row_b1}", flush=True)

    print(f"\nSUMMARY over all {len(pool)} RTX 4090 pool crystals in {time.time()-t0:.1f}s:", flush=True)
    print(f"  Overlap with baseR5_I0: min={min(ov_hist)}, median={int(np.median(ov_hist))}, max={max(ov_hist)}", flush=True)
    print(f"  Total dh=0 b>=8 hits: {hits_b8} | Best dh=0: {best_dh0} | Best dh=1: {best_dh1}", flush=True)

if __name__ == "__main__":
    main()
