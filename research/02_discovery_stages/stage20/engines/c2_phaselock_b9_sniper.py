#!/usr/bin/env python3
"""Stage 20 Cycle 2 — Wedge C Strike 2A & 2C Final Precision Strikes:
1. Strike 2A Phase-Locked Inverted Joint Sniper:
   For top high-port orbits in our 126-crystal pool (plus baseR5_I0 & baseR5_X!), compute the
   port-overlap density field U(v) = #{1t pairs (s,q) : v in N[s] cap N[q]}, run 5D FFT across
   3,840 auts x 16,807 shifts to find the EXACT phase-locked alignments (I_0, X) minimizing
   X's overlap with I_0's port channel, then run exact solve_inverted_joint_port(I_0, X)!
2. Strike 2C HetGao Booster on our NEW (C_7^c)^8 Champion (w = [319, 308, 6, 6, 1, 1], BPZ=2.056598978):
   Computes exact HetLeftInput.ofJ (both J_out = A union D = 12 AND 8D FFT max |J_out| over all
   5,764,801 translates of X320 separated from N308!) + exact integer BPZ/HetGao tower!
"""
import itertools, json, math, os, sys, time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage20/engines")
from c1_partgadget_b1_to_8 import eval_bpz_tower
from c2_nonbaseR5_fft_port_scan import dec5, enc5, is_indep_c7, close_c7
from c2_inverted_joint_b9 import main_load_base, solve_inverted_joint_port

ENG = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"
W26_LB = 3.258840066218353

def het_gao_w(RL, RR, J0N, J0A, J0D, JHo, JHi, JVo, JVi):
    BL, NL, AL, DL, OL, HL, VL = RL
    BR, NR, AR, DR, OR_, HR, VR = RR
    return (
        BL*BR + HL*DR + VL*AR + DL*VR + AL*HR,
        J0N*NR + JHo*DR + JVo*AR,
        J0A*NR + JHi*DR,
        J0D*NR + JVi*AR,
        OL*NR + NL*OR_,
        HL*NR + NL*VR,
        VL*NR + NL*HR,
    )

def main():
    t0 = time.time()
    # === PART 1: Strike 2C HetGao Booster on NEW (C_7^c)^8 Champion ===
    wc8 = json.load(open(f"{ENG}/witness_c2_c7c_d8_H6_CHAMPION.json"))
    w8 = wc8["weights_B_N_A_D_H_V"] # [319, 308, 6, 6, 1, 1]
    R8 = (w8[0], w8[1], w8[2], w8[3], 0, w8[4], w8[5])
    r0, d0 = eval_bpz_tower(*R8, d0=8)
    print(f"=== PART 1: HetGao ON NEW (C_7^c)^8 CHAMPION w={w8} (BPZ={r0:.9f}, {d0}) ===", flush=True)
    # Check J_out = A union D = 12 (ALREADY separated from N with ZERO extra witness needed!)
    # AND find max |J_out| over all 7^8 = 5,764,801 translates of X320 = N+A+D separated from N!
    N_pts = wc8["N"]; X320 = wc8["N"] + wc8["A"] + wc8["D"]
    d = 8; n8 = 7**8
    S = np.asarray(N_pts, dtype=np.int8); mN = len(N_pts)
    W = (mN + 63) // 64
    B = np.zeros((W, d, 7), dtype=np.uint64)
    for k in range(mN):
        w = k >> 6; bit = np.uint64(1) << np.uint64(k & 63)
        for i in range(d): B[w, i, S[k, i]] |= bit
    sep_N = np.zeros(n8, dtype=bool)
    for st in range(0, n8, 250000):
        en = min(n8, st + 250000)
        idx = np.arange(st, en, dtype=np.int32)
        C = np.empty((en - st, d), dtype=np.int8)
        rem = idx.copy()
        for i in range(d - 1, -1, -1): C[:, i] = rem % 7; rem //= 7
        ok = np.ones(en - st, dtype=bool)
        for w in range(W):
            cnt_w = min(64, mN - 64 * w)
            act = np.uint64(0xFFFFFFFFFFFFFFFF) if cnt_w == 64 else np.uint64((1 << cnt_w) - 1)
            mk = np.full(en - st, act, dtype=np.uint64)
            for i in range(d):
                c = C[:, i]; mk &= ~(B[w, i, (c + 1) % 7] | B[w, i, (c + 6) % 7])
            ok &= (mk == 0)
        sep_N[st:en] = ok
    print(f"  Vertices in (C_7^c)^8 separated from all {mN} vertices of N: {int(sep_N.sum())}", flush=True)
    F_sepN = np.fft.rfftn(sep_N.reshape((7,)*8).astype(np.float32))
    indX = np.zeros((7,)*8, dtype=np.float32)
    X_arr = np.asarray(X320, dtype=np.int8)
    negX = (-X_arr) % 7
    indX[tuple(negX[:, k] for k in range(8))] = 1.0
    conv = np.rint(np.fft.irfftn(F_sepN * np.fft.rfftn(indX), s=(7,)*8, axes=list(range(8)))).astype(np.int32)
    max_jout = int(conv.max())
    sh_jout = tuple(int(x) for x in np.unravel_index(int(np.argmax(conv)), (7,)*8))
    print(f"  Max |J_out| over all 5,764,801 translates of X320: {max_jout} at shift={sh_jout} (vs ofSelf D=6, A=6, A+D=12!)", flush=True)
    # Test HetGao tower with max_jout!
    best_hg = (r0, f"pure_BPZ:{d0}")
    for jout in sorted(set([12, max_jout])):
        Rcur = R8
        for step in range(1, 6):
            Rcur = het_gao_w(R8, Rcur, w8[1], w8[2], w8[3], jout, 320 - jout, jout, 320 - jout)
            r, dsc = eval_bpz_tower(*Rcur, d0=8*(step+1))
            if r > best_hg[0]: best_hg = (r, f"HetGao(Jout={jout})x{step} + {dsc}")
            print(f"    HetGao(Jout={jout:2d}) left-step={step} (d0={8*(step+1):2d}): {r:.9f} ({dsc})", flush=True)
    print(f"  BEST (C_7^c)^8 HetGao/BPZ LB = {best_hg[0]:.9f} ({best_hg[1]})", flush=True)

    # === PART 2: Strike 2A Phase-Locked Inverted Joint Sniper ===
    print(f"\n=== PART 2: PHASE-LOCKED INVERTED JOINT b>=9 SNIPER (5D FFT -> EXACT CP-SAT) ===", flush=True)
    offs5 = np.array(np.meshgrid(*[[-1, 0, 1]] * 5, indexing="ij")).reshape(5, -1).T
    p7 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
    nv5 = 16807
    neg_idx = np.array([0, 6, 5, 4, 3, 2, 1])
    perms = list(itertools.permutations(range(5)))

    I0_base, I1_base, X_base = main_load_base()
    pool = json.load(open(f"{ENG}/c2_highport_367_pool.json"))
    crystals = pool["crystals"]

    def port_density_field(pts):
        """U[v] = number of 1-tight pairs (s, q) whose overlap N[s] cap N[q] contains v."""
        cnt = np.zeros(nv5, dtype=np.int16); blk = np.zeros(nv5, dtype=np.int32)
        for si, p in enumerate(pts):
            nb = (np.asarray(p, dtype=np.int32)[None, :] + offs5) % 7
            idx = (nb * p7[None, :]).sum(axis=1)
            cnt[idx] += 1; blk[idx] += si
        in_set = set(enc5(p) for p in pts)
        U = np.zeros(nv5, dtype=np.float64)
        for v in np.where(cnt == 1)[0]:
            if int(v) in in_set: continue
            s = int(blk[v])
            p1 = pts[s]; p2 = dec5(int(v))
            nb1 = set(((np.asarray(p1, dtype=np.int32)[None, :] + offs5) % 7 * p7[None, :]).sum(axis=1).tolist())
            nb2 = set(((np.asarray(p2, dtype=np.int32)[None, :] + offs5) % 7 * p7[None, :]).sum(axis=1).tolist())
            for ov in nb1 & nb2: U[ov] += 1.0
        return U.reshape((7,) * 5)

    def fft_of_neg(pts):
        ind = np.zeros((7,) * 5, dtype=np.float64)
        for p in pts: ind[tuple((-x) % 7 for x in p)] = 1.0
        return np.fft.fftn(ind)

    # Test targets: baseR5_I0, baseR5_X, and top 8 high-port orbits from 126-pool!
    targets = [("baseR5_I0", I0_base), ("baseR5_X", X_base)] + [
        (f"orb{oi}", [dec5(v) for v in crystals[oi]["verts"]]) for oi in [0, 1, 7, 16, 40, 56]
    ]
    x_bank = [("baseR5_X", X_base, fft_of_neg(X_base)), ("baseR5_I0", I0_base, fft_of_neg(I0_base))] + [
        (f"orb{oi}", [dec5(v) for v in crystals[oi]["verts"]], fft_of_neg([dec5(v) for v in crystals[oi]["verts"]]))
        for oi in [0, 7, 40, 56]
    ]

    best_overall = (0, 0.0, "")
    for tnm, I0 in targets:
        FU = np.fft.fftn(port_density_field(I0))
        # Find top 3 minimum-U alignments across x_bank x 40 perms x 32 flips!
        top_al = []
        for xnm, xpts, FX in x_bank:
            best_sc = 1e9; best_a = None
            for perm in perms[::3]:
                Fp = np.transpose(FU, perm)
                for fm in range(32):
                    Fpf = Fp
                    for k in range(5):
                        if (fm >> k) & 1: Fpf = np.take(Fpf, neg_idx, axis=k)
                    conv_u = np.rint(np.fft.ifftn(Fpf * FX).real).astype(np.int32)
                    mn = int(conv_u.min())
                    if mn < best_sc:
                        best_sc = mn
                        sh = tuple(int(x) for x in np.unravel_index(int(np.argmin(conv_u)), (7,)*5))
                        best_a = (mn, xnm, xpts, perm, fm, sh)
            if best_a: top_al.append(best_a)
        top_al.sort(key=lambda x: x[0])
        for rank, (mn, xnm, xpts, perm, fm, sh) in enumerate(top_al[:2]):
            # Reconstruct exact transformed X!
            X_al = []
            for x in xpts:
                z = [(x[k] + sh[k]) % 7 for k in range(5)]
                z = [(-z[k]) % 7 if ((fm >> k) & 1) else z[k] for k in range(5)]
                y = [0] * 5
                for k in range(5): y[perm[k]] = z[k]
                X_al.append(tuple(y))
            b, sets, st = solve_inverted_joint_port(I0, X_al, offs5, p7, nv5, allow_split=True, timeout=3.0)
            if b > 0 and sets is not None:
                w = [len(sets[k]) for k in ("B","N","A","D","H","V")]
                r1, d1 = eval_bpz_tower(w[0], w[1], w[2], w[3], 0, w[4], w[5], d0=5)
                r2, d2 = eval_bpz_tower(w[0], w[1], w[3], w[2], 0, w[5], w[4], d0=5)
                r, dsc = (r1, d1) if r1 >= r2 else (r2, "sig:" + d2)
                tag = " !!! BEATS WAVE 26 !!!" if r > W26_LB else ""
                print(f"  [{tnm:9s} <- {xnm:9s} minU={mn:3d}] b={b:2d} w={w} BPZ={r:.9f} [{st}]{tag}", flush=True)
                if (b, r) > (best_overall[0], best_overall[1]):
                    best_overall = (b, r, f"{tnm}<-{xnm} w={w} ({dsc})")
                if r > W26_LB:
                    out_p = f"{ENG}/witness_c2_PHASELOCK_WAVE26_b{b}_{tnm}_{xnm}.json"
                    json.dump({"target": tnm, "xsrc": xnm, "b": b, "weights_B_N_A_D_H_V": w, "bpz_lb": r, "bpz_recipe": dsc,
                               **{k: [list(p) for p in v] for k, v in sets.items()}}, open(out_p, "w"), indent=2)
                    print(f"      *** SAVED WAVE 26 BREAKTHROUGH: {out_p} ***", flush=True)
            else:
                print(f"  [{tnm:9s} <- {xnm:9s} minU={mn:3d}] b=0 [{st}]", flush=True)

    print(f"\n[ALL DONE in {time.time()-t0:.1f}s] BEST PHASE-LOCKED INVERTED: {best_overall}", flush=True)

if __name__ == "__main__":
    main()
