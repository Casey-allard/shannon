#!/usr/bin/env python3
r"""Stage 20 Cycle 2 — Track D-C2.1(i) FINAL STRIKE:
1. Exact x*-Eviction CP-SAT on TRUE baseR5 (I1, X) b=9 dh=1 (can a k<=3 or k<=4 swap of X
   evict the SINGLE double-hit vertex x* while avoiding fmask, immediately shattering Wave 26?!)
2. High-Coincidence Self/Cross-Aut FFT (max |I_a cap (g(I_b)+t)| in [20, 360], replicating
   baseR5's |I0 cap X| = 32 lock!) + Sparse-Hole Port-Cloud 5D FFT -> Direct Exact Method B
   CP-SAT (k<=2,3, dh_max=0,1) + x*-Eviction across baseR5 + top RTX 4090 pool crystals!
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
    sparse_hole_cloud_align,
)

def evict_dh_from_X(X_pts, fmask, kmax=3, tlim=10.0):
    """Exact CP-SAT k<=kmax collective swap on X that EVICTS ALL dh vertices in X cap fmask
    while ensuring EVERY swapped-in vertex q in Q_X lies OUTSIDE fmask!"""
    dh_idx = [i for i, p in enumerate(X_pts) if fmask[enc5(p)]]
    if not dh_idx:
        return X_pts, "ALREADY_0"
    cands, blockers, cliques, _, _, _ = build_cands_cliques(X_pts, kmax=kmax)
    # Filter candidates to strictly OUTSIDE fmask!
    keep = [ci for ci, v in enumerate(cands) if not fmask[v]]
    cands_f = [cands[ci] for ci in keep]
    bl_f = [blockers[ci] for ci in keep]
    old_to_new = {ci: ni for ni, ci in enumerate(keep)}
    clq_f = []
    for clq in cliques:
        sub = [old_to_new[c] for c in clq if c in old_to_new]
        if len(sub) >= 2:
            clq_f.append(sub)
    nc = len(cands_f)
    m = cp_model.CpModel()
    y = [m.NewBoolVar(f"y{i}") for i in range(len(X_pts))]
    z = [m.NewBoolVar(f"z{c}") for c in range(nc)]
    for di in dh_idx:
        m.Add(y[di] == 1)
    for ci in range(nc):
        for si in bl_f[ci]:
            m.Add(z[ci] <= y[si])
    for clq in clq_f:
        m.Add(sum(z[c] for c in clq) <= 1)
    m.Add(sum(z) >= sum(y))
    m.Minimize(sum(y))
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = tlim
    s.parameters.num_search_workers = 8
    st = s.Solve(m)
    sname = s.StatusName(st)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        S_set = set(i for i in range(len(X_pts)) if s.Value(y[i]) == 1)
        Q_pts = [dec5(cands_f[c]) for c in range(nc) if s.Value(z[c]) == 1]
        X_new = [X_pts[i] for i in range(len(X_pts)) if i not in S_set] + Q_pts
        assert len(X_new) >= len(X_pts) and verify_is5(X_new)
        assert all(not fmask[enc5(p)] for p in X_new)
        return X_new, f"EVICTED(swap={len(S_set)}, {sname})"
    return None, sname

def high_coincidence_auts(I_pts, X_pts, n_top=12, max_ov=360):
    """Find top (perm, fm, sh) maximizing |I cap (g(X)+t)| <= max_ov via full 3,840-aut 5D FFT!"""
    indI = np.zeros((7,) * 5, dtype=np.float32)
    for p in I_pts: indI[p] = 1.0
    indX = np.zeros((7,) * 5, dtype=np.float32)
    for p in X_pts: indX[p] = 1.0
    fI = np.fft.fftn(indI).astype(np.complex64)
    fXc = np.conj(np.fft.fftn(indX)).astype(np.complex64)
    perms = list(itertools.permutations(range(5)))
    neg_idx = np.array([0, 6, 5, 4, 3, 2, 1])
    top = []
    for perm in perms:
        fp0 = np.transpose(fI, perm)
        for fm in range(32):
            fp = fp0
            for ax in range(5):
                if (fm >> ax) & 1:
                    fp = np.take(fp, neg_idx, axis=ax)
            cc = np.rint(np.fft.ifftn(fp * fXc).real).astype(np.int32)
            # Exclude trivial self-symmetry (ov > max_ov)
            cc_m = np.where(cc <= max_ov, cc, -1)
            mx = int(cc_m.max())
            if len(top) < n_top or mx > top[-1][0]:
                sh = tuple(int(c) for c in np.unravel_index(int(np.argmax(cc_m)), (7,) * 5))
                top.append((mx, perm, fm, sh))
                top.sort(key=lambda x: -x[0])
                if len(top) > n_top:
                    top.pop()
    return top

def run_fast_mb(I_pts, cands, blockers, cliques, imap, cpos, X_al, dh_lim=0, tlim=2.0):
    nc = len(cands)
    xhI = [[] for _ in range(367)]
    xhC = [[] for _ in range(367)]
    for xi, xp in enumerate(X_al):
        nb = (np.asarray(xp, dtype=np.int32)[None, :] + OFFS5) % 7
        for u in (nb * P7[None, :]).sum(axis=1):
            ui = imap.get(int(u))
            if ui is not None: xhI[xi].append(ui)
            ci = cpos.get(int(u))
            if ci is not None: xhC[xi].append(ci)
    m = cp_model.CpModel()
    y = [m.NewBoolVar(f"y{i}") for i in range(367)]
    z = [m.NewBoolVar(f"z{c}") for c in range(nc)]
    for ci in range(nc):
        for si in blockers[ci]: m.Add(z[ci] <= y[si])
    for clq in cliques: m.Add(sum(z[c] for c in clq) <= 1)
    dh_vs = []
    for xi in range(367):
        if xhI[xi] and xhC[xi]:
            hh = m.NewBoolVar(f"h{xi}"); vh = m.NewBoolVar(f"v{xi}")
            for i in xhI[xi]: m.Add(y[i] <= hh)
            for c in xhC[xi]: m.Add(z[c] <= vh)
            if dh_lim == 0:
                m.Add(hh + vh <= 1)
            else:
                dv = m.NewBoolVar(f"d{xi}")
                m.Add(hh + vh - 1 <= dv)
                dh_vs.append(dv)
    if dh_lim > 0:
        m.Add(sum(dh_vs) <= dh_lim)
    m.Add(sum(z) >= sum(y))
    m.Maximize(sum(z))
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = tlim
    s.parameters.num_search_workers = 8
    st = s.Solve(m)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        b = int(s.ObjectiveValue())
        S_idx = [i for i in range(367) if s.Value(y[i]) == 1]
        Q_vs = [cands[c] for c in range(nc) if s.Value(z[c]) == 1]
        return b, S_idx, Q_vs, s.StatusName(st)
    return 0, [], [], s.StatusName(st)

def main():
    t0 = time.time()
    I0, I1, IS, X_base = load_baseR5()

    print("=== STRIKE 1: EXACT x*-EVICTION ON TRUE baseR5 (I1, X) b=9 dh=1 (1 VERTEX FROM WAVE 26!!) ===", flush=True)
    cands1, bl1, clq1, _, imap1, cpos1 = build_cands_cliques(I1, kmax=2)
    b, S_idx, Q_vs, st = run_fast_mb(I1, cands1, bl1, clq1, imap1, cpos1, X_base, dh_lim=1, tlim=5.0)
    res = eval_realisation(I1, S_idx, Q_vs, X_base)
    print(f"  baseR5 (I1, X) dh<=1: b={res['b']}, dh={res['dh']}, S2a={res['s2a']}, fvol={res['fvol']}", flush=True)
    for km in (2, 3, 4):
        t1 = time.time()
        X_new, msg = evict_dh_from_X(X_base, res["fmask"], kmax=km, tlim=15.0)
        print(f"  Evict x* from X at k<={km}: {msg} ({time.time()-t1:.2f}s)", flush=True)
        if X_new is not None:
            res_n = eval_realisation(I1, S_idx, Q_vs, X_new)
            print(f"  *** WAVE 26 SHATTERED BY x*-EVICTION!! b={res_n['b']} dh={res_n['dh']} S2a={res_n['s2a']} BPZ={res_n['rate']:.9f} ***", flush=True)
            save_if_record(f"evict_baseR5_k{km}", res_n, "baseR5_I1", "X_evicted")

    print("\n=== STRIKE 2: HIGH-COINCIDENCE + SPARSE-HOLE CLOUD FFT -> DIRECT METHOD B + x*-EVICTION ===", flush=True)
    pool = json.load(open(f"{ENG}/c2_highport_367_pool.json"))["crystals"]
    targets = [
        ("baseR5_I0", I0),
        ("baseR5_I1", I1),
        ("baseR5_X",  X_base),
        ("pool#0_t1=15", [dec5(v) for v in pool[0]["verts"]]),
        ("pool#4_t1=14", [dec5(v) for v in pool[4]["verts"]]),
        ("pool#8_t1=14", [dec5(v) for v in pool[8]["verts"]]),
        ("pool#12_t1=13", [dec5(v) for v in pool[12]["verts"]]),
        ("pool#20_t1=13", [dec5(v) for v in pool[20]["verts"]]),
    ]
    # Add c1_out_d5.bin#45 (b_max = 17 in Stage A!)
    p_bin = "/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c1_out_d5.bin"
    if os.path.exists(p_bin):
        for idx, arr in enumerate(read_bin_pack(p_bin)):
            if idx == 45 and len(arr) == 367:
                pts45 = [dec5(int(v)) for v in arr]
                if verify_is5(pts45):
                    targets.append(("stage16_c1#45", pts45))
                break

    global_best_b0 = 0
    for nm, I_pts in targets:
        cands, bl, clq, _, imap, cpos = build_cands_cliques(I_pts, kmax=2)
        partners = [(nm, I_pts)]
        if nm != "baseR5_X":
            partners.append(("baseR5_X", X_base))
        for pnm, X_src in partners:
            t1 = time.time()
            # 1. High-coincidence alignments (max |I cap (g(X)+t)| in [15, 360]!)
            top_co = high_coincidence_auts(I_pts, X_src, n_top=10, max_ov=360)
            # 2. Sparse-hole port-cloud alignments!
            top_occ, top_sh = sparse_hole_cloud_align(I_pts, X_src, cands, bl, n_top=6)
            best_b0 = 0; best_b1 = 0
            tested = set()
            I_set = set(I_pts)
            cloud_set = set(enc5(I_pts[si]) for b_l in bl for si in b_l) | set(cands)
            cand_als = ([("co", x[0], x[1], x[2], x[3]) for x in top_co[:8]] +
                        [("occ", x[0], x[1], x[2], x[3]) for x in top_occ[:4]] +
                        [("sh", -x[0], x[1], x[2], x[3]) for x in top_sh[:4]])
            for kind, score, perm, fm, sh in cand_als:
                key = (perm, fm, sh)
                if key in tested: continue
                tested.add(key)
                X_pair = transform_X_to_I_frame(X_src, perm, fm, sh)
                if kind == "co":
                    X_al = max(X_pair, key=lambda xc: len(I_set & set(xc)))
                else:
                    def cocc(xc):
                        o = np.zeros(NV5, dtype=np.int16)
                        for p in xc:
                            nb = (np.asarray(p, dtype=np.int32)[None, :] + OFFS5) % 7
                            o[(nb * P7[None, :]).sum(axis=1)] += 1
                        return int(sum(o[v] for v in cloud_set))
                    X_al = min(X_pair, key=cocc)
                b0, S0, Q0, st0 = run_fast_mb(I_pts, cands, bl, clq, imap, cpos, X_al, dh_lim=0, tlim=1.5)
                if b0 > best_b0: best_b0 = b0
                if b0 > global_best_b0: global_best_b0 = b0
                if b0 >= 8:
                    r0 = eval_realisation(I_pts, S0, Q0, X_al)
                    tag = " *** WAVE 26 SHATTERED!! ***" if r0["rate"] > W26_LB + 1e-9 else (" * BEATS 134753! *" if r0["s2a"] > 134753 else "")
                    print(f"    [HIT dh=0 {kind} sc={score:.0f}] {nm} x {pnm}: b={r0['b']} N={r0['N']} A={r0['A']} D={r0['D']} S2a={r0['s2a']} BPZ={r0['rate']:.9f}{tag}", flush=True)
                    save_if_record(f"co_{nm}_{pnm}_{kind}", r0, nm, pnm)
                b1, S1, Q1, st1 = run_fast_mb(I_pts, cands, bl, clq, imap, cpos, X_al, dh_lim=1, tlim=1.5)
                if b1 > best_b1: best_b1 = b1
                if b1 >= 9:
                    r1 = eval_realisation(I_pts, S1, Q1, X_al)
                    print(f"    [CAND dh=1 {kind}] {nm} x {pnm}: b={r1['b']} dh={r1['dh']} S2a={r1['s2a']} -> running x*-eviction...", flush=True)
                    X_ev, msg = evict_dh_from_X(X_al, r1["fmask"], kmax=3, tlim=5.0)
                    print(f"       evict k<=3: {msg}", flush=True)
                    if X_ev is not None:
                        rn = eval_realisation(I_pts, S1, Q1, X_ev)
                        print(f"       *** SHATTERED!! b={rn['b']} dh={rn['dh']} S2a={rn['s2a']} BPZ={rn['rate']:.9f} ***", flush=True)
                        save_if_record(f"coev_{nm}_{pnm}_{kind}", rn, nm, pnm)
            print(f"  [{nm:15s} x {pnm:15s} ({time.time()-t1:4.1f}s)] max_co={top_co[0][0]:3d} | best dh=0 b={best_b0:2d}, best dh=1 b={best_b1:2d}", flush=True)

    print(f"\nALL DONE in {time.time() - t0:.1f}s! Global max dh=0 b found = {global_best_b0}", flush=True)

if __name__ == "__main__":
    main()
