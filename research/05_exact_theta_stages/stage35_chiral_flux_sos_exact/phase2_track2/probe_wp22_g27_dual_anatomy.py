"""Stage 35 Phase 2 (Track 35-T2, WP2.2): Exact Dual Anatomy, Schmidt Decomposition &
Irrep-Subspace Ablation of Las_2(G_27^1) and Las_2(G_27^2) via CLARABEL.

Answers the core structural question for the G_27 Las_2 rate pin ([7.0889, 9]):
  - Which exact W(E_6)^n irrep blocks actually drive Las_2(G_27^n) strictly below 9^n?
  - What is the exact rank, sector support (D, E+, I+, E-, I-), and Schmidt structure
    of the dominant 20-irrep dual blocks Z_{20} (n=1) and Z_{(20,20)} (n=2)?
  - Can a pure {1, 20}^n or {1, 6, 20}^n dual beat 9^n, or does it require higher-irrep
    (24, 60, 64, 81) cancellation on I_3 / I_4?
"""
import json
import sys
import time
import numpy as np
import cvxpy as cp

sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1")
from solve_g27_sq_full_las2_k2 import (
    build_g27,
    build_wedderburn_v2,
    sig_to_indep_set_n,
)


def solve_n1_and_ablate(sigs, classes, B1):
    print("\n================ n = 1: FULL Las_2(G_27) DUAL ANATOMY ================", flush=True)
    valid_1 = {"D", "I+"}
    orbs = sorted({sig_to_indep_set_n((s,)) for s in sigs if sig_to_indep_set_n((s,)) is not None})
    o2v = {o: i for i, o in enumerate(orbs)}
    nv = len(orbs)
    i1_v = o2v[(1,)]
    i2_v = o2v[(2, ((2,),))]
    print(f"n=1 orbits ({nv}): {orbs}", flush=True)

    # Prebuild blocks
    blks = []
    for ci, (d, mem) in enumerate(classes):
        idx_keep = [mi for mi, (sn, _) in enumerate(mem) if sn in valid_1]
        if not idx_keep:
            continue
        dm = len(idx_keep)
        Bmats = [np.zeros((dm, dm)) for _ in range(nv)]
        for ell, s in enumerate(sigs):
            co = sig_to_indep_set_n((s,))
            if co is not None:
                Bmats[o2v[co]] += B1[ell][ci][np.ix_(idx_keep, idx_keep)]
        secs = [mem[mi][0] for mi in idx_keep]
        blks.append((ci, d, secs, Bmats))

    def run_subset(allowed_dims, label):
        y = cp.Variable(nv)
        cons = []
        used = []
        for ci, d, secs, Bmats in blks:
            if d not in allowed_dims:
                continue
            dm = len(secs)
            M_expr = sum(Bmats[v] * y[v] for v in range(nv) if np.max(np.abs(Bmats[v])) > 1e-13)
            if ci == 0:
                ap = [np.zeros(dm) for _ in range(nv)]
                for pos, sn in enumerate(secs):
                    if sn == "D":
                        ap[i1_v][pos] = np.sqrt(27.0)
                    elif sn == "I+":
                        ap[i2_v][pos] = np.sqrt(432.0)
                ap_e = sum(ap[v] * y[v] for v in range(nv) if np.max(np.abs(ap[v])) > 1e-13)
                cons.append(
                    cp.bmat([
                        [np.array([[1.0]]), cp.reshape(ap_e, (1, dm), order="C")],
                        [cp.reshape(ap_e, (dm, 1), order="C"), M_expr],
                    ]) >> 0
                )
            else:
                cons.append(M_expr >> 0)
            used.append((ci, d, secs))
        prob = cp.Problem(cp.Maximize(27.0 * y[i1_v]), cons + [y[i1_v] <= 1.0, y >= -5.0, y <= 5.0])
        try:
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        except Exception:
            prob.solve(solver=cp.SCS, eps=1e-6, max_iters=10000)
        print(f"  [n=1 {label:30s}] status={prob.status:12s} val={prob.value:.8f}", flush=True)
        return prob, cons, used, y.value

    prob, cons, used, yopt = run_subset({d for _, d, _, _ in blks}, "FULL (all 8 active blocks)")
    tot_tr = sum(float(np.trace(c.dual_value)) for c in cons)
    print(f"  n=1 dual blocks (total trace={tot_tr:.6f}, apex Z_00={cons[0].dual_value[0,0]:.8f}):", flush=True)
    n1_dual = {}
    for (ci, d, secs), c in zip(used, cons):
        Z = c.dual_value
        ev = np.linalg.eigvalsh(Z)
        rk = int(np.sum(ev > 1e-6))
        tr = float(np.trace(Z))
        lbl = f"c{ci}_dim{d}"
        n1_dual[lbl] = {"dim": d, "size": Z.shape[0], "sectors": secs, "trace": round(tr, 6), "rank": rk, "eigs": [round(float(x), 6) for x in ev if x > 1e-6]}
        if tr > 1e-5:
            print(f"    {lbl:10s} sz={Z.shape[0]} secs={secs} | tr={tr:9.4f} ({100*tr/tot_tr:5.1f}%) | rk={rk} | eigs={np.round(ev[ev>1e-6], 4)}", flush=True)
            if d in (1, 6, 20):
                print(f"      Z = \n{np.round(Z, 4)}", flush=True)

    # Ablations at n=1
    run_subset({1, 6, 20}, "ONLY {1, 6, 20}")
    p120, c120, u120, _ = run_subset({1, 20}, "ONLY {1, 20}")
    print("  --- EXACT {1, 20}-ONLY n=1 DUAL MATRICES (certifying Las_2(G_27) = 6!) ---", flush=True)
    for (ci, d, secs), c in zip(u120, c120):
        print(f"    dim={d} secs={secs}:\n{np.round(c.dual_value, 6)}", flush=True)
    run_subset({1, 6}, "ONLY {1, 6}")
    run_subset({d for _, d, _, _ in blks} - {20}, "DROP {20}")
    run_subset({1, 6, 15, 20}, "ONLY {1, 6, 15, 20}")
    run_subset({1, 20, 64}, "ONLY {1, 20, 64}")
    run_subset({1, 6, 20, 64}, "ONLY {1, 6, 20, 64}")
    return n1_dual


def solve_n2_and_ablate(sigs, classes, B1):
    print("\n================ n = 2: FULL Las_2(G_27^2) DUAL ANATOMY & ABLATION ================", flush=True)
    n_orb = len(sigs)
    n_cls = len(classes)
    valid_pairs = {
        ("D", "D"), ("D", "I+"), ("I+", "D"),
        ("E+", "I+"), ("I+", "E+"), ("I+", "I+"),
        ("E-", "I-"), ("I-", "E-"), ("I-", "I-"),
    }

    # Build irrep names cleanly (distinguishing 15a vs 15b!)
    cls_names = []
    for ci, (d, mem) in enumerate(classes):
        secs = [m[0] for m in mem]
        if d == 15:
            nm = "15a" if "E-" in secs else "15b"
        else:
            nm = str(d)
        cls_names.append(nm)
    print(f"1-copy classes ({n_cls}): {[(ci, cls_names[ci], len(classes[ci][1])) for ci in range(n_cls)]}", flush=True)

    blk_specs = []
    for c1 in range(n_cls):
        m1 = classes[c1][1]
        for c2 in range(c1, n_cls):
            m2 = classes[c2][1]
            act = [
                (i1, i2, m1[i1][0], m2[i2][0])
                for i1 in range(len(m1))
                for i2 in range(len(m2))
                if (m1[i1][0], m2[i2][0]) in valid_pairs
            ]
            if act:
                blk_specs.append((c1, c2, act))

    # Build Las_2 orbits for n=2
    las_set = set()
    pair_to_las = {}
    for e1 in range(n_orb):
        s1 = sigs[e1]
        for e2 in range(n_orb):
            s2 = sigs[e2]
            co = sig_to_indep_set_n((s1, s2))
            if co is None:
                continue
            las_set.add(co)
            pair_to_las[(e1, e2)] = co
    las_orbs = sorted(las_set)
    lo2v = {o: i for i, o in enumerate(las_orbs)}
    n_las = len(las_orbs)
    i1_v = lo2v[(1,)]
    i2_02 = lo2v[(2, ((0,), (2,)))]
    i2_12 = lo2v[(2, ((1,), (2,)))]
    i2_22 = lo2v[(2, ((2,), (2,)))]

    las_pairs = [[] for _ in range(n_las)]
    for (e1, e2), co in pair_to_las.items():
        las_pairs[lo2v[co]].append((e1, e2))

    # Build exact P0_las blocks
    t0 = time.time()
    P0_las = []
    for c1, c2, act in blk_specs:
        dm = len(act)
        idx1 = np.array([x[0] for x in act], dtype=int)
        idx2 = np.array([x[1] for x in act], dtype=int)
        B_c1 = [B1[e][c1] for e in range(n_orb)]
        B_c2 = [B1[e][c2] for e in range(n_orb)]
        mats = []
        for lv in range(n_las):
            M_acc = np.zeros((dm, dm))
            for e1, e2 in las_pairs[lv]:
                M_acc += B_c1[e1][np.ix_(idx1, idx1)] * B_c2[e2][np.ix_(idx2, idx2)]
            mats.append(M_acc)
        P0_las.append(mats)
    print(f"Built {len(blk_specs)} blocks x {n_las} orbits in {time.time()-t0:.2f}s", flush=True)

    # Apex vector on (0, 0)
    act0 = blk_specs[0][2]
    dm0 = len(act0)
    sz_sub = {"D": 27.0, "E+": 270.0, "I+": 432.0}
    ap_las = [np.zeros(dm0) for _ in range(n_las)]
    for pos, (_, _, s1, s2) in enumerate(act0):
        wt = np.sqrt(sz_sub[s1] * sz_sub[s2])
        if (s1, s2) == ("D", "D"):
            ap_las[i1_v][pos] = wt
        elif (s1, s2) in (("D", "I+"), ("I+", "D")):
            ap_las[i2_02][pos] = wt
        elif (s1, s2) in (("E+", "I+"), ("I+", "E+")):
            ap_las[i2_12][pos] = wt
        elif (s1, s2) == ("I+", "I+"):
            ap_las[i2_22][pos] = wt

    def solve_ablation(blk_filter, label, drop_antisym=False, return_duals=False):
        t1 = time.time()
        y = cp.Variable(n_las)
        cons = []
        kept_specs = []
        for bi, (c1, c2, act) in enumerate(blk_specs):
            nm1, nm2 = cls_names[c1], cls_names[c2]
            if not blk_filter(nm1, nm2):
                continue
            if drop_antisym:
                sub_idx = [p for p, (_, _, s1, s2) in enumerate(act) if not (s1.endswith("-") or s2.endswith("-"))]
                if not sub_idx:
                    continue
                sub_act = [act[p] for p in sub_idx]
                mats = [P0_las[bi][v][np.ix_(sub_idx, sub_idx)] for v in range(n_las)]
            else:
                sub_act = act
                mats = P0_las[bi]
            dm = len(sub_act)
            M_expr = sum(mats[v] * y[v] for v in range(n_las) if np.max(np.abs(mats[v])) > 1e-13)
            if bi == 0:
                ap_e = sum(ap_las[v] * y[v] for v in range(n_las) if np.max(np.abs(ap_las[v])) > 1e-13)
                cons.append(
                    cp.bmat([
                        [np.array([[1.0]]), cp.reshape(ap_e, (1, dm), order="C")],
                        [cp.reshape(ap_e, (dm, 1), order="C"), M_expr],
                    ]) >> 0
                )
            else:
                cons.append(M_expr >> 0)
            kept_specs.append((bi, c1, c2, nm1, nm2, sub_act))
        # Add mild box bound ONLY on ablations (never active when true Las_2 <= 81!) so CLARABEL never crashes on unbounded primal
        box = [] if return_duals else [y >= -1.0, y <= 1.0]
        prob = cp.Problem(cp.Maximize(729.0 * y[i1_v]), cons + box)
        try:
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        except Exception:
            prob.solve(solver=cp.SCS, eps=1e-6, max_iters=15000)
        dt = time.time() - t1
        val = float(prob.value) if prob.value is not None else float("nan")
        print(f"  [n=2 {label:42s}] status={prob.status:12s} val={val:10.6f} (n_blk={len(cons):2d}, {dt:.2f}s)", flush=True)
        if return_duals:
            return prob, cons, kept_specs, y.value
        return val

    # 1. FULL Las_2(G_27^2) + full dual dissection!
    prob, cons, kept, yopt = solve_ablation(lambda a, b: True, "FULL Las_2 (all 46 blocks)", return_duals=True)
    tot_tr = sum(float(np.trace(c.dual_value)) for c in cons)
    print(f"\n  --- Top Dual Blocks of FULL Las_2(G_27^2) (val={prob.value:.6f}, Z_00={cons[0].dual_value[0,0]:.6f}, tot_tr={tot_tr:.4f}) ---", flush=True)
    ranked = []
    for (bi, c1, c2, nm1, nm2, act), c in zip(kept, cons):
        Z = c.dual_value
        tr = float(np.trace(Z))
        ev = np.linalg.eigvalsh(Z)
        rk = int(np.sum(ev > 1e-5))
        ranked.append((tr, nm1, nm2, Z.shape[0], rk, ev, Z, act))
    ranked.sort(key=lambda x: -x[0])
    n2_top = []
    for tr, nm1, nm2, sz, rk, ev, Z, act in ranked[:15]:
        share = 100.0 * tr / tot_tr
        top_ev = np.round(ev[::-1][:min(6, rk)], 3)
        print(f"    ({nm1:>3s}, {nm2:>3s}) sz={sz:2d} | tr={tr:9.4f} ({share:5.2f}%) | rk={rk:2d} | top_eigs={top_ev}", flush=True)
        n2_top.append({"pair": [nm1, nm2], "size": sz, "trace": round(tr, 4), "share_pct": round(share, 2), "rank": rk, "top_eigs": [float(x) for x in top_ev]})

    # Dissect Z_{(20,20)} in full detail!
    z20_entry = next(x for x in ranked if x[1] == "20" and x[2] == "20")
    tr20, _, _, sz20, rk20, ev20, Z20, act20 = z20_entry
    print(f"\n  --- Deep Anatomy of Dominant Z_(20,20) (sz={sz20}, rk={rk20}, tr={tr20:.4f}) ---", flush=True)
    # Sector diagonal trace breakdown of Z_(20,20)
    sec_tr = {}
    for pos, (_, _, s1, s2) in enumerate(act20):
        k = f"({s1},{s2})"
        sec_tr[k] = sec_tr.get(k, 0.0) + float(Z20[pos, pos])
    for k, v in sorted(sec_tr.items(), key=lambda kv: -kv[1]):
        print(f"    sector {k:10s}: diag_tr={v:9.4f} ({100*v/tr20:5.2f}%)", flush=True)
    # Check antisymmetric (E-, I-) total weight in Z_(20,20)!
    anti_tr = sum(v for k, v in sec_tr.items() if "-" in k)
    print(f"    TOTAL antisymmetric (E-/I-) share inside Z_(20,20): {anti_tr:.4f} ({100*anti_tr/tr20:.2f}%)", flush=True)

    # Check Kronecker / Schmidt structure of Z_(20,20) (embed into full m_20 x m_20 tensor product space!)
    c20 = cls_names.index("20")
    m20 = len(classes[c20][1])  # 7
    Z20_full = np.zeros((m20, m20, m20, m20))
    for p, (i1, i2, _, _) in enumerate(act20):
        for q, (j1, j2, _, _) in enumerate(act20):
            Z20_full[i1, i2, j1, j2] = Z20[p, q]
    # Reshape as (i1, j1) x (i2, j2) to compute operator Schmidt singular values (how close is Z_{(20,20)} to A (x) B?!)
    Z20_mat = Z20_full.transpose(0, 2, 1, 3).reshape(m20 * m20, m20 * m20)
    svals = np.linalg.svd(Z20_mat, compute_uv=False)
    s2 = svals**2
    print(f"    Operator Schmidt singular values of Z_(20,20) (top 8): {np.round(svals[:8], 3)}", flush=True)
    print(f"    Top-1 Kronecker energy share: {100*s2[0]/np.sum(s2):.2f}% | Top-2: {100*np.sum(s2[:2])/np.sum(s2):.2f}% | Top-3: {100*np.sum(s2[:3])/np.sum(s2):.2f}%", flush=True)

    # 2. DECISIVE IRREP-SUBSPACE ABLATIONS AT n = 2!
    print("\n  --- Decisive n = 2 Irrep-Subspace Dual Ablations (comparing vs 42.6211 and Lovasz 81.0000!) ---", flush=True)
    abls = {}
    abls["full_46"] = prob.value
    abls["drop_antisym_E_I_minus"] = solve_ablation(lambda a, b: True, "DROP ALL antisym (E-, I-) rows!", drop_antisym=True)
    abls["only_1_6_20"] = solve_ablation(lambda a, b: a in {"1","6","20"} and b in {"1","6","20"}, "ONLY {1, 6, 20}^2 (6 blocks)")
    abls["only_1_20"] = solve_ablation(lambda a, b: a in {"1","20"} and b in {"1","20"}, "ONLY {1, 20}^2 (3 blocks)")
    abls["only_1_6_20_64"] = solve_ablation(lambda a, b: a in {"1","6","20","64"} and b in {"1","6","20","64"}, "ONLY {1, 6, 20, 64}^2 (10 blocks)")
    abls["drop_20_20_only"] = solve_ablation(lambda a, b: not (a == "20" and b == "20"), "DROP ONLY (20, 20) (45 blocks)")
    abls["drop_all_20"] = solve_ablation(lambda a, b: (a != "20" and b != "20"), "DROP ALL blocks containing 20 (36 blocks)")
    abls["only_11_and_2020"] = solve_ablation(lambda a, b: (a,b) in {("1","1"), ("20","20")}, "ONLY (1,1) + (20,20) (2 blocks)")
    abls["only_11_120_620_2020"] = solve_ablation(lambda a, b: (a,b) in {("1","1"), ("1","20"), ("6","20"), ("20","20")}, "ONLY (1,1),(1,20),(6,20),(20,20)")
    abls["only_1_6_20_60_64"] = solve_ablation(lambda a, b: a in {"1","6","20","60","64"} and b in {"1","6","20","60","64"}, "ONLY {1, 6, 20, 60, 64}^2 (15 blocks)")
    abls["only_1_20_60_64"] = solve_ablation(lambda a, b: a in {"1","20","60","64"} and b in {"1","20","60","64"}, "ONLY {1, 20, 60, 64}^2 (10 blocks)")
    abls["only_low_dim_le_30"] = solve_ablation(lambda a, b: a in {"1","6","15a","15b","20","24","30"} and b in {"1","6","15a","15b","20","24","30"}, "DROP 60, 64, 81 (only dim <= 30)")
    abls["only_D_Iplus_no_E"] = solve_ablation(lambda a, b: True, "ONLY D,I+ (check: drop E+/E-/I-?)", drop_antisym=True)
    # Also test: ONLY 1-copy Lovasz + (20,20) block (adding Las_1(G_27^2) = 81 blocks {1,6,20}^2 D-only!)
    return {"n2_top_blocks": n2_top, "z20_sector_trace": sec_tr, "z20_schmidt_top8": [round(float(x), 4) for x in svals[:8]], "ablations": {k: round(float(v), 6) for k, v in abls.items()}}


def main():
    N, A, R = build_g27()
    sigs, orb_sizes, orb_mat, classes, B1 = build_wedderburn_v2(N, A, R)
    out1 = solve_n1_and_ablate(sigs, classes, B1)
    out2 = solve_n2_and_ablate(sigs, classes, B1)
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage35_chiral_flux_sos_exact/phase2_track2/wp22_g27_dual_anatomy_out.json"
    with open(out_path, "w") as f:
        json.dump({"n1": out1, "n2": out2}, f, indent=2)
    print(f"\nSaved exact G_27 dual anatomy to {out_path}", flush=True)


if __name__ == "__main__":
    main()
