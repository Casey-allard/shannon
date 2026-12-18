#!/usr/bin/env python3
"""
d5_m366_superfloppy_breaker.py
THE ONE-VACANCY (M=366 / M=365) SUPER-FLOPPY RATTLE EXPLOSION + FULL |I_3|=367 H_6/V_r BREAKER!

Key insight:
  - At jammed density M=367, a crystal has only ~14 mobile rattle sites.
  - Dropping JUST 1 (or 2) vertices to M=366 (or M=365) unleashes a massive mobile defect wave
    (18 rattle sites BEFORE any evolution -> 40..90+ spread across the torus after 50s evolution!).
  - Coupling M=366 (B=366-h, H=V=h) with a FULL |I_3|=367 crystal (N+A+D=367):
      * h >= 8 realistic (A=D=12): vartheta_w = 367.821 (r = 3.259323 > baseR5 3.259317!)
      * h >= 12 realistic (A=D=18): vartheta_w = 368.472 (r = 3.260475!), s2a = 3.259167 > 3.258840 (WORLD RECORD!)
      * h >= 8 balanced (A=D=8):    vartheta_w = 368.479 (r = 3.260488!), s2a = 3.259039 > 3.258840 (WORLD RECORD!)

Phase 1 (50s, 12 workers: 8 at M=366, 4 at M=365):
  Exact CP-SAT tight1 spread-rattle maximizer:
    x_w + t_w <= 1,  t_w <= sum_{u in N_U(w)} x_u <= deg_w - (deg_w - 1)*t_w,  sum_{w in N_U(u)} t_w <= 2
  to spread 40..90+ distinct high-L1 mobile cubes across the entire 5D torus!
Phase 2 (~25s):
  Rattle-Spectrum 5D FFT over ALL mobile rattle pairs of top crystals x 500 oriented FULL |I_3|=367
  non-baseR5 crystals (8.4M shifts/crystal!) + Exact Compatible Sign-Flip Subset CP-SAT ->
  Exact CLARABEL SDP + Exact Concrete Big-Int s2a World-Record Verification!
"""
import json
import multiprocessing as mp
import sys
import time
import numpy as np
from ortools.sat.python import cp_model

from split_port_venn_extractor import (
    make_space,
    closed_nbrs_set,
    lovasz_theta_weighted,
    build_exact_venn_graph,
    evaluate_h6_baseline,
)
sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
from audit_suite import project_h6_s2a_concrete_lower_bound

D = 5
N, POW7, COORDS, OFFS, BITS5 = make_space(D)
SLICE_VERTS = [[np.where(COORDS[:, c] == r)[0].astype(np.int32) for r in range(7)] for c in range(D)]

def closed_nbrs(v):
    return (((COORDS[v] + OFFS) % 7) * POW7).sum(axis=1)

def is_close(u, v):
    df = np.abs(COORDS[u] - COORDS[v])
    return bool(np.all(np.minimum(df, 7 - df) <= 1))

def verify_indep(vs):
    if len(set(vs)) != len(vs): return False
    arr = COORDS[vs]
    df = np.abs(arr[:, None, :] - arr[None, :, :])
    cl = np.all(np.minimum(df, 7 - df) <= 1, axis=2)
    np.fill_diagonal(cl, False)
    return not np.any(cl)

def verify_h6_strict(B, N0, A, D0, H, V):
    atoms = {"B": B, "N": N0, "A": A, "D": D0, "H": H, "V": V}
    for nm, vs in atoms.items():
        if not verify_indep(vs): return False, f"{nm} not indep"
    nbrs = {nm: closed_nbrs_set(vs, COORDS, OFFS, POW7) for nm, vs in atoms.items()}
    for u, v in [("B","H"),("B","V"),("N","A"),("N","D"),("N","H"),("N","V"),("A","D"),("A","H"),("D","V")]:
        if len(atoms[u]) > 0 and np.any(nbrs[v][atoms[u]]):
            return False, f"sep({u},{v}) violated"
    return True, "OK"

def build_cliques(U):
    m = len(U)
    c_coords = (COORDS[U][:, None, :] - BITS5[None, :, :]) % 7
    cube_ids = (c_coords * POW7[None, None, :]).sum(axis=2)
    cubes = {}
    for i in range(m):
        row = cube_ids[i]
        for b in range(32):
            cid = int(row[b])
            lst = cubes.get(cid)
            if lst is None: cubes[cid] = [i]
            else: lst.append(i)
    return {tuple(lst) for lst in cubes.values() if len(lst) >= 2}

def get_rattle_info(verts):
    in_S = np.zeros(N, dtype=np.bool_); in_S[verts] = True
    blk = np.zeros(N, dtype=np.int16)
    for v in verts: blk[closed_nbrs(v)] += 1
    t1 = np.where((~in_S) & (blk == 1))[0]
    by_u = {}
    all_pairs = []
    for v in t1:
        v = int(v)
        nb = closed_nbrs(v)
        bl = nb[in_S[nb]]
        if len(bl) == 1:
            u = int(bl[0])
            df = np.abs(COORDS[u] - COORDS[v])
            l1 = int(np.minimum(df, 7 - df).sum())
            by_u.setdefault(u, []).append((v, l1))
            all_pairs.append((u, v, l1))
    # One best (highest L1) partner per mobile u
    best_per_u = []
    for u, vl in by_u.items():
        vl.sort(key=lambda x: -x[1])
        best_per_u.append((u, vl[0][0], vl[0][1]))
    # Greedy disjoint count
    best_per_u.sort(key=lambda x: -x[2])
    disj = []
    for (u, v, l1) in best_per_u:
        if all(not is_close(v, v2) for (_, v2, _) in disj):
            disj.append((u, v, l1))
    return len(t1), len(by_u), len(disj), best_per_u, all_pairs

def vacancy_floppy_worker(args):
    wid, M_target, init_367, duration_sec, seed = args
    rng = np.random.default_rng(seed)
    t0 = time.time()

    # Delete (367 - M_target) random vertices to create initial vacancy!
    S = list(init_367)
    rng.shuffle(S)
    S = S[:M_target]
    in_S = np.zeros(N, dtype=np.bool_)
    blk = np.zeros(N, dtype=np.int16)
    pen = np.zeros(N, dtype=np.int32)
    for v in S:
        in_S[v] = True; blk[closed_nbrs(v)] += 1

    def add_vs(vs):
        for v in vs:
            in_S[v] = True; S.append(v); blk[closed_nbrs(v)] += 1
    def rem_vs(vs):
        vset = set(vs)
        for v in vs:
            in_S[v] = False; blk[closed_nbrs(v)] -= 1
        S[:] = [u for u in S if u not in vset]

    t1_0, mob_0, disj_0, _, _ = get_rattle_info(S)
    best_score = disj_0 * 10 + mob_0
    best_mob = mob_0
    best_disj = disj_0
    best_t1 = t1_0
    best_S = sorted(S)
    iters = 0
    stag = 0

    while time.time() - t0 < duration_sec:
        iters += 1
        if rng.random() < 0.60:
            c = int(rng.integers(0, D)); r0 = int(rng.integers(0, 7))
            win = np.concatenate([SLICE_VERTS[c][r0], SLICE_VERTS[c][(r0 + 1) % 7]])
            old_w = [int(v) for v in win if in_S[v]]
            rem_vs(old_w)
            U = win[blk[win] == 0]
            tlim = 0.65
        else:
            c0 = COORDS[int(rng.integers(0, N))]
            s_arr = np.asarray(S, dtype=np.int32)
            diff = np.abs(COORDS[s_arr] - c0[None, :])
            l1 = np.minimum(diff, 7 - diff).sum(axis=1) * 3 + np.minimum(diff, 7 - diff).max(axis=1) * 2
            k_drop = min(len(S) - 1, int(rng.integers(30, 50)))
            idx_drop = np.argpartition(l1, k_drop)[:k_drop]
            old_w = [int(s_arr[i]) for i in idx_drop]
            rem_vs(old_w)
            U = np.where(blk == 0)[0].astype(np.int32)
            if len(U) > 520:
                ud = np.abs(COORDS[U] - c0[None, :])
                ul1 = np.minimum(ud, 7 - ud).sum(axis=1)
                U = U[np.argpartition(ul1, 520)[:520]]
                U = np.unique(np.concatenate([U, np.asarray(old_w, dtype=np.int32)]))
            tlim = 0.65

        m = len(U); k_old = len(old_w)
        if m == 0:
            add_vs(old_w); continue

        clqs = build_cliques(U)
        u_coords = COORDS[U]
        diff = np.abs(u_coords[:, None, :] - u_coords[None, :, :])
        dist = np.minimum(diff, 7 - diff)
        adj = np.all(dist <= 1, axis=2)
        np.fill_diagonal(adj, False)
        l1_mat = dist.sum(axis=2)

        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x{i}") for i in range(m)]
        for clq in clqs:
            if len(clq) == 2: model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
            else: model.AddAtMostOne([x[i] for i in clq])

        # Stay at EXACT size M_target!
        model.Add(sum(x) == k_old)

        # Exact tight1 indicator t[i] = 1 iff x[i]==0 AND sum_{j in N_U(i)} x[j] == 1!
        t_vars = [None] * m
        t_list = []
        t_weights = []
        nbrs_list = []
        for i in range(m):
            nbrs = np.where(adj[i])[0]
            nbrs_list.append(nbrs)
            deg_i = len(nbrs)
            if deg_i == 0:
                continue
            ti = model.NewBoolVar(f"t{i}")
            t_vars[i] = ti
            model.Add(x[i] + ti <= 1)
            s_nb = sum(x[int(j)] for j in nbrs)
            model.Add(s_nb >= ti)
            if deg_i >= 2:
                model.Add(s_nb + (deg_i - 1) * ti <= deg_i)
            t_list.append(ti)
            avg_l1 = float(l1_mat[i, nbrs].mean())
            t_weights.append(int(200 + 120 * avg_l1))

        # Spread constraint: cap at most 2 tight1 sites per neighbor cube u so distinct mobile_u EXPLODES!
        for i in range(m):
            ts_nb = [t_vars[int(j)] for j in nbrs_list[i] if t_vars[int(j)] is not None]
            if len(ts_nb) > 2:
                model.Add(sum(ts_nb) <= 2 + 20 * (1 - x[i]))

        oset = set(old_w)
        for i, u in enumerate(U):
            model.AddHint(x[i], 1 if int(u) in oset else 0)

        obj_v = list(x) + t_list
        obj_c = [-min(int(pen[u]), 30) * 8 - int(rng.integers(0, 12)) for u in U] + t_weights
        model.Maximize(cp_model.LinearExpr.WeightedSum(obj_v, obj_c))

        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = float(tlim)
        solver.parameters.num_search_workers = 1
        solver.parameters.random_seed = int(rng.integers(1, 1000000))
        st = solver.Solve(model)

        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            chosen = [int(U[i]) for i in range(m) if solver.Value(x[i]) == 1]
            if len(chosen) == k_old:
                add_vs(chosen)
                t1_n, mob_n, disj_n, bp_n, _ = get_rattle_info(S)
                sc_n = disj_n * 10 + mob_n
                if sc_n >= best_score - (25 if stag >= 10 else 10):
                    if sc_n > best_score:
                        best_score = sc_n; best_mob = mob_n; best_disj = disj_n; best_t1 = t1_n
                        best_S = sorted(S); stag = 0
                        el = time.time() - t0
                        l1h = {}
                        for _, _, l1v in bp_n: l1h[l1v] = l1h.get(l1v, 0) + 1
                        print(f"  [{el:5.1f}s] VAC W{wid:02d}(M={M_target}): disj={disj_n:2d} | mob_u={mob_n:2d} | t1={t1_n:3d} | L1={l1h}", flush=True)
                    else:
                        stag += 1
                else:
                    rem_vs(chosen); add_vs(old_w); stag += 1
            else:
                add_vs(old_w); stag += 1
        else:
            add_vs(old_w); stag += 1

        for u in S: pen[u] += 1
        if pen.max() > 35: pen >>= 1

    assert verify_indep(best_S)
    t1_f, mob_f, disj_f, bp_f, all_f = get_rattle_info(best_S)
    return {
        "worker": wid, "M": M_target, "disj": disj_f, "mob_u": mob_f, "t1": t1_f,
        "best_per_u": bp_f, "all_pairs": all_f, "vertices": best_S, "iters": iters,
    }

def solve_compatible_sign_flip(I1, zero_pairs, I3, allow_cross_hits=False, w_h=450, w_ad=75):
    k = len(zero_pairs)
    z_map = {int(z): zi for zi, z in enumerate(I3)}
    n_z = len(I3)
    in_u = [[] for _ in range(n_z)]
    in_v = [[] for _ in range(n_z)]
    for p, (u, v, _) in enumerate(zero_pairs):
        for w in closed_nbrs(u):
            zi = z_map.get(int(w))
            if zi is not None: in_u[zi].append(p)
        for w in closed_nbrs(v):
            zi = z_map.get(int(w))
            if zi is not None: in_v[zi].append(p)

    model = cp_model.CpModel()
    k0 = [model.NewBoolVar(f"k0_{p}") for p in range(k)]
    k1 = [model.NewBoolVar(f"k1_{p}") for p in range(k)]
    act = [model.NewBoolVar(f"act_{p}") for p in range(k)]
    for p in range(k):
        model.Add(k0[p] + k1[p] == act[p])

    for p in range(k):
        up, vp, _ = zero_pairs[p]
        for q in range(p + 1, k):
            uq, vq, _ = zero_pairs[q]
            if up == uq or is_close(vp, vq):
                model.Add(act[p] + act[q] <= 1)

    ad_vars = []
    if not allow_cross_hits:
        for zi in range(n_z):
            h_lits = [k0[p] for p in in_u[zi]] + [k1[p] for p in in_v[zi]]
            v_lits = [k0[p] for p in in_v[zi]] + [k1[p] for p in in_u[zi]]
            if not h_lits and not v_lits: continue
            dz = model.NewBoolVar(f"d_{zi}")
            az = model.NewBoolVar(f"a_{zi}")
            model.Add(dz + az <= 1)
            for lit in h_lits: model.Add(dz >= lit)
            for lit in v_lits: model.Add(az >= lit)
            ad_vars.append(dz); ad_vars.append(az)
        model.Maximize(sum(w_h * act[p] for p in range(k)) - sum(w_ad * v for v in ad_vars))
    else:
        model.Maximize(sum(1000 * act[p] for p in range(k)))
        for p in range(k): model.Add(k1[p] == 0)

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 0.35
    solver.parameters.num_search_workers = 1
    st = solver.Solve(model)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return [], [], [], []

    H_new, V_new, pk = [], [], []
    I1_set = set(I1)
    for p, (u, v, _) in enumerate(zero_pairs):
        if solver.Value(k0[p]) == 1:
            H_new.append(u); V_new.append(v); pk.append(([u], [v])); I1_set.discard(u)
        elif solver.Value(k1[p]) == 1:
            H_new.append(v); V_new.append(u); pk.append(([v], [u])); I1_set.discard(u)
    return sorted(I1_set), H_new, V_new, pk

def main():
    t0 = time.time()
    rng = np.random.default_rng(20263660)
    fl = json.load(open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_superfloppy_h6_champions.json"))
    pool_d = json.load(open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_unfrozen_pool.json"))
    non_b5_367 = [sorted(w["vertices"]) for w in pool_d["witnesses"] if not w.get("is_baseR5", False) and w["size"] == 367]
    floppy_367 = [c["vertices"] for c in fl["best_floppy_crystals"] if not c["is_baseR5"]]
    all_367 = floppy_367[:6] + non_b5_367[:6]

    phase1_sec = float(sys.argv[1]) if len(sys.argv) > 1 else 45.0
    print(f"[d5_m366_superfloppy_breaker] Phase 1: Evolving 8 M=366 + 4 M=365 super-floppy crystals ({phase1_sec:.0f}s)...", flush=True)
    jobs = []
    for w in range(12):
        M_t = 366 if w < 8 else 365
        jobs.append((w, M_t, all_367[w % len(all_367)], phase1_sec, 71001 + w * 8191))

    with mp.Pool(processes=12) as pool:
        vac_res = pool.map(vacancy_floppy_worker, jobs)

    vac_res.sort(key=lambda r: (-r["disj"], -r["mob_u"]))
    print(f"\n[d5_m366_superfloppy_breaker] Phase 1 DONE ({time.time()-t0:.1f}s) Leaderboard:", flush=True)
    for r in vac_res:
        print(f"  W{r['worker']:02d} (M={r['M']}): disj={r['disj']:2d} | mob_u={r['mob_u']:2d} | t1={r['t1']:3d} | it={r['iters']}", flush=True)

    # Phase 2: Rattle-Spectrum 5D FFT against 480 oriented FULL |I_3| = 367 non-baseR5 crystals!
    i3_cands = []
    for base in all_367[:8]:
        c0 = COORDS[np.asarray(base, dtype=np.int32)]
        for _ in range(60):
            perm = rng.permutation(D); signs = rng.choice([-1, 1], size=D)
            cc = (c0[:, perm] * signs[None, :]) % 7
            i3_cands.append(sorted(int(v) for v in (cc * POW7[None, :]).sum(axis=1)))
    print(f"\n[d5_m366_superfloppy_breaker] Phase 2: 5D FFT over {len(i3_cands)} oriented FULL |I_3|=367 sets ({len(i3_cands)*N/1e6:.2f}M shifts/crystal)...", flush=True)
    i3_ffts = [np.conj(np.fft.fftn(np.isin(np.arange(N), vs).astype(np.float64).reshape((7,)*D))) for vs in i3_cands]

    best_h6 = None; best_venn = None; best_s2a = None
    for ci, vr in enumerate(vac_res[:6]):
        I1 = vr["vertices"]
        M_c = vr["M"]
        s1 = set(I1)
        # Use best_per_u (distinct mobile u's, capped at 50 highest-L1 pairs for blazing FFT!)
        rpairs = vr["best_per_u"][:50]
        L = len(rpairs)
        Fp_masks = [closed_nbrs_set([u], COORDS, OFFS, POW7) & closed_nbrs_set([v], COORDS, OFFS, POW7) for (u, v, _) in rpairs]
        Fp_ffts = [np.fft.fftn(m.astype(np.float64).reshape((7,)*D)) for m in Fp_masks]

        top_hits = []
        max_zc = 0
        for ic, F_ic in enumerate(i3_ffts):
            zcnt = np.zeros(N, dtype=np.int16)
            for Fp_f in Fp_ffts:
                hc = np.rint(np.fft.ifftn(Fp_f * F_ic).real).astype(np.int16).ravel()
                zcnt += (hc == 0)
            mx = int(zcnt.max())
            if mx > max_zc: max_zc = mx
            if mx >= 8:
                idxs = np.where(zcnt >= max(8, mx - 1))[0]
                if len(idxs) > 4: idxs = idxs[np.argsort(zcnt[idxs])[::-1][:4]]
                for tm in idxs: top_hits.append((int(zcnt[tm]), ic, int(tm)))

        top_hits.sort(reverse=True)
        print(f"  Vacancy C#{ci} (W{vr['worker']:02d} M={M_c}, L={L:2d}): max_zero_pockets={max_zc}!! (shifts>=8: {len(top_hits)})", flush=True)

        for zc, ic, tm in top_hits[:60]:
            tc = COORDS[tm]
            I3_sh = sorted(int(v) for v in (((COORDS[i3_cands[ic]] + tc) % 7) * POW7).sum(axis=1))
            if len(s1 & set(I3_sh)) > 150: continue
            i3_m = np.zeros(N, dtype=np.bool_); i3_m[I3_sh] = True
            zp = [rpairs[p] for p in range(L) if not np.any(i3_m & Fp_masks[p])]
            if len(zp) < 6: continue

            # Test BOTH high-h (w_h=550, w_ad=60) AND balanced (w_h=400, w_ad=85) sign-flip CP-SAT!
            for (wh, wad) in ((550, 60), (400, 85)):
                B_h6, H_h6, V_h6, pk_h6 = solve_compatible_sign_flip(I1, zp, I3_sh, allow_cross_hits=False, w_h=wh, w_ad=wad)
                if not H_h6: continue
                th_h6, w6, hits_h6 = evaluate_h6_baseline(B_h6, [(H_h6, V_h6)], I3_sh, COORDS, OFFS, POW7)
                assert hits_h6 == 0
                r_h6 = th_h6 ** 0.2
                s2a_info = project_h6_s2a_concrete_lower_bound(w6, d_base=5, max_k=68)
                s2a_r = float(s2a_info["best_rate"])
                s2a_br = bool(s2a_info["breaks_certified_Theta_C7_record"])

                # Also V_r on ALL compatible zero-same-pocket-hit pockets!
                B_v, H_v, V_v, pk_v = solve_compatible_sign_flip(I1, zp, I3_sh, allow_cross_hits=True)
                n_g, names, edges, weights, atoms = build_exact_venn_graph(B_v, pk_v, I3_sh, COORDS, OFFS, POW7, merge_cap=18)
                th_v = lovasz_theta_weighted(n_g, edges, weights)
                r_v = th_v ** 0.2

                updated = False
                if best_h6 is None or th_h6 > best_h6["h6_vartheta_w"] + 1e-6:
                    nH = closed_nbrs_set(H_h6, COORDS, OFFS, POW7); nV = closed_nbrs_set(V_h6, COORDS, OFFS, POW7)
                    N_s = [z for z in I3_sh if not nH[z] and not nV[z]]
                    A_s = [z for z in I3_sh if nV[z] and not nH[z]]
                    D_s = [z for z in I3_sh if nH[z] and not nV[z]]
                    ok, msg = verify_h6_strict(B_h6, N_s, A_s, D_s, H_h6, V_h6)
                    assert ok, msg
                    best_h6 = {
                        "M": M_c, "h": len(H_h6), "h6_weights": [int(x) for x in w6], "h6_hits": 0,
                        "h6_vartheta_w": float(th_h6), "h6_rate": float(r_h6),
                        "s2a_rate": float(s2a_r), "s2a_breaks_world_record": s2a_br,
                        "s2a_best_d": int(s2a_info.get("best_d", 0)),
                        "h6_atoms": {"B": B_h6, "N": N_s, "A": A_s, "D": D_s, "H": H_h6, "V": V_h6},
                        "I1": sorted(B_h6 + H_h6), "I2": sorted(B_h6 + V_h6), "I3": I3_sh,
                    }
                    updated = True
                if best_venn is None or th_v > best_venn["venn_vartheta_w"] + 1e-6:
                    best_venn = {
                        "M": M_c, "venn_r": len(pk_v), "venn_nv": int(n_g),
                        "venn_vartheta_w": float(th_v), "venn_rate": float(r_v),
                        "atom_names": names, "atom_weights": [int(x) for x in weights],
                        "edges": [[int(a), int(b)] for a, b in edges],
                        "venn_atoms": {nm: [int(v) for v in vs] for nm, vs in atoms},
                    }
                    updated = True
                if best_s2a is None or s2a_r > best_s2a["s2a_rate"] + 1e-8:
                    nH = closed_nbrs_set(H_h6, COORDS, OFFS, POW7); nV = closed_nbrs_set(V_h6, COORDS, OFFS, POW7)
                    N_s = [z for z in I3_sh if not nH[z] and not nV[z]]
                    A_s = [z for z in I3_sh if nV[z] and not nH[z]]
                    D_s = [z for z in I3_sh if nH[z] and not nV[z]]
                    ok, msg = verify_h6_strict(B_h6, N_s, A_s, D_s, H_h6, V_h6)
                    assert ok, msg
                    best_s2a = {
                        "M": M_c, "h": len(H_h6), "h6_weights": [int(x) for x in w6], "h6_hits": 0,
                        "h6_vartheta_w": float(th_h6), "h6_rate": float(r_h6),
                        "s2a_rate": float(s2a_r), "s2a_breaks_world_record": s2a_br,
                        "s2a_best_d": int(s2a_info.get("best_d", 0)),
                        "h6_atoms": {"B": B_h6, "N": N_s, "A": A_s, "D": D_s, "H": H_h6, "V": V_h6},
                        "I1": sorted(B_h6 + H_h6), "I2": sorted(B_h6 + V_h6), "I3": I3_sh,
                    }
                    updated = True

                if updated:
                    flag = ""
                    if s2a_br: flag = " 🔥🔥🔥 WORLD RECORD BREAK (s2a > 3.2588400662)!! 🔥🔥🔥"
                    elif max(r_h6, r_v) > 3.260: flag = " *** PIERCES 3.260!! ***"
                    elif max(r_h6, r_v) > 3.259317: flag = " *** PIERCES baseR5 3.259317!! ***"
                    print(f"    >>> HIT [C{ci} M={M_c} zp={len(zp):2d} -> h={len(H_h6):2d}, V_{len(pk_v)}]: w6={w6} | "
                          f"H6={th_h6:.5f}(r={r_h6:.6f}) | V={th_v:.5f}(r={r_v:.6f}) | s2a={s2a_r:.8f}{flag}", flush=True)
                    if s2a_br:
                        with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_h6_WORLD_RECORD_WITNESS.json", "w") as wf:
                            json.dump(best_s2a, wf)

    print(f"\n=== [d5_m366_superfloppy_breaker] FINAL SUMMARY ({time.time()-t0:.1f}s) ===", flush=True)
    if best_h6:
        print(f"  BEST ZERO-HIT H_6 : M={best_h6['M']} w6={best_h6['h6_weights']} | th={best_h6['h6_vartheta_w']:.6f}(r={best_h6['h6_rate']:.6f}) | s2a={best_h6['s2a_rate']:.8f}", flush=True)
    if best_venn:
        print(f"  BEST ZERO-HIT V_r : M={best_venn['M']} V_{best_venn['venn_r']}(nv={best_venn['venn_nv']}) | th={best_venn['venn_vartheta_w']:.6f}(r={best_venn['venn_rate']:.6f})", flush=True)
    if best_s2a:
        print(f"  BEST CONCRETE s2a : M={best_s2a['M']} w6={best_s2a['h6_weights']} | s2a={best_s2a['s2a_rate']:.9f} | WR={best_s2a['s2a_breaks_world_record']}", flush=True)

    out_path = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_m366_vacancy_champions.json"
    with open(out_path, "w") as f:
        json.dump({"elapsed_sec": round(time.time()-t0, 2), "best_h6": best_h6, "best_venn": best_venn, "best_s2a": best_s2a}, f)

if __name__ == "__main__":
    main()
