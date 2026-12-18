#!/usr/bin/env python3
"""
rattle_all14_fft_harvest.py
Fixes the pre-filtering bottleneck of Phase 2: scans ALL mobile tight1 rattle pairs (up to 14+ per crystal!)
via 5D FFT BEFORE imposing v_i-compatibility, then solves exact 1ms CP-SAT choosing BOTH:
  - which zero-hit rattle pairs are mutually non-conflicting (v_i not close to v_j, u_i != u_j), AND
  - their exact orientation sigma_p in {0, 1} (H vs V) with ZERO cross-pocket hits!
Also evaluates Multi-Pocket Split-Port Venn V_r on the max compatible zero-same-pocket-hit subset!
"""
import json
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

def closed_nbrs(v):
    return (((COORDS[v] + OFFS) % 7) * POW7).sum(axis=1)

def is_close(u, v):
    df = np.abs(COORDS[u] - COORDS[v])
    return bool(np.all(np.minimum(df, 7 - df) <= 1))

def verify_h6_strict(B, N0, A, D0, H, V):
    atoms = {"B": B, "N": N0, "A": A, "D": D0, "H": H, "V": V}
    for nm, vs in atoms.items():
        if len(set(vs)) != len(vs):
            return False, f"{nm} dup"
        arr = COORDS[vs]
        if len(arr) > 1:
            df = np.abs(arr[:, None, :] - arr[None, :, :])
            cl = np.all(np.minimum(df, 7 - df) <= 1, axis=2)
            np.fill_diagonal(cl, False)
            if np.any(cl):
                return False, f"{nm} conflict"
    nbrs = {nm: closed_nbrs_set(vs, COORDS, OFFS, POW7) for nm, vs in atoms.items()}
    for u, v in [("B","H"),("B","V"),("N","A"),("N","D"),("N","H"),("N","V"),("A","D"),("A","H"),("D","V")]:
        if len(atoms[u]) > 0 and np.any(nbrs[v][atoms[u]]):
            return False, f"sep({u},{v}) violated"
    return True, "OK"

def get_all_rattle_pairs(verts):
    in_S = np.zeros(N, dtype=np.bool_); in_S[verts] = True
    blk = np.zeros(N, dtype=np.int16)
    for v in verts: blk[closed_nbrs(v)] += 1
    t1 = np.where((~in_S) & (blk == 1))[0]
    pairs = []
    for v in t1:
        v = int(v)
        nb = closed_nbrs(v)
        bl = nb[in_S[nb]]
        if len(bl) == 1:
            u = int(bl[0])
            df = np.abs(COORDS[u] - COORDS[v])
            l1 = int(np.minimum(df, 7 - df).sum())
            pairs.append((u, v, l1))
    return pairs

def solve_compatible_sign_flip(I1, zero_pairs, I3, allow_cross_hits=False):
    """
    Exact CP-SAT choosing a mutually compatible subset of zero_pairs (u_p != u_q, v_p not close to v_q)
    AND orientation sigma_p in {0, 1} (for H_6: zero cross-pocket hits; for V_r: allow_cross_hits=True!).
    """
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

    # Pairwise compatibility among active rattle pairs:
    # Cannot pick both p and q if u_p == u_q OR v_p conflicts with v_q!
    # (Note: u_p never conflicts with v_q for u_p != u_q because v_q's unique blocker in I1 is u_q!)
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
            if not h_lits and not v_lits:
                continue
            dz = model.NewBoolVar(f"d_{zi}")
            az = model.NewBoolVar(f"a_{zi}")
            model.Add(dz + az <= 1)
            for lit in h_lits: model.Add(dz >= lit)
            for lit in v_lits: model.Add(az >= lit)
            ad_vars.append(dz); ad_vars.append(az)
        model.Maximize(sum(450 * act[p] for p in range(k)) - sum(70 * v for v in ad_vars))
    else:
        # For V_r: just maximize number of mutually compatible zero-same-pocket-hit pockets!
        model.Maximize(sum(1000 * act[p] for p in range(k)))
        for p in range(k):
            model.Add(k1[p] == 0)

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 0.20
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
    rng = np.random.default_rng(20267777)
    fl = json.load(open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_superfloppy_h6_champions.json"))
    pool_d = json.load(open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_unfrozen_pool.json"))
    non_b5_pool = [sorted(w["vertices"]) for w in pool_d["witnesses"] if not w.get("is_baseR5", False) and w["size"] == 367]
    crystals = [c for c in fl["best_floppy_crystals"] if not c["is_baseR5"]]

    # Build 600 oriented M=367 non-baseR5 I_3 candidates!
    all_367 = [c["vertices"] for c in crystals] + non_b5_pool
    i3_cands = []
    for base in all_367:
        c0 = COORDS[np.asarray(base, dtype=np.int32)]
        for _ in range(50):
            perm = rng.permutation(D); signs = rng.choice([-1, 1], size=D)
            cc = (c0[:, perm] * signs[None, :]) % 7
            i3_cands.append(sorted(int(v) for v in (cc * POW7[None, :]).sum(axis=1)))
    print(f"[rattle_all14_fft_harvest] Precomputing 5D FFT for {len(i3_cands)} oriented I_3 sets ({len(i3_cands)*N/1e6:.2f}M shifts/crystal)...", flush=True)
    i3_ffts = [np.conj(np.fft.fftn(np.isin(np.arange(N), vs).astype(np.float64).reshape((7,)*D))) for vs in i3_cands]

    best_h6 = None
    best_venn = None
    best_s2a = None

    for ci, cr in enumerate(crystals):
        I1 = cr["vertices"]
        s1 = set(I1)
        all_rp = get_all_rattle_pairs(I1)
        L = len(all_rp)
        # Precompute F_p FFT for ALL L rattle pairs!
        Fp_masks = [closed_nbrs_set([u], COORDS, OFFS, POW7) & closed_nbrs_set([v], COORDS, OFFS, POW7) for (u, v, _) in all_rp]
        Fp_ffts = [np.fft.fftn(m.astype(np.float64).reshape((7,)*D)) for m in Fp_masks]

        top_hits = []
        max_zc = 0
        for ic, F_ic in enumerate(i3_ffts):
            zcnt = np.zeros(N, dtype=np.int16)
            for Fp_f in Fp_ffts:
                hc = np.rint(np.fft.ifftn(Fp_f * F_ic).real).astype(np.int16).ravel()
                zcnt += (hc == 0)
            mx = int(zcnt.max())
            if mx > max_zc:
                max_zc = mx
            if mx >= 5:
                idxs = np.where(zcnt >= max(5, mx - 1))[0]
                if len(idxs) > 4:
                    idxs = idxs[np.argsort(zcnt[idxs])[::-1][:4]]
                for tm in idxs:
                    top_hits.append((int(zcnt[tm]), ic, int(tm)))

        top_hits.sort(reverse=True)
        print(f"  Crystal #{ci} (W{cr['worker']:02d}, ALL L={L:2d} rattle pairs): max_zero_pockets={max_zc}, hits>=5: {len(top_hits)}", flush=True)

        for zc, ic, tm in top_hits[:50]:
            tc = COORDS[tm]
            I3_sh = sorted(int(v) for v in (((COORDS[i3_cands[ic]] + tc) % 7) * POW7).sum(axis=1))
            if len(s1 & set(I3_sh)) > 150:
                continue
            i3_m = np.zeros(N, dtype=np.bool_); i3_m[I3_sh] = True
            zp = [all_rp[p] for p in range(L) if not np.any(i3_m & Fp_masks[p])]
            if len(zp) < 4:
                continue

            # 1. Exact ZERO-HIT H_6 (compatible subset + optimal sign flips!)
            B_h6, H_h6, V_h6, pk_h6 = solve_compatible_sign_flip(I1, zp, I3_sh, allow_cross_hits=False)
            if H_h6:
                th_h6, w6, hits_h6 = evaluate_h6_baseline(B_h6, [(H_h6, V_h6)], I3_sh, COORDS, OFFS, POW7)
                assert hits_h6 == 0
                r_h6 = th_h6 ** 0.2
                s2a_info = project_h6_s2a_concrete_lower_bound(w6, d_base=5, max_k=68)
                s2a_r = float(s2a_info["best_rate"])
                s2a_br = bool(s2a_info["breaks_certified_Theta_C7_record"])

                # 2. Exact Multi-Pocket V_r on ALL compatible zero-same-pocket-hit pockets!
                B_v, H_v, V_v, pk_v = solve_compatible_sign_flip(I1, zp, I3_sh, allow_cross_hits=True)
                n_g, names, edges, weights, atoms = build_exact_venn_graph(B_v, pk_v, I3_sh, COORDS, OFFS, POW7, merge_cap=16)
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
                        "h": len(H_h6), "h6_weights": [int(x) for x in w6], "h6_hits": 0,
                        "h6_vartheta_w": float(th_h6), "h6_rate": float(r_h6),
                        "s2a_rate": float(s2a_r), "s2a_breaks_world_record": s2a_br,
                        "s2a_best_d": int(s2a_info.get("best_d", 0)),
                        "h6_atoms": {"B": B_h6, "N": N_s, "A": A_s, "D": D_s, "H": H_h6, "V": V_h6},
                        "I1": sorted(B_h6 + H_h6), "I2": sorted(B_h6 + V_h6), "I3": I3_sh,
                    }
                    updated = True
                if best_venn is None or th_v > best_venn["venn_vartheta_w"] + 1e-6:
                    best_venn = {
                        "venn_r": len(pk_v), "venn_nv": int(n_g),
                        "venn_vartheta_w": float(th_v), "venn_rate": float(r_v),
                        "atom_names": names, "atom_weights": [int(x) for x in weights],
                        "edges": [[int(a), int(b)] for a, b in edges],
                        "venn_atoms": {nm: [int(v) for v in vs] for nm, vs in atoms},
                    }
                    updated = True
                if best_s2a is None or s2a_r > best_s2a["s2a_rate"] + 1e-8:
                    best_s2a = dict(best_h6) if best_h6 and best_h6["s2a_rate"] == s2a_r else {
                        "h": len(H_h6), "h6_weights": [int(x) for x in w6], "s2a_rate": float(s2a_r),
                        "s2a_breaks_world_record": s2a_br, "h6_vartheta_w": float(th_h6), "h6_rate": float(r_h6),
                    }
                    updated = True

                if updated:
                    flag = " 🔥🔥🔥 WORLD RECORD!! 🔥🔥🔥" if s2a_br else (" *** > baseR5!! ***" if max(r_h6, r_v) > 3.259317 else "")
                    print(f"    >>> [C{ci} zp={len(zp)} -> h={len(H_h6)}, V_{len(pk_v)}]: w6={w6} | "
                          f"H6={th_h6:.5f}(r={r_h6:.6f}) | V={th_v:.5f}(r={r_v:.6f}) | s2a={s2a_r:.8f}{flag}", flush=True)

    out_path = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_rattle_all14_champions.json"
    with open(out_path, "w") as f:
        json.dump({"elapsed_sec": round(time.time() - t0, 2), "best_h6": best_h6, "best_venn": best_venn, "best_s2a": best_s2a}, f)
    print(f"[rattle_all14_fft_harvest] Done in {time.time()-t0:.1f}s -> {out_path}", flush=True)

if __name__ == "__main__":
    main()
