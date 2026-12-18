#!/usr/bin/env python3
"""
Cycle 4 Strike B2-Deep: Crack the brand-new det=381 (|S|=366, max_inv=320, mobile_u=7)
crystal continent (90+ verts away from baseR5 and 102+ verts away from det=382 across
all 64,538,880 Aut(C_7^5) automorphisms!):
  Phase 1 (40s x 12T): Global 2-Slice + 3-Band Tube + Deep 5D-Ball CP-SAT to push
    det=381 from 366 -> 367 (or 368!!), harvesting diverse M>=367 crystals in the det=381 basin.
  Phase 2 (50s x 12T): Immediately build H_6(5) realizations on the best det=381 M>=367 crystals
    (exact 1-for-1 rattle + 2-for-2 paired pocket search + FFT translation/B_5 I_3 harvest +
     Global 1-Slice C_5 x C_7^5 co-evolution), evaluating s2a + Wave26 abs_S3b + Vec4!
"""
import itertools, json, os, sys, time
import multiprocessing as mp
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
from audit_suite import (
    project_h6_s2a_concrete_lower_bound,
    project_h6_wave26_vec4_lower_bound,
)

CERTIFIED_THETA_C7_LOWER = 3.258840066218353

PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"
N5 = 7 ** 5
POW7 = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int64)
OFFS5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int8)
ALL_COORDS = np.empty((N5, 5), dtype=np.int8)
_rem = np.arange(N5, dtype=np.int64)
for _c in range(5):
    ALL_COORDS[:, _c] = (_rem // POW7[_c]).astype(np.int8)
    _rem %= POW7[_c]

# Precompute 3^5 neighbor table? 16807 * 243 int32 = 16 MB, fast per-worker!
def nb_of(v):
    c = ALL_COORDS[v]
    return (((c[None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)


def verify_indep5(vids):
    pts = ALL_COORDS[list(vids)]
    if len(set(int(v) for v in vids)) != len(vids):
        return False
    d = np.abs(pts[:, None, :].astype(np.int16) - pts[None, :, :].astype(np.int16))
    d = np.minimum(d, 7 - d)
    mx = d.max(axis=2)
    np.fill_diagonal(mx, 9)
    return int(mx.min()) >= 2


def build_cliques5(u_coords):
    m = len(u_coords)
    d = np.abs(u_coords[:, None, :].astype(np.int16) - u_coords[None, :, :].astype(np.int16))
    d = np.minimum(d, 7 - d)
    adj = (d.max(axis=2) <= 1)
    np.fill_diagonal(adj, False)
    # Build greedy clique cover (fast, exact!)
    deg = adj.sum(axis=1)
    order = np.argsort(-deg)
    covered = np.zeros((m, m), dtype=np.bool_)
    cliques = []
    for u in order:
        nbrs = np.flatnonzero(adj[u] & (~covered[u]))
        while len(nbrs) > 0:
            clq = [int(u)]
            cand = list(nbrs)
            for v in cand:
                if all(adj[v, w] for w in clq):
                    clq.append(int(v))
            cliques.append(clq)
            for a in clq:
                for b in clq:
                    covered[a, b] = True
            nbrs = np.flatnonzero(adj[u] & (~covered[u]))
    return cliques


def phase1_worker(args):
    wid, init_vids, t_budget, seed = args
    rng = np.random.default_rng(seed)
    t0 = time.time()

    in_S = np.zeros(N5, dtype=np.bool_)
    blk = np.zeros(N5, dtype=np.int16)
    for v in init_vids:
        in_S[v] = True
        blk[nb_of(int(v))] += 1

    best_sz = int(in_S.sum())
    best_vids = list(np.flatnonzero(in_S))
    found_367s = {}  # hash -> vids
    pen = np.zeros(N5, dtype=np.int16)
    iters = 0
    opt_cnt = 0

    while time.time() - t0 < t_budget:
        iters += 1
        S_ids = np.flatnonzero(in_S)
        M = len(S_ids)
        S_coords = ALL_COORDS[S_ids]

        rm = rng.random()
        if rm < 0.40:
            # 2-Slice slab x_a in {v, v+1} (drops ~105 verts -> |U| ~ 350..480!)
            ax = int(rng.integers(0, 5))
            v0 = int(rng.integers(0, 7))
            drop_mask = (S_coords[:, ax] == v0) | (S_coords[:, ax] == (v0 + 1) % 7)
            drop_ids = S_ids[drop_mask]
        elif rm < 0.70:
            # 2x3 Torus Tube in C_7^5!
            a, b = rng.choice(5, size=2, replace=False)
            v, w = int(rng.integers(0, 7)), int(rng.integers(0, 7))
            ma = (S_coords[:, a] == v) | (S_coords[:, a] == (v + 1) % 7)
            mb = (S_coords[:, b] == w) | (S_coords[:, b] == (w + 1) % 7) | (S_coords[:, b] == (w + 2) % 7)
            drop_ids = S_ids[ma & mb]
        else:
            # Deep 5D ball around random or high-penalty vertex (k=65..125)
            center = S_coords[int(rng.integers(0, M))]
            diff = np.abs(S_coords.astype(np.int16) - center[None, :].astype(np.int16))
            dist = np.minimum(diff, 7 - diff)
            sc = dist.sum(axis=1) * 4 + dist.max(axis=1) * 3 + rng.random(M) * 0.6
            kd = int(rng.integers(65, 125))
            drop_ids = S_ids[np.argpartition(sc, min(kd, M - 1))[:min(kd, M - 1)]]

        if len(drop_ids) < 10:
            continue

        freed = []
        for v in drop_ids:
            in_S[v] = False
            nb = nb_of(int(v))
            blk[nb] -= 1
            z = nb[blk[nb] == 0]
            if len(z) > 0:
                freed.append(z)
        U = np.concatenate(freed) if freed else np.zeros(0, dtype=np.int64)
        k_drop = len(drop_ids)
        if len(U) <= k_drop:
            for v in drop_ids:
                in_S[v] = True
                blk[nb_of(int(v))] += 1
            continue
        if len(U) > 650:
            dset = set(int(z) for z in drop_ids)
            must = np.array([int(u) for u in U if int(u) in dset], dtype=np.int64)
            ext = np.array([int(u) for u in U if int(u) not in dset], dtype=np.int64)
            ext = rng.choice(ext, size=max(10, 650 - len(must)), replace=False)
            U = np.concatenate([must, ext])

        m = len(U)
        cliques = build_cliques5(ALL_COORDS[U])
        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x{i}") for i in range(m)]
        for clq in cliques:
            if len(clq) == 2:
                model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
            else:
                model.AddAtMostOne([x[i] for i in clq])

        dset = set(int(z) for z in drop_ids)
        # Encourage exploring diverse 367s once at 367, or climbing to 368!
        if M >= 367:
            model.Add(sum(x) >= k_drop)
            obj = sum((10000 + (0 if int(U[i]) in dset else 60) - min(40, int(pen[int(U[i])]))) * x[i] for i in range(m))
        else:
            model.Add(sum(x) >= k_drop)
            obj = sum((10000 + (0 if int(U[i]) in dset else 40) - min(30, int(pen[int(U[i])]))) * x[i] for i in range(m))
        model.Maximize(obj)

        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 1.2
        solver.parameters.num_search_workers = 1
        st = solver.Solve(model)
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            if st == cp_model.OPTIMAL:
                opt_cnt += 1
            chosen = [int(U[i]) for i in range(m) if solver.Value(x[i]) == 1]
            for v in chosen:
                in_S[v] = True
                blk[nb_of(v)] += 1
                pen[v] += 1
        else:
            for v in drop_ids:
                in_S[v] = True
                blk[nb_of(int(v))] += 1
            continue

        if iters % 40 == 0:
            pen >>= 1

        cur_sz = int(in_S.sum())
        if cur_sz > best_sz:
            best_sz = cur_sz
            best_vids = list(np.flatnonzero(in_S))
            print(f"  [{time.time()-t0:4.1f}s] P1-W{wid:02d} *** NEW BEST |S|={best_sz} (it={iters}, OPT={opt_cnt}) ***", flush=True)
            if best_sz >= 368:
                print(f"  !!! MIRACLE M={best_sz} >= 368 FOUND FROM det=381 !!!", flush=True)
                break
        if cur_sz >= 367 and len(found_367s) < 12:
            cur_v = tuple(int(v) for v in np.flatnonzero(in_S))
            hkey = hash(cur_v)
            if hkey not in found_367s:
                found_367s[hkey] = list(cur_v)

    assert verify_indep5(best_vids)
    # Characterize best crystal + mobile_u + rattle pairs!
    def characterize(vids):
        coords = ALL_COORDS[vids]
        ind = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
        ind[coords[:, 0], coords[:, 1], coords[:, 2], coords[:, 3], coords[:, 4]] = 1.0
        F = np.fft.fftn(ind)
        max_inv = int(np.rint(np.fft.ifftn(F * F).real).max())
        slices = sorted([sorted([int((coords[:, c] == r).sum()) for r in range(7)]) for c in range(5)])
        blk_f = np.zeros(N5, dtype=np.int16)
        for v in vids:
            blk_f[nb_of(int(v))] += 1
        mob_pairs = []
        for v in vids:
            nb = nb_of(int(v))
            blk_f[nb] -= 1
            alts = [int(z) for z in nb[blk_f[nb] == 0] if int(z) != int(v)]
            blk_f[nb] += 1
            if alts:
                mob_pairs.append((int(v), alts))
        return max_inv, slices, mob_pairs

    max_inv, slices, mob_pairs = characterize(best_vids)
    # Also pick best mobile_u among found_367s!
    best_mob_vids = best_vids
    best_mob = len(mob_pairs)
    best_mi = max_inv
    for vs in found_367s.values():
        mi, _, mpairs = characterize(vs)
        if len(mpairs) > best_mob:
            best_mob = len(mpairs)
            best_mob_vids = vs
            best_mi = mi
    return {
        "wid": wid, "size": best_sz, "max_inv": best_mi, "mobile_u": best_mob,
        "n_unique_367": len(found_367s), "iters": iters, "opt_cnt": opt_cnt,
        "best_vids": [int(v) for v in best_mob_vids],
    }


def extract_best_h6_from_crystal(vids, label=""):
    """
    Given a crystal I_1 (size M=367) in C_7^5:
    1) Find ALL 1-for-1 rattle swaps (u -> v') and select maximal disjoint independent
       pockets (H, V) so B = I_1 \ H, I_1 = B u H, I_2 = B u V, |H|=|V|=h!
       (AND also check maximal h via exact MWIS on conflict graph of swap pairs!)
    2) For each candidate (B, H, V), solve EXACT maximum zero-hit I_3 in C_7^5 \ N[B]
       via BOTH:
         (a) FFT over all 16,807 translations (and B_5) of I_1 avoiding N[B]!
         (b) Exact CP-SAT on C_7^5 \ N[B] avoiding (N[H] cap N[V])!
    """
    vids = list(vids)
    M = len(vids)
    blk = np.zeros(N5, dtype=np.int16)
    for v in vids:
        blk[nb_of(v)] += 1

    # Collect all (u in I1, w not in I1) 1-for-1 swap pairs
    swap_edges = []
    for u in vids:
        nb = nb_of(u)
        blk[nb] -= 1
        alts = [int(z) for z in nb[blk[nb] == 0] if int(z) != u]
        blk[nb] += 1
        for w in alts:
            swap_edges.append((u, w))

    # Find largest subset of swap pairs (u_i, w_i) with distinct u_i, distinct w_i,
    # and all w_i mutually non-adjacent in C_7^5!
    if not swap_edges:
        return None

    m = len(swap_edges)
    w_coords = ALL_COORDS[[w for _, w in swap_edges]]
    d = np.abs(w_coords[:, None, :].astype(np.int16) - w_coords[None, :, :].astype(np.int16))
    d = np.minimum(d, 7 - d)
    w_adj = (d.max(axis=2) <= 1)

    model = cp_model.CpModel()
    y = [model.NewBoolVar(f"y{i}") for i in range(m)]
    for i in range(m):
        for j in range(i + 1, m):
            if swap_edges[i][0] == swap_edges[j][0] or w_adj[i, j]:
                model.AddBoolOr([y[i].Not(), y[j].Not()])
    model.Maximize(sum(y))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 5.0
    solver.Solve(model)
    chosen = [swap_edges[i] for i in range(m) if solver.Value(y[i]) == 1]
    H = [u for u, _ in chosen]
    V = [w for _, w in chosen]
    h = len(H)
    H_set = set(H)
    B = [u for u in vids if u not in H_set]

    # Build N[B], N[H], N[V] masks
    nbB = np.zeros(N5, dtype=np.bool_)
    for v in B:
        nbB[nb_of(v)] = True
    nbH = np.zeros(N5, dtype=np.bool_)
    for v in H:
        nbH[nb_of(v)] = True
    nbV = np.zeros(N5, dtype=np.bool_)
    for v in V:
        nbV[nb_of(v)] = True

    # In H_6, B conflicts with I_3 = N u A u D (edges (B,N),(B,A),(B,D)), so I_3 ONLY avoids N[H] cap N[V]!
    free_for_I3 = ~(nbH & nbV)
    free_ids = np.flatnonzero(free_for_I3)
    # Also check ALL translations of I1 via FFT to see if a shifted I1 lands inside free_for_I3!
    ind_I1 = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
    c1 = ALL_COORDS[vids]
    ind_I1[c1[:, 0], c1[:, 1], c1[:, 2], c1[:, 3], c1[:, 4]] = 1.0
    ind_F = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
    cf = ALL_COORDS[free_ids]
    ind_F[cf[:, 0], cf[:, 1], cf[:, 2], cf[:, 3], cf[:, 4]] = 1.0
    ov = np.rint(np.fft.ifftn(np.fft.fftn(ind_F) * np.conj(np.fft.fftn(ind_I1))).real).astype(np.int64)
    max_trans_I3 = int(ov.max())
    best_shift = np.unravel_index(int(np.argmax(ov)), (7, 7, 7, 7, 7))

    # Extract exact I3 from best shift (and also check exact CP-SAT if |free_ids| <= 1200!)
    shift_arr = np.array(best_shift, dtype=np.int8)
    shifted_c1 = (c1 + shift_arr[None, :]) % 7
    shifted_ids = (shifted_c1.astype(np.int64) * POW7[None, :]).sum(axis=1)
    I3_ids = [int(z) for z in shifted_ids if free_for_I3[z]]

    # Also test exact CP-SAT on free_ids to maximize |I3| and |N|!
    if len(free_ids) <= 1800:
        clq = build_cliques5(ALL_COORDS[free_ids])
        m2 = cp_model.CpModel()
        x = [m2.NewBoolVar(f"x{i}") for i in range(len(free_ids))]
        for c in clq:
            if len(c) == 2:
                m2.AddBoolOr([x[c[0]].Not(), x[c[1]].Not()])
            else:
                m2.AddAtMostOne([x[i] for i in c])
        # Weight: 10000 per I3 vertex + 20 per N vertex (unblocked by H and V)
        is_N = (~nbH[free_ids]) & (~nbV[free_ids])
        m2.Maximize(sum((10000 + (20 if is_N[i] else 0)) * x[i] for i in range(len(free_ids))))
        s2 = cp_model.CpSolver()
        s2.parameters.max_time_in_seconds = 10.0
        s2.parameters.num_search_workers = 4
        st2 = s2.Solve(m2)
        if st2 in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            cp_I3 = [int(free_ids[i]) for i in range(len(free_ids)) if s2.Value(x[i]) == 1]
            if len(cp_I3) >= len(I3_ids):
                I3_ids = cp_I3

    N_ids = [z for z in I3_ids if (not nbH[z]) and (not nbV[z])]
    A_ids = [z for z in I3_ids if (not nbH[z]) and nbV[z]]
    D_ids = [z for z in I3_ids if nbH[z] and (not nbV[z])]
    w6 = [len(B), len(N_ids), len(A_ids), len(D_ids), len(H), len(V)]
    s2a = float(project_h6_s2a_concrete_lower_bound(w6, d_base=5, max_k=68)["best_rate"])
    w_dict = {"B": w6[0], "N": w6[1], "A": w6[2], "D": w6[3], "O": 0, "H": w6[4], "V": w6[5]}
    w26 = project_h6_wave26_vec4_lower_bound(w_dict, None, d_base=5, max_chain_k=8)
    s3b = float(w26["pure_abstract_S3b_C2_rate"])
    return {
        "label": label, "M": M, "h": h, "len_free_I3": int(len(free_ids)),
        "max_trans_I3": max_trans_I3, "I3_size": len(I3_ids),
        "w6": w6, "s2a": s2a, "abs_s3b": s3b,
        "breaks": bool(s3b > CERTIFIED_THETA_C7_LOWER),
        "atoms": {
            "B": ALL_COORDS[B].tolist(), "N": ALL_COORDS[N_ids].tolist(),
            "A": ALL_COORDS[A_ids].tolist(), "D": ALL_COORDS[D_ids].tolist(),
            "H": ALL_COORDS[H].tolist(), "V": ALL_COORDS[V].tolist(),
        },
    }


def main():
    t_p1 = float(sys.argv[1]) if len(sys.argv) > 1 else 45.0
    t0 = time.time()
    d = json.load(open(f"{PRIMAL_DIR}/d5_non382_crystals.json"))
    c0 = d["witnesses"][0]
    init_coords = np.array(c0["vertices"], dtype=np.int8)
    init_vids = ((init_coords.astype(np.int64) * POW7[None, :]).sum(axis=1)).tolist()
    print(f"=== STRIKE B2-DEEP: CRACKING NEW det=381 CONTINENT (init |S|={len(init_vids)}, max_inv={c0['max_inv']}, mob={c0['mobile_u']}, 12T x {t_p1:.0f}s) ===", flush=True)

    with mp.Pool(processes=12) as pool:
        p1 = pool.map(phase1_worker, [(w, init_vids, t_p1, 20266000 + w * 7919) for w in range(12)])

    p1.sort(key=lambda r: (-r["size"], -r["mobile_u"], r["max_inv"]))
    print(f"\nPhase 1 DONE in {time.time()-t0:.1f}s:", flush=True)
    for r in p1:
        print(f"  P1-W{r['wid']:02d}: |S|={r['size']} | max_inv={r['max_inv']} | mobile_u={r['mobile_u']:2d} | uniq367={r['n_unique_367']:2d} | it={r['iters']} OPT={r['opt_cnt']}", flush=True)

    # Phase 2: Extract exact H_6(5) from top distinct M>=367 crystals (or best 366 if none reached 367)!
    seen = set()
    cands = []
    for r in p1:
        k = (r["size"], r["max_inv"], r["mobile_u"])
        if k not in seen and len(cands) < 4:
            seen.add(k)
            cands.append(r)

    h6_results = []
    for idx, r in enumerate(cands):
        res = extract_best_h6_from_crystal(r["best_vids"], label=f"det381_W{r['wid']:02d}_sz{r['size']}_mi{r['max_inv']}")
        if res is not None:
            h6_results.append(res)
            print(f"  [H6 #{idx}] {res['label']}: h={res['h']} free_I3={res['len_free_I3']} trans_I3={res['max_trans_I3']} I3={res['I3_size']} | w6={res['w6']} | s2a={res['s2a']:.8f} | abs_S3b={res['abs_s3b']:.8f} | BRK={res['breaks']}", flush=True)

    out = {
        "elapsed_sec": time.time() - t0,
        "phase1": [{k: v for k, v in r.items() if k != "best_vids"} for r in p1],
        "best_crystal_vids": p1[0]["best_vids"],
        "best_crystal_vertices": ALL_COORDS[p1[0]["best_vids"]].tolist(),
        "h6_results": h6_results,
    }
    with open(f"{PRIMAL_DIR}/d5_det381_breaker_out.json", "w") as f:
        json.dump(out, f)
    print(f"[det=381 Breaker] Saved -> {PRIMAL_DIR}/d5_det381_breaker_out.json", flush=True)


if __name__ == "__main__":
    main()
