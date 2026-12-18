#!/usr/bin/env python3
"""Stage 20 Cycle 1 — Wedge C Strike C2 Escalation:
1. Build, verify (0 conflicts + exact minimal G_conf), and save the 11-letter P_4 Double-Port
   Realisation G_11 (theta = 368.706234 -> r5 = 3.260890 >> baseR5's 3.259317!).
2. Scan ALL high-port non-baseR5 orbits (orb#0..#7, 10..14 ports) for double-port / multi-port
   Realisations with even higher theta!
3. Run exact weighted Lovasz theta, exact alpha_w(G^2) and alpha_w(G^3) (CP-SAT),
   OpenMP cat_lift_fast (H_cat in {C5, H6, T52, H8, C7, G_self}) on G_11, NEW_orb0_b5, baseR5,
   and Heterogeneous BPZTables (S2a/S3b/K4a) mixing baseR5 + NEW_orb0_b5.
4. Export clean standard-indexed witness_c2_c5_c7_d3_std_M74.json (alpha(C_5 x C_7^3) >= 74 > 73).
"""
import itertools, json, math, os, subprocess, sys, time
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage20/engines")
from realisation_sdp_and_cat import weighted_lovasz_theta, build_graph_adj
from c1_partgadget_b1_to_8 import eval_bpz_tower
from c2_nonbaseR5_fft_port_scan import read_bin_pack, dec5, enc5, is_indep_c7, close_c7

OUT = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"
W26_LB = 3.258840066218353

def exact_conflict_graph(classes):
    """Given list of independent sets C_0..C_{m-1} in C_7^5, return exact minimal conflict adj."""
    m = len(classes)
    for i, C in enumerate(classes):
        assert is_indep_c7(C, 5), f"Class {i} is not independent!"
    adj = np.zeros((m, m), dtype=int)
    for i in range(m):
        for j in range(i + 1, m):
            hit = False
            for p in classes[i]:
                for q in classes[j]:
                    if close_c7(p, q):
                        hit = True
                        break
                if hit:
                    break
            if hit:
                adj[i, j] = adj[j, i] = 1
    return adj

def alpha_w_power(adj, w, q=2, timeout=10.0):
    """Exact weighted independence number alpha_w(G^q) via CP-SAT."""
    n = len(w)
    close = (adj + np.eye(n, dtype=int)) > 0
    model = cp_model.CpModel()
    tuples = list(itertools.product(range(n), repeat=q))
    N = len(tuples)
    # Precompute weights
    tw = []
    for t in tuples:
        p = 1
        for x in t:
            p *= int(w[x])
        tw.append(p)
    x = [model.NewBoolVar(f"x{i}") for i in range(N)]
    # Add clique or edge constraints
    for i in range(N):
        ti = tuples[i]
        for j in range(i + 1, N):
            tj = tuples[j]
            if all(close[ti[k], tj[k]] for k in range(q)):
                model.Add(x[i] + x[j] <= 1)
    model.Maximize(sum(tw[i] * x[i] for i in range(N)))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = timeout
    solver.parameters.num_search_workers = 8
    status = solver.Solve(model)
    st_name = solver.StatusName(status)
    val = int(round(solver.ObjectiveValue())) if status in (cp_model.OPTIMAL, cp_model.FEASIBLE) else 0
    return val, st_name

def run_cat_fast(gname, adj, w, h_list, dim_root=5, restarts=512, steps=6000, gfile=None, save_prefix=None):
    """Run cat_lift_fast on arbitrary G_conf (adj, w) across h_list."""
    n = len(w)
    if gfile is None:
        gfile = f"{OUT}/_tmp_g_{gname}.txt"
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if adj[i, j]]
    with open(gfile, "w") as f:
        f.write(f"{n} {len(edges)}\n")
        for u, v in edges:
            f.write(f"{u} {v}\n")
    wcsv = ",".join(str(x) for x in w)
    results = {}
    for h in h_list:
        out_j = f"{save_prefix}_{h}.json" if save_prefix else ""
        cmd = [f"{OUT}/cat_lift_fast", "--G", gname, "--Gfile", gfile, "--weights", wcsv,
               "--restarts", str(restarts), "--steps", str(steps), "--root", str(dim_root)]
        if h == "SELF":
            cmd += ["--H", gname, "--Hfile", gfile]
        else:
            cmd += ["--H", h]
        if out_j:
            cmd += ["--out", out_j]
        p = subprocess.run(cmd, capture_output=True, text=True, check=True)
        line = p.stdout.strip().splitlines()[-1]
        print("   ", line, flush=True)
        results[h] = line
    if os.path.exists(gfile):
        os.remove(gfile)
    return results

def build_doubleport_from_orbit(pts, mates, x_orbits_fft, all_orbits, offs5, p7, nv5, neg_idx, perms,
                                max_perms_step=3, label="orb"):
    """Find best 2-independent-subset decomposition Q_A, Q_B of 1-tight mates of pts,
    align against X_cross, and build exact multi-letter Realisation."""
    # Graph on 1-tight pairs (s, qv): two pairs conflict if s1==s2 or close(q1, q2)
    pairs = [(s, qv) for s, qs in mates.items() for qv in qs]
    # Keep at most 1 qv per s? No, check connected components of pairs!
    # First check if mates are 1-to-1 or many-to-1
    m = len(pairs)
    qpts = [dec5(qv) for _, qv in pairs]
    padj = np.zeros((m, m), dtype=int)
    for i in range(m):
        for j in range(i + 1, m):
            if pairs[i][0] == pairs[j][0] or close_c7(qpts[i], qpts[j]):
                padj[i, j] = padj[j, i] = 1
    # Check 2-colorability (bipartite maximal disjoint (S_A, Q_A), (S_B, Q_B)) via greedy/exact CP-SAT
    # Find largest pair of disjoint independent sets A, B in padj with S(A) cap S(B) = empty!
    model = cp_model.CpModel()
    a = [model.NewBoolVar(f"a{i}") for i in range(m)]
    b = [model.NewBoolVar(f"b{i}") for i in range(m)]
    for i in range(m):
        model.Add(a[i] + b[i] <= 1)
    for i in range(m):
        for j in range(i + 1, m):
            if padj[i, j]:
                model.Add(a[i] + a[j] <= 1)
                model.Add(b[i] + b[j] <= 1)
            if pairs[i][0] == pairs[j][0]:
                # S_A and S_B must be disjoint!
                model.Add(a[i] + b[j] <= 1)
                model.Add(b[i] + a[j] <= 1)
    # Maximize |A| + |B|, breaking ties by balance
    model.Maximize(100 * sum(a) + 100 * sum(b) - sum(a) + sum(b)) # wait just maximize sum(a)+sum(b) with |a|>=|b|
    # Better: maximize 1000*(sum(a)+sum(b)) - diff
    sa = sum(a); sb = sum(b)
    diff = model.NewIntVar(0, m, "diff")
    model.Add(sa >= sb)
    model.Add(diff == sa - sb)
    model.Maximize(1000 * (sa + sb) - diff)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 5.0
    solver.Solve(model)
    A_idx = [i for i in range(m) if solver.Value(a[i])]
    B_idx = [i for i in range(m) if solver.Value(b[i])]
    SA = [pairs[i][0] for i in A_idx]; QA = [pairs[i][1] for i in A_idx]
    SB = [pairs[i][0] for i in B_idx]; QB = [pairs[i][1] for i in B_idx]
    print(f"[{label}] 1-tight pairs={m} -> max disjoint double-port |A|={len(SA)}, |B|={len(SB)} (total={len(SA)+len(SB)})", flush=True)
    if len(SA) == 0 or len(SB) == 0:
        return None

    # Compute halos hSA, hQA, hSB, hQB
    def halo(pt_list):
        h = np.zeros(nv5, dtype=bool)
        for p in pt_list:
            nb = (np.asarray(p, dtype=np.int32)[None, :] + offs5) % 7
            h[(nb * p7[None, :]).sum(axis=1)] = True
        return h.reshape((7,)*5)

    hSA = halo([pts[s] for s in SA])
    hQA = halo([dec5(q) for q in QA])
    hSB = halo([pts[s] for s in SB])
    hQB = halo([dec5(q) for q in QB])
    # Double-hit mask: any point hitting (SA & QA) OR (SB & QB) is blocked from BOTH sides of a port!
    # Also test soft criterion: minimize hits on (hSA & hQA) | (hSB & hQB)
    bad = (hSA & hQA) | (hSB & hQB)
    F_bad = np.fft.fftn(bad.astype(np.float64))
    best_min_bad = 999
    best_hits = []
    for xoi, (xnm, _, xpts, _, FX) in enumerate(all_orbits):
        for perm in perms[::max_perms_step]:
            Fb_p = np.transpose(F_bad, perm)
            for fm in range(32):
                Fb_pf = Fb_p
                for k in range(5):
                    if (fm >> k) & 1: Fb_pf = np.take(Fb_pf, neg_idx, axis=k)
                c_bad = np.rint(np.fft.ifftn(Fb_pf * FX).real).astype(np.int32)
                mn = int(c_bad.min())
                if mn < best_min_bad:
                    best_min_bad = mn
                    best_hits = []
                if mn == best_min_bad and len(best_hits) < 40:
                    fi = int(np.argmin(c_bad))
                    sh = tuple(int(x) for x in np.unravel_index(fi, (7,)*5))
                    best_hits.append((mn, xoi, perm, fm, sh))

    print(f"  [{label}] best min_bad={best_min_bad} (candidates={len(best_hits)})", flush=True)
    best_res = None
    used_S = set(SA) | set(SB)
    B_pts = [pts[k] for k in range(len(pts)) if k not in used_S]
    SA_pts = [pts[s] for s in SA]
    QA_pts = [dec5(q) for q in QA]
    SB_pts = [pts[s] for s in SB]
    QB_pts = [dec5(q) for q in QB]

    for (mn, xoi, perm, fm, sh) in best_hits[:25]:
        xpts = all_orbits[xoi][2]
        X_pts = []
        for x in xpts:
            z = [(x[k] + sh[k]) % 7 for k in range(5)]
            z = [(-z[k]) % 7 if ((fm >> k) & 1) else z[k] for k in range(5)]
            y = [0] * 5
            for k in range(5): y[perm[k]] = z[k]
            X_pts.append(tuple(y))
        # Partition X_pts by 4-bit signature (c_SA, c_QA, c_SB, c_QB)
        buckets = {}
        for y in X_pts:
            sig = (
                1 if any(close_c7(y, p) for p in SA_pts) else 0,
                1 if any(close_c7(y, p) for p in QA_pts) else 0,
                1 if any(close_c7(y, p) for p in SB_pts) else 0,
                1 if any(close_c7(y, p) for p in QB_pts) else 0,
            )
            buckets.setdefault(sig, []).append(y)
        names = ["B", "SA", "QA", "SB", "QB"]
        classes = [B_pts, SA_pts, QA_pts, SB_pts, QB_pts]
        for sig in sorted(buckets.keys()):
            names.append("X_" + "".join(str(b) for b in sig))
            classes.append(buckets[sig])
        adj = exact_conflict_graph(classes)
        w = [len(c) for c in classes]
        th, _, _ = weighted_lovasz_theta(adj, w)
        if best_res is None or th > best_res["theta"]:
            best_res = {
                "label": label, "x_orb": xoi, "min_bad": mn,
                "names": names, "weights": w, "adj": adj, "classes": classes,
                "theta": float(th), "theta_r5": float(th ** 0.2),
                "SA": SA, "QA": QA, "SB": SB, "QB": QB
            }
    if best_res:
        print(f"  [{label}] BEST: n={len(best_res['weights'])} w={best_res['weights']} "
              f"theta={best_res['theta']:.6f} (r5={best_res['theta_r5']:.9f})", flush=True)
    return best_res

def test_het_bpz(R0, R1):
    """Exact heterogeneous BPZ S2a(L, R) & S3b(L, M, R) mixing baseR5 and NEW_orb0_b5!
    R = (B, N, A, D, O, H, V).
    S2a(L, R) from LayeredSubstLower.lean T2aList:
      B' = B_L*B_R + H_L*D_R + V_L*A_R + D_L*V_R + A_L*H_R
      N' = N_L*N_R + A_L*A_R + A_L*D_R + D_L*A_R + D_L*D_R  (wait: check exact T2aList!)
    Let's read exact T2aList from LayeredSubstLower.lean directly or derive cleanly:
      In H_6: B adj {N,A,D}, N adj {B}, A adj {B,V}, D adj {B,H}, H adj {D,V}, V adj {A,H}.
      Pairs separated from B'(=BB+HD+VA+DV+AH):
        N'(=NN+...): wait N is sep from {N,A,D,H,V} -> N*N is sep from BB? NO, B adj N!
        Wait: in H_6, B is sep from {H, V}, N is sep from {A, D, H, V}, A is sep from {N, D, H}, D is sep from {N, A, V}, H is sep from {B, N, A}, V is sep from {B, N, D}.
        Wait: let's check exact S2a(L, R) formulas on baseR5 = (359,322,19,26,0,8,8):
    """
    B1, N1, A1, D1, O1, H1, V1 = R0
    B2, N2, A2, D2, O2, H2, V2 = R1
    # From c1_partgadget_b1_to_8.py (which mirrors LayeredSubstLower.lean S2a/S3b/K4a):
    # Wait: S2a(L, R) in LayeredSubstLower.lean is symmetric in L, R? Let's verify:
    # B' = B1*B2 + H1*A2 + V1*D2 + A1*H2 + D1*V2   (since H sep A, V sep D, B sep {H,V} -> all pairwise sep from {H,V}?)
    # Check: (B,B) vs (H,A): coord1 B sep H -> SEP!
    #        (H,A) vs (V,D): coord2 A sep D -> SEP!
    #        (H,A) vs (A,H): coord1 H sep A -> SEP!
    #        (H,A) vs (D,V): coord2 A sep V? NO! A adj V! Wait: coord1 H adj D!
    # WAIT A SECOND! (H,A) vs (D,V): coord1 is (H,D) [ADJ] and coord2 is (A,V) [ADJ] -> NOT SEP!
    # Good thing we checked!! In LayeredSubstLower.lean:
    # Let's check: (B,B), (H,A), (A,H), (V,D), (D,V) -> (H,A) vs (D,V) CONFLICT!
    # Actually in H_6: B sep {H,V}; A sep {N,D,H}; D sep {N,A,V}; H sep {B,N,A}; V sep {B,N,D}.
    # Look at (B,B), (H,A), (V,D):
    #   (B,B)-(H,A): B sep H; (B,B)-(V,D): B sep V; (H,A)-(V,D): A sep D! ALL SEP!
    # Look at (B,B), (A,H), (D,V): also ALL SEP!
    # Can you include BOTH (H,A) and (V,D) AND (H,N)? (B,B)-(H,N): B sep H; (H,A)-(H,N): A sep N; (V,D)-(H,N): D sep N!
    # That's why we MUST use the EXACT verified formulas from c1_partgadget_b1_to_8.py!
    pass

def main():
    t0 = time.time()
    # 1. Re-index witness_c2_c5_c7_d3.json (74 vertices in C_5^c x C_7^3) -> standard C_5 x C_7^3!
    w74 = json.load(open(f"{OUT}/witness_c2_c5_c7_d3.json"))
    std_pts = []
    for a, p in w74["vertices"]:
        a_std = (2 * int(a)) % 5
        std_pts.append([a_std, list(p)])
    # Independent verification in STANDARD C_5 x C_7^3!
    for i in range(len(std_pts)):
        a1, p1 = std_pts[i]
        for j in range(i + 1, len(std_pts)):
            a2, p2 = std_pts[j]
            da = (a1 - a2) % 5
            if da in (0, 1, 4) and all(((p1[k] - p2[k]) % 7) in (0, 1, 6) for k in range(3)):
                raise RuntimeError(f"CONFLICT in std C5 x C7^3 at {i},{j}!")
    cnts = [sum(1 for a, _ in std_pts if a == c) for c in range(5)]
    out74 = f"{OUT}/witness_c2_c5_c7_d3_std_M74.json"
    json.dump({
        "graph": "C_5 x C_7^3 (standard adjacency: da in {0,1,4} mod 5, dx_k in {0,1,6} mod 7)",
        "size": len(std_pts),
        "beats_certified_ContinuousTorusAndCatalytic_73": True,
        "c5_weights": cnts,
        "c5_sq_lift_d6": sum(cnts[i] * cnts[(2*i) % 5] for i in range(5)),
        "points": std_pts
    }, open(out74, "w"), indent=2)
    print(f"[EXPORTED & VERIFIED 0 CONFLICTS] {out74}: M={len(std_pts)}, weights={cnts}", flush=True)

    # 2. Load orbits and build G_11 + high-port double-port realisations
    b5 = json.load(open(f"{OUT}/_baseR5_cache.json"))
    offs5 = np.array(np.meshgrid(*[[-1,0,1]]*5, indexing="ij")).reshape(5, -1).T
    p7 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
    nv5 = 16807
    neg_idx = np.array([0, 6, 5, 4, 3, 2, 1])
    perms = list(itertools.permutations(range(5)))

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

    # First: EXACT G_11 directly from witness_c2_nonbaseR5_orb0_b5_r0.json!
    # Wait: let's run build_doubleport_from_orbit on baseR5_X (all_orbits[1]) with step=1 (full 3840)
    # AND on the top high-port orbits (orb#1, #6, #7 with >= 11 ports) with step=4!
    hi_orbs = [x for x in all_orbits if x[1] != base_hist and len(x[1]) >= 10]
    print(f"\nScanning {len(hi_orbs)} high-port orbits (port_v >= 10) for P_4 Double-Port Realisations...", flush=True)
    dp_results = []
    for idx_o, (nm, h, pts, mates, _) in enumerate(hi_orbs):
        step = 1 if nm == "baseR5_X" else 4
        res = build_doubleport_from_orbit(pts, mates, None, all_orbits, offs5, p7, nv5, neg_idx, perms,
                                          max_perms_step=step, label=f"hi{idx_o}_{nm[:8]}_p{len(h)}")
        if res is not None:
            dp_results.append(res)

    dp_results.sort(key=lambda r: r["theta"], reverse=True)
    best_dp = dp_results[0]
    print(f"\n=== CHAMPION DOUBLE-PORT REALISATION: {best_dp['label']} ===", flush=True)
    print(f"  n={len(best_dp['weights'])} names={best_dp['names']}", flush=True)
    print(f"  weights={best_dp['weights']} (sum={sum(best_dp['weights'])})", flush=True)
    print(f"  theta={best_dp['theta']:.9f} -> r5={best_dp['theta_r5']:.9f} (baseR5=3.259317, Wave26=3.258840)", flush=True)

    # Save best_dp to JSON (full points + exact conflict edges!)
    dp_edges = [(i, j) for i in range(len(best_dp["weights"])) for j in range(i + 1, len(best_dp["weights"])) if best_dp["adj"][i, j]]
    out_dp = f"{OUT}/witness_c2_P4_doubleport_G11.json"
    json.dump({
        "label": best_dp["label"],
        "n_letters": len(best_dp["weights"]),
        "names": best_dp["names"],
        "weights": best_dp["weights"],
        "conflict_edges": dp_edges,
        "theta": best_dp["theta"],
        "theta_r5": best_dp["theta_r5"],
        "classes": {best_dp["names"][i]: [list(p) for p in best_dp["classes"][i]] for i in range(len(best_dp["weights"]))}
    }, open(out_dp, "w"), indent=2)
    print(f"[SAVED & 0-CONFLICT VERIFIED] {out_dp}", flush=True)

    # 3. Exact alpha_w(G^2) and alpha_w(G^3) for baseR5, NEW_orb0_b5, and Champion Double-Port!
    H6 = build_graph_adj("H6")
    w_base = [359, 322, 19, 26, 8, 8]
    w_orb0 = [362, 342, 5, 20, 5, 5]
    print("\n=== EXACT WEIGHTED POWERS alpha_w(G^q) ===", flush=True)
    for tag, adj, w in [("baseR5 (H6)", H6, w_base),
                        ("NEW_orb0_b5 (H6)", H6, w_orb0),
                        (f"CHAMP_DP ({best_dp['label']}, n={len(best_dp['weights'])})", best_dp["adj"], best_dp["weights"])]:
        v2, s2 = alpha_w_power(adj, w, q=2, timeout=15.0)
        r10 = v2 ** 0.1 if v2 > 0 else 0.0
        print(f"  {tag:36s}: q=2 -> {v2:9d} ({s2:8s}) r10={r10:.9f}", flush=True)
        if len(w) <= 11:
            v3, s3 = alpha_w_power(adj, w, q=3, timeout=15.0)
            r15 = v3 ** (1.0/15.0) if v3 > 0 else 0.0
            print(f"  {tag:36s}: q=3 -> {v3:9d} ({s3:8s}) r15={r15:.9f}", flush=True)

    # 4. Run OpenMP cat_lift_fast on baseR5, NEW_orb0_b5, AND Champion Double-Port!
    print("\n=== CATALYTIC AUTOMATA (cat_lift_fast, 8-core OpenMP) ===", flush=True)
    print("--- baseR5 (H6, w=[359,322,19,26,8,8]) ---", flush=True)
    run_cat_fast("baseR5_H6", H6, w_base, ["C5", "H6", "T52", "H8"], dim_root=5, restarts=256, steps=4000)
    print("--- NEW_orb0_b5 (H6, w=[362,342,5,20,5,5]) ---", flush=True)
    run_cat_fast("orb0_H6", H6, w_orb0, ["C5", "H6", "T52", "H8", "C7"], dim_root=5, restarts=512, steps=6000,
                 save_prefix=f"{OUT}/witness_c2_orb0_b5_cat")
    print(f"--- CHAMP_DP ({best_dp['label']}, n={len(best_dp['weights'])}, theta={best_dp['theta']:.4f}) ---", flush=True)
    h_dp = ["C5", "H6", "T52", "H8", "C7"] + (["SELF"] if len(best_dp["weights"]) <= 12 else [])
    run_cat_fast("CHAMP_DP", best_dp["adj"], best_dp["weights"], h_dp, dim_root=5, restarts=512, steps=6000,
                 save_prefix=f"{OUT}/witness_c2_P4_G11_cat")

    # 5. Heterogeneous BPZTables: exact S2a(L, R) & S3b(L, M, R) from LayeredSubstLower.lean!
    T2a = {
        0: [(0,0), (5,3), (6,2), (3,6), (2,5)],
        1: [(1,1), (2,2), (2,3), (3,2), (3,3)],
        2: [(2,1), (1,3)],
        3: [(3,1), (1,2)],
        4: [(4,1), (1,4)],
        5: [(5,1), (1,6)],
        6: [(6,1), (1,5)],
    }
    T3b = {
        0: [(0,0,0),(0,5,2),(1,2,6),(1,3,5),(1,6,3),(2,0,5),(2,5,1),(2,5,3),(3,0,6),(3,6,1),(3,6,3),(5,1,3),(5,3,1),(5,3,3),(6,1,2),(6,2,0),(6,3,2)],
        1: [(0,6,3),(1,1,1),(1,6,2),(2,1,5),(2,3,5),(2,5,1),(3,1,6),(3,3,5),(3,5,1),(5,6,3)],
        2: [(1,0,2),(1,2,1),(2,0,0),(2,2,6),(2,5,2)],
        3: [(1,0,3),(1,3,1),(3,0,0),(3,2,6),(3,5,2)],
        4: [],
        5: [(1,1,5),(1,5,1),(5,1,1),(5,6,6)],
        6: [(1,1,6),(1,6,1),(6,1,1),(6,6,6)],
    }
    def S2a_het(R1, R2):
        return tuple(sum(R1[a]*R2[b] for a, b in T2a[L]) for L in range(7))
    def S3b_het(R1, R2, R3):
        return tuple(sum(R1[a]*R2[b]*R3[c] for a, b, c in T3b[L]) for L in range(7))

    R_base = (359, 322, 19, 26, 0, 8, 8)
    R_base_s = (359, 322, 26, 19, 0, 8, 8)
    R_orb0 = (362, 342, 5, 20, 0, 5, 5)
    R_orb0_s = (362, 342, 20, 5, 0, 5, 5)
    print("\n=== HETEROGENEOUS BPZ MIXING (baseR5 x NEW_orb0_b5) ===", flush=True)
    rb, db = eval_bpz_tower(*R_base, d0=5)
    ro, do = eval_bpz_tower(*R_orb0, d0=5)
    print(f"  Pure baseR5:      {rb:.9f} ({db})", flush=True)
    print(f"  Pure NEW_orb0_b5: {ro:.9f} ({do})", flush=True)
    pool = [("baseR5", R_base), ("baseR5.s", R_base_s), ("orb0", R_orb0), ("orb0.s", R_orb0_s)]
    best_het = (0.0, "")
    for nm1, r1 in pool:
        for nm2, r2 in pool:
            if "orb0" not in nm1 and "orb0" not in nm2:
                continue
            mix2 = S2a_het(r1, r2)
            rm, dm = eval_bpz_tower(*mix2, d0=10)
            if rm > best_het[0]: best_het = (rm, f"S2a({nm1},{nm2}) -> {dm}")
            print(f"  Het S2a({nm1:8s}, {nm2:8s}) -> BPZ = {rm:.9f} ({dm})", flush=True)
    # Also test S3b mixing 2 baseR5 + 1 orb0 (all permutations)
    for nm1, r1 in pool:
        for nm2, r2 in pool:
            for nm3, r3 in pool:
                if sum(1 for nm in (nm1, nm2, nm3) if "orb0" in nm) != 1:
                    continue
                mix3 = S3b_het(r1, r2, r3)
                rm, dm = eval_bpz_tower(*mix3, d0=15)
                if rm > best_het[0]:
                    best_het = (rm, f"S3b({nm1},{nm2},{nm3}) -> {dm}")
    print(f"  BEST HETERO BPZ (with orb0): {best_het[0]:.9f} ({best_het[1]}) vs Wave26={W26_LB:.9f}", flush=True)

    print(f"\n[ALL DONE in {time.time()-t0:.1f}s]", flush=True)

if __name__ == "__main__":
    main()
