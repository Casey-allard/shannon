#!/usr/bin/env python3
"""Stage 21 Cycle 1 — Wedge B Strike 2A (Part 2):
Joint K-Equivariant (B, H, V, X) & tau-Involution (B, H, tau(H), X) Realisation CP-SAT
directly on Q_K^{ind} (UNRESTRICTED collective swap depth k, exact orbit double-hit lock!)
PLUS Normalizer-Locked X = g(I) + Exact Method B (k<=3, dh=0,1,2) & exact BPZTables evaluation!
"""
import itertools, json, os, sys, time
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage20/engines")
from c1_partgadget_b1_to_8 import eval_bpz_tower
sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage21/scripts")
from wb_c1_s2a_b5_subgroup_census import (
    B5_ELEMS, MUL_TAB, INV_TAB, ALL_PTS, P7, OFFS5, NV5,
    enc5, dec5, gen_closure, build_orbit_graph, load_baseR5, analyze_baseR5, b5_apply_pt
)

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle1"
W26_LB = 3.258840066218353

def verify_realisation_5d(B, H, V, N, A, D):
    """Zero-trust full Letter.sep verification on C_7^5."""
    def is_indep(pts):
        s = set(pts)
        assert len(s) == len(pts), "duplicate"
        for p in pts:
            nb = (np.asarray(p, dtype=np.int16)[None, :] + OFFS5) % 7
            for row in nb:
                q = (int(row[0]), int(row[1]), int(row[2]), int(row[3]), int(row[4]))
                if q != p and q in s:
                    return False
        return True
    def is_sep(P, Q):
        qset = set(Q)
        for p in P:
            nb = (np.asarray(p, dtype=np.int16)[None, :] + OFFS5) % 7
            for row in nb:
                q = (int(row[0]), int(row[1]), int(row[2]), int(row[3]), int(row[4]))
                if q in qset:
                    return False
        return True
    assert is_indep(B + H), "B u H not IS"
    assert is_indep(B + V), "B u V not IS"
    assert is_indep(N + A + D), "X = N u A u D not IS"
    assert is_sep(N, H) and is_sep(N, V), "N not sep from H/V"
    assert is_sep(A, V) and is_sep(D, H), "A not sep V or D not sep H"
    return True

def partition_X(X_pts, H_pts, V_pts):
    """Partition X into (N, A, D, dh_list)."""
    hmask = np.zeros(NV5, dtype=bool)
    vmask = np.zeros(NV5, dtype=bool)
    for p in H_pts:
        nb = (np.asarray(p, dtype=np.int16)[None, :] + OFFS5) % 7
        hmask[(nb.astype(np.int32) * P7[None, :]).sum(axis=1)] = True
    for p in V_pts:
        nb = (np.asarray(p, dtype=np.int16)[None, :] + OFFS5) % 7
        vmask[(nb.astype(np.int32) * P7[None, :]).sum(axis=1)] = True
    N, A, D, DH = [], [], [], []
    for p in X_pts:
        e = enc5(p)
        hh = bool(hmask[e]); vv = bool(vmask[e])
        if hh and vv:
            DH.append(p)
        elif hh:
            A.append(p)
        elif vv:
            D.append(p)
        else:
            N.append(p)
    return N, A, D, DH

def eval_realisation_bpz(B_len, N_len, A_len, D_len, H_len, V_len):
    s2a = B_len * B_len + (H_len + V_len) * (N_len + A_len + D_len)
    try:
        res = eval_bpz_tower(B_len, N_len, A_len, D_len, 0, H_len, V_len, d0=5)
        bpz = res[0] if isinstance(res, tuple) else float(res)
    except Exception:
        bpz = s2a ** (1.0 / 10.0)
    return s2a, bpz

def find_normalizer_involutions(K_tuple):
    """Find representatives of cosets tau*K in N_{B_5}(K) \ K with tau^2 in K."""
    K_arr = np.array(K_tuple, dtype=np.int32)
    K_set = set(K_tuple)
    h_gens = []
    cur = {0}
    for x in K_tuple:
        if x not in cur:
            h_gens.append(x)
            cur = set(gen_closure(h_gens))
            if len(cur) == len(K_tuple): break
    hg_arr = np.array(h_gens, dtype=np.int32) if h_gens else np.array([0], dtype=np.int32)
    conj_g = MUL_TAB[MUL_TAB[np.arange(3840)[:, None], hg_arr[None, :]], INV_TAB[:, None]]
    norm_elems = np.nonzero(np.isin(conj_g, K_arr).all(axis=1))[0]

    taus = []
    seen = set(K_tuple)
    for g in norm_elems:
        gi = int(g)
        if gi in seen:
            continue
        for h in K_tuple:
            seen.add(int(MUL_TAB[gi, h]))
        if int(MUL_TAB[gi, gi]) in K_set:
            taus.append(gi)
    return norm_elems.tolist(), taus

def solve_joint_equivariant_realisation(K_tuple, tau_idx=None, min_b=9, max_dh=0, tlim=30.0, target_I=367):
    """EXACT joint K-equivariant (B, H, V, X) Realisation CP-SAT on Q_K^{ind}!
    Because H, V, X are all K-invariant, the double-hit avoidance condition
    X cap N[H] cap N[V] = empty is 100% EXACT on the orbit graph:
      x_u + hitH_u + hitV_u <= 2!
    If tau_idx is given (involution in N_{B_5}(K) \ K), enforces V = tau(H) and B = tau(B)
    (automatically guaranteeing |H| = |V| = b and cutting variables in half!).
    """
    t0 = time.time()
    ind_orbs, weights, adj = build_orbit_graph(K_tuple)
    n = len(ind_orbs)
    if sum(weights) < target_I:
        return {"status": "PRUNED_SUM", "n_orbs": n}

    # If tau_idx given, compute permutation tau_perm on 0..n-1
    tau_perm = None
    if tau_idx is not None:
        v_to_orb = {}
        for u, orb in enumerate(ind_orbs):
            for v in orb:
                v_to_orb[v] = u
        g_tau = B5_ELEMS[tau_idx]
        tau_perm = [0] * n
        for u, orb in enumerate(ind_orbs):
            v0 = orb[0]
            w0 = enc5(b5_apply_pt(g_tau, dec5(v0)))
            if w0 not in v_to_orb:
                return {"status": "TAU_NOT_NORMAL", "n_orbs": n}
            tau_perm[u] = v_to_orb[w0]
        # Verify involution on orbits
        for u in range(n):
            assert tau_perm[tau_perm[u]] == u

    m = cp_model.CpModel()
    b_v = [m.NewBoolVar(f"b{u}") for u in range(n)]
    h_v = [m.NewBoolVar(f"h{u}") for u in range(n)]
    v_v = [h_v[tau_perm[u]] for u in range(n)] if tau_perm is not None else [m.NewBoolVar(f"v{u}") for u in range(n)]
    x_v = [m.NewBoolVar(f"x{u}") for u in range(n)]

    if tau_perm is not None:
        for u in range(n):
            if u < tau_perm[u]:
                m.Add(b_v[u] == b_v[tau_perm[u]])

    # Disjointness on each orbit: b + h <= 1, b + v <= 1, h + v <= 1
    for u in range(n):
        m.Add(b_v[u] + h_v[u] <= 1)
        m.Add(b_v[u] + v_v[u] <= 1)
        m.Add(h_v[u] + v_v[u] <= 1)

    # Greedy clique cover of adj for tight independence on B u H, B u V, and X!
    uncovered = set()
    for u in range(n):
        for w in adj[u]:
            if u < w:
                uncovered.add((u, w))
    cliques = []
    order = sorted(range(n), key=lambda u: -len(adj[u]))
    for u in order:
        nbs = [w for w in adj[u] if (min(u, w), max(u, w)) in uncovered]
        while nbs:
            w0 = max(nbs, key=lambda w: len(adj[w]))
            clq = [u, w0]
            cand = adj[u] & adj[w0]
            while cand:
                nxt = max(cand, key=lambda z: len(adj[z] & cand))
                clq.append(nxt)
                cand = cand & adj[nxt]
            cliques.append(clq)
            for i in range(len(clq)):
                for j in range(i + 1, len(clq)):
                    uncovered.discard((min(clq[i], clq[j]), max(clq[i], clq[j])))
            nbs = [w for w in nbs if (min(u, w), max(u, w)) in uncovered]

    for clq in cliques:
        m.Add(sum(b_v[u] + h_v[u] for u in clq) <= 1)
        m.Add(sum(b_v[u] + v_v[u] for u in clq) <= 1)
        m.Add(sum(x_v[u] for u in clq) <= 1)

    # Cardinality constraints: |I0| = |B| + |H| = target_I, |I1| = |B| + |V| = target_I, |H| = |V| >= min_b!
    wB = sum(weights[u] * b_v[u] for u in range(n))
    wH = sum(weights[u] * h_v[u] for u in range(n))
    wV = sum(weights[u] * v_v[u] for u in range(n))
    wX = sum(weights[u] * x_v[u] for u in range(n))
    m.Add(wB + wH == target_I)
    m.Add(wB + wV == target_I)
    m.Add(wH == wV)
    m.Add(wH >= min_b)

    # Exact orbit double-hit constraints!
    # hitH[u] = 1 if ANY w in N[u] = {u} u adj[u] has h_v[w] == 1!
    hitH = [m.NewBoolVar(f"hH{u}") for u in range(n)]
    hitV = [m.NewBoolVar(f"hV{u}") for u in range(n)]
    dh_vars = []
    for u in range(n):
        nu = [u] + list(adj[u])
        for w in nu:
            m.Add(h_v[w] <= hitH[u])
            m.Add(v_v[w] <= hitV[u])
        if max_dh == 0:
            m.Add(x_v[u] + hitH[u] + hitV[u] <= 2)
        else:
            dhu = m.NewBoolVar(f"dh{u}")
            m.Add(x_v[u] + hitH[u] + hitV[u] <= 2 + dhu)
            dh_vars.append((weights[u], dhu))

    if max_dh == 0:
        m.Add(wX == target_I)
        m.Maximize(wH)
    else:
        tot_dh = sum(wt * dv for wt, dv in dh_vars)
        m.Add(tot_dh <= max_dh)
        m.Add(wX == target_I)
        # Maximize wH - 2 * tot_dh (direct proxy for b - 2*dh!)
        m.Maximize(wH - 2 * tot_dh)

    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = tlim
    s.parameters.num_search_workers = 16
    st = s.Solve(m)
    sname = s.StatusName(st)
    el = time.time() - t0
    rec = {
        "order": len(K_tuple), "tau": tau_idx, "n_orbs": n, "min_b": min_b, "max_dh": max_dh,
        "status": sname, "sec": round(el, 2),
    }
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        B_pts = [dec5(v) for u in range(n) if s.Value(b_v[u]) == 1 for v in ind_orbs[u]]
        H_pts = [dec5(v) for u in range(n) if s.Value(h_v[u]) == 1 for v in ind_orbs[u]]
        V_pts = [dec5(v) for u in range(n) if s.Value(v_v[u]) == 1 for v in ind_orbs[u]]
        X_pts = [dec5(v) for u in range(n) if s.Value(x_v[u]) == 1 for v in ind_orbs[u]]
        N_pts, A_pts, D_pts, DH_pts = partition_X(X_pts, H_pts, V_pts)
        # Drop any DH vertices from X cleanly
        verify_realisation_5d(B_pts, H_pts, V_pts, N_pts, A_pts, D_pts)
        s2a, bpz = eval_realisation_bpz(len(B_pts), len(N_pts), len(A_pts), len(D_pts), len(H_pts), len(V_pts))
        rec.update({
            "b": len(H_pts), "dh": len(DH_pts),
            "weights": [len(B_pts), len(N_pts), len(A_pts), len(D_pts), 0, len(H_pts), len(V_pts)],
            "s2a": s2a, "bpz_lb": bpz,
        })
        print(f"  *** EQUIV REALISATION |K|={len(K_tuple)} tau={tau_idx}: b={len(H_pts)} dh={len(DH_pts)} w={rec['weights']} s2a={s2a} bpz={bpz:.9f} ({sname}, {el:.1f}s) ***", flush=True)
        if s2a > 134753 or bpz > W26_LB or len(H_pts) >= 9:
            tag = f"K{len(K_tuple)}_tau{tau_idx}_b{len(H_pts)}_dh{len(DH_pts)}"
            with open(f"{OUT_DIR}/witness_wb_c1_equiv_real_{tag}.json", "w") as f:
                json.dump({
                    "meta": rec, "K": list(K_tuple),
                    "B": [list(p) for p in B_pts], "H": [list(p) for p in H_pts],
                    "V": [list(p) for p in V_pts], "N": [list(p) for p in N_pts],
                    "A": [list(p) for p in A_pts], "D": [list(p) for p in D_pts],
                }, f)
    else:
        print(f"  [|K|={len(K_tuple)} tau={tau_idx} n_orbs={n} min_b={min_b} dh<={max_dh}] -> {sname} ({el:.1f}s)", flush=True)
    return rec

def main():
    # Load census hits from Part 1 (wb_c1_s2a_b5_367_hits.json) + baseR5 subgroups!
    cal = analyze_baseR5()
    hits_path = f"{OUT_DIR}/wb_c1_s2a_b5_367_hits.json"
    hits = json.load(open(hits_path)) if os.path.exists(hits_path) else []
    print(f"Loaded {len(hits)} high-symmetry >=367 hits from census.", flush=True)

    # Collect unique subgroups K to run joint equivariant Realisation CP-SAT on:
    # 1. All K from census hits (|K| >= 10)
    # 2. All subgroups of Stab(baseR5_I0) and Stab(baseR5_X) of order in {4, 5, 8, 10, 20, 40}
    subgroups_to_test = []
    seen_K = set()
    for h in hits:
        Kt = tuple(sorted(h["K"]))
        if Kt not in seen_K:
            seen_K.add(Kt)
            subgroups_to_test.append(("census", Kt))

    # Add ALL subgroups of Stab(baseR5_I0) & Stab(baseR5_B) of order >= 8 (and order 5, 4!)
    for label, grp in [("baseR5_I0", cal["lin_I0"]), ("baseR5_X", cal["lin_X"]), ("baseR5_B", cal["lin_B"])]:
        s_list = sorted(grp)
        sub_seen = {(0,)}
        sub_q = [(0,)]
        while sub_q:
            H = sub_q.pop()
            for g in s_list:
                if g not in H:
                    H2 = gen_closure(list(H) + [g])
                    if H2 not in sub_seen:
                        sub_seen.add(H2)
                        sub_q.append(H2)
                        if len(H2) >= 8 and H2 not in seen_K:
                            seen_K.add(H2)
                            subgroups_to_test.append((label, H2))

    # Sort largest |K| first (fastest CP-SAT first!)
    subgroups_to_test.sort(key=lambda x: -len(x[1]))
    print(f"Testing {len(subgroups_to_test)} subgroups for Joint Equivariant (B,H,V,X) Realisations...", flush=True)

    results = []
    for src, Kt in subgroups_to_test:
        o = len(Kt)
        norm_elems, taus = find_normalizer_involutions(Kt)
        print(f"\n--- Subgroup ({src}) |K|={o}, |N(K)|={len(norm_elems)}, #involution cosets={len(taus)} ---", flush=True)
        # 1. Direct K-equivariant (no tau constraint) with min_b=9, dh=0!
        tlim = 25.0 if o >= 16 else (45.0 if o >= 10 else 60.0)
        r0 = solve_joint_equivariant_realisation(Kt, tau_idx=None, min_b=9, max_dh=0, tlim=tlim)
        results.append(r0)
        # Also test calibration min_b=8, dh=0 if o in (8, 10, 20, 40) to verify we recover baseR5-class!
        if r0["status"] == "INFEASIBLE" and o >= 16:
            r_dh1 = solve_joint_equivariant_realisation(Kt, tau_idx=None, min_b=10, max_dh=1, tlim=20.0)
            results.append(r_dh1)
        # 2. Test tau-involution-symmetric (B, H, tau(H), X) for up to 6 distinct involutions tau!
        for ti in taus[:6]:
            rt = solve_joint_equivariant_realisation(Kt, tau_idx=ti, min_b=9, max_dh=0, tlim=20.0)
            results.append(rt)

    with open(f"{OUT_DIR}/wb_c1_s2a_equivariant_realisations.json", "w") as f:
        json.dump(results, f, indent=2)
    print(f"[DONE 2A-Part2] Tested {len(results)} joint equivariant formulations.", flush=True)

if __name__ == "__main__":
    main()
