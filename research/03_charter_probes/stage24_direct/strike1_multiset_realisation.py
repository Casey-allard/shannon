#!/usr/bin/env python3
"""
Stage 24 Direct Strike 1: Multi-Set Venn Realisation H_L in C_7^5
Targeting Theta(C_7) > 3.258840066218353 (Wave26Lower).

1. Loads baseR5 (7 letters B,N,A,D,O,H,V + 367-sets I_H, I_V, I_S, X) + 126 distinct
   367-crystals from stage20/engines/c2_highport_367_pool.json + z5_cold_367 + W55555.
2. Uses 5D FFT cross-correlation over Aut(C_7^5) to align distinct 367-crystals and
   find maximal-overlap & complementary images of I_H and X.
3. Builds exact disjoint Venn-diagram partitions (atoms P_1..P_L with weights w_i=|P_i|
   and exact C_7^5 conflict graph H_L) for m = 3, 4, 5, 6, 8, 12 families (+ S_1 ports).
4. Computes exact weighted Lovasz theta_w(H_L)^{1/5}; kills anything <= 3.2588400662;
   runs exact CP-SAT on q=2 (and q=3 if tractable) for promising H_L!
"""
import itertools
import json
import math
import os
import re
import sys
import time
from collections import Counter, defaultdict

import cvxpy as cp
import numpy as np
from ortools.sat.python import cp_model

W26_LB = 3.258840066218353
NV5 = 7 ** 5
P7 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)


def enc5(t):
    return (((t[0] * 7 + t[1]) * 7 + t[2]) * 7 + t[3]) * 7 + t[4]


def dec5(v):
    return ((v // 2401) % 7, (v // 343) % 7, (v // 49) % 7, (v // 7) % 7, v % 7)


def build_c7_5_closed_nbr():
    """Exact boolean adjacency matrix / closed neighborhood index list for C_7^5 (16,807v)."""
    pts = np.array([dec5(v) for v in range(NV5)], dtype=np.int32)
    offs = np.array(np.meshgrid(*[[-1, 0, 1]] * 5, indexing="ij")).reshape(5, -1).T.astype(np.int32)
    # 16807 x 243 integer array of closed neighbors
    cnbr = ((pts[:, None, :] + offs[None, :, :]) % 7) @ P7
    return pts, cnbr


def verify_is(idx_set, cnbr):
    arr = np.fromiter(idx_set, dtype=np.int32)
    s = set(arr.tolist())
    for u in arr:
        nbrs = cnbr[u]
        # self is in cnbr[u], allow u itself
        hits = [int(v) for v in nbrs if int(v) != int(u) and int(v) in s]
        if hits:
            return False
    return True


def parse_trie7(s, depth=5):
    tokens = re.findall(r"\.node|\.empty|\.leaf|\(|\)", s)
    pos = [0]

    def parse(d, prefix):
        tok = tokens[pos[0]]
        if tok == "(":
            pos[0] += 1
            res = parse(d, prefix)
            assert tokens[pos[0]] == ")"
            pos[0] += 1
            return res
        elif tok == ".empty":
            pos[0] += 1
            return []
        elif tok == ".leaf":
            pos[0] += 1
            return [tuple(prefix)]
        elif tok == ".node":
            pos[0] += 1
            out = []
            for digit in range(7):
                out.extend(parse(d - 1, prefix + [digit]))
            return out
        raise ValueError(tok)

    return parse(depth, [])


def load_baseR5_exact():
    txt = open("/home/callard/shannon/ShannonC7/TandonDataLower.lean").read()
    tries = {}
    for m in re.finditer(r"def\s+(t[A-Za-z0-9_]+)\s*:\s*Trie7\s+5\s*:=\s*(.+)", txt):
        tries[m.group(1)] = parse_trie7(m.group(2))
    parts = {
        "B": {enc5(p) for p in tries["tB5"]},
        "N": {enc5(p) for p in tries["tX05"]},
        "A": {enc5(p) for p in tries["tXV5"]},
        "D": {enc5(p) for p in tries["tXH5"]},
        "O": {enc5(p) for p in tries["tS5"]},
        "H": {enc5(p) for p in tries["tPH5"]},
        "V": {enc5(p) for p in tries["tPV5"]},
    }
    I_H = parts["B"] | parts["H"]
    I_V = parts["B"] | parts["V"]
    I_S = parts["B"] | parts["O"]
    X = parts["N"] | parts["A"] | parts["D"]
    return parts, I_H, I_V, I_S, X


def weighted_lovasz_theta(adj, weights):
    """Exact weighted Lovasz theta(H_L, w) via CLARABEL SDP."""
    n = len(weights)
    w = np.asarray(weights, dtype=np.float64)
    active = [i for i in range(n) if w[i] > 0]
    m = len(active)
    if m == 0:
        return 0.0
    sw = np.sqrt(w[active])
    Wmat = np.outer(sw, sw)
    X = cp.Variable((m, m), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    for a in range(m):
        ia = active[a]
        for b in range(a + 1, m):
            ib = active[b]
            if adj[ia, ib]:
                cons.append(X[a, b] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(Wmat, X))), cons)
    try:
        prob.solve(solver=cp.CLARABEL)
    except Exception:
        prob.solve(solver=cp.SCS, eps=1e-8, max_iters=30000)
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        prob.solve(solver=cp.SCS, eps=1e-7, max_iters=50000)
    return float(prob.value)


def build_venn_realisation(sets_list, cnbr, include_disjoint_pairs_only=False):
    """Partition union of sets_list (each a Python set of vertex indices in 0..16806)
    into disjoint Venn atoms P_0..P_{L-1}. Since every atom is a subset of >=1 IS,
    every atom itself is an IS of C_7^5! Returns atoms, weights, adj (L x L exact conflict).
    """
    all_v = sorted(set().union(*sets_list))
    sig_to_verts = defaultdict(list)
    m = len(sets_list)
    for v in all_v:
        sig = tuple(1 if v in sets_list[i] else 0 for i in range(m))
        sig_to_verts[sig].append(v)
    atoms = [sorted(vs) for _, vs in sorted(sig_to_verts.items(), key=lambda kv: (-len(kv[1]), kv[0]))]
    weights = [len(a) for a in atoms]
    L = len(atoms)
    # Vertex -> atom id map
    v2a = np.full(NV5, -1, dtype=np.int32)
    for idx, atom in enumerate(atoms):
        for v in atom:
            v2a[v] = idx
    adj = np.zeros((L, L), dtype=np.int8)
    for i, atom in enumerate(atoms):
        nbr_verts = cnbr[np.array(atom, dtype=np.int32)].ravel()
        hit_atoms = set(v2a[nbr_verts].tolist())
        hit_atoms.discard(-1)
        hit_atoms.discard(i)
        for j in hit_atoms:
            adj[i, j] = 1
            adj[j, i] = 1
    return atoms, weights, adj


def build_realisation_from_parts(parts_dict, cnbr):
    names = list(parts_dict.keys())
    atoms = [sorted(parts_dict[k]) for k in names]
    weights = [len(a) for a in atoms]
    L = len(atoms)
    # Build conflict graph: two atoms i != j conflict iff overlap OR edge in C_7^5
    # Note: for baseR5, parts ARE NOT pairwise disjoint (e.g. N and B share 150 vertices)!
    adj = np.zeros((L, L), dtype=np.int8)
    nbr_sets = []
    for atom in atoms:
        nbr_sets.append(set(cnbr[np.array(atom, dtype=np.int32)].ravel().tolist()))
    atom_sets = [set(a) for a in atoms]
    for i in range(L):
        for j in range(i + 1, L):
            if atom_sets[i] & nbr_sets[j]:
                adj[i, j] = 1
                adj[j, i] = 1
    return names, atoms, weights, adj


def best_aut_align(src_pts_idx, target_fft_conj, pts_arr, neg_idx, sample_perms=None):
    """Find g in D_7^5 x S_5 + shift t maximizing |g(src)+t cap target| via 5D FFT."""
    ind = np.zeros((7,) * 5, dtype=np.float32)
    coords = pts_arr[list(src_pts_idx)]
    ind[coords[:, 0], coords[:, 1], coords[:, 2], coords[:, 3], coords[:, 4]] = 1.0
    fI = np.fft.fftn(ind).astype(np.complex64)
    if sample_perms is None:
        sample_perms = list(itertools.permutations(range(5)))
    best_ov = -1
    best_params = None
    for perm in sample_perms:
        fp0 = np.transpose(fI, perm)
        for fm in range(32):
            fp = fp0
            for ax in range(5):
                if (fm >> ax) & 1:
                    fp = np.take(fp, neg_idx, axis=ax)
            cc = np.rint(np.fft.ifftn(fp * target_fft_conj).real).astype(np.int32)
            mx = int(cc.max())
            if mx > best_ov:
                best_ov = mx
                sh = tuple(int(c) for c in np.unravel_index(int(np.argmax(cc)), (7,) * 5))
                best_params = (perm, fm, sh)
    perm, fm, sh = best_params
    # Verify exact reconstruction sign (+/- sh)
    best_set = None
    best_check = -1
    for sgn in (1, -1):
        new_coords = []
        for p in coords:
            q = [int(p[perm[k]]) for k in range(5)]
            q = [((-q[k]) % 7 if ((fm >> k) & 1) else q[k]) for k in range(5)]
            q = tuple((q[k] + sgn * sh[k]) % 7 for k in range(5))
            new_coords.append(enc5(q))
        yield_set = set(new_coords)
        if best_set is None:
            best_set = yield_set
            best_check = len(yield_set)
        # Return tuple so caller can intersect with target
        if best_check != -1:
            yield_pair = (yield_set, sgn)
    # Try both signs cleanly
    cands = []
    for sgn in (1, -1):
        nc = []
        for p in coords:
            q = [int(p[perm[k]]) for k in range(5)]
            q = [((-q[k]) % 7 if ((fm >> k) & 1) else q[k]) for k in range(5)]
            q = tuple((q[k] + sgn * sh[k]) % 7 for k in range(5))
            nc.append(enc5(q))
        cands.append(set(nc))
    return best_ov, cands, (perm, fm, sh)


def solve_cpsat_strong_power(adj, weights, q, time_limit=15.0):
    """Exact weighted independence number of H_L^{boxtimes q} (up to solvable L^q <= ~4000)."""
    L = len(weights)
    N = L ** q
    if N > 5000:
        return None, None, "TOO_LARGE"
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(N)]
    tuples = list(itertools.product(range(L), repeat=q))
    w_prod = []
    for tup in tuples:
        w = 1
        for a in tup:
            w *= weights[a]
        w_prod.append(w)
    # Symmetry break first nontrivial pair? No, weights differ -> full exact!
    # Add non-edge conflicts in H_L^q
    # u != v adjacent iff for all c, u_c == v_c or adj[u_c, v_c] == 1
    nonadj = [[1 if (i == j or adj[i, j]) else 0 for j in range(L)] for i in range(L)]
    # Better: use greedy clique cover of H_L^q? Pairwise suffices for fast check if E is moderate,
    # or maximal cliques of H_L -> edge-clique cover!
    # Direct pairwise for N <= 2500 is fine
    for i in range(N):
        if w_prod[i] == 0:
            model.Add(x[i] == 0)
            continue
        ti = tuples[i]
        for j in range(i + 1, N):
            if w_prod[j] == 0:
                continue
            tj = tuples[j]
            ok = True
            for c in range(q):
                if not nonadj[ti[c]][tj[c]]:
                    ok = False
                    break
            if ok:
                model.Add(x[i] + x[j] <= 1)
    model.Maximize(sum(w_prod[i] * x[i] for i in range(N) if w_prod[i] > 0))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 16
    status = solver.Solve(model)
    status_name = solver.StatusName(status)
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        best_val = int(round(solver.ObjectiveValue()))
        dual_val = int(round(solver.BestObjectiveBound()))
        return best_val, dual_val, status_name
    return None, None, status_name


def greedy_and_sa_power(adj, weights, q, iters=30000):
    """Fast randomized/greedy search for H_L^{boxtimes q} when L^q > 2500."""
    L = len(weights)
    tuples = list(itertools.product(range(L), repeat=q))
    N = len(tuples)
    w_prod = np.array([math.prod(weights[a] for a in t) for t in tuples], dtype=np.int64)
    closed = (adj + np.eye(L, dtype=np.int8)) > 0
    # Build adjacency bitsets or lists if N <= 15000
    if N > 15000:
        return None
    T_arr = np.array(tuples, dtype=np.int32)
    best = 0
    order = np.argsort(-w_prod)
    # Deterministic weight-greedy + perturbed greedy
    rng = np.random.default_rng(42)
    nbr_list = []
    for i in range(N):
        t = T_arr[i]
        # compatible mask over c
        m = closed[t[0]][T_arr[:, 0]]
        for c in range(1, q):
            m = m & closed[t[c]][T_arr[:, c]]
        m[i] = False
        nbr_list.append(np.nonzero(m)[0].astype(np.int32))
    # 200 randomized greedy starts
    for trial in range(100):
        if trial == 0:
            perm = order
        else:
            scores = w_prod * rng.uniform(0.5, 1.5, size=N)
            perm = np.argsort(-scores)
        blocked = np.zeros(N, dtype=bool)
        sel = []
        tot = 0
        for idx in perm:
            if not blocked[idx] and w_prod[idx] > 0:
                sel.append(idx)
                tot += int(w_prod[idx])
                blocked[nbr_list[idx]] = True
        if tot > best:
            best = tot
    return best


def main():
    t0 = time.time()
    print("=== STRIKE 1: MULTI-SET VENN REALISATION H_L IN C_7^5 ===", flush=True)
    pts_arr, cnbr = build_c7_5_closed_nbr()
    parts_b5, I_H, I_V, I_S, X = load_baseR5_exact()
    for name, s in [("I_H", I_H), ("I_V", I_V), ("I_S", I_S), ("X", X)]:
        assert len(s) == 367 and verify_is(s, cnbr), f"{name} invalid"
    print(f"Loaded exact baseR5 367-sets cleanly in {time.time()-t0:.2f}s.", flush=True)

    # 1. Calibrate baseR5 7-letter realization & Venn partition of {I_H, I_V, I_S, X}
    names_b5, atoms_b5, w_b5, adj_b5 = build_realisation_from_parts(parts_b5, cnbr)
    th_b5 = weighted_lovasz_theta(adj_b5, w_b5)
    print(f"[Calib baseR5 H_7] w={w_b5}, theta_w={th_b5:.6f}, theta^(1/5)={th_b5**0.2:.9f}", flush=True)
    val2, ub2, st2 = solve_cpsat_strong_power(adj_b5, w_b5, 2, time_limit=10.0)
    print(f"[Calib baseR5 H_7^2] alpha_w={val2} (ub={ub2}, {st2}), rate={val2**0.1:.9f}", flush=True)

    results = {
        "w26_lb": W26_LB,
        "calib_baseR5": {
            "weights": w_b5,
            "theta_w": th_b5,
            "theta_rate": th_b5 ** 0.2,
            "q2_val": val2,
            "q2_ub": ub2,
            "q2_rate": (val2 ** 0.1) if val2 else None,
        },
        "experiments": [],
    }

    # 2. Align all 126 crystals from c2_highport_367_pool.json + z5_cold_367 + W55555 to I_H AND to X!
    pool_raw = json.load(open("/home/callard/shannon/research/02_discovery_stages/stage20/engines/c2_highport_367_pool.json"))
    z5_raw = json.load(open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_wa_b5_quotients.json"))["z5_cold_367"]["pts"]
    w5_raw = json.load(open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"))["vertices"]

    candidates = [("I_H", I_H), ("I_V", I_V), ("I_S", I_S), ("X", X),
                  ("z5_cold_367", {enc5(tuple(p)) for p in z5_raw}),
                  ("W55555_367", {enc5(tuple(p)) for p in w5_raw})]
    for idx, c in enumerate(pool_raw["crystals"][:25]):  # top 25 high-port crystals
        candidates.append((f"pool_{idx}", set(c["verts"])))

    neg_idx = np.array([0, 6, 5, 4, 3, 2, 1], dtype=np.int32)
    ind_IH = np.zeros((7,) * 5, dtype=np.float32)
    coords_IH = pts_arr[list(I_H)]
    ind_IH[coords_IH[:, 0], coords_IH[:, 1], coords_IH[:, 2], coords_IH[:, 3], coords_IH[:, 4]] = 1.0
    f_IH_conj = np.conj(np.fft.fftn(ind_IH)).astype(np.complex64)

    ind_X = np.zeros((7,) * 5, dtype=np.float32)
    coords_X = pts_arr[list(X)]
    ind_X[coords_X[:, 0], coords_X[:, 1], coords_X[:, 2], coords_X[:, 3], coords_X[:, 4]] = 1.0
    f_X_conj = np.conj(np.fft.fftn(ind_X)).astype(np.complex64)

    print("Aligning distinct crystals to I_H via full 3,840 x 16,807 5D FFT...", flush=True)
    aligned_to_IH = []
    seen_sets = {frozenset(I_H): "I_H", frozenset(I_V): "I_V", frozenset(I_S): "I_S", frozenset(X): "X"}
    t_al = time.time()
    for cname, cset in candidates:
        if cname in ("I_H", "I_V", "I_S", "X"):
            continue
        assert len(cset) == 367 and verify_is(cset, cnbr)
        best_ov, pair_sets, _ = best_aut_align(cset, f_IH_conj, pts_arr, neg_idx)
        chosen = max(pair_sets, key=lambda s: len(s & I_H))
        ov = len(chosen & I_H)
        fz = frozenset(chosen)
        if fz not in seen_sets:
            seen_sets[fz] = cname + "_alIH"
            aligned_to_IH.append((ov, cname + "_alIH", chosen))
        # Also align to X!
        best_ovX, pair_setsX, _ = best_aut_align(cset, f_X_conj, pts_arr, neg_idx)
        chosenX = max(pair_setsX, key=lambda s: len(s & X))
        ovX = len(chosenX & X)
        fzX = frozenset(chosenX)
        if fzX not in seen_sets:
            seen_sets[fzX] = cname + "_alX"
            aligned_to_IH.append((len(chosenX & I_H), cname + f"_alX(ovX={ovX})", chosenX))
    aligned_to_IH.sort(key=lambda x: -x[0])
    print(f"Found {len(aligned_to_IH)} distinct aligned 367-crystals in {time.time()-t_al:.1f}s! Top overlaps with I_H: {[(n, ov) for ov, n, _ in aligned_to_IH[:8]]}", flush=True)

    # 3. Also find high-overlap shifts & automorphisms of I_H with ITSELF!
    # Check all D_7^5 flips/shifts/perms that leave large overlap < 367 with I_H
    print("Scanning high-overlap Aut(C_7^5) images of I_H (using 5D FFT)...", flush=True)
    aut_IH_images = []
    # Check 3840 auts on I_H directly, collecting top overlaps strictly < 367
    ind = ind_IH
    fI = np.fft.fftn(ind).astype(np.complex64)
    seen_aut = {frozenset(I_H)}
    top_aut = []
    for perm in itertools.permutations(range(5)):
        fp0 = np.transpose(fI, perm)
        for fm in range(32):
            fp = fp0
            for ax in range(5):
                if (fm >> ax) & 1:
                    fp = np.take(fp, neg_idx, axis=ax)
            cc = np.rint(np.fft.ifftn(fp * f_IH_conj).real).astype(np.int32)
            # Get top 2 shifts strictly < 367 (or max < 367)
            flat_idx = np.argpartition(cc.ravel(), -4)[-4:]
            for fi in flat_idx:
                ov = int(cc.ravel()[fi])
                if ov >= 250 and ov < 367:
                    sh = tuple(int(c) for c in np.unravel_index(int(fi), (7,) * 5))
                    top_aut.append((ov, perm, fm, sh))
    top_aut.sort(key=lambda x: -x[0])
    # Reconstruct top 15 distinct Aut images of I_H
    for ov_approx, perm, fm, sh in top_aut[:40]:
        for sgn in (1, -1):
            nc = set()
            for p in coords_IH:
                q = [int(p[perm[k]]) for k in range(5)]
                q = [((-q[k]) % 7 if ((fm >> k) & 1) else q[k]) for k in range(5)]
                q = tuple((q[k] + sgn * sh[k]) % 7 for k in range(5))
                nc.add(enc5(q))
            ov = len(nc & I_H)
            fz = frozenset(nc)
            if 200 <= ov < 367 and fz not in seen_aut:
                seen_aut.add(fz)
                aut_IH_images.append((ov, f"autIH_ov{ov}_{len(aut_IH_images)}", nc))
                if len(aut_IH_images) >= 12:
                    break
        if len(aut_IH_images) >= 12:
            break
    aut_IH_images.sort(key=lambda x: -x[0])
    print(f"Top high-overlap Aut(I_H) images: {[(n, ov) for ov, n, _ in aut_IH_images]}", flush=True)

    # 4. Also check S_1 complement vertices of I_H (vertices outside I_H with <= 1 neighbor in I_H)
    IH_arr = np.array(sorted(I_H), dtype=np.int32)
    nbr_counts_IH = np.zeros(NV5, dtype=np.int32)
    for u in IH_arr:
        nbr_counts_IH[cnbr[u]] += 1
    deg1_S1 = [v for v in range(NV5) if v not in I_H and nbr_counts_IH[v] == 1]
    deg2_S2 = [v for v in range(NV5) if v not in I_H and nbr_counts_IH[v] == 2]
    print(f"External near-I_H vertices: deg_1 (S_1) = {len(deg1_S1)}, deg_2 = {len(deg2_S2)}", flush=True)

    # 5. Construct candidate multi-set Venn families & run Lovasz Theta + CP-SAT!
    families = [
        ("F1_baseR5_4sets(IH,IV,IS,X)", [I_H, I_V, I_S, X]),
        ("F2_IH_X_plus_4pool", [I_H, I_V, I_S, X] + [s for _, _, s in aligned_to_IH[:4]]),
        ("F3_IH_X_plus_8pool", [I_H, I_V, I_S, X] + [s for _, _, s in aligned_to_IH[:8]]),
        ("F4_IH_IV_IS_plus_4aut", [I_H, I_V, I_S] + [s for _, _, s in aut_IH_images[:4]]),
        ("F5_IH_X_plus_6aut", [I_H, I_V, I_S, X] + [s for _, _, s in aut_IH_images[:6]]),
        ("F6_IH_top4pool_singletonsS1", [I_H, I_V, I_S, X] + [s for _, _, s in aligned_to_IH[:2]] + [{v} for v in deg1_S1[:12]]),
        ("F7_12sets_mixed", [I_H, I_V, I_S, X] + [s for _, _, s in aligned_to_IH[:4]] + [s for _, _, s in aut_IH_images[:4]]),
        ("F8_z5cold_plus_3closest", [I_H, X] + [s for _, n, s in aligned_to_IH if "z5_cold" in n][:2] + [s for _, _, s in aligned_to_IH[:4]]),
    ]
    # Also add S_1-enriched baseR5 (split B + add top deg1/deg2 ports as singletons or subsets)
    for fname, s_list in families:
        atoms, weights, adj = build_venn_realisation(s_list, cnbr)
        L = len(atoms)
        if L > 180:
            # Keep top 120 largest-weight atoms to keep SDP instant
            idx_keep = np.argsort(-np.array(weights))[:120]
            atoms = [atoms[i] for i in idx_keep]
            weights = [weights[i] for i in idx_keep]
            adj = adj[np.ix_(idx_keep, idx_keep)]
            L = len(atoms)
        th = weighted_lovasz_theta(adj, weights)
        th_rate = th ** 0.2
        beats_ceil = th_rate > W26_LB
        entry = {
            "family": fname,
            "n_sets": len(s_list),
            "L_atoms": L,
            "sum_weights": int(sum(weights)),
            "max_atom": int(max(weights)),
            "theta_w": th,
            "theta_rate": th_rate,
            "beats_w26_ceiling": beats_ceil,
        }
        print(f"[{fname}] L={L} sum_w={sum(weights)} theta_w={th:.6f} theta^(1/5)={th_rate:.9f} beats_ceil={beats_ceil}", flush=True)
        if beats_ceil:
            # Exact q=2 if L <= 65, else greedy/SA
            if L <= 65:
                v2, ub2, st2 = solve_cpsat_strong_power(adj, weights, 2, time_limit=12.0)
                entry["q2_val"] = v2
                entry["q2_ub"] = ub2
                entry["q2_status"] = st2
                entry["q2_rate"] = (v2 ** 0.1) if v2 else None
                print(f"   -> q=2 CP-SAT: val={v2} ub={ub2} ({st2}) rate={v2**0.1:.9f}", flush=True)
            else:
                g2 = greedy_and_sa_power(adj, weights, 2)
                entry["q2_greedy"] = g2
                entry["q2_greedy_rate"] = (g2 ** 0.1) if g2 else None
                print(f"   -> q=2 greedy (L={L}): val={g2} rate={g2**0.1:.9f}", flush=True)
            if L <= 15:
                v3, ub3, st3 = solve_cpsat_strong_power(adj, weights, 3, time_limit=15.0)
                entry["q3_val"] = v3
                entry["q3_ub"] = ub3
                entry["q3_rate"] = (v3 ** (1.0 / 15.0)) if v3 else None
                print(f"   -> q=3 CP-SAT: val={v3} ub={ub3} ({st3}) rate={v3**(1/15):.9f}", flush=True)
        results["experiments"].append(entry)

    # 6. Extra: Test asymmetric baseR5 + 1 external high-overlap crystal Venn refinement (keeping L <= 25)!
    print("\nScanning ALL top-25 aligned crystals individually added to {I_H, I_V, I_S, X} (5-set Venn)...", flush=True)
    best_5set = None
    for ov, cname, cset in aligned_to_IH[:15] + aut_IH_images[:8]:
        atoms, weights, adj = build_venn_realisation([I_H, I_V, I_S, X, cset], cnbr)
        th = weighted_lovasz_theta(adj, weights)
        th_rate = th ** 0.2
        if best_5set is None or th_rate > best_5set["theta_rate"]:
            best_5set = {"extra": cname, "ov_IH": ov, "L": len(atoms), "theta_w": th, "theta_rate": th_rate}
        if th_rate > th_b5 ** 0.2 + 1e-6:
            print(f"  [!] 5-set {cname} (ov={ov}, L={len(atoms)}): theta_w={th:.6f}, rate={th_rate:.9f} (beats baseR5 theta!)", flush=True)
    results["best_5set"] = best_5set
    print(f"Best 5-set extension: {best_5set}", flush=True)

    out_path = "/home/callard/shannon/research/03_charter_probes/stage24_direct/strike1_out.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\n=== STRIKE 1 DONE in {time.time()-t0:.2f}s -> {out_path} ===", flush=True)


if __name__ == "__main__":
    main()
