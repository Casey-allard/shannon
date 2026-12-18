#!/usr/bin/env python3
"""
Stage 7 Priority #1: Refined >7-Letter BPZ Alphabet Check (LB-B Fast-Fail Gate)
--------------------------------------------------------------------------------
Tests whether partitioning baseR5's {B, N, A, D, O, H, V} (and non-isomorphic
367-crystal unions ref367 + C367_B + WIT_CAL5 + phiB_K3_maxH3) into finer
separation-profile sub-letters raises weighted Lovasz theta_w(Gamma_ns) or
exact weighted alpha(Gamma_ns^{boxtimes 2, 3})^{1/d} past Wave25Lower (3.2588391806).
"""
import json
import os
import sys
import time
import numpy as np
import cvxpy as cp
from scipy.optimize import milp, LinearConstraint, Bounds
import scipy.sparse as sp

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3")
import calibrate_and_verify as cv

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage7/lb_refined_bpz"
LOG_PATH = os.path.join(OUT_DIR, "refined_bpz.log")
BASER5_NPZ = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2/baseR5.npz"
C367B_TXT = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2/CRYSTAL367_tid6_s1_15_s2_228.txt"
CAL5_TXT = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL5_d5_sz367.txt"
PHIB_TXT = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1c_b5_and_t2/crystals_367/phiB_K3_maxH3.txt"

WAVE25_RATE = 3.258839180620259
WAVE25_5D = WAVE25_RATE ** 5  # 367.5485111...


def log(msg):
    ts = time.strftime("%H:%M:%S")
    line = f"[{ts}] {msg}"
    print(line, flush=True)
    with open(LOG_PATH, "a") as f:
        f.write(line + "\n")
        f.flush()


def build_nbr_lookup():
    """Exact closed neighborhood N[v] of size 3^5=243 for every v in Z_7^5."""
    nbrs = np.empty((16807, 243), dtype=np.int32)
    for idx in range(16807):
        nbrs[idx] = cv.closed_nbrs_5d(idx)
    return nbrs


def are_sep(set_a, set_b, nbrs):
    if not len(set_a) or not len(set_b):
        return True
    mask = np.zeros(16807, dtype=bool)
    mask[nbrs[np.asarray(set_a, dtype=np.int32)].ravel()] = True
    return not bool(mask[np.asarray(set_b, dtype=np.int32)].any())


def verify_letters(letters, nbrs):
    """Ensure every letter is an independent set in C_7^5 and build exact conflict adj."""
    m = len(letters)
    weights = np.array([len(s) for s in letters], dtype=np.int64)
    for i, s in enumerate(letters):
        arr = np.asarray(s, dtype=np.int32)
        assert len(arr) > 0, f"Empty letter {i}"
        # Self-indep check via nbrs minus self
        mask = np.zeros(16807, dtype=bool)
        for v in arr:
            assert not mask[v], f"Letter {i} is NOT independent at {v}"
            mask[nbrs[v]] = True
    adj = np.zeros((m, m), dtype=bool)
    for i in range(m):
        for j in range(i + 1, m):
            if not are_sep(letters[i], letters[j], nbrs):
                adj[i, j] = adj[j, i] = True
    return weights, adj


def compute_weighted_lovasz_theta(weights, adj):
    """
    Weighted Lovasz theta_w(G, w) via primal SDP:
      max  sum_{i} w_i * X_{ii}  ? Wait: standard weighted Lovasz theta!
    Exact dual formulation of theta(G, w) (Grötschel–Lovász–Schrijver):
      min t  s.t.  Z = Z^T, Z_{ii} = t - w_i (Wait: check orthonormal labeling!)
    Standard weighted primal SDP:
      max sqrt(w)^T X sqrt(w)  s.t. X >= 0 (PSD), tr(X) = 1, X_{ij} = 0 for edges {i,j} in G.
    Verify equivalence: on independent set S, take v_i = sqrt(w_i / W_S) -> v^T X v = W_S.
    """
    m = len(weights)
    if m == 0:
        return 0.0
    sw = np.sqrt(weights.astype(np.float64))
    Wmat = np.outer(sw, sw)
    X = cp.Variable((m, m), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    for i in range(m):
        for j in range(i + 1, m):
            if adj[i, j]:
                cons.append(X[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(Wmat, X))), cons)
    prob.solve(solver=cp.CLARABEL)
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        prob.solve(solver=cp.SCS, eps=1e-8, max_iters=200000)
    return float(prob.value)


def exact_q2_milp(weights, adj, label=""):
    """Exact MWIS on Gamma_ns^{boxtimes 2} using maximal cliques covering edges."""
    m = len(weights)
    w2 = np.outer(weights, weights).ravel().astype(np.float64)
    # Build strong product conflict graph on m^2 vertices: (a,b) ~ (c,d) iff (a==c or adj[a,c]) and (b==d or adj[b,d]) and (a,b)!=(c,d)
    n2 = m * m
    # Build sparse binary conflict edges & clique cover / greedy cliques + pair constraints
    rows, cols = [], []
    # Quick Bron-Kerbosch on tiny G_1 (with self-loops conceptual -> clique in strong product)
    adj_self = adj.copy()
    np.fill_diagonal(adj_self, True)
    cliques_1 = []
    # Find all maximal cliques of adj_self (every vertex + adjacent pairs form clique)
    def bk(R, P, X):
        if not P and not X:
            cliques_1.append(list(R))
            return
        u = next(iter(P | X))
        nbr_u = {j for j in range(m) if j != u and adj[u, j]}
        for v in list(P - nbr_u):
            nbr_v = {j for j in range(m) if j != v and adj[v, j]}
            bk(R | {v}, P & nbr_v, X & nbr_v)
            P.remove(v)
            X.add(v)
    bk(set(), set(range(m)), set())
    # In strong product, every C_1 x C_2 (for maximal cliques C_1, C_2 of Gamma_ns) is a clique!
    constraints = []
    for c1 in cliques_1:
        for c2 in cliques_1:
            vars_in = [a * m + b for a in c1 for b in c2]
            if len(vars_in) > 1:
                constraints.append(vars_in)
    # Verify clique constraints cover every conflict edge of G^2
    edge_covered = set()
    for vs in constraints:
        for i in range(len(vs)):
            for j in range(i + 1, len(vs)):
                u, v = vs[i], vs[j]
                edge_covered.add((min(u, v), max(u, v)))
    extra = 0
    for a in range(m):
        for b in range(m):
            u = a * m + b
            for c in range(m):
                if not adj_self[a, c]:
                    continue
                for d in range(m):
                    if not adj_self[b, d]:
                        continue
                    v = c * m + d
                    if u < v and (u, v) not in edge_covered:
                        constraints.append([u, v])
                        edge_covered.add((u, v))
                        extra += 1
    r_idx, c_idx = [], []
    for k, vs in enumerate(constraints):
        for v in vs:
            r_idx.append(k)
            c_idx.append(v)
    A = sp.csc_matrix((np.ones(len(r_idx)), (r_idx, c_idx)), shape=(len(constraints), n2))
    res = milp(
        c=-w2,
        integrality=np.ones(n2, dtype=int),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A, -np.inf, np.ones(len(constraints))),
    )
    assert res.success, f"MILP failed for {label}: {res.message}"
    val = int(round(-res.fun))
    return val, val ** 0.1, len(cliques_1), len(constraints)


def load_5d_txt(path):
    pts = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            coords = [int(x) for x in line.replace(",", " ").split()]
            if len(coords) == 5:
                pts.append(cv.v_to_id(coords))
    assert len(pts) == 367, f"Expected 367 in {path}, got {len(pts)}"
    return sorted(pts)


def partition_by_ref_signature(letters_dict, nbrs):
    """
    Partition each vertex v in each letter P_a by its EXACT boolean signature of
    which sets {P_b} hit N[v] vs miss N[v]! This is the finest lossless equivalence
    partition preserving independence and exact inter-letter Sep relations.
    """
    names = list(letters_dict.keys())
    masks = {}
    for k, pts in letters_dict.items():
        m = np.zeros(16807, dtype=bool)
        if len(pts):
            m[nbrs[np.asarray(pts, dtype=np.int32)].ravel()] = True
        masks[k] = m

    refined = []
    refined_names = []
    for k in names:
        buckets = {}
        for v in letters_dict[k]:
            sig = tuple(1 if masks[k2][v] else 0 for k2 in names if k2 != k)
            buckets.setdefault(sig, []).append(v)
        for idx, (sig, grp) in enumerate(sorted(buckets.items(), key=lambda kv: -len(kv[1]))):
            refined.append(grp)
            refined_names.append(f"{k}_{idx}")
    return refined, refined_names


def main():
    if os.path.exists(LOG_PATH):
        os.remove(LOG_PATH)
    t0 = time.time()
    log("=== STAGE 7 PRIORITY #1: REFINED >7-LETTER BPZ ALPHABET CHECK ===")
    nbrs = build_nbr_lookup()

    d = np.load(BASER5_NPZ)
    base = {k: d[k].tolist() for k in ['B', 'N', 'A', 'D', 'O', 'H', 'V']}
    log(f"Loaded baseR5 counts: " + ", ".join(f"{k}={len(v)}" for k, v in base.items()))

    # 1. Baseline 7-letter check
    w0, adj0 = verify_letters([base[k] for k in ['B', 'N', 'A', 'D', 'O', 'H', 'V']], nbrs)
    th0 = compute_weighted_lovasz_theta(w0, adj0)
    q2_0, r2_0, nc0, _ = exact_q2_milp(w0, adj0, "base7")
    log(f"[1. BASE 7-LETTER] m=7, theta_w={th0:.6f} (5D_rate={th0**0.2:.8f}), q2={q2_0} (rate={r2_0:.8f}), cliques={nc0}")

    # 2. Exact separation-signature partition of baseR5 (split A,D,H,V,O,B,N by exact nbr signatures!)
    ref_sets, ref_names = partition_by_ref_signature(base, nbrs)
    w1, adj1 = verify_letters(ref_sets, nbrs)
    th1 = compute_weighted_lovasz_theta(w1, adj1)
    q2_1, r2_1, nc1, _ = exact_q2_milp(w1, adj1, "sig_refined")
    log(f"[2. SIG-PARTITIONED baseR5] m={len(ref_sets)}, theta_w={th1:.6f} (5D_rate={th1**0.2:.8f}), q2={q2_1} (rate={r2_1:.8f}), cliques={nc1}")
    # Also test WITHOUT O, splitting only vs B,N,A,D,H,V
    base_noO = {k: base[k] for k in ['B', 'N', 'A', 'D', 'H', 'V']}
    ref_noO, _ = partition_by_ref_signature(base_noO, nbrs)
    w1b, adj1b = verify_letters(ref_noO, nbrs)
    th1b = compute_weighted_lovasz_theta(w1b, adj1b)
    q2_1b, r2_1b, nc1b, _ = exact_q2_milp(w1b, adj1b, "sig_noO")
    log(f"[2b. SIG-PARTITIONED no-O] m={len(ref_noO)}, theta_w={th1b:.6f}, q2={q2_1b} (rate={r2_1b:.8f})")

    # 3. Full-atom split inside baseR5 small frontier: keep B and N lumped OR partition {A,D,H,V,O} into INDIVIDUAL SINGLETON vertices (m <= 90)!
    # Check if splitting every element of A(19)+D(26)+H(8)+V(8)+O(8) into singletons (69 atoms) + B(1) + N(1) or N's sig classes increases theta_w or q2!
    # Also split N by exact neighborhood into A,D,H,V,O!
    n_buckets = {}
    masks_small = {}
    for k in ['A', 'D', 'O', 'H', 'V']:
        m = np.zeros(16807, dtype=bool)
        m[nbrs[np.asarray(base[k], dtype=np.int32)].ravel()] = True
        masks_small[k] = m
    for v in base['N']:
        sig = tuple(1 if masks_small[k][v] else 0 for k in ['A', 'D', 'O', 'H', 'V'])
        n_buckets.setdefault(sig, []).append(v)
    atom_letters = [base['B']] + list(n_buckets.values()) + [[v] for k in ['A', 'D', 'O', 'H', 'V'] for v in base[k]]
    log(f"Building singleton-frontier alphabet: B + {len(n_buckets)} N-sig classes + 69 singletons (total m={len(atom_letters)})...")
    w2, adj2 = verify_letters(atom_letters, nbrs)
    th2 = compute_weighted_lovasz_theta(w2, adj2)
    log(f"[3. FULL-SINGLETON FRONTIER] m={len(atom_letters)}, theta_w={th2:.6f} (vs base {th0:.6f}, Wave25_5D={WAVE25_5D:.6f})")
    if len(atom_letters) <= 160:
        q2_2, r2_2, nc2, ncon2 = exact_q2_milp(w2, adj2, "singleton_frontier")
        log(f"[3. EXACT q=2 MILP] q2={q2_2} (rate={r2_2:.8f}), cliques={nc2}, constraints={ncon2}")

    # 4. Also test baseR5 + extra separated pockets from C367_B, WIT_CAL5, phiB_K3_maxH3, and shifted I0/I1
    # Any disjoint or overlapping independent set from C367_B / WIT_CAL5 / phiB added as whole or refined letters:
    c367b = load_5d_txt(C367B_TXT)
    cal5 = load_5d_txt(CAL5_TXT)
    phib = load_5d_txt(PHIB_TXT)
    base_3 = {
        'I0': d['I0'].tolist(), 'I1': d['I1'].tolist(), 'X': d['X'].tolist(),
        'C367B': c367b, 'CAL5': cal5, 'PHIB': phib,
        'B': base['B'], 'N': base['N'], 'A': base['A'], 'D': base['D'], 'H': base['H'], 'V': base['V'],
    }
    # Check disjoint subsets of (C367B, CAL5, PHIB) wrt Sep against base sets, plus full union partition of vertices in I0 ∪ I1 ∪ X ∪ O
    #Wait: for overlapping sets, simply keep distinct named letters [B, N, A, D, O, H, V, C367B_min_B_sep...]?
    # Better: partition (C367B \ I0), (CAL5 \ I0), (PHIB \ I0) etc., AND test theta_w of overlapping letters (Wait: in G_ns^{boxtimes 2}, overlapping letters ARE valid if independent!)
    # Check: YES! In Realisation (A, sep), two distinct letters a != b DO NOT NEED TO BE DISJOINT if ¬sep(a,b)! Because edge a~b in G_ns blocks (a, x) and (b, x) from appearing together in S!
    overlap_letters = [base['B'], base['N'], base['A'], base['D'], base['O'], base['H'], base['V'],
                       c367b, cal5, phib]
    # Also add single-axis shifts of ref367 / I0 / C367B / CAL5? Wait: shifts inside B_5 preserve crystal! Add I0 \ B = H etc. and intersections C367B ∩ N[H]^c, etc.
    c367b_noH = [v for v in c367b if not masks_small['H'][v]]
    c367b_noV = [v for v in c367b if not masks_small['V'][v]]
    c367b_noHV = [v for v in c367b if not masks_small['H'][v] and not masks_small['V'][v]]
    cal5_noHV = [v for v in cal5 if not masks_small['H'][v] and not masks_small['V'][v]]
    phib_noHV = [v for v in phib if not masks_small['H'][v] and not masks_small['V'][v]]
    for arr in [c367b_noH, c367b_noV, c367b_noHV, cal5_noHV, phib_noHV]:
        if len(arr):
            overlap_letters.append(arr)
    w3, adj3 = verify_letters(overlap_letters, nbrs)
    th3 = compute_weighted_lovasz_theta(w3, adj3)
    q2_3, r2_3, nc3, _ = exact_q2_milp(w3, adj3, "multi_crystal_overlap")
    log(f"[4. MULTI-CRYSTAL OVERLAP ALPHABET] m={len(overlap_letters)}, theta_w={th3:.6f} (5D_rate={th3**0.2:.8f}), q2={q2_3} (rate={r2_3:.8f})")

    # 5. Summary Verdict
    best_th = max(th0, th1, th1b, th2, th3)
    best_q2 = max(q2_0, q2_1, q2_1b, q2_3)
    log(f"=== SUMMARY ({time.time()-t0:.2f}s) | max_theta_w={best_th:.6f} (vs base7={th0:.6f}, need>{WAVE25_5D:.6f}) | max_q2={best_q2} (vs 134753, target>=135092) ===")
    results = {
        "base7": {"m": 7, "theta_w": th0, "q2": q2_0},
        "sig_partitioned": {"m": len(ref_sets), "theta_w": th1, "q2": q2_1},
        "sig_noO": {"m": len(ref_noO), "theta_w": th1b, "q2": q2_1b},
        "singleton_frontier": {"m": len(atom_letters), "theta_w": th2},
        "multi_crystal_overlap": {"m": len(overlap_letters), "theta_w": th3, "q2": q2_3},
        "elapsed_s": time.time() - t0,
    }
    with open(os.path.join(OUT_DIR, "results.json"), "w") as f:
        json.dump(results, f, indent=2)


if __name__ == "__main__":
    main()
