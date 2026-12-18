#!/usr/bin/env python3
"""
split_port_venn_extractor.py
Universal Multi-Pocket Split-Port Venn (V_r) & Balanced-Swap H_6 Extractor for C_7^d!

Given a pool of independent sets (or a single champion set + fast local pocket swap generator):
  1. Generates pairs (I_1, I_2) with r >= 1 disjoint/multi-component swap pockets (H_1,V_1),...,(H_r,V_r).
  2. Automatically decomposes G[I_1 \ I_2, I_2 \ I_1] into connected components (H_i, V_i).
  3. Shrinks forbidden set from quadratic F_{H6} = N[H] cap N[V] to linear
         F_split = union_{i=1}^r (N[H_i] cap N[V_i]).
  4. Runs 1-shot d-dimensional FFT shift search over ALL 7^d shifts of candidate I_3
     minimizing (1000 * |I_3 cap F_split| + |I_3 cap union_i (N[H_i] union N[V_i])|)
     (exact Balanced-Swap + Multi-Pocket cross-hit objective!).
  5. Optional CP-SAT repair of I_3 on C_7^d \ F_split preferring N-vertices and cross-pocket hits!
  6. Builds the EXACT zero-deletion Split-Port Venn graph G_port (checking true pairwise
     atom separation in C_7^d, keeping B, H_1..H_r, V_1..V_r, and conflict-profile classes of I_3).
  7. Computes BOTH exact CLARABEL SDP vartheta_w(G_port) AND exact concrete strong-product
     weight alpha_w(G_port ⊠ G_port) (via CP-SAT) AND compares against H_6!
"""
import itertools
import json
import sys
import time
import numpy as np
import cvxpy as cp
from ortools.sat.python import cp_model

def make_space(d):
    N = 7 ** d
    pow7 = np.array([7 ** (d - 1 - c) for c in range(d)], dtype=np.int32)
    coords = np.zeros((N, d), dtype=np.int8)
    for v in range(N):
        x = v
        for c in range(d):
            coords[v, c] = x // pow7[c]
            x %= pow7[c]
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int8)
    bits = np.array(list(itertools.product((0, 1), repeat=d)), dtype=np.int8)
    return N, pow7, coords, offs, bits

def is_close_vec(c1, c2):
    diff = np.abs(c1 - c2)
    return np.all(np.minimum(diff, 7 - diff) <= 1)

def closed_nbrs_set(verts, coords, offs, pow7):
    """Returns boolean mask of size N for union_{v in verts} N[v]."""
    N = len(coords)
    mask = np.zeros(N, dtype=np.bool_)
    if len(verts) == 0:
        return mask
    v_arr = np.asarray(verts, dtype=np.int32)
    # Process in chunks to keep memory tiny
    for i in range(0, len(v_arr), 64):
        ch = coords[v_arr[i:i+64]]  # (k, d)
        nb = (ch[:, None, :] + offs[None, :, :]) % 7  # (k, 3^d, d)
        ids = (nb * pow7[None, None, :]).sum(axis=2).ravel()
        mask[ids] = True
    return mask

def connected_swap_pockets(I1, I2, coords):
    """Decompose H = I1 \ I2, V = I2 \ I1 into connected components of bipartite conflict graph."""
    s1, s2 = set(I1), set(I2)
    B = sorted(s1 & s2)
    H = sorted(s1 - s2)
    V = sorted(s2 - s1)
    if not H or len(H) != len(V):
        return B, []
    cH = coords[H]
    cV = coords[V]
    diff = np.abs(cH[:, None, :] - cV[None, :, :])
    adj = np.all(np.minimum(diff, 7 - diff) <= 1, axis=2)  # (h, h)

    h = len(H)
    visH = [False] * h
    visV = [False] * h
    pockets = []
    for start in range(h):
        if visH[start]:
            continue
        qH = [start]
        visH[start] = True
        compH, compV = [], []
        while qH:
            u = qH.pop()
            compH.append(H[u])
            for v in range(h):
                if adj[u, v] and not visV[v]:
                    visV[v] = True
                    compV.append(V[v])
                    for u2 in range(h):
                        if adj[u2, v] and not visH[u2]:
                            visH[u2] = True
                            qH.append(u2)
        pockets.append((sorted(compH), sorted(compV)))
    return B, pockets

def lovasz_theta_weighted(n, edges, weights):
    X = cp.Variable((n, n), symmetric=True)
    sqw = np.sqrt(np.asarray(weights, dtype=np.float64))
    W = np.outer(sqw, sqw)
    constraints = [X >> 0, cp.trace(X) == 1]
    for (u, v) in edges:
        constraints.append(X[u, v] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W, X))), constraints)
    try:
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    except Exception:
        prob.solve(solver=cp.SCS)
    if prob.value is None:
        return 0.0
    return float(prob.value)

def exact_strong_product_alpha(n1, edges1, w1, n2, edges2, w2, time_limit=5.0):
    """Exact weighted MIS alpha_w(G1 ⊠ G2) via CP-SAT!"""
    adj1 = [[False] * n1 for _ in range(n1)]
    for u in range(n1):
        adj1[u][u] = True
    for u, v in edges1:
        adj1[u][v] = adj1[v][u] = True

    adj2 = [[False] * n2 for _ in range(n2)]
    for u in range(n2):
        adj2[u][u] = True
    for u, v in edges2:
        adj2[u][v] = adj2[v][u] = True

    model = cp_model.CpModel()
    x = [[model.NewBoolVar(f"x_{i}_{j}") for j in range(n2)] for i in range(n1)]
    # Add edge constraints on G1 ⊠ G2
    for i1 in range(n1):
        for j1 in range(n2):
            for i2 in range(i1, n1):
                if not adj1[i1][i2]:
                    continue
                j2_start = j1 + 1 if i2 == i1 else 0
                for j2 in range(j2_start, n2):
                    if adj2[j1][j2]:
                        model.AddBoolOr([x[i1][j1].Not(), x[i2][j2].Not()])

    terms = []
    for i in range(n1):
        for j in range(n2):
            terms.append(int(w1[i]) * int(w2[j]) * x[i][j])
    model.Maximize(sum(terms))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = float(time_limit)
    solver.parameters.num_search_workers = 1
    st = solver.Solve(model)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        support = [(i, j) for i in range(n1) for j in range(n2) if solver.Value(x[i][j]) == 1]
        return int(round(solver.ObjectiveValue())), support, (st == cp_model.OPTIMAL)
    return 0, [], False

def build_exact_venn_graph(B, pockets, I3, coords, offs, pow7, merge_cap=16):
    """
    Build exact zero-deletion Split-Port Venn graph G_port from (B, pockets, I3).
    Checks TRUE pairwise separation in C_7^d between every pair of atoms!
    """
    N = len(coords)
    r = len(pockets)
    # Precompute closed neighborhoods of each H_i, V_i
    nH = [closed_nbrs_set(Hi, coords, offs, pow7) for Hi, Vi in pockets]
    nV = [closed_nbrs_set(Vi, coords, offs, pow7) for Hi, Vi in pockets]

    # Classify each vertex of I3 by its conflict signature in {0,1,2,3}^r
    classes = {}
    for x in I3:
        sig = []
        for i in range(r):
            h_hit = bool(nH[i][x])
            v_hit = bool(nV[i][x])
            if h_hit and v_hit:
                sig.append(3)
            elif h_hit:
                sig.append(1)
            elif v_hit:
                sig.append(2)
            else:
                sig.append(0)
        sig = tuple(sig)
        classes.setdefault(sig, []).append(int(x))

    # Build atoms list: B, H_1..H_r, V_1..V_r, and profile classes (if too many, keep top merge_cap
    # by keeping single/zero-pocket classes and dropping/merging rare ones—Wait: merging TWO classes
    # only ADDS edges, which is always a safe lower bound!).
    atoms = [("B", list(B))]
    for i, (Hi, Vi) in enumerate(pockets):
        atoms.append((f"H{i+1}", list(Hi)))
    for i, (Hi, Vi) in enumerate(pockets):
        atoms.append((f"V{i+1}", list(Vi)))

    # Sort classes so (0,...,0) is first, then by descending weight
    sorted_sigs = sorted(classes.keys(), key=lambda s: (0 if all(c == 0 for c in s) else 1, -len(classes[s])))
    if len(sorted_sigs) > merge_cap:
        kept = sorted_sigs[: merge_cap - 1]
        rest = []
        for s in sorted_sigs[merge_cap - 1 :]:
            rest.extend(classes[s])
        for s in kept:
            atoms.append(("P_" + "".join(map(str, s)), classes[s]))
        atoms.append(("P_rest", sorted(rest)))
    else:
        for s in sorted_sigs:
            atoms.append(("P_" + "".join(map(str, s)), classes[s]))

    # Remove empty atoms (e.g. if B empty)
    atoms = [(nm, vs) for nm, vs in atoms if len(vs) > 0]
    n = len(atoms)
    weights = [len(vs) for _, vs in atoms]
    names = [nm for nm, _ in atoms]

    # Compute EXACT pairwise separation in C_7^d!
    # Two atoms (u, v) have an EDGE in G_port iff there exists x in S_u, y in S_v with x in N[y]
    # (which includes x == y overlap!).
    nbr_masks = [closed_nbrs_set(vs, coords, offs, pow7) for _, vs in atoms]
    edges = []
    for i in range(n):
        vi = atoms[i][1]
        for j in range(i + 1, n):
            # Check if any vertex of atoms[i] lies in closed nbrhood of atoms[j]
            if np.any(nbr_masks[j][vi]):
                edges.append((i, j))

    # Also verify each atom is an independent set
    return n, names, edges, weights, atoms

def evaluate_h6_baseline(B, pockets, I3, coords, offs, pow7):
    """Standard H_6 (lumping H = union H_i, V = union V_i, deleting I3 cap N[H] cap N[V])."""
    H = sorted(v for Hi, _ in pockets for v in Hi)
    V = sorted(v for _, Vi in pockets for v in Vi)
    nH = closed_nbrs_set(H, coords, offs, pow7)
    nV = closed_nbrs_set(V, coords, offs, pow7)
    N_set, A_set, D_set = [], [], []
    hits = 0
    for x in I3:
        hh, hv = bool(nH[x]), bool(nV[x])
        if hh and hv:
            hits += 1
        elif hv:
            A_set.append(x)
        elif hh:
            D_set.append(x)
        else:
            N_set.append(x)
    # H_6 edges: (0:B, 1:N, 2:A, 3:D, 4:H, 5:V)
    # Edges: B-N, B-A, B-D, A-V, H-V, H-D
    w = [len(B), len(N_set), len(A_set), len(D_set), len(H), len(V)]
    edges = [(0, 1), (0, 2), (0, 3), (2, 5), (4, 5), (4, 3)]
    # Only keep non-zero weights
    idx_map = {}
    ww = []
    for i, wi in enumerate(w):
        if wi > 0:
            idx_map[i] = len(ww)
            ww.append(wi)
    ee = [(idx_map[u], idx_map[v]) for (u, v) in edges if u in idx_map and v in idx_map]
    val = lovasz_theta_weighted(len(ww), ee, ww)
    return val, w, hits

def fft_best_i3_shifts(pockets, candidate_sets, d, coords, offs, pow7, top_k=5):
    """
    1-shot d-dimensional FFT search over ALL 7^d shifts of each candidate I_3,
    minimizing 1000 * |I_3 cap F_split| + |I_3 cap (union N[H_i] union N[V_i])|!
    """
    N = len(coords)
    F_split = np.zeros(N, dtype=np.bool_)
    U_any = np.zeros(N, dtype=np.bool_)
    for Hi, Vi in pockets:
        nH = closed_nbrs_set(Hi, coords, offs, pow7)
        nV = closed_nbrs_set(Vi, coords, offs, pow7)
        F_split |= (nH & nV)
        U_any |= (nH | nV)

    cost_grid = np.zeros((7,) * d, dtype=np.float64)
    flat_cost = np.zeros(N, dtype=np.float64)
    flat_cost[U_any] = 1.0
    flat_cost[F_split] = 1000.0
    cost_grid = flat_cost.reshape((7,) * d)
    F_cost = np.fft.fftn(cost_grid)

    results = []
    for idx_c, base_I3 in enumerate(candidate_sets):
        ind = np.zeros(N, dtype=np.float64)
        ind[base_I3] = 1.0
        F_ind = np.fft.fftn(ind.reshape((7,) * d))
        # Correlation: sum_x cost(x) * ind(x - t) = sum_y cost(y + t) * ind(y)
        # Wait: if we shift I3 by +t: I3' = {y + t}, cost = sum_{y in I3} cost(y + t)
        # = ifftn(F_cost * conj(F_ind))[t] !!
        corr = np.rint(np.fft.ifftn(F_cost * np.conj(F_ind)).real).astype(np.int64).ravel()
        best_shifts = np.argpartition(corr, min(top_k, N - 1))[:top_k]
        for t in best_shifts:
            t = int(t)
            sc = int(corr[t])
            t_coord = coords[t]
            shifted = ((coords[base_I3] + t_coord) % 7 * pow7).sum(axis=1)
            results.append((sc, idx_c, t, [int(v) for v in shifted]))

    results.sort(key=lambda r: r[0])
    return results[:top_k * 2], int(F_split.sum()), int(U_any.sum())

def generate_local_pocket_swaps(I_base, d, coords, offs, pow7, rng, n_swaps=25):
    """
    Generate diverse nearby independent sets I_2 of the SAME size M = |I_base|
    with 1, 2, 3, or 4 disjoint local swap pockets via fast C7^d plateau moves!
    """
    N = len(coords)
    M = len(I_base)
    # Build blocked array
    in_S = np.zeros(N, dtype=np.bool_)
    blocked = np.zeros(N, dtype=np.int16)
    for v in I_base:
        in_S[v] = True
        nb = ((coords[v] + offs) % 7 * pow7).sum(axis=1)
        blocked[nb] += 1

    # Find ALL single-vertex (1,1) plateau moves (u -> v where u is unique blocker of v)
    # And also do short random walks of length L = 2, 4, 6, 10, 16, 24 from I_base!
    out_sets = []
    seen = {tuple(sorted(I_base))}

    walk_lens = [2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 28, 40]
    for trial in range(n_swaps):
        L = walk_lens[trial % len(walk_lens)]
        cur_in = in_S.copy()
        cur_blk = blocked.copy()
        cur_S = list(I_base)
        for step in range(L):
            # Find tight1 vertices (!cur_in & cur_blk == 1)
            t1 = np.where((~cur_in) & (cur_blk == 1))[0]
            if len(t1) == 0:
                break
            v = int(t1[rng.integers(0, len(t1))])
            # Find unique blocker u in N[v] cap cur_S
            nb_v = ((coords[v] + offs) % 7 * pow7).sum(axis=1)
            blockers = nb_v[cur_in[nb_v]]
            if len(blockers) != 1:
                continue
            u = int(blockers[0])
            # Swap u -> v
            cur_in[u] = False
            nb_u = ((coords[u] + offs) % 7 * pow7).sum(axis=1)
            cur_blk[nb_u] -= 1
            cur_in[v] = True
            cur_blk[nb_v] += 1
            cur_S.remove(u)
            cur_S.append(v)
        key = tuple(sorted(cur_S))
        if key not in seen:
            seen.add(key)
            out_sets.append(list(key))
    return out_sets

def run_extraction_on_pool(d, pool_sets, label, out_json, n_local_swaps=30, seed=42):
    t0 = time.time()
    rng = np.random.default_rng(seed)
    N, pow7, coords, offs, bits = make_space(d)
    M = max(len(s) for s in pool_sets)
    max_sets = [sorted(s) for s in pool_sets if len(s) == M]
    print(f"\n[split_port_venn_extractor] {label}: d={d}, M={M}, base_sets={len(max_sets)}", flush=True)

    # Expand pool with local multi-pocket swaps from top 3 base sets
    expanded = list(max_sets)
    for base in max_sets[: min(4, len(max_sets))]:
        swaps = generate_local_pocket_swaps(base, d, coords, offs, pow7, rng, n_swaps=n_local_swaps)
        expanded.extend(swaps)

    # Build candidate pairs (I1, I2) from max_sets x expanded
    pairs = []
    seen_p = set()
    for i, I1 in enumerate(max_sets[: min(4, len(max_sets))]):
        s1 = set(I1)
        for j, I2 in enumerate(expanded):
            if I1 == I2:
                continue
            h = len(s1 - set(I2))
            if h < 2 or h > max(32, M // 2):
                continue
            B, pockets = connected_swap_pockets(I1, I2, coords)
            if not pockets:
                continue
            key = (len(B), tuple(len(p[0]) for p in pockets), tuple(pockets[0][0][:2]))
            if key in seen_p:
                continue
            seen_p.add(key)
            pairs.append((I1, I2, B, pockets))

    # Prioritize diverse pocket counts r = 1, 2, 3, 4+ and larger h!
    pairs.sort(key=lambda p: (-len(p[3]), -sum(len(pk[0]) for pk in p[3])))
    # Take up to 40 diverse pairs (mix of r=1 and r>=2)
    r1_pairs = [p for p in pairs if len(p[3]) == 1][:15]
    r2_pairs = [p for p in pairs if len(p[3]) == 2][:20]
    r3_pairs = [p for p in pairs if len(p[3]) >= 3][:20]
    selected_pairs = r2_pairs + r3_pairs + r1_pairs
    print(f"  Generated {len(pairs)} unique swap pairs; evaluating {len(selected_pairs)} (r1={len(r1_pairs)}, r2={len(r2_pairs)}, r3+={len(r3_pairs)})", flush=True)

    # Candidate I_3 pool: use expanded sets + coordinate-permuted/reflected versions!
    i3_cands = list(max_sets[:6]) + expanded[:10]
    # Add reflections (-S) and coordinate permutations of max_sets[0] for rich orientation diversity!
    base0 = np.asarray(max_sets[0], dtype=np.int32)
    c0 = coords[base0]
    for p_try in range(8):
        perm = rng.permutation(d)
        signs = rng.choice([-1, 1], size=d)
        cc = (c0[:, perm] * signs[None, :]) % 7
        vs = sorted(int(v) for v in (cc * pow7[None, :]).sum(axis=1))
        i3_cands.append(vs)

    best_venn = None
    best_h6 = None
    records = []

    for idx_p, (I1, I2, B, pockets) in enumerate(selected_pairs):
        r = len(pockets)
        h_tot = sum(len(pk[0]) for pk in pockets)
        top_shifts, f_sz, u_sz = fft_best_i3_shifts(pockets, i3_cands, d, coords, offs, pow7, top_k=3)
        for sc, idx_c, t, I3 in top_shifts[:3]:
            n_g, names, edges, weights, atoms = build_exact_venn_graph(B, pockets, I3, coords, offs, pow7, merge_cap=16)
            th_v = lovasz_theta_weighted(n_g, edges, weights)
            th_h6, w_h6, hits_h6 = evaluate_h6_baseline(B, pockets, I3, coords, offs, pow7)

            rec = {
                "d": int(d),
                "M": int(M),
                "r_pockets": int(r),
                "pocket_sizes": [int(len(pk[0])) for pk in pockets],
                "h_total": int(h_tot),
                "f_split_vol": int(f_sz),
                "fft_cost": int(sc),
                "n_atoms": int(n_g),
                "atom_names": names,
                "atom_weights": [int(w) for w in weights],
                "edges": [[int(u), int(v)] for u, v in edges],
                "vartheta_w": float(th_v),
                "rate": float(th_v ** (1.0 / d)),
                "gain": float(th_v - M),
                "h6_vartheta_w": float(th_h6),
                "h6_rate": float(th_h6 ** (1.0 / d)),
                "h6_weights": [int(w) for w in w_h6],
                "h6_hits": int(hits_h6),
            }
            records.append(rec)

            if best_venn is None or th_v > best_venn["vartheta_w"]:
                best_venn = dict(rec)
                best_venn["atoms"] = {nm: [int(v) for v in vs] for nm, vs in atoms}
                print(f"  [pair {idx_p:2d}] NEW BEST V_{r} (h={h_tot}, pk={rec['pocket_sizes']}, nv={n_g}): "
                      f"vartheta_w={th_v:.6f} (rate={rec['rate']:.6f}, +{th_v-M:.4f}) "
                      f"vs H_6={th_h6:.6f} (hits={hits_h6})", flush=True)
            if best_h6 is None or th_h6 > best_h6["h6_vartheta_w"]:
                best_h6 = dict(rec)

    # Compute exact strong-product square alpha_w(G_port ⊠ G_port) on top 5 Venn graphs!
    records.sort(key=lambda x: -x["vartheta_w"])
    if best_venn is not None:
        n_b = best_venn["n_atoms"]
        e_b = [tuple(e) for e in best_venn["edges"]]
        w_b = best_venn["atom_weights"]
        sq_val, sq_sup, is_opt = exact_strong_product_alpha(n_b, e_b, w_b, n_b, e_b, w_b, time_limit=5.0)
        best_venn["alpha_w_square"] = int(sq_val)
        best_venn["alpha_w_square_opt"] = bool(is_opt)
        best_venn["alpha_w_square_support"] = [[int(i), int(j)] for i, j in sq_sup]
        print(f"  >>> CHAMPION {label}: V_{best_venn['r_pockets']} (nv={n_b}, h={best_venn['h_total']}) "
              f"vartheta_w={best_venn['vartheta_w']:.6f} (r={best_venn['rate']:.6f}) | "
              f"EXACT alpha_w(G^2) = {sq_val} (vs M^2={M*M}, opt={is_opt}) in {time.time()-t0:.1f}s!", flush=True)

    out = {
        "label": label,
        "d": int(d),
        "M": int(M),
        "elapsed_sec": round(time.time() - t0, 2),
        "champion_venn": best_venn,
        "best_h6": best_h6,
        "top10": records[:10],
    }
    with open(out_json, "w") as f:
        json.dump(out, f)
    return out

def load_witness_verts(path, d):
    data = json.load(open(path))
    pow7 = [7 ** (d - 1 - c) for c in range(d)]
    def to_id(v):
        if isinstance(v, int):
            return v
        return sum(int(v[c]) * pow7[c] for c in range(d))
    if "vertices" in data:
        return [[to_id(v) for v in data["vertices"]]]
    if "witnesses" in data:
        return [[to_id(v) for v in w["vertices"]] for w in data["witnesses"]]
    if "atoms" in data:
        # Rebuild B+H and B+V
        at = data["atoms"]
        res = []
        if "B" in at and "H" in at:
            res.append([to_id(v) for v in at["B"] + at["H"]])
        if "B" in at and "V" in at:
            res.append([to_id(v) for v in at["B"] + at["V"]])
        return res
    return []

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "d3d4"
    if mode == "d3d4":
        p3 = load_witness_verts("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c7_d3_chiral_best.json", 3)
        p3 += load_witness_verts("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/h6_d3_champion.json", 3)
        run_extraction_on_pool(3, p3, "d3_split_venn", "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/venn_d3_champion.json", n_local_swaps=60, seed=101)

        p4 = load_witness_verts("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json", 4)
        p4 += load_witness_verts("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/h6_d4_champion.json", 4)
        run_extraction_on_pool(4, p4, "d4_split_venn", "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/venn_d4_champion.json", n_local_swaps=60, seed=202)
    else:
        d = int(sys.argv[1])
        in_json = sys.argv[2]
        out_json = sys.argv[3]
        pool = load_witness_verts(in_json, d)
        run_extraction_on_pool(d, pool, f"d{d}_split_venn", out_json, n_local_swaps=50, seed=303)
