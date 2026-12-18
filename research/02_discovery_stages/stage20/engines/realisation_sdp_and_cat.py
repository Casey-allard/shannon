#!/usr/bin/env python3
"""Stage 20 Cycle 1 — Wedge C Exact Weighted Lovasz Theta SDP + Subgradient,
realisationCatLift Tarjan-SCC Collatz-Wielandt Catalytic Lifter,
and Direct C_7^c (k=1,2) Catalytic Automaton Search.
"""
import json
import math
import os
import time
import numpy as np
import cvxpy as cp

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"

def weighted_lovasz_theta(adj, weights, solver_eps=1e-8):
    """Exact weighted Lovasz theta(G, w) and exact Danskin gradient d(theta)/d(w_i).
    adj: n x n symmetric 0/1 adjacency matrix (conflict graph G_conf, diag=0).
    weights: length-n nonnegative vector.
    Returns (theta, grad_w, status).
    """
    n = len(weights)
    w = np.asarray(weights, dtype=float)
    active = [i for i in range(n) if w[i] > 0]
    if not active:
        return 0.0, np.zeros(n), "ZERO"
    m = len(active)
    wa = w[active]
    sw = np.sqrt(wa)
    Wmat = np.outer(sw, sw)
    X = cp.Variable((m, m), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    for a in range(m):
        for b in range(a + 1, m):
            if adj[active[a], active[b]]:
                cons.append(X[a, b] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(Wmat, X))), cons)
    try:
        prob.solve(solver=cp.CLARABEL)
    except Exception:
        prob.solve(solver=cp.SCS, eps=solver_eps, max_iters=20000)
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        prob.solve(solver=cp.SCS, eps=1e-7, max_iters=50000)
    val = float(prob.value)
    Xv = np.asarray(X.value, dtype=float)
    # Exact Danskin gradient: d(theta)/d(w_a) = (1/sqrt(w_a)) * (X @ sqrt(w))_a
    grad_a = (Xv @ sw) / sw
    grad = np.zeros(n)
    for idx, orig in enumerate(active):
        grad[orig] = max(0.0, float(grad_a[idx]))
    return val, grad, prob.status

def tarjan_scc(adj_bool):
    """Iterative Tarjan SCC on boolean directed adjacency matrix."""
    n = len(adj_bool)
    index = 0
    indices = [-1] * n
    lowlink = [0] * n
    on_stack = [False] * n
    stack = []
    sccs = []
    for v0 in range(n):
        if indices[v0] != -1:
            continue
        call_stack = [(v0, 0)]
        indices[v0] = lowlink[v0] = index
        index += 1
        stack.append(v0)
        on_stack[v0] = True
        while call_stack:
            v, ni = call_stack[-1]
            found = False
            while ni < n:
                w = ni
                ni += 1
                if not adj_bool[v][w]:
                    continue
                if indices[w] == -1:
                    call_stack[-1] = (v, ni)
                    indices[w] = lowlink[w] = index
                    index += 1
                    stack.append(w)
                    on_stack[w] = True
                    call_stack.append((w, 0))
                    found = True
                    break
                elif on_stack[w]:
                    lowlink[v] = min(lowlink[v], indices[w])
            if not found:
                call_stack.pop()
                if call_stack:
                    pv = call_stack[-1][0]
                    lowlink[pv] = min(lowlink[pv], lowlink[v])
                if lowlink[v] == indices[v]:
                    comp = []
                    while True:
                        w = stack.pop()
                        on_stack[w] = False
                        comp.append(w)
                        if w == v:
                            break
                    sccs.append(comp)
    return sccs

def exact_spectral_radius_and_cw(M):
    """Tarjan SCC exact spectral radius + certified integer Collatz-Wielandt lower bound."""
    M = np.asarray(M, dtype=float)
    n = M.shape[0]
    sccs = tarjan_scc(M > 0)
    best_rho = 0.0
    best_scc = None
    best_vec = None
    for comp in sccs:
        if len(comp) == 1 and M[comp[0], comp[0]] == 0:
            continue
        sub = M[np.ix_(comp, comp)]
        eigs = np.linalg.eigvals(sub)
        rho = float(np.max(np.abs(eigs)))
        if rho > best_rho:
            best_rho = rho
            best_scc = comp
            # Perron right eigenvector via power iteration on (sub + I)
            v = np.ones(len(comp), dtype=float)
            for _ in range(400):
                v = (sub + 0.1 * np.eye(len(comp))) @ v
                v /= np.max(v)
            best_vec = v
    if best_scc is None:
        return 0.0, 0.0, [], []
    sub = M[np.ix_(best_scc, best_scc)]
    # Exact integer CW vector (scaled to 100000)
    v_int = np.maximum(1, np.round(best_vec * 100000.0).astype(int))
    Mv = sub @ v_int
    cw_lb = float(np.min(Mv / v_int))
    return best_rho, cw_lb, best_scc, v_int.tolist()

def build_graph_adj(name):
    if name == "C5":
        n = 5; ed = [(0,1),(1,2),(2,3),(3,4),(4,0)]
    elif name == "H6":
        n = 6; ed = [(0,2),(2,5),(5,4),(4,3),(3,0),(0,1)]
    elif name == "T52":
        n = 7; ed = [(0,1),(1,2),(2,3),(3,4),(4,0),(0,5),(5,6)]
    elif name == "H8":
        n = 8; ed = [(0,1),(1,2),(2,3),(3,4),(4,0),(0,5),(5,6),(2,7)]
    elif name == "G3port":
        n = 8; ed = [(0,1),(0,5),(0,6),(0,7),(2,3),(3,4),(2,4),(5,3),(5,4),(6,2),(6,4),(7,2),(7,3)]
    elif name == "C7":
        n = 7; ed = [(i, (i+1)%7) for i in range(7)]
    elif name == "C7c":
        n = 7; ed = [(i, j) for i in range(7) for j in range(i+1, 7) if (j-i)%7 not in (1, 6)]
    else:
        raise ValueError(name)
    A = np.zeros((n, n), dtype=int)
    for u, v in ed:
        A[u, v] = A[v, u] = 1
    return A

def search_catalytic_automaton(G_adj, G_weights, H_adj, n_restarts=120, steps=1500, rng_seed=2026):
    """Fast randomized/SA catalytic automaton search (H, E) over weighted (G_conf, w).
    Soundness of E subset Q x V(G) x Q:
      Two distinct transitions (u1, x1, v1) != (u2, x2, v2) conflict iff
      (u1 == u2 or H^c.Adj(u1, u2)) AND (x1 == x2 or G.Adj(x1, x2)) AND (v1 == v2 or H.Adj(v1, v2)).
      Wait: verify Stage19C2.lean CatalyticAutomaton.sound!
      Line 69-71: (u1 = u2 ∨ H^c.Adj u1 u2) -> (x1 = x2 ∨ G.Adj x1 x2) -> (v1 ≠ v2 ∧ H^c.Adj v1 v2).
      Contrapositive: two distinct triples are NON-conflicting iff NOT [(u1 close H^c u2) AND (x1 close G x2) AND (v1 close H v2)]!
      Equivalently, E is an independent set of H^c ⊠ G ⊠ H!
    """
    rng = np.random.default_rng(rng_seed)
    nQ = H_adj.shape[0]
    nG = G_adj.shape[0]
    # Close matrices
    Hc_close = np.ones((nQ, nQ), dtype=bool)
    for i in range(nQ):
        for j in range(nQ):
            if i != j and H_adj[i, j]:
                Hc_close[i, j] = False
    H_close = (H_adj > 0) | np.eye(nQ, dtype=bool)
    G_close = (G_adj > 0) | np.eye(nG, dtype=bool)

    # Enumerate all N = nQ * nG * nQ triples and precompute conflict bitmasks (fast for N <= 2500!)
    triples = [(u, x, v) for u in range(nQ) for x in range(nG) for v in range(nQ) if G_weights[x] > 0]
    N = len(triples)
    # Conflict bitset as Python ints (exact & super fast!)
    conf = [0] * N
    for i in range(N):
        u1, x1, v1 = triples[i]
        m = 0
        for j in range(N):
            if i == j: continue
            u2, x2, v2 = triples[j]
            if Hc_close[u1, u2] and G_close[x1, x2] and H_close[v1, v2]:
                m |= (1 << j)
        conf[i] = m

    best_rho = 0.0
    best_cw = 0.0
    best_E = []
    best_M = None
    best_vint = []

    for rs in range(n_restarts):
        # Greedy randomized maximal independent set
        order = rng.permutation(N)
        # Weight bias toward high G_weights[x]
        if rs % 2 == 0:
            scores = np.array([G_weights[triples[i][1]] * (0.5 + rng.random()) for i in range(N)])
            order = np.argsort(-scores)
        S_mask = 0
        S_list = []
        M = np.zeros((nQ, nQ), dtype=float)
        for idx in order:
            idx = int(idx)
            if (conf[idx] & S_mask) == 0:
                S_mask |= (1 << idx)
                S_list.append(idx)
                u, x, v = triples[idx]
                M[u, v] += G_weights[x]

        cur_rho, cur_cw, _, _ = exact_spectral_radius_and_cw(M)
        if cur_rho > best_rho:
            best_rho, best_cw = cur_rho, cur_cw
            best_E = [triples[i] for i in S_list]
            best_M = M.copy()

        # Local (1,k) swap / SA guided by Perron left/right eigenvectors!
        for st in range(steps):
            # Pick random candidate outside S with <= 2 blockers
            idx = int(rng.integers(0, N))
            if (S_mask >> idx) & 1:
                continue
            blk_mask = conf[idx] & S_mask
            cnt = blk_mask.bit_count()
            if cnt > 2:
                continue
            # Remove blockers, insert idx, greedily refill any newly free vertices
            new_mask = (S_mask & ~blk_mask) | (1 << idx)
            # Check newly freed neighbors of removed blockers
            rem_list = []
            bm = blk_mask
            while bm:
                lsb = bm & -bm
                b = lsb.bit_length() - 1
                rem_list.append(b)
                bm ^= lsb
            cand_free_mask = 0
            for b in rem_list:
                cand_free_mask |= conf[b]
            cand_free_mask &= ~new_mask
            added = [idx]
            cf = cand_free_mask
            cands = []
            while cf:
                lsb = cf & -cf
                c = lsb.bit_length() - 1
                if (conf[c] & new_mask) == 0:
                    cands.append(c)
                cf ^= lsb
            if cands:
                # Sort by weight desc with jitter
                cands.sort(key=lambda c: -(G_weights[triples[c][1]] + 0.01 * rng.random()))
                for c in cands:
                    if (conf[c] & new_mask) == 0:
                        new_mask |= (1 << c)
                        added.append(c)
            # Build new M incrementally
            new_M = M.copy()
            for b in rem_list:
                u, x, v = triples[b]
                new_M[u, v] -= G_weights[x]
            for a in added:
                u, x, v = triples[a]
                new_M[u, v] += G_weights[x]
            new_rho, new_cw, _, _ = exact_spectral_radius_and_cw(new_M)
            T = 0.02 * cur_rho * (1.0 - st / steps) + 1e-9
            if new_rho >= cur_rho - 1e-12 or (new_rho > cur_rho - 0.05 * cur_rho and rng.random() < math.exp((new_rho - cur_rho) / T)):
                S_mask = new_mask
                M = new_M
                cur_rho = new_rho
                if cur_rho > best_rho + 1e-12:
                    best_rho, best_cw, _, best_vint = exact_spectral_radius_and_cw(M)
                    best_E = []
                    sm = S_mask
                    while sm:
                        lsb = sm & -sm
                        best_E.append(triples[lsb.bit_length() - 1])
                        sm ^= lsb
                    best_M = M.copy()
    # Final independent soundness verification on best_E!
    for i in range(len(best_E)):
        u1, x1, v1 = best_E[i]
        for j in range(i + 1, len(best_E)):
            u2, x2, v2 = best_E[j]
            if Hc_close[u1, u2] and G_close[x1, x2] and H_close[v1, v2]:
                raise RuntimeError("CATALYTIC SOUNDNESS VIOLATION!")
    return best_rho, best_cw, best_E, best_M, best_vint

if __name__ == "__main__":
    print("=== CALIBRATION: baseR5 (H6) weighted theta & grad ===", flush=True)
    H6 = build_graph_adj("H6")
    th, gr, st = weighted_lovasz_theta(H6, [359, 322, 19, 26, 8, 8])
    print(f"baseR5 H6: theta={th:.9f} (root5={th**0.2:.9f}) grad={np.round(gr, 4)} status={st}", flush=True)
    # Test direct catalytic automata on C_7^c (k=1) for H in {C5, H6, T52, H8, C7}!
    print("\n=== STRIKE C1: Direct k=1 Catalytic Automata on C_7^c ===", flush=True)
    C7c = build_graph_adj("C7c")
    for hname in ["C5", "H6", "T52", "H8", "C7", "C7c"]:
        H = build_graph_adj(hname)
        rho, cw, E, M, vint = search_catalytic_automaton(C7c, [1]*7, H, n_restarts=80, steps=1200, rng_seed=2026)
        print(f"  C_7^c k=1 H={hname:4s} (n={H.shape[0]}): |E|={len(E):2d} rho={rho:.9f} cw_lb={cw:.9f}", flush=True)
        if rho > 2.036699207:
            p = os.path.join(OUT_DIR, f"witness_c1_cat_c7c_k1_{hname}.json")
            with open(p, "w") as f:
                json.dump({"graph": "C_7^c", "k": 1, "H": hname, "rho": rho, "cw_lb": cw,
                           "v_int": vint, "E": [list(t) for t in E], "M": M.tolist()}, f, indent=2)
            print(f"    >>> BEAT 2.0367 at k=1! Saved {p}", flush=True)
    # Test k=2 catalytic automata on (C_7^c)^2 (49 vertices!) with H in {C5, H6, T52}
    print("\n=== STRIKE C1: Direct k=2 Catalytic Automata on (C_7^c)^2 ===", flush=True)
    # Build (C_7^c)^2 adjacency (49x49)
    C7c2 = np.zeros((49, 49), dtype=int)
    for i in range(49):
        a1, b1 = divmod(i, 7)
        for j in range(i + 1, 49):
            a2, b2 = divmod(j, 7)
            if ((a1 - a2) % 7) not in (1, 6) and ((b1 - b2) % 7) not in (1, 6):
                C7c2[i, j] = C7c2[j, i] = 1
    for hname in ["C5", "H6", "T52"]:
        H = build_graph_adj(hname)
        rho, cw, E, M, vint = search_catalytic_automaton(C7c2, [1]*49, H, n_restarts=40, steps=1500, rng_seed=2027)
        print(f"  (C_7^c)^2 k=2 H={hname:4s} (n={H.shape[0]}): |E|={len(E):2d} rho={rho:.9f} (root2={rho**0.5:.9f}) cw_lb={cw**0.5:.9f}", flush=True)
        if rho**0.5 > 2.036699207:
            p = os.path.join(OUT_DIR, f"witness_c1_cat_c7c_k2_{hname}.json")
            with open(p, "w") as f:
                json.dump({"graph": "(C_7^c)^2", "k": 2, "H": hname, "rho": rho, "root2": rho**0.5,
                           "cw_lb_root2": cw**0.5, "v_int": vint, "E": [list(t) for t in E], "M": M.tolist()}, f, indent=2)
            print(f"    >>> BEAT 2.0367 at k=2! Saved {p}", flush=True)
