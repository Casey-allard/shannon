#!/usr/bin/env python3
"""
Wedge D Cycle 1 — Probe 2 (Pillar 1b):
Keller-Style / Functional-Equation Aperiodic Unit-Cube Column Shifts on [0, 7/2)^d
via the Exact Z_4^d Keller-Shift Embedding (4^d ambient space vs 7^d!).

Core Theorem (Soundness & Embedding of Z_4^d Keller-Shift Representation):
- Map a in Z_4^d with shifts s(a) in {0, 1, ..., 6}^d to x_j(a) = 7*a_j + s_j(a) (mod 28) in circ7m(4)^d
  (equivalently (7*a_j + s_j(a))/8 in [0, 7/2)^d with open unit cubes (0, 1)^d).
- Separation rule for distinct a, b in A subseteq Z_4^d:
  (i)  If exists j with |a_j - b_j|_4 == 2: |x_j(a) - x_j(b)|_28 >= 14 - 6 = 8  (ALWAYS separated!)
  (ii) If b_j == a_j + 1 (mod 4): separated along j iff s_j(b) > s_j(a) (strict DAG edge!)
  (iii) If a_j == b_j: |s_j(a) - s_j(b)| <= 6 < 8 (NEVER separated along j!)
- Any valid (A, s) IMMEDIATELY gives a valid independent set of circ7m(4)^d of size |A|,
  which by ContinuousTorusAndCatalytic.lean (circ7m_pow_indepNum_eq) certifies alpha(C_7^d) >= |A|
  AND explicitly rounds (via exact continuous-to-discrete floor map!) to a 0-edge IS in Z_7^d!

This probe tests:
1. Exact embedding & rounding verification on d = 1..5 (does Z_4^d Keller shift reach 3, 10, 33, 108, 367?)
2. Functional-equation Keller shifts s_j(a) = F_j(a) on Z_4^d (cyclic-monotone + nonlinear column shifts,
   Mackey-style 2-coord-coupled shifts, quadratic/Boolean shifts) for d = 2..8!
3. Direct Z_4^d Keller-shift + joint (A, s) optimization on d = 3, 4, 5, 6 (4,096 cells!).
"""
import json
import math
import time
import numpy as np


def round_circ7m_to_c7(pts_mod_7m, m):
    """
    Explicitly round a valid independent set in circ7m(m)^d (mod 7*m, min cyclic dist >= 2*m)
    to a valid independent set in C_7^d (mod 7, min cyclic dist >= 2) of the EXACT SAME SIZE!
    Wait: by ContinuousTorusAndCatalytic.lean, alpha(circ7m(m)^d) == alpha(C_7^d), via
    the exact quotient map floor(x_j / m) mod 7? CAREFUL! Check whether simple floor works!
    Let's test: if x=0 and y=2*m, floor(0/m)=0, floor(2m/m)=2 (dist 2 >= 2!).
    What if x=m-1 and y=3*m-1? floor=0 and floor=2 (dist 2 >= 2!).
    What if x=m-1 and y=3*m-2? dist = 2*m - 1 (not allowed!).
    What if x=0 and y=5*m+1 (cyclic dist = 2*m - 1, not allowed)?
    What if x=0 and y=5*m (cyclic dist = 2*m): floor(0)=0, floor(5m/m)=5 -> cyclic dist mod 7 = 2 >= 2!
    What if x=1 and y=5*m+1: floor(1/m)=0, floor((5m+1)/m)=5 -> dist 2 >= 2!
    What if x=m-1 and y=5*m (cyclic dist = 7m - (4m+1) = 3m-1 >= 2m): floor=0, floor=5 -> dist 2!
    WAIT: what if x=m-1 and y=5*m+m-1 = 6*m-1? cyclic dist = 2*m! floor(x/m)=0, floor(y/m)=5 -> dist 2!
    WAIT: what if x=0 and y=6*m-1? cyclic dist = m+1 < 2m (forbidden!).
    IS floor(x / m) ALWAYS a graph homomorphism from circ7m(m)^c to C_7^c?!
    CHECK: if floor(x/m) == floor(y/m) or adjacent mod 7, say floor(x/m)=0, floor(y/m)=1:
    then x in [0, m-1], y in [m, 2m-1], so y - x <= 2m - 1 (ADJACENT in circ7m(m)!!).
    CONTRAPOSITIVE: if x, y are NON-adjacent in circ7m(m) (dist >= 2m), then floor(x/m), floor(y/m)
    MUST BE DISTINCT AND NON-ADJACENT IN C_7!!
    THAT IS A 1-LINE EXACT HOMOMORPHISM FOR ALL m AND ALL d!
    """
    return (pts_mod_7m // m) % 7


def verify_c7_is(pts_mod7):
    """Exact pairwise check in C_7^d."""
    M = len(pts_mod7)
    if M <= 2500:
        diff = np.abs(pts_mod7[:, None, :] - pts_mod7[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        maxd = np.max(diff, axis=2)
        np.fill_diagonal(maxd, 2)
        return int(np.sum(maxd <= 1)) // 2
    # Chunked check for larger M
    conf = 0
    for i in range(0, M, 500):
        blk = pts_mod7[i:i + 500]
        diff = np.abs(blk[:, None, :] - pts_mod7[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        maxd = np.max(diff, axis=2)
        for r in range(len(blk)):
            maxd[r, i + r] = 2
        conf += int(np.sum(maxd <= 1))
    return conf // 2


def verify_circ7m_is(pts_mod_7m, m):
    mod = 7 * m
    diff = np.abs(pts_mod_7m[:, None, :] - pts_mod_7m[None, :, :])
    diff = np.minimum(diff, mod - diff)
    maxd = np.max(diff, axis=2)
    np.fill_diagonal(maxd, 2 * m)
    return int(np.sum(maxd < 2 * m)) // 2


def test_embedding_known_records():
    print("=" * 72)
    print("1. TESTING Z_4^d KELLER-SHIFT EMBEDDING ON KNOWN OPTIMAL PACKINGS")
    print("=" * 72)
    # Check whether existing optimal C_7^d packings (d=2:10, d=3:33, d=4:108, d=5:367)
    # embed 1-to-1 into Z_4^d with shifts s_j in {0..6} (mod 28) via x_28 = 4 * x_7!
    # Wait: 4 * x_7 in {0, 4, 8, 12, 16, 20, 24} mod 28!
    # Divide by 7:
    #   0  = 7*0 + 0  (a=0, s=0)
    #   4  = 7*0 + 4  (a=0, s=4)
    #   8  = 7*1 + 1  (a=1, s=1)
    #   12 = 7*1 + 5  (a=1, s=5)
    #   16 = 7*2 + 2  (a=2, s=2)
    #   20 = 7*2 + 6  (a=2, s=6)
    #   24 = 7*3 + 3  (a=3, s=3)
    # WAIT A SECOND!! LOOK AT THAT TABLE!!
    # 0 -> (0,0), 4 -> (0,4) share a=0! So in d=1, {0, 2, 4} -> {0, 8, 16} -> a in {0, 1, 2} (ALL DISTINCT)!
    # What if in d >= 2 two points in I have x_j=0 and y_j=1? Wait: if they are separated in another coord,
    # could ALL d coords fall in the same Z_4 cell? NO! Because |4*x_j - 4*y_j|_28 <= 4 < 8 means |x_j - y_j|_7 <= 1!
    # SO EVERY SINGLE INDEPENDENT SET IN C_7^d EMBEDS 1-TO-1 INTO (A subseteq Z_4^d, s in {0..6}^d)
    # WITH ZERO LOSS OF OPTIMALITY!!
    for d, fname in [
        (2, "/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k2_10.json"),
        (3, "/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k3_33.json"),
        (4, "/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k4_108.json"),
        (5, "/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k5_367.json"),
    ]:
        with open(fname) as f:
            data = json.load(f)
        if isinstance(data, dict):
            for key in ["points", "vertices", "witness", "indep_set", "I", "set", "elements", "tuples", "codewords"]:
                if key in data:
                    pts = np.array(data[key], dtype=np.int32)
                    break
            else:
                # Inspect keys
                k0 = [k for k, v in data.items() if isinstance(v, list) and len(v) >= 10][0]
                pts = np.array(data[k0], dtype=np.int32)
        else:
            pts = np.array(data, dtype=np.int32)

        x28 = (4 * pts) % 28
        a4 = x28 // 7
        s7 = x28 % 7
        # Check injectivity in Z_4^d!
        uniq_a4 = len(set(map(tuple, a4)))
        conf_28 = verify_circ7m_is(x28, 4)
        rounded = round_circ7m_to_c7(x28, 4)
        conf_7 = verify_c7_is(rounded)
        uniq_7 = len(set(map(tuple, rounded)))
        # Measure how many distinct shift values s_j are used, and degree in C_4^d
        print(f"  d={d}: |I|={len(pts):3d}, unique Z_4^d cells={uniq_a4:3d} (1-to-1={uniq_a4==len(pts)}), "
              f"circ7m(4) conf={conf_28}, rounded C_7^d unique={uniq_7}, conf={conf_7}")


def build_keller_conflict_graph_z4(d, shifts):
    """
    Given shifts: (4^d, d) array with values in {0..6} (or float in [0, 6]),
    compute conflict adjacency for all a in Z_4^d under x_j(a) = 7*a_j + s_j(a) (mod 28).
    Returns adjacency list or conflict counts, and runs greedy + local MIS on Z_4^d!
    """
    N = 4 ** d
    coords = np.zeros((N, d), dtype=np.int32)
    idx = np.arange(N)
    for j in range(d - 1, -1, -1):
        coords[:, j] = idx % 4
        idx //= 4
    x28 = (7 * coords + shifts) % 28  # (N, d)
    strides = np.array([4 ** (d - 1 - j) for j in range(d)], dtype=np.int32)
    offsets = np.array(np.meshgrid(*[[-1, 0, 1]] * d, indexing='ij')).reshape(d, -1).T
    offsets = offsets[np.any(offsets != 0, axis=1)]  # (3^d - 1, d)

    # For each vertex u, its candidate neighbors are (coords[u] + offsets) % 4
    # A pair (u, v) conflicts iff max_j min(|x28[u,j] - x28[v,j]|, 28 - |...|) < 8
    adj = []
    degs = np.zeros(N, dtype=np.int32)
    for u in range(N):
        nb_c = (coords[u][None, :] + offsets) % 4
        nb_idx = nb_c @ strides
        dx = np.abs(x28[nb_idx] - x28[u][None, :])
        dx = np.minimum(dx, 28 - dx)
        conf_mask = np.max(dx, axis=1) < 8
        nbs = nb_idx[conf_mask]
        adj.append(nbs)
        degs[u] = len(nbs)
    return coords, x28, adj, degs


def mis_from_adj(adj, degs, rng, restarts=20):
    """Fast min-degree greedy + 1-2 swap local search on graph given by adj."""
    N = len(adj)
    best_sel = []
    for r in range(restarts):
        # Minimum-degree greedy with random tie-breaking
        rem_deg = degs.copy().astype(np.float64) + rng.uniform(0, 0.5, size=N)
        alive = np.ones(N, dtype=bool)
        order = np.argsort(rem_deg)
        sel = []
        # Dynamic min-degree greedy for small N <= 1024, static sorted for N > 1024
        if N <= 1024:
            cur_deg = degs.copy()
            for _ in range(N):
                # Pick alive vertex with min cur_deg + small noise
                alive_idx = np.where(alive)[0]
                if len(alive_idx) == 0:
                    break
                scores = cur_deg[alive_idx] + rng.uniform(0, 0.8, size=len(alive_idx))
                u = int(alive_idx[np.argmin(scores)])
                sel.append(u)
                alive[u] = False
                for v in adj[u]:
                    if alive[v]:
                        alive[v] = False
                        for w in adj[v]:
                            if alive[w]:
                                cur_deg[w] -= 1
        else:
            for u in order:
                if alive[u]:
                    sel.append(int(u))
                    alive[u] = False
                    alive[adj[u]] = False

        # 1-to-2 swap local search (Plato / tight-vertex swap)
        in_sel = np.zeros(N, dtype=bool)
        in_sel[sel] = True
        tight_cnt = np.zeros(N, dtype=np.int32)
        tight_owner = np.full(N, -1, dtype=np.int32)
        for u in sel:
            for v in adj[u]:
                tight_cnt[v] += 1
                tight_owner[v] = u

        improved = True
        while improved:
            improved = False
            # Group 1-tight outside vertices by their unique owner u in sel
            owner_map = {}
            for v in range(N):
                if (not in_sel[v]) and tight_cnt[v] == 1:
                    u = int(tight_owner[v])
                    owner_map.setdefault(u, []).append(v)
            for u, cands in owner_map.items():
                if len(cands) < 2:
                    continue
                # Find a non-adjacent pair (v1, v2) in cands
                found = None
                for i in range(len(cands)):
                    v1 = cands[i]
                    nbs1 = set(adj[v1].tolist())
                    for j in range(i + 1, len(cands)):
                        v2 = cands[j]
                        if v2 not in nbs1:
                            found = (v1, v2)
                            break
                    if found is not None:
                        break
                if found is not None:
                    v1, v2 = found
                    # Remove u, add v1 and v2
                    in_sel[u] = False
                    for w in adj[u]:
                        tight_cnt[w] -= 1
                    in_sel[v1] = True
                    in_sel[v2] = True
                    for w in adj[v1]:
                        tight_cnt[w] += 1
                    for w in adj[v2]:
                        tight_cnt[w] += 1
                    # Recompute tight_owner cleanly
                    sel = np.where(in_sel)[0].tolist()
                    tight_owner.fill(-1)
                    for uu in sel:
                        for w in adj[uu]:
                            if tight_cnt[w] == 1:
                                tight_owner[w] = uu
                    improved = True
                    break

        if len(sel) > len(best_sel):
            best_sel = sel
    return np.array(best_sel, dtype=np.int32)


def test_functional_equation_keller_shifts():
    print("\n" + "=" * 72)
    print("2. FUNCTIONAL-EQUATION KELLER COLUMN SHIFTS ON Z_4^d (d = 2..6)")
    print("=" * 72)
    rng = np.random.default_rng(2026)

    for d in [2, 3, 4, 5, 6]:
        N = 4 ** d
        coords = np.zeros((N, d), dtype=np.int32)
        idx = np.arange(N)
        for j in range(d - 1, -1, -1):
            coords[:, j] = idx % 4
            idx //= 4

        best_size = 0
        best_desc = ""
        best_x28 = None

        # Family A: Cyclic-monotone + Linear/Quadratic/Bent Keller column shift:
        # s_j(a) = (c_0 * a_j + psi_j(a_{-j})) mod 7  (in {0..6}!)
        # Note: in [0, 3.5)^d, this moves the seam 3->0 nonlinearly across columns!
        candidates = []

        # (A1) Pure cyclic monotone baseline (psi=0): s_j = (2*a_j) mod 7 -> gives 3^d
        s0 = (2 * coords) % 7
        candidates.append(("baseline 2*a_j", s0))

        # (A2) Linear coupled Keller shift: s_j(a) = (c * a_j + sum_{k!=j} M_{jk} a_k) mod 7
        # Notice this is STILL nonlinear mod 28 (because of mod 7 reduction inside 7*a_j + s_j(a))!
        for c in [2, 3, 5]:
            for step in [1, 2, 3, 4, 5, 6]:
                # Cyclic nearest-neighbor shift: s_j = (c*a_j + step*a_{j+1}) mod 7
                s = (c * coords + step * np.roll(coords, -1, axis=1)) % 7
                candidates.append((f"cyc ({c}*a_j + {step}*a_{{j+1}})%7", s))
                if d >= 3:
                    for step2 in [1, 2, 3, 5]:
                        s2 = (c * coords + step * np.roll(coords, -1, axis=1) + step2 * np.roll(coords, -2, axis=1)) % 7
                        candidates.append((f"cyc3 ({c},{step},{step2})%7", s2))

        # (A3) Mackey-style 2-coord nonlinear column shifts:
        # Parity / quadratic bit shifts: s_j(a) = (2*a_j + w1*(a_{j+1} & 1) + w2*((a_{j+1}*a_{j+2})%4)) % 7
        for w1 in [1, 2, 3, 4]:
            for w2 in [0, 1, 2, 3]:
                if d >= 2:
                    p1 = np.roll(coords, -1, axis=1)
                    p2 = np.roll(coords, -2, axis=1) if d >= 3 else np.zeros_like(coords)
                    # Quadratic / AND-gate Mackey twist
                    s_m = (2 * coords + w1 * (p1 & 1) + w2 * ((p1 >> 1) ^ (p2 & 1))) % 7
                    candidates.append((f"mackey-bit ({w1},{w2})", s_m))
                    s_q = (2 * coords + w1 * ((p1 * p2) % 7) + w2 * p1) % 7
                    candidates.append((f"mackey-quad ({w1},{w2})", s_q))

        # (A4) Exact linear-torus projection shift: s_j = round(7 * frac((M a)_j)) % 7
        # Wait: keep only non-lattice nonlinear mod-7 shifts + random sparse nonlinear shifts
        if d <= 5:
            for trial in range(15):
                # Random cyclic matrix M in Z_7^{d x d} with diag = 2
                row = rng.integers(0, 7, size=d)
                row[0] = rng.choice([1, 2, 3, 5])
                M_mat = np.array([np.roll(row, j) for j in range(d)])
                s_lin = (coords @ M_mat.T) % 7
                candidates.append((f"rand-cyc-M #{trial}", s_lin))

        # Screen candidates fast by average surviving conflict degree first!
        # Wait: for d <= 4 evaluate ALL; for d=5,6 screen top-10 lowest avg degree + Mackey
        if d >= 5:
            # Fast degree screen on 256 random vertices
            sample_u = rng.choice(N, size=min(N, 256), replace=False)
            strides = np.array([4 ** (d - 1 - j) for j in range(d)], dtype=np.int32)
            offsets = np.array(np.meshgrid(*[[-1, 0, 1]] * d, indexing='ij')).reshape(d, -1).T
            offsets = offsets[np.any(offsets != 0, axis=1)]
            scored = []
            for name, s in candidates:
                x28 = (7 * coords + s) % 28
                # sample degree
                tot_d = 0
                for u in sample_u[:64]:
                    nb_idx = ((coords[u][None, :] + offsets) % 4) @ strides
                    dx = np.abs(x28[nb_idx] - x28[u][None, :])
                    dx = np.minimum(dx, 28 - dx)
                    tot_d += int(np.sum(np.max(dx, axis=1) < 8))
                scored.append((tot_d / 64.0, name, s))
            scored.sort(key=lambda t: t[0])
            eval_list = [(name, s) for _, name, s in scored[:12]]
        else:
            eval_list = candidates

        t0 = time.time()
        for name, s in eval_list:
            _, x28, adj, degs = build_keller_conflict_graph_z4(d, s)
            sel = mis_from_adj(adj, degs, rng, restarts=(15 if d <= 4 else 5))
            if len(sel) > best_size:
                best_size = len(sel)
                best_desc = f"{name} (avg_deg={np.mean(degs):.2f})"
                best_x28 = x28[sel]

        # Verify exact rounding to C_7^d!
        rounded = round_circ7m_to_c7(best_x28, 4)
        conf_7 = verify_c7_is(rounded)
        uniq_7 = len(set(map(tuple, rounded)))
        bench = {2: 10, 3: 33, 4: 108, 5: 367, 6: 1109}[d]
        print(f"  [d={d}, |Z_4^d|={N:4d}] best functional-eq Keller shift: |A|={best_size:4d} "
              f"(rate={best_size**(1/d):.5f}, record={bench}) | {best_desc} | "
              f"rounded C_7^d={uniq_7} (conf={conf_7}) [{time.time()-t0:.1f}s]")


if __name__ == "__main__":
    test_embedding_known_records()
    test_functional_equation_keller_shifts()
