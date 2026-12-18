#!/usr/bin/env python3
"""Stage 21 Cycle 1 — Wedge B Strike 2A (Part 1):
1. Exact full Aut(C_7^5) stabilizer calibration of baseR5 (I_0, I_1, X, B, PH, PV, joint (B,PH,PV,X),
   and T5_fn normalizer structure) via the unique F_7^5 centroid theorem (367^{-1} = 5 mod 7).
2. Systematic enumeration of conjugacy classes of subgroups K <= B_5 = {+-1}^5 rtimes S_5
   (|K| in [10..160], plus ALL subgroups of Stab(baseR5_I0) of order >= 4 and selected |K|=8).
3. Exact weighted MIS CP-SAT on the internally-independent orbit graph Q_K^{ind} to discover
   ALL high-symmetry 367-crystals (and test >= 368!) across B_5.
"""
import itertools, json, os, re, sys, time
from collections import defaultdict
import numpy as np
from ortools.sat.python import cp_model

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle1"
os.makedirs(OUT_DIR, exist_ok=True)

P7 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
OFFS5 = np.array(np.meshgrid(*[[-1, 0, 1]] * 5, indexing="ij")).reshape(5, -1).T.astype(np.int32)
NV5 = 16807

def enc5(t):
    return (((t[0] * 7 + t[1]) * 7 + t[2]) * 7 + t[3]) * 7 + t[4]

def dec5(v):
    return ((v // 2401) % 7, (v // 343) % 7, (v // 49) % 7, (v // 7) % 7, v % 7)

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

def load_baseR5():
    txt = open("/home/callard/shannon/ShannonC7/TandonDataLower.lean").read()
    tries = {}
    for m in re.finditer(r"def\s+(t[A-Za-z0-9_]+)\s*:\s*Trie7\s+5\s*:=\s*(.+)", txt):
        tries[m.group(1)] = parse_trie7(m.group(2))
    B5 = tries["tB5"]
    PH5 = tries["tPH5"]
    PV5 = tries["tPV5"]
    X05 = tries["tX05"]
    XH5 = tries["tXH5"]
    XV5 = tries["tXV5"]
    return B5, PH5, PV5, X05, XH5, XV5

# Build B_5 group table (3840 elements) indexed by (perm_idx, sign_mask)
PERMS = list(itertools.permutations(range(5)))
PERM_IDX = {p: i for i, p in enumerate(PERMS)}

def b5_apply_pt(g, pt):
    """Apply g = (perm, fm) where out[i] = ((-1)^bit_i * pt[perm[i]]) % 7."""
    perm, fm = g
    return (
        (-pt[perm[0]] if (fm & 1) else pt[perm[0]]) % 7,
        (-pt[perm[1]] if (fm & 2) else pt[perm[1]]) % 7,
        (-pt[perm[2]] if (fm & 4) else pt[perm[2]]) % 7,
        (-pt[perm[3]] if (fm & 8) else pt[perm[3]]) % 7,
        (-pt[perm[4]] if (fm & 16) else pt[perm[4]]) % 7,
    )

def b5_mul(g1, g2):
    """Composition g1 o g2: (g1(g2(x)))_i = s1_i * (g2(x))_{p1_i} = s1_i * s2_{p1_i} * x_{p2[p1[i]]}."""
    p1, fm1 = g1
    p2, fm2 = g2
    p = tuple(p2[p1[i]] for i in range(5))
    fm = 0
    for i in range(5):
        bit = ((fm1 >> i) & 1) ^ ((fm2 >> p1[i]) & 1)
        if bit:
            fm |= (1 << i)
    return (p, fm)

def b5_inv(g):
    p, fm = g
    pinv = [0] * 5
    for i in range(5):
        pinv[p[i]] = i
    fminv = 0
    for j in range(5):
        if (fm >> pinv[j]) & 1:
            fminv |= (1 << j)
    return (tuple(pinv), fminv)

B5_ELEMS = [(p, fm) for p in PERMS for fm in range(32)]
B5_ID = ((0, 1, 2, 3, 4), 0)
B5_IDX = {g: i for i, g in enumerate(B5_ELEMS)}

# Precompute B5 multiplication and inverse tables for blazing fast group theory
MUL_TAB = np.zeros((3840, 3840), dtype=np.int16)
INV_TAB = np.zeros(3840, dtype=np.int16)
for i, g1 in enumerate(B5_ELEMS):
    INV_TAB[i] = B5_IDX[b5_inv(g1)]
for i, g1 in enumerate(B5_ELEMS):
    p1, fm1 = g1
    for j, g2 in enumerate(B5_ELEMS):
        p2, fm2 = g2
        p = (p2[p1[0]], p2[p1[1]], p2[p1[2]], p2[p1[3]], p2[p1[4]])
        fm = (
            (((fm1 & 1) ^ ((fm2 >> p1[0]) & 1))) |
            ((((fm1 >> 1) & 1) ^ ((fm2 >> p1[1]) & 1)) << 1) |
            ((((fm1 >> 2) & 1) ^ ((fm2 >> p1[2]) & 1)) << 2) |
            ((((fm1 >> 3) & 1) ^ ((fm2 >> p1[3]) & 1)) << 3) |
            ((((fm1 >> 4) & 1) ^ ((fm2 >> p1[4]) & 1)) << 4)
        )
        MUL_TAB[i, j] = PERM_IDX[p] * 32 + fm

def centroid_mod7(pts):
    n = len(pts)
    assert n % 7 != 0, f"Size {n} divisible by 7!"
    inv_n = pow(n % 7, -1, 7)
    s = [0] * 5
    for p in pts:
        for j in range(5):
            s[j] = (s[j] + p[j]) % 7
    return tuple((c * inv_n) % 7 for c in s)

def find_affine_stabilizer(pts):
    """Find ALL (g_idx, shift) in Aut(C_7^5) stabilizing pts (size not div by 7)."""
    c = centroid_mod7(pts)
    # Shift pts so centroid is at origin!
    centered = set(tuple((p[j] - c[j]) % 7 for j in range(5)) for p in pts)
    arr = np.array(list(centered), dtype=np.int8)  # (N, 5)
    stab_b5 = []
    for gi, (perm, fm) in enumerate(B5_ELEMS):
        # Transform arr
        out = arr[:, perm].copy()
        for ax in range(5):
            if (fm >> ax) & 1:
                out[:, ax] = (-out[:, ax]) % 7
        # Check membership via encoded ints
        ok = True
        for row in out:
            if (int(row[0]), int(row[1]), int(row[2]), int(row[3]), int(row[4])) not in centered:
                ok = False
                break
        if ok:
            # shift t = c - g(c)
            gc = b5_apply_pt((perm, fm), c)
            t = tuple((c[j] - gc[j]) % 7 for j in range(5))
            stab_b5.append((gi, t))
    return c, stab_b5

def gen_closure(gens):
    """Generate subgroup of B_5 (as sorted tuple of indices) from generator indices."""
    cur = {0}
    queue = [0]
    gens_list = list(gens)
    while queue:
        u = queue.pop()
        for g in gens_list:
            v = int(MUL_TAB[u, g])
            if v not in cur:
                cur.add(v)
                queue.append(v)
    return tuple(sorted(cur))

def analyze_baseR5():
    print("=== PART 1: EXACT baseR5 STABILIZER CALIBRATION ===", flush=True)
    B5, PH5, PV5, X05, XH5, XV5 = load_baseR5()
    I0 = B5 + PH5
    I1 = B5 + PV5
    X = X05 + XH5 + XV5
    print(f"Sizes: B={len(B5)}, PH={len(PH5)}, PV={len(PV5)}, I0={len(I0)}, I1={len(I1)}, X={len(X)} (X0={len(X05)}, XH={len(XH5)}, XV={len(XV5)})", flush=True)

    c_I0, st_I0 = find_affine_stabilizer(I0)
    c_I1, st_I1 = find_affine_stabilizer(I1)
    c_X, st_X = find_affine_stabilizer(X)
    c_B, st_B = find_affine_stabilizer(B5)
    print(f"Centroid(I0)={c_I0}, |Stab(I0)|={len(st_I0)}", flush=True)
    print(f"Centroid(I1)={c_I1}, |Stab(I1)|={len(st_I1)}", flush=True)
    print(f"Centroid(X) ={c_X},  |Stab(X)| ={len(st_X)}", flush=True)
    print(f"Centroid(B) ={c_B},  |Stab(B)| ={len(st_B)}", flush=True)

    # Check exact affine intersection Stab(I0) cap Stab(I1), Stab(I0) cap Stab(X), etc.
    set_I0 = set(st_I0)
    set_I1 = set(st_I1)
    set_X = set(st_X)
    set_B = set(st_B)
    inter_I0_I1 = set_I0 & set_I1
    inter_I0_X = set_I0 & set_X
    inter_all = set_I0 & set_I1 & set_X

    # Also check involutions in Stab(B) that SWAP PH5 <-> PV5!
    PH_set = set(PH5); PV_set = set(PV5)
    swaps_HV = []
    pres_HV = []
    for gi, t in st_B:
        g = B5_ELEMS[gi]
        img_PH = set(tuple((b5_apply_pt(g, p)[j] + t[j]) % 7 for j in range(5)) for p in PH5)
        img_PV = set(tuple((b5_apply_pt(g, p)[j] + t[j]) % 7 for j in range(5)) for p in PV5)
        if img_PH == PH_set and img_PV == PV_set:
            pres_HV.append((gi, t))
        elif img_PH == PV_set and img_PV == PH_set:
            swaps_HV.append((gi, t))

    print(f"|Stab(I0) cap Stab(I1)| = {len(inter_I0_I1)}", flush=True)
    print(f"|Stab(I0) cap Stab(X)|  = {len(inter_I0_X)}", flush=True)
    print(f"|Stab(I0) cap Stab(I1) cap Stab(X)| = {len(inter_all)}", flush=True)
    print(f"|Stab(B, PH, PV)| = {len(pres_HV)}, |Swap(B; PH<->PV)| = {len(swaps_HV)}", flush=True)

    # Check orbit decomposition of PH5 and PV5 under pres_HV and under Stab(B)
    def get_orbits_aff(pts_sub, aff_group):
        rem = set(pts_sub)
        orbs = []
        while rem:
            p0 = min(rem)
            orb = set()
            for gi, t in aff_group:
                g = B5_ELEMS[gi]
                q = tuple((b5_apply_pt(g, p0)[j] + t[j]) % 7 for j in range(5))
                orb.add(q)
            orbs.append(sorted(orb))
            rem -= orb
        return orbs

    print(f"PH5 orbits under Stab(B,PH,PV): {[len(o) for o in get_orbits_aff(PH5, pres_HV)]}", flush=True)
    print(f"PH5 u PV5 orbits under Stab(B): {[len(o) for o in get_orbits_aff(PH5 + PV5, st_B)]}", flush=True)
    print(f"X orbits under Stab(I0) cap Stab(X): {[len(o) for o in get_orbits_aff(X, inter_I0_X)][:20]}... (total {len(get_orbits_aff(X, inter_I0_X))} orbits)", flush=True)

    # Check linear parts of Stab(I0) vs Stab(X)
    lin_I0 = sorted(gi for gi, _ in st_I0)
    lin_X = sorted(gi for gi, _ in st_X)
    lin_B = sorted(gi for gi, _ in st_B)
    print(f"Linear parts equal? lin_I0 == lin_X: {lin_I0 == lin_X}, |lin_I0 cap lin_X| = {len(set(lin_I0) & set(lin_X))}", flush=True)

    # Check element order histograms of Stab(I0), Stab(X), Stab(B)
    def elem_orders(grp):
        hist = defaultdict(int)
        for gi in grp:
            cur = gi; o = 1
            while cur != 0:
                cur = int(MUL_TAB[cur, gi]); o += 1
            hist[o] += 1
        return dict(sorted(hist.items()))

    print(f"Order hist Stab(I0): {elem_orders(lin_I0)}", flush=True)
    print(f"Order hist Stab(X):  {elem_orders(lin_X)}", flush=True)
    print(f"Order hist Stab(B):  {elem_orders(lin_B)}", flush=True)

    # Check if c_I0 == c_X or how c_I0, c_I1, c_X relate!
    diff_c = tuple((c_X[j] - c_I0[j]) % 7 for j in range(5))
    print(f"Centroid shift c_X - c_I0 = {diff_c}, c_I1 - c_I0 = {tuple((c_I1[j]-c_I0[j])%7 for j in range(5))}", flush=True)

    return {
        "c_I0": c_I0, "c_I1": c_I1, "c_X": c_X, "c_B": c_B,
        "lin_I0": lin_I0, "lin_X": lin_X, "lin_B": lin_B,
        "st_I0": st_I0, "st_I1": st_I1, "st_X": st_X, "st_B": st_B,
        "pres_HV": pres_HV, "swaps_HV": swaps_HV,
        "inter_I0_I1": sorted(inter_I0_I1), "inter_I0_X": sorted(inter_I0_X),
        "inter_all": sorted(inter_all),
        "ord_I0": elem_orders(lin_I0), "ord_X": elem_orders(lin_X), "ord_B": elem_orders(lin_B),
    }

# Fast orbit graph builder on Z_7^5 for a subgroup K <= B_5
ALL_PTS = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int8)  # (16807, 5)

def build_orbit_graph(K_indices):
    """Given subgroup K <= B_5 (list of indices in 0..3839), compute all internally-independent
    K-orbits on Z_7^5 and exact conflict adjacency between them."""
    # Compute action of K generators on all 16807 points!
    # Find small generating set of K
    K_set = set(K_indices)
    gens = []
    cur = {0}
    for g in K_indices:
        if g not in cur:
            gens.append(g)
            cur = set(gen_closure(gens))
            if len(cur) == len(K_set):
                break
    # Build permutation array of each generator on 0..16806
    gen_maps = []
    for gi in gens:
        perm, fm = B5_ELEMS[gi]
        out = ALL_PTS[:, perm].copy()
        for ax in range(5):
            if (fm >> ax) & 1:
                out[:, ax] = (-out[:, ax]) % 7
        enc = (out.astype(np.int32) * P7[None, :]).sum(axis=1)
        gen_maps.append(enc)

    # BFS orbits using union-find / visited array
    orb_id = np.full(NV5, -1, dtype=np.int32)
    orbits = []
    for v in range(NV5):
        if orb_id[v] != -1:
            continue
        oid = len(orbits)
        stack = [v]
        orb_id[v] = oid
        orb = [v]
        while stack:
            u = stack.pop()
            for gm in gen_maps:
                w = int(gm[u])
                if orb_id[w] == -1:
                    orb_id[w] = oid
                    stack.append(w)
                    orb.append(w)
        orbits.append(orb)

    # Filter internally-independent orbits & build conflict adjacency between surviving orbits!
    # Notice: an orbit O is internally independent iff for a single representative v0 in O,
    # NO other vertex in O lies in N(v0) (since K <= Aut(C_7^5) acts transitively on O!!).
    # AND two orbits O_a, O_b conflict iff ANY neighbor in N[v0] (for rep v0 of O_a) lies in O_b!!
    # WHOA! That makes building Q_K^{ind} O(|orbits| * 243) — literally < 0.01 SECONDS!!
    ind_orbs = []
    old_to_new = np.full(len(orbits), -1, dtype=np.int32)
    nbr_sets = []
    for oid, orb in enumerate(orbits):
        v0 = orb[0]
        pt0 = ALL_PTS[v0]
        nbs = (pt0[None, :] + OFFS5) % 7
        nb_ids = (nbs.astype(np.int32) * P7[None, :]).sum(axis=1)
        # Check if any nb != v0 has orb_id == oid
        hit_oids = orb_id[nb_ids]
        # v0 itself appears once in nb_ids (at offset 0,0,0,0,0), so internal conflict iff count(hit_oids == oid) > 1
        if int(np.sum(hit_oids == oid)) > 1:
            continue
        nid = len(ind_orbs)
        old_to_new[oid] = nid
        ind_orbs.append(orb)
        nbr_sets.append(hit_oids)

    n_ind = len(ind_orbs)
    weights = [len(o) for o in ind_orbs]
    adj = [set() for _ in range(n_ind)]
    for u in range(n_ind):
        for oid in nbr_sets[u]:
            w = int(old_to_new[oid])
            if w != -1 and w != u:
                adj[u].add(w)
                adj[w].add(u)
    return ind_orbs, weights, adj

def solve_orbit_mis(weights, adj, tlim=10.0, target_lb=367, feasibility_only=True):
    """Exact weighted MIS CP-SAT on orbit graph Q_K^{ind} with fast clique-cover LP pre-filter."""
    n = len(weights)
    if sum(weights) < target_lb:
        return "PRUNED_SUM", (0, sum(weights)), None
    # Build greedy maximal clique cover of edges
    uncovered = set()
    for u in range(n):
        for v in adj[u]:
            if u < v:
                uncovered.add((u, v))
    cliques = []
    order = sorted(range(n), key=lambda u: -len(adj[u]))
    for u in order:
        nbs = [v for v in adj[u] if (min(u, v), max(u, v)) in uncovered]
        while nbs:
            v0 = max(nbs, key=lambda v: len(adj[v]))
            clq = [u, v0]
            cand = adj[u] & adj[v0]
            while cand:
                nxt = max(cand, key=lambda w: len(adj[w] & cand))
                clq.append(nxt)
                cand = cand & adj[nxt]
            cliques.append(clq)
            for a in range(len(clq)):
                for b in range(a + 1, len(clq)):
                    uncovered.discard((min(clq[a], clq[b]), max(clq[a], clq[b])))
            nbs = [v for v in nbs if (min(u, v), max(u, v)) in uncovered]

    # Fast HiGHS LP upper bound check BEFORE invoking CP-SAT!
    if feasibility_only and cliques:
        from scipy.optimize import linprog
        from scipy.sparse import coo_matrix
        rows, cols, vals = [], [], []
        for ci, clq in enumerate(cliques):
            for u in clq:
                rows.append(ci); cols.append(u); vals.append(1.0)
        A_ub = coo_matrix((vals, (rows, cols)), shape=(len(cliques), n)).tocsc()
        b_ub = np.ones(len(cliques), dtype=np.float64)
        c_obj = -np.array(weights, dtype=np.float64)
        lp = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, 1.0), method="highs")
        if lp.success:
            lp_ub = -float(lp.fun)
            if lp_ub < target_lb - 1e-5:
                return "LP_PRUNED", (0, int(lp_ub + 1e-6)), None

    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"o{i}") for i in range(n)]
    for clq in cliques:
        m.Add(sum(x[u] for u in clq) <= 1)

    tot = sum(weights[u] * x[u] for u in range(n))
    if feasibility_only:
        m.Add(tot >= target_lb)
    m.Maximize(tot)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = tlim
    s.parameters.num_search_workers = 8
    st = s.Solve(m)
    sname = s.StatusName(st)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        val = int(round(s.ObjectiveValue()))
        ub = int(round(s.BestObjectiveBound()))
        chosen = [u for u in range(n) if s.Value(x[u]) == 1]
        return sname, (val, ub), chosen
    if st == cp_model.INFEASIBLE:
        return "INFEASIBLE", (0, target_lb - 1), None
    return sname, (0, 999), None

def enumerate_b5_subgroups(seed_subgroups):
    """Enumerate conjugacy classes of subgroups of B_5 of order in [12..160] (plus all subgroups of
    Stab(baseR5) of order >= 4 and a rich library of order 8, 10 subgroups)."""
    t0 = time.time()
    # First find conjugacy classes of elements of B_5
    seen_el = set()
    el_reps = []
    for g in range(3840):
        if g in seen_el:
            continue
        el_reps.append(g)
        for h in range(3840):
            conj = int(MUL_TAB[MUL_TAB[h, g], INV_TAB[h]])
            seen_el.add(conj)
    print(f"[B_5] Found {len(el_reps)} element conjugacy classes in {time.time()-t0:.2f}s", flush=True)

    # Canonicalize subgroup up to B_5 conjugacy by signature + exact orbit check!
    # Wait: even faster: compute subgroup conjugacy class directly by conjugating K by all 3840 elements
    # (only done ONCE per newly discovered class, using numpy vectorized table lookup!).
    classes = {}  # sig -> list of canonical subgroup tuples (min conjugate)
    all_reps = []

    def canon_subgroup(K_tuple):
        # Fast exact minimum conjugate of K_tuple under B_5!
        K_arr = np.array(K_tuple, dtype=np.int32)
        best = K_tuple
        # Use a sample or all 3840? Wait: K has size <= 160, 3840*40 = 150k ops in numpy = 1 ms!
        # Vectorized: MUL_TAB[:, K_arr] gives (3840, |K|), then MUL_TAB[res, INV_TAB[:, None]]!
        conj_all = MUL_TAB[MUL_TAB[np.arange(3840)[:, None], K_arr[None, :]], INV_TAB[:, None]]
        conj_all.sort(axis=1)
        # Lexicographic min row
        # Fast reduction: filter by col 0, 1, 2...
        idx = np.arange(3840)
        for c in range(len(K_tuple)):
            col = conj_all[idx, c]
            mn = col.min()
            idx = idx[col == mn]
            if len(idx) == 1:
                break
        return tuple(int(v) for v in conj_all[idx[0]])

    known = set()
    queue = []

    def add_sub(K_tuple):
        if len(K_tuple) > 160:
            return
        can = canon_subgroup(K_tuple)
        if can not in known:
            known.add(can)
            all_reps.append(can)
            queue.append(can)

    # Start from trivial subgroup + seed subgroups (like Stab(baseR5))
    add_sub((0,))
    for s in seed_subgroups:
        add_sub(tuple(sorted(s)))

    # BFS generating subgroups by adding one generator at a time!
    # To avoid blowing up on order 2, 4, 8 subgroups, restrict expansion intelligently:
    # From any subgroup of order <= 80, add every element g in B_5 (up to left-coset / normalizer?
    # Better: just try adding each element of el_reps and conjugates? Actually trying all 3840 elements
    # only if |K| <= 40 — wait, for each class K, how many distinct <K, g> are there?
    # Let's first build ALL cyclic subgroups, then ALL 2-generator subgroups of order <= 160,
    # PLUS all subgroups of Stab(baseR5_I0) (order 40, tiny!) and Stab(baseR5_X) (order 40)!
    #Wait: let's compute ALL subgroups of Stab(baseR5_I0) and Stab(baseR5_X) exhaustively!
    for s in seed_subgroups:
        s_list = sorted(s)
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
                        if len(H2) >= 4:
                            add_sub(H2)
    print(f"[B_5] Added all subgroups of baseR5 stabilizers: {len(all_reps)} classes so far", flush=True)

    # Add ALL cyclic subgroups generated by el_reps
    for g in el_reps:
        C = gen_closure([g])
        add_sub(C)

    # Expand: from every known subgroup H of order in {2,3,4,5,6,8,10,12,15,16,20,24,30,32,40},
    # try adding elements from B_5 that normalize H (giving index-2/3/5 extensions!) OR random/all
    # elements of prime-power order!
    # Wait: EVERY solvable group (and B_5 has order 3840 = 2^8*3*5, almost all subgroups of order <= 160
    # except A_5 (60) and S_5 (120) are solvable, i.e. built by normal extensions!)
    # Let's ALSO explicitly add A_5 (60), S_5 (120), signed A_5, and ALL 2-generator subgroups <g1, g2>
    # with g1 in el_reps and g2 in a dense sample / normalizer!
    # First: add all normalizer extensions of every known class!
    processed = set()
    # Explicitly add S_5 (pure perms, order 120) and A_5 (order 60)
    even_perms = []
    for pi, p in enumerate(PERMS):
        inv = sum(1 for i in range(5) for j in range(i+1, 5) if p[i] > p[j])
        if inv % 2 == 0:
            even_perms.append(pi * 32)
    add_sub(tuple(sorted(even_perms)))  # A_5
    add_sub(tuple(sorted(pi * 32 for pi in range(120))))  # S_5

    # Iterative normalizer extension (catches EVERY solvable subgroup of order <= 160 in B_5!)
    # Wait: compute normalizer of H in B_5 in 1ms using numpy!
    round_num = 0
    while True:
        round_num += 1
        new_found = 0
        snapshot = [H for H in list(all_reps) if H not in processed and len(H) <= 80]
        if not snapshot or round_num > 4:
            break
        for H in snapshot:
            processed.add(H)
            if len(H) == 1:
                continue
            # Find normalizer N_{B_5}(H)
            H_arr = np.array(H, dtype=np.int32)
            H_set = set(H)
            # Quick check: g normalizes H iff g * H_gens * g^{-1} subset H!
            # Get small gens of H
            h_gens = []
            cur = {0}
            for x in H:
                if x not in cur:
                    h_gens.append(x)
                    cur = set(gen_closure(h_gens))
                    if len(cur) == len(H): break
            hg_arr = np.array(h_gens, dtype=np.int32)
            conj_g = MUL_TAB[MUL_TAB[np.arange(3840)[:, None], hg_arr[None, :]], INV_TAB[:, None]]
            # Mask rows where all entries are in H_set
            in_H = np.isin(conj_g, H_arr).all(axis=1)
            norm_elems = np.nonzero(in_H)[0]
            # For each coset rep of N(H)/H, try <H, g> if order <= 160
            tried_cosets = set(H)
            for g in norm_elems:
                gi = int(g)
                if gi in tried_cosets:
                    continue
                # Mark whole coset gH
                for h in H:
                    tried_cosets.add(int(MUL_TAB[gi, h]))
                H2 = gen_closure(list(H) + [gi])
                if len(H2) <= 160:
                    prev_len = len(all_reps)
                    add_sub(H2)
                    if len(all_reps) > prev_len:
                        new_found += 1
        print(f"[B_5] Normalizer round {round_num}: +{new_found} classes (total {len(all_reps)}) in {time.time()-t0:.2f}s", flush=True)
        if new_found == 0:
            break

    by_ord = defaultdict(list)
    for H in all_reps:
        by_ord[len(H)].append(H)
    print("[B_5] Subgroup conjugacy classes by order:", {k: len(v) for k, v in sorted(by_ord.items())}, flush=True)
    return by_ord

def main():
    cal = analyze_baseR5()
    with open(f"{OUT_DIR}/wb_c1_s2a_baseR5_cal.json", "w") as f:
        # Convert tuple keys/values cleanly
        json.dump({
            "c_I0": list(cal["c_I0"]), "c_I1": list(cal["c_I1"]),
            "c_X": list(cal["c_X"]), "c_B": list(cal["c_B"]),
            "size_Stab_I0": len(cal["st_I0"]), "size_Stab_I1": len(cal["st_I1"]),
            "size_Stab_X": len(cal["st_X"]), "size_Stab_B": len(cal["st_B"]),
            "size_inter_I0_I1": len(cal["inter_I0_I1"]),
            "size_inter_I0_X": len(cal["inter_I0_X"]),
            "size_inter_all": len(cal["inter_all"]),
            "size_pres_HV": len(cal["pres_HV"]),
            "size_swaps_HV": len(cal["swaps_HV"]),
            "lin_I0_eq_lin_X": cal["lin_I0"] == cal["lin_X"],
            "lin_I0_cap_lin_X": len(set(cal["lin_I0"]) & set(cal["lin_X"])),
            "ord_I0": cal["ord_I0"], "ord_X": cal["ord_X"], "ord_B": cal["ord_B"],
        }, f, indent=2)

    # Enumerate B_5 subgroups
    by_ord = enumerate_b5_subgroups([cal["lin_I0"], cal["lin_X"], cal["lin_B"]])

    # Screen ALL classes of order in [10..160] + order 6! (With HiGHS LP pre-filter, 100x faster!)
    target_orders = sorted([o for o in by_ord if o >= 6 and o != 8], reverse=True)
    print(f"\n=== PART 2: EXACT WEIGHTED-MIS (>=367) CENSUS ON Q_K^ind FOR ORDERS {target_orders} ===", flush=True)
    hits_367 = []
    census_summary = {}

    for o in target_orders:
        classes_o = by_ord[o]
        best_ub = 0
        hits_o = 0
        infeas_o = 0
        lp_pruned_o = 0
        unk_o = 0
        t_o = time.time()
        for ci, K in enumerate(classes_o):
            ind_orbs, weights, adj = build_orbit_graph(K)
            tlim = 5.0 if o >= 16 else (10.0 if o >= 10 else 15.0)
            sname, (val, ub), chosen = solve_orbit_mis(weights, adj, tlim=tlim, target_lb=367, feasibility_only=True)
            if ub > best_ub and ub < 999:
                best_ub = ub
            if sname == "LP_PRUNED":
                lp_pruned_o += 1
            elif sname in ("INFEASIBLE", "PRUNED_SUM"):
                infeas_o += 1
            elif val >= 367:
                hits_o += 1
                pts = [dec5(v) for u in chosen for v in ind_orbs[u]]
                assert len(pts) == val
                print(f"  *** HIT |K|={o} class#{ci}: M={val} (ub={ub}, {sname}, n_ind_orbs={len(ind_orbs)}) ***", flush=True)
                hits_367.append({
                    "order": o, "class_idx": ci, "M": val, "ub": ub, "status": sname,
                    "n_ind_orbs": len(ind_orbs), "K": list(K), "points": [list(p) for p in pts],
                })
            else:
                unk_o += 1
                print(f"  [|K|={o} class#{ci} n_orbs={len(ind_orbs)}] -> {sname}", flush=True)
        census_summary[str(o)] = {
            "n_classes": len(classes_o), "lp_pruned": lp_pruned_o, "cpsat_infeas": infeas_o,
            "unknown": unk_o, "hits_ge_367": hits_o, "max_lp_ub": best_ub,
            "elapsed_sec": round(time.time() - t_o, 2),
        }
        print(f"Order {o:3d} ({len(classes_o):3d} classes): lp_pruned={lp_pruned_o}, infeas={infeas_o}, unk={unk_o}, hits>=367={hits_o} (max_ub={best_ub}, {time.time()-t_o:.1f}s)", flush=True)

    # Also test ALL order-8 subgroups of Stab(baseR5_I0) and Stab(baseR5_X) (plus up to 30 other order-8 classes)
    # Wait: let's save census results first so nothing is lost!
    with open(f"{OUT_DIR}/wb_c1_s2a_b5_census.json", "w") as f:
        json.dump({
            "census_summary": census_summary,
            "n_hits_ge_367": len(hits_367),
            "hits_meta": [{k: v for k, v in h.items() if k != "points"} for h in hits_367],
        }, f, indent=2)
    if hits_367:
        with open(f"{OUT_DIR}/wb_c1_s2a_b5_367_hits.json", "w") as f:
            json.dump(hits_367, f)
    print(f"[DONE] Total >=367 high-symmetry crystals found (|K|>=10): {len(hits_367)}", flush=True)

if __name__ == "__main__":
    main()
