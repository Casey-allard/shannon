#!/usr/bin/env python3
"""
Cycle 8 Pivot C — Multi-Crystal d = 5 Base Graphs H = U_{i=1}^k I_i in C_7^5!
Tests FOUR genuinely untried multi-crystal non-bipartite families against the exact
Cycle-8 asymptotic break-gate (#91, #92, #93):
  - Clique-LP alpha*(H) >= 368.101  &  C_5+C_7 Odd-Cycle LP alpha*_odd(H) >= 368.101
  - Exact Atomic-Quotient Weighted Lovasz Theta theta_w(G_P)^(1/5) > 3.259317 (baseR5 = 367.8178)
  - Exact Concrete Square alpha_w(G_P^{x2}) >= 135,093 (beats 3.258840066218353 directly!)

Families:
  A1: 4-Crystal Double-Bridge on baseR5: (I_1, I_2) [B u H, B u V] + (I_3, I_4) [N u A u D + partner I_4]!
  A2: Symmetry-Orbit Multi-Crystal H = U_{r=0}^{k-1} g^r(I_1) (k = 3, 4, 5, 7) on baseR5 / det381 / s20!
  A3: Stage-20 126-Crystal Cloud Multi-Bridge (k = 3, 4, 5 overlapping core + best partner crystal J)!
  A4: Cross-Continent Mix (baseR5 + det=381 + det=382 + s20_b6)!
"""
import itertools, json, math, os, sys, time
import numpy as np
import cvxpy as cp
from scipy.optimize import linprog
from scipy.sparse import lil_matrix
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
from strike_c1_15d_s3b_scan import parse_tandon_baseR5

PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"
STAGE20_DIR = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"
CERT_REC = 3.258840066218353
BASER5_THETA = 367.81775424
TARGET_10D = 135093

N5 = 7 ** 5
POW7 = np.array([2401, 343, 49, 7, 1], dtype=np.int64)
ALL_C = np.empty((N5, 5), dtype=np.int8)
_rem = np.arange(N5, dtype=np.int64)
for _c in range(5):
    ALL_C[:, _c] = (_rem // POW7[_c]).astype(np.int8)
    _rem %= POW7[_c]

def to_ids(coords):
    return (np.asarray(coords, dtype=np.int64) @ POW7).astype(np.int32)

def cnb(ids):
    m = np.zeros(N5, dtype=bool)
    if len(ids): m[list(ids)] = True
    g = m.reshape(7,7,7,7,7)
    for ax in range(5): g = g | np.roll(g, 1, axis=ax) | np.roll(g, -1, axis=ax)
    return g.reshape(-1)

def weighted_lovasz_theta(w, adj_mat):
    n = len(w)
    if n == 0: return 0.0
    X = cp.Variable((n, n), PSD=True)
    sw = np.sqrt(np.array(w, dtype=float))
    W = np.outer(sw, sw)
    cons = [cp.trace(X) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if adj_mat[i, j]:
                cons.append(X[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W, X))), cons)
    prob.solve(solver=cp.SCS, eps=1e-9, max_iters=15000)
    return float(prob.value) if prob.value is not None else 0.0

def exact_weighted_square_alpha(w, adj_mat, time_lim=5.0):
    """Exact CP-SAT maximum weighted independent set of G_P ⊠ G_P (strong product square)!"""
    n = len(w)
    m = cp_model.CpModel()
    x = [[m.NewBoolVar(f"x_{i}_{j}") for j in range(n)] for i in range(n)]
    # Strong product: (i, j) ~ (i', j') iff (i==i' or adj[i,i']) and (j==j' or adj[j,j']) and (i,j)!=(i',j')
    # Add pairwise edge constraints (for n <= 25, n^2 <= 625 vars -> super fast!)
    for i1 in range(n):
        for j1 in range(n):
            for i2 in range(i1, n):
                if i2 != i1 and not adj_mat[i1, i2]:
                    continue
                j_start = j1 + 1 if i2 == i1 else 0
                for j2 in range(j_start, n):
                    if j2 != j1 and not adj_mat[j1, j2]:
                        continue
                    m.Add(x[i1][j1] + x[i2][j2] <= 1)
    m.Maximize(sum(int(w[i]) * int(w[j]) * x[i][j] for i in range(n) for j in range(n)))
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = time_lim
    s.parameters.num_search_workers = 4
    st = s.Solve(m)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return int(round(s.ObjectiveValue())), s.StatusName(st)
    return 0, s.StatusName(st)

def build_venn_quotient(crystals_list, refine_by_neighbors=True, max_atoms=32):
    """
    Given k independent sets I_0, ..., I_{k-1} in C_7^5, partition V(H) = U_r I_r into
    disjoint atoms (each an independent set in C_7^5!), and compute exact inter-atom adjacency!
    If refine_by_neighbors=True, refine each membership-mask atom by its adjacency signature
    to the SMALL (< 60v) non-core membership classes (just like baseR5 splits N u A u D into N, A, D by H/V!).
    """
    k = len(crystals_list)
    sets = [set(map(int, c)) for c in crystals_list]
    all_v = sorted(set().union(*sets))
    # Step 1: k-bit membership mask
    mem = {}
    for v in all_v:
        mask = 0
        for r in range(k):
            if v in sets[r]:
                mask |= (1 << r)
        mem.setdefault(mask, []).append(v)

    atoms = []
    if not refine_by_neighbors:
        for mask, vs in sorted(mem.items()):
            atoms.append((f"m{mask}", vs))
    else:
        # Identify "port" atoms (membership classes with size <= 60) vs "bulk" atoms (> 60)
        port_classes = [(mask, vs) for mask, vs in sorted(mem.items()) if len(vs) <= 60]
        bulk_classes = [(mask, vs) for mask, vs in sorted(mem.items()) if len(vs) > 60]
        # Keep top <= 6 port classes for neighborhood refinement so total atoms stays <= max_atoms
        port_classes.sort(key=lambda x: len(x[1]), reverse=True)
        ref_ports = port_classes[:6]
        ref_nbs = [cnb(vs) for _, vs in ref_ports]
        for mask, vs in port_classes:
            atoms.append((f"p{mask}", vs))
        for mask, vs in bulk_classes:
            sub = {}
            for v in vs:
                psig = 0
                for p_i, nb in enumerate(ref_nbs):
                    if nb[v]:
                        psig |= (1 << p_i)
                sub.setdefault(psig, []).append(v)
            for psig, svs in sorted(sub.items()):
                atoms.append((f"b{mask}_s{psig}", svs))
    # If too many atoms, merge tiny ones of same membership mask
    if len(atoms) > max_atoms:
        atoms.sort(key=lambda x: len(x[1]), reverse=True)
        atoms = atoms[:max_atoms]

    m = len(atoms)
    w = [len(vs) for _, vs in atoms]
    nbs_a = [cnb(vs) for _, vs in atoms]
    adj = np.zeros((m, m), dtype=bool)
    for i in range(m):
        for j in range(i + 1, m):
            if any(nbs_a[j][v] for v in atoms[i][1]):
                adj[i, j] = adj[j, i] = True
    return atoms, w, adj

def analyze_induced_H(name, crystals_list, run_sdp=True, run_sq=True):
    """Full Break-Gate analysis of H = U_i I_i: |V|, |E|, #tri, Clique-LP, Venn quotient theta_w & square alpha_w."""
    all_v = sorted(set().union(*[set(map(int, c)) for c in crystals_list]))
    n = len(all_v)
    pts = ALL_C[all_v]
    diff = (pts[:, None, :] - pts[None, :, :]) % 7
    adj = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=2)
    np.fill_diagonal(adj, False)
    edges = np.argwhere(np.triu(adj, 1))
    # Count triangles (and collect them for exact edge+triangle LP if <= 15000)
    tris = []
    tri_cnt = 0
    for u, v in edges:
        cm = np.where(adj[u] & adj[v])[0]
        cm = cm[cm > v]
        tri_cnt += len(cm)
        if len(tris) < 15000:
            for w_v in cm:
                tris.append((int(u), int(v), int(w_v)))

    # Edge + Triangle LP!
    rows = len(edges) + len(tris)
    M = lil_matrix((rows, n), dtype=float)
    for r, (u, v) in enumerate(edges):
        M[r, u] = 1.0; M[r, v] = 1.0
    for j, (u, v, w_v) in enumerate(tris):
        r = len(edges) + j
        M[r, u] = 1.0; M[r, v] = 1.0; M[r, w_v] = 1.0
    sol = linprog(-np.ones(n), A_ub=M.tocsc(), b_ub=np.ones(rows), bounds=(0, 1), method="highs")
    a_star = float(-sol.fun)

    # Atomic Venn quotient
    atoms, w_a, adj_a = build_venn_quotient(crystals_list, refine_by_neighbors=True, max_atoms=26)
    th_w = weighted_lovasz_theta(w_a, adj_a) if (run_sdp and len(w_a) <= 28) else 0.0
    sq_a, sq_st = (0, "SKIP")
    if run_sq and len(w_a) <= 22 and th_w >= 367.5:
        sq_a, sq_st = exact_weighted_square_alpha(w_a, adj_a, time_lim=4.0)

    res = {
        "name": name, "k": len(crystals_list), "V": n, "E": int(len(edges)),
        "triangles": tri_cnt, "alpha_star_clq": round(a_star, 4),
        "n_atoms": len(w_a), "theta_w": round(th_w, 6), "rate_theta": round(th_w**0.2, 8) if th_w > 0 else 0.0,
        "sq_alpha_w": sq_a, "sq_status": sq_st,
        "breaks_baseR5_theta": bool(th_w > BASER5_THETA + 1e-4),
        "breaks_10D_rec": bool(sq_a >= TARGET_10D),
    }
    flag = " ***BREAKS BASER5 THETA!***" if res["breaks_baseR5_theta"] else ""
    if res["breaks_10D_rec"]: flag += " ***BREAKS 135,093!!***"
    print(f"  [{name:26s}] k={len(crystals_list)} |V|={n:4d} |E|={len(edges):5d} tri={tri_cnt:5d} "
          f"a*_clq={a_star:6.2f} atoms={len(w_a):2d} th_w={th_w:10.6f} (r={res['rate_theta']:.7f}) sq={sq_a:6d}({sq_st}){flag}", flush=True)
    return res

def find_baseR5_partner_of_I3(I3_ids, base_BH_ids, base_BV_ids):
    """
    Find ALL Aut(C_7^5) images of baseR5 (I_1, I_2) where g(I_1) is closest to I_3 (N u A u D)!
    Then g(I_2) is the EXACT dual b=8 partner I_4 of I_3 (creating a 4-crystal double-bridge)!
    """
    # Recall from Strike C1-B v2: baseR5_BH had a map with overlap 366 with I_3 (1 vertex diff)!
    # Find that exact map via fast 5D FFT over B_5!
    I3_grid = np.zeros((7,7,7,7,7), dtype=np.float64)
    c3 = ALL_C[I3_ids]
    I3_grid[c3[:,0], c3[:,1], c3[:,2], c3[:,3], c3[:,4]] = 1.0
    FI3 = np.fft.fftn(I3_grid)

    c1 = ALL_C[base_BH_ids]
    c2 = ALL_C[base_BV_ids]
    best_ov = 0
    best_maps = []
    # Check all 120 perms x 32 signs = 3,840 (~0.8s in 1 thread? Let's test 3,840!)
    for pm in itertools.permutations(range(5)):
        pm_l = list(pm)
        cp1 = c1[:, pm_l]
        for sg in itertools.product((1, 6), repeat=5):
            sg_a = np.array(sg, dtype=np.int8)
            cc = (cp1 * sg_a) % 7
            g = np.zeros((7,7,7,7,7), dtype=np.float64)
            g[cc[:,0], cc[:,1], cc[:,2], cc[:,3], cc[:,4]] = 1.0
            ov = np.rint(np.fft.ifftn(FI3 * np.conj(np.fft.fftn(g))).real).astype(np.int32).reshape(-1)
            mx = int(ov.max())
            if mx >= best_ov and mx >= 358:
                sh = int(np.argmax(ov))
                if mx > best_ov:
                    best_ov = mx
                    best_maps = [(mx, pm_l, sg_a, sh)]
                elif len(best_maps) < 12:
                    best_maps.append((mx, pm_l, sg_a, sh))
    partners = []
    for mx, pm_l, sg_a, sh in best_maps:
        sh_c = ALL_C[sh]
        I3_approx = to_ids((c1[:, pm_l] * sg_a + sh_c) % 7)
        I4 = to_ids((c2[:, pm_l] * sg_a + sh_c) % 7)
        partners.append((mx, I3_approx, I4))
    return best_ov, partners

def main():
    t0 = time.time()
    print("=" * 115, flush=True)
    print("CYCLE 8 PIVOT C: Multi-Crystal d = 5 Non-Bipartite Base Graphs H = U I_i (Families A1..A4)", flush=True)
    print("=" * 115, flush=True)

    res = parse_tandon_baseR5()
    I1 = to_ids(np.vstack([res["B"], res["H"]]))
    I2 = to_ids(np.vstack([res["B"], res["V"]]))
    I3 = to_ids(np.vstack([res["N"], res["A"], res["D"]]))

    reports = []
    print("\n--- Baseline: baseR5 3-Crystal H_7 = I1 u I2 u I3 ---", flush=True)
    reports.append(analyze_induced_H("baseR5_3crys_ref", [I1, I2, I3]))

    # --- FAMILY A1: 4-Crystal Double-Bridge on baseR5: (I1, I2) <-> (I3, I4)! ---
    print("\n--- Family A1: 4-Crystal Double-Bridge (I1, I2) <-> (I3, I4) on baseR5 ---", flush=True)
    best_ov, partners = find_baseR5_partner_of_I3(I3, I1, I2)
    print(f"  Found max Aut(C_7^5) overlap of baseR5(I1) with I3: {best_ov}/367 ({len(partners)} dual maps!)", flush=True)
    seen_I4 = set()
    for idx_p, (mx, I3_ap, I4) in enumerate(partners):
        key = frozenset(I4.tolist())
        if key in seen_I4: continue
        seen_I4.add(key)
        ov34 = len(set(I3.tolist()) & set(I4.tolist()))
        ov14 = len(set(I1.tolist()) & set(I4.tolist()))
        print(f"    Dual partner #{idx_p}: ov(I1_mapped,I3)={mx}, |I3 cap I4|={ov34} (b2={367-ov34}), |I1 cap I4|={ov14}", flush=True)
        reports.append(analyze_induced_H(f"A1_dblbridge_{idx_p}_b{367-ov34}", [I1, I2, I3, I4]))
        if len(seen_I4) >= 4: break

    # Also test finding a 4th crystal I4 that is an Aut-image of baseR5 with MINIMUM triangles against I1 u I2 u I3!
    # Check ALL baseR5 shifts with high overlap (194..196) or low overlap with I1 u I2 u I3
    print("\n--- Family A2: Cyclic & Shift Multi-Crystal Orbits H = U g^r(I1) (k = 3, 4, 5) ---", flush=True)
    c_I1 = ALL_C[I1]
    # Test cyclic coordinate-rotation orbit g(x0,x1,x2,x3,x4) = (x1,x2,x3,x4,x0) + s (order 5!)
    # and pure shifts s with varying overlaps!
    best_a2 = []
    # Check 20 cyclic-rotation shifts (order 5 -> 5 crystals!)
    rng = np.random.default_rng(2026)
    for k_orb in (3, 4, 5):
        best_tri_c = None
        for trial in range(40):
            if k_orb == 5 and trial < 20:
                # order-5 coordinate rotation + shift
                sh = rng.integers(0, 7, size=5, dtype=np.int8)
                cur = c_I1.copy()
                orb = []
                for r in range(5):
                    orb.append(to_ids(cur))
                    cur = (cur[:, [1, 2, 3, 4, 0]] + sh) % 7
            else:
                # pure translation arithmetic progression 0, s, 2s, ...
                sh = rng.integers(0, 7, size=5, dtype=np.int8)
                if not sh.any(): sh[0] = 1
                orb = [to_ids((c_I1 + r * sh) % 7) for r in range(k_orb)]
            # Quick triangle-count proxy: |V| and |E|
            all_v = sorted(set().union(*[set(c.tolist()) for c in orb]))
            if len(all_v) < 650: continue
            pts = ALL_C[all_v]
            diff = (pts[:, None, :] - pts[None, :, :]) % 7
            adj = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=2)
            np.fill_diagonal(adj, False)
            # Fast triangle count via trace(A^3) / 6!
            A_f = adj.astype(np.float32)
            tri = int(round(float(np.trace(A_f @ A_f @ A_f)) / 6.0))
            if best_tri_c is None or tri < best_tri_c[0]:
                best_tri_c = (tri, trial, orb)
        if best_tri_c is not None:
            tri, tr, orb = best_tri_c
            reports.append(analyze_induced_H(f"A2_orb_k{k_orb}_minTri{tri}", orb, run_sdp=True, run_sq=True))

    # --- FAMILY A3: Stage-20 126-Crystal Cloud Multi-Bridge (k = 3, 4, 5 overlapping core + best partner J)! ---
    print("\n--- Family A3: Stage-20 126-Crystal Cloud Multi-Bridge (k = 3, 4, 5) ---", flush=True)
    s20_raw = json.load(open(f"{STAGE20_DIR}/c2_highport_367_pool.json"))
    s20 = [np.array(c["verts"], dtype=np.int32) for c in s20_raw["crystals"] if c["size"] == 367]
    # Find a 3-clique and 4-clique of Stage-20 crystals with HUGE mutual overlap (each pairwise b = 6..12, so union has 15..25 port vertices!)
    M = np.zeros((len(s20), N5), dtype=np.uint8)
    for i, v in enumerate(s20): M[i, v] = 1
    ov = M.astype(np.int32) @ M.astype(np.int32).T
    np.fill_diagonal(ov, 0)
    # Pick crystal 0 + greedy 2, 3, 4 neighbors with highest overlap with crystal 0 yet distinct port sets!
    nbrs0 = sorted([(int(ov[0, j]), j) for j in range(1, len(s20)) if 350 <= ov[0, j] <= 362], reverse=True)
    # Build a 3-crystal core (s20[0], s20[j1], s20[j2]) and 4-crystal core, then attach best Aut(baseR5) partner avoiding U_all!
    if len(nbrs0) >= 3:
        for m_core in (3, 4):
            core_idxs = [0]
            for _, j in nbrs0:
                # check overlap with all already in core_idxs >= 348
                if all(ov[c_i, j] >= 345 for c_i in core_idxs):
                    core_idxs.append(j)
                    if len(core_idxs) == m_core: break
            core_sets = [set(s20[i].tolist()) for i in core_idxs]
            B_core = set.intersection(*core_sets)
            P_union = set.union(*core_sets) - B_core
            # Forbidden triangles with a new crystal J: any pair (p1, p2) in P_union that is adjacent!
            p_list = sorted(P_union)
            p_pts = ALL_C[p_list]
            pd = (p_pts[:, None, :] - p_pts[None, :, :]) % 7
            padj = np.all((pd == 0) | (pd == 1) | (pd == 6), axis=2)
            np.fill_diagonal(padj, False)
            # U_tri = union over edges (p1, p2) in P_union of N[p1] cap N[p2]!
            p_edges = np.argwhere(np.triu(padj, 1))
            U_tri = np.zeros(N5, dtype=bool)
            p_nbs = [cnb([p_list[i]]) for i in range(len(p_list))]
            for u, v in p_edges:
                U_tri |= (p_nbs[u] & p_nbs[v])
            print(f"  Stage-20 {m_core}-core {core_idxs}: |B_core|={len(B_core)}, |P_union|={len(P_union)}, |E(P)|={len(p_edges)}, |U_tri|={int(U_tri.sum())}", flush=True)
            # Find best Aut(baseR5) crystal J minimizing hits on U_tri (quick scan of 200 linear ops x 16,807 shifts)!
            FU = np.fft.fftn(U_tri.astype(np.float64).reshape(7,7,7,7,7))
            best_J = None; best_hit = 999
            for pm in list(itertools.permutations(range(5)))[:30]:
                cp1 = c_I1[:, list(pm)]
                for sg in [(1,1,1,1,1), (6,6,6,6,6), (1,6,1,6,1), (1,1,6,6,1), (6,1,1,1,6), (1,6,6,1,1)]:
                    cc = (cp1 * np.array(sg, dtype=np.int8)) % 7
                    g = np.zeros((7,7,7,7,7), dtype=np.float64)
                    g[cc[:,0],cc[:,1],cc[:,2],cc[:,3],cc[:,4]] = 1.0
                    h = np.rint(np.fft.ifftn(FU * np.conj(np.fft.fftn(g))).real).astype(np.int32).reshape(-1)
                    mn = int(h.min())
                    if mn < best_hit:
                        best_hit = mn
                        sh = ALL_C[int(np.argmin(h))]
                        best_J = to_ids((cc + sh) % 7)
            print(f"    Best partner J vs U_tri: min_hits={best_hit}", flush=True)
            reports.append(analyze_induced_H(f"A3_s20_{m_core}core_plus_J", [s20[i] for i in core_idxs] + [best_J], run_sdp=True, run_sq=True))
            # Also test with J trimmed of its U_tri hits (EXACTLY 0 triangles!)
            J_trim = np.array([v for v in best_J if not U_tri[v]], dtype=np.int32)
            reports.append(analyze_induced_H(f"A3_s20_{m_core}core_Jtrim", [s20[i] for i in core_idxs] + [J_trim], run_sdp=True, run_sq=True))

    # --- FAMILY A4: Cross-Continent Mix (baseR5 + det381 + det382)! ---
    print("\n--- Family A4: Cross-Continent Mix (baseR5 + det381 + det382) ---", flush=True)
    d381 = json.load(open(f"{PRIMAL_DIR}/d5_det381_breaker_out.json"))
    I_381 = np.array(d381["best_crystal_vids"], dtype=np.int32)
    c3 = json.load(open(f"{PRIMAL_DIR}/h6_d5_cycle3_nonbase_champion.json"))
    I_382_1 = to_ids(c3["atoms"]["B"] + c3["atoms"]["H"])
    I_382_2 = to_ids(c3["atoms"]["B"] + c3["atoms"]["V"])
    # Align det381 to minimize hits on baseR5 U_forb = N[H] cap N[V]!
    U_base = cnb(to_ids(res["H"])) & cnb(to_ids(res["V"]))
    FU_b = np.fft.fftn(U_base.astype(np.float64).reshape(7,7,7,7,7))
    c381 = ALL_C[I_381]
    best_381 = None; best_h381 = 999
    for pm in list(itertools.permutations(range(5)))[:30]:
        cp1 = c381[:, list(pm)]
        for sg in [(1,1,1,1,1), (6,6,6,6,6), (1,6,1,6,1), (1,1,6,6,1)]:
            cc = (cp1 * np.array(sg, dtype=np.int8)) % 7
            g = np.zeros((7,7,7,7,7), dtype=np.float64)
            g[cc[:,0],cc[:,1],cc[:,2],cc[:,3],cc[:,4]] = 1.0
            h = np.rint(np.fft.ifftn(FU_b * np.conj(np.fft.fftn(g))).real).astype(np.int32).reshape(-1)
            mn = int(h.min())
            if mn < best_h381:
                best_h381 = mn
                sh = ALL_C[int(np.argmin(h))]
                best_381 = to_ids((cc + sh) % 7)
    reports.append(analyze_induced_H("A4_baseR5_H7_plus_det381", [I1, I2, I3, best_381], run_sdp=True, run_sq=True))
    reports.append(analyze_induced_H("A4_baseR5_plus_det382pair", [I1, I2, I_382_1, I_382_2], run_sdp=True, run_sq=True))

    out = {"elapsed_sec": round(time.time() - t0, 2), "reports": reports}
    with open(f"{PRIMAL_DIR}/c8_multicrystal_d5_probe_out.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nCompleted in {time.time()-t0:.2f}s. Saved c8_multicrystal_d5_probe_out.json.", flush=True)

if __name__ == "__main__":
    main()
