"""
Stage 26 Cycle 1 — Frontier L-B2:
Genuinely Non-baseR5 Asymmetric Weighted Blow-Up Cores in d = 6 (chiral 1,118)
and d = 7 (chiral 3,674) — Minute-5 Gate: theta_w(G_w)^(1/d) > 3.258840066218353.

Asymptotic Litmus Test:
If this succeeds, it moves 3.258840066218353 <= Theta(C_7) <= 3.317667207395 upward
by constructing a strictly non-baseR5 asymmetric weighted separation core G_w in C_7^6
or C_7^7 with verified theta_w(G_w)^(1/d) > 3.2588400662 and blow-up alpha_w(G_w^k)^(1/(kd))
strictly exceeding 3.258840066218353.
"""
import json
import math
import time
import numpy as np
import cvxpy as cp
import scipy.sparse as sp
from ortools.sat.python import cp_model

CERT_LB = 3.258840066218353


def load_crystal(path):
    with open(path) as f:
        data = json.load(f)
    verts = np.array(data["vertices"], dtype=np.int8)
    d = int(data["d"])
    return d, verts


def encode_verts(verts):
    d = verts.shape[1]
    pows = (7 ** np.arange(d, dtype=np.int64))
    return verts.astype(np.int64) @ pows


def verify_indep(verts):
    """Fast check via neighbor lookup on 7^d grid."""
    d = verts.shape[1]
    N = 7 ** d
    occ = np.zeros(N, dtype=np.uint8)
    ids = encode_verts(verts)
    if len(np.unique(ids)) != len(ids):
        return False, -1
    occ[ids] = 1
    # Check 3^d - 1 neighbors
    shifts = np.array(np.meshgrid(*([[0, 1, 6]] * d))).T.reshape(-1, d)
    shifts = shifts[1:]  # drop all-zero
    pows = 7 ** np.arange(d, dtype=np.int64)
    for sh in shifts:
        nbr = ((verts + sh) % 7).astype(np.int64) @ pows
        if np.any(occ[nbr]):
            return False, int(np.sum(occ[nbr]))
    return True, 0


def compute_coverage_and_deg(d, verts):
    """Compute exact conflict degree deg_I(x) = |N[x] cap I| for all x in Z_7^d."""
    N = 7 ** d
    # Use 1D separable box-filter convolution along each axis mod 7!
    # That takes O(d * 7^d) instead of O(3^d * 7^d) — instant even for d = 7 (823,543)!
    arr = np.zeros((7,) * d, dtype=np.int32)
    idx = tuple(verts[:, i] for i in range(d))
    arr[idx] = 1
    cov = arr.copy()
    for axis in range(d):
        cov = cov + np.roll(cov, 1, axis=axis) + np.roll(cov, -1, axis=axis)
    return arr, cov


def weighted_lovasz_theta_small(weights, adj_mat):
    """Exact weighted Lovasz theta for small m <= 60 via Clarabel SDP."""
    m = len(weights)
    w = np.array(weights, dtype=np.float64)
    if m == 0:
        return 0.0
    if m == 1:
        return float(w[0])
    # Dual SDP: min t s.t. t*I + Z - sqrt(w)sqrt(w)^T >= 0, Z_ii = 0, Z_ij = 0 on non-edges
    sw = np.sqrt(w)
    W = np.outer(sw, sw)
    t = cp.Variable()
    Z = cp.Variable((m, m), symmetric=True)
    constraints = [t * np.eye(m) + Z - W >> 0, cp.diag(Z) == 0]
    for i in range(m):
        for j in range(i + 1, m):
            if not adj_mat[i, j]:
                constraints.append(Z[i, j] == 0)
    prob = cp.Problem(cp.Minimize(t), constraints)
    try:
        prob.solve(solver=cp.CLARABEL)
        if prob.value is not None and prob.status in ("optimal", "optimal_inaccurate"):
            return float(prob.value)
    except Exception:
        pass
    prob.solve(solver=cp.SCS, max_iters=5000, eps=1e-6)
    return float(prob.value) if prob.value is not None else -1.0


def solve_weighted_square(weights, adj_mat, time_limit=10.0):
    """Exact alpha_w(G_w ⊠ G_w) via CP-SAT for small m <= 25."""
    m = len(weights)
    model = cp_model.CpModel()
    x = [[model.NewBoolVar(f"x_{i}_{j}") for j in range(m)] for i in range(m)]
    # Closed adjacency: close[i][j] = (i == j) or adj_mat[i][j]
    close = np.eye(m, dtype=bool) | adj_mat
    for i1 in range(m):
        for j1 in range(m):
            for i2 in range(m):
                if not close[i1, i2]:
                    continue
                for j2 in range(m):
                    if not close[j1, j2]:
                        continue
                    if (i1, j1) < (i2, j2):
                        model.Add(x[i1][j1] + x[i2][j2] <= 1)
    model.Maximize(
        sum(int(weights[i]) * int(weights[j]) * x[i][j] for i in range(m) for j in range(m))
    )
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 8
    status = solver.Solve(model)
    best = int(round(solver.ObjectiveValue())) if status in (cp_model.OPTIMAL, cp_model.FEASIBLE) else 0
    ub = float(solver.BestObjectiveBound())
    return best, ub, solver.StatusName(status)


def extract_atom_core(d, sets_list, tag):
    """
    Given a list of K independent sets I_0, ..., I_{K-1} in C_7^d (as boolean arrays on (7,)*d),
    build the exact disjoint-atom decomposition (by membership signature in {0,1}^K)
    AND also build the twin-merged conflict graph G_w, then run Minute-5 theta_w gate!
    """
    K = len(sets_list)
    # Assign each vertex in union(I_j) a bitmask signature of which I_j contain it
    sig = np.zeros((7,) * d, dtype=np.int32)
    for k, arr in enumerate(sets_list):
        sig += (arr.astype(np.int32) << k)

    # Disjoint atoms are the nonempty signature classes!
    unique_sigs = [int(s) for s in np.unique(sig) if s > 0]
    m = len(unique_sigs)
    atoms = []
    weights = []
    for s in unique_sigs:
        mask = (sig == s).astype(np.int32)
        w = int(np.sum(mask))
        # Every atom is a subset of some I_k (since s > 0), hence AUTOMATICALLY independent!
        atoms.append(mask)
        weights.append(w)

    # Compute exact conflict adjacency between atoms via separable 1D box convolution!
    adj = np.zeros((m, m), dtype=bool)
    for i in range(m):
        # Closed neighborhood N[A_i]
        nb = atoms[i].copy()
        for axis in range(d):
            nb = nb + np.roll(nb, 1, axis=axis) + np.roll(nb, -1, axis=axis)
        nb_bool = (nb > 0)
        for j in range(i + 1, m):
            if np.any(nb_bool & (atoms[j] > 0)):
                adj[i, j] = True
                adj[j, i] = True

    # Merge identical-neighborhood twins? No, twins that are non-adjacent can be summed?
    # Wait: if i and j are NON-adjacent AND have identical neighborhoods, they can be merged
    # into a single independent set of weight w_i + w_j!
    # Check if any pair (i, j) is non-adjacent with identical closed neighborhood on the rest:
    # Even simpler: keep exact atoms if m <= 50 and compute EXACT theta_w(G_w)!
    tw = weighted_lovasz_theta_small(weights, adj) if m <= 60 else -1.0
    rate_tw = (tw ** (1.0 / d)) if tw > 0 else 0.0
    gate = CERT_LB ** d
    # Also compute exact alpha_w(G_w) directly
    max_single = max(int(np.sum(a)) for a in sets_list)
    n_nonedges = int(m * (m - 1) // 2 - np.sum(adj) // 2)
    print(f"  [{tag}] K={K}, atoms m={m}, nonedges={n_nonedges}, max_I={max_single}, sum_w={sum(weights)} | "
          f"theta_w={tw:.4f} (rate={rate_tw:.6f}) vs Gate {gate:.2f} ({'*** PASS ***' if rate_tw > CERT_LB else 'FAIL'})",
          flush=True)
    return m, weights, adj, tw, rate_tw


def analyze_crystal(name, path):
    t0 = time.time()
    d, verts = load_crystal(path)
    ok, bad = verify_indep(verts)
    print(f"\n============================================================", flush=True)
    print(f"Crystal: {name} (d={d}, |I|={len(verts)}, rate={len(verts)**(1/d):.6f}, indep_ok={ok})", flush=True)
    print(f"Asymptotic Break-Gate: {CERT_LB**d:.2f} (3.258840^{d}), Lovasz theta^{d} = {(7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)))**d:.2f}", flush=True)

    arr, cov = compute_coverage_and_deg(d, verts)
    # Histogram of conflict degrees deg_I(x) for x NOT in I
    outside_cov = cov[arr == 0]
    vals, cnts = np.unique(outside_cov, return_counts=True)
    hist = {int(v): int(c) for v, c in zip(vals, cnts)}
    print(f"  Coverage hist on Z_7^{d} \\ I (deg -> count): {dict(list(hist.items())[:8])}", flush=True)
    print(f"  deg=0 (free): {hist.get(0,0)}, deg=1 (1-conflict ports): {hist.get(1,0)}, deg=2: {hist.get(2,0)}, mean_cov={cov.mean():.3f}", flush=True)

    # Check if ANY 1-conflict port pairs are non-adjacent to each other and share a blocker u in I -> (1,2) swap?
    # More importantly: build asymmetric weighted cores from:
    # (A) Pairs & triples & 5-tuples of chiral shifts / reflections / coordinate permutations!
    #     Find shifts s that MAXIMIZE non-edges (separated subsets) between I and (-I + s) or (I + s)!
    #     Notice: x in I is separated from (J) iff cov_J[x] == 0!
    #     Wait: for J = I + s, cov_{I+s}[x] = cov_I[x - s]!
    #     So the number of vertices of I separated from (I + s) is:
    #     sep_cnt(s) = sum_{x in I} 1[cov_I[x - s] == 0] — Wait: since cov_I == 0 is EMPTY if I is maximal!
    #     AHA!! If deg=0 count is 0, then EVERY vertex of Z_7^d is in N[I], so NO vertex of ANY second crystal J
    #     can be separated from ALL of I — separation ONLY happens between PROPER SUBSETS of I and J!
    #     Specifically, if we split I = B union P (where B = I cap J or B = high-overlap core),
    #     the atoms of (I_0, I_1, ..., I_{K-1}) automatically split I_0 into 2^K - 1 subsets,
    #     AND ANY pair of atoms (A_a, A_b) CAN be separated even when I_0 and I_1 are individually dominating!

    # Test K = 2, 3, 4, 5 combinations of:
    #   (1) Translates I + s (picking shifts with LARGE overlap |I cap (I+s)| OR small overlap!)
    #   (2) Chiral mirrors (-I + s) (completely different crystal!)
    #   (3) Coordinate cyclic shifts rot(I) + s!
    rng = np.random.default_rng(2600 + d)
    # Compute autocorrelation |I cap (I+s)| and cross-correlation |I cap (-I+s)| via FFT!
    fI = np.fft.fftn(arr.astype(np.float64))
    auto_corr = np.round(np.fft.ifftn(np.abs(fI) ** 2).real).astype(np.int64)
    neg_arr = np.zeros_like(arr)
    neg_verts = (-verts) % 7
    neg_arr[tuple(neg_verts[:, i] for i in range(d))] = 1
    fNeg = np.fft.fftn(neg_arr.astype(np.float64))
    chiral_corr = np.round(np.fft.ifftn(fI * np.conj(fNeg)).real).astype(np.int64)

    # Find top overlaps (excluding s=0 for auto_corr)
    auto_flat = auto_corr.copy()
    auto_flat[(0,) * d] = -1
    top_auto_idx = np.unravel_index(np.argsort(-auto_flat.ravel())[:5], (7,) * d)
    top_auto_shifts = [tuple(int(top_auto_idx[ax][k]) for ax in range(d)) for k in range(5)]
    top_auto_vals = [int(auto_corr[s]) for s in top_auto_shifts]

    top_chiral_idx = np.unravel_index(np.argsort(-chiral_corr.ravel())[:5], (7,) * d)
    top_chiral_shifts = [tuple(int(top_chiral_idx[ax][k]) for ax in range(d)) for k in range(5)]
    top_chiral_vals = [int(chiral_corr[s]) for s in top_chiral_shifts]

    min_chiral_idx = np.unravel_index(np.argsort(chiral_corr.ravel())[:5], (7,) * d)
    min_chiral_shifts = [tuple(int(min_chiral_idx[ax][k]) for ax in range(d)) for k in range(5)]
    min_chiral_vals = [int(chiral_corr[s]) for s in min_chiral_shifts]

    print(f"  Top self-shift overlaps |I cap (I+s)|: {list(zip(top_auto_shifts[:3], top_auto_vals[:3]))}", flush=True)
    print(f"  Top chiral-mirror overlaps |I cap (-I+s)|: {list(zip(top_chiral_shifts[:3], top_chiral_vals[:3]))}", flush=True)
    print(f"  Min chiral-mirror overlaps |I cap (-I+s)|: {list(zip(min_chiral_shifts[:3], min_chiral_vals[:3]))}", flush=True)

    def shift_arr(a, s):
        out = a
        for ax, sh in enumerate(s):
            if sh:
                out = np.roll(out, sh, axis=ax)
        return out

    # Test K=2, 3, 4, 5 atom cores!
    # (1) Top-overlap self-shift pair & triple
    extract_atom_core(d, [arr, shift_arr(arr, top_auto_shifts[0])], f"{name}_2self_maxov")
    extract_atom_core(d, [arr, shift_arr(neg_arr, top_chiral_shifts[0])], f"{name}_2chiral_maxov")
    extract_atom_core(d, [arr, shift_arr(neg_arr, min_chiral_shifts[0])], f"{name}_2chiral_minov")

    # (2) 3-crystal high-overlap cores (up to 7 atoms!)
    extract_atom_core(d, [arr, shift_arr(arr, top_auto_shifts[0]), shift_arr(arr, top_auto_shifts[1])], f"{name}_3self_maxov")
    extract_atom_core(d, [arr, shift_arr(neg_arr, top_chiral_shifts[0]), shift_arr(arr, top_auto_shifts[0])], f"{name}_3mixed_maxov")

    # (3) 4-crystal cores (up to 15 atoms!) & 5-crystal cores (up to 31 atoms!)
    s4_self = [arr] + [shift_arr(arr, top_auto_shifts[k]) for k in range(3)]
    extract_atom_core(d, s4_self, f"{name}_4self_maxov")
    s4_mix = [arr, shift_arr(arr, top_auto_shifts[0]), shift_arr(neg_arr, top_chiral_shifts[0]), shift_arr(neg_arr, top_chiral_shifts[1])]
    extract_atom_core(d, s4_mix, f"{name}_4mixed_maxov")

    s5_self = [arr] + [shift_arr(arr, top_auto_shifts[k]) for k in range(4)]
    m5, w5, adj5, tw5, r5 = extract_atom_core(d, s5_self, f"{name}_5self_maxov")

    s5_mix = [arr, shift_arr(arr, top_auto_shifts[0]), shift_arr(arr, top_auto_shifts[1]),
              shift_arr(neg_arr, top_chiral_shifts[0]), shift_arr(neg_arr, top_chiral_shifts[1])]
    extract_atom_core(d, s5_mix, f"{name}_5mixed_maxov")

    # (4) Coordinate-cyclic-orbit 6-crystal core (for d=6: all 6 cyclic coordinate rotations!)
    if d == 6:
        rot_sets = [np.transpose(arr, tuple((i + r) % d for i in range(d))) for r in range(5)]
        extract_atom_core(d, rot_sets, f"{name}_5rot_orbit")

        # (5) Also test PARTITIONING I into k=10..20 spatial slabs / Voronoi pockets + deg=1/deg=2 port vertices!
        # Take ALL vertices of Z_7^6 with deg_I(x) == 1 (1-conflict ports!), group by which single vertex u in I they hit?
        # Even better: greedily find a MAXIMAL INDEPENDENT SET P_1 inside {x not in I : deg_I(x) == 1}!
        # Every vertex p in P_1 conflicts with ONLY 1 vertex u(p) in I!
        # Let B = I \ {u(p) : p in P_1} and H_port = {u(p) : p in P_1}, V_port = P_1!
        deg1_coords = np.argwhere((arr == 0) & (cov == 1))
        print(f"  d=6 deg_I==1 port pool size: {len(deg1_coords)}", flush=True)
        if len(deg1_coords) > 0:
            # Find which single u in I blocks each deg1 vertex, and build a 5-letter or 10-letter port graph!
            # For each deg1 vertex, find its unique blocker in I
            blocker_map = {}
            pows = 7 ** np.arange(d, dtype=np.int64)
            I_set = set(encode_verts(verts).tolist())
            shifts3 = np.array(np.meshgrid(*([[0, 1, 6]] * d))).T.reshape(-1, d)
            deg1_by_blocker = {}
            for pt in deg1_coords:
                nbrs = ((pt + shifts3) % 7).astype(np.int64) @ pows
                hits = [int(nid) for nid in nbrs if int(nid) in I_set]
                if len(hits) == 1:
                    deg1_by_blocker.setdefault(hits[0], []).append(pt)
            multi_hit = {k: v for k, v in deg1_by_blocker.items() if len(v) >= 2}
            print(f"  deg_I==1 unique blockers: {len(deg1_by_blocker)}, blockers with >=2 deg1-ports: {len(multi_hit)}", flush=True)

    # (6) ALSO test d = 6 / d = 7: what if we take K = 5 RANDOM shifts of I (small overlap -> many balanced atoms!)
    rand_shifts = [tuple(int(x) for x in rng.integers(0, 7, size=d)) for _ in range(4)]
    extract_atom_core(d, [arr] + [shift_arr(arr, s) for s in rand_shifts], f"{name}_5self_rand")

    print(f"  Done {name} in {time.time() - t0:.2f}s", flush=True)


def main():
    analyze_crystal("d6_chiral_1118", "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json")
    analyze_crystal("d7_chiral_3674", "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d7_chiral_3674_champion.json")


if __name__ == "__main__":
    main()
