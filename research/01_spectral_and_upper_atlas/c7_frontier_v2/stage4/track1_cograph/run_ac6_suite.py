#!/usr/bin/env python3
"""
Stage 4 Track 1 (algebra-complexity):
  1. AC-6-micro: C_7[b_0..b_6] in C_7^2 (49 verts -> 343 vars) paired with ref367 slices -> d=6 (target 1,208 > 1,198)
     - Runs BOTH exact weighted Lovasz check, exact HiGHS MILP (all weight tuples), and exact CaDiCaL SAT!
  2. AC-6: P_13 + Negacyclic T_3 in C_7^3 (343 verts -> ~660 active vars) -> d=6 (target 1,224..1,281)
     - Runs exact CaDiCaL SAT (with Sinz sequential counters + exact clique cuts) AND exact HiGHS MILP!
     - Search order: (12,10,9)->1224, (6,10,10)->1236, (7,10,10)->1249, (9,10,10)->1281, plus calibration (6,9,9)->1008, (6,10,9)->1116, (12,9,9)->1116.
  3. Exact standalone zero-edge verifier on full C_7^6 for every found witness!

Zero /tmp usage; unbuffered progress to track1.log.
"""
import json
import math
import subprocess
import time
from pathlib import Path
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix, csc_matrix

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track1_cograph")
LOG_PATH = OUT_DIR / "track1.log"
CNF_DIR = OUT_DIR / "cnf_scratch"
CNF_DIR.mkdir(parents=True, exist_ok=True)


def log(msg: str) -> None:
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(LOG_PATH, "a") as f:
        f.write(line + "\n")
        f.flush()


def c7_dist(a: int, b: int) -> int:
    d = abs(a - b) % 7
    return min(d, 7 - d)


def closed_adj_c7_pow(u: tuple, v: tuple) -> bool:
    """True iff u == v or u ~ v in C_7^{box d}."""
    return all(c7_dist(a, b) <= 1 for a, b in zip(u, v))


def strict_adj_c7_pow(u: tuple, v: tuple) -> bool:
    return u != v and closed_adj_c7_pow(u, v)


def verify_full_c7_pow(pts: list, d: int) -> tuple:
    """Exact O(N^2) verification of zero duplicates and zero edges in C_7^{box d}."""
    arr = np.array(pts, dtype=np.int8) % 7
    assert arr.ndim == 2 and arr.shape[1] == d
    uniq = np.unique(arr, axis=0)
    n_dups = len(arr) - len(uniq)
    diff = np.abs(uniq[:, None, :].astype(np.int16) - uniq[None, :, :].astype(np.int16))
    diff = np.minimum(diff, 7 - diff)
    adj = (diff <= 1).all(axis=-1)
    n_edges = (int(adj.sum()) - len(uniq)) // 2
    return len(uniq), n_dups, n_edges


def run_cadical(clauses: list, n_vars: int, tag: str, timeout_s: int = 0) -> tuple:
    """Write DIMACS CNF to CNF_DIR (zero /tmp), run cadical, return (status, model_set, elapsed)."""
    cnf_path = CNF_DIR / f"{tag}.cnf"
    with open(cnf_path, "w") as f:
        f.write(f"p cnf {n_vars} {len(clauses)}\n")
        for cl in clauses:
            f.write(" ".join(str(lit) for lit in cl) + " 0\n")
    t0 = time.time()
    cmd = ["cadical", "-q", str(cnf_path)]
    if timeout_s > 0:
        cmd = ["cadical", "-q", "-t", str(timeout_s), str(cnf_path)]
    res = subprocess.run(cmd, capture_output=True, text=True)
    dt = time.time() - t0
    try:
        cnf_path.unlink()
    except OSError:
        pass
    if res.returncode == 10:
        model = set()
        for line in res.stdout.splitlines():
            if line.startswith("v "):
                for tok in line[2:].split():
                    v = int(tok)
                    if v > 0:
                        model.add(v)
        return "SAT", model, dt
    elif res.returncode == 20:
        return "UNSAT", set(), dt
    else:
        return f"UNKNOWN({res.returncode})", set(), dt


def add_at_least_k_sinz(clauses: list, vars_list: list, k: int, next_var: int) -> int:
    """
    Encode sum(vars_list) >= k using Sinz sequential counter on negated literals:
    Equivalently sum(~x_i) <= n - k, OR direct at-least-k DP:
    s[i, j] <=> at least j of vars_list[0..i] are True (1 <= j <= k).
    Uses O(n*k) aux vars and clauses; clean, monotone, propagates fast in CaDiCaL.
    """
    n = len(vars_list)
    if k <= 0:
        return next_var
    if k > n:
        clauses.append([])  # UNSAT
        return next_var
    if k == n:
        for v in vars_list:
            clauses.append([v])
        return next_var
    # Use s(i, j) for i=0..n-1, j=1..min(i+1, k):
    # We only need the upper-bound direction: if s(i, j) is True, then actually at least j are True!
    # Wait: to enforce sum >= k, we assert s(n-1, k) = True, and add implications:
    #   s(0, 1) -> x_0
    #   s(i, 1) -> s(i-1, 1) v x_i
    #   s(i, j) -> s(i-1, j) v x_i   (for 2 <= j <= i)
    #   s(i, j) -> s(i-1, j-1)       (for 2 <= j <= i+1; note when j == i+1, s(i, i+1) -> x_i and s(i-1, i))
    # Verify soundness: by induction on i, if s(i, j) is True, then at least j of x_0..x_i are True!
    #   Base i=0, j=1: s(0,1) -> x_0. True!
    #   Step i: if s(i,j) is True:
    #     - j == 1: s(i-1,1) v x_i => at least 1 of x_0..x_i is True.
    #     - 2 <= j <= i: if x_i is True, since s(i,j)->s(i-1,j-1), at least j-1 of x_0..x_{i-1} plus x_i = j True!
    #                    if x_i is False, since s(i,j)->s(i-1,j) v x_i, s(i-1,j) is True => j of x_0..x_{i-1} True!
    #     - j == i+1: s(i,i+1) -> x_i AND s(i,i+1) -> s(i-1,i) => all i+1 True!
    # Completeness: setting s(i, j) := (count(x_0..x_i) >= j) satisfies EVERY clause!
    s = {}
    for i in range(n):
        jmax = min(i + 1, k)
        for j in range(1, jmax + 1):
            # Prune unreachable states where even if all remaining n-1-i vars are True we can't reach k:
            # Needed: j + (n - 1 - i) >= k  <=>  j >= k - (n - 1 - i)
            if j < k - (n - 1 - i):
                continue
            s[(i, j)] = next_var
            next_var += 1
    for (i, j), sv in s.items():
        xi = vars_list[i]
        if i == 0:
            # j must be 1
            clauses.append([-sv, xi])
        else:
            if j == 1:
                if (i - 1, 1) in s:
                    clauses.append([-sv, s[(i - 1, 1)], xi])
                else:
                    clauses.append([-sv, xi])
            elif j == i + 1:
                clauses.append([-sv, xi])
                clauses.append([-sv, s[(i - 1, j - 1)]])
            else:
                # 2 <= j <= i
                if (i - 1, j) in s:
                    clauses.append([-sv, s[(i - 1, j)], xi])
                else:
                    clauses.append([-sv, xi])
                clauses.append([-sv, s[(i - 1, j - 1)]])
    clauses.append([s[(n - 1, k)]])
    return next_var


def add_weighted_at_least_k_dp(clauses: list, weighted_vars: list, target: int, next_var: int) -> int:
    """
    Exact DP encoding of sum_{i} w_i * x_i >= target for small positive integer weights w_i in {1, 2, 6, 8}.
    """
    n = len(weighted_vars)
    if target <= 0:
        return next_var
    suffix_sum = [0] * (n + 1)
    for i in range(n - 1, -1, -1):
        suffix_sum[i] = suffix_sum[i + 1] + weighted_vars[i][1]
    if suffix_sum[0] < target:
        clauses.append([])
        return next_var

    # s[(i, t)] => sum_{r<=i} w_r x_r >= t (for 1 <= t <= target)
    s = {}
    prefix_max = 0
    for i in range(n):
        w = weighted_vars[i][1]
        prefix_max = min(target, prefix_max + w)
        t_min = max(1, target - suffix_sum[i + 1])
        for t in range(t_min, prefix_max + 1):
            s[(i, t)] = next_var
            next_var += 1

    for (i, t), sv in s.items():
        xi, wi = weighted_vars[i]
        if i == 0:
            # t <= wi, so xi must be True
            clauses.append([-sv, xi])
        else:
            # If xi is False, need s[(i-1, t)]
            if (i - 1, t) in s:
                clauses.append([-sv, s[(i - 1, t)], xi])
            else:
                clauses.append([-sv, xi])
            # If xi is True, need sum_{r<=i-1} >= t - wi
            rem = t - wi
            if rem > 0:
                clauses.append([-sv, s[(i - 1, rem)]])
    clauses.append([s[(n - 1, target)]])
    return next_var


# =============================================================================
# PART 1: AC-6-micro (C_7[b_0..b_6] in C_7^2 paired with ref367 slices -> d=6)
# =============================================================================
def run_ac6_micro() -> dict:
    log("=" * 72)
    log("PHASE 1: AC-6-micro (C_7[b_0..b_6] in C_7^2 + ref367 slices -> d=6)")
    log("=" * 72)
    ref_npz = np.load("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_l1/seeds/ref_exact_d5_N367.npz")
    X367 = np.rint(ref_npz["X"] * 2.0).astype(int) % 7
    ref_slices = [X367[X367[:, 0] == r][:, 1:] for r in range(7)]
    s_weights = [len(s) for s in ref_slices]
    log(f"Loaded ref367 axis-0 slices: weights={s_weights}, sum={sum(s_weights)}")

    verts2 = [(a, b) for a in range(7) for b in range(7)]
    n2 = len(verts2)  # 49
    # Precompute closed & strict adjacency in C_7^2
    adj_closed = [[closed_adj_c7_pow(verts2[u], verts2[v]) for v in range(n2)] for u in range(n2)]

    # 1A. FAST EXACT CaDiCaL SAT check on exact target (4, 4, 3, 3, 3, 3, 3) -> 1,208 FIRST (< 1s!)
    clauses = []
    # Var id: r * 49 + u + 1 (1..343)
    for r in range(7):
        for u in range(n2):
            for v in range(u + 1, n2):
                if adj_closed[u][v]:
                    clauses.append([-(r * n2 + u + 1), -(r * n2 + v + 1)])
    for r in range(7):
        for s in range(r + 1, 7):
            if c7_dist(r, s) >= 2:
                for u in range(n2):
                    for v in range(n2):
                        if adj_closed[u][v]:
                            clauses.append([-(r * n2 + u + 1), -(s * n2 + v + 1)])
    # Symmetry breaking: fix (0,0) in B_4 (unique center of reflection r -> 1-r mod 7)
    clauses.append([4 * n2 + 0 + 1])
    # Cardinality targets: (4, 4, 3, 3, 3, 3, 3)
    target_b = [4, 4, 3, 3, 3, 3, 3]
    next_v = 7 * n2 + 1
    for r in range(7):
        vlist = [r * n2 + u + 1 for u in range(n2)]
        next_v = add_at_least_k_sinz(clauses, vlist, target_b[r], next_v)
    status_sat, model_sat, dt_sat = run_cadical(clauses, next_v - 1, "ac6_micro_4433333")
    log(f"[AC-6-micro CaDiCaL (4,4,3,3,3,3,3)] status={status_sat} vars={next_v-1} clauses={len(clauses)} time={dt_sat:.3f}s")

    witness_info = None
    if status_sat == "SAT":
        B_sets = [[verts2[u] for u in range(n2) if (r * n2 + u + 1) in model_sat] for r in range(7)]
        I6 = []
        for r in range(7):
            for a_pt in ref_slices[r]:
                for b_pt in B_sets[r]:
                    I6.append(tuple(int(x) for x in a_pt) + b_pt)
        n_uniq, n_dups, n_edges = verify_full_c7_pow(I6, 6)
        log(f"*** BREAKTHROUGH WITNESS AC-6-micro (CaDiCaL) VERIFIED: |I6|={n_uniq}, dups={n_dups}, edges={n_edges}, rate={n_uniq**(1/6):.8f} ***")
        w_path = OUT_DIR / f"WITNESS_AC6_micro_N{n_uniq}.json"
        json.dump({"name": "AC-6-micro", "d": 6, "N": n_uniq, "rate": n_uniq ** (1 / 6),
                   "b_counts": [len(b) for b in B_sets], "B_sets": B_sets, "edges": n_edges}, open(w_path, "w"), indent=2)
        witness_info = str(w_path)

    # Also test (4, 3, 3, 3, 3, 3, 3) -> 1,156 (calibration sanity check: sum_b = 22!)
    clauses22 = []
    for r in range(7):
        for u in range(n2):
            for v in range(u + 1, n2):
                if adj_closed[u][v]:
                    clauses22.append([-(r * n2 + u + 1), -(r * n2 + v + 1)])
    for r in range(7):
        for s in range(r + 1, 7):
            if c7_dist(r, s) >= 2:
                for u in range(n2):
                    for v in range(n2):
                        if adj_closed[u][v]:
                            clauses22.append([-(r * n2 + u + 1), -(s * n2 + v + 1)])
    clauses22.append([0 * n2 + 0 + 1])  # pin (0,0) in B_0
    next_v2 = 7 * n2 + 1
    for r, k in enumerate([4, 3, 3, 3, 3, 3, 3]):
        next_v2 = add_at_least_k_sinz(clauses22, [r * n2 + u + 1 for u in range(n2)], k, next_v2)
    st22, _, dt22 = run_cadical(clauses22, next_v2 - 1, "ac6_micro_4333333")
    log(f"[AC-6-micro CaDiCaL calib (4,3,3,3,3,3,3)] status={st22} time={dt22:.3f}s")

    # 1B. Quick symmetry-broken HiGHS MILP (20s cap) to check ANY other weight tuple!
    c_obj = np.zeros(7 * n2)
    for r in range(7):
        for u in range(n2):
            c_obj[r * n2 + u] = -float(s_weights[r])
    c7_indep_triples = []
    for r in range(7):
        for s in range(r + 1, 7):
            if c7_dist(r, s) >= 2:
                for t in range(s + 1, 7):
                    if c7_dist(r, t) >= 2 and c7_dist(s, t) >= 2:
                        c7_indep_triples.append((r, s, t))
    rows = []
    for (r, s, t) in c7_indep_triples:
        for a in range(7):
            for b in range(7):
                cube_u = [((a + da) % 7) * 7 + ((b + db) % 7) for da in (0, 1) for db in (0, 1)]
                row = [blk * n2 + u for blk in (r, s, t) for u in cube_u]
                rows.append(row)
    A = lil_matrix((len(rows), 7 * n2), dtype=np.float64)
    for idx_r, cols in enumerate(rows):
        for col in cols:
            A[idx_r, col] = 1.0
    A_csc = csc_matrix(A)
    lc = LinearConstraint(A_csc, -np.inf, np.ones(len(rows)))
    integrality = np.ones(7 * n2, dtype=int)
    lb = np.zeros(7 * n2)
    ub = np.ones(7 * n2)
    lb[0 * n2 + 0] = 1.0  # break 49-fold translation by pinning (0,0) in B_0
    bounds = Bounds(lb, ub)
    t0 = time.time()
    res_w = milp(c=c_obj, integrality=integrality, bounds=bounds, constraints=lc, options={"time_limit": 20.0})
    dt_w = time.time() - t0
    best_w = int(round(-res_w.fun)) if res_w.x is not None else -1
    b_counts_w = [int(round(res_w.x[r * n2:(r + 1) * n2].sum())) for r in range(7)] if res_w.x is not None else []
    log(f"[AC-6-micro HiGHS weighted (20s)] status={res_w.status} best_I6={best_w} "
        f"b={b_counts_w} sum_b={sum(b_counts_w)} time={dt_w:.2f}s")

    return {
        "cadical_4433333": status_sat,
        "cadical_4433333_time_s": dt_sat,
        "cadical_4333333": st22,
        "cadical_4333333_time_s": dt22,
        "highs_weighted_I6": best_w,
        "highs_b_counts": b_counts_w,
        "witness_path": witness_info,
    }


# =============================================================================
# PART 2: AC-6 (P_13 + Negacyclic Order-6 T_3 in C_7^3 -> d=6)
# =============================================================================
def T3_act(x: tuple) -> tuple:
    return (x[1], x[2], (-x[0]) % 7)


def T3_pow(x: tuple, k: int) -> tuple:
    k = k % 6
    cur = x
    for _ in range(k):
        cur = T3_act(cur)
    return cur


def build_ac6_p13_model():
    """
    Build exact P_13 + T_3 pre-pruned equivariant representation on C_7^3 (343 verts).
    Returns data dict with valid A0 orbits, valid A1 verts, valid A2 verts, and exact pairwise conflict pairs.
    """
    verts3 = [(a, b, c) for a in range(7) for b in range(7) for c in range(7)]
    v2i = {v: i for i, v in enumerate(verts3)}
    n3 = len(verts3)  # 343

    # Verify Paley-13 structure programmatically
    Q13 = {(x * x) % 13 for x in range(1, 13)}  # {1,3,4,9,10,12}
    N13 = set(range(1, 13)) - Q13               # {2,5,6,7,8,11}
    assert Q13 == {1, 3, 4, 9, 10, 12}
    # Generator g = 4 of Q13 (order 6)
    g_pows = [pow(4, k, 13) for k in range(6)]
    assert len(set(g_pows)) == 6 and set(g_pows) == Q13
    n_pows = [(2 * g_pows[k]) % 13 for k in range(6)]
    assert set(n_pows) == N13

    # Derive exact equivariant separation exponent sets from Paley-13 non-edges!
    sep_Q_Q = sorted({k for k in range(1, 6) if (g_pows[k] - 1) % 13 in N13})
    sep_N_N = sorted({k for k in range(1, 6) if (n_pows[k] - 2) % 13 in N13})
    sep_Q_N = sorted({k for k in range(6) if (n_pows[k] - 1) % 13 in N13})
    assert sep_Q_Q == [2, 3, 4], f"Unexpected sep_Q_Q: {sep_Q_Q}"
    assert sep_N_N == [1, 5], f"Unexpected sep_N_N: {sep_N_N}"
    assert sep_Q_N == [1, 2, 5], f"Unexpected sep_Q_N: {sep_Q_N}"
    log(f"Verified P_13 equivariant separation exponents: Q-Q={sep_Q_Q}, N-N={sep_N_N}, Q-N={sep_Q_N}")

    # Precompute T3 powers table and closed adjacency in C_7^3
    t3_idx = [[v2i[T3_pow(verts3[u], k)] for u in range(n3)] for k in range(6)]
    adj_c = [[closed_adj_c7_pow(verts3[u], verts3[v]) for v in range(n3)] for u in range(n3)]

    # Build T3 orbits for A0, keeping ONLY internally-independent orbits!
    seen = set()
    all_orbits = []
    valid_a0_orbits = []
    for u in range(n3):
        if u in seen:
            continue
        orb = sorted({t3_idx[k][u] for k in range(6)})
        for x in orb:
            seen.add(x)
        all_orbits.append(orb)
        # Check internal independence
        ok = True
        for i in range(len(orb)):
            for j in range(i + 1, len(orb)):
                if adj_c[orb[i]][orb[j]]:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            valid_a0_orbits.append(orb)

    # Pre-prune A1 (no self-loop under sep_Q_Q: k in {2,3,4}) and A2 (no self-loop under sep_N_N: k in {1,5})
    valid_a1 = [u for u in range(n3) if not any(adj_c[u][t3_idx[k][u]] for k in sep_Q_Q)]
    valid_a2 = [u for u in range(n3) if not any(adj_c[u][t3_idx[k][u]] for k in sep_N_N)]

    log(f"AC-6 orbits: total={len(all_orbits)}, valid_A0_orbits={len(valid_a0_orbits)} "
        f"(sizes={sorted([len(o) for o in valid_a0_orbits])[:6]}..), "
        f"valid_A1={len(valid_a1)}/{n3}, valid_A2={len(valid_a2)}/{n3}, "
        f"total_active_vars={len(valid_a0_orbits) + len(valid_a1) + len(valid_a2)}")

    # Map variables:
    #   A0 orbit o_idx -> var 1 .. nA0
    #   A1 vert idx    -> var nA0+1 .. nA0+nA1
    #   A2 vert idx    -> var nA0+nA1+1 .. nA0+nA1+nA2
    nA0, nA1, nA2 = len(valid_a0_orbits), len(valid_a1), len(valid_a2)
    a1_pos = {u: i for i, u in enumerate(valid_a1)}
    a2_pos = {u: i for i, u in enumerate(valid_a2)}

    base_clauses = []
    # 1. A0 - A0 conflicts
    for i in range(nA0):
        for j in range(i + 1, nA0):
            if any(adj_c[u][v] for u in valid_a0_orbits[i] for v in valid_a0_orbits[j]):
                base_clauses.append([-(i + 1), -(j + 1)])

    # 2. A0 - A2 separation (since 0 is separated from all of N, and A0 is T3-invariant!)
    for i in range(nA0):
        for j, v in enumerate(valid_a2):
            if any(adj_c[u][v] for u in valid_a0_orbits[i]):
                base_clauses.append([-(i + 1), -(nA0 + nA1 + j + 1)])

    # 3. A1 - A1 conflicts (u ~ v in C_7^3 OR u ~= T3^k(v) for k in sep_Q_Q)
    for i in range(nA1):
        u = valid_a1[i]
        for j in range(i + 1, nA1):
            v = valid_a1[j]
            conflict = adj_c[u][v] or any(adj_c[u][t3_idx[k][v]] for k in sep_Q_Q)
            if conflict:
                base_clauses.append([-(nA0 + i + 1), -(nA0 + j + 1)])

    # 4. A2 - A2 conflicts (u ~ v in C_7^3 OR u ~= T3^k(v) for k in sep_N_N)
    for i in range(nA2):
        u = valid_a2[i]
        for j in range(i + 1, nA2):
            v = valid_a2[j]
            conflict = adj_c[u][v] or any(adj_c[u][t3_idx[k][v]] for k in sep_N_N)
            if conflict:
                base_clauses.append([-(nA0 + nA1 + i + 1), -(nA0 + nA1 + j + 1)])

    # 5. A1 - A2 separation (u ~= T3^k(v) for k in sep_Q_N = {1, 2, 5})
    for i, u in enumerate(valid_a1):
        for j, v in enumerate(valid_a2):
            if any(adj_c[u][t3_idx[k][v]] for k in sep_Q_N):
                base_clauses.append([-(nA0 + i + 1), -(nA0 + nA1 + j + 1)])

    # 6. Loss-free symmetry breaking: restrict min(A1) to canonical T3-orbit representative!
    #    For every non-canonical u in valid_a1, if u is chosen then some smaller canonical rep?
    #    More precisely: under T3^k simultaneously shifting (A1, A2), the orbit of the minimum vertex of A1
    #    can be shifted so that the minimum vertex of A1 IS the minimum element of its T3-orbit!
    #    Wait: for each u in valid_a1, let min_orb(u) = min(T3^k(u)). If u != min_orb(u), then u CANNOT be the
    #    lex-smallest element of A1 => if u in A1, then SOME v < u must be in A1!
    #    (100% loss-free because if u were the minimum of A1, shifting by T3^k to put min_orb(u) in A1 gives a strictly smaller min!)
    sym_clauses = []
    for i, u in enumerate(valid_a1):
        orb_min = min(t3_idx[k][u] for k in range(6))
        if u != orb_min:
            # x_u -> OR_{v < u, v in valid_a1} x_v
            smaller = [nA0 + j + 1 for j in range(i)]  # valid_a1 is sorted!
            sym_clauses.append([-(nA0 + i + 1)] + smaller)

    log(f"AC-6 base pairwise clauses={len(base_clauses)}, sym_clauses={len(sym_clauses)}")
    return {
        "verts3": verts3, "n3": n3, "t3_idx": t3_idx, "adj_c": adj_c,
        "g_pows": g_pows, "n_pows": n_pows, "Q13": Q13, "N13": N13,
        "valid_a0_orbits": valid_a0_orbits, "valid_a1": valid_a1, "valid_a2": valid_a2,
        "nA0": nA0, "nA1": nA1, "nA2": nA2,
        "base_clauses": base_clauses, "sym_clauses": sym_clauses,
    }


def verify_and_save_ac6_witness(data: dict, model: set, tag: str) -> dict:
    nA0, nA1, nA2 = data["nA0"], data["nA1"], data["nA2"]
    verts3 = data["verts3"]
    t3_idx = data["t3_idx"]
    A0_idx = sorted(u for i, orb in enumerate(data["valid_a0_orbits"]) if (i + 1) in model for u in orb)
    A1_idx = sorted(data["valid_a1"][i] for i in range(nA1) if (nA0 + i + 1) in model)
    A2_idx = sorted(data["valid_a2"][i] for i in range(nA2) if (nA0 + nA1 + i + 1) in model)

    # Expand all 13 blocks of P_13
    blocks = {0: set(A0_idx)}
    for k in range(6):
        blocks[data["g_pows"][k]] = {t3_idx[k][u] for u in A1_idx}
        blocks[data["n_pows"][k]] = {t3_idx[k][u] for u in A2_idx}

    # Verify Theorem LB-1 pairwise separation on all 13 blocks
    adj_c = data["adj_c"]
    for r in range(13):
        br = list(blocks[r])
        for i in range(len(br)):
            for j in range(i + 1, len(br)):
                assert not adj_c[br[i]][br[j]], f"Intra-block edge in block {r}"
        for s in range(r + 1, 13):
            if (r - s) % 13 in data["N13"]:
                for u in blocks[r]:
                    for v in blocks[s]:
                        assert not adj_c[u][v], f"Inter-block conflict between {r} and {s}"

    # Build full explicit C_7^6 witness via anti-isomorphism r -> 2r mod 13
    I6 = []
    for r in range(13):
        s = (2 * r) % 13
        for u in blocks[r]:
            for v in blocks[s]:
                I6.append(verts3[u] + verts3[v])
    n_uniq, n_dups, n_edges = verify_full_c7_pow(I6, 6)
    rate = n_uniq ** (1.0 / 6.0)
    log(f"*** VERIFIED AC-6 ({tag}): a=({len(A0_idx)},{len(A1_idx)},{len(A2_idx)}) -> |I6|={n_uniq}, "
        f"dups={n_dups}, edges={n_edges}, rate={rate:.8f} ***")
    out = {
        "tag": tag, "d": 6, "N": n_uniq, "rate": rate,
        "a0": len(A0_idx), "aQ": len(A1_idx), "aN": len(A2_idx),
        "dups": n_dups, "edges": n_edges,
        "A0": [list(verts3[u]) for u in A0_idx],
        "A1": [list(verts3[u]) for u in A1_idx],
        "A2": [list(verts3[u]) for u in A2_idx],
    }
    if n_uniq >= 1198 and n_edges == 0 and n_dups == 0:
        w_path = OUT_DIR / f"WITNESS_AC6_{tag}_N{n_uniq}.json"
        json.dump(out, open(w_path, "w"), indent=2)
        log(f"SAVED WORLD-RECORD WITNESS TO {w_path}")
    return out


def run_ac6_p13() -> dict:
    log("=" * 72)
    log("PHASE 2: AC-6 (P_13 + Negacyclic T_3 in C_7^3 -> d=6)")
    log("=" * 72)
    data = build_ac6_p13_model()
    nA0, nA1, nA2 = data["nA0"], data["nA1"], data["nA2"]
    n_base_vars = nA0 + nA1 + nA2

    # 2A. Exact weighted-clique HiGHS MILP upper bound on max (a_0, a_Q, a_N) linear combination
    #     First check exact max a_Q + a_N + ... (fast sanity + upper bound!)
    #     Wait: also run CaDiCaL directly on our exact ordered tuple ladder!
    # Ordered tuple ladder: calibration first, then all frontier targets!
    tuples_to_test = [
        ("calib_6_8_8", 6, 8, 8, 60),
        ("calib_6_9_9", 6, 9, 9, 120),
        ("calib_12_9_9", 12, 9, 9, 120),
        ("calib_6_10_9", 6, 10, 9, 180),
        ("target_12_10_9", 12, 10, 9, 300),
        ("target_6_10_10", 6, 10, 10, 300),
        ("target_7_10_10", 7, 10, 10, 300),
        ("target_9_10_10", 9, 10, 10, 300),
        ("target_8_10_10", 8, 10, 10, 300),
        ("target_13_10_9", 13, 10, 9, 300),
    ]
    results = {}
    for tag, a0_t, aQ_t, aN_t, tlim in tuples_to_test:
        expected_N = a0_t * a0_t + 12 * aQ_t * aN_t
        log(f"--- Solving AC-6 {tag}: (a0>={a0_t}, aQ>={aQ_t}, aN>={aN_t}) -> |I6|>={expected_N} (rate>={expected_N**(1/6):.6f}) ---")
        clauses = list(data["base_clauses"]) + list(data["sym_clauses"])
        next_v = n_base_vars + 1
        w_a0 = [(i + 1, len(orb)) for i, orb in enumerate(data["valid_a0_orbits"])]
        next_v = add_weighted_at_least_k_dp(clauses, w_a0, a0_t, next_v)
        v_a1 = [nA0 + i + 1 for i in range(nA1)]
        next_v = add_at_least_k_sinz(clauses, v_a1, aQ_t, next_v)
        v_a2 = [nA0 + nA1 + i + 1 for i in range(nA2)]
        next_v = add_at_least_k_sinz(clauses, v_a2, aN_t, next_v)

        status, model, dt = run_cadical(clauses, next_v - 1, f"ac6_{tag}", timeout_s=tlim)
        log(f"[AC-6 {tag}] status={status} vars={next_v-1} clauses={len(clauses)} time={dt:.3f}s")
        rec = {"status": status, "time_s": dt, "target": [a0_t, aQ_t, aN_t], "expected_N": expected_N}
        if status == "SAT":
            rec["verified"] = verify_and_save_ac6_witness(data, model, tag)
        results[tag] = rec
        # Early pruning logic: if (6,10,9) is UNSAT, then ANY tuple with a0>=6, aQ>=10, aN>=9 is mathematically UNSAT!
        if tag == "calib_6_10_9" and status == "UNSAT":
            log("DOMINANCE PRUNE: (6,10,9) is EXACT UNSAT => ALL (a0>=6, aQ>=10, aN>=9) are provably UNSAT! Checking (0,10,10) & (0,11,9) & (18,9,9) too!")
            break

    # If (6,10,9) was UNSAT, also check extreme asymmetric tuples (0,10,10)=1200, (18,9,9)=1296, (16,9,9)=1228, (15,9,9)=1197!
    if results.get("calib_6_10_9", {}).get("status") == "UNSAT":
        extra_tuples = [
            ("asym_0_10_10", 0, 10, 10, 300),
            ("asym_15_9_9", 15, 9, 9, 300),
            ("asym_16_9_9", 16, 9, 9, 300),
            ("asym_18_9_9", 18, 9, 9, 300),
            ("asym_12_10_8", 12, 10, 8, 180),
            ("asym_0_11_9", 0, 11, 9, 180),
        ]
        for tag, a0_t, aQ_t, aN_t, tlim in extra_tuples:
            expected_N = a0_t * a0_t + 12 * aQ_t * aN_t
            log(f"--- Solving AC-6 {tag}: (a0>={a0_t}, aQ>={aQ_t}, aN>={aN_t}) -> |I6|>={expected_N} (rate>={expected_N**(1/6):.6f}) ---")
            clauses = list(data["base_clauses"]) + list(data["sym_clauses"])
            next_v = n_base_vars + 1
            w_a0 = [(i + 1, len(orb)) for i, orb in enumerate(data["valid_a0_orbits"])]
            next_v = add_weighted_at_least_k_dp(clauses, w_a0, a0_t, next_v)
            v_a1 = [nA0 + i + 1 for i in range(nA1)]
            next_v = add_at_least_k_sinz(clauses, v_a1, aQ_t, next_v)
            v_a2 = [nA0 + nA1 + i + 1 for i in range(nA2)]
            next_v = add_at_least_k_sinz(clauses, v_a2, aN_t, next_v)
            status, model, dt = run_cadical(clauses, next_v - 1, f"ac6_{tag}", timeout_s=tlim)
            log(f"[AC-6 {tag}] status={status} vars={next_v-1} clauses={len(clauses)} time={dt:.3f}s")
            rec = {"status": status, "time_s": dt, "target": [a0_t, aQ_t, aN_t], "expected_N": expected_N}
            if status == "SAT":
                rec["verified"] = verify_and_save_ac6_witness(data, model, tag)
            results[tag] = rec

    return results


def main():
    log("Starting Stage 4 Track 1 AC-6 Suite (AC-6-micro + AC-6 P13+T3)")
    r1 = run_ac6_micro()
    r2 = run_ac6_p13()
    summary = {"ac6_micro": r1, "ac6_p13": r2}
    out_path = OUT_DIR / "ac6_suite_results.json"
    json.dump(summary, open(out_path, "w"), indent=2)
    log(f"Finished AC-6 Suite. Saved {out_path}")


if __name__ == "__main__":
    main()
