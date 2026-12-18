#!/usr/bin/env python3
"""
Cycle 9 Minute-1 High-Leverage Asymptotic Gate:
  1. Exact HiGHS LP + HiGHS MILP + Warm-Started CP-SAT on G_15^{\boxtimes 3} (3,375 verts,
     non-isolated 14^3 = 2,744 binary vars, 24^3 = 13,824 exact maximal-clique cuts!):
       - Baseline baseR5 H_7^{\boxtimes 3} = 49,496,015 (C21, r15 = 3.25815206)
       - Asymptotic World-Record Gate: >= 49,653,025 (3.258840066218353^15 = 49,653,024.71!)
  2. Exact HiGHS LP + HiGHS MILP + Warm-Started CP-SAT on G_44^{\boxtimes 2} (H_7 + top 8 deg_B==1
     O-verts, theta_w = 368.241714 -> 3.260068, 43^2 = 1,849 non-iso binary vars, 65^2 = 4,225 clique cuts):
       - Asymptotic World-Record Gate: >= 135,093 (3.258840066218353^10 = 135,092.26!)
  3. Also check G_{100}^{\boxtimes 2} (H_7 + ALL 50 deg_B==1 O-verts?! Check clique count & LP UB!).
"""
import json, math, os, sys, time
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix, csc_matrix
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
from strike_c1_15d_s3b_scan import parse_tandon_baseR5

PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"
CERT_REC = 3.258840066218353
GATE_10D = int(math.ceil(CERT_REC ** 10))  # 135,093
GATE_15D = int(math.ceil(CERT_REC ** 15))  # 49,653,025
N5 = 7 ** 5
POW7 = np.array([2401, 343, 49, 7, 1], dtype=np.int64)
ALL_C = np.empty((N5, 5), dtype=np.int64)
_rem = np.arange(N5, dtype=np.int64)
for _c in range(5):
    ALL_C[:, _c] = _rem // POW7[_c]
    _rem %= POW7[_c]

def to_ids(a): return (np.asarray(a, dtype=np.int64) @ POW7).astype(np.int32)
def cnb(ids):
    m = np.zeros(N5, dtype=bool)
    if len(ids): m[list(ids)] = True
    g = m.reshape(7,7,7,7,7)
    for ax in range(5): g = g | np.roll(g, 1, axis=ax) | np.roll(g, -1, axis=ax)
    return g.reshape(-1)

def build_atom_adj(atoms):
    m = len(atoms)
    w = [len(vs) for _, vs in atoms]
    nbs = [cnb(vs) for _, vs in atoms]
    adj = np.zeros((m, m), dtype=bool)
    for i in range(m):
        for j in range(i+1, m):
            if any(nbs[j][v] for v in atoms[i][1]):
                adj[i, j] = adj[j, i] = True
    return w, adj

def max_cliques(adj_m):
    n = adj_m.shape[0]
    clqs = []
    def bk(R, P, X):
        if not P and not X:
            clqs.append(sorted(R)); return
        u = next(iter(P | X))
        nbrs_u = set(int(j) for j in range(n) if adj_m[u, j])
        for v in list(P - nbrs_u):
            nv = set(int(j) for j in range(n) if adj_m[v, j])
            bk(R | {v}, P & nv, X & nv)
            P.remove(v); X.add(v)
    bk(set(), set(range(n)), set())
    return clqs

def solve_power_highs_and_cpsat(name, atoms, power, gate, time_lim_milp=25.0, time_lim_cp=25.0):
    """
    Exact LP + HiGHS MILP + Warm-Started CP-SAT for alpha_w(G^{\boxtimes power})!
    Isolates all isolated vertices first (exact binomial identity for strong product!).
    """
    t0 = time.time()
    w, adj = build_atom_adj(atoms)
    iso_w = sum(w[i] for i in range(len(w)) if not adj[i].any())
    keep = [i for i in range(len(w)) if adj[i].any()]
    wk = [w[i] for i in keep]
    ak = adj[np.ix_(keep, keep)]
    n = len(wk)
    clqs = max_cliques(ak)
    n_vars = n ** power
    n_clqs = len(clqs) ** power

    # Exact a1 (and a2 if power == 3)
    def exact_small(k):
        m = cp_model.CpModel()
        if k == 1:
            x = [m.NewBoolVar(f"x{i}") for i in range(n)]
            for c in clqs: m.Add(sum(x[i] for i in c) <= 1)
            m.Maximize(sum(wk[i]*x[i] for i in range(n)))
        else:
            x = [[m.NewBoolVar(f"x_{i}_{j}") for j in range(n)] for i in range(n)]
            for c1 in clqs:
                for c2 in clqs:
                    m.Add(sum(x[i][j] for i in c1 for j in c2) <= 1)
            m.Maximize(sum(wk[i]*wk[j]*x[i][j] for i in range(n) for j in range(n)))
        s = cp_model.CpSolver(); s.parameters.num_search_workers = 8; s.parameters.max_time_in_seconds = 10.0
        st = s.Solve(m)
        return int(round(s.ObjectiveValue())), s.StatusName(st)

    a1, st1 = exact_small(1)
    if power == 2:
        iso_const = iso_w**2 + 2 * iso_w * a1
    elif power == 3:
        a2, st2 = exact_small(2)
        iso_const = iso_w**3 + 3 * iso_w**2 * a1 + 3 * iso_w * a2
        print(f"  [{name}] a1_ni={a1}({st1}), a2_ni={a2}({st2}) => full a1={iso_w+a1}, a2={iso_w**2+2*iso_w*a1+a2}, iso_const={iso_const:,}", flush=True)
    else:
        raise ValueError(power)

    # Build sparse constraint matrix A (n_clqs x n_vars) and objective c
    print(f"  [{name}] power={power}: n_ni={n}, vars={n_vars:,}, max_cliques={len(clqs)} => {n_clqs:,} clique cuts...", flush=True)
    rows_idx = []
    cols_idx = []
    if power == 2:
        c_vec = np.array([-float(wk[i] * wk[j]) for i in range(n) for j in range(n)], dtype=np.float64)
        r = 0
        for c1 in clqs:
            for c2 in clqs:
                for i in c1:
                    base_i = i * n
                    for j in c2:
                        rows_idx.append(r); cols_idx.append(base_i + j)
                r += 1
    else:
        c_vec = np.array([-float(wk[i] * wk[j] * wk[k]) for i in range(n) for j in range(n) for k in range(n)], dtype=np.float64)
        r = 0
        n2 = n * n
        for c1 in clqs:
            for c2 in clqs:
                for c3 in clqs:
                    for i in c1:
                        bi = i * n2
                        for j in c2:
                            bij = bi + j * n
                            for k in c3:
                                rows_idx.append(r); cols_idx.append(bij + k)
                    r += 1

    data = np.ones(len(rows_idx), dtype=np.float64)
    A = csc_matrix((data, (rows_idx, cols_idx)), shape=(n_clqs, n_vars))
    b_ub = np.ones(n_clqs, dtype=np.float64)

    # Step 1: Exact LP Relaxation Upper Bound in HiGHS!
    # Step 1: Exact Clique-LP upper bound via HiGHS IPM (fast on strong-product cliques!)
    t_lp = time.time()
    lp_sol = linprog(c_vec, A_ub=A, b_ub=b_ub, bounds=(0.0, 1.0), method="highs-ipm", options={"time_limit": 20.0})
    if not lp_sol.success or lp_sol.fun is None:
        lp_sol = linprog(c_vec, A_ub=A, b_ub=b_ub, bounds=(0.0, 1.0), method="highs-ds", options={"time_limit": 20.0})
    lp_ub_full = iso_const + (-float(lp_sol.fun)) if (lp_sol.fun is not None) else float("inf")
    print(f"    -> Exact Clique-LP UB = {lp_ub_full:,.2f} (rate={lp_ub_full**(1.0/(5*power)):.10f}, {time.time()-t_lp:.2f}s, ok={lp_sol.success}) vs Gate={gate:,}", flush=True)

    # Step 2: Exact HiGHS MILP (with time limit)!
    t_m = time.time()
    milp_res = milp(
        c=c_vec,
        integrality=np.ones(n_vars, dtype=np.int8),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(A, -np.inf, b_ub),
        options={"time_limit": time_lim_milp, "mip_rel_gap": 0.0, "presolve": True},
    )
    milp_val = iso_const + int(round(-milp_res.fun)) if milp_res.fun is not None else 0
    mip_ub = None
    if hasattr(milp_res, "mip_dual_bound") and milp_res.mip_dual_bound is not None:
        mip_ub = iso_const + (-float(milp_res.mip_dual_bound))
    print(f"    -> HiGHS MILP: status={milp_res.status} ({milp_res.message}), best={milp_val:,}, dual_UB={mip_ub if mip_ub is None else f'{mip_ub:,.2f}'} ({time.time()-t_m:.2f}s)", flush=True)

    # Step 3: Warm CP-SAT (with all maximal clique cuts + exact edge constraints omitted since max cliques dominate!)
    cp_val = milp_val
    cp_status = "OPTIMAL_BY_HIGHS" if milp_res.status == 0 else "NOT_RUN"
    cp_ub = mip_ub if mip_ub is not None else lp_ub_full
    need_cp = (milp_res.status != 0) and (mip_ub is None or mip_ub >= gate - 0.5)
    if need_cp and time_lim_cp > 0:
        t_c = time.time()
        m = cp_model.CpModel()
        xs = [m.NewBoolVar(f"x{i}") for i in range(n_vars)]
        A_csr = A.tocsr()
        indptr, indices = A_csr.indptr, A_csr.indices
        for r_i in range(n_clqs):
            row_cols = indices[indptr[r_i]:indptr[r_i+1]]
            m.Add(sum(xs[int(c)] for c in row_cols) <= 1)
        w_int = [int(round(-v)) for v in c_vec]
        obj = sum(w_int[i] * xs[i] for i in range(n_vars))
        m.Maximize(obj)
        if milp_res.x is not None:
            for i in range(n_vars):
                m.AddHint(xs[i], int(round(milp_res.x[i])))
        # Also if power == 3 and name == G15_pow3, add exact H7^3=49,496,015 solution hint!
        if power == 3 and name == "G15_pow3":
            ni_atoms = [atoms[i] for i in keep]
            base_map = {idx: nm.split("_")[0] for idx, (nm, _) in enumerate(ni_atoms)}
            b_names = ["BN", "NB", "A", "D", "H", "V"]
            b_adj = np.zeros((6, 6), dtype=bool)
            b_w = np.zeros(6, dtype=np.int64)
            for i, (nm, vs) in enumerate(ni_atoms):
                p = nm.split("_")[0]
                if p in b_names:
                    b_w[b_names.index(p)] += len(vs)
            for i in range(n):
                pi = base_map[i]
                if pi not in b_names: continue
                bi = b_names.index(pi)
                for j in range(n):
                    pj = base_map[j]
                    if pj not in b_names: continue
                    bj = b_names.index(pj)
                    if ak[i, j]: b_adj[bi, bj] = True
            m7 = cp_model.CpModel()
            x7 = [m7.NewBoolVar(f"h{u}") for u in range(216)]
            b_clqs = max_cliques(b_adj)
            for c0 in b_clqs:
                for c1 in b_clqs:
                    for c2 in b_clqs:
                        m7.Add(sum(x7[(u0*6 + u1)*6 + u2] for u0 in c0 for u1 in c1 for u2 in c2) <= 1)
            m7.Maximize(sum(int(b_w[u0]*b_w[u1]*b_w[u2]) * x7[(u0*6+u1)*6+u2] for u0 in range(6) for u1 in range(6) for u2 in range(6)))
            s7 = cp_model.CpSolver(); s7.parameters.max_time_in_seconds = 10.0; s7.parameters.num_search_workers = 8
            st7 = s7.Solve(m7)
            if st7 in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                h7_val = iso_const + int(round(s7.ObjectiveValue()))
                print(f"    -> Exact H7^3 warm-start solved: {h7_val:,} ({s7.StatusName(st7)})", flush=True)
                m.ClearHints()
                for i0 in range(n):
                    p0 = base_map[i0]
                    for i1 in range(n):
                        p1 = base_map[i1]
                        for i2 in range(n):
                            p2 = base_map[i2]
                            v = 0
                            if p0 in b_names and p1 in b_names and p2 in b_names:
                                v = int(s7.Value(x7[(b_names.index(p0)*6 + b_names.index(p1))*6 + b_names.index(p2)]))
                            m.AddHint(xs[(i0*n + i1)*n + i2], v)
        s = cp_model.CpSolver()
        s.parameters.max_time_in_seconds = time_lim_cp
        s.parameters.num_search_workers = 12
        st = s.Solve(m)
        cp_status = s.StatusName(st)
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            cp_val = iso_const + int(round(s.ObjectiveValue()))
            cp_ub = iso_const + float(s.BestObjectiveBound())
        print(f"    -> Warm CP-SAT: status={cp_status}, best={cp_val:,}, UB={cp_ub:,.2f} ({time.time()-t_c:.2f}s)", flush=True)

    best_exact = max(milp_val, cp_val)
    best_ub = min(lp_ub_full, mip_ub if mip_ub is not None else lp_ub_full, cp_ub)
    breaks = best_exact >= gate
    print(f"  ==> [{name}] SUMMARY: best={best_exact:,} (r={best_exact**(1.0/(5*power)):.10f}), UB={best_ub:,.2f} (r_UB={best_ub**(1.0/(5*power)):.10f}) | BREAKS={breaks}\n", flush=True)
    return {
        "name": name, "power": power, "n_atoms_total": len(atoms), "n_noniso": n, "iso_w": iso_w,
        "n_vars": n_vars, "n_cliques_base": len(clqs), "n_clique_cuts": n_clqs,
        "gate": gate, "lp_ub": round(lp_ub_full, 2),
        "highs_status": int(milp_res.status), "highs_best": int(milp_val),
        "highs_ub": None if mip_ub is None else round(mip_ub, 2),
        "cpsat_status": cp_status, "cpsat_best": int(cp_val), "cpsat_ub": round(cp_ub, 2),
        "best_exact": int(best_exact), "best_rate": round(best_exact**(1.0/(5*power)), 10),
        "best_ub": round(best_ub, 2), "best_ub_rate": round(best_ub**(1.0/(5*power)), 10),
        "breaks_record": bool(breaks), "elapsed_sec": round(time.time() - t0, 2),
    }

def main():
    t0 = time.time()
    print("=" * 105, flush=True)
    print(f"CYCLE 9 MINUTE-1 ASYMPTOTIC GATE: G_15^3 (Gate >= {GATE_15D:,}) & G_44^2 (Gate >= {GATE_10D:,})", flush=True)
    print("=" * 105, flush=True)

    res_b = parse_tandon_baseR5()
    B = set(to_ids(res_b["B"]).tolist())
    N = set(to_ids(res_b["N"]).tolist())
    base7 = [
        ("BiN", sorted(B & N)), ("BN", sorted(B - N)), ("NB", sorted(N - B)),
        ("A", sorted(to_ids(res_b["A"]).tolist())), ("D", sorted(to_ids(res_b["D"]).tolist())),
        ("H", sorted(to_ids(res_b["H"]).tolist())), ("V", sorted(to_ids(res_b["V"]).tolist())),
    ]
    H7_set = set().union(*[set(s) for _, s in base7])
    def deg_into(ids):
        g = np.zeros((7,7,7,7,7), dtype=np.int16)
        c = ALL_C[list(ids)]; g[c[:,0],c[:,1],c[:,2],c[:,3],c[:,4]] = 1
        s = g.copy()
        for ax in range(5): s = s + np.roll(s, 1, axis=ax) + np.roll(s, -1, axis=ax)
        return (s - g).reshape(-1)
    dB = deg_into(sorted(B))
    dH7 = deg_into(sorted(H7_set))
    O_dB1 = sorted([v for v in range(N5) if v not in H7_set and dB[v] == 1], key=lambda v: (int(dH7[v]), v))

    def make_refined(adds):
        a_nbs = [cnb([v]) for v in adds]
        ref = [(f"O{i}", [v]) for i, v in enumerate(adds)]
        for nm, vs in base7:
            sub = {}
            for v in vs:
                ms = sum((1 << i) for i, nb in enumerate(a_nbs) if nb[v])
                sub.setdefault(ms, []).append(v)
            for ms, svs in sorted(sub.items()):
                ref.append((f"{nm}_{ms}", svs))
        return ref

    G15 = make_refined(O_dB1[:2])  # T_0 = [12277, 13358], 15 atoms!
    G44 = make_refined(O_dB1[:8])  # top 8 deg_B==1 O-verts, 44 atoms!
    G23 = make_refined(O_dB1[:4])  # top 4 deg_B==1 O-verts, 23 atoms!

    reports = []
    # 1. G_44^2 (fast! 1,849 binary vars!)
    reports.append(solve_power_highs_and_cpsat("G44_pow2", G44, 2, GATE_10D, time_lim_milp=15.0, time_lim_cp=15.0))
    # 2. G_15^3 (MAIN ASYMPTOTIC GATE! 2,744 binary vars, warm-started from exact H7^3=49,496,015!)
    reports.append(solve_power_highs_and_cpsat("G15_pow3", G15, 3, GATE_15D, time_lim_milp=5.0, time_lim_cp=35.0))

    # Also test G_15^3 exact S_3-symmetrized LP upper bound? No, LP UB is already exact!
    out = {"elapsed_sec": round(time.time() - t0, 2), "reports": reports}
    with open(f"{PRIMAL_DIR}/c9_g15_cube_and_g44_sq_out.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved c9_g15_cube_and_g44_sq_out.json in {time.time()-t0:.2f}s.", flush=True)

if __name__ == "__main__":
    main()
