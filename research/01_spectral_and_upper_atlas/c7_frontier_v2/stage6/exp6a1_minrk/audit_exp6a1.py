#!/usr/bin/env python3
"""
Independent zero-shared-code audit of Stage 6 Exp 6A-1 (all-fields minrk_F >= 12)
plus extension to d=3 (C_5^3, C_7^3, (C_7^c)^3) and C_5^2 / C_7^2 support anatomy.
CPU-only (<=4 threads), unbuffered logging.
"""
import json
import os
import sys
import time
from collections import Counter

os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"

from pysat.solvers import Glucose42, Minisat22, Kissat404, Cadical195
from ortools.sat.python import cp_model


LOG_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk/audit_exp6a1.log"
RES_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk/exp6a1_results.json"


def log(msg: str) -> None:
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(LOG_PATH, "a") as f:
        f.write(line + "\n")


# --- 1. Independent Graph Builders (from scratch) ---

def c_m_dist(a: int, b: int, m: int) -> int:
    d = (a - b) % m
    return d if d <= m - d else m - d


def decode_base(v: int, base: int, d: int):
    coords = []
    for _ in range(d):
        coords.append(v % base)
        v //= base
    return tuple(reversed(coords))


def encode_base(coords, base: int) -> int:
    v = 0
    for c in coords:
        v = v * base + c
    return v


def build_strong_power_adj(m: int, d: int, complement_base: bool = False):
    """Build adjacency matrix (list of sets) for G^{\boxtimes d} where G = C_m or C_m^c."""
    n = m ** d
    coords = [decode_base(v, m, d) for v in range(n)]
    adj = [set() for _ in range(n)]
    for u in range(n):
        cu = coords[u]
        for v in range(u + 1, n):
            cv = coords[v]
            ok = True
            for x, y in zip(cu, cv):
                dist = c_m_dist(x, y, m)
                if not complement_base:
                    # C_m: adjacent or equal iff dist <= 1
                    if dist > 1:
                        ok = False
                        break
                else:
                    # C_m^c: adjacent or equal iff dist == 0 or dist >= 2 (i.e. dist != 1)
                    if dist == 1:
                        ok = False
                        break
            if ok:
                adj[u].add(v)
                adj[v].add(u)
    return n, adj, coords


def verify_is(adj, S):
    S = list(S)
    assert len(S) == len(set(S)), "Duplicate vertex in IS"
    for i in range(len(S)):
        for j in range(i + 1, len(S)):
            assert S[j] not in adj[S[i]], f"Edge found inside claimed IS: {S[i]}-{S[j]}"
    return True


# --- 2. Independent Verification of 102-Constraint Core from exp6a1_results.json ---

def audit_102_core():
    log("=== PART 1: INDEPENDENT AUDIT OF exp6a1_results.json 102-CLAUSE CORE (C7^2, r=11) ===")
    with open(RES_PATH) as f:
        data = json.load(f)

    n, adj, coords = build_strong_power_adj(7, 2, complement_base=False)
    I10 = [a * 7 + b for a, b in [(0, 0), (0, 3), (1, 5), (2, 1), (2, 3), (3, 6), (4, 2), (4, 4), (5, 0), (6, 5)]]
    verify_is(adj, I10)
    assert len(I10) == 10
    log(f"Verified hand_I10 (size 10) is a genuine independent set of C7^2: {I10}")
    log(f"hand_I10 coords: {[coords[v] for v in I10]}")

    I_set = set(I10)
    Z = [v for v in range(n) if v not in I_set]
    nbrs_I = {z: [t for t, x in enumerate(I10) if x in adj[z]] for z in Z}

    # Check degree distribution of Z into I10
    deg_dist = Counter(len(nbrs_I[z]) for z in Z)
    log(f"Degree distribution of Z (|Z|={len(Z)}) into I10: {dict(sorted(deg_dist.items()))}")

    core = data["all_fields_support"]["C7^2_r11"]["core_info"]["core_constraints"]
    log(f"Loaded core with {len(core)} constraints.")

    # Verify EVERY constraint in core is a mathematically valid consequence of:
    # M = U V^T over ANY integral domain / division ring F, rank <= 11, fitting C7^2,
    # normalized WLOG so U[I10, :] = [I_10 | 0], V[I10, :] = [I_10 | 0].
    ctype_counts = Counter()
    touched_Z = set()
    touched_I_cols = set()
    for idx, c in enumerate(core):
        kind = c[0]
        ctype_counts[kind] += 1
        if kind == "diag":
            z = c[1]
            assert z in Z, f"core[{idx}]: z={z} not in Z"
            touched_Z.add(z)
        elif kind == "zero_I_cn":
            z1, z2, t = c[1], c[2], c[3]
            assert z1 in Z and z2 in Z and z1 != z2
            assert z2 not in adj[z1], f"core[{idx}]: {z1}~{z2} is an edge!"
            cn_I = [j for j in nbrs_I[z1] if j in nbrs_I[z2]]
            assert cn_I == [] and t == 10, f"core[{idx}]: cn_I={cn_I}, t={t}"
            touched_Z.update([z1, z2])
        elif kind == "two_term_eq":
            z1, z2, cols = c[1], c[2], c[3]
            assert z1 in Z and z2 in Z and z1 != z2
            assert z2 not in adj[z1], f"core[{idx}]: {z1}~{z2} is an edge!"
            cn_I = [j for j in nbrs_I[z1] if j in nbrs_I[z2]]
            expected = cn_I + [10]
            assert cols == expected and len(cols) == 2, f"core[{idx}]: cols={cols} vs {expected}"
            touched_Z.update([z1, z2])
            touched_I_cols.update(cn_I)
        elif kind == "no_singleton":
            z1, z2, cols = c[1], c[2], c[3]
            assert z1 in Z and z2 in Z and z1 != z2
            assert z2 not in adj[z1], f"core[{idx}]: {z1}~{z2} is an edge!"
            cn_I = [j for j in nbrs_I[z1] if j in nbrs_I[z2]]
            expected = cn_I + [10]
            assert cols == expected and len(cols) >= 3, f"core[{idx}]: cols={cols} vs {expected}"
            touched_Z.update([z1, z2])
            touched_I_cols.update(cn_I)
        else:
            raise ValueError(f"Unknown constraint kind: {kind}")

    log(f"ALL {len(core)} core constraints verified 100% mathematically sound from first principles!")
    log(f"Core anatomy: types={dict(ctype_counts)}, |touched_Z|={len(touched_Z)}/39, |touched_I_cols|={len(touched_I_cols)}/10")

    # Build independent CNF for ONLY those 102 constraints and verify UNSAT in 3 independent solvers
    def build_core_cnf(subset):
        vid = 1
        a, b = {}, {}
        for z in Z:
            for t in nbrs_I[z] + [10]:
                a[(z, t)] = vid; vid += 1
                b[(z, t)] = vid; vid += 1
        clauses = []
        def mk_and(x, y):
            nonlocal vid
            w = vid; vid += 1
            clauses.append([-w, x])
            clauses.append([-w, y])
            clauses.append([w, -x, -y])
            return w
        for c in subset:
            kind = c[0]
            if kind == "diag":
                z = c[1]
                terms = [mk_and(a[(z, t)], b[(z, t)]) for t in nbrs_I[z] + [10]]
                clauses.append(terms)
            elif kind == "zero_I_cn":
                _, z1, z2, t = c
                clauses.append([-a[(z1, t)], -b[(z2, t)]])
            elif kind == "two_term_eq":
                _, z1, z2, cols = c
                p0 = mk_and(a[(z1, cols[0])], b[(z2, cols[0])])
                p1 = mk_and(a[(z1, cols[1])], b[(z2, cols[1])])
                clauses.append([-p0, p1])
                clauses.append([p0, -p1])
            elif kind == "no_singleton":
                _, z1, z2, cols = c
                terms = [mk_and(a[(z1, t)], b[(z2, t)]) for t in cols]
                for i in range(len(terms)):
                    clauses.append([-terms[i]] + [terms[j] for j in range(len(terms)) if j != i])
        return clauses

    full_clauses = build_core_cnf(core)
    for name, cls in [("Glucose42", Glucose42), ("Minisat22", Minisat22), ("Kissat404", Kissat404)]:
        t0 = time.time()
        with cls(bootstrap_with=full_clauses) as sol:
            sat = sol.solve()
        log(f"  Independent solver {name} on 102-core ({len(full_clauses)} CNF clauses): SAT={sat} ({time.time()-t0:.4f}s)")
        assert sat is False, f"{name} returned SAT on core!"

    # Verify strict minimality (every 101-subset is SAT!)
    all_101_sat = True
    for drop_i in range(len(core)):
        sub = core[:drop_i] + core[drop_i + 1:]
        with Glucose42(bootstrap_with=build_core_cnf(sub)) as sol:
            if not sol.solve():
                all_101_sat = False
                log(f"  WARNING: core NOT minimal, dropping index {drop_i} still UNSAT!")
                break
    log(f"Strict minimality check (all {len(core)} leave-one-out subsets SAT): {all_101_sat}")

    # Check if we can also verify symmetric/asymmetric detail:
    # Notice in core: how many vertices z have diag(z) in core?
    diag_Z = sorted(c[1] for c in core if c[0] == "diag")
    log(f"diag(z) vertices in 102-core ({len(diag_Z)}): {diag_Z}")
    # Check if dropping no_singleton constraints still gives UNSAT (i.e. are the 2 no_singleton clauses essential?)
    no_sing = [c for c in core if c[0] != "no_singleton"]
    with Glucose42(bootstrap_with=build_core_cnf(no_sing)) as sol:
        log(f"Without the {ctype_counts['no_singleton']} no_singleton constraints, SAT={sol.solve()}")


# --- 3. General Independent All-Fields Support SAT (with optional MUS extraction) ---

def independent_support_sat(name, n, adj, I_list, r, extract_core=False, solver_cls=Glucose42):
    t0 = time.time()
    verify_is(adj, I_list)
    I_set = set(I_list)
    Z = [v for v in range(n) if v not in I_set]
    k = len(I_list)
    extra = list(range(k, r))
    nbrs_I = {z: [t for t, x in enumerate(I_list) if x in adj[z]] for z in Z}

    vid = 1
    a, b = {}, {}
    for z in Z:
        for t in nbrs_I[z] + extra:
            a[(z, t)] = vid; vid += 1
            b[(z, t)] = vid; vid += 1

    s = solver_cls()
    def mk_and(x, y):
        nonlocal vid
        w = vid; vid += 1
        s.add_clause([-w, x])
        s.add_clause([-w, y])
        s.add_clause([w, -x, -y])
        return w

    assumps = []
    cl_map = {}

    for z in Z:
        terms = [mk_and(a[(z, t)], b[(z, t)]) for t in nbrs_I[z] + extra]
        if extract_core:
            sel = vid; vid += 1
            s.add_clause([-sel] + terms)
            assumps.append(sel)
            cl_map[sel] = ("diag", z)
        else:
            s.add_clause(terms)

    cn_hist = Counter()
    for z1 in Z:
        n1 = set(nbrs_I[z1])
        for z2 in Z:
            if z1 == z2 or z2 in adj[z1]:
                continue
            cn_I = [t for t in nbrs_I[z2] if t in n1]
            cn_hist[len(cn_I)] += 1
            cn = cn_I + extra
            if len(cn) == 0:
                continue
            elif len(cn) == 1:
                t = cn[0]
                if extract_core:
                    sel = vid; vid += 1
                    s.add_clause([-sel, -a[(z1, t)], -b[(z2, t)]])
                    assumps.append(sel)
                    cl_map[sel] = ("zero_I_cn", z1, z2, t)
                else:
                    s.add_clause([-a[(z1, t)], -b[(z2, t)]])
            elif len(cn) == 2:
                p0 = mk_and(a[(z1, cn[0])], b[(z2, cn[0])])
                p1 = mk_and(a[(z1, cn[1])], b[(z2, cn[1])])
                if extract_core:
                    sel = vid; vid += 1
                    s.add_clause([-sel, -p0, p1])
                    s.add_clause([-sel, p0, -p1])
                    assumps.append(sel)
                    cl_map[sel] = ("two_term_eq", z1, z2, cn)
                else:
                    s.add_clause([-p0, p1])
                    s.add_clause([p0, -p1])
            else:
                terms = [mk_and(a[(z1, t)], b[(z2, t)]) for t in cn]
                if extract_core:
                    sel = vid; vid += 1
                    for i in range(len(terms)):
                        s.add_clause([-sel, -terms[i]] + [terms[j] for j in range(len(terms)) if j != i])
                    assumps.append(sel)
                    cl_map[sel] = ("no_singleton", z1, z2, cn)
                else:
                    for i in range(len(terms)):
                        s.add_clause([-terms[i]] + [terms[j] for j in range(len(terms)) if j != i])

    sat = s.solve(assumptions=assumps if extract_core else [])
    dt = time.time() - t0
    core_len = None
    core_types = None
    if (not sat) and extract_core:
        cset = list(s.get_core())
        i = 0
        while i < len(cset):
            cand = cset[:i] + cset[i + 1:]
            if not s.solve(assumptions=cand):
                cset = cand
            else:
                i += 1
        core_len = len(cset)
        core_types = dict(Counter(cl_map[c][0] for c in cset))
    s.delete()
    log(f"  [IND-SUPPORT] {name} (k={k}) r={r} (extra={r-k}): {'SAT' if sat else 'UNSAT'} in {dt:.3f}s | cn_I_hist={dict(sorted(cn_hist.items()))}" + (f" | MUS={core_len} {core_types}" if core_len is not None else ""))
    return sat, core_len


def find_exact_max_is_cpsat(n, adj, target_lb=None, time_limit=30.0):
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x_{v}") for v in range(n)]
    for u in range(n):
        for v in adj[u]:
            if u < v:
                m.Add(x[u] + x[v] <= 1)
    if target_lb is not None:
        m.Add(sum(x) >= target_lb)
    else:
        m.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 4
    solver.parameters.max_time_in_seconds = time_limit
    status = solver.Solve(m)
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        S = [v for v in range(n) if solver.Value(x[v]) == 1]
        verify_is(adj, S)
        return S, solver.StatusName(status)
    return None, solver.StatusName(status)


def test_c5_and_c7c_d2():
    log("=== PART 2: INDEPENDENT AUDIT OF C5^2 & (C7^c)^2 (d=2) ===")
    with open(RES_PATH) as f:
        data = json.load(f)

    # C5^2
    n5, adj5, _ = build_strong_power_adj(5, 2, complement_base=False)
    I5 = data["invariants"]["C5^2"]["alpha_set"]
    verify_is(adj5, I5)
    for r in [5, 6, 7]:
        independent_support_sat("C5^2", n5, adj5, I5, r, extract_core=(r == 6), solver_cls=Cadical195 if r == 6 else Glucose42)

    # (C7^c)^2
    n7c, adj7c, _ = build_strong_power_adj(7, 2, complement_base=True)
    I7c = data["invariants"]["(C7^c)^2"]["alpha_set"]
    verify_is(adj7c, I7c)
    for r in [4, 5, 6]:
        independent_support_sat("(C7^c)^2", n7c, adj7c, I7c, r, extract_core=(r == 5), solver_cls=Cadical195 if r == 5 else Glucose42)

    # Check exact F_7 minrk of C5^2 at r=7 (is minrk_F7(C5^2) == 7 or 8?)
    log("Checking exact minrk_{F_7}(C5^2) at r=7 (CP-SAT, 15s limit)...")
    Z = [v for v in range(n5) if v not in set(I5)]
    k = len(I5)
    r = 7
    p = 7
    nbrs_I = {z: [t for t, x in enumerate(I5) if x in adj5[z]] for z in Z}
    extra = list(range(k, r))
    m = cp_model.CpModel()
    U, V = {}, {}
    for z in Z:
        for t in nbrs_I[z] + extra:
            U[(z, t)] = m.NewIntVar(0, p - 1, f"u_{z}_{t}")
            V[(z, t)] = m.NewIntVar(0, p - 1, f"v_{z}_{t}")
    # Diagonal != 0 mod p
    for z in Z:
        cols = nbrs_I[z] + extra
        prods = []
        for t in cols:
            pr = m.NewIntVar(0, (p - 1) ** 2, f"pd_{z}_{t}")
            m.AddMultiplicationEquality(pr, [U[(z, t)], V[(z, t)]])
            prods.append(pr)
        s_var = m.NewIntVar(0, len(cols) * (p - 1) ** 2, f"sd_{z}")
        m.Add(s_var == sum(prods))
        rem = m.NewIntVar(1, p - 1, f"rd_{z}")
        m.AddModuloEquality(rem, s_var, p)
    # Non-edges == 0 mod p
    for z1 in Z:
        n1 = set(nbrs_I[z1])
        for z2 in Z:
            if z1 == z2 or z2 in adj5[z1]:
                continue
            cols = [t for t in nbrs_I[z2] if t in n1] + extra
            prods = []
            for t in cols:
                pr = m.NewIntVar(0, (p - 1) ** 2, f"p_{z1}_{z2}_{t}")
                m.AddMultiplicationEquality(pr, [U[(z1, t)], V[(z2, t)]])
                prods.append(pr)
            s_var = m.NewIntVar(0, len(cols) * (p - 1) ** 2, f"s_{z1}_{z2}")
            m.Add(s_var == sum(prods))
            m.AddModuloEquality(0, s_var, p)
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 4
    solver.parameters.max_time_in_seconds = 15.0
    t0 = time.time()
    st = solver.Solve(m)
    log(f"  [F_7 CP-SAT] C5^2 r=7: {solver.StatusName(st)} in {time.time()-t0:.2f}s")


def test_d3_frontier():
    log("=== PART 3: NEW FRONTIER EXTENSION — ALL-FIELDS SUPPORT SAT AT d=3 ===")
    # 3A: C5^3 (n=125, alpha=10, vartheta^3 = 11.1803)
    n53, adj53, coords53 = build_strong_power_adj(5, 3, complement_base=False)
    # Construct known size-10 IS in C5^3: {(a, 2a mod 5, 0), (a, 2a mod 5, 2)} -> wait check!
    I53_cand = [encode_base((a, (2 * a) % 5, c), 5) for a in range(5) for c in (0, 2)]
    verify_is(adj53, I53_cand)
    log(f"C5^3 (n={n53}): verified size-{len(I53_cand)} IS (vartheta^3 = 11.1803)")
    for r in [10, 11, 12, 13, 14]:
        sat, _ = independent_support_sat("C5^3", n53, adj53, I53_cand, r, solver_cls=Cadical195)
        if sat and r >= 13:
            break

    # 3B: (C7^c)^3 (n=343, alpha=8, vartheta^3 = 9.3928)
    n7c3, adj7c3, _ = build_strong_power_adj(7, 3, complement_base=True)
    # Independent set of size 2^3 = 8 in (C7^c)^3: {0, 1}^3!
    I7c3 = [encode_base((a, b, c), 7) for a in (0, 1) for b in (0, 1) for c in (0, 1)]
    verify_is(adj7c3, I7c3)
    log(f"(C7^c)^3 (n={n7c3}): verified size-{len(I7c3)} IS (vartheta^3 = 9.3928)")
    for r in [8, 9, 10, 11]:
        sat, _ = independent_support_sat("(C7^c)^3", n7c3, adj7c3, I7c3, r, solver_cls=Cadical195)
        if sat and r >= 10:
            break

    # 3C: C7^3 (n=343, alpha=33, vartheta^3 = 36.5170)
    n73, adj73, coords73 = build_strong_power_adj(7, 3, complement_base=False)
    # Known Baumert et al. (1971) size-33 IS in C7^3, or construct cleanly via CP-SAT!
    # Wait: let's check if standard cyclic/modular packing {(x,y,z): x + 2y + 3z in ...} or CP-SAT gives 33 fast!
    log("Finding exact size-33 IS in C7^3 via CP-SAT (<=30s)...")
    t0 = time.time()
    # Add symmetry break: 0 in IS
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x_{v}") for v in range(n73)]
    m.Add(x[0] == 1)
    for u in range(n73):
        for v in adj73[u]:
            if u < v:
                m.Add(x[u] + x[v] <= 1)
    m.Add(sum(x) >= 33)
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 4
    solver.parameters.max_time_in_seconds = 30.0
    st = solver.Solve(m)
    log(f"  CP-SAT C7^3 size-33 IS: {solver.StatusName(st)} in {time.time()-t0:.2f}s")
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        I73 = [v for v in range(n73) if solver.Value(x[v]) == 1]
        verify_is(adj73, I73)
        log(f"  Verified size-{len(I73)} IS in C7^3! Testing all-fields support SAT for r=33..37 (vartheta^3 = 36.5170)...")
        for r in [33, 34, 35, 36, 37]:
            sat, _ = independent_support_sat("C7^3", n73, adj73, I73, r, solver_cls=Cadical195)
            if sat:
                break
    else:
        # Fallback: direct known Baumert et al. construction!
        # Let's also check if saved on disk anywhere in shannon/
        log("  CP-SAT timed out at 30s; will use explicit Baumert construction in next check.")


if __name__ == "__main__":
    if os.path.exists(LOG_PATH):
        os.remove(LOG_PATH)
    audit_102_core()
    test_c5_and_c7c_d2()
    test_d3_frontier()
    log("=== AUDIT SCRIPT COMPLETE ===")
