r"""
Socratic Step 16 — Track 3 (Strike 3A, Part 3):
1. Shrink our newly discovered 26-vertex UNDIRECTED graph G_26 (wt1+wt3 of F_2^6, minrk_{F_2}=6 < minrk_{F_3})
   to a VERTEX-MINIMAL undirected core G_min, test over F_2, F_3, F_5, F_7, AND Q (exact Groebner!),
   and extract an EXPLICIT SymPy-certified parity Nullstellensatz identity 2^m in I_6(M_{G_min}(X)) <= Z[X]!
2. Also check C_5^{*3} on 52v (3-tubes + 8 corners) and 60v via CP-SAT over F_2 with symmetry breaking!
"""
import itertools
import time
import numpy as np
import sympy as sp
from ortools.sat.python import cp_model


def test_zero_schur_fp(M_bin, k_id, p=3, time_limit=10.0):
    n_tot = M_bin.shape[0]
    m = n_tot - k_id
    model = cp_model.CpModel()
    a, b = {}, {}
    for i in range(m):
        for k in range(k_id):
            if M_bin[k_id + i, k] == 1:
                a[(i, k)] = model.NewIntVar(0, p - 1, f"a_{i}_{k}")
            if M_bin[k, k_id + i] == 1:
                b[(k, i)] = model.NewIntVar(0, p - 1, f"b_{k}_{i}")
    for i in range(m):
        for j in range(m):
            if i == j:
                rhs = 1
            elif M_bin[k_id + i, k_id + j] == 0:
                rhs = 0
            else:
                continue
            terms = []
            for k in range(k_id):
                if (i, k) in a and (k, j) in b:
                    raw = model.NewIntVar(0, (p - 1) ** 2, f"r_{i}_{j}_{k}")
                    model.AddMultiplicationEquality(raw, [a[(i, k)], b[(k, j)]])
                    terms.append(raw)
            if not terms:
                if rhs != 0:
                    return "INFEASIBLE"
                continue
            q = model.NewIntVar(0, len(terms) * (p - 1) * (p - 1) // p, f"q_{i}_{j}")
            model.Add(sum(terms) == p * q + rhs)
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 4
    solver.parameters.max_time_in_seconds = time_limit
    st = solver.Solve(model)
    return solver.StatusName(st)


def main():
    print("=== 1. SHRINKING UNDIRECTED G_26 (minrk_{F_2}=6 < minrk_{F_3}) TO VERTEX-MINIMAL CORE ===")
    v6_1 = [tuple(1 if i == k else 0 for i in range(6)) for k in range(6)]
    triples = list(itertools.combinations(range(6), 3))
    v6_3 = [tuple(1 if i in t else 0 for i in range(6)) for t in triples]
    verts = v6_1 + v6_3
    U6 = np.array(verts, dtype=int)
    M26 = (U6 @ U6.T) % 2
    assert np.array_equal(M26, M26.T) and np.all(np.diag(M26) == 1) and np.array_equal(M26[:6, :6], np.eye(6, dtype=int))

    # First verify G_26 over F_2, F_3, F_5, F_7!
    for p in [2, 3, 5, 7]:
        st = test_zero_schur_fp(M26, 6, p=p, time_limit=15.0)
        print(f"  G_26 (26v, undirected) rk <= 6 over F_{p}: {st}", flush=True)

    # Greedy shrink triples (indices 6..25) while keeping F_3 INFEASIBLE!
    # Try multiple removal orders to find the SMALLEST possible core!
    best_keep = list(range(26))
    rng = np.random.default_rng(7)
    for trial in range(5):
        keep = list(range(26))
        order = list(range(6, 26))
        if trial > 0:
            rng.shuffle(order)
        for v in order:
            cand = [x for x in keep if x != v]
            st = test_zero_schur_fp(M26[np.ix_(cand, cand)], 6, p=3, time_limit=8.0)
            if st == "INFEASIBLE":
                keep = cand
        print(f"  [Shrink trial {trial}] core size = {len(keep)} (6 basis + {len(keep)-6} triples): {[triples[x-6] for x in keep[6:]]}", flush=True)
        if len(keep) < len(best_keep):
            best_keep = keep

    M_core = M26[np.ix_(best_keep, best_keep)]
    core_triples = [triples[x - 6] for x in best_keep[6:]]
    print(f"\n  *** MINIMAL UNDIRECTED CORE G_min: {len(best_keep)} vertices (6 basis + {len(core_triples)} triples) ***")
    print(f"      Triples: {core_triples}")
    for p in [2, 3, 5, 7]:
        st = test_zero_schur_fp(M_core, 6, p=p, time_limit=15.0)
        print(f"      G_min rk <= 6 over F_{p}: {st}")
    # Also check: is EVERY single triple deletion SAT over F_3?
    for idx_drop in range(len(core_triples)):
        sub = best_keep[:6] + [best_keep[6 + j] for j in range(len(core_triples)) if j != idx_drop]
        st = test_zero_schur_fp(M26[np.ix_(sub, sub)], 6, p=3, time_limit=5.0)
        assert st == "OPTIMAL", f"Not minimal: dropping {core_triples[idx_drop]} gave {st}"
    print(f"      Verified 100% vertex-minimal: dropping ANY of the {len(core_triples)} triples makes rk <= 6 OPTIMAL over F_3!")

    # NOW TEST EXACT GROEBNER BASIS OVER Q vs F_2 AND CHECK IF IT'S PURE CHAR-2 (ONLY p=2, NOT p=3/5)!!
    # Wait: let's build the exact Schur equations for G_min in SymPy!
    m = len(core_triples)
    a_s = {}
    b_s = {}
    for i, T in enumerate(core_triples):
        for k in T:
            a_s[(i, k)] = sp.Symbol(f"a{i}_{k}")
            b_s[(k, i)] = sp.Symbol(f"b{k}_{i}")
    eqs = []
    for i, Ti in enumerate(core_triples):
        # Diagonal = 1:
        eqs.append(1 - sum(a_s[(i, k)] * b_s[(k, i)] for k in Ti))
        for j, Tj in enumerate(core_triples):
            if i == j:
                continue
            inter = sorted(set(Ti) & set(Tj))
            if len(inter) == 2:
                eqs.append(-sum(a_s[(i, k)] * b_s[(k, j)] for k in inter))
    all_vars = sorted(list(set().union(*[p.free_symbols for p in eqs])), key=lambda s: s.name)
    print(f"\n  Symbolic Schur system for G_min: {len(eqs)} quadratic 7x7-minor equations in {len(all_vars)} variables!")
    for idx_e, eq in enumerate(eqs[:20]):
        print(f"    eq[{idx_e:2d}] = {eq}")
    if len(eqs) > 20:
        print(f"    ... ({len(eqs) - 20} more equations)")

    # Check if we can also find the SMALLEST undirected graph from M26 with even fewer basis vertices (k=5? We know G_15 was OPTIMAL over F_3!).
    # Also test G_15's exact F_3 solution to understand WHY 5 basis worked over F_3 while 6 basis failed!
    # Wait: let's check if G_min is feasible over F_5 / F_7 / Q (we already printed F_5, F_7 above!).
    # Try SymPy Groebner basis over QQ if m is small enough (or derive exact hand identity right after inspecting core_triples)!


if __name__ == "__main__":
    main()
