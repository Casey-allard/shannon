"""C_5-catalytic independence table for C_7 (dual_algebra round 1).

For a spectral point phi with phi(C_5)=sqrt5 (C_5-tight), any independent set
of size N in C_7^{p} x C_5^{q} (strong product) forces
    phi(C_7) >= (N / 5^{q/2})^{1/p}.
This script computes N = alpha(C_7^p x C_5^q) (CP-SAT, box-clique cuts) for small
(p,q), plus sanity isomorphisms  complement(C_{2k+1}) ~= K_{(2k+1)/k}.
Standalone; shares no code with the repo.
"""
import itertools, math, sys, time
from ortools.sat.python import cp_model

def circ_adj(p, q):
    # circular graph K_{p/q} on Z_p: i~j iff 1 <= circdist(i,j) < q
    return lambda i, j: i != j and min((i - j) % p, (j - i) % p) < q

def cycle_adj(n):
    return lambda i, j: (i - j) % n in (1, n - 1)

def iso_check(n, adjA, adjB):
    # brute-force over multipliers x -> a*x (enough for circulants on Z_n prime/odd)
    for a in range(1, n):
        if math.gcd(a, n) != 1:
            continue
        if all(adjA(i, j) == adjB((a * i) % n, (a * j) % n) for i in range(n) for j in range(n)):
            return a
    return None

def strong_alpha(factors, time_limit, workers=8, hint=None):
    # factors: list of cycle lengths; strong product of cycles
    verts = list(itertools.product(*[range(m) for m in factors]))
    idx = {v: i for i, v in enumerate(verts)}
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x{i}") for i in range(len(verts))]
    # maximal cliques of a strong product of cycles (len>=4): products of edges {i,i+1}
    for base in verts:
        cl = [idx[tuple((base[k] + d[k]) % factors[k] for k in range(len(factors)))]
              for d in itertools.product((0, 1), repeat=len(factors))]
        model.Add(sum(x[c] for c in cl) <= 1)
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_workers = workers
    st = solver.Solve(model)
    sol = [verts[i] for i in range(len(verts)) if solver.Value(x[i])]
    return solver.StatusName(st), int(solver.ObjectiveValue()), int(math.floor(solver.BestObjectiveBound() + 1e-9)), sol

def verify_indep(factors, sol):
    s = set(sol)
    assert len(s) == len(sol)
    for u, v in itertools.combinations(sol, 2):
        if all((u[k] - v[k]) % factors[k] in (0, 1, factors[k] - 1) for k in range(len(factors))):
            return False
    return True

th7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
th5 = math.sqrt(5)

if __name__ == "__main__":
    print("complement(C7) ~ K_{7/3} via x->a x, a =", iso_check(7, lambda i, j: i != j and not cycle_adj(7)(i, j), circ_adj(7, 3)))
    print("complement(C9) ~ K_{9/4} via a =", iso_check(9, lambda i, j: i != j and not cycle_adj(9)(i, j), circ_adj(9, 4)))
    print("C7 == K_{7/2}:", all(cycle_adj(7)(i, j) == circ_adj(7, 2)(i, j) for i in range(7) for j in range(7)))
    cases = [(1, 1, 30), (2, 1, 60), (1, 2, 60), (1, 3, 150), (2, 2, 240)]
    if len(sys.argv) > 1:
        cases = [tuple(int(t) for t in a.split(",")) for a in sys.argv[1:]]
    for p, q, tl in cases:
        t0 = time.time()
        st, lb, ub, sol = strong_alpha([7] * p + [5] * q, tl)
        ok = verify_indep([7] * p + [5] * q, sol)
        th = th7 ** p * th5 ** q
        rate = (lb / 5 ** (q / 2)) ** (1 / p)
        print(f"p={p} q={q}: alpha in [{lb},{ub}] ({st}, {time.time()-t0:.0f}s, indep_ok={ok}); "
              f"theta={th:.3f}; trivial alpha(C7^p)*5^(q/2)-ish; C5-tight phi(C7) >= {rate:.5f}")
