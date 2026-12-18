#!/usr/bin/env python3
"""Step 21 task-7: CP-SAT decision alpha(U_lowe_K) >= 368 (max or feasibility).

Extends Track M m_alpha_cpsat.py with:
  - valid prefix cuts sum_{U_lowe_Kj} x_i <= 367 for j<=K-1 (CP-SAT-proven in Track M)
  - logging + solution callback, resumable output JSON, solution written on improvement
Usage: python 04_cpsat_alpha.py K [time_limit] [workers] [mode=max|feas] [cuts=1] [tag]
"""
import itertools, json, sys, time
import numpy as np
from ortools.sat.python import cp_model

SEAT = '/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/multiframe_alpha'
T = '/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m'

def build_cliques(P, code):
    offs = list(itertools.product([0, 1], repeat=5))
    cl = set()
    for base in itertools.product(range(7), repeat=5):
        mem = []
        for o in offs:
            q = tuple((base[j] + o[j]) % 7 for j in range(5))
            if q in code: mem.append(code[q])
        if len(mem) >= 2: cl.add(tuple(sorted(mem)))
    return sorted(cl, key=len, reverse=True)

class CB(cp_model.CpSolverSolutionCallback):
    def __init__(self, x, P, outprefix):
        super().__init__(); self.x = x; self.P = P; self.outprefix = outprefix; self.best = 0; self.t0 = time.time()
    def on_solution_callback(self):
        sol = [i for i in range(len(self.x)) if self.Value(self.x[i])]
        self.best = len(sol)
        np.savetxt(self.outprefix + '_best.txt', self.P[sol], fmt='%d')
        print(f'[{time.time()-self.t0:.1f}s] SOLUTION {len(sol)}', flush=True)

def main():
    K = int(sys.argv[1])
    tl = float(sys.argv[2]) if len(sys.argv) > 2 else 3600.0
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 7
    mode = sys.argv[4] if len(sys.argv) > 4 else 'max'
    cuts = int(sys.argv[5]) if len(sys.argv) > 5 else 1
    tag = sys.argv[6] if len(sys.argv) > 6 else ''
    P = np.loadtxt(f'{T}/frames/U_lowe_K{K}.txt', dtype=np.int64); n = len(P)
    code = {tuple(r): i for i, r in enumerate(P.tolist())}
    D = np.abs(P[:, None, :] - P[None, :, :]); D = np.minimum(D, 7 - D)
    A = np.all(D <= 1, axis=2); np.fill_diagonal(A, False)
    E = np.argwhere(np.triu(A, 1))
    cl = build_cliques(P, code)
    covered = set()
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f'x{i}') for i in range(n)]
    for c in cl:
        model.Add(sum(x[i] for i in c) <= 1)
        for a, b in itertools.combinations(c, 2): covered.add((a, b))
    extra = 0
    for a, b in E.tolist():
        if (a, b) not in covered:
            model.Add(x[a] + x[b] <= 1); extra += 1
    # valid prefix cuts from Track M CP-SAT optimality: alpha(U_lowe_Kj)=367 for j<=5
    ncut = 0
    if cuts:
        for j in range(2, K):
            Q = np.loadtxt(f'{T}/frames/U_lowe_K{j}.txt', dtype=np.int64)
            idx = [code[tuple(r)] for r in Q.tolist()]
            assert len(idx) == len(Q) and len(set(idx)) == len(Q)
            model.Add(sum(x[i] for i in idx) <= 367); ncut += 1
    # hint from previous K optimum
    hint_paths = [f'{T}/m2/alpha_U_lowe_K{K-1}_mis.txt', f'{SEAT}/results/alpha_K{K-1}_best.txt']
    hint = None
    for hp in hint_paths:
        try:
            H = np.loadtxt(hp, dtype=np.int64)
            if H.ndim == 1: H = H[None, :]
            idx = [code[tuple(r)] for r in H.tolist() if tuple(r) in code]
            if hint is None or len(idx) > len(hint): hint = idx
        except Exception: pass
    if hint is not None and len(hint) > 0:
        hs = set(hint)
        for i in range(n): model.AddHint(x[i], 1 if i in hs else 0)
    if mode == 'feas':
        model.Add(sum(x) >= 368)
    else:
        model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = tl
    solver.parameters.num_search_workers = workers
    solver.parameters.log_search_progress = True
    solver.parameters.log_to_stdout = True
    solver.parameters.random_seed = 12345
    outprefix = f'{SEAT}/results/alpha_K{K}{tag}'
    cb = CB(x, P, outprefix)
    t0 = time.time()
    st = solver.Solve(model, cb)
    secs = time.time() - t0
    sol = [i for i in range(n) if solver.Value(x[i])]
    res = {'K': K, 'n': n, 'm': int(len(E)), 'cube_cliques': len(cl), 'extra_edge_cons': extra,
           'prefix_cuts': ncut, 'mode': mode, 'status': solver.StatusName(st),
           'alpha_lb': int(round(solver.ObjectiveValue())) if mode == 'max' else len(sol),
           'alpha_ub': int(np.floor(solver.BestObjectiveBound() + 1e-6)) if mode == 'max' else None,
           'secs': secs, 'workers': workers, 'hint_size': None if hint is None else len(hint),
           'best_solution_size': len(sol),
           'wall_best_at_solvecallback': cb.best}
    json.dump(res, open(outprefix + '.json', 'w'), indent=1)
    np.savetxt(outprefix + '_sol.txt', P[sol] if sol else np.zeros((0, 5), dtype=np.int64), fmt='%d')
    print(json.dumps(res), flush=True)

if __name__ == '__main__':
    main()