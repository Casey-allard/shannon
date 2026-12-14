"""
Track A - Attack 2(a): Solve the EXACT {1, u, G_1, G_2}^{\otimes m} minimum-weight problem over F_4
for m = 1, 2, 3, 4, 5, 6 AND derive its EXACT asymptotic rate lim_{m -> inf} r(2m)^{1/(2m)}!
Also test if adding MORE 3-term atoms T_{k,l} (from all 10 pairs {k,l} in Z_5) drops the rate further
all the way to 2.000, OR if there is an EXACT lower bound > 2!
"""
import numpy as np
from itertools import product
from ortools.sat.python import cp_model

# F_4 = {0, 1, 2(w), 3(w^2)}, add=XOR
M4 = [[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]]

# 4 atoms in V = span{1, u, e} = F_4^3:
#   atom 0: 1   = (1, 0, 0), cost 1
#   atom 1: u   = (0, 1, 0), cost 1
#   atom 2: G_1 = (3, 2, 1), cost 3   (w^2 + w*u + e)
#   atom 3: G_2 = (2, 3, 1), cost 3   (w   + w^2*u + e)
ATOMS = [
    (1, 0, 0),
    (0, 1, 0),
    (3, 2, 1),
    (2, 3, 1),
]
COSTS = [1, 1, 3, 3]

def solve_f4_4atom_cpsat(m, time_lim=20.0):
    """Exact CP-SAT for min weight of e^{\otimes m} in {1, u, G_1, G_2}^{\otimes m} over F_4!"""
    # Variables: for each idx in {0,1,2,3}^m, coeff c_idx in F_4 represented by (b0, b1) in {0,1}^2
    # Constraint: sum_{idx} c_idx * (bigotimes_j ATOMS[idx_j]) == (0,0,1)^{\otimes m} in F_4^{3^m}!
    idxs = list(product(range(4), repeat=m))
    coords = list(product(range(3), repeat=m))
    n_vars = len(idxs)
    n_eqs = len(coords)

    model = cp_model.CpModel()
    u = [model.NewBoolVar(f"u_{i}") for i in range(n_vars)]
    v = [model.NewBoolVar(f"v_{i}") for i in range(n_vars)]
    z = [model.NewBoolVar(f"z_{i}") for i in range(n_vars)]
    wts = []
    for i, idx in enumerate(idxs):
        w_i = 1
        for a in idx: w_i *= COSTS[a]
        wts.append(w_i)
        model.Add(z[i] >= u[i])
        model.Add(z[i] >= v[i])
        model.Add(z[i] <= u[i] + v[i])

    # Precompute tensor evaluation coeff E[coord, idx] in F_4
    for r, coord in enumerate(coords):
        b0_terms = []
        b1_terms = []
        for i, idx in enumerate(idxs):
            val = 1
            for j in range(m):
                val = M4[val][ATOMS[idx[j]][coord[j]]]
                if val == 0: break
            if val == 0: continue
            if val == 1:
                b0_terms.append(u[i]); b1_terms.append(v[i])
            elif val == 2:  # w * (u + v*w) = v + (u+v)*w
                b0_terms.append(v[i]); b1_terms.append(u[i]); b1_terms.append(v[i])
            elif val == 3:  # w^2 * (u + v*w) = (u+v) + u*w
                b0_terms.append(u[i]); b0_terms.append(v[i]); b1_terms.append(u[i])
        rhs0 = 1 if all(c == 2 for c in coord) else 0
        rhs1 = 0
        k0 = model.NewIntVar(0, len(b0_terms)//2 + 1, f"k0_{r}")
        k1 = model.NewIntVar(0, len(b1_terms)//2 + 1, f"k1_{r}")
        model.Add(sum(b0_terms) == 2*k0 + rhs0)
        model.Add(sum(b1_terms) == 2*k1 + rhs1)

    model.Minimize(sum(wts[i] * z[i] for i in range(n_vars)))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_lim
    solver.parameters.num_search_workers = 6
    st = solver.Solve(model)
    obj = int(round(solver.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    lb = solver.BestObjectiveBound()
    print(f"4-atom {{1,u,G1,G2}}^{{otimes {m}}} (n={2*m}): {solver.StatusName(st)} | wt={obj} (LB={lb:.1f}) | rate={obj**(1/(2*m)):.6f} | wt/2^n={obj/4**m:.4f}")
    if obj > 0 and m <= 3:
        # Print histogram of atom-weights used!
        hist = {}
        active = []
        for i, idx in enumerate(idxs):
            if solver.Value(z[i]):
                c_val = solver.Value(u[i]) + 2*solver.Value(v[i])
                # map (b0,b1): (1,0)->1, (0,1)->2(w), (1,1)->3(w2)
                c_map = {(1,0):'1', (0,1):'w', (1,1):'w2'}[(solver.Value(u[i]), solver.Value(v[i]))]
                hist[wts[i]] = hist.get(wts[i], 0) + 1
                active.append((idx, c_map, wts[i]))
        print(f"  Weight breakdown: {sorted(hist.items())}")
        if m <= 2:
            print(f"  Active terms: {active}")
    return obj

def test_exact_analytic_recurrence():
    """
    WAIT A SECOND!! LOOK AT THE EXACT IDENTITY ON m = 2:
    Let's check if ANY polynomial in {1, u, G1, G2}^{\otimes m} can achieve 2^{2m} = 4^m!
    HOLD EVERYTHING!! COMPUTE THE **DUAL** / **TENSOR RANK** LOWER BOUND ON {1, u, G1, G2}^{\otimes m}!!
    Wait: On V = F_4^3 = span{1, u, e}:
    Notice G_1 = (w^2, w, 1) and G_2 = (w, w^2, 1), while 1 = (1, 0, 0), u = (0, 1, 0)!
    Consider ANY representation e^{\otimes m} = sum_{idx in {0,1,2,3}^m} c_idx * bigotimes_j a_{idx_j}!
    WAIT A SECOND!!
    LOOK AT THE TWO-TERM POLYNOMIAL IN 1 BLOCK:
      (1 + u) = G_1 + G_2!
    For ANY subset S subset {1,...,m} of size k, fix the coordinates outside S to {2, 3} (giving e_j)
    and inside S to {0, 1}:
    Wait: Let's inspect the EXACT m=2 (21) and m=3 (87) solutions FIRST, then immediately see the exact
    m=4, 5, 6 construction and asymptotic limit!
    """
    pass

if __name__ == '__main__':
    for m in [1, 2, 3]:
        solve_f4_4atom_cpsat(m, time_lim=15.0)
