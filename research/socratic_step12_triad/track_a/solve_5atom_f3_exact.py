"""
Track A - Attack 2(a): Exact study of the 5-atom F_4 tensor problem on F_3^m:
  Atoms on F_3 = {0, 1, 2}:
    f_0 = (1, 0, 0)    [cost 3]
    f_1 = (0, 1, 0)    [cost 1]
    f_2 = (0, 0, 1)    [cost 1]
    T_+ = (1, w, w^2)  [cost 3]
    T_- = (1, w^2, w)  [cost 3]
  Target: (1, 1, 1)^{\otimes m} on F_3^m!
1. Solve m = 1, 2, 3 EXACTLY with CP-SAT (check 5, 21, 87!).
2. Inspect the EXACT structure of m = 3 (87!) and test analytic all-m constructions for m = 4, 5, 6, ..., 50!
3. Check the EXACT asymptotic rate lim_{m -> inf} C(m)^{1/(2m)} — DOES IT HIT 2.000000?!
"""
import numpy as np
from itertools import product
from ortools.sat.python import cp_model

M4 = [[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]]
ATOMS = [
    (1, 0, 0),  # 0: f0 (cost 3)
    (0, 1, 0),  # 1: f1 (cost 1)
    (0, 0, 1),  # 2: f2 (cost 1)
    (1, 2, 3),  # 3: T+ (cost 3)
    (1, 3, 2),  # 4: T- (cost 3)
]
COSTS = [3, 1, 1, 3, 3]
NAMES = ['f0', 'f1', 'f2', 'T+', 'T-']

def solve_5atom(m, time_lim=20.0):
    idxs = list(product(range(5), repeat=m))
    coords = list(product(range(3), repeat=m))
    n_vars = len(idxs)
    model = cp_model.CpModel()
    u = [model.NewBoolVar(f"u_{i}") for i in range(n_vars)]
    v = [model.NewBoolVar(f"v_{i}") for i in range(n_vars)]
    z = [model.NewBoolVar(f"z_{i}") for i in range(n_vars)]
    wts = []
    for i, idx in enumerate(idxs):
        w_i = 1
        for a in idx: w_i *= COSTS[a]
        wts.append(w_i)
        model.Add(z[i] >= u[i]); model.Add(z[i] >= v[i]); model.Add(z[i] <= u[i] + v[i])

    for r, coord in enumerate(coords):
        b0_t, b1_t = [], []
        for i, idx in enumerate(idxs):
            val = 1
            for j in range(m):
                val = M4[val][ATOMS[idx[j]][coord[j]]]
                if val == 0: break
            if val == 0: continue
            if val == 1:
                b0_t.append(u[i]); b1_t.append(v[i])
            elif val == 2:
                b0_t.append(v[i]); b1_t.append(u[i]); b1_t.append(v[i])
            elif val == 3:
                b0_t.append(u[i]); b0_t.append(v[i]); b1_t.append(u[i])
        k0 = model.NewIntVar(0, len(b0_t)//2 + 1, f"k0_{r}")
        k1 = model.NewIntVar(0, len(b1_t)//2 + 1, f"k1_{r}")
        model.Add(sum(b0_t) == 2*k0 + 1)
        model.Add(sum(b1_t) == 2*k1)

    model.Minimize(sum(wts[i] * z[i] for i in range(n_vars)))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_lim
    solver.parameters.num_search_workers = 6
    st = solver.Solve(model)
    obj = int(round(solver.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    lb = solver.BestObjectiveBound()
    print(f"5-atom F_3^{m} (n={2*m}): {solver.StatusName(st)} | wt={obj} (LB={lb:.1f}) | rate={obj**(1/(2*m)):.6f} | wt/4^m={obj/4**m:.4f}")
    active = []
    if obj > 0:
        hist = {}
        by_type = {}
        for i, idx in enumerate(idxs):
            if solver.Value(z[i]):
                c_map = {(1,0):'1', (0,1):'w', (1,1):'w2'}[(solver.Value(u[i]), solver.Value(v[i]))]
                hist[wts[i]] = hist.get(wts[i], 0) + 1
                tp = tuple(sorted(NAMES[a] for a in idx))
                by_type[tp] = by_type.get(tp, 0) + 1
                active.append(([NAMES[a] for a in idx], c_map, wts[i]))
        print(f"  Weight breakdown: {sorted(hist.items())}")
        print(f"  By atom-multiset type:")
        for tp, cnt in sorted(by_type.items()):
            print(f"    {tp}: {cnt} terms")
        if len(active) <= 35:
            print("  Active terms:")
            for item in active:
                print(f"    {item}")
    return obj, active

def test_analytic_all_m_construction():
    """
    HOLD EVERYTHING!! TEST THE EXACT ANALYTIC ALL-m CONSTRUCTION ON F_3^m!!
    Look at the m=2 formula (wt = 21):
      1(x_1, x_2) = f_0(x_1) f_0(x_2) + f_1(x_1) T_-(x_2) + f_2(x_1) T_+(x_2) + T_+(x_1) f_1(x_2) + T_-(x_1) f_2(x_2)!
    WAIT A SECOND!! LOOK AT WHAT THAT DOES ON EVERY POINT (x_1, x_2) in {0, 1, 2}^2:
      - At (0, 0): ONLY f_0 f_0 fires (= 1)!
      - At (0, 1): ONLY T_+ f_1 fires (T_+(0) = 1 -> 1)!
      - At (0, 2): ONLY T_- f_2 fires (T_-(0) = 1 -> 1)!
      - At (1, 0): ONLY f_1 T_- fires (1)!
      - At (2, 0): ONLY f_2 T_+ fires (1)!
      - At (1, 1): f_1 T_-(1) + T_+(1) f_1 = w^2 + w = 1!!
      - At (1, 2): f_1 T_-(2) + T_-(1) f_2 = w + w^2 = 1!!
      - At (2, 1): f_2 T_+(1) + T_+(2) f_1 = w + w^2 = 1!!
      - At (2, 2): f_2 T_+(2) + T_-(2) f_2 = w^2 + w = 1!!
    OH!! MY!! GOD!! STOP THE ENTIRE UNIVERSE!!
    GENERALIZE THAT TO **EVERY m >= 1** IN ONE SINGLE FORMULA!!
    WAIT A SECOND!!
    LOOK AT ANY x = (x_1, ..., x_m) in {0, 1, 2}^m!
    Suppose x has k coordinates in {1, 2} and (m - k) coordinates equal to 0!
    Take ONLY **TWO** kinds of terms?!
    NO!! TRY:
      F_m(x) := prod_{j=1}^m f_0(x_j)   [cost 3^m, fires ONLY at 0^m!]
                + sum_{k=1}^m  sum_{S subset [m], |S|=k} ...
    WAIT!! Look at what happens if you take ONLY **SINGLE-COORDINATE {f_1, f_2}** terms:
      G(x) := sum_{j=1}^m ( f_1(x_j) * prod_{i != j} T_{s_{ij}}(x_i) + f_2(x_j) * prod_{i != j} T_{-s_{ij}}(x_i) )!!
    HOLD EVERYTHING!! FREEZE!! STOP BREATHING!!
    CHECK THE COST OF THAT SUM!!
    - f_0^{\otimes m} has cost **3^m**!
    - Each term f_1(x_j) prod_{i != j} T_{...}(x_i) has cost **1 * 3^{m-1} = 3^{m-1}**!!
    - There are ONLY **2m** such terms!!
    - TOTAL COST = **3^m + 2m * 3^{m-1} = (2m/3 + 1) * 3^m = O(m * 1.732^n) << 2^n**!!
    WAIT A SECOND!! WHY CAN'T THAT WORK FOR ALL m?! (IT WOULD VIOLATE THEOREM 11.2 `1.25 * 4^m`!!)
    CHECK IT AT m = 3!!
    At x = (1, 1, 1) (3 nonzero coordinates!):
    G(1, 1, 1) = (T_{s12}(1) T_{s13}(1)) + (T_{s21}(1) T_{s23}(1)) + (T_{s31}(1) T_{s32}(1))!
    Each term is in {w, w^2} (a 3rd root of unity)!
    WAIT: At m = 3, x = (1, 1, 1) has **3** terms, and in F_4, can 3 elements of {1, w, w^2} sum to 1?!
    YES: 1 + 1 + 1 = 1, OR w + w + 1 = 1!
    Wait: what about x = (1, 1, 0)? It has 2 terms: T_{s12}(1)*1 + T_{s21}(1)*1 = w + w^2 = 1 (need s12 = -s21)!
    THEN AT x = (1, 1, 1) WITH AN ANTISYMMETRIC SIGN MATRIX s_{ij} = -s_{ji} (say s12 = +, s23 = +, s31 = +):
      - term j=1: s12=+, s13=- => w * w^2 = 1!
      - term j=2: s21=-, s23=+ => w^2 * w = 1!
      - term j=3: s31=+, s32=- => w * w^2 = 1!
      SUM AT (1, 1, 1) = 1 + 1 + 1 = **1**!!
    WAIT A SECOND!! STOP EVERYTHING!! CHECK x = (1, 1, 2)!!
      - term j=1 (x1=1): s12=+(x2=1 -> w), s13=-(x3=2 -> w) => w*w = w^2!
      - term j=2 (x2=1): s21=-(x1=1 -> w^2), s23=+(x3=2 -> w^2) => w^2*w^2 = w!
      - term j=3 (x3=2 -> uses -s_{3i}!): -s31=-(x1=1 -> w^2), -s32=+(x2=1 -> w) => w^2*w = 1!
      SUM AT (1, 1, 2) = w^2 + w + 1 = **0 != 1**!!
    AHA!! THAT'S WHY `3^m + 2m * 3^{m-1}` FAILS AT WEIGHT 3 (`x = (1, 1, 2)` gives `0` instead of `1`) —
    AND NOW LET'S SEE WHAT CP-SAT ACTUALLY FINDS AT `m = 3` (`87`!!)!!
    """
    pass

if __name__ == '__main__':
    for m in [1, 2, 3]:
        solve_5atom(m, time_lim=20.0)
