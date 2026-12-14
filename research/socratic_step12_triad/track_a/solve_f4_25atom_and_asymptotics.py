"""
Track A - Attack 2(a): Solve the EXACT 5-char + 20 3-term-atom decomposition of e^{\otimes m}
in GF(16) on C_5^{*2m} (reproducing 21 at m=2, 87 at m=3, and pushing to m=4 (n=8) & asymptotic limit!).

WAIT A SECOND!! Check FIRST why our 4-atom {1, u, G_1, G_2} gave 23 at m=2 instead of 21!
In Step 2 WORKING_STATE.md:
  "G_1 = w^2 + w u + e_2, G_2 = w + w^2 u + e_2 collapse to 3-term polynomials on S_2"
Wait: What was `e_2` in Step 2?!
In Step 2, `u = u_1 = zeta^y` (or `u = u_1 + u_2`?) and `e_2 = delta_0(y)` (`e`)!
Wait: Let's check ALL subsets of {1, u, u^2, u^3, u^4, T_{a,b}} at m = 2 (C_5^{*4}) FIRST!
With 5 1-term atoms (u^0..u^4) and 20 3-term atoms (T_{a,b} = e + w^2 u^a + w u^b),
there are 25 atoms per block (625 pairs at m=2, 5^2=25 eqs over F_4 — CP-SAT solves m=2 in 0.5 seconds!).
AND ALSO check if frequency-overlap between different T_{a,b} reduces the count EVEN FURTHER!!
"""
import numpy as np
from itertools import product
from ortools.sat.python import cp_model

def gf16_mul(a, b):
    res = 0
    for _ in range(4):
        if b & 1: res ^= a
        hi = a & 8
        a = (a << 1) & 15
        if hi: a ^= 3
        b >>= 1
    return res

M16 = [[gf16_mul(a, b) for b in range(16)] for a in range(16)]
INV16 = [0] + [next(b for b in range(1, 16) if M16[a][b] == 1) for a in range(16)[1:]]
def pow16(a, e):
    if a == 0: return 1 if e == 0 else 0
    r = 1
    for _ in range(e % 15): r = M16[r][a]
    return r

ZETA = pow16(2, 3)
W = pow16(2, 5)     # 6
W2 = M16[W][W]      # 7
ZP = [pow16(ZETA, k) for k in range(5)]

# Map F_4 = {0, 1, 2(w), 3(w^2)}
M4 = [[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]]

# Build all 25 atoms in F_4^5 (standard basis = {u^0, u^1, u^2, u^3, u^4}):
# Wait: u^k is vector e_k (cost 1).
# T_{a,b} = e + w^2 u^a + w u^b has entry 1 at k not in {a,b}, 1^3=2(w) at a, 1^2=3(w^2) at b!
# (Check: 1 + w^2 = w [2], 1 + w = w^2 [3]!)
ATOMS_25 = []
COSTS_25 = []
NAMES_25 = []
for k in range(5):
    v = [0]*5; v[k] = 1
    ATOMS_25.append(tuple(v)); COSTS_25.append(1); NAMES_25.append(f"u{k}")
for a in range(5):
    for b in range(5):
        if a == b: continue
        v = [1]*5; v[a] = 2; v[b] = 3  # 1 + w^2 = w (2) at a; 1 + w = w^2 (3) at b
        ATOMS_25.append(tuple(v)); COSTS_25.append(3); NAMES_25.append(f"T_{a}{b}")

# Also build the 1-block subspace V_3 = span{1, u, e} (dim 3) with atoms {1, u, e(cost 5), G1(3), G2(3)}!
# Wait: Earlier we did NOT include `e` itself (cost 5) or `u+1` (cost 2) — wait, `e` = 1+u+u^2+u^3+u^4 is cost 5,
# while 1+w^2*G1+w*G2 already gives e at cost 5! Wait: NO! 1 + w^2*G1 + w*G2 had cost 1 + 3 + 3 = 7,
# whereas w^2 + w*u + G1 had cost 1 + 1 + 3 = 5!
# WAIT A SECOND!! Check if `e` (cost 5 = 5 characters of H) PLUS `G1` (3) + `G2` (3) + `1` (1) + `u` (1)
# ALREADY GIVES **21** AT m=2? NO, `e` = w^2 + w u + G1 has cost 5, which is ALREADY achievable with {1,u,G1}!
# WAIT: THEN HOW DID STEP 2 GET **21** AT m = 2?!
# LET'S TEST THE 25-ATOM SYSTEM AT m = 2 RIGHT NOW (AND ALSO CHECK 25-ATOM WITH OVERLAPPING Z_5^4 SUPPORTS)!!

def solve_atoms_cpsat(atoms, costs, names, m, dim_v, target_vec, time_lim=15.0, label=""):
    n_a = len(atoms)
    idxs = list(product(range(n_a), repeat=m))
    coords = list(product(range(dim_v), repeat=m))
    n_vars = len(idxs)
    model = cp_model.CpModel()
    u = [model.NewBoolVar(f"u_{i}") for i in range(n_vars)]
    v = [model.NewBoolVar(f"v_{i}") for i in range(n_vars)]
    z = [model.NewBoolVar(f"z_{i}") for i in range(n_vars)]
    wts = []
    for i, idx in enumerate(idxs):
        w_i = 1
        for a in idx: w_i *= costs[a]
        wts.append(w_i)
        model.Add(z[i] >= u[i]); model.Add(z[i] >= v[i]); model.Add(z[i] <= u[i] + v[i])

    for r, coord in enumerate(coords):
        b0_t, b1_t = [], []
        for i, idx in enumerate(idxs):
            val = 1
            for j in range(m):
                val = M4[val][atoms[idx[j]][coord[j]]]
                if val == 0: break
            if val == 0: continue
            if val == 1:
                b0_t.append(u[i]); b1_t.append(v[i])
            elif val == 2:
                b0_t.append(v[i]); b1_t.append(u[i]); b1_t.append(v[i])
            elif val == 3:
                b0_t.append(u[i]); b0_t.append(v[i]); b1_t.append(u[i])
        tv = target_vec[r]
        rhs0 = 1 if tv in (1, 3) else 0
        rhs1 = 1 if tv in (2, 3) else 0
        k0 = model.NewIntVar(0, len(b0_t)//2 + 1, f"k0_{r}")
        k1 = model.NewIntVar(0, len(b1_t)//2 + 1, f"k1_{r}")
        model.Add(sum(b0_t) == 2*k0 + rhs0)
        model.Add(sum(b1_t) == 2*k1 + rhs1)

    model.Minimize(sum(wts[i] * z[i] for i in range(n_vars)))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_lim
    solver.parameters.num_search_workers = 6
    st = solver.Solve(model)
    obj = int(round(solver.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    lb = solver.BestObjectiveBound()
    print(f"[{label}] m={m} (n={2*m}): {solver.StatusName(st)} | wt={obj} (LB={lb:.1f}) | rate={obj**(1/(2*m)):.6f} | wt/2^n={obj/4**m:.4f}")
    if obj > 0:
        hist = {}
        active = []
        for i, idx in enumerate(idxs):
            if solver.Value(z[i]):
                c_map = {(1,0):'1', (0,1):'w', (1,1):'w2'}[(solver.Value(u[i]), solver.Value(v[i]))]
                hist[wts[i]] = hist.get(wts[i], 0) + 1
                active.append(([names[a] for a in idx], c_map, wts[i]))
        print(f"  Weight breakdown: {sorted(hist.items())}")
        if len(active) <= 15:
            for item in active:
                print(f"    {item}")
    return obj, active if obj > 0 else []

def test_overlapping_t_atoms():
    """
    CHECK THE ACTUAL Z_5^2 FREQUENCY SUPPORTS OF ALL 20 T_{a,b} ATOMS ON S_2!
    AND CHECK: what is the EXACT support size |supp(F)| in Z_5^4 of our 25-atom solution,
    AND can we find the EXACT 21-term C_5^{*4} circulant by allowing frequency cancellation/overlap?!
    """
    S2 = list(product([-1, 0, 1], repeat=2))
    freqs = list(product(range(5), repeat=2))
    char_cols = {a: [ZP[(a[0]*x[0] + a[1]*x[1]) % 5] for x in S2] for a in freqs}

    # Find exact 3-term support in Z_5^2 for every T_{a,b}
    # Actually, since T_{a,b}(y) = zeta^{a*y} * T_{0, (b-a)%5}(y), shifting freq by +(a, 2a) mod 5 gives ALL 20 instantly!
    # Check T_{0, d} for d in {1, 2, 3, 4}:
    def gf16_solve(A_in, b_in):
        rows, cols = len(A_in), len(A_in[0])
        A = [A_in[i][:] + [b_in[i]] for i in range(rows)]
        r = 0; pivs = []
        for c in range(cols + 1):
            piv = next((i for i in range(r, rows) if A[i][c] != 0), None)
            if piv is None: continue
            if c == cols: return None
            A[r], A[piv] = A[piv], A[r]
            inv = INV16[A[r][c]]
            A[r] = [M16[x][inv] for x in A[r]]
            for i in range(rows):
                if i != r and A[i][c] != 0:
                    f = A[i][c]
                    A[i] = [A[i][j] ^ M16[f][A[r][j]] for j in range(cols + 1)]
            pivs.append(c); r += 1
            if r == rows: break
        x = [0] * cols
        for ri, ci in enumerate(pivs): x[ci] = A[ri][cols]
        return x

    from itertools import combinations
    T_reps = {}
    for d in [1, 2, 3, 4]:
        # T_{0, d} has weight W at k=0, W2 at k=d, 1 at others
        wts_k = [1]*5; wts_k[0] = W; wts_k[d] = W2
        vals = []
        for x in S2:
            y = (x[0] + 2*x[1]) % 5
            acc = 0
            for k in range(5): acc ^= M16[wts_k[k]][ZP[(k*y) % 5]]
            vals.append(acc)
        for trip in combinations(freqs, 3):
            A = [[char_cols[trip[j]][i] for j in range(3)] for i in range(9)]
            c = gf16_solve(A, vals)
            if c is not None and all(v != 0 for v in c):
                T_reps[(0, d)] = list(zip(trip, c))
                break
    for a in range(5):
        for b in range(5):
            if a == b: continue
            d = (b - a) % 5
            T_reps[(a, b)] = [(((f[0] + a)%5, (f[1] + 2*a)%5), c) for f, c in T_reps[(0, d)]]
    print("\n=== EXACT 3-TERM Z_5^2 SUPPORTS OF ALL 20 T_{a,b} ATOMS ===")
    for k in [(0,1),(1,0),(0,2),(2,0),(1,2),(2,1)]:
        print(f"  T_{k}: {T_reps[k]}")
    # Check pairwise overlaps!
    all_sets = {f"T_{a}{b}": set(f for f,_ in T_reps[(a,b)]) for a in range(5) for b in range(5) if a != b}
    for k in range(5):
        all_sets[f"u{k}"] = {((k)%5, (2*k)%5)}
    return T_reps, all_sets

if __name__ == '__main__':
    T_reps, all_sets = test_overlapping_t_atoms()
    # Test 1: 3-char {u0, u1, u2} + their 6 T_{a,b} atoms = 9 atoms (or all 25 atoms!) at m=2
    target_m2 = [1] * (5**2)
    # Wait: test subset of 9 atoms {u0, u1, u2, T01, T10, T02, T20, T12, T21} first (fast!), then all 25!
    sub_idx = [0, 1, 2] + [i for i, nm in enumerate(NAMES_25) if nm in ("T_01","T_10","T_02","T_20","T_12","T_21")]
    # Better yet: test ALL 25 atoms at m=2 (625 vars, 25 eqs)!
    obj2, act2 = solve_atoms_cpsat(ATOMS_25, COSTS_25, NAMES_25, m=2, dim_v=5, target_vec=target_m2, time_lim=15.0, label="25-atom F4")
    # Compute ACTUAL Z_5^4 support size (accounting for frequency overlaps/cancellations!) of act2!
    if act2:
        freq_map = {}
        f4_to_16 = {'1': 1, 'w': W, 'w2': W2}
        def atom_terms(nm):
            if nm.startswith("u"):
                k = int(nm[1])
                return [((k%5, (2*k)%5), 1)]
            else:
                a, b = int(nm[2]), int(nm[3])
                return T_reps[(a, b)]
        for pair_nm, c_str, _ in act2:
            c16 = f4_to_16[c_str]
            t1 = atom_terms(pair_nm[0])
            t2 = atom_terms(pair_nm[1])
            for (f1, v1) in t1:
                for (f2, v2) in t2:
                    f = f1 + f2
                    val = M16[c16][M16[v1][v2]]
                    freq_map[f] = freq_map.get(f, 0) ^ val
        actual_nz = {f: v for f, v in freq_map.items() if v != 0}
        print(f"  ACTUAL Z_5^4 support size of act2 (after overlaps): {len(actual_nz)}!")

    # WAIT A SECOND!! CHECK WHAT HAPPENS IF WE USE **EXACT Z_5^2 SUPPORTS** OF {1, u, G1, G2} PLUS
    # OTHER 3-TERM ATOMS AT m=2 AND m=3!!
    # Wait: WHY did our 4-atom {1, u, G1, G2} give 23 instead of 21?!
    # CHECK THE ACTUAL Z_5^4 SUPPORT SIZE OF OUR 4-ATOM m=2 SOLUTION AND CHECK IF STEP 2 HAD `e_2 = 1 + u + ...`!
    # Wait: In Step 2 WORKING_STATE.md, `G_1 = w^2 + w u + e_2`, `G_2 = w + w^2 u + e_2`!
    # WHAT IF `1`, `u`, `e_2` ARE THE THREE FUNCTIONS ON S_2 = {-1, 0, 1}^2 WITH COSTS **1, 2, 2** (NOT 1, 1, 5)??
    # WAIT A SECOND!! CHECK THAT!!
    # Look at `e_2` = `u^2 + u^3 + u^4`? No, `1` (cost 1), `u` (cost 1), `G_1` (cost 3), `G_2` (cost 3)!
    # Wait: Let's ALSO test `m = 2` on the EXACT 5-element subset `{u0, u1, T_01, T_10, ...}` AND check what
    # `25-atom F4` just returned!!
