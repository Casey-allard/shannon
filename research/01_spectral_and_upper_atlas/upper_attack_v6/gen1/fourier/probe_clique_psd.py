#!/usr/bin/env python3
"""Quick LP test: Clique-constrained PSD autocorrelation bound on C5^d and C7^d."""
import numpy as np
from scipy.optimize import linprog
import itertools

def solve_clique_psd_lp(n, d):
    """
    Maximize sum_x r(x) over r: Z_n^d -> R_+ subject to:
      r(0) = 1
      r(x) = 0 for x in {0, 1, n-1}^d \ {0}
      r(x) = r(-x) (symmetric)
      hat{r}(w) >= 0 for all w in Z_n^d
      (r * 1_{0,1}^d)(x) <= 1 for all x in Z_n^d
    Exploit symmetry under coordinate permutations and coordinate sign flips (B_d)
    so it's tiny even for d=3,4!
    """
    # Orbit representatives of Z_n^d under B_d (permutations + sign flips):
    # Each coordinate has canonical abs value in 0..(n//2).
    # An orbit is determined by the sorted tuple of abs values!
    half = n // 2
    # Wait: the clique constraint sum_{b in {0,1}^d} r(x - b) <= 1 is invariant under
    # coordinate permutations and reflection x -> -x + 1, NOT individual sign flips?
    # Actually, r itself is optimal when B_d-invariant! Because if r is feasible,
    # its B_d-average is ALSO feasible!
    # CHECK: If r satisfies sum_{b in {0,1}^d} r(x-b) <= 1 for ALL x, then for any sign flip s_j:
    # replacing coord j by -x_j maps {0,1} to {0,-1}, which is just a shift by -e_j of {0,1}!
    # YES! Because for ANY x, {x_j, x_j-1} under negation is {-x_j, -x_j+1} = {(-x_j+1)-1, (-x_j+1)}!
    # So the set of ALL cliques {u + {0,1}^d} IS B_d-invariant!
    # Therefore, by convexity, there is ALWAYS a B_d-invariant optimal r!
    orbits = list(itertools.combinations_with_replacement(range(half + 1), d))
    orb_idx = {o: i for i, o in enumerate(orbits)}
    num_orb = len(orbits)

    # Map every point in Z_n^d to its orbit index
    pts = np.array(list(itertools.product(range(n), repeat=d)), dtype=np.int64)
    N = len(pts)
    abs_pts = np.minimum(pts, n - pts)
    abs_sorted = np.sort(abs_pts, axis=1)
    pt_to_orb = np.array([orb_idx[tuple(row)] for row in abs_sorted], dtype=np.int64)
    orb_sizes = np.bincount(pt_to_orb, minlength=num_orb).astype(np.float64)

    # Build real DFT matrix compressed to orbits: hat{r}(w) = sum_orb M[w_orb, x_orb] r[x_orb]
    # Because r is B_d-invariant, hat{r} is also B_d-invariant!
    # Pick one representative w for each orbit
    M_dft = np.zeros((num_orb, num_orb), dtype=np.float64)
    for wi, w_orb in enumerate(orbits):
        w = np.array(w_orb, dtype=np.float64)
        phases = np.cos(2.0 * np.pi * (pts @ w) / n)
        for oi in range(num_orb):
            M_dft[wi, oi] = np.sum(phases[pt_to_orb == oi])

    # Build clique constraint matrix: for each clique center u (modulo B_d? No, u in {0..n-1}^d
    # modulo permutations and coord-wise u_j <-> (n + 1 - u_j) mod n, i.e., pairs {u_j, u_j-1}
    # modulo sign flips: the 2-element set {u_j, u_j-1} has canonical type determined by
    # {abs(u_j), abs(u_j-1)}!
    # For n=7: pairs are {0,1}, {1,2}, {2,3}, {3,3}! (4 types!)
    # For n=5: pairs are {0,1}, {1,2}, {2,2}! (3 types!)
    # Let's just generate unique rows over representative u_j in 0..half (since u_j=0->{0,6}={0,1},
    # u_j=1->{1,0}, u_j=2->{2,1}, u_j=3->{3,2}, u_j=4->{4,3}={3,3} for n=7).
    # So u_j in {1, 2, ..., (n+1)//2} covers ALL pair types!
    pair_reps = list(range(1, (n + 1) // 2 + 1))
    clique_types = list(itertools.combinations_with_replacement(pair_reps, d))
    M_clq = np.zeros((len(clique_types), num_orb), dtype=np.float64)
    shifts = np.array(list(itertools.product([0, 1], repeat=d)), dtype=np.int64)
    for ci, u in enumerate(clique_types):
        u_arr = np.array(u, dtype=np.int64)
        clq_pts = (u_arr - shifts) % n
        clq_abs = np.sort(np.minimum(clq_pts, n - clq_pts), axis=1)
        for row in clq_abs:
            M_clq[ci, orb_idx[tuple(row)]] += 1.0

    # Variables: r_orb >= 0
    # Fix r[0,...,0] = 1, and r[orb] = 0 if max(orb) <= 1 and orb != (0,...,0)
    bounds = []
    for o in orbits:
        if all(c == 0 for c in o):
            bounds.append((1.0, 1.0))
        elif max(o) <= 1:
            bounds.append((0.0, 0.0))
        else:
            bounds.append((0.0, 1.0))

    # Inequalities: -M_dft @ r <= 0  and  M_clq @ r <= 1
    A_ub = np.vstack([-M_dft, M_clq])
    b_ub = np.concatenate([np.zeros(num_orb), np.ones(len(clique_types))])
    c = -orb_sizes  # maximize orb_sizes @ r

    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    val = -res.fun
    # Also solve WITHOUT clique constraint (pure Schrijver theta')
    res_no = linprog(c, A_ub=-M_dft, b_ub=np.zeros(num_orb), bounds=bounds, method="highs")
    val_no = -res_no.fun
    print(f"C_{n}^{d}: orb={num_orb:3d}, clq={len(clique_types):3d} | "
          f"theta'={val_no:10.6f} (^{1/d:.2f}={val_no**(1/d):.6f}) | "
          f"clq-PSD={val:10.6f} (^{1/d:.2f}={val**(1/d):.6f})")

for d in [1, 2, 3, 4]:
    solve_clique_psd_lp(5, d)
for d in [1, 2, 3, 4, 5]:
    solve_clique_psd_lp(7, d)
