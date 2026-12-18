r"""
Stage 37 — Half I CRITICAL TEST:
Test INDEFINITE Whole-Cube (F: B -> R signed, m=1, r=|B|, AND general B subset Z_q^2)
on C_5^2 and C_7^2!

Specifically:
1. Check Q1_ratio = (F^T W_B F) / (w_0^2 / |B|) on C_5^2 and C_7^2 for stars, paths,
   neighborhoods, and greedy/random subsets B of Z_q^2!
   Remember: if Q1_ratio < 1.0, then the Rank-Trace inequality
     sum_u beta(u) p_I(u) >= (1/|B|) p_I(0)
   is STRICTLY VIOLATED by the Lovasz primal X^{\otimes 2}!!
2. Whenever Q1_ratio < 1.0 (or for top B's), solve the EXACT LP over all real symmetric
   g: Z_q^2 -> R (non-edges <= 0, (g_hat * beta)(u) >= beta(u) for all u) to get the
   TRUE, RIGOROUS, CERTIFICATE-BACKED upper bound on alpha(C_q^{\boxtimes 2})!
   Compare directly against theta(C_5)^2 = 5.0 and theta(C_7)^2 = 11.006916!!
"""
import numpy as np
from scipy.optimize import linprog

def lovasz_w_Cq(q):
    th = q * np.cos(np.pi / q) / (1.0 + np.cos(np.pi / q))
    w = np.zeros(q)
    w[0] = th / q
    k = (q - 1) // 2
    w[k] = (1.0 - w[0]) / 2.0
    w[q - k] = (1.0 - w[0]) / 2.0
    return th, w

def build_W_n2(q):
    th, w1 = lovasz_w_Cq(q)
    N = q * q
    w2 = np.zeros(N)
    for a in range(q):
        for b in range(q):
            w2[a * q + b] = w1[a] * w1[b]
    W = np.zeros((N, N))
    for i in range(N):
        a1, b1 = divmod(i, q)
        for j in range(N):
            a2, b2 = divmod(j, q)
            W[i, j] = w2[((a1 - a2) % q) * q + ((b1 - b2) % q)]
    return th**2, w2, W

def q1_opt_for_B(W, w0_sq, B):
    r = len(B)
    WB = W[np.ix_(B, B)]
    evals, evecs = np.linalg.eigh(WB)
    ones = np.ones(r)
    null_mask = evals < 1e-12
    if np.any(null_mask):
        proj_null = evecs[:, null_mask].T @ ones
        if np.linalg.norm(proj_null) > 1e-9:
            v = evecs[:, null_mask] @ proj_null
            F_opt = v / np.sum(v)
            val = float(F_opt @ WB @ F_opt)
            return val / (w0_sq / r), F_opt
        invWB = evecs[:, ~null_mask] @ np.diag(1.0 / evals[~null_mask]) @ evecs[:, ~null_mask].T
        F_opt = invWB @ ones
    else:
        F_opt = np.linalg.solve(WB, ones)
    F_opt /= np.sum(F_opt)
    val = float(F_opt @ WB @ F_opt)
    return val / (w0_sq / r), F_opt

def solve_exact_g_LP_n2(q, beta_2d):
    """
    Exact LP over all real functions g: Z_q^2 -> R with g(-x) = g(x) (no symmetry assumed beyond evenness!):
      minimize g(0)
      subject to:
        g(x) <= 0  for all non-edges x (i.e. x != 0 and max(|x1|_q, |x2|_q) >= 2)
        (1/q^2) sum_x g(x) K(x) cos(2pi (u.x) / q) >= beta(u)   for all u in Z_q^2
    Note: K(x) = sum_u beta(u) cos(2pi (u.x)/q) >= 0 (if beta is symmetric; wait, F might not be symmetric!
    If F is real but not symmetric, beta(-u) = beta(u) STILL HOLDS because
      beta(u) = sum_S F(S) F(S - u) = sum_{S'} F(S' + u) F(S') = beta(-u)!!
    So K(x) = |f(x)|^2 is ALWAYS real, nonnegative, AND even K(-x) = K(x)!!).
    """
    N = q * q
    # Build 2D DFT cosine matrix
    coords = np.array([(i // q, i % q) for i in range(N)])
    dots = (coords @ coords.T) % q
    C = np.cos(2.0 * np.pi * dots / q)  # C[x, u]
    K = C @ beta_2d
    assert np.min(K) >= -1e-8, f"K negative: {np.min(K)}"

    # Pair each x with -x mod q to halve variables (g(-x) = g(x))
    rep_map = {}
    reps = []
    for idx in range(N):
        a, b = divmod(idx, q)
        neg_idx = ((-a) % q) * q + ((-b) % q)
        canon = min(idx, neg_idx)
        if canon not in rep_map:
            rep_map[canon] = len(reps)
            reps.append((canon, neg_idx))
    nvars = len(reps)
    c_obj = np.zeros(nvars)
    c_obj[rep_map[0]] = 1.0

    bounds = []
    for canon, neg_idx in reps:
        a, b = divmod(canon, q)
        da = min(a, q - a)
        db = min(b, q - b)
        if canon == 0 or (da <= 1 and db <= 1):
            bounds.append((None, None))  # 0 or edge: unconstrained!
        else:
            bounds.append((None, 0.0))   # non-edge: g(x) <= 0!

    # Constraints for each unique u pair (since both sides are even in u!)
    A_ub = np.zeros((nvars, nvars))
    b_ub = np.zeros(nvars)
    for row, (u_canon, _) in enumerate(reps):
        b_ub[row] = -beta_2d[u_canon]
        for col, (x_canon, x_neg) in enumerate(reps):
            if x_canon == x_neg:
                A_ub[row, col] = -K[x_canon] * C[x_canon, u_canon] / N
            else:
                A_ub[row, col] = -(K[x_canon] * C[x_canon, u_canon] + K[x_neg] * C[x_neg, u_canon]) / N

    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    if res.success:
        return res.fun, res.x, K
    return np.inf, None, K

def run_test(q):
    th2, w2, W = build_W_n2(q)
    w0_sq = w2[0]
    N = q * q
    step = (q - 1) // 2
    print(f"\n================ C_{q}^2 (N={N}, theta^2={th2:.6f}) ================")

    # Build structured candidate subsets B in Z_q^2
    candidates = {}
    idx = lambda a, b: (a % q) * q + (b % q)

    # 1. Center + 4 axis step-neighbors (plus-sign star in step graph!)
    candidates["plus5"] = [idx(0,0), idx(step,0), idx(-step,0), idx(0,step), idx(0,-step)]
    # 2. 3x3 step-neighborhood
    candidates["box3x3_step"] = [idx(i*step, j*step) for i in (-1,0,1) for j in (-1,0,1)]
    # 3. 1D step-line of length 3, 4, 5
    for L in [3, 4, 5]:
        candidates[f"line_{L}"] = [idx(i*step, 0) for i in range(L)]
    # 4. Pure independent-set-like stars? Check subsets of size 3..15!
    # 5. Center + 3 axis step-neighbors
    candidates["T4"] = [idx(0,0), idx(step,0), idx(-step,0), idx(0,step)]
    # 6. Center + 2 axis step-neighbors + 1 diagonal?
    candidates["cross_diag5"] = [idx(0,0), idx(step,step), idx(step,-step), idx(-step,step), idx(-step,-step)]
    # 7. Center + 4 axis + 4 diag? (same as box3x3_step)
    # 8. Subsets where we GREEDILY minimize Q1_ratio!
    for name, B in candidates.items():
        B = sorted(set(B))
        ratio, F_opt = q1_opt_for_B(W, w0_sq, B)
        F_full = np.zeros(N)
        for k, s in enumerate(B):
            F_full[s] = F_opt[k]
        # compute beta_2d
        beta = np.zeros(N)
        for u in range(N):
            ua, ub = divmod(u, q)
            s = 0.0
            for x in B:
                xa, xb = divmod(x, q)
                y = ((xa - ua) % q) * q + ((xb - ub) % q)
                s += F_full[x] * F_full[y]
            beta[u] = s
        g0, _, _ = solve_exact_g_LP_n2(q, beta)
        wc = g0 * len(B)
        print(f"  {name:15s} (|B|={len(B):2d}): Q1_ratio={ratio:.6f} | LP_WC={wc:.6f} (vs th^2={th2:.6f}) | min(F)={np.min(F_opt):+.3f}")

    # Random + greedy search for MINIMUM Q1_ratio across ALL sizes |B|=2..20!
    rng = np.random.default_rng(123)
    best_q1 = np.inf
    best_B = None
    best_F = None
    for trial in range(400):
        r = int(rng.integers(2, 22))
        B = sorted(rng.choice(N, size=r, replace=False).tolist())
        # Greedy local 1-swap / add / drop to minimize Q1_ratio
        ratio, F_opt = q1_opt_for_B(W, w0_sq, B)
        for _ in range(15):
            improved = False
            # try adding or removing one element
            B_set = set(B)
            # sample 15 candidates
            for v in rng.choice(N, size=15, replace=False):
                v = int(v)
                if v in B_set and len(B) > 2:
                    B_new = sorted(B_set - {v})
                elif v not in B_set and len(B) < 25:
                    B_new = sorted(B_set | {v})
                else:
                    continue
                r_new, F_new = q1_opt_for_B(W, w0_sq, B_new)
                if r_new < ratio - 1e-9:
                    B, ratio, F_opt = B_new, r_new, F_new
                    improved = True
                    break
            if not improved:
                break
        if ratio < best_q1:
            best_q1 = ratio
            best_B = B
            best_F = F_opt
    print(f"\n  [GREEDY SEARCH over Z_{q}^2] Global min Q1_ratio = {best_q1:.8f} at |B|={len(best_B)}")
    print(f"    B={[(s//q, s%q) for s in best_B]}")
    print(f"    F={np.round(best_F, 4)}")
    F_full = np.zeros(N)
    for k, s in enumerate(best_B):
        F_full[s] = best_F[k]
    beta = np.zeros(N)
    for u in range(N):
        ua, ub = divmod(u, q)
        beta[u] = sum(F_full[x] * F_full[((x//q - ua)%q)*q + ((x%q - ub)%q)] for x in best_B)
    g0, _, _ = solve_exact_g_LP_n2(q, beta)
    print(f"    EXACT LP_WC at min-Q1 B = {g0 * len(best_B):.6f} (vs theta^2={th2:.6f})")

    # ALSO test exact Q1_ratio for step-neighborhoods where we deliberately EXCLUDE diagonals?
    # Wait: in plus5, (step,0) - (0,step) = (step, -step) DOES have weight w_3^2!
    # What about a TRUE independent-leaf star in W_2? Does ANY vertex in W_2 have 3+ pairwise-nonadjacent neighbors?!
    # Check! Neighbors of (0,0) in W_2 are {(±step, 0), (0, ±step), (±step, ±step)}.
    # Let's find maximum independent set in the neighborhood of (0,0) in W_2!
    nbrs = [u for u in range(1, N) if w2[u] > 1e-12]
    print(f"    #nonzero neighbors of (0,0) in W_2 = {len(nbrs)}")

if __name__ == "__main__":
    run_test(5)
    run_test(7)
