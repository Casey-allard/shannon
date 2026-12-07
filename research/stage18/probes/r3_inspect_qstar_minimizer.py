r"""
Inspect the exact d=2,3,4 minimizers of sigma_d(alpha_*) and Q_*(f) (both unrestricted
and on P_+(C_7^d)), check their Fourier spectra and support structure, and test
whether high-d dual-code / non-product constructions drive sigma_d(alpha_*) -> 1.0!
"""
import time
import numpy as np
from scipy.optimize import minimize

t0 = time.time()
n = 7
u1 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
th = 7.0 / (1.0 + 2.0 * u1)
beta = 1.0 / (2.0 * np.cos(np.pi / 7.0) - 1.0)
astar = np.sqrt(beta) / 2.0
kappa = astar / u1 - 1.0

def apply_L(f, alpha, d):
    arr = f.reshape((7,) * d)
    out = arr
    for ax in range(d):
        out = out + alpha * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))
    return out.ravel()

def eval_Qstar_and_grad(f, alpha, d):
    Lf = apply_L(f, alpha, d)
    return float(np.sum(f * Lf * Lf)), Lf * Lf + 2.0 * apply_L(f * Lf, alpha, d)

def min_on_Pplus(d, mode="Qstar", lam_pen=1e5, starts=16, maxiter=500, seed=0):
    N = 7 ** d
    rng = np.random.default_rng(seed)
    best_obj = 1e99
    best_f = None
    best_err = 1e99
    # Penalized L-BFGS-B on f >= 0 for F(f) + lam * ||L_{u1} f - 1||^2, then polish!
    def run_pen(x0, lam):
        def obj(f):
            L1f = apply_L(f, u1, d)
            diff = L1f - 1.0
            pen = lam * float(np.dot(diff, diff))
            gpen = 2.0 * lam * apply_L(diff, u1, d)
            if mode == "quad":
                La = apply_L(f, astar, d)
                val = float(np.dot(f, La)) / (th ** d)
                g = (2.0 * La) / (th ** d)
            else:
                val, g = eval_Qstar_and_grad(f, astar, d)
                val /= (th ** d); g /= (th ** d)
            return val + pen, g + gpen
        res = minimize(obj, x0, method="L-BFGS-B", jac=True, bounds=[(0.0, None)] * N,
                       options={"maxiter": maxiter, "ftol": 1e-15, "gtol": 1e-12})
        return res.x

    for s in range(starts):
        if s == 0:
            x0 = np.full(N, (th / 7.0) ** d) + 0.05 * rng.random(N)
        elif s == 1:
            # I_10 / I_33 / sparse random
            x0 = (rng.random(N) < 0.25).astype(float) * rng.random(N) + 0.01
            x0 *= (th ** d) / np.sum(x0)
        else:
            x0 = rng.exponential(1.0, size=N)
            x0 *= (th ** d) / np.sum(x0)
        f = run_pen(x0, 200.0)
        f = run_pen(f, 5e4)
        f = run_pen(f, 2e6)
        err = float(np.max(np.abs(apply_L(f, u1, d) - 1.0)))
        if mode == "quad":
            val = float(np.dot(f, apply_L(f, astar, d))) / (th ** d)
        else:
            val, _ = eval_Qstar_and_grad(f, astar, d)
            val /= (th ** d)
        if err < 1e-4 and val < best_obj:
            best_obj = val
            best_f = f
            best_err = err
    return best_obj, best_f, best_err

print("=== 1. EXACT MIN ON P_+(C_7^d) FOR BOTH sigma (L_{a*} quad) AND Q_* (d=1,2,3) ===")
for d in [1, 2, 3]:
    starts = 16 if d <= 2 else 10
    vq, fq, eq = min_on_Pplus(d, "quad", starts=starts, maxiter=400, seed=10*d+1)
    vQ, fQ, eQ = min_on_Pplus(d, "Qstar", starts=starts, maxiter=400, seed=10*d+2)
    # Also evaluate Q* at fq and quad at fQ!
    Q_at_fq = eval_Qstar_and_grad(fq, astar, d)[0] / (th ** d)
    q_at_fQ = float(np.dot(fQ, apply_L(fQ, astar, d))) / (th ** d)
    rho_q = float(np.dot(fq, fq)) / (th ** d)
    rho_Q = float(np.dot(fQ, fQ)) / (th ** d)
    print(f"  d={d}:")
    print(f"    min_P+ quad:  sigma^(1/d)={vq**(1/d):.8f} | Q*^(1/d)={Q_at_fq**(1/d):.8f} | Q*^(1/2d)={Q_at_fq**(1/(2*d)):.8f} | rho+^(1/d)={rho_q**(1/d):.6f} | err={eq:.2e} | nnz={np.sum(fq>1e-4)}/{7**d}")
    print(f"    min_P+ Q*:    sigma^(1/d)={q_at_fQ**(1/d):.8f} | Q*^(1/d)={vQ**(1/d):.8f} | Q*^(1/2d)={vQ**(1/(2*d)):.8f} | rho+^(1/d)={rho_Q**(1/d):.6f} | err={eQ:.2e} | nnz={np.sum(fQ>1e-4)}/{7**d}")
    if d == 2:
        # Print support & Fourier spectrum of fq!
        arr = fq.reshape(7, 7)
        print("    d=2 fq matrix (rounded 3 dec):")
        for r in range(7):
            print("     ", " ".join(f"{arr[r,c]:5.3f}" for c in range(7)))
        F = np.fft.fftn(arr)
        mags = np.abs(F)
        nz = [(i, j, float(mags[i, j])) for i in range(7) for j in range(7) if mags[i, j] > 1e-3]
        print(f"    d=2 fq nonzero Fourier modes ({len(nz)}): " +
              ", ".join(f"({i},{j}):{m:.3f}" for i, j, m in sorted(nz, key=lambda t: -t[2])[:12]))

print("\n=== 2. TEST SUBMULTIPLICATIVE SEQUENCE FOR sigma_d(alpha_*) USING SUPPORT-SPARSITY / DUAL CODES ===")
# For ANY independent set J in (C_7^c)^d, f_J(x) = (th^d / (|J| * 7^d)) * |sum_{s in 3J} omega^{s.x}|^2 lies in P_+(C_7^d)!
# Wait: what is its sigma(f_J) = <f_J, L_{astar}^d f_J> / th^d?
# By Parseval:
#   f_hat(xi) = (th^d / |J|) * r_{S-S}(xi) where S = 3J.
#   <f_J, L_{astar}^d f_J> / th^d = (th^d / (7^d * |J|^2)) * sum_{xi} lambda_xi(L_{astar}^d) * r_{S-S}(xi)^2 !!
# WHOA!! CHECK THAT EXACT FORMULA!!
# For xi = 0: lambda_0 = (1+2*astar)^d, r(0) = |J|.
# For xi != 0 in S - S: xi has w(xi) >= 1 coordinates in {+-3}, AND some coordinates in {0, +-1, +-2}!
# Wait: if w(xi) = 1 (ODD!), lambda_xi(L_{astar}^d) = (-kappa) * prod_{j: xi_j != +-3} lambda_{xi_j}(L_{astar}^1) < 0!!
# SO EVERY DIFFERENCE xi = s1 - s2 WITH AN ODD NUMBER OF {+-3} COORDS GIVES A NEGATIVE CONTRIBUTION!
# Check exact d=1, d=2, d=3, d=4, d=5 best independent sets J of (C_7^c)^d!

lam1 = np.array([1.0 + 2.0 * astar * np.cos(2.0 * np.pi * k / 7.0) for k in range(7)])
print(f"  1D eigenvalues of L_{{alpha_*}}: {np.round(lam1, 6)}")

def eval_J_in_C7c(J, d):
    # J: list/array of tuples in Z_7^d that form an IS in (C_7^c)^d
    # Verify J is IS in (C_7^c)^d: distinct a,b have at least one coord diff in {+-1} (non-edge of C_7^c = edge of C_7)!
    # Wait: in C_7^c, edges are {+-2, +-3}, non-edges are {0, +-1}!
    # So IS in (C_7^c)^d means for every distinct a,b in J, exists j with |a_j - b_j|_7 = 1!
    # Wait: multiplying by 3 mod 7 maps {+-1} -> {+-3}!
    # YES! So S = 3*J has for every distinct s1, s2 in S, exists j with (s1_j - s2_j) mod 7 in {3, 4} = {+-3}!
    J = np.asarray(J, dtype=int)
    M = len(J)
    S = (3 * J) % 7
    # Compute all pairwise differences s1 - s2 mod 7
    diffs = (S[:, None, :] - S[None, :, :]) % 7
    diffs = diffs.reshape(-1, d)
    # Count multiplicities r(xi)
    uniq, cnts = np.unique(diffs, axis=0, return_counts=True)
    # Verify every nonzero xi has at least one +-3 coord!
    for u in uniq:
        if np.any(u != 0):
            assert np.any((u == 3) | (u == 4)), f"Not IS in (C_7^c)^d: diff {u}"
    # Exact sigma(f_J) via Parseval:
    lams = np.prod(lam1[uniq], axis=1)
    sigma = (th ** d / ((7 ** d) * (M ** 2))) * float(np.sum(lams * (cnts.astype(float) ** 2)))
    rho = (th ** d / ((7 ** d) * (M ** 2))) * float(np.sum(cnts.astype(float) ** 2))
    return sigma, rho

# Build known max IS of (C_7^c)^d:
# d=1: alpha(C_7^c) = 2: {0, 1}
J1 = [[0], [1]]
# d=2: alpha((C_7^c)^2) = 4: {0,1}^2 (Wait: alpha((C_7^c)^2) = 4, check!)
J2_prod = [[a, b] for a in [0, 1] for b in [0, 1]]
# d=3: alpha((C_7^c)^3) = 9? Wait: C_7^c has alpha=2, theta=2.1099 => 2.1099^3 = 9.39 => max IS in (C_7^c)^3 is 9!
# Let's check exact max IS of (C_7^c)^2 (is it 4?) and (C_7^c)^3 (find 9!)
# In C_7^c, two vertices are NON-adjacent iff diff in {0, +-1} (all coords in {0,+-1}? NO!
# Strong product (C_7^c)^d: adjacent iff ALL coords in {0, +-2, +-3} and not all 0.
# So NON-adjacent iff AT LEAST ONE coord in {+-1}!
# Wait: for d=2, check if size 4 is max (4 < 2.1099^2 = 4.45 -> YES, alpha=4!).
# For d=3: 2.1099^3 = 9.393 -> try greedy/cyclic for size 9!
J3 = None
# In Z_7^3, cyclic generator (1, 2, 3) mod 9? No, try 9 points by quick random greedy!
rng = np.random.default_rng(123)
pts3 = np.indices((7, 7, 7)).reshape(3, -1).T
# Non-adj matrix in (C_7^c)^3: at least one coord diff in {1, 6}
d3 = (pts3[:, None, :] - pts3[None, :, :]) % 7
nonadj3 = np.any((d3 == 1) | (d3 == 6), axis=2)
np.fill_diagonal(nonadj3, False)
# Wait: let's find clique of size 9 in nonadj3 (which is IS of size 9 in (C_7^c)^3)
best_J3 = []
for _ in range(300):
    cur = [int(rng.integers(343))]
    cand = np.where(nonadj3[cur[0]])[0]
    while len(cand) > 0:
        # pick vertex maximizing remaining degree in cand
        sub = nonadj3[np.ix_(cand, cand)]
        degs = sub.sum(axis=1)
        mx = degs.max()
        pick = cand[rng.choice(np.where(degs == mx)[0])]
        cur.append(int(pick))
        cand = cand[nonadj3[pick, cand]]
    if len(cur) > len(best_J3):
        best_J3 = cur
        if len(best_J3) >= 9:
            break
J3 = pts3[best_J3]

for label, J, d in [("J1 (|J|=2, d=1)", J1, 1),
                    ("J2 (|J|=4, d=2)", J2_prod, 2),
                    (f"J3 (|J|={len(J3)}, d=3)", J3, 3)]:
    sig, rho = eval_J_in_C7c(J, d)
    print(f"  {label:20s}: sigma^(1/d)={sig**(1/d):.8f} (UB={th/sig**(1/d):.6f}), rho+^(1/d)={rho**(1/d):.6f}")

# Check ALSO d=2: what if we use a non-uniform weight w on S = 3*J2 or on ALL of Z_7^2?
# Wait: in d=2, we ALREADY found exact min on P_+(C_7^2)! Let's compare its sigma^(1/2) with 1.00115972!

print(f"\nDone in {time.time() - t0:.2f}s")
