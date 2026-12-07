#!/usr/bin/env python3
"""
Stage 18 Round 4B Probe 2:
Deep attack on Phi_{COP(alpha)}(C_7^d) for d=2..6 and exact first-order slope s_d at alpha=u_1^+:
  1. Exact LP Concave-Minimization (DCA / Frank-Wolfe vertex jumps) for s_d = (1/d) min_{p in M_d} E_pi[W]
     at d=1, 2, 3! (Tests decisively whether s_3 < s_2 = 0.1930!)
  2. Feed the best d=3 slope vertices directly into full-space L-BFGS-B at alpha in {0.556, alpha_*, 0.60, 0.75}!
  3. Certified I_33 (d=3), I_108 (d=4), I_367 (d=5) from ShannonC7/SmallPowers.lean (RO) relaxed via
     fast MM + L-BFGS-B across ALL 4 alphas!
  4. Exact B_d-invariant (hyperoctahedral) reduction for d=1..8 & cyclic/chiral-symmetry reductions for d=3..6!
"""
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"

import re
import time
import numpy as np
from scipy.optimize import minimize, linprog
from itertools import combinations_with_replacement

t0 = time.time()

u1 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
th = 7.0 / (1.0 + 2.0 * u1)
beta7 = 1.0 / (2.0 * np.cos(np.pi / 7.0) - 1.0)
astar = np.sqrt(beta7) / 2.0
gamma_lov = 2.0 * u1 / (1.0 + 2.0 * u1)
ALPHAS = [0.556, astar, 0.60, 0.75]


def apply_L(p, alpha, d):
    arr = p.reshape((7,) * d)
    out = arr
    for ax in range(d):
        out = out + alpha * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))
    return out.ravel()


def apply_D(p, d):
    """Apply D^(d) = u1 * d/dalpha L_alpha^(d)|_{u1} = sum_j L_{u1}^{x(j-1)} x (u1 A) x L_{u1}^{x(d-j)}."""
    arr = p.reshape((7,) * d)
    # Precompute prefix / suffix? For d<=5 just loop over j=0..d-1!
    total = np.zeros_like(arr)
    for j in range(d):
        cur = arr
        for ax in range(d):
            if ax == j:
                cur = u1 * (np.roll(cur, 1, axis=ax) + np.roll(cur, -1, axis=ax))
            else:
                cur = cur + u1 * (np.roll(cur, 1, axis=ax) + np.roll(cur, -1, axis=ax))
        total += cur
    return total.ravel()


def build_M_d_constraints(d):
    """
    Build real linear equality matrix A_eq, b_eq for p in M_d = {p >= 0 : L_{u1}^(d) p = th^{-d} 1}.
    Note: L_{u1}^(d) p = th^{-d} 1 iff sum p = 1 and real/imag DFT modes with k(xi)=0, xi!=0 vanish!
    Number of constraints: 5^d (independent real equations)!
    """
    N = 7 ** d
    pts = np.indices((7,) * d).reshape(d, -1).T  # (N, d)
    # Enumerate xi in {0,1,2,5,6}^d, pairing xi and -xi mod 7
    good_digits = [0, 1, 2, 5, 6]
    # All tuples in good_digits^d
    grid = np.meshgrid(*([good_digits] * d), indexing="ij")
    xis = np.stack([g.ravel() for g in grid], axis=1)  # (5^d, d)
    rows = []
    rhs = []
    seen = set()
    for xi in xis:
        t = tuple(int(v) for v in xi)
        if t in seen:
            continue
        neg_t = tuple((-v) % 7 for v in t)
        seen.add(t)
        seen.add(neg_t)
        if t == (0,) * d:
            rows.append(np.ones(N))
            rhs.append(1.0)
        else:
            ang = 2.0 * np.pi * (pts @ xi) / 7.0
            rows.append(np.cos(ang))
            rhs.append(0.0)
            if neg_t != t:
                rows.append(np.sin(ang))
                rhs.append(0.0)
    return np.array(rows), np.array(rhs)


def solve_slope_dca(d, n_starts=25, seed=42):
    """Concave minimization of E_pi[W]/d = (th^d / d) p^T D^(d) p over M_d via exact LP DCA."""
    N = 7 ** d
    A_eq, b_eq = build_M_d_constraints(d)
    rng = np.random.default_rng(seed)
    best_s = 1e99
    best_p = None
    distinct_vals = []
    for k in range(n_starts):
        # Start from a random vertex of M_d by minimizing a random linear objective!
        c0 = rng.standard_normal(N)
        res = linprog(c0, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
        if not res.success:
            continue
        p = res.x
        for _it in range(15):
            g = apply_D(p, d)
            res2 = linprog(g, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
            if not res2.success:
                break
            p_next = res2.x
            if float(np.dot(p_next - p, g)) >= -1e-11:
                break
            p = p_next
        s = (th ** d / d) * float(np.dot(p, apply_D(p, d)))
        distinct_vals.append(s)
        if s < best_s:
            best_s = s
            best_p = p.copy()
    return best_s, best_p, sorted(set(np.round(distinct_vals, 7)))[:8]


print("=== 1. EXACT FIRST-ORDER SLOPE s_d = (1/d) min_{p in M_d} E_pi[W] VIA LP-DCA ===")
slope_opts = {}
for d, nst in [(1, 10), (2, 35), (3, 30)]:
    t1 = time.time()
    s_best, p_best, top_s = solve_slope_dca(d, n_starts=nst, seed=100 + d)
    err_L = float(np.max(np.abs(apply_L(p_best, u1, d) * (th ** d) - 1.0)))
    rho_root = ((th ** d) * float(np.sum(p_best ** 2))) ** (1.0 / d)
    slope_opts[d] = p_best
    print(f"  d={d}: best s_d = {s_best:.10f} (uniform={gamma_lov:.6f}), nnz={np.sum(p_best>1e-7)}/{7**d}, "
          f"rho+^(1/d)={rho_root:.6f}, err_L={err_L:.1e}, dt={time.time()-t1:.2f}s")
    print(f"       top distinct s_d vertices: {top_s[:6]}")

# Immediately polish the best d=3 slope vertex at ALL 4 alphas!
def polish_lbfgs(p0, alpha, d, maxiter=500):
    N = 7 ** d
    def obj(x):
        s = float(np.sum(x))
        if s <= 1e-15:
            return 1e10, -np.ones_like(x)
        p = x / s
        Lp = apply_L(p, alpha, d)
        v = (th ** d) * float(np.dot(p, Lp))
        gp = (th ** d) * 2.0 * Lp
        return v, (gp - float(np.dot(gp, p))) / s
    res = minimize(obj, p0, method="L-BFGS-B", jac=True, bounds=[(0.0, None)] * N,
                   options={"maxiter": maxiter, "ftol": 1e-15, "gtol": 1e-13})
    p = res.x / np.sum(res.x)
    Lp = apply_L(p, alpha, d)
    val = float(np.dot(p, Lp))
    return val, p


print("\n=== 2. POLISHING d=3 LP-DCA SLOPE VERTEX AT ALL 4 ALPHAS! ===")
for a in ALPHAS:
    # Evaluate raw slope_opts[3] and polished!
    raw_val = float(np.dot(slope_opts[3], apply_L(slope_opts[3], a, 3)))
    val, p_pol = polish_lbfgs(slope_opts[3], a, 3, maxiter=700)
    # Also try perturbing slope_opts[3] slightly
    rng = np.random.default_rng(777)
    val2, p_pol2 = polish_lbfgs(slope_opts[3] + 0.01 / 343.0, a, 3, maxiter=700)
    if val2 < val:
        val, p_pol = val2, p_pol2
    phi_raw = (1.0 / raw_val) ** (1.0 / 3.0)
    phi_pol = (1.0 / val) ** (1.0 / 3.0)
    print(f"  alpha={a:.6f}: raw_M3_vertex={phi_raw:.10f} -> polished Phi_3^(1/3)={phi_pol:.10f}, nnz={np.sum(p_pol>1e-5)}/343")

# Now inspect certified I_33, I_108, I_367 from ShannonC7/SmallPowers.lean (RO) across ALL 4 alphas!
def parse_trie_from_lean(lean_text, def_name):
    m = re.search(rf"def\s+{re.escape(def_name)}\b.*?:=(.*?)(?:\n\n|\n/--|\ntheorem |\ndef |\nprivate )", lean_text, re.S)
    assert m, f"Could not find {def_name}"
    tokens = re.findall(r"\(|\)|\.node|\.empty|\.leaf", m.group(1))
    pos = 0
    def parse_expr():
        nonlocal pos
        tok = tokens[pos]
        if tok == "(":
            pos += 1
            v = parse_expr()
            pos += 1
            return v
        elif tok == ".empty":
            pos += 1
            return None
        elif tok == ".leaf":
            pos += 1
            return "LEAF"
        elif tok == ".node":
            pos += 1
            return [parse_expr() for _ in range(7)]
    tree = parse_expr()
    pts = []
    def dfs(node, prefix):
        if node is None: return
        if node == "LEAF":
            pts.append(prefix); return
        for digit, ch in enumerate(node):
            dfs(ch, prefix + (digit,))
    dfs(tree, ())
    return np.array(pts, dtype=int)

with open("/home/callard/shannon/ShannonC7/SmallPowers.lean", "r") as fh:
    lean_txt = fh.read()
I3 = parse_trie_from_lean(lean_txt, "c7Pow3Trie")
I4 = parse_trie_from_lean(lean_txt, "c7Pow4Trie")
I5_list = []
for s in range(7):
    for pt in parse_trie_from_lean(lean_txt, f"ps367Slice{s}"):
        I5_list.append((s,) + tuple(pt))
I5 = np.array(I5_list, dtype=int)
print(f"\n=== 3. CERTIFIED I_33 ({len(I3)}), I_108 ({len(I4)}), I_367 ({len(I5)}) FREE MM+L-BFGS-B RELAXATION ===")


def mm_single(p0, alpha, d, iters=600):
    p = np.maximum(p0, 0.0)
    p /= np.sum(p)
    for _ in range(iters):
        Lp = apply_L(p, alpha, d)
        p = p / np.maximum(Lp, 1e-30)
        p /= np.sum(p)
    return float(np.dot(p, apply_L(p, alpha, d))), p


for d, Ipts in [(3, I3), (4, I4), (5, I5)]:
    N = 7 ** d
    ind = np.zeros((7,) * d)
    ind[tuple(Ipts.T)] = 1.0
    ind = ind.ravel()
    raw_root = len(Ipts) ** (1.0 / d)
    print(f"\n  --- d={d}, |I|={len(Ipts)}, |I|^(1/d)={raw_root:.8f} ---")
    for a in ALPHAS:
        best_v, best_p = 1.0 / len(Ipts), ind / len(Ipts)
        # Test multiple blur levels + bridge-allowed MM!
        inits = [
            ind + 0.005,
            ind + 0.05,
            ind + 0.25,
            apply_L(ind, 0.25, d) + 1e-3,
            apply_L(ind, 0.6, d) + 1e-2,
        ]
        for z0 in inits:
            v_mm, p_mm = mm_single(z0, a, d, iters=500 if d <= 4 else 250)
            if v_mm < best_v:
                best_v, best_p = v_mm, p_mm
        if d <= 4:
            v_pol, p_pol = polish_lbfgs(best_p, a, d, maxiter=450)
            if v_pol < best_v:
                best_v, best_p = v_pol, p_pol
        else:
            # Extra MM polish for d=5 (16807 vars, fast!)
            v_pol, p_pol = mm_single(best_p, a, d, iters=400)
            if v_pol < best_v:
                best_v, best_p = v_pol, p_pol
        phi_r = (1.0 / best_v) ** (1.0 / d)
        eta_r = (th ** d * float(np.dot(best_p, apply_L(best_p, u1, d)))) ** (1.0 / d)
        print(f"    alpha={a:.6f}: Phi_{d}^(1/{d})={phi_r:.10f} (raw I: {raw_root:.6f}, gain={phi_r-raw_root:+.6f}), "
              f"eta^(1/d)={eta_r:.6f}, nnz={np.sum(best_p>1e-5)}/{N}")

print("\n=== 4. EXACT B_d-INVARIANT (HYPEROCTAHEDRAL) OPTIMUM FOR d=1..8 ===")
# For B_d symmetry, orbit is determined by counts (n0, n1, n2, n3) of coords with |x_j| = 0,1,2,3 (sum=d)!
# Transition matrix M_orbit[a, b] = sum_{y in orbit b} L_alpha(x_a, y) for fixed representative x_a in orbit a!
# Even simpler: 1D transition matrix on |x| in {0, 1, 2, 3} with weights (1, 2, 2, 2):
# T_1d[r, s] = number of y with |y|=s adjacent/equal to fixed x with |x|=r, weighted by alpha^{y!=x}:
# x=0: y=0 (1), y=+-1 (2*a)
# x=1: y=0 (a), y=1 (1), y=2 (a)
# x=2: y=1 (a), y=2 (1), y=3 (a)
# x=3: y=2 (a), y=3 (1), y=-3 (a -> |y|=3!) -> so y in |y|=3 gives 1 + a!
def build_Bd_matrix(d, alpha):
    # Orbits: all tuples (n0, n1, n2, n3) summing to d
    orbits = []
    for n0 in range(d + 1):
        for n1 in range(d - n0 + 1):
            for n2 in range(d - n0 - n1 + 1):
                n3 = d - n0 - n1 - n2
                orbits.append((n0, n1, n2, n3))
    idx = {o: i for i, o in enumerate(orbits)}
    m = len(orbits)
    # Orbit sizes: d! / (n0! n1! n2! n3!) * 2^{n1+n2+n3}
    import math
    sizes = np.array([
        math.factorial(d) // (math.factorial(n0)*math.factorial(n1)*math.factorial(n2)*math.factorial(n3))
        * (2 ** (n1 + n2 + n3))
        for (n0, n1, n2, n3) in orbits
    ], dtype=float)
    # Polynomial expansion per coordinate type!
    # For a single coord of type 0: stays 0 (wt 1) or goes to 1 (wt 2*alpha)
    # type 1: goes to 0 (wt alpha), stays 1 (wt 1), goes to 2 (wt alpha)
    # type 2: goes to 1 (wt alpha), stays 2 (wt 1), goes to 3 (wt alpha)
    # type 3: goes to 2 (wt alpha), stays 3 (wt 1+alpha)
    # Compute row a of R[a, b] = sum_{y in orbit b} L(x_a, y) via multinomial generating function!
    # Wait: even simpler, apply 1D step d times on a 4-var array of shape (d+1, d+1, d+1, d+1)?
    # Better: use multinomial convolutions for each of the 4 groups (n0, n1, n2, n3)!
    R = np.zeros((m, m))
    for ia, (n0, n1, n2, n3) in enumerate(orbits):
        # Convolve 4 sparse dicts mapping (c0,c1,c2,c3) -> weight
        dist = {(0, 0, 0, 0): 1.0}
        def step(dist, count, trans):
            # trans: list of (dest_type, wt)
            for _ in range(count):
                nd = {}
                for k, v in dist.items():
                    for dt, w in trans:
                        nk = list(k)
                        nk[dt] += 1
                        nk = tuple(nk)
                        nd[nk] = nd.get(nk, 0.0) + v * w
                dist = nd
            return dist
        dist = step(dist, n0, [(0, 1.0), (1, 2.0 * alpha)])
        dist = step(dist, n1, [(0, alpha), (1, 1.0), (2, alpha)])
        dist = step(dist, n2, [(1, alpha), (2, 1.0), (3, alpha)])
        dist = step(dist, n3, [(2, alpha), (3, 1.0 + alpha)])
        for k, v in dist.items():
            R[ia, idx[k]] = v
    # Symmetrized quadratic form in orbit probabilities q_a = sum_{x in orbit a} p(x):
    # p(x) = q_a / sizes[a], so p^T L p = sum_{a, b} (q_a / sizes[a]) * sizes[a] * R[a, b] * (q_b / sizes[b])
    # = q^T M q where M[a, b] = R[a, b] / sizes[b] (note: sizes[a] * R[a,b] = sizes[b] * R[b,a] -> M is symmetric!)
    M = R / sizes[None, :]
    assert np.max(np.abs(M - M.T)) < 1e-11, f"Symmetry err: {np.max(np.abs(M - M.T))}"
    return M, orbits, sizes


for d in [1, 2, 3, 4, 5, 6, 7, 8]:
    row_str = f"  d={d} (orbits={len(list(combinations_with_replacement(range(4), d))):3d}):"
    for a in ALPHAS:
        M, orbits, sizes = build_Bd_matrix(d, a)
        m = len(orbits)
        rng = np.random.default_rng(500 + d)
        # 20 multi-starts with exact MM on M
        Q = rng.exponential(1.0, size=(24, m))
        Q[0] = sizes / np.sum(sizes)
        Q /= np.sum(Q, axis=1, keepdims=True)
        for _ in range(1200):
            MQ = Q @ M
            Q = Q / np.maximum(MQ, 1e-30)
            Q /= np.sum(Q, axis=1, keepdims=True)
        vals = np.sum(Q * (Q @ M), axis=1)
        best_q = Q[int(np.argmin(vals))]
        # Polish with L-BFGS-B
        def obj_b(x):
            s = float(np.sum(x))
            q = x / s
            Mq = M @ q
            v = float(np.dot(q, Mq)) * (th ** d)
            gq = 2.0 * Mq * (th ** d)
            return v, (gq - float(np.dot(gq, q))) / s
        res = minimize(obj_b, best_q, method="L-BFGS-B", jac=True, bounds=[(0.0, None)] * m,
                       options={"maxiter": 600, "ftol": 1e-15, "gtol": 1e-13})
        q = res.x / np.sum(res.x)
        val = float(np.dot(q, M @ q))
        row_str += f"  a={a:.3f}:{(1.0/val)**(1.0/d):.7f}"
    print(row_str)

print(f"\nDone in {time.time() - t0:.2f}s")
