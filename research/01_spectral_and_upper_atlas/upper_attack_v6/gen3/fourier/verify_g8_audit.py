#!/usr/bin/env python3
"""Audit probe_spectrum_g3_s1_results.json against Theorem G8 (Pure-Kernel Coset Exclusion),
check U_{8,2} and (7,2) witnesses, and check zero-sum edge triangles (Hex_7) in U_5 and U_{8,2}.
"""
import json, math, itertools
import numpy as np

pi = math.pi
theta7 = 7 * math.cos(pi / 7) / (1 + math.cos(pi / 7))
theta7c = 7.0 / theta7
gamma1 = 2 * math.cos(pi / 7) - 1.0
gamma2 = 1.0 - gamma1 ** 2
phi_hat = np.array([1.0, gamma1, gamma2, 0.0, 0.0, gamma2, gamma1]) * (theta7 / 7.0)
# Wait: Phi_1(x) has sum_{x in Z_7} Phi_1(x) = theta(C_7) (since Phi_1(0)=1, Phi_1(+-1)=1, ... wait:
# In the dual Fourier basis, sum_a Phi_hat_1(a) = 1? No: Phi_1(0)=1 => (1/7) sum_a hat_Phi(a) = 1,
# and sum_x Phi_1(x) = 7/theta(C7) = theta(C7^c) => hat_Phi(0) = theta(C7^c), and
# tilde_Phi(a) = hat_Phi(a) / theta(C7^c) has tilde_Phi(0) = 1, tilde_Phi(+-1)=gamma1, tilde_Phi(+-2)=gamma2, tilde_Phi(+-3)=0.
tilde_phi1 = np.array([1.0, gamma1, gamma2, 0.0, 0.0, gamma2, gamma1])

def enumerate_W(rows):
    W_basis = np.array(rows, dtype=int) % 7
    r, n = W_basis.shape
    coeffs = np.array(list(itertools.product(range(7), repeat=r)), dtype=int)
    W = (coeffs @ W_basis) % 7
    return W

def check_W_active(W):
    """Return (n_active_nonzero, c_W, min_wt, active_examples)."""
    n_act = 0
    c_W = 0.0
    min_wt = W.shape[1] + 1
    acts = []
    for v in W:
        if np.all(v == 0):
            continue
        wt = int(np.count_nonzero(v))
        if wt < min_wt:
            min_wt = wt
        if np.all((v != 3) & (v != 4)):
            n_act += 1
            val = float(np.prod(tilde_phi1[v]))
            c_W += val
            if len(acts) < 3:
                acts.append(v.tolist())
    return n_act, c_W, min_wt, acts

def count_zero_cosets(W):
    """Exact count of cosets xi + W with Lambda_W(xi) = 0, and lambda_min_perp."""
    r_dim = round(math.log(len(W), 7))
    n = W.shape[1]
    # W is r x n basis; compute coset reps via first r pivot columns or just enumerate all 7^n if small
    # Better: use FFT or direct check if 7^n <= 7^8? 7^6=117649, 7^7=823543, 7^8=5764801
    # Instead, build parity-check U basis and evaluate Lambda_W(xi) = sum_{w in W} tilde_Phi(xi + w)
    # Wait: for n <= 6, 7^n = 117649 is instant!
    if 7 ** n > 900000:
        return None, None
    # Actually we can evaluate on quotient reps of Z_7^n / W: size 7^{n-r}
    # Find pivot cols of W
    # Just use W basis directly
    return None, None

def check_subspace(name, W_rows):
    W = enumerate_W(W_rows)
    n_act, c_W, min_wt, acts = check_W_active(W)
    r, n = len(W_rows), len(W_rows[0])
    # Compute G8 RHS: 2 * 7^r / theta(C7^c)^n
    g8_rhs = 2.0 * (7 ** r) / (theta7c ** n)
    print(f"[{name}] n={n}, r={r} (kappa={r/n:.4f}): TRUE_active_in_W={n_act}, c(W)={c_W:.6f}, "
          f"1+c(W)={1+c_W:.6f} vs G8_thresh={g8_rhs:.6f}, d(W)={min_wt}")
    if acts:
        print(f"   sample active vectors in W: {acts}")

print("=== 1. Audit U_5, U_{8,2}, and (7,2) witness from #39 ===")
check_subspace("U_5 (from #37)", [[1, 1, 2, 3, 4]])
check_subspace("U_{8,2} (from #39)", [[1, 0, 0, 5, 0, 3, 2, 1], [0, 1, 2, 4, 3, 5, 1, 6]])
# Check (7,2) P = [[1,3,0,3,5],[2,3,2,0,3]] -> W = [I_2 | P]
check_subspace("(7,2) #39 witness [I_2|P]", [[1, 0, 1, 3, 0, 3, 5], [0, 1, 2, 3, 2, 0, 3]])

print("\n=== 2. Audit ALL top_lp_candidates in probe_spectrum_g3_s1_results.json ===")
with open("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/oracle/probe_spectrum_g3_s1_results.json") as f:
    data = json.load(f)

for block in data["pure_kernel_phase_diagram"]:
    n, r, k = block["n"], block["r"], block["k"]
    cands = block["top_lp_candidates"]
    n_truly_pk = 0
    n_buggy = 0
    n_truly_pk_with_Z = 0
    for idx, c in enumerate(cands):
        P = c["P"]
        W_rows = [[1 if i == j else 0 for j in range(r)] + P[i] for i in range(r)]
        W = enumerate_W(W_rows)
        n_act, c_W, min_wt, _ = check_W_active(W)
        if n_act == 0:
            n_truly_pk += 1
            if c["n_zero_cosets"] > 0:
                n_truly_pk_with_Z += 1
        else:
            n_buggy += 1
        if idx < 4:
            print(f"  ({n},{r},{k}) cand#{idx}: ratio={c['ratio_exact']:.6f}, Z={c['n_zero_cosets']:4d}, "
                  f"lmin={c['lmin_perp']:.5f} | TRUE_active={n_act:2d}, c(W)={c_W:.5f}, d(W)={min_wt}")
    print(f"  SUMMARY ({n},{r},{k}): tested={len(cands)}, truly_pure_kernel={n_truly_pk}, "
          f"NOT_pure_kernel(bug)={n_buggy}, truly_pk_with_Z>0={n_truly_pk_with_Z}")

print("\n=== 3. Exhaustive check of TRUE pure-kernel (6,2) subspaces for Z(W) ===")
# Enumerate a rich sample of truly pure-kernel (6,2) subspaces: row0 = (1,0,a,b,c,d) with >=1 entry in {3,4}
# Wait: for W = [I_2 | P] to be truly pure-kernel, EVERY nonzero c_0*r_0 + c_1*r_1 (all 48 nonzero vectors,
# or 24 up to +-1, or 8 lines * 3 scalar classes {1,2,3}) must have at least one entry in {3,4}!
rng = np.random.default_rng(42)
# Precompute all vectors in Z_7^6 that are truly pure-kernel under ALL nonzero scalar multiples {1,2,3}:
# A vector v in Z_7^n has {v, 2v, 3v} all in K_n iff v has:
# - at least one coordinate in {3,4} (for 1*v)
# - at least one coordinate in {2,5} (for 2*v in {4,3})
# - at least one coordinate in {1,6} (for 3*v in {3,4})!
# WAIT A SECOND!! WHAT AN INSANE IDENTITY!!
print("  IDENTITY CHECK: {1*v, 2*v, 3*v} subset K_n  <==>  v contains ALL THREE nonzero pair-classes {+-1}, {+-2}, {+-3}!")
for name, W_rows in [
    ("U_5", [[1, 1, 2, 3, 4]]),
    ("U_{8,2}", [[1, 0, 0, 5, 0, 3, 2, 1], [0, 1, 2, 4, 3, 5, 1, 6]]),
]:
    W = enumerate_W(W_rows)
    ok = True
    for v in W:
        if np.all(v == 0): continue
        s = set(min(int(x), 7 - int(x)) for x in v if x != 0)
        if s != {1, 2, 3}:
            ok = False
    print(f"  {name}: every nonzero v in W hits {{+-1, +-2, +-3}}? {ok}")

# Now sample 2000 random TRUE pure-kernel (6,2) subspaces and check Z(W) via direct evaluation on 7^4=2401 cosets!
pts4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=int)
found_pk62 = 0
max_Z_pk62 = 0
min_lmin_pk62 = 999.0
# Precompute all valid P rows of length 4 such that [1,0,p] has {1,2,3} (already has 1, needs 2 and 3 in p)
valid_p = []
for p in itertools.product(range(7), repeat=4):
    s = set(min(x, 7 - x) for x in p if x != 0)
    if 2 in s and 3 in s:
        valid_p.append(p)
valid_p = np.array(valid_p, dtype=int)
print(f"  Valid length-4 P-rows (with {{+-2,+-3}}): {len(valid_p)}")

# Test 500 random pairs from valid_p that form a truly pure-kernel (6,2) subspace
coeffs_lines = np.array([(1, 0), (0, 1)] + [(1, c) for c in range(1, 7)], dtype=int)
# For each line rep, we must check it contains {1,2,3}!
for _ in range(5000):
    i, j = rng.integers(0, len(valid_p), size=2)
    W_basis = np.zeros((2, 6), dtype=int)
    W_basis[0, 0] = 1; W_basis[0, 2:] = valid_p[i]
    W_basis[1, 1] = 1; W_basis[1, 2:] = valid_p[j]
    reps = (coeffs_lines @ W_basis) % 7
    # Check each of the 8 line reps has 1 or 6, 2 or 5, and 3 or 4
    has1 = np.any((reps == 1) | (reps == 6), axis=1)
    has2 = np.any((reps == 2) | (reps == 5), axis=1)
    has3 = np.any((reps == 3) | (reps == 4), axis=1)
    if not np.all(has1 & has2 & has3):
        continue
    found_pk62 += 1
    W = enumerate_W(W_basis)
    # Coset reps: (0, 0, x0, x1, x2, x3) for x in Z_7^4
    # Lambda_W(0,0,x) = sum_{w in W} tilde_phi1[w0]*tilde_phi1[w1]*prod_j tilde_phi1[(x_j+w_{j+2})%7]
    # Keep only w in W with w0, w1 not in {3,4}
    mask_w = (W[:, 0] != 3) & (W[:, 0] != 4) & (W[:, 1] != 3) & (W[:, 1] != 4)
    W_sub = W[mask_w]
    w_pref = tilde_phi1[W_sub[:, 0]] * tilde_phi1[W_sub[:, 1]]  # (m,)
    # Evaluate on all 2401 cosets:
    shifted = (pts4[:, None, :] + W_sub[None, :, 2:]) % 7  # (2401, m, 4)
    vals = np.prod(tilde_phi1[shifted], axis=2) @ w_pref  # (2401,)
    # Exclude zero coset (index 0)
    z_cnt = int(np.sum(vals[1:] < 1e-12))
    lmin = float(np.min(vals[1:])) * ((theta7c ** 6) / (7 ** 2))
    # Wait: normalize lambda_U(xi) = (theta(C7)^6 / 7^4) * sum_{w in W} (tilde_phi1(xi+w) * theta(C7^c)^6 / 7^6)...
    # Let's just use tilde_phi_sum = vals (where vals[0] = 1 + c(W) = 1.0!)
    # And the eigenvalues of M_U = (theta^n / |U|) Phi_U are exactly vals * (7^r / theta(C7^c)^n) * ... wait:
    # Let's keep raw Lambda_W = vals[1:] / vals[0], where E[vals] = 7^2 / theta(C7^c)^6?
    # Check sum(vals): sum_{xi in Z_7^6} tilde_Phi_6(xi) = (1+2g1+2g2)^6 = (7/theta(C7^c))^6 = theta(C7)^6!
    # Wait: (1+2g1+2g2) = theta(C7)! YES! Because tilde_Phi(0)=1, sum_a tilde_Phi(a) = 7/theta(C7^c) = theta(C7)!
    # So average of vals over 7^4 cosets is 7^2 * theta(C7)^6 / 7^6 = theta(C7)^6 / 7^4 = 1333.51 / 2401 = 0.5554!
    # And normalized eigenvalue of M_U (whose top eig is 1 at xi=0) is vals[xi] / (theta(C7)^6 / 7^4) * ... wait:
    # M_U has entries (1/theta^n) ... no, in S4: M_U has eigenvalues lam(xi) = (|U|/theta^n) * ... wait: at xi=0, sum_U = |U|/theta^n * ...
    # Regardless, z_cnt is exact!
    if z_cnt > max_Z_pk62:
        max_Z_pk62 = z_cnt
    if float(np.min(vals[1:])) < min_lmin_pk62:
        min_lmin_pk62 = float(np.min(vals[1:]))
    if found_pk62 >= 300:
        break

print(f"  Sampled {found_pk62} TRUE pure-kernel (6,2) subspaces: max |Z(W)| = {max_Z_pk62}, "
      f"min Lambda_W(xi!=0) = {min_lmin_pk62:.8f} (norm to avg={min_lmin_pk62 / (theta7**6 / 7**4):.6f})")

print("\n=== 4. Check zero-sum edge triangles (Hex_7) in U_5 and U_{8,2} ===")
for name, W_rows in [
    ("U_5", [[1, 1, 2, 3, 4]]),
    ("U_{8,2}", [[1, 0, 0, 5, 0, 3, 2, 1], [0, 1, 2, 4, 3, 5, 1, 6]]),
]:
    W_mat = np.array(W_rows, dtype=int)
    r, n = W_mat.shape
    # Find all nonzero u in {0, 1, 6}^n such that W_mat @ u = 0 mod 7
    edges = []
    for u in itertools.product([0, 1, 6], repeat=n):
        if all(x == 0 for x in u): continue
        u_arr = np.array(u, dtype=int)
        if np.all((W_mat @ u_arr) % 7 == 0):
            edges.append(u)
    edge_set = set(edges)
    # Count unordered zero-sum triangles {g1, g2, g3} with g1+g2+g3=0 mod 7
    tris = set()
    for i, g1 in enumerate(edges):
        for g2 in edges[i+1:]:
            g3 = tuple((-g1[k] - g2[k]) % 7 for k in range(n))
            if g3 in edge_set and g3 != g1 and g3 != g2:
                tris.add(tuple(sorted([g1, g2, g3])))
    print(f"  {name}: |E(G_U)| deg = {len(edges)}, zero-sum edge triangles = {len(tris)}")
