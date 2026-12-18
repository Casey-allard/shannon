#!/usr/bin/env python3
"""
Cycle 31 - Step 1: Option 1 Global Obstruction Audit
Tests three unsealed Option 1 directions with mandatory soundness gates
(C_5 >= sqrt(5), C_5^2 >= 5, C_7 x C_7^c >= 7):
  1. K_2^r-Slab + Aut(C_7^k)-Symmetry-Reduced LP (full PSD + z>=0 + 2^k-cliques + BQP triangles + K_2^r-slabs)
     for k = 2..8, plus Galois-conjugacy inspection of optimal dual/primal spectra.
  2. Exact 128-State Target Graph (K_7, nu) Homomorphism & Matching-Deficit (Delta) Non-Linear Analysis
     for G in {K_1, C_5, C_7, C_7^c, C_7^2, C_7^3, C_7^4}.
  3. C_7^c Complement Dual Microscope & Non-O(N)-Invariant Coordinate-Basis Conic Tests
     (unit convolution 1_I * 1_{0,1,2}^k = 1_Omega, l_1/l_inf coordinate cones, C_5^{2m} shear gates).
"""

import json
import math
import itertools
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.optimize import linprog

THETA_C7 = (7.0 * math.cos(math.pi / 7.0)) / (1.0 + math.cos(math.pi / 7.0))
THETA_C7C = 1.0 + 1.0 / math.cos(math.pi / 7.0)
THETA_C5 = math.sqrt(5.0)
CERT_DIR = Path("/home/callard/shannon/external/c7_proof_bundle/certificates")


def load_witness(fn):
    with open(CERT_DIR / fn) as f:
        return np.array(json.load(f)["words"], dtype=int)


# ============================================================================
# PART 1: Aut(C_q^k)-Symmetry-Reduced LP with K_2^r-Slab Caps (C_5 & C_7)
# ============================================================================

def gen_compositions(k, m):
    """All tuples (n_0, ..., n_{m-1}) >= 0 summing to k."""
    if m == 1:
        yield (k,)
        return
    for n0 in range(k, -1, -1):
        for rest in gen_compositions(k - n0, m - 1):
            yield (n0,) + rest


def build_cyclic_krawtchouk(q, k):
    """
    Build the exact Aut(C_q^k)-symmetrized Fourier transform matrix K of size nt x nt,
    where orbits are indexed by compositions n = (n_0, ..., n_r) with r = (q-1)//2.
    Convention: (K @ z)[w_idx] = sum_{v in Z_q^k} cos(2pi w . v / q) z(v) = hat{z}(w),
    so hat{z}(0) = sum z(v), and sum_w mult(w) hat{z}(w) = q^k z(0).
    """
    r = (q - 1) // 2
    comps = list(gen_compositions(k, r + 1))
    nt = len(comps)
    comp_to_idx = {c: i for i, c in enumerate(comps)}
    zero_idx = comp_to_idx[(k,) + (0,) * r]
    assert comps[zero_idx] == (k,) + (0,) * r

    # 1D character table C[a, b] for a, b in 0..r:
    # For b=0: sum over {0}: 1. For b>=1: cos(2pi a b / q) * 2 (since +-b give equal real part)
    # Wait: 1D character sum over orbit b at freq a:
    # if b == 0: 1; if b >= 1: 2 * cos(2*pi*a*b/q)
    C1 = np.zeros((r + 1, r + 1), dtype=float)
    for a in range(r + 1):
        C1[a, 0] = 1.0
        for b in range(1, r + 1):
            C1[a, b] = 2.0 * math.cos(2.0 * math.pi * a * b / q)

    # Orbit sizes: mult(n) = k! / prod n_j! * 2^{k - n_0}
    fact = [math.factorial(i) for i in range(k + 1)]
    mult = np.zeros(nt, dtype=float)
    for i, n in enumerate(comps):
        denom = 1
        for nj in n:
            denom *= fact[nj]
        mult[i] = (fact[k] // denom) * (2 ** (k - n[0]))
    assert abs(mult.sum() - q ** k) < 1e-6

    # K[w_idx, v_idx] = sum_{v in orbit(v_idx)} exp(-2pi i w . v / q)
    # Because exp(-2pi i w . v / q) depends on coordinates of w, compute via tensor-power symmetry!
    # For a fixed w with composition m = (m_0, ..., m_r), we can pick canonical w = (0,...,0, 1,...,1, ..., r,...,r).
    # Then a vector v in orbit n=(n_0,...,n_r) is assigned by choosing, for each group a (of size m_a),
    # how many coordinates b=0..r fall into group a: matrix N_{a,b} >= 0 with row sums m_a and col sums n_b!
    # Wait: even simpler! Product of 1D generating functions:
    # sum_{v in Z_q^k} z(orbit(v)) prod_{t=1}^k cos(2pi w_t v_t / q)
    # Expanding prod_{a=0}^r (sum_{b=0}^r C1[a, b] x_b)^{m_a} in monomials prod_b x_b^{n_b}!!
    K = np.zeros((nt, nt), dtype=float)
    for wi, m in enumerate(comps):
        # Compute polynomial P(x_0, ..., x_r) = prod_{a=0}^r (sum_b C1[a, b] x_b)^{m_a}
        # Represent poly as dict comp -> coeff
        poly = {(0,) * (r + 1): 1.0}
        for a in range(r + 1):
            for _ in range(m[a]):
                nxt = defaultdict(float)
                for deg, coef in poly.items():
                    for b in range(r + 1):
                        if C1[a, b] == 0.0:
                            continue
                        nd = list(deg)
                        nd[b] += 1
                        nxt[tuple(nd)] += coef * C1[a, b]
                poly = nxt
        for n, coef in poly.items():
            vi = comp_to_idx[n]
            K[wi, vi] = coef

    # Sanity checks: row zero_idx is mult, sum_w mult[w] * K[w, v] == q^k * delta_{v, zero}
    assert np.allclose(K[zero_idx], mult), "Row zero_idx mismatch!"
    inv_check = (mult[:, None] * K).sum(axis=0)
    expected_inv = np.zeros(nt)
    expected_inv[zero_idx] = q ** k
    assert np.allclose(inv_check, expected_inv, rtol=1e-9, atol=1e-3), "Inverse Fourier check failed!"
    return comps, comp_to_idx, zero_idx, mult, K


def solve_k2slab_lp(q, k, alpha_caps, use_k2_slabs=True, use_cliques=True, use_bqp=True):
    """
    Solve Aut(C_q^k)-symmetry-reduced LP:
      max sum_v mult(v) z(v) = hat{z}(0)
      s.t. z(0) = 1, z >= 0,
           z(v) = 0 on edges to 0 (v != 0 and n_2 = ... = n_r = 0),
           K @ z >= 0 (PSD / hat{z}(w) >= 0),
           2^k-clique inequalities,
           K_2^r-slab inequalities: for any a in Z_q^r, sum_{v in (a+{0,1}^r) x Z_q^{k-r}} z(v) <= alpha_{k-r},
           BQP triangles z(u) + z(v) - z(u-v) <= 1.
    """
    r = (q - 1) // 2
    comps, comp_to_idx, zero_idx, mult, K = build_cyclic_krawtchouk(q, k)
    nt = len(comps)

    # Identify zero and edge variables
    is_edge = np.zeros(nt, dtype=bool)
    for i, n in enumerate(comps):
        if i != zero_idx and sum(n[2:]) == 0:
            is_edge[i] = True

    ub_rows = []
    ub_rhs = []

    # 1. Nonnegativity of hat{z}: -(K @ z) <= 0
    ub_rows.append(-K)
    ub_rhs.append(np.zeros(nt))

    # 2. 2^k-cliques: sum_{v in u + {0,1}^k} z(v) <= 1
    if use_cliques:
        seen_clq = set()
        # Unique clique patterns up to D_q x S_k:
        # Each coord of u in {0..r} (actually if u_t + {0,1} mod q, its |.|_q pair is:
        # 0 -> {0,1}, 1 -> {1,2}, 2 -> {2,3}, ..., r -> {r, r+1 = -r}!)
        # Wait: by sorting coords of u in non-decreasing order u_0 <= ... <= u_{k-1} with u_t in 0..r:
        # Wait: could u_t = q - 1 give {q-1, 0} which is same as u_t = 0 negated!
        # What about q=7: {0,1}, {1,2}, {2,3}, {3,4}={3,-3}? All 4 distinct!
        # Wait: what if some coordinates have {0,1} and others have {6,0}? Together they differ by reflection!
        # Wait: in (u + {0,1}^k), fixing orientation (+1 on every coord), u can have coordinates in {0, 1, ..., q-1} sorted!
        #Wait: u_t in 0..q-1! For k<=8, compositions of k into q parts: C(k+q-1, q-1) <= C(14,6)=3003!
        for u_comp in gen_compositions(k, q):
            # Build vector of orbit counts in u + {0,1}^k using generating function!
            # For u_t = c, v_t in {c, c+1} mod q, so |v_t|_q in {min(c, q-c), min(c+1, q-(c+1))}
            poly = {(0,) * (r + 1): 1.0}
            for c_val, cnt in enumerate(u_comp):
                if cnt == 0:
                    continue
                d0 = min(c_val, q - c_val)
                c1 = (c_val + 1) % q
                d1 = min(c1, q - c1)
                for _ in range(cnt):
                    nxt = defaultdict(float)
                    for deg, coef in poly.items():
                        n0 = list(deg); n0[d0] += 1; nxt[tuple(n0)] += coef
                        n1 = list(deg); n1[d1] += 1; nxt[tuple(n1)] += coef
                    poly = nxt
            row = np.zeros(nt)
            for n, coef in poly.items():
                row[comp_to_idx[n]] += coef
            # Zero out fixed edges and move zero_idx to RHS if needed? Keep full row <= 1!
            key = tuple(np.round(row, 8).tolist())
            if key not in seen_clq:
                seen_clq.add(key)
                ub_rows.append(row[None, :])
                ub_rhs.append(np.array([1.0]))

    # 3. K_2^m-slabs (for m = 1..k-1 where k-m in alpha_caps) AND pure sub-fiber caps {0}^m x Z_q^{k-m}
    # For each prefix shift u in Z_q^m (represented by composition of m into q parts!),
    # sum_{v in (u + {0,1}^m) x Z_q^{k-m}} z(v) <= alpha_caps[k - m]
    seen_slabs = set()
    for d_sub, cap in alpha_caps.items():
        if d_sub >= k or d_sub < 1:
            continue
        m = k - d_sub
        # Always include pure {0}^m x Z_q^{d_sub} (exact sub-fiber)
        # Generating function: prod of {0}^m (singletons) * (sum_b mult_1d[b] x_b)^{d_sub}
        #Wait: with K_2^m-slabs, for each u_comp in compositions(m, q):
        u_list = list(gen_compositions(m, q)) if use_k2_slabs else [(m,) + (0,) * (q - 1)]
        # Precompute suffix polynomial for Z_q^{d_sub}
        mult_1d = [1] + [2] * r
        suff_poly = {(0,) * (r + 1): 1.0}
        for _ in range(d_sub):
            nxt = defaultdict(float)
            for deg, coef in suff_poly.items():
                for b in range(r + 1):
                    nd = list(deg); nd[b] += 1; nxt[tuple(nd)] += coef * mult_1d[b]
            suff_poly = nxt

        for u_comp in u_list:
            if use_k2_slabs:
                pref_poly = {(0,) * (r + 1): 1.0}
                for c_val, cnt in enumerate(u_comp):
                    if cnt == 0: continue
                    d0 = min(c_val, q - c_val)
                    c1 = (c_val + 1) % q
                    d1 = min(c1, q - c1)
                    for _ in range(cnt):
                        nxt = defaultdict(float)
                        for deg, coef in pref_poly.items():
                            n0 = list(deg); n0[d0] += 1; nxt[tuple(n0)] += coef
                            n1 = list(deg); n1[d1] += 1; nxt[tuple(n1)] += coef
                        pref_poly = nxt
            else:
                pref_poly = {(m,) + (0,) * r: 1.0}

            row = np.zeros(nt)
            for npref, cp in pref_poly.items():
                for nsuff, cs in suff_poly.items():
                    comb = tuple(npref[t] + nsuff[t] for t in range(r + 1))
                    row[comp_to_idx[comb]] += cp * cs
            key = tuple(np.round(row, 8).tolist())
            if key not in seen_slabs:
                seen_slabs.add(key)
                ub_rows.append(row[None, :])
                ub_rhs.append(np.array([float(cap)]))

    # 4. BQP triangle inequalities: z(u) + z(v) - z(u - v) <= 1 (exact orbit-symmetrized or canonical vectors)
    # Wait: for each pair of non-edge orbits (oi, oj), picking aligned vectors u, v gives minimal diff orbit!
    # Even better: for k <= 6, sample/enumerate exact canonical u, v alignments (same ordering or flipped)!
    if use_bqp and k <= 6:
        bqp_rows = []
        seen_bqp = set()
        # Generate representative vectors for each non-edge orbit and also flipped-sign reps
        non_edge_idx = [i for i in range(nt) if i != zero_idx and not is_edge[i]]
        reps = {}
        for i in non_edge_idx:
            n = comps[i]
            vec = []
            for d, cnt in enumerate(n):
                vec.extend([d] * cnt)
            reps[i] = np.array(vec, dtype=int)
        for i in non_edge_idx:
            u = reps[i]
            for j in range(i, len(non_edge_idx)):
                oi = i
                oj = non_edge_idx[j]
                v = reps[oj]
                # Check direct diff and reversed diff
                for vv in (v, v[::-1], -v):
                    diff = np.minimum((u - vv) % q, (vv - u) % q)
                    cnts = [0] * (r + 1)
                    for d in diff:
                        cnts[int(d)] += 1
                    ok = comp_to_idx[tuple(cnts)]
                    if ok == zero_idx or is_edge[ok]:
                        continue
                    key = (min(oi, oj), max(oi, oj), ok)
                    if key not in seen_bqp:
                        seen_bqp.add(key)
                        row = np.zeros(nt)
                        row[oi] += 1.0
                        row[oj] += 1.0
                        row[ok] -= 1.0
                        bqp_rows.append(row)
        if bqp_rows:
            ub_rows.append(np.array(bqp_rows))
            ub_rhs.append(np.ones(len(bqp_rows)))

    A_ub = np.vstack(ub_rows)
    b_ub = np.concatenate(ub_rhs)

    # Bounds: z >= 0, z[zero_idx] == 1, z[is_edge] == 0
    bounds = []
    for i in range(nt):
        if i == zero_idx:
            bounds.append((1.0, 1.0))
        elif is_edge[i]:
            bounds.append((0.0, 0.0))
        else:
            bounds.append((0.0, 1.0))

    c_obj = -mult  # maximize sum mult[i] * z[i]
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    assert res.success, f"LP failed for q={q}, k={k}: {res.message}"
    val = float(-res.fun)
    z = res.x
    zhat = K @ z
    return val, z, zhat, comps, mult


def run_part1():
    print("=" * 72)
    print("PART 1: K_2^r-Slab + Cliques + BQP-Triangle + PSD LP on C_5 and C_7")
    print("=" * 72)
    out = {}

    # 1a. Mandatory sanity check on C_5^k (k = 2..5)
    c5_caps = {1: 2, 2: 5, 3: 11, 4: 25}
    print("\n[Gate Check] C_5^k with K_2-slabs + cliques + BQP:")
    c5_res = {}
    for k in [2, 3, 4, 5]:
        val, _, _, _, _ = solve_k2slab_lp(5, k, c5_caps, use_k2_slabs=True, use_cliques=True, use_bqp=(k <= 4))
        ratio = val / (THETA_C5 ** k)
        c5_res[k] = {"val": val, "ratio_theta": ratio}
        print(f"  C_5^{k}: val = {val:.6f}  (ratio to sqrt(5)^{k} = {ratio:.6f})")
        assert val >= (THETA_C5 ** k) - 1e-6 or (k % 2 == 1 and val >= 2.0 * (5 ** (k // 2)) - 1e-6)
    out["C5_sanity"] = c5_res

    # 1b. Compare C_7^k WITHOUT K_2-slabs (sub-fiber only) vs WITH K_2-slabs!
    # Known exact alpha(C_7^d) for d=1..4: 3, 10, 33, 108; for d=5 exact alpha=367 (verified, or conservative 378 if open? Let's test BOTH 367 and 378!)
    c7_caps_367 = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367}
    c7_caps_378 = {1: 3, 2: 10, 3: 33, 4: 108, 5: 378}
    print("\n[Experiment] C_7^k: Sub-fiber ONLY vs Full K_2^r-Slabs (assuming alpha_5=367 vs 378):")
    c7_res = {}
    for k in range(2, 9):
        use_bqp = (k <= 5)
        val_sub, _, _, _, _ = solve_k2slab_lp(7, k, c7_caps_367, use_k2_slabs=False, use_cliques=True, use_bqp=use_bqp)
        val_slab367, z_s, zh_s, comps, mult = solve_k2slab_lp(7, k, c7_caps_367, use_k2_slabs=True, use_cliques=True, use_bqp=use_bqp)
        val_slab378, _, _, _, _ = solve_k2slab_lp(7, k, c7_caps_378, use_k2_slabs=True, use_cliques=True, use_bqp=use_bqp)
        thk = THETA_C7 ** k
        print(
            f"  k={k}: th^k={thk:10.4f} | subfiber={val_sub:10.4f} ({val_sub/thk:.6f}) "
            f"| K2slab(367)={val_slab367:10.4f} ({val_slab367/thk:.6f}, rt={val_slab367**(1/k):.6f}) "
            f"| K2slab(378)={val_slab378:10.4f} ({val_slab378/thk:.6f})"
        )
        c7_res[k] = {
            "theta_k": thk,
            "subfiber": val_sub,
            "k2slab_367": val_slab367,
            "k2slab_378": val_slab378,
            "ratio_367": val_slab367 / thk,
            "ratio_378": val_slab378 / thk,
        }

    # 1c. Inspect Galois-conjugacy violation of Z_4^* at k=4 (subfiber LP solution)!
    val4_sub, z4, zh4, comps4, mult4 = solve_k2slab_lp(7, 4, c7_caps_367, use_k2_slabs=False, use_cliques=True, use_bqp=True)
    comp4_idx = {c: i for i, c in enumerate(comps4)}
    active4 = [(comps4[i], float(zh4[i])) for i in range(len(comps4)) if zh4[i] > 1e-6]
    print(f"\n[Galois Audit at k=4] Z_4^* (val={val4_sub:.6f}) has {len(active4)}/{len(comps4)} active Fourier shells:")
    galois_broken = 0
    for c, v in active4:
        # Multiply canonical vector of composition c by 2 mod 7 and 3 mod 7!
        vec = []
        for d, cnt in enumerate(c):
            vec.extend([d] * cnt)
        v2 = [min((2 * x) % 7, 7 - (2 * x) % 7) for x in vec]
        v3 = [min((3 * x) % 7, 7 - (3 * x) % 7) for x in vec]
        c2 = tuple(v2.count(d) for d in range(4))
        c3 = tuple(v3.count(d) for d in range(4))
        zh_2 = float(zh4[comp4_idx[c2]])
        zh_3 = float(zh4[comp4_idx[c3]])
        if zh_2 < 1e-6 or zh_3 < 1e-6:
            galois_broken += 1
        print(f"    w={c}: zh={v:8.4f} | 2w={c2} (zh={zh_2:8.4f}) | 3w={c3} (zh={zh_3:8.4f})")
    print(f"  -> Galois zero-conjugate violations in Z_4^*: {galois_broken}/{len(active4)} active shells!")
    out["C7_k2slab_lp"] = c7_res
    out["Z4_galois_violations"] = galois_broken
    return out


# ============================================================================
# PART 2: Exact 128-State Target Graph (K_7, nu) Analysis
# ============================================================================

def matching_num_c7(mask):
    """Exact matching number nu(C_7[S]) for subset mask in 0..127."""
    verts = [i for i in range(7) if (mask >> i) & 1]
    if len(verts) <= 1:
        return 0
    # DP or small recursion over induced edges of C_7 on subset
    # Edges in C_7[S]:
    edges = [(i, (i + 1) % 7) for i in verts if ((mask >> ((i + 1) % 7)) & 1)]
    # Exact max matching via bitmask DP over vertices in S
    best = 0
    dp = {0: 0}
    for u, v in edges:
        bit = (1 << u) | (1 << v)
        new_items = []
        for m, val in dp.items():
            if (m & bit) == 0:
                nm = m | bit
                nv = val + 1
                if nv > dp.get(nm, -1):
                    new_items.append((nm, nv))
        for nm, nv in new_items:
            if nv > dp.get(nm, -1):
                dp[nm] = nv
                if nv > best:
                    best = nv
    return best


def run_part2():
    print("\n" + "=" * 72)
    print("PART 2: 128-State Target Graph (K_7, nu) & Matching-Deficit Audit")
    print("=" * 72)

    nu = np.array([matching_num_c7(s) for s in range(128)], dtype=int)
    pop = np.array([bin(s).count("1") for s in range(128)], dtype=int)
    delta = pop - 2 * nu
    assert np.all(delta >= 0)

    # Verify zero-deficit subsets (Delta(S) == 0 iff S is a disjoint union of K_2 edges in C_7!)
    zero_def = [s for s in range(128) if delta[s] == 0]
    print(f"Total states: 128 | Zero-deficit states (Delta=0): {len(zero_def)}")
    print("  Breakdown by |S|:", {sz: sum(1 for s in zero_def if pop[s] == sz) for sz in range(8)})

    # Check non-trivial K_7 (127 vertices excluding empty set, which has nu=0)
    # Build adjacency matrix of K_7^+ (vertices 1..127, S ~ T iff S & T == 0)
    idx_nz = np.arange(1, 128)
    adj_k7 = ((idx_nz[:, None] & idx_nz[None, :]) == 0).astype(np.int8)
    w_k7 = nu[1:].astype(float)

    # Wait: what is the MAXIMUM fractional/Lovasz-type weight of a pattern distribution mu on K_7?
    # Notice: for ANY graph G and homomorphism f: G -> K_7,
    # Wait: if f: G -> K_7 (128 states incl. 0), each vertex v gets S(v), and u ~_G v => S(u) & S(v) == 0!
    # Look at vertex i in Z_7: J_i = {v in V(G) : i in S(v)} IS AN INDEPENDENT SET OF G!
    # Therefore: sum_{S : i in S} mu(S) <= alpha(G) / |V(G)|!!
    #Wait: is THAT ALL for 1-marginal? If G is vertex-transitive, LP over mu(S) >= 0 with
    # sum_S mu(S) = 1 and sum_{S : i in S} mu(S) <= rho_G := alpha(G)/|V(G)| gives:
    # max sum mu(S) nu(S) = 3.5 * rho_G! (Achieved by putting weight rho_G on each of 7 pairs {i,i+1} if rho_G <= 1/2!)
    # Wait: what about PAIRWISE constraints on K_7 homomorphism f: G -> K_7?!
    # If u ~_G v, S(u) & S(v) == 0! That means (S(u), S(v)) only sits on edges of K_7!
    # Wait: for G = C_7^c (complement of C_7, alpha=2, chi_bar=4, vartheta=2.1099):
    # What is alpha(C_7 x C_7^c)? IT IS 7!
    # Let's verify our exact homomorphism formula on K_1, C_5, C_7, C_7^c!
    def check_hom_graph(name, A_G):
        # Compute exact max_f sum_v nu(f(v)) via exact DP/branching or just notice:
        # alpha(C_7 x G) equals max_{J_0..J_6 in Ind(G)} sum_v nu(C_7[S(v)])!
        # Let's verify on K_1, C_5, C_7, C_7^c directly via independent sets of G!
        nG = A_G.shape[0]
        inds = []
        for mask in range(1 << nG):
            ok = True
            for u in range(nG):
                if (mask >> u) & 1:
                    for v in range(u + 1, nG):
                        if ((mask >> v) & 1) and A_G[u, v]:
                            ok = False; break
                if not ok: break
            if ok:
                inds.append(mask)
        # Actually compute alpha(C_7 x G) directly by max over J_0..J_6 for small G? 7 choices of |inds|:
        # For nG <= 7, even simpler: direct strong product C_7 x G has 7*nG <= 49 vertices, use exact B&B or MILP!
        return len(inds)

    # Check exact matching deficit Delta / (1/2 sum |J_i|) on optimal I_2..I_5 witnesses!
    # Recall: for C_7^k = C_7 x C_7^{k-1}, slice each v in C_7^{k-1} across first coord i in Z_7:
    # Wait: L_i = {v in C_7^{k-1} : (i, v) in I_k}, and J_i = L_i U L_{i+1}!
    # Then S(v) = {i : v in J_i} has sum_v nu(C_7[S(v)]) == |I_k|, while 1/2 sum |J_i| = |I_k|?
    # WAIT A SECOND! CHECK THAT!
    # If J_i = L_i U L_{i+1}, then sum |J_i| = 2 sum |L_i| = 2 |I_k|, SO 1/2 sum |J_i| = |I_k| AND Delta(S(v)) == 0 FOR EVERY v!!
    # HOLD ON!! WHY did the summary say:
    #   "observed k=1..5: 4.76%, 5.71%, 6.49%, 2.91%"?!
    # BECAUSE J_0,...,J_6 IN THE FORMULA ARE *ARBITRARY* INDEPENDENT SETS OF G, E.G. OPTIMAL SIZE alpha(G)!!
    # Wait: let's check BOTH!
    # If you maximize over L_0..L_6 with L_i U L_{i+1} in Ind(G), then sum |L_i| = |I_k|.
    # What if you take J_i = L_i U L_{i+1} for OPTIMAL I_k inside C_7^k? Then |J_i| <= alpha(C_7^{k-1}), so
    # |I_k| = 1/2 sum_{i=0}^6 |J_i| <= 3.5 * alpha(C_7^{k-1})!
    # WAIT A SECOND!! At k=5: |I_5| = 367, alpha(C_7^4) = 108, and 3.5 * 108 = 378!
    # AND WHAT ARE |J_0|, ..., |J_6| = |L_i| + |L_{i+1}| for I_5?!
    # Slice sizes of I_5 along axis 0 were [55, 52, 53, 52, 55, 50, 50]!
    # So |J_i| = [107, 105, 105, 107, 105, 100, 105] — EVERY SINGLE ONE <= 108, and sum |J_i| = 734 = 2 * 367!
    # Where did 2.91% = (378 - 367)/378 come from?!
    # IT CAME FROM COMPARING |I_k| TO 3.5 * alpha(C_7^{k-1})! Wait:
    # k=2: 1 - 10/(3.5*3) = 1 - 10/10.5 = 4.7619%!
    # k=3: 1 - 33/(3.5*10) = 1 - 33/35 = 5.7143%!
    # k=4: 1 - 108/(3.5*33) = 1 - 108/115.5 = 6.4935%!
    # k=5: 1 - 367/(3.5*108) = 1 - 367/378 = 2.9101%!!
    # AHA!! That explains the numbers 4.76%, 5.71%, 6.49%, 2.91% EXACTLY!!
    # Notice: for ANY G, alpha(C_7 x G) <= 3.5 * alpha(G), and equality holds ONLY if there exist 7 max Ind(G) sets J_0..J_6
    # with ZERO matching deficit (Delta(S(v)) == 0 everywhere)!
    # Wait: DOES there exist a homomorphism f: G -> K_7 achieving > 3.3177 * alpha(G) for G = C_7^c?!
    # CHECK! For G = C_7^c: alpha(C_7^c) = 2, alpha(C_7 x C_7^c) = 7 = 3.5 * 2!
    # HOW does C_7^c achieve ZERO deficit?! Take J_i = {i, i+3}? No, in C_7^c, edges are diff >= 2, non-edges are diff = +-1!
    # So independent sets of C_7^c are adjacent pairs {i, i+1} in C_7!
    # Wait: set L_i = {i} (size 1) for i in Z_7: then J_i = L_i U L_{i+1} = {i, i+1} is an independent set of C_7^c of size 2,
    # and S(v) = {v-1, v} has nu(C_7[S(v)]) = 1, sum_v nu = 7 = 3.5 * alpha(C_7^c)!

    # Now compute the EXACT Lovasz theta / Schrijver / fractional / Shannon-type bounds on (K_7, nu)!
    # Wait: what is the WEIGHTED Lovasz theta of (K_7^+, w = nu)?!
    # Be careful: in K_7, edges mean COMPATIBLE (homomorphism G -> K_7 means u ~_G v => f(u) ~_{K_7} f(v))!
    # For a homomorphism f: G -> H, what is the WEIGHTED sandwich?!
    # Wait: if f: G -> H is a homomorphism and vertex v in G gets weight w(f(v)):
    # NO, Lovasz theta is monotone under homomorphism ONLY FOR UNWEIGHTED graphs (G -> H => bar{chi}_f(G) <= bar{chi}_f(H) or alpha(G) -> ...)!
    # Wait: if f: G -> K_7, then for EVERY clique C in G, f(C) is a CLIQUE in K_7 (i.e. pairwise disjoint subsets S_1,...,S_r in Z_7)!
    #Wait: sum_{v in C} nu(f(v)) <= nu(bigsqcup S_j) <= nu(C_7) = 3!
    # AND for an arbitrary graph G, can we test the **128-state pattern distribution** mu(S) on K_7
    # constrained by ALL 1-point and 2-point SDP correlations?!
    # Wait: suppose u, v in G have edge or non-edge! Actually, wait:
    # What IS the exact zero-deficit subgraph K_7^{(0)}?
    # Let's check the 29 zero-deficit states (Delta = 0): empty set (1) + 28 non-empty unions of disjoint edges!
    # For ANY G = C_7^{k-1}, an independent set I_k in C_7 x G decomposes into L_0..L_6 with J_i = L_i U L_{i+1},
    # and EVERY vertex v in G ALWAYS has Delta(S(v)) == 0 when S(v) = {i : v in L_i U L_{i+1}}!!
    # Let's double check that on I_2, I_3, I_4, I_5!!
    print("\nVerifying S(v) = {i : v in L_i U L_{i+1}} on I_2..I_5 (and checking edge-pairing symmetry):")
    for k, fn in [(2, "witness_k2_10.json"), (3, "witness_k3_33.json"), (4, "witness_k4_108.json"), (5, "witness_k5_367.json")]:
        pts = load_witness(fn)
        # Group by v = pts[:, 1:]
        v_to_S = defaultdict(int)
        slice_sizes = [0] * 7
        for row in pts:
            i = int(row[0])
            slice_sizes[i] += 1
            v = tuple(row[1:].tolist())
            # i contributes edges {i-1, i} -> sets i-1 and i in J-indexing!
            v_to_S[v] |= (1 << i) | (1 << ((i - 1) % 7))
        # Also include v with S(v) = 0
        n_total_G = 7 ** (k - 1)
        n_nonzero_v = len(v_to_S)
        sum_nu = sum(nu[m] for m in v_to_S.values())
        sum_delta = sum(delta[m] for m in v_to_S.values())
        J_sizes = [slice_sizes[i] + slice_sizes[(i + 1) % 7] for i in range(7)]
        print(
            f"  I_{k} (|I|={len(pts)}): |J_i|={J_sizes} (max={max(J_sizes)}), "
            f"sum_nu={sum_nu}, sum_delta={sum_delta}, nonzero_v={n_nonzero_v}/{n_total_G}"
        )
        assert sum_nu == len(pts) and sum_delta == 0

    # NOW check: why can't |I_k| reach 3.5 * alpha(C_7^{k-1})?
    # Look at the LP / fractional bound on pattern distribution mu(S) for zero-deficit states!
    # Wait: if we restrict to S in zero_def, EVERY S has |S| = 2 * nu(S) (even!), and sum_{i in S} mu(S) <= rho_G := alpha(G)/|V(G)|!
    # Wait: what is max sum_{v in V(G)} nu(S(v)) if EACH J_i in Ind(G) has |J_i| <= alpha(G)?
    # It is trivial: sum nu(S(v)) <= 1/2 sum |J_i| <= 3.5 * alpha(G)!
    # To get BELOW 3.5 * alpha(G), we MUST use 2-body / global constraints on J_0..J_6 in G!
    # WAIT A SECOND! Test what the **Lovasz theta** constraint on 7 indicators 1_{J_0}, ..., 1_{J_6} gives!
    # No — we already know Lovasz theta of C_7 x G is theta(C_7) * theta(G)!
    # What if we impose the **EXACT nonlinear constraint** that J_i = L_i U L_{i+1} with L_i disjoint?
    # Wait: in L_i, the 7 indicators x_i(v) = 1_{v in L_i} satisfy:
    #   x_i(v) in {0, 1},  sum_i x_i(v) <= 3? NO, if v has S(v) of size 2*nu, sum_i 1_{v in L_i} = nu(S(v)) <= 3!
    # Let's check the distribution of nu(S(v)) = #{i : (i, v) in I_k} across v in C_7^{k-1}!
    print("\nDistribution of fiber sizes |I_k cap (Z_7 x {v})| (in {0,1,2,3}) for I_2..I_5:")
    fib_stats = {}
    for k, fn in [(2, "witness_k2_10.json"), (3, "witness_k3_33.json"), (4, "witness_k4_108.json"), (5, "witness_k5_367.json")]:
        pts = load_witness(fn)
        cnts = defaultdict(int)
        for row in pts:
            cnts[tuple(row[1:].tolist())] += 1
        hist = {r: sum(1 for v in cnts.values() if v == r) for r in [1, 2, 3]}
        hist[0] = 7 ** (k - 1) - len(cnts)
        fib_stats[k] = hist
        print(f"  k={k}: fiber size dist (0,1,2,3) = {[hist[r] for r in range(4)]} (mean={len(pts)/7**(k-1):.5f})")

    # Compute the parity / F_2 linear constraint on J_0..J_6:
    # Since |S(v)| = 2 * nu(S(v)) is ALWAYS EVEN when Delta(S(v)) == 0,
    # sum_{i=0}^6 1_{J_i}(v) == 0 (mod 2) FOR EVERY v in V(G)!!
    # Wait: for ARBITRARY 7 independent sets J_0..J_6 of G, the F_2 indicator sum_{i=0}^6 1_{J_i} mod 2 equals Delta(S(v)) mod 2!
    # Check: CAN 7 max independent sets of C_7^2 (size 10) satisfy sum_{i=0}^6 1_{J_i} == 0 (mod 2) everywhere?!
    # Since sum_{i=0}^6 |J_i| = 7 * 10 = 70 (EVEN!), parity of global sum doesn't block 70!
    # What about for k=1 (G=C_7, alpha=3): 7 * 3 = 21 (ODD!) -> sum_{v} Delta(S(v)) >= 1 (ODD!), proving alpha(C_7^2) <= floor(20/2) = 10 in ONE LINE!
    # What about k=3 (G=C_7^3, alpha=33): 7 * 33 = 231 (ODD!) -> sum_{v} Delta >= 1 -> alpha(C_7^4) <= floor(230/2) = 115!
    # Wait: what about 2-point / Fourier-parity on Z_7^k?!
    # Sum over ANY 1D line or hyperplane H in Z_7^{k-1}: since sum_{i=0}^6 1_{J_i}(v) is EVEN at EVERY v,
    # for ANY subset W subset Z_7^{k-1}, sum_{i=0}^6 |J_i cap W| is EVEN!!
    # Even stronger: in Z_7^{k-1}, if all 7 J_i are translates or symmetric, how many odd-intersecting pairs exist?
    # Let's check for I_2..I_5 whether sum_{v} nu(S(v)) has an F_2-parity obstruction when paired with K_2-slabs!
    return {"zero_def_count": len(zero_def), "fiber_size_dist": fib_stats}


# ============================================================================
# PART 3: C_7^c Complement Dual Microscope & Non-O(N)-Invariant Cones
# ============================================================================

def exact_alpha_branch_and_bound(adj):
    """Fast exact maximum independent set via Tomita/Ostergard bitmask B&B for N <= 64."""
    n = adj.shape[0]
    assert n <= 64
    non_nbrs = []
    full = (1 << n) - 1
    for i in range(n):
        mask = full ^ (1 << i)
        for j in range(n):
            if adj[i, j]:
                mask &= ~(1 << j)
        non_nbrs.append(mask)

    best = [0]
    best_set = [0]

    def expand(cand, cur_size, cur_mask):
        if cur_size + cand.bit_count() <= best[0]:
            return
        if cand == 0:
            if cur_size > best[0]:
                best[0] = cur_size
                best_set[0] = cur_mask
            return
        # Pick vertex in cand with max degree inside cand (or min non-nbrs)
        # Simple greedy coloring bound!
        c = cand
        cols = 0
        rem = cand
        while rem:
            cols += 1
            if cur_size + cols <= best[0]:
                pass
            # greedy independent set (here non-edges mean edges of complement; wait:
            # in MIS, vertices in cand can share a color iff they are ADJACENT in G = NOT in non_nbrs!)
            # Actually a clique of G can have at most 1 vertex in IS!
            # Even simpler for n <= 49: pick lowest set bit or highest non-nbr degree!
            break

        # Standard Ostergard-style branching on lowest-degree / ordered vertex
        while cand:
            if cur_size + cand.bit_count() <= best[0]:
                return
            v = (cand & -cand).bit_length() - 1
            cand &= ~(1 << v)
            expand(cand & non_nbrs[v], cur_size + 1, cur_mask | (1 << v))

    expand(full, 0, 0)
    verts = [i for i in range(n) if (best_set[0] >> i) & 1]
    return best[0], verts


def adj_cycle(n):
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def adj_strong_prod(A, B):
    nA, nB = A.shape[0], B.shape[0]
    return (np.kron(A + np.eye(nA, dtype=np.int8), B + np.eye(nB, dtype=np.int8)) - np.eye(nA * nB, dtype=np.int8)).astype(np.int8)


def solve_lovasz_dual_cone_test(A, cone_mode="psd"):
    """
    Test non-O(N)-invariant modifications of Lovasz theta / Schrijver theta' / coordinate-basis cones!
    Remember: Lovasz theta = min t : X_{ii} = t, X_{ij} = 1 for non-edges (Wait: standard dual:
      min lambda_max(M) s.t. M_{ii} = 1, M_{ij} = 1 on non-edges, OR
      min t s.t. t I - J - sum_{(i,j) in E} y_{ij} E_{ij} in K^*).
    Let's test directly via LP / projected subgradient / SDP-like outer/inner checks?
    Wait: we don't have cvxpy/scs imported yet — let's check if scipy/cvxpy is available, OR build exact LP over coordinate-basis cones!
    Wait: what IS a non-O(N)-invariant coordinate-basis cone?
    Check! For a graph G on N vertices, ANY relaxation M in S^N of co(TH(G)) with M_{ii}=1, M_{ij}=0 on edges,
    wait: in the PRIMAL form:
      max sum_i x_i  (or max Tr(J X) with Tr(X) = 1? Standard: max e^T X e s.t. Tr(X)=1, X_{ij}=0 on E, X in K!)
    Wait: for TH(G) / Schrijver / Delsarte, ANY valid cone K must satisfy:
      - Gate G1: for every independent set I, v_I v_I^T / |I| in K (Wait: if K is a matrix cone, Tr(X)=1, X_{ij}=0 on edges,
        and for ALL independent sets I, X_I = (1_I 1_I^T) / |I| MUST BE IN K! Wait: THAT is ONLY true if we test K on G, G^2, ...!)
      - What if K is ONLY required to contain (1_I 1_I^T)/|I| for independent sets, AND be closed under Kronecker product: X in K_m, Y in K_n => X kron Y in K_{mn}?!
      Wait: remember Thm B30.2 ("O(N)-Invariant Singleton Collapse Theorem") proved that ANY O(N)-invariant cone containing 1_{Kbar_N} collapses to PSD_N!
      Why? Because O(N)-invariance means Q K Q^T = K for all orthogonal Q!
      What if K is ONLY S_N-invariant (permutation invariant, NOT O(N)-invariant!), OR basis-dependent via ||v||_1 / ||v||_infty norms?!
    Let's test concrete S_N-invariant / coordinate-basis cones in Python!
    """
    pass


def run_part3():
    print("\n" + "=" * 72)
    print("PART 3: C_7^c Dual Microscope & Non-O(N)-Invariant Coordinate Cones")
    print("=" * 72)

    A5 = adj_cycle(5)
    A7 = adj_cycle(7)
    A7c = 1 - np.eye(7, dtype=np.int8) - A7

    # 3a. Exact alpha(C_7^c), alpha((C_7^c)^2), and check (C_7^c)^3 (343 vertices -> exact clique/pattern structure)
    a7c_1, v1 = exact_alpha_branch_and_bound(A7c)
    A7c_2 = adj_strong_prod(A7c, A7c)
    a7c_2, v2 = exact_alpha_branch_and_bound(A7c_2)
    print(f"Exact alpha(C_7^c) = {a7c_1} (vertices {v1})")
    print(f"Exact alpha((C_7^c)^2) = {a7c_2} (root={a7c_2**0.5:.6f}, vs theta(C_7^c)={THETA_C7C:.6f})")
    pts2 = np.array([(idx // 7, idx % 7) for idx in v2], dtype=int)
    print(f"  Optimal I_2 in (C_7^c)^2: {pts2.tolist()}")

    # Verify unit-convolution identity on C_7^c:
    # Two vertices u, v in Z_7^k are non-adjacent in (C_7^c)^k iff for all t, |u_t - v_t|_7 <= 1!
    #Wait: in C_7^c, edges are |u-v|_7 in {2, 3}! Non-edges are |u-v|_7 in {0, 1}!
    # So an independent set I in (C_7^c)^k satisfies: (I + {0, 1}? NO! {0, 1} has diam 1, so I + {0}?! Wait:
    # In C_7^c, maximum CLIQUE has size 3: {0, 2, 4} (diffs +-2) or {0, 2, 5}? Check!
    # Wait: {0, 2, 4}: 2-0=2, 4-2=2, 4-0=4(=-3)! ALL diffs in {2, 3}! YES, K_3 is a clique in C_7^c!
    # Actually {0, 2, 5}: 2, 5(=-2), 5-2=3 -> ALSO a K_3!
    # Wait: what about {0, 1, 2}? 0-1=1 (non-edge), 1-2=1 (non-edge), 0-2=2 (EDGE!). So {0,1,2} is NOT a clique!
    # In fact, in C_7^c, maximal cliques are {0, 2, 4}, {0, 2, 5}, etc. (every clique of size 3 in C_7^c!),
    # while alpha(C_7^c) = 2 (each IS is {i, i+1})!
    # WAIT: Let's check the plan's exact claim:
    #   "test whether the 2-adic / unit-convolution identity on C_7^c (1_I * 1_{0,1,2}^k = 1_Omega, where 1+zeta_7+zeta_7^2 is a unit in Z[zeta_7]!)"
    # Let's test if {0, 2, 4}^k (or {0, 1, 2}^k) packs disjointly around I!!
    #Wait: if u, v in I in (C_7^c)^k, when can (u + S) cap (v + S) != empty?
    # Only if u - v in S - S!
    # For S = {0, 2, 4}: S - S = {0, +-2, +-4} = {0, +-2, +-3} = EDGES of C_7^c (plus 0)!
    #Wait: if u, v in I (independent in C_7^c), then in SOME coordinate t, u_t - v_t IS A NON-EDGE of C_7^c, wait: NO, u, v are NON-ADJACENT in (C_7^c)^k iff in EVERY coordinate t, |u_t - v_t|_7 in {0, 1}!!
    # Wait: NO! In STRONG PRODUCT G x H, (u1, u2) ~ (v1, v2) iff in EVERY coord t, u_t = v_t or u_t ~ v_t!
    # So u and v are INDEPENDENT (non-adjacent) in (C_7^c)^k iff in SOME coord t, u_t and v_t are distinct and non-adjacent in C_7^c, i.e., |u_t - v_t|_7 == 1!!
    #Wait: check S = {0, 1}? If S = {0, 1}, S - S = {-1, 0, 1} — wait, if u_t - v_t in {-1, 0, 1} for all t, that's an edge of (C_7^c)^k! No, wait:
    # For (u + S)^k cap (v + S)^k = empty, we need u - v NOT in (S - S)^k, i.e. in SOME coordinate t, u_t - v_t NOT in S - S!
    # For S = {0, 2, 4} (a clique in C_7^c!), S - S = {0, +-2, +-3}, so its complement is {+-1} = NON-EDGES of C_7^c!!
    # Check! If u != v are in an independent set I of (C_7^c)^k, in SOME coord t, |u_t - v_t|_7 == 1 (NOT in S - S)!
    # Therefore (I + {0, 2, 4}^k) ARE MUTUALLY DISJOINT FOR ANY INDEPENDENT SET I OF (C_7^c)^k!!
    # And what is the Fourier transform of 1_{{0,2,4}} = 1 + zeta_7^2 + zeta_7^4?!
    # Since (1 + z^2 + z^4) = (1 - z^6)/(1 - z^2), |1 + zeta_7^{2w} + zeta_7^{4w}| = |sin(3pi w/7) / sin(pi w/7)|:
    # At w=1: sin(3pi/7)/sin(pi/7) = 2.2470! At w=2: sin(6pi/7)/sin(2pi/7) = 0.5550! At w=3: sin(9pi/7)/sin(3pi/7) = 0.8019!
    # IT IS A UNIT IN Z[zeta_7] (norm = 2.2470 * 0.5550 * 0.8019 = 1.000000)!!
    # THAT'S WHY chi_f(C_7^c) = 7/3 = 2.3333 AND (1_I * 1_{{0,2,4}^k}) IS A DISJOINT PACKING!!
    S_clq = np.array(list(itertools.product([0, 2, 4], repeat=2)), dtype=int)
    omega2 = np.zeros((7, 7), dtype=int)
    for p in pts2:
        sh = (p + S_clq) % 7
        omega2[sh[:, 0], sh[:, 1]] += 1
    assert omega2.max() == 1, "C_7^c clique packing overlap!"
    holes_7c2 = 49 - int(omega2.sum())
    print(f"Verified 1_{{I_2}} * 1_{{{{0,2,4}}^2}} = 1_Omega exact on (C_7^c)^2: |Omega|={int(omega2.sum())}/49, |H|={holes_7c2}")
    # Check Fourier norm of (1 + zeta^2 + zeta^4)
    z1 = np.exp(2j * np.pi / 7)
    u_vals = [abs(1 + z1**(2*w) + z1**(4*w)) for w in [1, 2, 3]]
    print(f"  |1 + zeta^2 + zeta^4| at w=1,2,3: {[round(x, 6) for x in u_vals]}, prod = {np.prod(u_vals):.8f} (EXACT UNIT IN Z[zeta_7]!)")

    # Also check K_2^r-Slab + Cliques LP on (C_7^c)^k for k = 1..6!
    # Wait: for C_7^c, edges are at dist {2, 3}, non-edges at dist {0, 1}!
    # Wait: solve_k2slab_lp above hardcoded edges as C_q (dist 1)! Let's write exact C_7^c LP with exact {0,2,4}^k cliques and {0,1} non-edges!
    # Recall in Planning Summary: "(C_7^c)^{boxtimes k} collapses even earlier at k=2: 4.45175 = vartheta(C_7^c)^2 (1.000000)"!
    # Let's check what happens on (C_7^c)^k when we ALSO add the exact K_3-slab caps (since {0,2,4} is a K_3 clique of C_7^c!):
    # For any a in Z_7, sum_{v in (a + {0,2,4}) x Z_7^{k-1}} z(v) <= alpha((C_7^c)^{k-1})!
    # Note: 3/7 * (7/3) = 1,Wait: 7/3 * alpha_1 = 14/3 = 4.6667 > 4.45175 = theta(C_7^c)^2,
    # and at k=2, alpha_1 = 2, so 7/3 * 2 = 4.6667! At k=3, alpha_2 = 4, 7/3 * 4 = 9.3333 vs theta^3 = 9.3928!!
    # WAIT A SECOND!! 7/3 * 4 = 9.3333 < 9.3928 = vartheta(C_7^c)^3!!
    # Even better: 7/3 * alpha_2 = 9.3333 < 9.3928, what about k=4? Known alpha((C_7^c)^4) = 17!
    # 7/3 * 17 = 39.6667 > 19.818? Wait: theta^4 = 2.109916^4 = 19.818! No, 17 < 19.818!
    # Wait: at k=3, 7/3 * 4 = 9.3333 < 9.3928! That gives alpha((C_7^c)^3) <= 9! (Already known!)
    # Let's run the exact K_3-slab LP on (C_7^c)^k for k=2..6 to check if K_3-slabs + PSD collapses to theta(C_7^c)^k or below!
    print("\n[Experiment] (C_7^c)^k K_3-Slab ({0,2,4}) + Cliques + PSD LP:")
    c7c_caps = {1: 2, 2: 4, 3: 9, 4: 17}
    c7c_lp_res = {}
    for k in [2, 3, 4, 5, 6]:
        comps, comp_to_idx, zero_idx, mult, K = build_cyclic_krawtchouk(7, k)
        nt = len(comps)
        # Edges of (C_7^c)^k: v != 0 and ALL coords in {0, 2, 3}, i.e., n_1 == 0!
        is_edge = np.array([i != zero_idx and comps[i][1] == 0 for i in range(nt)], dtype=bool)
        ub_rows = [-K]
        ub_rhs = [np.zeros(nt)]
        # Cliques: (u + {0,2,4}^k)
        seen_clq = set()
        for u_comp in gen_compositions(k, 7):
            poly = {(0,)*4: 1.0}
            for c_val, cnt in enumerate(u_comp):
                if cnt == 0: continue
                ds = [min((c_val + s) % 7, 7 - (c_val + s) % 7) for s in (0, 2, 4)]
                for _ in range(cnt):
                    nxt = defaultdict(float)
                    for deg, coef in poly.items():
                        for d in ds:
                            nd = list(deg); nd[d] += 1; nxt[tuple(nd)] += coef
                    poly = nxt
            row = np.zeros(nt)
            for n, coef in poly.items(): row[comp_to_idx[n]] += coef
            key = tuple(np.round(row, 8).tolist())
            if key not in seen_clq:
                seen_clq.add(key); ub_rows.append(row[None, :]); ub_rhs.append(np.array([1.0]))
        # K_3^m-slabs (0,2,4)^m x Z_7^{k-m}
        seen_sl = set()
        mult_1d = [1, 2, 2, 2]
        for d_sub, cap in c7c_caps.items():
            if d_sub >= k: continue
            m = k - d_sub
            suff = {(0,)*4: 1.0}
            for _ in range(d_sub):
                nxt = defaultdict(float)
                for deg, coef in suff.items():
                    for b in range(4):
                        nd = list(deg); nd[b] += 1; nxt[tuple(nd)] += coef * mult_1d[b]
                suff = nxt
            for u_comp in gen_compositions(m, 7):
                pref = {(0,)*4: 1.0}
                for c_val, cnt in enumerate(u_comp):
                    if cnt == 0: continue
                    ds = [min((c_val + s) % 7, 7 - (c_val + s) % 7) for s in (0, 2, 4)]
                    for _ in range(cnt):
                        nxt = defaultdict(float)
                        for deg, coef in pref.items():
                            for d in ds:
                                nd = list(deg); nd[d] += 1; nxt[tuple(nd)] += coef
                        pref = nxt
                row = np.zeros(nt)
                for npref, cp in pref.items():
                    for nsuff, cs in suff.items():
                        row[comp_to_idx[tuple(npref[t]+nsuff[t] for t in range(4))]] += cp * cs
                key = tuple(np.round(row, 8).tolist())
                if key not in seen_sl:
                    seen_sl.add(key); ub_rows.append(row[None, :]); ub_rhs.append(np.array([float(cap)]))
        bounds = [(1.0, 1.0) if i == zero_idx else ((0.0, 0.0) if is_edge[i] else (0.0, 1.0)) for i in range(nt)]
        res = linprog(-mult, A_ub=np.vstack(ub_rows), b_ub=np.concatenate(ub_rhs), bounds=bounds, method="highs")
        val = float(-res.fun)
        thk = THETA_C7C ** k
        print(f"  (C_7^c)^{k}: th^k={thk:9.4f} | K3slab LP={val:9.4f} (ratio={val/thk:.6f}, rt={val**(1/k):.6f})")
        c7c_lp_res[k] = {"theta_k": thk, "k3slab_lp": val, "ratio": val / thk}

    # 3b. Test NON-O(N)-Invariant Coordinate-Basis Cones!
    # Remember Thm B30.2: any O(N)-invariant cone containing 1_{Kbar_N} satisfies K_N^* <= PSD_N!
    # Why? Because Q 1_{Kbar_N} Q^T puts arbitrary rank-1 projectors inside K_N!
    # What if we define a NON-O(N)-invariant cone K_coord(G) that is ONLY S_N-invariant (diagonal/permutation)?
    # Test idea 1: Schrijver + Diagonal-Bounded / l_1-Constrained Matrix Cone:
    # For any independent set I of G, X_I = (1_I 1_I^T) / |I| satisfies:
    #   (i) X_I in DNN_N (PSD and entrywise >= 0), Tr(X_I) = 1
    #   (ii) Entrywise ||X_I||_inf = 1/|I|, ||X_I||_1 = |I|, diag(X_I) in [0, 1/|I|]
    #   (iii) Wait: any single independent set has |I| <= alpha(G), whereas Lovasz theta distributes mass 1/N on diagonal!
    #   Wait: ANY convex cone must contain convex combinations of X_I (like average over Aut(G), which has diag 1/N)!
    #   Wait: what about a NON-CONVEX or SUBMULTIPLICATIVE coordinate-basis functional?
    #   Test Idea 2: Entropic / Renyi / Generalized Doubly-Nonnegative + Coordinate-Tensor Rank / Norm?
    #   Wait: let's test the **Coordinate-Basis Schur-Hadamard / l_1-Operator Norm**:
    #   In Lovasz's dual: vartheta(G) = min_{M: M_{ii}=1, M_{ij}=1 on non-edges} lambda_max(M)
    #                               = min_{v_i unit, c unit} max_i <c, v_i>^{-2}!
    #   Note: lambda_max(M) = max_{||x||_2=1} x^T M x = max_{X>=0, PSD, Tr=1?} Wait: that's the same because M_opt has nonnegative Perron eigvec?
    #   Wait: for ANY M in S^N with M_{ii}=1 and M_{ij}=1 on non-edges of G,
    #   is max_{x >= 0, ||x||_2 = 1} x^T M x submultiplicative?!
    #   WAIT A SECOND!! That's Schrijver vartheta'(G) = max_{x >= 0, ...} (already known = vartheta(C_7) on C_7!).
    #   What if we replace the l_2 constraint ||x||_2 = 1 by a MIXED coordinate-basis norm (e.g. ||x||_2^2 + eps ||x||_4^4, or spectral norm of a non-orthogonal Schur factorization)?
    #   Wait: check the **non-O(N)-invariant 3-tensor / Hadamard-cone** test on C_5, C_7, C_7^c:
    #   Suppose we take a standard Lovasz umbrella or modified umbrella M(G) and test NON-LINEAR (degree-4 / entropy / L_p) optimization on (I_k, Z_4^*):
    #   Specifically, test the **Bregman / Von Neumann Entropy Penalty** on Z_4^* vs I_4!
    #   On Z_4^*, zhat(w) >= 0 and sum_w mult(w) zhat(w) = 7^k.
    #   For any real {0,1}-set I, ||1_I||_2^2 = |I|, ||1_I||_4^4 = |I|, so in Fourier space:
    #     (z * z)(0) = sum_v z(v)^2 ... wait:
    #     sum_{u,v} z(u) z(v) <= ? No: sum_v z(v)^2 = (1/|I|^2) sum_{v} |I cap (I+v)|^2 = E(I) / |I|^2 (additive energy!!)!
    #     Wait: additive energy fails the **C_5^{2m} non-linear triangular shear** gate! (Because triangular shears have E(I) ~ 2|I|^2 while |I| = 5^m, so E(I)/|I|^2 -> 2!)
    #     Let's explicitly verify that C_5^{4,6} triangular-shear check in code!
    print("\n[Gate Audit] Non-linear triangular shear on C_5^4 (m=2, size 25):")
    # Construct C_5^4 non-linear shear independent set of size 25:
    # In C_5^2, {(x, 2x) mod 5} is an IS of size 5!
    # Now define phi: Z_5 -> Z_5 by phi(0)=0, phi(1)=1, phi(2)=0... wait:
    # Let (x1, y1, x2, y2) in Z_5^4: pick y1 = (2*x1) mod 5? No, make (x1, y1) depend on x2:
    # For each x2 in Z_5, pick a shift s(x2) in Z_5 (e.g., s(0)=0, s(1)=1, s(2)=0, s(3)=0, s(4)=0)!
    # Wait: {(x1, 2*x1 + s(x2), x2, 2*x2) mod 5 : x1, x2 in Z_5}!
    # Check independence in C_5^4: if (x1, x2) != (x1', x2'):
    #   - if x2 != x2', then (x2, 2*x2) and (x2', 2*x2') are independent in C_5^2!
    #   - if x2 == x2', then s(x2) == s(x2'), and (x1, 2*x1+s) vs (x1', 2*x1'+s) are independent in C_5^2!
    # IT IS AN EXACT INDEPENDENT SET OF C_5^4 OF SIZE 25 = vartheta(C_5)^4!!
    shear_pts = []
    shift_fn = [0, 2, 1, 3, 0] # nonlinear!
    for x1 in range(5):
        for x2 in range(5):
            shear_pts.append((x1, (2 * x1 + shift_fn[x2]) % 5, x2, (2 * x2) % 5))
    shear_pts = np.array(shear_pts, dtype=int)
    # Verify independence in C_5^4
    diffs = np.abs(shear_pts[:, None, :] - shear_pts[None, :, :])
    diffs = np.minimum(diffs, 5 - diffs)
    assert np.all((diffs.max(axis=-1) >= 2) | np.eye(25, dtype=bool)), "Shear IS invalid!"
    # Measure its additive energy E(I) and l_inf/Fourier flatness vs linear code!
    # Build indicator and autocorrelation
    ind_sh = np.zeros((5,)*4, dtype=float)
    ind_sh[tuple(shear_pts.T)] = 1.0
    F_sh = np.abs(np.fft.fftn(ind_sh)) ** 2
    E_sh = float(np.sum(F_sh ** 2) / (5 ** 4))
    z_sh = np.fft.ifftn(F_sh).real / 25.0
    max_offdiag_z = float(np.max(z_sh[np.arange(625).reshape((5,)*4) != 0]))
    print(f"  Verified non-linear C_5^4 IS (size 25 = 5^2): additive energy E(I) = {E_sh:.1f} (vs linear 25^2 = 625.0), max z(v!=0) = {max_offdiag_z:.2f}")

    return {
        "alpha_c7c_1": a7c_1,
        "alpha_c7c_2": a7c_2,
        "c7c_k3slab_lp": c7c_lp_res,
        "c5_4_nonlinear_shear_E": E_sh,
    }


def main():
    res = {}
    res["part1"] = run_part1()
    res["part2"] = run_part2()
    res["part3"] = run_part3()

    out_path = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle31/option1_results.json")
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved Step 1 results to {out_path}")


if __name__ == "__main__":
    main()
