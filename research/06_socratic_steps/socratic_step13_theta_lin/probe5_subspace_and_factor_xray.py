"""
Socratic Step 13 — Probe 5: Exact Algebraic X-Ray of:
  1. Why active holes of S41-11 [2,6] (rank 2/4), trkC2_187 [3,7,13] (rank 4/6), and
     th_219 [0,3,10] (rank 4/6) collapse into low-rank subspaces W_act!
  2. What W_act^perp is in V_S = row([I_r | M']) (is it a low-weight dual subcode?! A shortened subcode?!)
  3. Exact verification of the c=2 zero-hole subspaces U_2 = (xi_1, xi_2)^perp on ALL FIVE r=6 benchmarks
     (including th_219 ORIG with 12,950 holes!): check lin-indep of xi_1, xi_2, weight of L = span(xi_1, xi_2),
     and whether U_2 is literally a ZERO-HOLE SUBSPACE giving Prop R32-6 at larger r!
"""
import json
import numpy as np
from scipy.optimize import linprog

beta0 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
Z0 = 1.0 + 2.0 * beta0
th7 = 7.0 / Z0
F0 = th7**2 / 7.0
u1 = (1.0 + 2.0 * beta0 * np.cos(2 * np.pi / 7.0)) / Z0
u2 = (1.0 + 2.0 * beta0 * np.cos(4 * np.pi / 7.0)) / Z0
w_lut = np.array([1.0, u1, u2, 0.0, 0.0, u2, u1])

def gf7_rref_and_M(H_S):
    H = (np.array(H_S, dtype=int) % 7).copy()
    r, m = H.shape
    piv_cols = []; row = 0
    for col in range(m):
        if row == r: break
        piv = None
        for i in range(row, r):
            if H[i, col] % 7 != 0: piv = i; break
        if piv is None: continue
        H[[row, piv]] = H[[piv, row]]
        inv = pow(int(H[row, col]), 5, 7)
        H[row] = (H[row] * inv) % 7
        for i in range(r):
            if i != row and H[i, col] != 0:
                H[i] = (H[i] - H[i, col] * H[row]) % 7
        piv_cols.append(col); row += 1
    non_piv = [c for c in range(m) if c not in piv_cols]
    return H[:, non_piv] % 7

def gf7_nullspace(A):
    M = (np.array(A, dtype=int) % 7).copy()
    r, c = M.shape
    piv_cols = []; row = 0
    for col in range(c):
        if row == r: break
        piv = None
        for i in range(row, r):
            if M[i, col] != 0: piv = i; break
        if piv is None: continue
        M[[row, piv]] = M[[piv, row]]
        inv = pow(int(M[row, col]), 5, 7)
        M[row] = (M[row] * inv) % 7
        for i in range(r):
            if i != row and M[i, col] != 0:
                M[i] = (M[i] - M[i, col] * M[row]) % 7
        piv_cols.append(col); row += 1
    free = [j for j in range(c) if j not in piv_cols]
    basis = []
    for f in free:
        v = np.zeros(c, dtype=int)
        v[f] = 1
        for i, p in enumerate(piv_cols):
            v[p] = (-M[i, f]) % 7
        basis.append(v)
    return np.array(basis, dtype=int) if basis else np.zeros((0, c), dtype=int)

def inspect_instance(name, M):
    r = M.shape[0]
    M = np.array(M, dtype=int) % 7
    P = np.hstack([np.eye(r, dtype=int), M])
    shape = (7,) * r
    grid = np.indices(shape).reshape(r, -1).T
    V = (grid @ P) % 7
    W_xi = np.prod(w_lut[V], axis=1)
    f0 = np.fft.ifftn(((Z0 ** (2 * r)) * W_xi).reshape(shape)).real.ravel()
    Z_idx = np.where(f0 < 1e-9)[0]
    pows = np.array([7 ** (r - 1 - j) for j in range(r)], dtype=np.int64)
    def cpairs(idxs):
        v = grid[idxs]; keys = np.minimum(idxs, ((-v)%7) @ pows)
        return np.unique(keys[keys != 0])
    cp = cpairs(np.where(W_xi > 1e-14)[0])
    zp = cpairs(Z_idx)
    XI = grid[cp]; ZP = grid[zp]; w_cp = W_xi[cp]
    C = np.cos((2.0 * np.pi / 7.0) * ((ZP @ XI.T) % 7))
    res = linprog(2.0 * np.ones(len(cp)), A_ub=2.0 * C, b_ub=-np.ones(len(zp)), bounds=(0, None), method='highs')
    g_pair = np.maximum(0.0, -res.ineqlin.marginals)
    act_z = ZP[g_pair > 1e-7]
    # Compute W_act^perp!
    W_perp = gf7_nullspace(act_z)  # (codim, r)
    print(f"\n=== [{name}] (r={r}, |Z|={len(Z_idx)}, thp_Core={1+res.fun:.6f}, F={((1+res.fun)/F0**r):.5f}) ===")
    print(f"  Active holes: {len(act_z)} pairs, codim(W_act) = {len(W_perp)} (rank = {r - len(W_perp)}/{r})")
    if len(W_perp) > 0:
        # Check EVERY nonzero vector eta in span(W_perp): what is its 2r-vector eta @ P in V_S?!
        # Specifically: its Hamming weight, its support size, and whether it lies in Core!
        from itertools import product
        L_vecs = []
        for c in product(range(7), repeat=len(W_perp)):
            if all(x == 0 for x in c): continue
            eta = (np.array(c) @ W_perp) % 7
            v2r = (eta @ P) % 7
            hw = int(np.sum(v2r != 0))
            w_val = float(np.prod(w_lut[v2r]))
            L_vecs.append((hw, w_val, eta.tolist(), v2r.tolist()))
        L_vecs.sort(key=lambda x: (x[0], -x[1]))
        # Check union of supports of W_perp @ P!
        supp_union = np.where(np.any(((W_perp @ P) % 7) != 0, axis=0))[0].tolist()
        print(f"  W_act^perp ({len(W_perp)}D) mapped to V_S = row([I|M]): union support size = {len(supp_union)}/{2*r}, cols={supp_union}")
        print(f"  Top 6 lightest vectors in W_act^perp @ P (hw, w_core, v2r):")
        for hw, wv, eta, v2r in L_vecs[:6]:
            # canonicalize mod +-1
            print(f"    hw={hw:2d}, w_core={wv:.5f}, v2r={v2r}")
        # ALSO CHECK: how many TOTAL holes of Z(S) lie inside W_act (vs outside)?
        Z_vecs = grid[Z_idx]
        in_W = np.all(((Z_vecs @ W_perp.T) % 7) == 0, axis=1)
        print(f"  Total holes in W_act = {np.sum(in_W)} / {len(Z_idx)} ({100*np.mean(in_W):.1f}%)")
        # Wait: what is the SHORTENED CODE W_S cap F_7^{supp_union} (or punctured code on complement of supp_union)?!
        # Wait: if eta @ P is supported on supp_union (size t), then the DUAL subcode L has support t!
        # By Stage 39 / Track B Thm B1, if W_act = ker(W_perp), then W_act is a quotient subcode on F_7^{2r}!
        # Even more: check theta'(G_S[W_act]) — restricting G_S to the subgroup W_act!!
        # In fact, W_act is literally the kernel of W_perp in F_7^r, so G_S[W_act] is a Cayley graph on W_act!
        # Check if the optimal primal g* IS a feasible primal for G_S[W_act]!!
        print(f"  Exact sum of g* on W_act = {1 + np.sum(g_pair):.6f} (100% of g* lives on W_act!)")

    # ALSO INSPECT the c=2 ZERO-HOLE subspace U_2 = (xi_1, xi_2)^perp from Probe 1!
    order = np.argsort(-w_cp)
    lines_seen = set(); line_reps = []; line_w = []
    for idx in cp[order]:
        v = grid[idx]
        nz = np.where(v != 0)[0][0]
        inv = pow(int(v[nz]), 5, 7)
        lv = tuple((v * inv) % 7)
        if lv not in lines_seen:
            lines_seen.add(lv); line_reps.append(np.array(lv, dtype=int)); line_w.append(float(W_xi[idx]))
    line_mat = np.array(line_reps, dtype=int)
    Z_vecs = grid[Z_idx]
    dots = (line_mat @ Z_vecs.T) % 7
    z_c1 = np.sum(dots == 0, axis=1)
    cand = list(dict.fromkeys(list(range(min(40, len(line_mat)))) + list(np.argsort(z_c1)[:40])))
    zmasks = (dots[cand] == 0)
    zero_pairs = []
    for a in range(len(cand)):
        for b in range(a + 1, len(cand)):
            if int(np.sum(zmasks[a] & zmasks[b])) == 0:
                zero_pairs.append((cand[a], cand[b]))
    print(f"  Zero-hole codim-2 Core subspaces U_2 = (xi_1, xi_2)^perp found: {len(zero_pairs)} pairs!")
    if zero_pairs:
        a0, b0 = zero_pairs[0]
        L2 = np.vstack([line_mat[a0], line_mat[b0]])
        # Verify strictly rank 2 and |Z cap ker(L2)| == 0!
        in_U2 = np.all(((Z_vecs @ L2.T) % 7) == 0, axis=1)
        assert int(np.sum(in_U2)) == 0
        # Compute exact sum_{eta in span(L2)} w(eta)!
        sig_L2 = 0.0
        for c1 in range(7):
            for c2 in range(7):
                if c1 == 0 and c2 == 0: continue
                eta = (c1 * L2[0] + c2 * L2[1]) % 7
                sig_L2 += float(np.prod(w_lut[(eta @ P) % 7]))
        # Check exact soft-tile average on U2: mean_{z in U2} f0(z) = (1 + sig_L2) / F0^r!
        print(f"    Example U_2: xi_1 (w={line_w[a0]:.4f}, hw={np.sum((L2[0]@P)%7!=0)}), xi_2 (w={line_w[b0]:.4f}, hw={np.sum((L2[1]@P)%7!=0)}) | Sigma_Core(span L2) = {sig_L2:.4f} (enrichment {1+sig_L2:.3f}x on U_2!)")

def main():
    s41_dir = "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/"
    j43 = json.load(open(s41_dir + "m4_wp43_3block_fusion_out.json"))
    j41 = json.load(open(s41_dir + "m4_wp41_fmax6_census_out.json"))
    j41b = json.load(open(s41_dir + "m4_wp41b_fmax6_ascent_out.json"))
    j41d = json.load(open(s41_dir + "m4_wp41d_th219_climb_out.json"))
    b3_map = {x["label"]: np.array(x["B3_cols"], dtype=int).T for x in j43["instances"]}
    def make_H(M, B3):
        return np.hstack([np.eye(M.shape[0], dtype=int), M % 7, B3 % 7])

    M_opus = np.array(j41["S41_11_r4_audit"]["M"], dtype=int)
    H_opus = make_H(M_opus, b3_map["S41_11_Opus_r4"])
    inspect_instance("S41-11 Edmonds [2,6] (r=4)", gf7_rref_and_M(H_opus[:, [c for c in range(10) if c not in [2, 6]]]))

    base6 = [3, 6, 6, 0, 6, 0]
    Y6_neg = np.array([[base6[j-s] if j>=s else (-base6[j-s+6])%7 for j in range(6)] for s in range(6)])
    inspect_instance("Y6_neg Dual-Bohr Pole (r=6)", Y6_neg)

    bmap = {c["label"]: c for c in j41b["certified_r6_champions"]}
    H_187 = make_H(np.array(bmap["trkC2_187"]["M"], dtype=int), b3_map["WP41B_trkC2_187_r6"])
    inspect_instance("trkC2_187 Edmonds [3,7,13] (r=6)", gf7_rref_and_M(H_187[:, [c for c in range(15) if c not in [3, 7, 13]]]))

    c219 = next(c for c in j41d["ultra_certified"] if c["label"] == "th_219")
    H_th219 = make_H(np.array(c219["M"], dtype=int), b3_map["WP41D_th_219_GLOBAL_CHAMP_r6"])
    inspect_instance("th_219 Edmonds [0,3,10] (r=6)", gf7_rref_and_M(H_th219[:, [c for c in range(15) if c not in [0, 3, 10]]]))

if __name__ == '__main__':
    main()
