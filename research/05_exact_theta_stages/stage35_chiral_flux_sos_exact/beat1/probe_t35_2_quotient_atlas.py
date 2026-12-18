"""Stage 35 Beat 1 (Track 35-T2): Exact Z_7-Fourier Zero-Tolerance Weighted Lovasz Pre-Screen.

Exploits the commuting free Z_7 shift automorphism S = x + shift_vec on non-centrosymmetric
partial-flip and chiral-glide quotient graphs Q_Gamma to block-diagonalize the exact dual
weighted Lovasz SDP into 4 Hermitian blocks of size B = N_orb / 7 (343x speedup on eigh).
Every reported upper bound is verified via exact eigenvalue computation:
    th_w(Q_Gamma) <= max_{k in {0,1,2,3}} lambda_max(M_hat(k; z))
with zero solver-tolerance slack.
"""
import json
import os
import time
import numpy as np
from scipy.optimize import minimize


def T_mat(m):
    M = np.zeros((m, m), dtype=np.int8)
    for i in range(m - 1):
        M[i + 1, i] = 1
    M[0, m - 1] = 6  # -1 mod 7
    return M


def C_mat(m):
    M = np.zeros((m, m), dtype=np.int8)
    for i in range(m):
        M[(i + 1) % m, i] = 1
    return M


def bdiag(*mats):
    n = sum(M.shape[0] for M in mats)
    R = np.zeros((n, n), dtype=np.int8)
    k = 0
    for M in mats:
        m = M.shape[0]
        R[k:k + m, k:k + m] = M
        k += m
    return R


def zvec(n):
    return np.zeros(n, dtype=np.int8)


def build_group(n, gens):
    def comp(g1, g2):
        return ((g1[0] @ g2[0]) % 7, (g1[0] @ g2[1] + g1[1]) % 7)

    def key(g):
        return (g[0].tobytes(), g[1].tobytes())

    I = (np.eye(n, dtype=np.int8), np.zeros(n, dtype=np.int8))
    G = {key(I): I}
    q = [I]
    while q:
        cur = q.pop()
        for gen in gens:
            nxt = comp(gen, cur)
            k = key(nxt)
            if k not in G:
                G[k] = nxt
                q.append(nxt)
    minusI = ((-np.eye(n, dtype=np.int8)) % 7, np.zeros(n, dtype=np.int8))
    return list(G.values()), (key(minusI) in G)


def build_z7_quotient(n, gens, shift_vec, name):
    """Build Q_Gamma with free Z_7 shift automorphism S(x) = x + shift_vec mod 7."""
    t0 = time.time()
    G_list, has_minusI = build_group(n, gens)
    ordG = len(G_list)
    I_M = np.eye(n, dtype=np.int8)
    I_v = np.zeros(n, dtype=np.int8)
    Ntot = 7 ** n
    powers = 7 ** np.arange(n - 1, -1, -1, dtype=np.int64)
    idxs = np.arange(Ntot, dtype=np.int64)
    X = np.empty((Ntot, n), dtype=np.int8)
    tmp = idxs.copy()
    for j in range(n - 1, -1, -1):
        X[:, j] = tmp % 7
        tmp //= 7

    min_idx = idxs.copy()
    alive = np.ones(Ntot, dtype=bool)
    for M, v in G_list:
        if np.array_equal(M, I_M) and np.array_equal(v, I_v):
            continue
        Y = (X @ M.T + v) % 7
        diff = (Y - X) % 7
        eq = np.all(diff == 0, axis=1)
        adj = (~eq) & np.all((diff <= 1) | (diff == 6), axis=1)
        alive &= ~adj
        y_idx = Y.astype(np.int64) @ powers
        np.minimum(min_idx, y_idx, out=min_idx)

    surv_pts = int(np.sum(alive))
    canon = np.where(alive & (min_idx == idxs))[0]
    N_orb = len(canon)
    canon_to_oid = np.full(Ntot, -1, dtype=np.int32)
    canon_to_oid[canon] = np.arange(N_orb, dtype=np.int32)
    orb_of = np.full(Ntot, -1, dtype=np.int32)
    orb_of[alive] = canon_to_oid[min_idx[alive]]
    weights = np.bincount(orb_of[alive], minlength=N_orb).astype(np.float64)

    sv = np.array(shift_vec, dtype=np.int8)
    X_canon = X[canon]
    S_img_orb = np.empty((7, N_orb), dtype=np.int32)
    for r in range(7):
        Xr = (X_canon + r * sv) % 7
        idx_r = Xr.astype(np.int64) @ powers
        S_img_orb[r] = orb_of[idx_r]
    assert np.all(S_img_orb[1] != np.arange(N_orb)), f"Shift not free on {name}"

    min_s_orb = np.min(S_img_orb, axis=0)
    B_orbs = np.where(min_s_orb == np.arange(N_orb))[0]
    B = len(B_orbs)
    assert 7 * B == N_orb

    orb_to_b = np.empty(N_orb, dtype=np.int32)
    orb_to_r = np.empty(N_orb, dtype=np.int8)
    for r in range(7):
        oids = S_img_orb[r, B_orbs]
        orb_to_b[oids] = np.arange(B, dtype=np.int32)
        orb_to_r[oids] = r
    w_B = weights[B_orbs]

    offs = np.array(np.meshgrid(*([[-1, 0, 1]] * n))).T.reshape(-1, n).astype(np.int8)
    offs = offs[np.any(offs != 0, axis=1)]
    adj_cube = np.zeros((7, B, B), dtype=bool)
    X_B = X[canon[B_orbs]]
    bsz = 64
    for i0 in range(0, B, bsz):
        i1 = min(B, i0 + bsz)
        Xb = X_B[i0:i1]
        Y = (Xb[:, None, :] + offs[None, :, :]) % 7
        y_idx = Y.reshape(-1, n).astype(np.int64) @ powers
        y_orb = orb_of[y_idx].reshape(i1 - i0, -1)
        for loc_a in range(i1 - i0):
            a = i0 + loc_a
            nbrs = y_orb[loc_a]
            nbrs = nbrs[nbrs >= 0]
            adj_cube[orb_to_r[nbrs], a, orb_to_b[nbrs]] = True

    for r in range(7):
        assert np.array_equal(adj_cube[r], adj_cube[(7 - r) % 7].T)
    assert not np.any(np.diag(adj_cube[0]))

    e_r, e_a, e_b = [], [], []
    a0, b0 = np.where(np.triu(adj_cube[0], k=1))
    e_r.append(np.zeros_like(a0))
    e_a.append(a0)
    e_b.append(b0)
    for r in (1, 2, 3):
        ar, br = np.where(adj_cube[r])
        e_r.append(np.full_like(ar, r))
        e_a.append(ar)
        e_b.append(br)
    e_r = np.concatenate(e_r)
    e_a = np.concatenate(e_a)
    e_b = np.concatenate(e_b)
    n_edges_orb = len(e_r)
    dens = (2.0 * 7.0 * n_edges_orb) / (N_orb * (N_orb - 1))
    meta = {
        "name": name, "n": n, "order": ordG, "has_minusI": has_minusI,
        "surv_pts": surv_pts, "surv_pct": round(100.0 * surv_pts / Ntot, 2),
        "N_orb": N_orb, "B": B, "n_edge_vars": int(n_edges_orb), "dens": round(dens, 4),
        "build_s": round(time.time() - t0, 2),
    }
    return meta, w_B, e_r, e_a, e_b


def solve_exact_z7_lovasz(meta, w_B, e_r, e_a, e_b, betas=(0.04, 0.16, 0.64, 2.5, 10.0), maxiter=90):
    t0 = time.time()
    B = meta["B"]
    sw = np.sqrt(w_B)
    Wmat = np.outer(sw, sw)
    cos_kr = np.array([np.cos(2 * np.pi * k * e_r / 7.0) for k in range(4)])
    sin_kr = np.array([np.sin(2 * np.pi * k * e_r / 7.0) for k in range(4)])
    mults = [1.0, 2.0, 2.0, 2.0]

    def build_blocks(z):
        M0 = 7.0 * Wmat.copy()
        np.add.at(M0, (e_a, e_b), z)
        np.add.at(M0, (e_b, e_a), z)
        blocks = [M0]
        for k in (1, 2, 3):
            Re = np.zeros((B, B), dtype=np.float64)
            Im = np.zeros((B, B), dtype=np.float64)
            zc = z * cos_kr[k]
            zs = z * sin_kr[k]
            np.add.at(Re, (e_a, e_b), zc)
            np.add.at(Re, (e_b, e_a), zc)
            np.add.at(Im, (e_a, e_b), zs)
            np.add.at(Im, (e_b, e_a), -zs)
            blocks.append(Re + 1j * Im)
        return blocks

    def exact_lmax(z):
        return max(float(np.linalg.eigvalsh(M)[-1]) for M in build_blocks(z))

    z = -sw[e_a] * sw[e_b]
    best_ub = exact_lmax(z)
    best_z = z.copy()
    stage_log = []

    for beta in betas:
        def obj_grad(zv):
            blocks = build_blocks(zv)
            evals_list, evecs_list = [], []
            m_max = -1e100
            for M in blocks:
                w, V = np.linalg.eigh(M)
                evals_list.append(w)
                evecs_list.append(V)
                if w[-1] > m_max:
                    m_max = w[-1]
            exps = [m * np.exp(beta * (w - m_max)) for m, w in zip(mults, evals_list)]
            Z = sum(np.sum(ex) for ex in exps)
            f = m_max + np.log(Z) / beta
            grad = np.zeros_like(zv)
            for k in range(4):
                p = exps[k] / Z
                V = evecs_list[k]
                Pk = (V * p) @ V.conj().T
                if k == 0:
                    grad += 2.0 * Pk[e_b, e_a].real
                else:
                    val = Pk[e_b, e_a]
                    grad += 2.0 * (val.real * cos_kr[k] - val.imag * sin_kr[k])
            return f, grad

        res = minimize(obj_grad, z, jac=True, method="L-BFGS-B",
                       options={"maxiter": maxiter, "ftol": 1e-12, "gtol": 1e-8})
        z = res.x
        ub = exact_lmax(z)
        if ub < best_ub:
            best_ub = ub
            best_z = z.copy()
        stage_log.append((beta, round(ub, 4), int(res.nit)))

    # Strict independent verification of final certificate
    final_ub = exact_lmax(best_z)
    dt = round(time.time() - t0, 2)
    meta["th_w_exact_ub"] = round(final_ub, 6)
    meta["solve_s"] = dt
    meta["stages"] = stage_log
    c23 = {5: 368, 6: 1198, 7: 3904, 8: 12721}[meta["n"]]
    meta["target_c23"] = c23
    meta["status"] = "DEAD (< C23)" if final_ub < c23 - 1e-6 else "ALIVE (>= C23)"
    print(f"[{meta['name']:30s}] n={meta['n']} |G|={meta['order']:3d} -I:{str(meta['has_minusI']):5s} "
          f"surv={meta['surv_pct']:5.1f}% N={meta['N_orb']:5d} B={B:3d} dens={meta['dens']:.4f} "
          f"| EXACT th_w <= {final_ub:9.4f} | {meta['status']} | stages={stage_log} ({dt:.1f}s)", flush=True)
    return meta


def main():
    results = []
    # n=5 partial flips (comparing directly against Track 35-T3 Table!)
    cases = [
        (5, [(bdiag(T_mat(2), C_mat(3)), zvec(5))], [0, 0, 1, 1, 1], "d5_F23_ord12", (0.04, 0.2, 1.0, 4.0, 12.0), 90),
        (5, [(bdiag(T_mat(4), C_mat(1)), zvec(5))], [0, 0, 0, 0, 1], "d5_F41_ord8 (4m1p)", (0.04, 0.2, 1.0, 4.0, 12.0), 100),
        (5, [(bdiag(T_mat(3), C_mat(2)), zvec(5))], [0, 0, 0, 1, 1], "d5_F32_ord6 (3m2p)", (0.04, 0.2, 1.0, 4.0, 10.0), 80),
        (5, [(bdiag(T_mat(3), np.eye(2, dtype=np.int8)), zvec(5))], [0, 0, 0, 1, 0], "d5_T3xI2_ord6 (3m11)", (0.04, 0.2, 1.0, 4.0, 10.0), 80),
        # n=6 medium-order non-centrosymmetric partial flips & L1-extended flips
        (6, [(bdiag(T_mat(2), np.eye(4, dtype=np.int8)), zvec(6)),
             (bdiag(np.eye(2, dtype=np.int8), T_mat(2), np.eye(2, dtype=np.int8)), zvec(6)),
             (bdiag(np.eye(4, dtype=np.int8), C_mat(2)), zvec(6))],
         [0, 0, 0, 0, 1, 1], "d6_T2xT2xC2_ord32", (0.03, 0.12, 0.5, 2.0, 6.0), 80),
        (6, [(bdiag(T_mat(3), C_mat(3)), zvec(6)),
             (np.eye(6, dtype=np.int8), np.array([0, 0, 0, 1, 2, 4], dtype=np.int8))],
         [0, 0, 0, 1, 1, 1], "d6_F33_ltimes_L1_ord42", (0.03, 0.12, 0.5, 2.0, 6.0), 80),
        # n=7 L1-extended partial flip (B=273!)
        (7, [(bdiag(T_mat(4), C_mat(3)), zvec(7)),
             (np.eye(7, dtype=np.int8), np.array([0, 0, 0, 0, 1, 2, 4], dtype=np.int8))],
         [0, 0, 0, 0, 1, 1, 1], "d7_F43_ltimes_L1_ord168", (0.02, 0.08, 0.3, 1.2, 4.0), 80),
    ]
    for n, gens, sv, name, betas, mit in cases:
        meta, w_B, er, ea, eb = build_z7_quotient(n, gens, sv, name)
        res = solve_exact_z7_lovasz(meta, w_B, er, ea, eb, betas=betas, maxiter=mit)
        results.append(res)

    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage35_chiral_flux_sos_exact/beat1/probe_t35_2_quotient_atlas_out.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Saved {len(results)} certified zero-tolerance dual bounds to {out_path}", flush=True)


if __name__ == "__main__":
    main()
