"""
Socratic Step 14 — Track 1, Exp 5B:
Certified FFT-ADMM Benchmark of Theorem 14.1 (Exact One-Sided Huber-L^2 Duality
& Pure-L^2 Cauchy-Schwarz Schrijver Bound) at r = 5, 6, and r = 8 (5.76M vertices)!

Tests:
  r=5: Y5_neg [3,-1,-1,0,-1] (Dual-Bohr 367 outlier!)
  r=6: M_H5^{oplus 3} (exact multiplicative control: 1 + V_L2+ = 2.13171^3!)
       r6_neg [1,0,0,0,1,2] (Track 2 sparse u1^3*u2 cousin!)
  r=8 (5.76M vertices!):
       M_H5^{oplus 4} (exact multiplicative control: 1 + V_L2+ = 2.13171^4, rt_CS = 0.96365!)
       Y8_neg (8D Dual-Bohr flat pole!)
       DenseV_MH5_Bbad_r8 Edmonds I3=[13,14] (|Z|=33,700)
       DenseV_th219fam_r8 Edmonds I3=[0,10]  (|Z|=68,100)

Exact Zero-Trust Certification at every checkpoint:
  Dual problem:   V_L2+(S) = min_{y >= 0 on Core} sum_{Core} y(xi)^2 / w(xi)
                  s.t. 1 + sum_{Core} y(xi) chi_xi(z) <= 0  for all z in Z(S).
  Dual UB cert:   Given ANY y >= 0 on Core, compute exact f(z) = N * ifftn(y)(z).
                  Let v = max_{z in Z(S)} f(z). If v < 1, y_cert = y / (1 - max(0, v))
                  satisfies f_cert(z) <= 0 EXACTLY on all z in Z(S), certifying:
                    V_L2+(S) <= sum y_cert^2 / w,
                    theta'(G_S) <= 1 + sum y_cert <= 1 + sqrt((F0^r - 1) * V_L2+_ub).
  Primal LB cert: Given ANY g >= 0 supported on Z(S) (with g(0)=1),
                    V_L2+(S) >= (F0^r - 1) - sum_{Core} w(xi) * phi(ghat(xi)),
                  where phi(u) = u^2 (u <= 1), 2u - 1 (u > 1).
"""
import json, time, sys
import numpy as np
from itertools import product

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_b")
import exp2b_densev_r8_to_r22 as exp2b

beta0 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
Z0 = 1.0 + 2.0 * beta0
th7 = 7.0 / Z0
F0 = th7**2 / 7.0
u1 = (1.0 + 2.0 * beta0 * np.cos(2 * np.pi / 7.0)) / Z0
u2 = (1.0 + 2.0 * beta0 * np.cos(4 * np.pi / 7.0)) / Z0
w_lut = np.array([1.0, u1, u2, 0.0, 0.0, u2, u1], dtype=np.float64)

M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
B_219_0 = np.array([[2, 4], [1, 4]], dtype=np.int64)
B_219_1 = np.array([[1, 1], [4, 2]], dtype=np.int64)
B_219_2 = np.array([[4, 5], [3, 6]], dtype=np.int64)

def gf7_rref_and_M(H_S):
    H = (np.array(H_S, dtype=int) % 7).copy()
    r, m = H.shape
    piv_cols = []
    row = 0
    for col in range(m):
        if row == r: break
        piv = None
        for i in range(row, r):
            if H[i, col] % 7 != 0:
                piv = i
                break
        if piv is None:
            continue
        H[[row, piv]] = H[[piv, row]]
        inv = pow(int(H[row, col]), 5, 7)
        H[row] = (H[row] * inv) % 7
        for i in range(r):
            if i != row and H[i, col] != 0:
                H[i] = (H[i] - H[i, col] * H[row]) % 7
        piv_cols.append(col)
        row += 1
    non_piv = [c for c in range(m) if c not in piv_cols]
    return H[:, non_piv] % 7

def build_negacyc(vec):
    r = len(vec)
    return np.array([[vec[j - s] if j >= s else (-vec[j - s + r]) % 7 for j in range(r)] for s in range(r)], dtype=np.int64) % 7

def build_core_and_holes(M):
    M = np.array(M, dtype=np.int16) % 7
    r = M.shape[0]
    N = 7 ** r
    shape = (7,) * r
    X = np.empty((N, r), dtype=np.int8)
    tmp = np.arange(N, dtype=np.int64)
    for j in range(r - 1, -1, -1):
        X[:, j] = tmp % 7
        tmp //= 7
    W_xi = np.zeros(N, dtype=np.float64)
    chunk = 600000
    for start in range(0, N, chunk):
        end = min(N, start + chunk)
        blk = X[start:end].astype(np.int16)
        w1 = np.prod(w_lut[blk], axis=1)
        nz = w1 > 0
        if np.any(nz):
            mr = (blk[nz] @ M) % 7
            w2 = np.prod(w_lut[mr], axis=1)
            w_tot = np.zeros(end - start, dtype=np.float64)
            w_tot[nz] = w1[nz] * w2
            W_xi[start:end] = w_tot
    sig_core = float(np.sum(W_xi[1:]))
    assert abs((1.0 + sig_core) - F0**r) < 1e-7, f"Core-Sum err: {1+sig_core} vs {F0**r}"
    R2 = float(np.sum(W_xi[1:] ** 2))
    f0 = np.fft.ifftn(((Z0 ** (2 * r)) * W_xi).reshape(shape)).real.ravel()
    assert abs(f0[0] - 1.0) < 1e-7, f"Not edge-free: f0(0)={f0[0]}"
    Z_mask = f0 < 1e-8
    return W_xi, Z_mask, R2

def huber_phi(u):
    return np.where(u <= 1.0, u * u, 2.0 * u - 1.0)

def fft_admm_huber_l2(W_xi, Z_mask, r, n_iter=200, rho=None):
    """
    Strongly-convex ADMM for Theorem 14.1:
      min  sum_{Core} y(xi)^2 / w(xi)   s.t.  y(0)=1, y>=0 on Core (0 else),
                                              (U y)[Z_mask] <= 0
    where U y := sqrt(N) * ifftn(y) is unitary.
    Exact closed-form y-update:
      y^{k+1}(xi) = max(0, v(xi)) / (1 + 2 / (rho * w(xi)))   on Core!
    """
    t0 = time.time()
    N = 7 ** r
    shape = (7,) * r
    sqN = np.sqrt(float(N))
    F0r = F0 ** r

    core_mask = W_xi > 1e-14
    core_mask[0] = False
    w_core = W_xi[core_mask]
    if rho is None:
        # Scale rho near median(2/w_core) for fast conditioning
        rho = float(2.0 / np.median(w_core))
    denom = 1.0 + 2.0 / (rho * w_core)

    y = W_xi.copy()
    z = (sqN * np.fft.ifftn(y.reshape(shape)).real).ravel()
    u = np.zeros(N, dtype=np.float64)

    best_V_ub = F0r - 1.0
    best_cs_ub = F0r
    best_dir_ub = F0r
    best_V_lb = 0.0
    best_viol = 1.0
    best_max_ratio = 1.0

    check_every = 40 if r == 8 else 50
    for it in range(1, n_iter + 1):
        rhs = (np.fft.fftn((z - u).reshape(shape)).real / sqN).ravel()
        y.fill(0.0)
        y[0] = 1.0
        y[core_mask] = np.maximum(0.0, rhs[core_mask]) / denom

        Uy = (sqN * np.fft.ifftn(y.reshape(shape)).real).ravel()
        Uy_hat = 1.6 * Uy - 0.6 * z
        wz = Uy_hat + u
        z = wz.copy()
        z[Z_mask] = np.minimum(z[Z_mask], 0.0)
        u += (Uy_hat - z)

        if it % check_every == 0 or it == n_iter:
            f_Z = sqN * Uy[Z_mask]
            max_viol = float(np.max(f_Z))
            if max_viol < 1.0 - 1e-7:
                scale = 1.0 / (1.0 - max(0.0, max_viol))
                yc = scale * y[core_mask]
                V_ub = float(np.sum((yc * yc) / w_core))
                cs_ub = 1.0 + np.sqrt((F0r - 1.0) * V_ub)
                dir_ub = 1.0 + float(np.sum(yc))
                if V_ub < best_V_ub:
                    best_V_ub = V_ub
                    best_cs_ub = cs_ub
                    best_dir_ub = dir_ub
                    best_viol = max_viol
                    best_max_ratio = float(np.max(yc / w_core))

            # Certified primal lower bound on V_L2+(S) via Huber-phi!
            # Wait: check exact KKT scaling: g(z) = (rho / (2*sqN)) * max(0, wz[Z])
            g_arr = np.zeros(N, dtype=np.float64)
            g_arr[Z_mask] = (rho / (2.0 * sqN)) * np.maximum(0.0, wz[Z_mask])
            g_arr[0] = 1.0
            ghat = np.fft.fftn(g_arr.reshape(shape)).real.ravel()[core_mask]
            # Also try scaling g_Z by alpha in {0.5, 0.8, 1.0, 1.25, 2.0} to sharpen LB for free!
            ghat_z = ghat - 1.0
            for alpha in (0.5, 0.8, 1.0, 1.25, 2.0):
                phi_val = float(np.sum(w_core * huber_phi(1.0 + alpha * ghat_z)))
                V_lb = (F0r - 1.0) - phi_val
                if V_lb > best_V_lb:
                    best_V_lb = V_lb

    F_cs = best_cs_ub / F0r
    F_dir = best_dir_ub / F0r
    F_cs_lb = (1.0 + np.sqrt((F0r - 1.0) * max(0.0, best_V_lb))) / F0r
    return {
        "r": r,
        "F0r": F0r,
        "nZ": int(np.sum(Z_mask)),
        "n_core": int(np.sum(core_mask)),
        "rho": rho,
        "V_L2p_lb": best_V_lb,
        "V_L2p_ub": best_V_ub,
        "V_gap_rel": (best_V_ub - best_V_lb) / max(1e-12, best_V_ub),
        "max_viol_raw": best_viol,
        "max_y_over_w": best_max_ratio,
        "Thm14_1_CS_ub": best_cs_ub,
        "Thm14_1_CS_F_ub": F_cs,
        "Thm14_1_CS_rt_ub": F_cs ** (1.0 / r),
        "Thm14_1_CS_F_lb": F_cs_lb,
        "Thm14_1_CS_rt_lb": F_cs_lb ** (1.0 / r),
        "Direct_y_ub": best_dir_ub,
        "Direct_y_F_ub": F_dir,
        "Direct_y_rt_ub": F_dir ** (1.0 / r),
        "elapsed_s": time.time() - t0,
    }

def main():
    t_all = time.time()
    print("=== SOCRATIC STEP 14 — EXP 5B: THEOREM 14.1 (HUBER-L2) AT r = 5, 6, AND r = 8 (5.76M VERTICES) ===", flush=True)
    results = {}

    # r=5 and r=6 cases
    M_H5_3 = np.zeros((6, 6), dtype=np.int64)
    for k in range(3):
        M_H5_3[2*k:2*k+2, 2*k:2*k+2] = M_H5

    cases = [
        ("Y5_neg_r5", 5, build_negacyc([3, 6, 6, 0, 6]), 250),
        ("M_H5_oplus3_r6", 6, M_H5_3, 250),
        ("r6_neg_100012", 6, build_negacyc([1, 0, 0, 0, 1, 2]), 250),
    ]

    # r=8 cases
    M_H5_4 = np.zeros((8, 8), dtype=np.int64)
    for k in range(4):
        M_H5_4[2*k:2*k+2, 2*k:2*k+2] = M_H5
    cases.append(("M_H5_oplus4_r8", 8, M_H5_4, 160))

    # Y8_neg (exact match from probe4b)
    T8 = np.array(list(product((-1, 0, 1), repeat=8)), dtype=np.int8)
    T8_nz = np.delete(T8, (3**8) // 2, axis=0).astype(np.int16)
    Y8 = None
    y8_vec = None
    for cands in [
        [3, 6, 6, 0, 6, 0, 0, 0],
        [3, 6, 6, 0, 6, 1, 0, 0],
        [3, 6, 6, 1, 0, 6, 0, 0],
        [3, 6, 0, 6, 6, 0, 1, 0],
        [3, 6, 6, 0, 0, 6, 1, 0],
        [3, 6, 1, 6, 0, 6, 0, 0],
        [3, 1, 6, 6, 0, 6, 0, 0],
        [3, 6, 6, 0, 6, 0, 1, 0],
    ]:
        cand_M = build_negacyc(cands)
        Mb = (T8_nz @ cand_M.T) % 7
        if bool(np.all(np.max(np.minimum(Mb, 7 - Mb), axis=1) >= 2)):
            Y8 = cand_M
            y8_vec = cands
            break
    assert Y8 is not None
    cases.append((f"Y8_neg_r8_{y8_vec}", 8, Y8, 160))

    # DenseV_MH5_Bbad_r8 [13,14] and DenseV_th219fam_r8 [0,10]
    with open("/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_b/exp2b_densev_r8_to_r22_out.json") as f:
        d2b = json.load(f)["results"]

    rec_bbad = next(x for x in d2b if x["label"] == "DenseV_MH5_Bbad_r8_s1")
    sh_bbad = exp2b.Rank1BlockShear([M_H5.copy() for _ in range(4)],
                                    np.array(rec_bbad["u"], dtype=np.int64),
                                    np.array(rec_bbad["v"], dtype=np.int64))
    B3_bbad = sh_bbad.find_structured_holes_and_B3(target_m3=rec_bbad["target_m3_F0_floor"], seed=908)
    H_bbad = np.hstack([np.eye(8, dtype=np.int64), sh_bbad.M, np.array(B3_bbad, dtype=np.int64).T]) % 7
    I3_bbad = rec_bbad["r8_fft_edmonds_best"]["I3"]
    M_bbad_ed = gf7_rref_and_M(H_bbad[:, [c for c in range(H_bbad.shape[1]) if c not in I3_bbad]])
    cases.append((f"DenseV_MH5_Bbad_r8_Edm{I3_bbad}", 8, M_bbad_ed, 160))

    rec_219 = next(x for x in d2b if x["label"] == "DenseV_th219fam_r8_s1")
    cycle_blks = [B_219_0, B_219_1, B_219_2]
    sh_219 = exp2b.Rank1BlockShear([cycle_blks[j % 3].copy() for j in range(4)],
                                   np.array(rec_219["u"], dtype=np.int64),
                                   np.array(rec_219["v"], dtype=np.int64))
    B3_219 = sh_219.find_structured_holes_and_B3(target_m3=rec_219["target_m3_F0_floor"], seed=908)
    H_219 = np.hstack([np.eye(8, dtype=np.int64), sh_219.M, np.array(B3_219, dtype=np.int64).T]) % 7
    I3_219 = rec_219["r8_fft_edmonds_best"]["I3"]
    M_219_ed = gf7_rref_and_M(H_219[:, [c for c in range(H_219.shape[1]) if c not in I3_219]])
    cases.append((f"DenseV_th219fam_r8_Edm{I3_219}", 8, M_219_ed, 160))

    for name, r, M, n_iter in cases:
        W_xi, Z_mask, R2 = build_core_and_holes(M)
        res = fft_admm_huber_l2(W_xi, Z_mask, r=r, n_iter=n_iter)
        res["R2"] = R2
        results[name] = res
        print(
            f"  {name:34s} (r={r}, |Z|={res['nZ']:6d}, {res['elapsed_s']:5.1f}s): "
            f"V_L2+=[{res['V_L2p_lb']:7.3f},{res['V_L2p_ub']:7.3f}] (rel={res['V_gap_rel']:.2e}) | "
            f"CS F_ub={res['Thm14_1_CS_F_ub']:.5f} (rt={res['Thm14_1_CS_rt_ub']:.5f}, lb_rt={res['Thm14_1_CS_rt_lb']:.5f}) | "
            f"Dir F_ub={res['Direct_y_F_ub']:.5f} (rt={res['Direct_y_rt_ub']:.5f}) max(y/w)={res['max_y_over_w']:.2f}",
            flush=True
        )

    out_path = "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track1_core_l1/exp5b_thm14_1_r5_r6_r8_out.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t_all:.1f}s", flush=True)

if __name__ == "__main__":
    main()
