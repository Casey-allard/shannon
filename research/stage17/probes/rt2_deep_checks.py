"""Round 2 Red-Team Probe 5 (Surgical Deep Checks):
1. Pure G-LSCE (without Level 1) & Pure WC2 (m=3 chiral) on Z_Lov(C_7^2) and Z_Lov(C_7^3):
   Does the normalized defect stay O(1) or grow as d goes 2 -> 3?
2. Test WC2 (m=3 chiral) + BNTA on Mind 2's surviving diffuse seam:
   S0 = p(0.7, 0.1^3) + sigma_flat(Z_3) at d=3, 4 (at M = 0.99 * theta^d).
3. Test Mind 1's H2/H1 vs Mind 4's WC1: Voronoi cell min/mean/max on C_7^5 (Baumert q=44 + refill, M=367)
   via exact Monte Carlo + check parity-wall fraction at d=5.
"""
import math
import time
import numpy as np
from scipy.optimize import minimize

t0 = time.time()
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
U2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
U3 = 1.0 / (2.0 * math.cos(5.0 * math.pi / 7.0))


def build_zlov_mask(n, d):
    shape = (n,) * d
    top = (n - 1) // 2
    mask = np.zeros(shape, dtype=bool)
    for idx in np.ndindex(shape):
        if all(c == 0 for c in idx):
            continue
        if any(c == top or c == (n - top) for c in idx):
            mask[idx] = True
    return mask


def project_zlov(g, mask):
    ghat = np.fft.fftn(g)
    return np.fft.ifftn(np.where(mask, ghat, 0.0)).real


def test_pure_wc2_and_glsce_scaling():
    print("=== 1. PURE WC2 (m=3 CHIRAL) & PURE G-LSCE (ch 1,2,3) ON Z_Lov(C_7^d), d=2,3 ===")
    rng = np.random.default_rng(31415)
    for d in [2, 3]:
        n = 7
        shape = (n,) * d
        N = n ** d
        M_t = THETA_C7 ** d
        mask = build_zlov_mask(n, d)
        f0 = np.full(shape, M_t / N, dtype=float)
        freqs = np.arange(n)

        # Pure G-LSCE: minimize sum_{r=1..3} || (L^(r)*f)*f - f ||_2^2 / ||f||_2^2? No, minimize sum ||(L^(r)*f)*f - f||_2^2
        # Normalize by M_t (which equals ||f||_2^2 for a true IS!)
        L_mults = []
        for ur in [U1, U2, U3]:
            lm = np.array(1.0)
            for _ in range(d):
                lm = np.multiply.outer(lm, 1.0 + 2.0 * ur * np.cos(2.0 * np.pi * freqs / n))
            L_mults.append(lm)

        def loss_glsce(x_flat):
            f = f0 + project_zlov(x_flat.reshape(shape), mask)
            fhat = np.fft.fftn(f)
            tot = 0.0
            g = np.zeros(shape)
            for lm in L_mults:
                Lf = np.fft.ifftn(fhat * lm).real
                res = Lf * f - f
                tot += float(np.sum(res ** 2))
                g += 2.0 * res * (Lf - 1.0) + 2.0 * np.fft.ifftn(np.fft.fftn(res * f) * np.conj(lm)).real
            return tot, project_zlov(g, mask).ravel()

        best_g = 1e99
        best_fg = None
        for _ in range(6):
            res = minimize(loss_glsce, rng.normal(0, 0.3, N), jac=True, method='L-BFGS-B', options={'maxiter': 500})
            if res.fun < best_g:
                best_g = res.fun
                best_fg = f0 + project_zlov(res.x.reshape(shape), mask)
        # Note: trivial f = const (all zero non-DC) gives L^(1)*f = 1 -> ch1=0,
        # L^(2)*f = (5.494)^d * M/7^d = (2.604)^d, ch2 = ((2.604^d - 1)*M/7^d)^2 * 7^d = (2.604^d - 1)^2 * M^2 / 7^d!
        # Let's check ratio to M_t and check ch2, ch3 individually!
        fhat = np.fft.fftn(best_fg)
        chs = [float(np.sum((np.fft.ifftn(fhat * lm).real * best_fg - best_fg) ** 2)) for lm in L_mults]
        print(f"  d={d} PURE G-LSCE: best_loss={best_g:.4e} (loss/M={best_g/M_t:.4f}) | ch1={chs[0]:.2e}, ch2={chs[1]:.4e}, ch3={chs[2]:.4e} | ||f||_2^2/M={np.sum(best_fg**2)/M_t:.4f}")

        # Pure WC2 (m=3 chiral ONLY, all 2^d gauges): sum_sigma ||u_sigma^3 - D_{3 sigma pi/7} f||_2^2
        sigmas = [tuple(1 if s == 0 else -1 for s in sg) for sg in np.ndindex((2,) * d)]
        D1_m, D3_m = [], []
        for sg in sigmas:
            m1, m3 = np.array(1.0 + 0j), np.array(1.0 + 0j)
            for j in range(d):
                th = sg[j] * np.pi / n
                m1 = np.multiply.outer(m1, 1.0 + np.exp(1j * (th + 2.0 * np.pi * freqs / n)))
                m3 = np.multiply.outer(m3, 1.0 + np.exp(1j * (3.0 * th + 2.0 * np.pi * freqs / n)))
            D1_m.append(m1)
            D3_m.append(m3)

        def loss_wc2(x_flat):
            f = f0 + project_zlov(x_flat.reshape(shape), mask)
            fhat = np.fft.fftn(f)
            tot = 0.0
            g = np.zeros(shape)
            for m1, m3 in zip(D1_m, D3_m):
                u1 = np.fft.ifftn(fhat * m1)
                u3 = np.fft.ifftn(fhat * m3)
                diff = u1 ** 3 - u3
                tot += float(np.sum(np.abs(diff) ** 2))
                w1 = 3.0 * np.conj(u1) ** 2 * diff
                g += 2.0 * np.fft.ifftn(np.fft.fftn(w1) * np.conj(m1)).real
                g -= 2.0 * np.fft.ifftn(np.fft.fftn(diff) * np.conj(m3)).real
            return tot, project_zlov(g, mask).ravel()

        best_w = 1e99
        best_fw = None
        for _ in range(6):
            res = minimize(loss_wc2, rng.normal(0, 0.3, N), jac=True, method='L-BFGS-B', options={'maxiter': 500})
            if res.fun < best_w:
                best_w = res.fun
                best_fw = f0 + project_zlov(res.x.reshape(shape), mask)
        # Normalize by (2^d gauges * 2^d * M)
        norm_w = best_w / ((4 ** d) * M_t)
        print(f"  d={d} PURE WC2 m=3: best_loss={best_w:.4e} (loss/(4^d M)={norm_w:.5f}) | ||f||_2^2/M={np.sum(best_fw**2)/M_t:.4f}, f in [{best_fw.min():.3f},{best_fw.max():.3f}]")


def test_diffuse_seam_with_wc2():
    print("\n=== 2. FUSION TEST: WC2 CHIRAL m=3 AGAINST MIND 2's SURVIVING DIFFUSE SEAM p(0.7,0.1^3) + sigma_flat(Z_3) ===")
    # Construct exact power spectrum P(xi) of Mind 2's surviving seam:
    # S0 = {0,+-1,+-2}^d \ {0} weighted like product p=(0.7, 0.1, 0.1, 0.1) scaled to Delta_Lov = 1/0.99 - 1,
    # Z_3 = {n_3 >= 1} uniform flat (sigma_flat) so sum P(xi) = 7^d/M - 1!
    # Wait: test BOTH random Hermitian phases AND zero-phase (real symmetric) for WC2's m=3 zero-hyperplane violation!
    rng = np.random.default_rng(42)
    w1_lov = np.array([1.0, 2*math.cos(math.pi/7)-1, 1.0/(2*math.cos(math.pi/7)+1), 0.0,
                       1.0/(2*math.cos(math.pi/7)+1), 2*math.cos(math.pi/7)-1, 0.0])
    # Fix index: 0->1, 1,6->t1-1, 2,5->1/(t1+1), 3,4->0
    t1 = 2.0 * math.cos(math.pi / 7.0)
    w1_lov = np.array([1.0, t1 - 1.0, 1.0 / (t1 + 1.0), 0.0, 1.0 / (t1 + 1.0), t1 - 1.0, 0.0])
    # Fix! index 3 and 4 are +-3 -> 0; index 2 and 5 are +-2 -> 1/(t1+1); index 1 and 6 are +-1 -> t1-1!
    w1_lov = np.array([1.0, t1 - 1.0, 1.0 / (t1 + 1.0), 0.0, 0.0, 1.0 / (t1 + 1.0), t1 - 1.0])
    p1_ref = np.array([0.7, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05])  # Wait: p=(0.7, 0.1, 0.1, 0.1) means 0.1 per +-k pair -> 0.05 each

    for d in [2, 3, 4]:
        shape = (7,) * d
        N = 7 ** d
        M = 0.99 * (THETA_C7 ** d)
        Delta = (THETA_C7 ** d) / M - 1.0  # 0.010101
        # Build w_lov and p_ref on grid
        W = np.array(1.0)
        Pref = np.array(1.0)
        for _ in range(d):
            W = np.multiply.outer(W, w1_lov)
            Pref = np.multiply.outer(Pref, p1_ref)
        S0_mask = (W > 1e-12)
        S0_mask[(0,) * d] = False
        Z3_mask = (W <= 1e-12)
        # Scale S0 part so sum_{S0} W * P = Delta
        P = np.zeros(shape)
        s0_lov = float(np.sum(W[S0_mask] * Pref[S0_mask]))
        P[S0_mask] = Pref[S0_mask] * (Delta / s0_lov)
        # Remaining Parseval mass goes flat onto Z3!
        rem_mass = (N / M - 1.0) - float(np.sum(P[S0_mask]))
        assert rem_mass > 0
        P[Z3_mask] = rem_mass / int(np.sum(Z3_mask))
        # Build amplitude |fhat(xi)| = M * sqrt(P(xi))
        amp = M * np.sqrt(P)
        amp[(0,) * d] = M

        # Test WC2 m=3 relative error ||u1^3 - D_{3pi/7} f||_2 / ||D_{3pi/7} f||_2
        # AND check phase-free m=3 hyperplane residual on {exists j: xi_j = +2}!
        freqs = np.arange(7)
        m1 = np.array(1.0 + 0j)
        m3 = np.array(1.0 + 0j)
        for _ in range(d):
            th = np.pi / 7.0
            m1 = np.multiply.outer(m1, 1.0 + np.exp(1j * (th + 2.0 * np.pi * freqs / 7.0)))
            m3 = np.multiply.outer(m3, 1.0 + np.exp(1j * (3.0 * th + 2.0 * np.pi * freqs / 7.0)))

        # Test zero-phase (all +1) and 5 random Hermitian phases!
        errs = []
        for trial in range(6):
            if trial == 0:
                fhat = amp.astype(complex)
            else:
                # Random Hermitian phases
                rand_phys = rng.normal(0, 1, size=shape)
                ph = np.fft.fftn(rand_phys)
                ph = ph / (np.abs(ph) + 1e-30)
                ph[(0,) * d] = 1.0
                fhat = amp * ph
            u1 = np.fft.ifftn(fhat * m1)
            u3 = np.fft.ifftn(fhat * m3)
            rel_err = float(np.linalg.norm(u1 ** 3 - u3) / np.linalg.norm(u3))
            # Also check specifically on the forbidden +2 hyperplane (where u3hat == 0!)
            u1_3_hat = np.fft.fftn(u1 ** 3)
            forb2 = np.zeros(shape, dtype=bool)
            for idx in np.ndindex(shape):
                if any(c == 2 for c in idx):
                    forb2[idx] = True
            forb_leak = float(np.linalg.norm(u1_3_hat[forb2]) / np.linalg.norm(u1_3_hat))
            errs.append((rel_err, forb_leak))
        print(f"  d={d} (M=0.99*theta^{d}): zero-phase rel_err={errs[0][0]:.4f} (forb +2 leak={errs[0][1]:.4f}) | "
              f"rand-phase min rel_err={min(e[0] for e in errs[1:]):.4f} (min +2 leak={min(e[1] for e in errs[1:]):.4f})")


def test_c7_5_voronoi_and_cech():
    print("\n=== 3. WC1 VORONOI VOLUME CHECK ON REAL C_7^5 (BAUMERT q=44 + REFILL, M=367) ===")
    # Reconstruct exact M=367 Baumert witness on Z_7^5!
    w = np.array([1, 7, 5, 35, 25], dtype=int)
    grid = np.indices((7, 7, 7, 7, 7), dtype=np.int16).reshape(5, -1).T  # (16807, 5)
    pts = grid[(grid @ w) % 44 == 43]
    # Build conflict graph on pts (381 points) and find exact MIS (355) + refill (367)
    diff = np.abs(pts[:, None, :] - pts[None, :, :])
    cdiff = np.minimum(diff, 7 - diff)
    adj = (np.max(cdiff, axis=2) <= 1)
    np.fill_diagonal(adj, False)
    # Exact MIS: components are isolated + edges + P_5 -> greedy min-deg is exact!
    alive = np.ones(len(pts), dtype=bool)
    indep = []
    while np.any(alive):
        deg = np.sum(adj & alive[None, :], axis=1)
        deg[~alive] = 999999
        u = int(np.argmin(deg))
        indep.append(u)
        alive[u] = False
        alive[adj[u]] = False
    chosen = list(pts[indep])
    # Refill pockets to reach maximal IS (>=365..367)
    forb = np.zeros((7, 7, 7, 7, 7), dtype=bool)
    for p in chosen:
        forb[np.ix_(*[((p[j] + np.array([-1, 0, 1])) % 7) for j in range(5)])] = True
    free = np.argwhere(~forb)
    # Greedy max-independent refill on free points
    for fc in free:
        if not forb[tuple(fc)]:
            chosen.append(fc)
            forb[np.ix_(*[((fc[j] + np.array([-1, 0, 1])) % 7) for j in range(5)])] = True
    S = np.array(chosen, dtype=float)
    M = len(S)
    print(f"  Constructed maximal C_7^5 IS of size M = {M} (expected mean vol = 7^5/{M} = {7**5/M:.3f}, Lovasz (7/theta)^5 = {(7/THETA_C7)**5:.3f})")
    # Monte Carlo 500,000 uniform samples in [0, 7)^5 to estimate exact L_inf Voronoi volumes!
    rng = np.random.default_rng(77)
    nsamp = 400000
    counts = np.zeros(M, dtype=np.int64)
    batch = 20000
    for _ in range(nsamp // batch):
        X = rng.uniform(0.0, 7.0, size=(batch, 5))
        # Compute L_inf dist on torus T_7^5 to all M points in chunks
        best_d = np.full(batch, 99.0)
        best_i = np.zeros(batch, dtype=np.int32)
        for j in range(M):
            d_raw = np.abs(X - S[j])
            d_tor = np.minimum(d_raw, 7.0 - d_raw)
            d_inf = np.max(d_tor, axis=1)
            upd = d_inf < best_d
            best_d[upd] = d_inf[upd]
            best_i[upd] = j
        counts += np.bincount(best_i, minlength=M)
    vols = (counts / nsamp) * (7 ** 5)
    lov5 = (7.0 / THETA_C7) ** 5
    frac_below_lov = float(np.mean(vols < lov5))
    print(f"  C_7^5 (M={M}) L_inf Voronoi vols: min={vols.min():.2f} ({vols.min()**0.2:.4f}^5), "
          f"mean={vols.mean():.2f} ({vols.mean()**0.2:.4f}^5), max={vols.max():.2f} | "
          f"fraction of cells STRICTLY BELOW (7/theta)^5 ({lov5:.2f}): {100*frac_below_lov:.1f}%!")


if __name__ == "__main__":
    test_pure_wc2_and_glsce_scaling()
    test_diffuse_seam_with_wc2()
    test_c7_5_voronoi_and_cech()
    print(f"\nDone in {time.time()-t0:.2f}s")
