"""Round 2 Red-Team Probe 1 (Fast Analytic Gradient Version):
1. Exact algebraic isomorphism H3 === BNTA === WC2.
2. Full Z_Lov(C_7^d) single-function adversary test with exact analytic gradients:
   - Level 1: ALL quadratic IS / Box-Parseval laws
   - Level 2: ALL integrated cubic laws (H3 Cor H3.2 / BNTA)
   - Level 3: Pointwise m=3 chiral law (WC2) + L4 lock
   - Level 4: Pointwise G-LSCE (Channels 1, 2, 3)
   - Level 5: Level 2 + nonnegativity f >= 0
   Tested on C_5^2, C_7^2, C_7^3.
3. GCLP asymptotic Parry-shell washout proof check (d=1..20).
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


def c7_2_witness():
    pts = [(0,0),(0,2),(1,4),(2,1),(2,6),(3,3),(4,0),(4,5),(5,2),(6,4)]
    f = np.zeros((7, 7), dtype=float)
    for x, y in pts:
        f[x, y] = 1.0
    for i, (x1, y1) in enumerate(pts):
        for j, (x2, y2) in enumerate(pts):
            if i < j:
                dx = min((x1 - x2) % 7, (x2 - x1) % 7)
                dy = min((y1 - y2) % 7, (y2 - y1) % 7)
                assert max(dx, dy) >= 2
    return f


def check_isomorphism_h3_bnta_wc2():
    print("=== 1. EXACT ISOMORPHISM H3 === BNTA === WC2 ===")
    f = c7_2_witness()
    S = np.zeros_like(f)
    for a0 in (0, 1):
        for a1 in (0, 1):
            S += np.roll(np.roll(f, a0, axis=0), a1, axis=1)
    rng = np.random.default_rng(42)
    max_err = 0.0
    freqs = np.array([0, 1, 2, 3, -3, -2, -1], dtype=float)
    Shat = np.fft.fftn(S)
    for _ in range(5):
        t0_a, t1_a = rng.uniform(-np.pi, np.pi, size=2)
        lam0 = np.cos(t0_a + np.pi * freqs / 7.0) / np.cos(np.pi * freqs / 7.0)
        lam1 = np.cos(t1_a + np.pi * freqs / 7.0) / np.cos(np.pi * freqs / 7.0)
        U_S = np.fft.ifftn(Shat * np.outer(lam0, lam1))
        z0, z1 = np.exp(-2j * t0_a), np.exp(-2j * t1_a)
        F_z = np.zeros_like(f, dtype=complex)
        for a0 in (0, 1):
            for a1 in (0, 1):
                F_z += (z0 ** a0) * (z1 ** a1) * np.roll(np.roll(f, a0, axis=0), a1, axis=1)
        D_2t = np.zeros_like(f, dtype=complex)
        for b0 in (0, 1):
            for b1 in (0, 1):
                D_2t += np.exp(2j * (t0_a * b0 + t1_a * b1)) * np.roll(np.roll(f, -b0, axis=0), -b1, axis=1)
        max_err = max(max_err,
                      float(np.max(np.abs(U_S - np.exp(1j * (t0_a + t1_a)) * F_z))),
                      float(np.max(np.abs(U_S - np.exp(-1j * (t0_a + t1_a)) * np.roll(np.roll(D_2t, 1, axis=0), 1, axis=1)))))
    print(f"Max pointwise error across H3 == e^(i sum t) BNTA == e^(-i sum t) shift(WC2): {max_err:.3e}")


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


def project_zlov_grad(g_phys, mask):
    """Orthogonal projection of physical gradient g_phys onto real Z_Lov\\{0} subspace."""
    ghat = np.fft.fftn(g_phys)
    ghat = np.where(mask, ghat, 0.0)
    return np.fft.ifftn(ghat).real


def shift_arr(arr, sh):
    res = arr
    for ax, s in enumerate(sh):
        if s != 0:
            res = np.roll(res, -s, axis=ax)
    return res


def test_zlov_single_function_adversary(n, d, M_target, levels=(1, 2, 3, 4, 5), restarts=6, maxiter=500):
    print(f"\n=== 2. SINGLE-FUNCTION Z_Lov ADVERSARY ON C_{n}^{d} (M={M_target:.6f}) ===")
    shape = (n,) * d
    N = n ** d
    mask = build_zlov_mask(n, d)
    K = int(np.sum(mask))
    f0 = np.full(shape, M_target / N, dtype=float)

    shifts_q = []
    seen_s = set()
    for e in np.ndindex((3,) * d):
        ev = tuple(c - 1 for c in e)
        neg = tuple(-c for c in ev)
        if ev not in seen_s and neg not in seen_s:
            seen_s.add(ev)
            shifts_q.append(ev)

    tri_pairs = set()
    for a in np.ndindex((2,) * d):
        for b in np.ndindex((2,) * d):
            for c in np.ndindex((2,) * d):
                u = tuple(b[j] - a[j] for j in range(d))
                v = tuple(c[j] - a[j] for j in range(d))
                if u > v:
                    u, v = v, u
                tri_pairs.add((u, v))
    tri_pairs = sorted(tri_pairs)
    print(f"dim(Z_Lov \\ {{0}}) = {K} real DOF out of {N-1} | quad eqs: {len(shifts_q)} | cubic eqs: {len(tri_pairs)}")

    # Precompute unique shifts needed
    all_shifts = sorted(set(shifts_q) | {u for u, v in tri_pairs} | {v for u, v in tri_pairs})

    # Precompute chiral multipliers D1, D3
    sigmas = [tuple(1 if s == 0 else -1 for s in sg) for sg in np.ndindex((2,) * d)]
    freqs = np.arange(n)
    D1_mults, D3_mults = [], []
    for sg in sigmas:
        m1, m3 = np.array(1.0 + 0j), np.array(1.0 + 0j)
        for j in range(d):
            th = sg[j] * np.pi / n
            m1 = np.multiply.outer(m1, 1.0 + np.exp(1j * (th + 2.0 * np.pi * freqs / n)))
            m3 = np.multiply.outer(m3, 1.0 + np.exp(1j * (3.0 * th + 2.0 * np.pi * freqs / n)))
        D1_mults.append(m1)
        D3_mults.append(m3)

    u_vals = [U1, U2, U3] if n == 7 else [1.0 / (2.0 * math.cos(math.pi / 5.0)), 1.0 / (2.0 * math.cos(3.0 * math.pi / 5.0))]
    L_mults = []
    for ur in u_vals:
        lm = np.array(1.0)
        for j in range(d):
            lm = np.multiply.outer(lm, 1.0 + 2.0 * ur * np.cos(2.0 * np.pi * freqs / n))
        L_mults.append(lm)

    def eval_diag(f):
        sh_map = {sh: shift_arr(f, sh) for sh in all_shifts}
        q_errs = [np.sum(f * sh_map[ev]) - (M_target if all(c == 0 for c in ev) else 0.0) for ev in shifts_q]
        c_errs = [np.sum(f * sh_map[u] * sh_map[v]) - (M_target if (all(x == 0 for x in u) and all(x == 0 for x in v)) else 0.0)
                  for u, v in tri_pairs]
        fhat = np.fft.fftn(f)
        wc2_m3, wc2_l4 = 0.0, 0.0
        for m1, m3 in zip(D1_mults, D3_mults):
            u1 = np.fft.ifftn(fhat * m1)
            u3_t = np.fft.ifftn(fhat * m3)
            wc2_m3 += float(np.sum(np.abs(u1 ** 3 - u3_t) ** 2))
            wc2_l4 += float((np.sum(np.abs(u1) ** 4) - (2 ** d) * M_target) ** 2)
        wc2_m3 = math.sqrt(wc2_m3 / (len(D1_mults) * N))
        wc2_l4 = math.sqrt(wc2_l4 / len(D1_mults))
        glsce = []
        for lm in L_mults:
            Lf = np.fft.ifftn(fhat * lm).real
            glsce.append(math.sqrt(float(np.mean((Lf * f - f) ** 2))))
        S_box = np.zeros_like(f)
        for a in np.ndindex((2,) * d):
            S_box += shift_arr(f, tuple(-x for x in a))
        return (math.sqrt(float(np.mean(np.square(q_errs)))),
                math.sqrt(float(np.mean(np.square(c_errs)))),
                wc2_m3, wc2_l4, glsce,
                (float(np.min(f)), float(np.max(f)), float(np.min(S_box)), float(np.max(S_box))))

    # Optimize directly in physical space R^N by projecting x -> f0 + P_{Z_Lov}(x) and projecting grad!
    rng = np.random.default_rng(1234)
    for lvl in levels:
        def loss_and_grad(x_flat):
            x = x_flat.reshape(shape)
            f = f0 + project_zlov_grad(x, mask)
            sh_map = {sh: shift_arr(f, sh) for sh in all_shifts}
            tot = 0.0
            g = np.zeros(shape, dtype=float)

            # Level 1: quadratic IS
            for ev in shifts_q:
                r = float(np.sum(f * sh_map[ev])) - (M_target if all(c == 0 for c in ev) else 0.0)
                tot += r * r
                neg_ev = tuple(-c for c in ev)
                g += 2.0 * r * (sh_map[ev] + shift_arr(f, neg_ev))

            if lvl in (2, 5):
                for u, v in tri_pairs:
                    fu, fv = sh_map[u], sh_map[v]
                    r = float(np.sum(f * fu * fv)) - (M_target if (all(c == 0 for c in u) and all(c == 0 for c in v)) else 0.0)
                    tot += r * r
                    # d/df sum_x f(x) f(x+u) f(x+v)
                    # = f(x+u)f(x+v) + f(x-u)f(x+v-u) + f(x-v)f(x+u-v)
                    neg_u = tuple(-c for c in u)
                    neg_v = tuple(-c for c in v)
                    g += 2.0 * r * (fu * fv + shift_arr(f * fv, neg_u) + shift_arr(f * fu, neg_v))
                if lvl == 5:
                    neg_f = np.minimum(f, 0.0)
                    tot += 100.0 * float(np.sum(neg_f ** 2))
                    g += 200.0 * neg_f

            if lvl == 3:
                fhat = np.fft.fftn(f)
                # Pointwise m=3: sum |u1^3 - u3|^2 + 0.1 * (sum |u1|^4 - 2^d M)^2
                # Note d/df ||A f||^2: for complex linear op u = ifft(fft(f) * m), adjoint A^* v = ifft(fft(v) * conj(m)).real
                for m1, m3 in zip(D1_mults, D3_mults):
                    u1 = np.fft.ifftn(fhat * m1)
                    u3 = np.fft.ifftn(fhat * m3)
                    diff = u1 ** 3 - u3
                    tot += float(np.sum(np.abs(diff) ** 2))
                    # d/d(u1) |u1^3 - u3|^2 = 2 * diff * 3 * conj(u1)^2 (Wirtinger: d|z|^2 = 2 Re(conj(dz) z))
                    # Specifically, for real f, <g, df> = 2 Re <diff, 3 u1^2 du1 - du3>
                    # = 2 Re <3 conj(u1)^2 diff, du1> - 2 Re <diff, du3>
                    w1 = 3.0 * np.conj(u1) ** 2 * diff
                    g += 2.0 * np.fft.ifftn(np.fft.fftn(w1) * np.conj(m1)).real
                    g -= 2.0 * np.fft.ifftn(np.fft.fftn(diff) * np.conj(m3)).real
                    # L4 term
                    r4 = float(np.sum(np.abs(u1) ** 4)) - (2 ** d) * M_target
                    tot += 0.1 * r4 * r4
                    w4 = 4.0 * (np.abs(u1) ** 2) * u1
                    g += 0.2 * r4 * np.fft.ifftn(np.fft.fftn(w4) * np.conj(m1)).real

            if lvl == 4:
                fhat = np.fft.fftn(f)
                for lm in L_mults:
                    Lf = np.fft.ifftn(fhat * lm).real
                    res = Lf * f - f
                    tot += float(np.sum(res ** 2))
                    # d/df sum (Lf * f - f)^2: 2 * res * (Lf - 1) + 2 * L^*(res * f)
                    g += 2.0 * res * (Lf - 1.0) + 2.0 * np.fft.ifftn(np.fft.fftn(res * f) * np.conj(lm)).real

            g_proj = project_zlov_grad(g, mask)
            return tot, g_proj.ravel()

        best_val = 1e99
        best_f = None
        for _ in range(restarts):
            x0 = rng.normal(0.0, 0.3, size=N)
            res = minimize(loss_and_grad, x0, jac=True, method='L-BFGS-B',
                           options={'maxiter': maxiter, 'ftol': 1e-16, 'gtol': 1e-10})
            if res.fun < best_val:
                best_val = res.fun
                best_f = f0 + project_zlov_grad(res.x.reshape(shape), mask)
        q_rms, c_rms, wc2_m3, wc2_l4, glsce, rngs = eval_diag(best_f)
        glsce_str = ",".join(f"{v:.2e}" for v in glsce)
        print(f"  Level {lvl}: best_loss={best_val:.3e} | Q_rms={q_rms:.3e} | Cub_rms={c_rms:.3e} | "
              f"WC2_m3={wc2_m3:.3e} | WC2_L4={wc2_l4:.3e} | GLSCE=[{glsce_str}] | "
              f"f in [{rngs[0]:.3f},{rngs[1]:.3f}], B_d f in [{rngs[2]:.3f},{rngs[3]:.3f}]")


def check_gclp_parry_washout():
    print("\n=== 3. GCLP ASYMPTOTIC PARRY-SHELL WASHOUT PROOF CHECK ===")
    for d in [2, 4, 6, 8, 10, 14, 20]:
        h_star = max(1, round((2.0 * U1 / (1.0 + 2.0 * U1)) * d))
        c_h = int(math.floor(1.0 / (U1 ** h_star)))
        psi1 = c_h * (U1 ** h_star)
        defect_sq = (psi1 - 1.0) ** 2
        kraft = c_h * (0.5 ** h_star)
        psi_parry = U1 + sum(U1 ** (2 * k) for k in range(1, d // 2 + 1))
        k_parry = 0.5 + sum(0.5 ** (2 * k) for k in range(1, d // 2 + 1))
        print(f"  d={d:2d}: h*={h_star:2d}, c_h*={c_h:6d}, (psi1-1)^2={defect_sq:.3e}, K={kraft:.4f} | "
              f"Parry: (psi-1)^2={(psi_parry-1)**2:.3e}, K={k_parry:.4f}")


if __name__ == "__main__":
    check_isomorphism_h3_bnta_wc2()
    test_zlov_single_function_adversary(5, 2, 5.0, levels=(1, 2, 3, 4), restarts=5, maxiter=400)
    test_zlov_single_function_adversary(7, 2, THETA_C7 ** 2, levels=(1, 2, 3, 4, 5), restarts=10, maxiter=600)
    test_zlov_single_function_adversary(7, 3, THETA_C7 ** 3, levels=(1, 2, 3, 4, 5), restarts=5, maxiter=500)
    check_gclp_parry_washout()
    print(f"\nTotal time: {time.time()-t0:.2f}s")
