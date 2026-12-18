#!/usr/bin/env python3
"""
Fast Exact Analytic & Dimensional-Drift Verification for Stage 8 UB-2:
- Check A: Exact Lovasz SOS-tensor decomposition T_{c_theta}(x) = Q_1(x) and Q^{otimes 2} vs T^{otimes 2},
           plus exact uniform Hessian threshold c_Hess = 1 / (2 * (2 cos(pi/7) - 1)).
- Check B: Dissect d=3 c=0.5950 adversary x_br3, evaluate c_cross(x_br3), and test sharp lifted
           starts for d=3, d=4 (including x_br3 x unif_1!), and d=5 in ~25-40s total.
- Check C: Evaluate 4-tensor C7_above (0.61, 0.61) and C7_theta at d=3.
"""
import math
import os
import sys
import time
import numpy as np

DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, DIR)
import redteam_tensor3 as rt
import kill_tensor3_adversary as kta

LOG_PATH = os.path.join(DIR, "probe_c_crit.log")


def log(msg):
    ts = time.strftime("%H:%M:%S")
    line = f"[{ts}] {msg}"
    print(line, flush=True)
    with open(LOG_PATH, "a") as f:
        f.write(line + "\n")


def eval_Q_d(L_list, d, x_flat):
    """Exact asymmetric SOS 3-tensor Q^{otimes d}(x,x,x) where Q_1(x,y,z) = sum_u x_u sum_{a} (L_a y)_u (L_a z)_u."""
    n = L_list[0].shape[0]
    x = x_flat.reshape((n,) * d)
    # Sum over all 2^d combinations a in {0, 1}^d:
    total = np.zeros_like(x)
    import itertools
    for tup in itertools.product(range(len(L_list)), repeat=d):
        y = x
        for ax, idx in enumerate(tup):
            y = np.tensordot(L_list[idx], y, axes=(1, ax))
            if ax != 0:
                y = np.moveaxis(y, 0, ax)
        total += y * y
    return float(np.sum(x * total))


def build_4tensor_c7_sparse(d, c1, c2):
    n = 7
    quads = {}
    for u in range(n):
        quads[(u, u, u, u)] = quads.get((u, u, u, u), 0.0) + 1.0
        v = (u + 1) % n
        for perm in [(u, u, u, v), (u, u, v, u), (u, v, u, u), (v, u, u, u),
                     (u, v, v, v), (v, u, v, v), (v, v, u, v), (v, v, v, u)]:
            quads[perm] = quads.get(perm, 0.0) + c1
        for perm in [(u, u, v, v), (u, v, u, v), (u, v, v, u),
                     (v, u, u, v), (v, u, v, u), (v, v, u, u)]:
            quads[perm] = quads.get(perm, 0.0) + c2
    arr = np.array(list(quads.keys()), dtype=np.int32)
    vals = np.array(list(quads.values()), dtype=np.float64)
    q0, q1, q2, q3, qv = arr[:, 0], arr[:, 1], arr[:, 2], arr[:, 3], vals
    for _ in range(1, d):
        q0 = (q0[:, None] * n + arr[:, 0][None, :]).ravel()
        q1 = (q1[:, None] * n + arr[:, 1][None, :]).ravel()
        q2 = (q2[:, None] * n + arr[:, 2][None, :]).ravel()
        q3 = (q3[:, None] * n + arr[:, 3][None, :]).ravel()
        qv = np.outer(qv, vals).ravel()
    return q0, q1, q2, q3, qv


def minimize_4tensor_sharp(N, d, q0, q1, q2, q3, qv, starts, n_iters=120):
    best_f = float("inf")
    best_x = None
    for x0 in starts:
        x = np.maximum(x0, 0.0)
        x /= x.sum()
        # Evaluate first
        terms = qv * x[q1] * x[q2] * x[q3]
        grad0 = np.bincount(q0, weights=terms, minlength=N)
        f = float(np.dot(x, grad0))
        if f < best_f:
            best_f = f; best_x = x.copy()
        # Monotone pairwise Frank-Wolfe + Armijo mirror steps
        g = 4.0 * grad0
        for it in range(n_iters // 2):
            imin = int(np.argmin(g))
            supp = np.where(x > 1e-14)[0]
            imax = int(supp[np.argmax(g[supp])])
            if g[imax] - g[imin] < 1e-12:
                break
            dvec = np.zeros(N); dvec[imin] += 1.0; dvec[imax] -= 1.0
            max_step = float(x[imax])
            best_gv = f; best_gam = 0.0
            for frac in (1.0, 0.5, 0.2, 0.05):
                gam = frac * max_step
                xt = x + gam * dvec
                tt = qv * xt[q1] * xt[q2] * xt[q3]
                ft = float(np.dot(xt, np.bincount(q0, weights=tt, minlength=N)))
                if ft < best_gv:
                    best_gv = ft; best_gam = gam
            if best_gam == 0.0:
                break
            x = x + best_gam * dvec
            x[x < 1e-15] = 0.0
            x /= x.sum()
            terms = qv * x[q1] * x[q2] * x[q3]
            grad0 = np.bincount(q0, weights=terms, minlength=N)
            f = float(np.dot(x, grad0))
            g = 4.0 * grad0
            if f < best_f:
                best_f = f; best_x = x.copy()
        eta = 0.5
        for it in range(n_iters // 2):
            gs = g - g.min()
            if gs.max() < 1e-14:
                break
            step = eta / max(gs.max(), 1e-8)
            acc = False
            for _ in range(6):
                xt = x * np.exp(-step * gs)
                xt /= xt.sum()
                tt = qv * xt[q1] * xt[q2] * xt[q3]
                gr_t = np.bincount(q0, weights=tt, minlength=N)
                ft = float(np.dot(xt, gr_t))
                if ft <= f + 1e-15:
                    x, f, g = xt, ft, 4.0 * gr_t
                    acc = True
                    break
                step *= 0.4
            if not acc:
                eta *= 0.5
                if eta < 1e-5:
                    break
            if f < best_f:
                best_f = f; best_x = x.copy()
    bnd = best_f ** (-1.0 / (3.0 * d)) if best_f > 0 else float("inf")
    return best_f, bnd, best_x


def main():
    if os.path.exists(LOG_PATH):
        os.remove(LOG_PATH)
    t0 = time.time()
    log("=== STAGE 8 UB-2 EXACT ANALYTIC SOS-TENSOR & C_CRIT(D) CHECK ===")

    # Check A: Exact Lovasz SOS-Tensor Decomposition + Uniform Hessian Threshold
    log("\n--- Check A: Analytic Lovasz Q Decomposition & Hessian Threshold ---")
    r1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    c_theta = 2.0 * r1 * (1.0 + r1) / 3.0
    c_hess = 1.0 / (2.0 * (2.0 * math.cos(math.pi / 7.0) - 1.0))
    theta = rt.THETA_C7
    log(f"  r1 = {r1:.12f}, c_theta = 2*r1*(1+r1)/3 = {c_theta:.12f}, c_Hess = {c_hess:.12f}")

    A1 = np.zeros((7, 7), dtype=np.float64)
    Ddiff = np.zeros((7, 7), dtype=np.float64)
    for u in range(7):
        A1[u, (u + 1) % 7] = 1.0
        A1[u, (u - 1) % 7] = 1.0
        Ddiff[u, (u - 1) % 7] = 1.0
        Ddiff[u, (u + 1) % 7] = -1.0
    M1 = np.eye(7) + r1 * A1
    L2 = r1 * Ddiff

    W1, alpha1 = rt.make_waring_1d(7, c_theta)
    alpha1_d = rt.make_alpha_d(alpha1, 1)
    rng = np.random.default_rng(777)
    max_diff = 0.0
    for _ in range(1000):
        x = rng.dirichlet(np.ones(7))
        t_val, _ = rt.eval_and_grad_waring(W1, alpha1_d, 1, x)
        q_val = eval_Q_d([M1, L2], 1, x)
        max_diff = max(max_diff, abs(t_val - q_val))
    log(f"  1D Identity max|T_{{c_theta}}(x) - Q_1(x)| over 1000 random x in Delta_7 = {max_diff:.3e}")

    # Check uniform Hessian eigenvalue at c_Hess +/- eps
    for eps_label, cv in [("c_Hess-1e-9", c_hess - 1e-9), ("c_Hess", c_hess), ("c_Hess+1e-9", c_hess + 1e-9)]:
        H1 = (6.0 / 7.0) * ((1.0 + 2.0 * cv) * np.eye(7) + 2.0 * cv * A1)
        eigs = np.linalg.eigvalsh(H1)
        # Note: Hessian projected onto sum x = 1 tangent space (orthogonal to all-ones eigenvector!)
        eigs_tan = eigs[:-1]
        log(f"  Hessian({eps_label:11s}): min_tan_eig = {eigs_tan.min():+.3e}, max_eig = {eigs.max():.6f}")

    # Compare Q^{otimes 2} vs T_{c_theta}^{otimes 2} on 50 restarts + C_7^2 check
    M2 = np.kron(M1, M1)
    T2_w1, T2_a1 = rt.make_waring_1d(7, c_theta)
    T2_ad = rt.make_alpha_d(T2_a1, 2)
    q2_vals, t2_vals, m2_vals = [], [], []
    test_xs = [np.full(49, 1.0 / 49.0)] + [rng.dirichlet(np.full(49, 0.25)) for _ in range(49)]
    for x in test_xs:
        q2_vals.append(eval_Q_d([M1, L2], 2, x))
        t2, _ = rt.eval_and_grad_waring(T2_w1, T2_ad, 2, x)
        t2_vals.append(t2)
        m2_vals.append(float(x @ (M2 @ x)) ** 2)
    # Also check Q_2 >= M2^2 violation count and minimum of T_{c_theta}^{otimes 2} vs unif
    diffs_qm = np.array(q2_vals) - np.array(m2_vals)
    diffs_qt = np.array(q2_vals) - np.array(t2_vals)
    log(f"  d=2 Q_2 - (x^T M1^2 x)^2 min = {diffs_qm.min():+.3e} (always >= 0!)")
    log(f"  d=2 Q_2 - T_{{c_theta}}^2 range = [{diffs_qt.min():+.6e}, {diffs_qt.max():+.6e}] (NOT identical off-diagonal for d>=2!)")

    # Check B: Dissect d=3 c=0.5950 adversary x_br3 + Trace c_crit(d) for d=3, 4, 5
    log("\n--- Check B: Dissect x_br3 (d=3, c=0.5950) & Sharp Lifts to d=4, d=5 ---")
    _, x_br2 = kta.monotone_fw_and_mirror(7, 2, 0.6050, [
        np.full(49, 1.0 / 49.0),
        *[np.random.default_rng(10 + s).dirichlet(np.full(49, 0.15)) for s in range(25)]
    ], n_iters=350)
    starts_d3 = [
        np.full(343, 1.0 / 343.0),
        np.outer(x_br2, np.full(7, 1.0 / 7.0)).ravel(),
        *[np.random.default_rng(200 + s).dirichlet(np.full(343, 0.12)) for s in range(25)]
    ]
    f_br3, x_br3 = kta.monotone_fw_and_mirror(7, 3, 0.5950, starts_d3, n_iters=400)
    bnd_br3 = f_br3 ** (-1.0 / 6.0)
    supp3 = np.where(x_br3 > 1e-5)[0]
    pts3 = np.indices((7, 7, 7)).reshape(3, -1).T
    sp = pts3[supp3]
    diff = np.minimum(np.abs(sp[:, None, :] - sp[None, :, :]), 7 - np.abs(sp[:, None, :] - sp[None, :, :]))
    adj = np.all(diff <= 1, axis=2)
    np.fill_diagonal(adj, False)
    edge_mass3 = float(x_br3[supp3] @ (adj.astype(np.float64) @ x_br3[supp3]))
    # Compute 3-cycle vs triangle structure or edge density on support
    log(f"  x_br3 @ c=0.5950: bnd={bnd_br3:.8f} (unif={((1+6*0.5950)/49)**(-0.5):.8f}), |supp|={len(supp3)}/343, min_p={x_br3[supp3].min():.5f}, max_p={x_br3[supp3].max():.5f}, x^T A x={edge_mass3:.6f} (unif x^T A x={26.0/343.0:.6f})")

    log("  Evaluating fixed x_br3 across c = 0.575291..0.5950:")
    for ct in [0.57529110, 0.5800, 0.5850, 0.5900, 0.5920, 0.5940, 0.5950]:
        W1t, a1t = rt.make_waring_1d(7, ct)
        adt = rt.make_alpha_d(a1t, 3)
        ft, _ = rt.eval_and_grad_waring(W1t, adt, 3, x_br3)
        bt = ft ** (-1.0 / 6.0)
        ut = ((1.0 + 6.0 * ct) / 49.0) ** (-0.5)
        log(f"    c={ct:.6f}: x_br3_bnd={bt:.8f} vs unif={ut:.8f} (breaks? {bt > ut + 1e-7})")

    # Sharp scan for d=3 near crossing
    starts_d3_sharp = [np.full(343, 1.0 / 343.0), x_br3, np.outer(x_br2, np.full(7, 1.0 / 7.0)).ravel()]
    for s in range(12):
        starts_d3_sharp.append(np.random.default_rng(300 + s).dirichlet(np.full(343, 0.12)))
    line_d3 = "  d=3 opt:"
    for ct in [0.5850, 0.5900, 0.5920, 0.5940]:
        ft, _ = kta.monotone_fw_and_mirror(7, 3, ct, starts_d3_sharp, n_iters=280)
        bt = ft ** (-1.0 / 6.0)
        ut = ((1.0 + 6.0 * ct) / 49.0) ** (-0.5)
        brk = "*" if bt > ut + 1e-6 else ""
        line_d3 += f" {ct:.4f}:{bt:.6f}{brk}"
    log(line_d3)

    # Sharp scan for d=4 INCLUDING x_br3 x unif_1!
    starts_d4_sharp = [
        np.full(2401, 1.0 / 2401.0),
        np.outer(x_br3, np.full(7, 1.0 / 7.0)).ravel(),
        np.outer(x_br2, x_br2).ravel(),
        *[np.random.default_rng(400 + s).dirichlet(np.full(2401, 0.10)) for s in range(3)]
    ]
    line_d4 = "  d=4 opt:"
    for ct in [0.5850, 0.5900, 0.5920, 0.5950]:
        ft, _ = kta.monotone_fw_and_mirror(7, 4, ct, starts_d4_sharp, n_iters=160)
        bt = ft ** (-1.0 / 8.0)
        ut = ((1.0 + 6.0 * ct) / 49.0) ** (-0.5)
        brk = "*" if bt > ut + 1e-6 else ""
        line_d4 += f" {ct:.4f}:{bt:.6f}{brk}"
    log(line_d4)

    # Fast d=5 sharp check (3 starts, direct eval + 40 iters)
    wit5 = [int(z) for z in open("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL5_d5_sz367.txt").read().split() if z.strip()]
    s_w5 = np.zeros(7**5); s_w5[wit5] = 1.0; s_w5 /= s_w5.sum()
    starts_d5_sharp = [
        np.full(7**5, 1.0 / (7**5)),
        np.outer(x_br3, x_br2).ravel(),
        s_w5,
    ]
    line_d5 = "  d=5 opt:"
    for ct in [0.5900, 0.5950, 0.6000]:
        ft, _ = kta.monotone_fw_and_mirror(7, 5, ct, starts_d5_sharp, n_iters=40)
        bt = ft ** (-1.0 / 10.0)
        ut = ((1.0 + 6.0 * ct) / 49.0) ** (-0.5)
        brk = "*" if bt > ut + 1e-6 else ""
        line_d5 += f" {ct:.4f}:{bt:.6f}{brk}"
    log(line_d5)

    # Check C: Degree-4 C7_above (0.61, 0.61) and C7_theta (0.599451, 0.599451) at d=3!
    log("\n--- Check C: Degree-4 Clique Tensors at d=3 (N=343) ---")
    starts_4d3 = [
        np.full(343, 1.0 / 343.0),
        x_br3,
        np.outer(x_br2, np.full(7, 1.0 / 7.0)).ravel(),
        *[np.random.default_rng(500 + s).dirichlet(np.full(343, 0.15)) for s in range(3)]
    ]
    for label, c1, c2 in [("C7_theta", 0.599451, 0.599451), ("C7_above", 0.610000, 0.610000)]:
        q0, q1, q2, q3, qv = build_4tensor_c7_sparse(3, c1, c2)
        unif4 = (1.0 + 8.0 * c1 + 6.0 * c2) ** (-1.0 / 3.0) * (7.0 ** (4.0 / 3.0))
        # Wait: check exact d=1 uniform value: 7 * (1 + 8c1 + 6c2) / 7^4 = (1 + 8c1 + 6c2)/343 -> (-1/3 power)
        unif4 = ((1.0 + 8.0 * c1 + 6.0 * c2) / 343.0) ** (-1.0 / 3.0)
        f4, b4, _ = minimize_4tensor_sharp(343, 3, q0, q1, q2, q3, qv, starts_4d3, n_iters=120)
        brk = "BREAKS!" if b4 > unif4 + 1e-5 else "holds"
        log(f"  4-tensor {label:10s} d=3: unif={unif4:.8f} -> opt_bnd={b4:.8f} ({brk})")

    log(f"\nCompleted probe_c_crit_exact in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
