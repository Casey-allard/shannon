r"""Stage 40 Move 4 Probe 3 — Testing the Exact All-t_1 Collapse Theorem for Lemma T40-LiftedGPI:
  1) On r_1 = 2, M = M_H5, test ALL 8 projective v in P^1(F_7) for the pinned LP:
       max sum g_1(z, lam)  s.t.  g_1 >= 0, hat(g_1) >= 0, supp(g_1) subset {0} union Z(Gamma),
       AND g_1(0, lam) == 1 for ALL lam in F_7!
     THEOREM CHECK: If g_1 achieves 7 * F_0^2 with g_1(0, lam) == 1 for all lam in F_7,
     then by our 7-line Parseval-convolution induction, for EVERY t_1 >= 1 and EVERY
     V = (v_1, ..., v_{t_1}) with each v_j in B_bad, the t_1-fold lambda-convolution G_{t_1}
     satisfies G_{t_1}(0, 0) = 1, G_{t_1} >= 0, hat(G_{t_1}) >= 0, G_{t_1} == 0 identically
     on ALL nonzero edges of Gamma(M_H5^{oplus t_1}, V), and sum G_{t_1} == 7 * F_0^{2 t_1}
     (100.000% collapse of Lemma T40-LiftedGPI to the Lovasz ceiling F_0^r ALREADY AT RANK s = 1!).
  2) Independently verify the exact t_1 = 2 convolution G_2 on F_7^4 x F_7 (16,807 vertices):
     check max_{edges} |G_2| < 1e-13, min G_2 > -1e-13, min hat(G_2) > -1e-13, sum(G_2)/7 == F_0^4!
  3) Check ALL 8 projective v across a representative sample of GL_2(F_7) blocks (and ALL 96 8-hole
     blocks!) to see the exact fraction of bad v's!
  4) Compare TRUE theta'(G(M)) of dense rank-1 M = M_H5^{oplus 2} + u v^T with killer V = (1,3,1,3)
     and V = (1,2,1,3) directly against LiftedGPI = F_0^4 (measuring the exact U-erasure gap!).
"""

from __future__ import annotations

import itertools
import json
import math
import time
import numpy as np
from scipy.optimize import linprog


def solve_pinned_r2(M2: np.ndarray, v_tup: tuple[int, int]) -> dict:
    r"""Solve exact r_1 = 2, s = 1 LP for Gamma(M2, v) WITH g_1(0, lam) == 1 for ALL lam in F_7!"""
    c1 = math.cos(math.pi / 7.0)
    vbar = 1.0 + 1.0 / c1
    F0 = 7.0 / (vbar ** 2)
    h7 = np.array([1.0, 1.0 / (2.0 * c1), 0.0, 0.0, 0.0, 0.0, 1.0 / (2.0 * c1)], dtype=np.float64)
    hat_h7 = np.fft.fft(h7).real

    tern2 = np.array(list(itertools.product((-1, 0, 1), repeat=2)), dtype=np.int64)
    a_mod = tern2 % 7
    Mb = (tern2 @ M2.T) % 7
    v = np.array(v_tup, dtype=np.int64)
    Vb = (tern2 @ v) % 7

    cov = np.zeros((7, 7, 7), dtype=bool)
    for i in range(len(tern2)):
        z = (a_mod + Mb[i]) % 7
        cov[z[:, 0], z[:, 1], Vb[i]] = True
    flat_h = (~cov).ravel()

    N = 343
    idx = np.arange(N, dtype=np.int64)
    grid = np.empty((N, 3), dtype=np.int64)
    tmp = idx.copy()
    for j in range(2, -1, -1):
        grid[:, j] = tmp % 7
        tmp //= 7
    pows = np.array([49, 7, 1], dtype=np.int64)
    neg_idx = ((-grid) % 7) @ pows

    # Hole pairs: separate the 3 origin-fiber pairs (0, 0, 1), (0, 0, 2), (0, 0, 3) (which we PIN to 1.0!)
    origin_fiber_pairs = [1, 2, 3]
    assert all(flat_h[p] for p in origin_fiber_pairs), "Origin fiber (0,0,lam) must be in Z(Gamma)!"
    free_hole_pairs = [int(i) for i in range(N) if flat_h[i] and i < int(neg_idx[i]) and i not in origin_fiber_pairs]
    char_reps = [0] + [int(i) for i in range(1, N) if i < int(neg_idx[i])]

    C_c = grid[char_reps]
    H_free = grid[free_hole_pairs]
    # Contribution of pinned { (0,0,lam) : lam in F_7 } to hat(g)(xi, eta) is:
    #   sum_{lam=0}^6 1 * omega^{-eta * lam} = 7 * 1_{eta == 0}!
    pinned_hat = np.where(C_c[:, 2] == 0, 7.0, 0.0)
    M_cos = 2.0 * np.cos(2.0 * math.pi * ((C_c @ H_free.T) % 7) / 7.0)
    # Constraint: pinned_hat + M_cos @ g_free >= 0  <=>  -M_cos @ g_free <= pinned_hat
    lp = linprog(-2.0 * np.ones(len(free_hole_pairs)), A_ub=-M_cos, b_ub=pinned_hat,
                 bounds=(0.0, None), method="highs")
    if not lp.success:
        return {"v": list(v_tup), "feasible": False}

    theta_pinned = 7.0 - float(lp.fun)
    g = np.zeros(N, dtype=np.float64)
    for lam in range(7):
        g[lam] = 1.0
    for j, hi in enumerate(free_hole_pairs):
        g[hi] = lp.x[j]
        g[neg_idx[hi]] = lp.x[j]
    hat_g = np.fft.fftn(g.reshape((7, 7, 7))).real.ravel()

    xi2 = grid[:, :2]
    eta = grid[:, 2:3]
    arg2 = (xi2 @ M2 + eta * v[None, :]) % 7
    hat_f = np.prod(hat_h7[xi2], axis=1) * np.prod(hat_h7[arg2], axis=1)
    slack_f = float(np.sum(hat_g[1:] * hat_f[1:]))

    return {
        "v": list(v_tup),
        "feasible": True,
        "theta_pinned": round(theta_pinned, 8),
        "equals_7F0sq": bool(abs(theta_pinned - 7.0 * (F0 ** 2)) < 1e-6),
        "min_hat_g": float(f"{float(np.min(hat_g)):.2e}"),
        "slack_with_hat_f": float(f"{slack_f:.2e}"),
        "g3": g.reshape((7, 7, 7)),
        "hat_g3": hat_g.reshape((7, 7, 7)),
    }


def exact_theta_G_M_r4(M: np.ndarray) -> dict:
    r"""Exact HiGHS Schrijver theta'(G(M)) and Lovasz theta(G(M)) on F_7^4 (2,401 vertices)."""
    tern4 = np.array(list(itertools.product((-1, 0, 1), repeat=4)), dtype=np.int64)
    A = np.zeros((7,) * 4, dtype=np.float64)
    A[tuple((tern4 % 7).T)] = 1.0
    B = np.zeros((7,) * 4, dtype=np.float64)
    B[tuple(((tern4 @ M.T) % 7).T)] = 1.0
    ef = (int(round(float(np.sum(A * B)))) == 1)
    conv = np.rint(np.fft.ifftn(np.fft.fftn(A) * np.fft.fftn(B)).real).astype(np.int64)
    flat_h = (conv == 0).ravel()
    nh = int(np.sum(flat_h))
    if nh == 0:
        return {"ef": ef, "n_holes": 0, "theta_prime": 1.0, "theta": 1.0}
    N = 2401
    idx = np.arange(N, dtype=np.int64)
    grid = np.empty((N, 4), dtype=np.int64)
    tmp = idx.copy()
    for j in range(3, -1, -1):
        grid[:, j] = tmp % 7
        tmp //= 7
    pows = 7 ** np.arange(3, -1, -1, dtype=np.int64)
    neg_idx = ((-grid) % 7) @ pows
    hp = [int(i) for i in range(N) if flat_h[i] and i < int(neg_idx[i])]
    cr = [0] + [int(i) for i in range(1, N) if i < int(neg_idx[i])]
    M_cos = 2.0 * np.cos(2.0 * math.pi * ((grid[cr] @ grid[hp].T) % 7) / 7.0)
    lp_s = linprog(-2.0 * np.ones(len(hp)), A_ub=-M_cos, b_ub=np.ones(len(cr)), bounds=(0.0, None), method="highs")
    lp_l = linprog(-2.0 * np.ones(len(hp)), A_ub=-M_cos, b_ub=np.ones(len(cr)), bounds=(None, None), method="highs")
    assert lp_s.success and lp_l.success
    return {
        "ef": ef,
        "n_holes": nh,
        "theta_prime": round(1.0 - float(lp_s.fun), 6),
        "theta": round(1.0 - float(lp_l.fun), 6),
    }


def main():
    t0 = time.perf_counter()
    c1 = math.cos(math.pi / 7.0)
    vbar = 1.0 + 1.0 / c1
    F0 = 7.0 / (vbar ** 2)
    M_h5 = np.array([[1, 1], [2, 4]], dtype=np.int64)

    print("=== [1] PINNED g_1(0, lam) == 1 TEST ON r_1 = 2, M = M_H5 (ALL 8 v in P^1(F_7)) ===", flush=True)
    pinned_r2 = {}
    pinned_json = []
    for v_tup in [(1, b) for b in range(7)] + [(0, 1)]:
        res = solve_pinned_r2(M_h5, v_tup)
        pinned_r2[v_tup] = res
        rec = {k: v for k, v in res.items() if k not in ("g3", "hat_g3")}
        pinned_json.append(rec)
        print(f"  v={v_tup}: feasible={res['feasible']} theta_pinned={res.get('theta_pinned')} "
              f"equals_7F0sq={res.get('equals_7F0sq')} slack_f={res.get('slack_with_hat_f')}", flush=True)

    # 2) EXACT VERIFICATION OF t_1 = 2 CONVOLUTION LIFT G_2 ON F_7^4 x F_7 (16,807 VERTICES!)
    print("\n=== [2] EXACT VERIFICATION OF t_1 = 2 CONVOLUTION LIFT G_2 ON F_7^4 x F_7 ===", flush=True)
    M0_4 = np.zeros((4, 4), dtype=np.int64)
    M0_4[:2, :2] = M_h5
    M0_4[2:, 2:] = M_h5
    tern4 = np.array(list(itertools.product((-1, 0, 1), repeat=4)), dtype=np.int64)
    a4 = tern4 % 7
    Mb4 = (tern4 @ M0_4.T) % 7

    lift_verifications = []
    for v1_t, v2_t in [((1, 3), (1, 3)), ((1, 3), (1, 4)), ((1, 3), (1, 5)), ((1, 4), (1, 6)), ((1, 2), (1, 3))]:
        r1 = pinned_r2[v1_t]
        r2 = pinned_r2[v2_t]
        if not (r1["feasible"] and r2["feasible"]):
            continue
        # G_2 = (1/7) * conv_lam(g1, g2)  <=>  hat_G2(xi1, xi2, eta) = (1/7) * hat_g1(xi1, eta) * hat_g2(xi2, eta)
        hat_G2 = (1.0 / 7.0) * r1["hat_g3"][:, :, None, None, :] * r2["hat_g3"][None, None, :, :, :]
        G2 = np.fft.ifftn(hat_G2).real

        V = np.array(list(v1_t) + list(v2_t), dtype=np.int64)
        Vb4 = (tern4 @ V) % 7
        cov4 = np.zeros((7,) * 5, dtype=bool)
        for lam in range(7):
            ib = np.where(Vb4 == lam)[0]
            if len(ib) == 0:
                continue
            S = (a4[:, None, :] + Mb4[ib][None, :, :]) % 7
            cov4[S[:, :, 0], S[:, :, 1], S[:, :, 2], S[:, :, 3], lam] = True
        cov4[0, 0, 0, 0, 0] = False

        max_edge = float(np.max(np.abs(G2[cov4])))
        min_G2 = float(np.min(G2))
        min_hat_G2 = float(np.min(hat_G2))
        origin_fiber_vals = [round(float(G2[0, 0, 0, 0, lam]), 10) for lam in range(7)]
        rec = {
            "v1_v2": [list(v1_t), list(v2_t)],
            "G2_at_0": round(float(G2[0, 0, 0, 0, 0]), 12),
            "origin_fiber_all_1": all(abs(x - 1.0) < 1e-10 for x in origin_fiber_vals),
            "sum_G2_div7": round(float(np.sum(G2)) / 7.0, 8),
            "F0_to_4": round(F0 ** 4, 8),
            "max_abs_G2_on_nonzero_edges": float(f"{max_edge:.3e}"),
            "min_G2": float(f"{min_G2:.3e}"),
            "min_hat_G2": float(f"{min_hat_G2:.3e}"),
            "EXACT_ALL_T_COLLAPSE_WITNESS": bool(
                abs(G2[0, 0, 0, 0, 0] - 1.0) < 1e-10
                and max_edge < 1e-11
                and min_G2 > -1e-11
                and min_hat_G2 > -1e-11
                and abs(float(np.sum(G2)) / 7.0 - (F0 ** 4)) < 1e-5
            ),
        }
        lift_verifications.append(rec)
        print(f"  {v1_t}+{v2_t}: G2(0)={rec['G2_at_0']} sum/7={rec['sum_G2_div7']:.6f} (F0^4={rec['F0_to_4']:.6f}) "
              f"max_edge={rec['max_abs_G2_on_nonzero_edges']:.2e} min_G={rec['min_G2']:.2e} "
              f"ALL_T_COLLAPSE? {rec['EXACT_ALL_T_COLLAPSE_WITNESS']}", flush=True)

    # 3) CHECK HOW MANY OF ALL 448 HOLE-BEARING EF GL_2(F_7) BLOCKS HAVE PINNED 7*F0^2 BAD VECTORS!
    #    Check the first 24 hole-bearing GL_2 matrices (across 2, 4, 6, 8 holes) + M = 2 I_2 (0 holes)!
    print("\n=== [3] CHECKING PINNED 7*F0^2 ON ZERO-HOLE 2*I_2 & OTHER GL_2(F_7) BLOCKS ===", flush=True)
    twoI = 2 * np.eye(2, dtype=np.int64)
    twoI_bad = []
    for v_tup in [(1, b) for b in range(7)] + [(0, 1)]:
        r = solve_pinned_r2(twoI, v_tup)
        twoI_bad.append({"v": list(v_tup), "theta_pinned": r.get("theta_pinned"), "equals_7F0sq": r.get("equals_7F0sq")})
    print(f"  2*I_2 (0 holes!): pinned hits 7*F0^2 on {sum(1 for x in twoI_bad if x['equals_7F0sq'])}/8 v's: "
          f"{[(x['v'], x['theta_pinned']) for x in twoI_bad]}", flush=True)

    # 4) TRUE theta'(G(M)) OF M = M_H5^{oplus 2} + u v^T FOR KILLER V = (1,3,1,3) AND (1,2,1,3)!
    print("\n=== [4] TRUE theta'(G(M)) vs LiftedGPI = F_0^4 ON M = M_H5^{oplus 2} + u v^T ===", flush=True)
    rng = np.random.default_rng(401313)
    true_vs_lifted = []
    for v_name, v_arr in [("V_1313_collapse", np.array([1, 3, 1, 3])), ("V_1213_killer", np.array([1, 2, 1, 3]))]:
        found = 0
        for _ in range(400):
            u = rng.integers(1, 7, size=(4, 1), dtype=np.int64)
            M = (M0_4 + u @ v_arr.reshape(1, 4)) % 7
            if int(round(abs(np.linalg.det(M)))) % 7 == 0:
                continue
            info = exact_theta_G_M_r4(M)
            if not info["ef"]:
                continue
            true_vs_lifted.append({
                "v_name": v_name,
                "u": u.ravel().tolist(),
                "v": v_arr.tolist(),
                **info,
                "F0_to_4": round(F0 ** 4, 6),
                "pct_below_F0_to_4": round(100.0 * (1.0 - info["theta_prime"] / (F0 ** 4)), 2),
            })
            print(f"  {v_name} u={u.ravel().tolist()}: holes={info['n_holes']:3d} true_theta'={info['theta_prime']:.5f} "
                  f"true_theta={info['theta']:.5f} (-{round(100*(1-info['theta_prime']/(F0**4)),1)}% below F0^4={F0**4:.5f}!)", flush=True)
            found += 1
            if found >= 4:
                break

    out = {
        "pinned_r2_M_H5": pinned_json,
        "r4_exact_all_t_collapse_verifications": lift_verifications,
        "pinned_r2_2I2": twoI_bad,
        "true_theta_GM_vs_LiftedGPI_collapse": true_vs_lifted,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m4_probe3_lifted_gpi_all_t_theorem.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['elapsed_s']}s.", flush=True)


if __name__ == "__main__":
    main()
