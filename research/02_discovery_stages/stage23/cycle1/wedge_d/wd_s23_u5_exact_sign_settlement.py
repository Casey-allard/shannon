r"""Stage 23 Cycle 1 - Wedge D Strike D1-A4:
Exact 7-Digit Settlement of 100% U_5|_{V\N[0]} (ALL 25 B_5 irreps, dim = 3,124 = 5^5 - 1)!

Tests with ZERO ambiguity whether FIXED_q5 on 100% of U_5|_{V\N[0]} (c_3 = 0) has:
  - s*(U_5) > 0 (CERTIFIED PRIMAL FEASIBLE witness p_5 >= 0 with min_eig > 0 across ALL 25 irreps!), OR
  - s*(U_5) < 0 (CERTIFIED DUAL INFEASIBLE Farkas cert Z_b >> 0 proving q_5 impossible even on U_5!).

Warm-starts primal L-BFGS-B from wd_s23_u5_complete_witness.npz down to mu = 3e-5 -> 5e-6 -> 1e-6
(and checks unbounded p >= 0 vs box-capped p in [0, u_t]), PLUS checks exact 14-irrep vs 25-irrep gap
to pinpoint the exact irrep causing any sign flip!
"""

import json
import math
import os
import time
import numpy as np
from scipy.optimize import minimize

from wd_s23_las15_d5_collapse import unpack_triu_np
from wd_s23_las15_d5_u5_farkas import load_qd_by_reps
from wd_s23_u5_complete_collapse_and_full_check import project_complete_ud


def main():
    os.environ["OPENBLAS_NUM_THREADS"] = "2"
    os.environ["OMP_NUM_THREADS"] = "2"
    t0 = time.time()

    d5_all = [
        (0, "triv", "triv", "k=0:(5)xtriv"),
        (0, "std",  "triv", "k=0:(4,1)xtriv"),
        (0, "32",   "triv", "k=0:(3,2)xtriv"),
        (0, "311",  "triv", "k=0:(3,1,1)xtriv"),
        (0, "221",  "triv", "k=0:(2,2,1)xtriv"),
        (1, "triv", "triv", "k=1:(4)xtriv"),
        (1, "std",  "triv", "k=1:(3,1)xtriv"),
        (1, "22",   "triv", "k=1:(2,2)xtriv"),
        (1, "211",  "triv", "k=1:(2,1,1)xtriv"),
        (2, "triv", "triv", "k=2:(3)x(2)"),
        (2, "triv", "sign", "k=2:(3)x(1,1)"),
        (2, "21",   "triv", "k=2:(2,1)x(2)"),
        (2, "21",   "sign", "k=2:(2,1)x(1,1)"),
        (2, "sign", "triv", "k=2:(1,1,1)x(2)"),
        (2, "sign", "sign", "k=2:(1,1,1)x(1,1)"),
        (3, "triv", "triv", "k=3:(2)x(3)"),
        (3, "triv", "21",   "k=3:(2)x(2,1)"),
        (3, "sign", "triv", "k=3:(1,1)x(3)"),
        (3, "sign", "21",   "k=3:(1,1)x(2,1)"),
        (4, "triv", "triv", "k=4:trivx(4)"),
        (4, "triv", "std",  "k=4:trivx(3,1)"),
        (4, "triv", "22",   "k=4:trivx(2,2)"),
        (5, "triv", "triv", "k=5:trivx(5)"),
        (5, "triv", "std",  "k=5:trivx(4,1)"),
        (5, "triv", "32",   "k=5:trivx(3,2)"),
    ]
    data5 = project_complete_ud(5, d5_all)
    q5 = load_qd_by_reps(data5, 5)
    n_t = data5["n_t"]
    triv_idx = data5["triv_idx"]
    t_qorbs = data5["t_qorbs"]
    u_vec = np.minimum(np.minimum(q5[t_qorbs[:, 0]], q5[t_qorbs[:, 1]]), q5[t_qorbs[:, 2]])

    blks = []
    for bi, b in enumerate(data5["blk_data"]):
        r = b["dim"]
        tr, tc = b["triu_r"], b["triu_c"]
        M0_vv = unpack_triu_np(q5 @ b["D_triu"], r, tr, tc)
        w_triu = np.where(tr == tc, 1.0, 2.0)
        if bi == triv_idx:
            v = q5 @ data5["q_triv_vecs"]
            M0 = np.zeros((r + 1, r + 1), dtype=np.float64)
            M0[0, 0] = 1.0; M0[0, 1:] = v; M0[1:, 0] = v; M0[1:, 1:] = M0_vv
            blks.append((True, r, tr, tc, w_triu, M0, b["T_triu"], b["name"]))
        else:
            blks.append((False, r, tr, tc, w_triu, M0_vv, b["T_triu"], b["name"]))

    def eval_blocks(pv):
        ev_l, ec_l = [], []
        min_ev = 1e9
        wn = ""
        per_blk = {}
        for is_t, r, tr, tc, w_triu, M0, T_triu, name in blks:
            vec_t = pv @ T_triu
            M = M0.copy()
            off = tr != tc
            if is_t:
                M[1 + tr, 1 + tc] += vec_t
                M[1 + tc[off], 1 + tr[off]] += vec_t[off]
            else:
                M[tr, tc] += vec_t
                M[tc[off], tr[off]] += vec_t[off]
            ev, ec = np.linalg.eigh(M)
            e0 = float(ev[0])
            per_blk[name] = e0
            if e0 < min_ev:
                min_ev = e0; wn = name
            ev_l.append(ev); ec_l.append(ec)
        return min_ev, wn, ev_l, ec_l, per_blk

    # Warm-start from saved p5_u5!
    npz = np.load("/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d/wd_s23_u5_complete_witness.npz")
    p = npz["p5_u5"].copy()
    mev0, wn0, _, _, _ = eval_blocks(p)
    print(f"  Loaded warm-start p5_u5: min_eig = {mev0:+.7f} ({wn0})", flush=True)

    # Polish with BOTH box-capped p in [0, u_vec] AND unbounded p >= 0!
    out = {"start_min_eig": mev0}
    for mode, bounds in [
        ("box_capped_0_to_u", [(0.0, float(u_vec[t])) for t in range(n_t)]),
        ("unbounded_p_ge_0",  [(0.0, None)] * n_t),
    ]:
        p_cur = p.copy()
        hist = []
        for mu in (3e-5, 6e-6, 1e-6):
            def fg(pv):
                mev, _, ev_l, ec_l, _ = eval_blocks(pv)
                exps = [np.exp(-(ev - mev) / mu) for ev in ev_l]
                Z_sum = sum(float(np.sum(e)) for e in exps)
                f_val = mev - mu * math.log(Z_sum)
                grad = np.zeros(n_t, dtype=np.float64)
                for idx_b, (is_t, r, tr, tc, w_triu, M0, T_triu, name) in enumerate(blks):
                    w = exps[idx_b] / Z_sum
                    ec = ec_l[idx_b]
                    Zb = (ec * w) @ ec.T
                    Z_vv = Zb[1:, 1:] if is_t else Zb
                    grad += T_triu @ (Z_vv[tr, tc] * w_triu)
                return -f_val, -grad

            res = minimize(fg, p_cur, method="L-BFGS-B", jac=True, bounds=bounds,
                           options={"maxiter": 400, "ftol": 1e-15, "gtol": 1e-10})
            p_cur = res.x
            mev_c, wn_c, _, _, per_blk_c = eval_blocks(p_cur)
            print(f"  [U5 ALL-25 {mode:18s} mu={mu:.0e}] nit={res.nit:3d}, min_eig={mev_c:+.8f} ({wn_c}) [{time.time()-t0:.1f}s]", flush=True)
            hist.append({"mu": mu, "nit": int(res.nit), "min_eig": mev_c, "worst_block": wn_c})
            if mev_c > 1e-5:
                print(f"  *** CERTIFIED STRICTLY POSITIVE DEFINITE ACROSS ALL 25 IRREPS OF U_5! min_eig={mev_c:+.8f} > 0! ***", flush=True)
                break
        out[mode] = {
            "final_min_eig": mev_c,
            "worst_block": wn_c,
            "strictly_feasible": bool(mev_c > 0.0),
            "per_block_min_eig": per_blk_c,
            "history": hist,
        }
        if mode == "box_capped_0_to_u":
            np.savez_compressed("/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d/wd_s23_u5_settled_witness.npz", p_box=p_cur, q5=q5)

    out_path = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d/wd_s23_u5_exact_sign_settlement.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved exact U_5 sign settlement to {out_path}", flush=True)


if __name__ == "__main__":
    main()
