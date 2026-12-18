#!/usr/bin/env python3
"""W-01 / 01: verify the weighted-pentagon constants from the Step-19/21 record.

Exact (stdlib): alpha_w by subset enumeration, alpha_w^2 by the diagonal code,
p*, H(p*), and the identity log theta_w = lambda(p*) + sum_i p*_i log q_i.
Numerical (CLARABEL through cvxpy, run on wick): the weighted-theta SDP
    theta_w(q) = max { (sqrt q)^T X (sqrt q) : X psd, tr X = 1, X_ij = 0 on E(C5) }
and the record's theta-optimal type formula p_i = sqrt(q_i) (X sqrt q)_i / theta_w.

Run on wick:
    /home/callard/shannon/.venv/bin/python -B 01_constants.py
Output: results/constants.json
"""
import itertools
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)

Q = (359, 19, 8, 8, 348)
N = 5
PSTAR_RECORD = np.array(
    [0.7009033385133604, 0.013183724032965688, 0.010227557944627553,
     0.008450370846843754, 0.26723500866220257]
)
LAMSTAR_RECORD = 0.14175224710481737
THETA_W_RECORD_FLOAT = 367.5885577389
THETA_W_RECORD_BRACKET = (367.588537328, 367.589300180)  # Step-19 exact rational certificate


def cyc_dist(a, b, q=5):
    d = (a - b) % q
    return min(d, q - d)


def main():
    # ---- exact: weighted independence number of the blow-up C5[q] ----
    best = (-1, None)
    for mask in range(1 << N):
        S = [i for i in range(N) if (mask >> i) & 1]
        indep = all(cyc_dist(a, b) > 1 for a, b in itertools.combinations(S, 2))
        if indep:
            w = sum(Q[i] for i in S)
            if w > best[0]:
                best = (w, S)
    alpha_w = best[0]
    assert alpha_w == 367, alpha_w

    # ---- exact: the diagonal (umbrella) code in C5[q]^2 ----
    # { (i, 2i mod 5) }: weight sum_i q_i q_{2i}; independent because 2(i-j) != +-1 for j-i=+-1.
    diag_sq = sum(Q[i] * Q[(2 * i) % 5] for i in range(N))
    assert diag_sq == 134753, diag_sq
    alpha_w3_record = 49475407  # recorded CP-SAT value; not recomputed here

    # ---- record-consistency identities ----
    H_pstar = -sum(p * math.log(p) for p in PSTAR_RECORD)
    sum_p_logq = sum(PSTAR_RECORD[i] * math.log(Q[i]) for i in range(N))
    log_theta_from_identity = LAMSTAR_RECORD + sum_p_logq

    # ---- numerical: weighted theta SDP (CLARABEL) ----
    import cvxpy as cp

    sw = np.sqrt(np.array(Q, dtype=float))
    X = cp.Variable((N, N), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(N):
        cons.append(X[i, (i + 1) % N] == 0)
    prob = cp.Problem(cp.Maximize(sw @ X @ sw), cons)
    prob.solve(solver=cp.CLARABEL,
               tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12, max_iter=500)
    theta_w = float(prob.value)
    Xv = np.array(X.value)
    p_sdp = sw * (Xv @ sw) / theta_w
    edge_res = max(abs(float(Xv[i, (i + 1) % N])) for i in range(N))
    min_eig = float(np.linalg.eigvalsh(Xv).min())
    trace_res = float(abs(np.trace(Xv) - 1.0))

    def _get_dual(i):
        c = prob.constraints[i]
        return c.dual_value

    # constraints: [PSD, trace, then 5 edge equalities]
    dual_psd = _get_dual(0)
    dual_trace = float(np.asarray(_get_dual(1)).ravel()[0])
    dual_edges = [float(np.asarray(_get_dual(2 + i)).ravel()[0]) for i in range(N)]

    out = {
        "question": "verify weighted-pentagon constants for W-01",
        "q": list(Q),
        "sum_q": sum(Q),
        "alpha_w": alpha_w,
        "alpha_w_minimiser": best[1],
        "alpha_w_2_diagonal_code": diag_sq,
        "alpha_w_3_record": alpha_w3_record,
        "pstar_record": PSTAR_RECORD.tolist(),
        "lambda_record": LAMSTAR_RECORD,
        "H_pstar": H_pstar,
        "sum_p_logq": sum_p_logq,
        "log_theta_identity": log_theta_from_identity,
        "exp_log_theta_identity": math.exp(log_theta_from_identity),
        "theta_w_sdp": theta_w,
        "theta_w_record_float": THETA_W_RECORD_FLOAT,
        "theta_w_record_bracket": list(THETA_W_RECORD_BRACKET),
        "theta_w_minus_record_float": theta_w - THETA_W_RECORD_FLOAT,
        "pstar_from_sdp": p_sdp.tolist(),
        "pstar_max_abs_dev_from_record": float(np.abs(p_sdp - PSTAR_RECORD).max()),
        "sdp_status": str(prob.status),
        "sdp_primal_residual": {
            "min_eigenvalue_X": min_eig,
            "trace_minus_1": trace_res,
            "max_abs_edge_entry": edge_res,
        },
        "sdp_dual_trace": dual_trace,
        "sdp_dual_edges": dual_edges,
        "duality_gap_head": None,
    }
    # a cheap primal-dual gap: trace dual is the equality marginal for tr X=1,
    # the PSD dual matrix norm gives the remaining multiplier; record the
    # objective difference from the returned dual board if cvxpy exposes it.
    try:
        out["sdp_dual_objective"] = float(prob.solver_stats.extra_stats["dual_objective_value"])
        out["sdp_primal_dual_gap"] = theta_w - out["sdp_dual_objective"]
    except Exception:
        pass

    with open(OUT / "01_constants.json", "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps({k: out[k] for k in (
        "alpha_w", "alpha_w_2_diagonal_code", "theta_w_sdp",
        "theta_w_record_float", "pstar_max_abs_dev_from_record",
        "H_pstar", "theta_w_sdp")}, indent=1))
    print("wrote", OUT / "01_constants.json")


if __name__ == "__main__":
    main()
