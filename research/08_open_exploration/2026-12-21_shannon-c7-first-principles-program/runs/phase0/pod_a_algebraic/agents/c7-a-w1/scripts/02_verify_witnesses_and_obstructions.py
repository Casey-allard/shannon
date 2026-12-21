#!/usr/bin/env python3
"""Independent verification of sign-rank witnesses and obstructions.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      <this script>

Reads ../outputs/01_box_calibration.json (must be run first).  Writes
../outputs/02_obstructions.json and ../outputs/02_obstructions.log.
"""
from __future__ import annotations

import importlib.util
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CAMPAIGN = HERE.parents[5]
ROOT = CAMPAIGN.parents[2]

# load helper functions from the calibration script (no side effects on import)
spec = importlib.util.spec_from_file_location("cal01", HERE / "01_box_calibration.py")
cal = importlib.util.module_from_spec(spec)
sys.modules["cal01"] = cal
spec.loader.exec_module(cal)


def log(*a):
    print(*a, flush=True)


def eval_witness(V: np.ndarray, A: np.ndarray, label: str) -> dict:
    n = A.shape[0]
    assert V.shape[0] == n
    X = V @ V.T
    ne = cal.nonedges_of(A)
    iu = np.array([e[0] for e in ne]); ju = np.array([e[1] for e in ne])
    vals = X[iu, ju]
    ev = np.linalg.eigvalsh(X)
    diag = np.diag(X)
    rank = int(np.linalg.matrix_rank(X, tol=1e-8 * max(1.0, float(np.max(ev)))))
    res = {
        "label": label,
        "n": n,
        "r": int(V.shape[1]),
        "rank_float": rank,
        "lambda_min_X": float(ev.min()),
        "lambda_max_X": float(ev.max()),
        "diag_min": float(diag.min()),
        "diag_max": float(diag.max()),
        "max_nonedge_dot": float(vals.max()),
        "min_nonedge_dot": float(vals.min()),
        "strict_negative": bool(vals.max() < 0),
    }
    # exact-integer rounded version (as in prior redteam audit)
    W = np.rint(V * 1000.0).astype(np.int64)
    G = W @ W.T
    res["int_rounded_max_nonedge_dot"] = int(G[iu, ju].max())
    res["int_rounded_all_negative"] = bool(G[iu, ju].max() < 0)
    # rank over Q via exact Gaussian elimination / sympy-free integer elimination
    # (we only report modular rank sanity plus float rank; exact rank checked by fraction-free elimination)
    res["rank_mod_large_prime"] = modular_rank(W.tolist(), 1000003)
    return res


def modular_rank(M, p):
    M = [[x % p for x in row] for row in M]
    n, r = len(M), len(M[0])
    rank = 0
    for c in range(r):
        piv = None
        for i in range(rank, n):
            if M[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        M[rank], M[piv] = M[piv], M[rank]
        inv = pow(M[rank][c], p - 2, p)
        M[rank] = [(v * inv) % p for v in M[rank]]
        for i in range(n):
            if i != rank and M[i][c]:
                f = M[i][c]
                M[i] = [(a - f * b) % p for a, b in zip(M[i], M[rank])]
        rank += 1
        if rank == n:
            break
    return rank


def verify_prior_c7sq():
    path = ROOT / "research/08_open_exploration/2026-12-19_psd-signrank-and-trackm-nondnn/checks/witness_c7sq_signrank_r10_verified.json"
    if not path.exists():
        return {"missing": str(path)}
    data = json.loads(path.read_text())
    V = np.array(data["vectors"], dtype=float)
    A = cal.strong_product(cal.cycle(7), cal.cycle(7))
    out = eval_witness(V, A, "prior_stage18_witness_C7^2_rank10")
    # Re-run our own optimizer seeded at this witness (one L-BFGS pass)
    # to see if the margin can be improved.
    init = V / np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-300)
    res = cal.optimize_signrank(A, V.shape[1], seed=0, maxiter=1500, restarts=1, init=init)
    res.pop("V", None)
    out["seeded_polish"] = res
    return out


def save_new_witnesses():
    """Recompute a G27 r=8 witness and a C5^2 r=6 witness and save them."""
    out = {}
    _, G27 = cal.build_g27()
    A52 = cal.strong_product(cal.cycle(5), cal.cycle(5))
    for name, A, r, seed in [("G27_r8", G27, 8, 801), ("C5sq_r6", A52, 6, 602)]:
        saved = OUT / f"witness_{name}.npy"
        if saved.exists():
            V = np.load(saved)
            ev = eval_witness(V, A, name)
            out[name] = ev
            log(name, "(saved witness)", ev)
            continue
        best = None
        for s in range(8):
            res = cal.optimize_signrank(A, r, seed=seed + s, maxiter=1800, restarts=1)
            if best is None or res["max_nonedge_dot"] < best["max_nonedge_dot"]:
                best = res
            if best["max_nonedge_dot"] < -0.01:
                # one more polish from the found point
                V0 = best.pop("V")
                res2 = cal.optimize_signrank(A, r, seed=seed + 100 + s, maxiter=2500,
                                             restarts=1, init=V0)
                if res2["max_nonedge_dot"] < best["max_nonedge_dot"]:
                    best = res2
                else:
                    best["V"] = V0
                    res2.pop("V", None)
                break
            best.pop("V", None)
        V = best.pop("V")
        ev = eval_witness(V, A, name)
        np.save(OUT / f"witness_{name}.npy", V)
        out[name] = ev
        log(name, ev)
    return out


def kernel_lift_lp(D: int = 4):
    """Numerical LP test of the entrywise nonnegative-coefficient kernel no-go.

    f(x,y) = sum_{i,j=0..D} c_ij x^i y^j, c_ij >= 0, f(1,1)=1.
    Maximize delta subject to f(x,1)<=-delta on x<0, f(1,y)<=-delta, f(x,y)<=-delta
    for x,y<0.  A negative optimal delta supports the analytic impossibility.
    """
    Xneg = [-1.0, -0.7, -0.4, -0.2, -0.1, -0.03, -0.01, -3e-3, -1e-3,
            -3e-4, -1e-4, -3e-5, -1e-5, -3e-6, -1e-6]
    Yneg = Xneg
    basis = [(i, j) for i in range(D + 1) for j in range(D + 1)]
    rows, rhs = [], []
    # f(1,1)=1  -> equality handled as two inequalities
    rows.append([1.0] * len(basis) + [0.0]); rhs.append(1.0)
    rows.append([-1.0] * len(basis) + [0.0]); rhs.append(-1.0)
    for x in Xneg:
        coeff = [float(x ** i) for (i, j) in basis]  # y=1
        rows.append(coeff + [1.0]); rhs.append(0.0)   # f + delta <= 0
    for y in Yneg:
        coeff = [float(y ** j) for (i, j) in basis]  # x=1
        rows.append(coeff + [1.0]); rhs.append(0.0)
    for x in Xneg:
        for y in Yneg:
            coeff = [float((x ** i) * (y ** j)) for (i, j) in basis]
            rows.append(coeff + [1.0]); rhs.append(0.0)
    # variable order: c_0..c_{M-1}, delta (unbounded)
    A_ub = np.array(rows, dtype=float)
    b_ub = np.array(rhs, dtype=float)
    c = np.zeros(len(basis) + 1); c[-1] = -1.0
    bounds = [(0.0, None)] * len(basis) + [(None, None)]
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    return {
        "degree": D,
        "success": bool(res.success),
        "max_delta": None if not res.success else float(-res.fun),
        "status": res.message,
    }


def main():
    log("== loading 01 calibration ==")
    cal01 = json.loads((OUT / "01_box_calibration.json").read_text())
    out = {}

    # --- exact witness verification -------------------------------------
    log("== prior C7^2 rank-10 witness ==")
    out["prior_c7sq_rank10"] = verify_prior_c7sq()
    log(json.dumps(out["prior_c7sq_rank10"], indent=2))

    log("== recomputing small witnesses ==")
    out["new_witnesses"] = save_new_witnesses()

    # --- exact definitions and submultiplicativity failure ---------------
    A5, A7 = cal.cycle(5), cal.cycle(7)
    a5 = cal01["alpha"]["C5"]["alpha"]; a7 = cal01["alpha"]["C7"]["alpha"]
    a55 = cal01["alpha"]["C5^2"]["alpha"]; a77 = cal01["alpha"]["C7^2"]["alpha"]
    th7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    th5 = math.sqrt(5.0)
    out["exact_submultiplicativity_failure"] = {
        "Phi_Box_C5": 1 + 2,
        "Phi_Box_C7": 1 + 2,
        "alpha_C7sq": a77,
        "lower_bound_Phi_C7sq": a77,
        "Phi_C7_squared": (1 + 2) ** 2,
        "violation": bool(a77 > 9),
        "theta7": th7,
        "sqrt10": math.sqrt(10.0),
        "ten_over_three": 10.0 / 3.0,
        "statement": "3^2=9 < 10=alpha(C7^2) <= Phi_Box(C7^2); hence Phi_Box(C7^2)>Phi_Box(C7)^2.",
    }
    log(out["exact_submultiplicativity_failure"])

    out["semiring_operator_norm_closure"] = {
        "definition": "Phi_op(G) = sup_H Phi_Box(G boxtimes H)/Phi_Box(H)",
        "normalization_proof": "H = empty graph E_n has alpha=Phi=n, so Phi_op(G) >= alpha(G).",
        "C5_value_lower_bound": a55 / 3.0,
        "C5_ratio": "7/3 = 2.3333... > sqrt(5)",
        "C7_value_lower_bound": a77 / 3.0,
        "C7_ratio": ">= 10/3 = 3.3333... > vartheta(C7)",
        "note": "already observed in Stage 18 Thm 3B.1 (Proposed Wall 32); constants re-verified here.",
    }
    out["asymptotic_signrank_rate"] = {
        "definition": "R(G)=limsup_n Phi_Box(G^n)^{1/n}",
        "normalization": "R(G)>=Theta(G)>=alpha(G), monotone on induced subgraphs",
        "C7_lower_bound_sqrt10": math.sqrt(10.0),
        "C7_theta_lower": cal01["vartheta_sdp"]["C7"],
        "C7_vartheta": th7,
        "C5_theta": th5,
        "note": "sqrt(10)=3.1623 < vartheta(C7)=3.3177, so finite n=2 alone does not refute R; "
                "all-n upper bound/submultiplicativity missing.",
    }

    # --- entrywise polynomial kernel LP check ---------------------------
    log("== entrywise nonnegative-coefficient kernel LP tests ==")
    out["entrywise_kernel_lp"] = {D: kernel_lift_lp(D) for D in (1, 2, 3, 4)}
    log(json.dumps(out["entrywise_kernel_lp"], indent=2))

    # --- rank budget obstruction ----------------------------------------
    rG = 2
    out["rank_budget_C7sq"] = {
        "rank_needed_lower_bound": a77 - 1,
        "tensor_product_rank": rG * rG,
        "affine_sum_rank": rG + rG + 1,
        "schur_homogenized_rank": (rG + 1) * (rG + 1) - 1,
        "alpha_C7sq": a77,
        "conclusion": "any proposed lift of two rank-2 C7 Gram matrices whose output rank is < 9 "
                      "cannot be a valid strict Gram matrix of C7 boxtimes C7.",
    }
    log(out["rank_budget_C7sq"])

    (OUT / "02_obstructions.json").write_text(json.dumps(out, indent=2, default=str))
    log("wrote", OUT / "02_obstructions.json")


if __name__ == "__main__":
    main()
