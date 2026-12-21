"""05_calibration.py -- calibration of the pinned theta/Haemers functional
F_pin(G,P) = min(F_theta(G,P), F_{H_f^F2}(G,P)) and of the weighted-C5 data.

Checks collected here:
  * C5 uniform: lambda(U)=log sqrt5 (exact), F_pin(C5,U)=log sqrt5,
    f_pin(C5)=max_P e^{F_pin(C5,P)} = sqrt5.
  * G27 positive control: alpha(G27) (MILP), theta(G27)=9, theta'(G27)=9,
    Haemers minrank rank(I-A)=7 < 9 (so H_f^F2<=7; the fractional-Haemers
    spectral point is <=7, passing the calibration).
  * Schrijver theta' = theta on C5, C5bar, C7, C7bar, G27 (finite lab data).
  * W32.3 complement-sacrifice window table (c=sqrt5, G1-tight pinch).
    Crucially: F_pin <= F_theta pointwise, hence f_pin(G)<=theta(G) for every G;
    therefore f_pin(C7bar)<=theta(C7bar)=7/theta(C7).  If f_pin were a spectral
    point then f_pin(C7)*f_pin(C7bar)>=7 (W32.3), so f_pin(C7)<theta(C7) is
    impossible.  This is recorded as an exact obstruction.
  * finite-level weighted alpha 367,134753,49475407 versus theta_w^m and the
    C23 threshold.
  * finite-level uniform C5 alpha vs theta^m (calibration sanity).

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
"""
import json
import math
import os
import sys
import warnings

import numpy as np
import cvxpy as cp
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
sys.path.insert(0, os.path.join(ROOT, "scripts"))

THETA_C5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_C7BAR = 7.0 / VARTHETA_C7
C23 = 3.2588407547461085


def build_cycle(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def theta_sdp(A, nonneg=False, solver="CLARABEL"):
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i, j] == 0)
    if nonneg:
        cons.append(X >= 0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        p = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        p.solve(solver=solver, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    return float(p.value), p.status


def alpha_milp(A):
    n = A.shape[0]
    E = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    M = lil_matrix((len(E), n))
    for r, (i, j) in enumerate(E):
        M[r, i] = 1
        M[r, j] = 1
    cons = LinearConstraint(M.tocsr(), -np.inf, np.ones(len(E))) if E else None
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=cons, options={"mip_rel_gap": 0.0})
    return {"alpha": int(round(-res.fun)), "status": int(res.status)}


def main():
    import calibration_suite as cs
    verts, A27 = cs.build_g27()
    A27 = np.array(A27, dtype=int)
    A5 = build_cycle(5)
    A7 = build_cycle(7)
    A7bar = 1 - A7 - np.eye(7, dtype=int)
    A5bar = 1 - A5 - np.eye(5, dtype=int)

    out = {"c5_uniform": {}, "g27": {}, "schrijver_theta_prime": {},
           "w32_window": {}, "finite_weighted": {}, "finite_uniform_c5": {},
           "obstructions": {}}

    # ---- C5 uniform ----
    lamU = 0.5 * math.log(5.0)
    out["c5_uniform"] = {
        "alpha_C5": 2,
        "theta_C5": THETA_C5,
        "lambda_C5_U_exact": lamU,
        "F_pin_C5_U_exact": lamU,
        "f_pin_C5_exact": THETA_C5,
        "reason": "F_pin=min(F_theta,F_Hf)<=F_theta<=lambda, max_P lambda=log sqrt5; at U F_theta=log sqrt5 and F_Hf>=C(C5,U)=log sqrt5, so min=log sqrt5.",
        "alpha_C5_powers": {"m=1": 2, "m=2": 5, "m=3": 10},
        "theta_C5_powers": {"m=1": THETA_C5, "m=2": 5.0, "m=3": THETA_C5 ** 3},
    }

    # ---- G27 ----
    th27, st27 = theta_sdp(A27)
    thp27, stp27 = theta_sdp(A27, nonneg=True)
    alpha27 = alpha_milp(A27)
    rank_I_minus_A = int(np.linalg.matrix_rank(np.eye(27) - A27.astype(float)))
    out["g27"] = {
        "alpha_milp": alpha27,
        "theta": th27, "theta_status": st27,
        "theta_prime": thp27, "theta_prime_status": stp27,
        "haemers_rank_I_minus_A": rank_I_minus_A,
        "H_f_F2_upper_bound": 7.0,
        "H_f_record_calibration": 7.0,
        "vartheta_record": 9.0,
        "passes_le_7": bool(min(thp27, float(rank_I_minus_A)) <= 7.0 + 1e-6),
        "note": "Eigenvalues of G27: 10^1,1^20,(-5)^6, so rank(I-A)=7; I-A is a fitting matrix of rank 7 over Q/F2 (diagonal 1, zero on nonedges).",
    }

    # ---- Schrijver theta' on small symmetric graphs ----
    for name, A in [("C5", A5), ("C5bar", A5bar), ("C7", A7), ("C7bar", A7bar), ("G27", A27)]:
        th, st = theta_sdp(A, nonneg=False)
        thp, stp = theta_sdp(A, nonneg=True)
        out["schrijver_theta_prime"][name] = {
            "theta": th, "theta_prime": thp, "difference": th - thp,
        }
        print(f"theta' {name}: theta={th:.12f} theta'={thp:.12f} diff={th-thp:.2e}")

    # ---- W32.3 window ----
    xs = [C23, 3.26, 3.265544, 3.27, 3.28, 3.30, 3.31, VARTHETA_C7]
    rows = []
    for x in xs:
        ymin = 7.0 / x
        ymax = THETA_C5  # G1-tight c=sqrt5 and sqrt5 < 7/3
        rows.append({"x": x, "y_min": ymin, "y_max_G1_tight": ymax,
                     "window_nonempty": ymin < ymax,
                     "excess_above_theta_C7bar": ymin - THETA_C7BAR})
    out["w32_window"] = {
        "theta_C7": VARTHETA_C7, "theta_C7bar": THETA_C7BAR,
        "c_C5": THETA_C5, "rows": rows,
        "statement": "for a spectral point f<=? with x=f(C7)<theta(C7): y=f(C7bar) in (7/x, min(f(C5),7/3)]; if f(C5)=sqrt5 then y in (7/x, sqrt5].",
    }
    out["obstructions"]["w32_excludes_pointwise_below_theta"] = {
        "claim": "If f is a spectral point (or satisfies submultiplicativity + normalization enough for xy>=7) and f(G)<=theta(G) for all G, then f(C7)<theta(C7) is impossible.",
        "proof": "f(C7bar)<=theta(C7bar)=7/theta(C7). If f(C7)<theta(C7) then f(C7)f(C7bar)<7, contradicting f(C7)f(C7bar)>=f(K7)=7 (C7 x C7bar contains K7).",
        "consequence": "F_pin<=F_theta pointwise, so f_pin(G)<=theta(G) for every G. The pinned functional can never produce a strict Theta(C7) upper bound as a spectral point; it can only address the weighted-C5 fixed-type gap.",
        "consequence_2": "The S1/Bridge-A claim that a weighted-pentagon gap gives a spectral point in the W32.3 window needs a spectral point NOT dominated by theta (it must exceed theta on C7bar); the weighted-C5 refinement construction alone supplies no such point.",
    }

    # ---- finite weighted alpha ----
    with open(os.path.join(OUT, "03_exact_weighted_alpha.json")) as f:
        alpha_out = json.load(f)
    theta_w = 367.588557738870
    c23_5 = C23 ** 5
    rows = []
    for m in [1, 2, 3]:
        a = alpha_out["rates"][str(m)]["alpha_w"]
        rows.append({
            "m": m, "alpha_w": a,
            "theta_w_pow_m": theta_w ** m,
            "alpha_over_theta_pow_m": a / (theta_w ** m),
            "rate_per_block": a ** (1.0 / m),
            "rate_over_theta_w": a ** (1.0 / m) / theta_w,
            "rate_over_theta_w_at_C23_threshold": (c23_5 ** (1.0 / m)) / theta_w if False else None,
        })
    out["finite_weighted"] = {
        "q": [359, 19, 8, 8, 348], "|q|": 742, "theta_w": theta_w,
        "C23_fifth_power": c23_5,
        "needed_rate_share_over_theta_w": c23_5 / theta_w,
        "rows": rows,
        "candidate_pin_upper_bound_for_theta_w": theta_w,
        "candidate_note": "F_pin(P)<=lambda(P) gives log Theta_w(P*)<=log theta_w; a strict improvement needs F_Hf(C5,p*)<lambda(C5,p*) with enough margin (>= log(theta_w/367.54938)=1.066e-4 in the max rate).",
    }

    # ---- finite uniform C5 alpha ----
    # small exact alphas via MILP for C5, C5^2, C5^3 (125 vertices)
    def cycle_power_alpha(m):
        import itertools
        V = list(itertools.product(range(5), repeat=m))
        n = len(V)
        E = []
        for i in range(n):
            for j in range(i + 1, n):
                good = all(((V[i][t] - V[j][t]) % 5) in (0, 1, 4) for t in range(m))
                if good:
                    E.append((i, j))
        M = lil_matrix((len(E), n))
        for r, (i, j) in enumerate(E):
            M[r, i] = 1
            M[r, j] = 1
        cons = LinearConstraint(M.tocsr(), -np.inf, np.ones(len(E)))
        res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
                   constraints=cons, options={"mip_rel_gap": 0.0})
        return n, len(E), int(round(-res.fun)), int(res.status)

    fu = {}
    for m in [1, 2, 3]:
        n, edges, a, st = cycle_power_alpha(m)
        fu[f"m={m}"] = {"vertices": n, "edges": edges, "alpha": a, "status": st,
                        "theta_pow_m": THETA_C5 ** m,
                        "root": a ** (1.0 / m)}
    out["finite_uniform_c5"] = fu

    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "05_calibration.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("G27:", out["g27"])
    print("finite weighted rows:", json.dumps(rows, indent=1))
    print("finite uniform C5:", fu)
    print("wrote", os.path.join(OUT, "05_calibration.json"))


if __name__ == "__main__":
    main()
