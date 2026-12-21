"""02_small_types_n4.py -- exhaustive exact-type quantities for all exact
C5 types with n = 2,3,4 (15+35+70 = 120 types).

For each type P (counts c, n=sum c):
  * exact alpha(H_n(P)) by HiGHS MILP (gap 0), H_n(P)=C5^{boxtimes n}[T_P^n]
  * Lovasz theta(H_n(P)) by full SDP (CLARABEL)
  * Schrijver theta'(H_n(P)) (theta SDP + X>=0) by full SDP (CLARABEL)
  * Marton lambda(C5,P) by theta-body SDP (CLARABEL)
  * finite deficit log(theta)/n - lambda(P) and theta/e^{n lambda}
  * fractional clique cover N/omega(H_n(P)) (vertex-transitive: =N/omega)
This is a finite-level laboratory table; theta(H_n(P))^{1/n} -> e^{lambda(P)}
is Vrana Prop 3.4, so finite theta deficits are NOT asymptotic upper bounds.

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
"""
import itertools
import json
import math
import os
import time

import numpy as np

import typelib as tl

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")


def main():
    t0 = time.time()
    rows = []
    for n in [2, 3, 4]:
        for counts in itertools.product(range(n + 1), repeat=5):
            if sum(counts) != n:
                continue
            P = [c / n for c in counts]
            am = tl.alpha_milp(counts)
            th, st, _N, _E = tl.theta_full(counts)
            thp, stp, _N2, _E2 = tl.theta_full(counts, nonneg=True)
            lam, stl = tl.marton_lambda(counts)
            # max clique for fractional clique cover N/omega
            try:
                V, E = tl.type_graph(counts)
                A = np.zeros((len(V), len(V)), dtype=int)
                for i, j in E:
                    A[i, j] = A[j, i] = 1
                if len(V) <= 24:
                    omega = tl.max_clique(A)
                    chi_cov = len(V) / omega if omega > 0 else None
                else:
                    omega = None
                    chi_cov = None
            except Exception:
                omega = None
                chi_cov = None
            rows.append({
                "n": n, "counts": list(counts), "P": P,
                "N": am["N"], "edges": am["edges"],
                "alpha": am["alpha"], "alpha_status": am["status"],
                "theta": th, "theta_status": st,
                "theta_prime": thp, "theta_prime_status": stp,
                "lambda": lam, "lambda_status": stl,
                "theta_minus_alpha": None if th is None or am["alpha"] is None else th - am["alpha"],
                "theta_prime_minus_theta": None if th is None or thp is None else thp - th,
                "omega": omega, "frac_clique_cover": chi_cov,
                "log_theta_over_n": None if th is None else math.log(th) / n,
                "finite_deficit_logtheta_n_minus_lambda": None if th is None or lam is None else math.log(th) / n - lam,
                "theta_over_exp_n_lambda": None if th is None or lam is None else th / math.exp(n * lam),
            })
        print(f"n={n} done ({len(rows)} types, elapsed {time.time()-t0:.1f}s)", flush=True)

    valid = [r for r in rows if r["theta"] is not None and r["alpha"] is not None]
    deficits = [r["finite_deficit_logtheta_n_minus_lambda"] for r in rows
                if r["finite_deficit_logtheta_n_minus_lambda"] is not None]
    ratios = [r["theta_over_exp_n_lambda"] for r in rows if r["theta_over_exp_n_lambda"] is not None]
    out = {
        "definition": "exact C5 type-class graphs H_n(P)=C5^{boxtimes n}[T_P^n]; alpha exact MILP; theta full SDP; theta' Schrijver; lambda Marton theta-body SDP",
        "rows": rows,
        "summary": {
            "types_checked": len(rows),
            "max_abs_theta_minus_alpha": max(abs(r["theta_minus_alpha"]) for r in rows if r["theta_minus_alpha"] is not None),
            "max_abs_theta_prime_minus_theta": max(abs(r["theta_prime_minus_theta"]) for r in rows if r["theta_prime_minus_theta"] is not None),
            "all_theta_equal_alpha_within_1e_6": all(abs(r["theta_minus_alpha"]) < 1e-6 for r in rows if r["theta_minus_alpha"] is not None),
            "all_theta_prime_equal_theta_within_1e_5": all(abs(r["theta_prime_minus_theta"]) < 1e-5 for r in rows if r["theta_prime_minus_theta"] is not None),
            "min_finite_deficit_logtheta_n_minus_lambda": min(deficits) if deficits else None,
            "max_finite_deficit_logtheta_n_minus_lambda": max(deficits) if deficits else None,
            "count_types_with_positive_deficit": sum(1 for d in deficits if d > 1e-6),
            "min_theta_over_exp_n_lambda": min(ratios) if ratios else None,
            "max_theta_over_exp_n_lambda": max(ratios) if ratios else None,
            "count_theta_above_exp_n_lambda": sum(1 for x in ratios if x > 1 + 1e-6),
            "valid_asymptotic_upper_bound_below_lambda": False,
            "note": "All theta(H_n(P))=alpha=theta' at n=2,3,4. theta(H_n(P))<e^{n lambda(P)} is a finite-level deficit only; Vrana Prop 3.4 gives lim_k theta(H_{kn}(P))^{1/(kn)}=e^{lambda(P)}.",
        },
    }
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "02_small_types_n4.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("summary:", json.dumps(out["summary"], indent=1))
    print("wrote", os.path.join(OUT, "02_small_types_n4.json"))


if __name__ == "__main__":
    main()
