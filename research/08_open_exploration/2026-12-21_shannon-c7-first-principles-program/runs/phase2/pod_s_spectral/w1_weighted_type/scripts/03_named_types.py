"""03_named_types.py -- named small-denominator C5 types n=5 (uniform) and
n=6 (2,1,1,1,1): lambda, finite type-class theta (S_n orbital SDP, SCS),
Schrijver theta' (orbital SDP + x>=0), exact alpha (HiGHS MILP).

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
"""
import json
import math
import os
import time

import typelib as tl

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")


def main():
    cases = [(1, 1, 1, 1, 1), (2, 1, 1, 1, 1)]
    out = {"rows": []}
    for counts in cases:
        n = sum(counts)
        row = {"counts": list(counts), "n": n, "P": [c / n for c in counts]}
        lam, stl = tl.marton_lambda(counts, "CLARABEL")
        lam_s, stls = tl.marton_lambda(counts, "SCS")
        row["lambda_CLARABEL"] = lam
        row["lambda_SCS"] = lam_s
        row["lambda_status"] = stl
        row["exp_lambda"] = None if lam is None else math.exp(lam)
        row["exp_n_lambda"] = None if lam is None else math.exp(n * lam)
        t = time.time()
        th, sth, nb, N = tl.theta_orbital_sparse(counts, solver="SCS", eps=1e-5, nonneg=False, max_iters=30000)
        row["theta"] = th
        row["theta_status"] = sth
        row["theta_orbitals"] = nb
        row["theta_N"] = N
        row["theta_seconds"] = round(time.time() - t, 2)
        t = time.time()
        thp, sthp, nb2, N2 = tl.theta_orbital_sparse(counts, solver="SCS", eps=1e-5, nonneg=True, max_iters=30000)
        row["theta_prime"] = thp
        row["theta_prime_status"] = sthp
        row["theta_prime_seconds"] = round(time.time() - t, 2)
        t = time.time()
        am = tl.alpha_milp(counts, time_limit=180)
        row["alpha"] = am
        row["alpha_seconds"] = round(time.time() - t, 2)
        if th is not None:
            row["theta_root"] = th ** (1.0 / n)
            row["theta_over_exp_n_lambda"] = th / math.exp(n * lam) if lam is not None else None
            row["finite_deficit_logroot_minus_lambda"] = math.log(th) / n - lam if lam is not None else None
        if thp is not None:
            row["theta_prime_root"] = thp ** (1.0 / n)
        out["rows"].append(row)
        print(json.dumps(row, indent=1), flush=True)
    out["note"] = ("Finite-level theta/theta' values are numerical SCS (orbital SDP); "
                   "alpha exact by HiGHS MILP (status 0). Finite theta < e^{n lambda} "
                   "is not an asymptotic upper bound: Vrana Prop 3.4 gives "
                   "lim_k theta(H_{kn}(P))^{1/(kn)}=e^{lambda(P)}.")
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "03_named_types.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("wrote", os.path.join(OUT, "03_named_types.json"))


if __name__ == "__main__":
    main()
