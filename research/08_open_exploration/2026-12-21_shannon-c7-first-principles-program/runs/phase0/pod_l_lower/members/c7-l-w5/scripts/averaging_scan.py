#!/usr/bin/env python3
"""Phase-averaged conflict bound for cyclic floor roundings (power-7 slopes).

For x_i(v) = floor((a_i v + h_i)/N) mod 7, i=0..d-1, v in Z/N, slopes
a_i = 7^{i+1}, and phases h uniform in Z_N^d, the expected number of
conflicting unordered pairs among all N labels is
    E(d,N) = sum_{t=1}^{N-1} (N-t) prod_i p_i(t),
where, writing a_i t = k N + s (0 <= s < N),
    p_i(t) = ((N-s) 1_{k mod 7 in {0,1,6}} + s 1_{(k+1) mod 7 in {0,1,6}}) / N.
By averaging there exist phases with at most E conflicts; deleting one
endpoint per conflicting pair gives a code of size at least N-E inside the
rounding image, so rate >= (N-E)^{1/d}.  Products of k such codes give
rate at least (N-E)^{k/(dk)} = (N-E)^{1/d}.
"""
import json
import os

import numpy as np


def expected_conflicts(N, d, slopes=None):
    if slopes is None:
        slopes = [7 ** (i + 1) for i in range(d)]
    t = np.arange(1, N, dtype=np.int64)
    P = np.ones(N - 1, dtype=np.float64)
    Nf = float(N)
    for a in slopes:
        at = a * t
        k = (at // N) % 7
        s = at % N
        c0 = ((k == 0) | (k == 1) | (k == 6)).astype(np.float64)
        kp = (k + 1) % 7
        c1 = ((kp == 0) | (kp == 1) | (kp == 6)).astype(np.float64)
        P *= ((N - s) * c0 + s * c1) / Nf
        if not np.any(P):
            break
    return float(np.sum((N - t) * P))


def main():
    outdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "outputs")
    os.makedirs(outdir, exist_ok=True)
    report = {"theta_C7": 3.3176672073940954, "rows": []}
    for d, Nmax, step in [(3, 60, 1), (4, 160, 1), (5, 460, 1),
                          (6, 1400, 1), (7, 4500, 2), (8, 12000, 5)]:
        best = (0.0, None, None)
        for N in range(2, Nmax + 1, step):
            E = expected_conflicts(N, d)
            val = N - E
            if val > best[0]:
                best = (val, N, E)
        rate = max(best[0], 0.0) ** (1.0 / d)
        row = {"d": d, "Nmax": Nmax, "step": step,
               "best_N_minus_E": best[0], "best_N": best[1],
               "E_at_best": best[2], "rate": rate}
        report["rows"].append(row)
        print(f"d={d}: best N-E={best[0]:.4f} at N={best[1]} "
              f"(E={best[2]:.4f}) rate={rate:.9f}", flush=True)
        # details at N=382,d=5 and theta^d
        if d == 5:
            E382 = expected_conflicts(382, d)
            report["N382_d5"] = {"E": E382, "N_minus_E": 382 - E382,
                                 "rate": (382 - E382) ** (1.0 / d)}
            print("  N=382: E=", E382, "N-E=", 382 - E382,
                  "rate=", (382 - E382) ** (1.0 / d))
    # exact rates of the explicit appendix-A code and record
    report["explicit_rates"] = {
        "362^(1/5)": 362 ** 0.2,
        "367^(1/5)": 367 ** 0.2,
        "theta(C7)": 3.3176672073940954,
        "certified_lower": 3.2588407547461085,
    }
    with open(os.path.join(outdir, "averaging_scan.json"), "w") as f:
        json.dump(report, f, indent=2)
    print("wrote averaging_scan.json")
    print("explicit rates:", report["explicit_rates"])


if __name__ == "__main__":
    main()
