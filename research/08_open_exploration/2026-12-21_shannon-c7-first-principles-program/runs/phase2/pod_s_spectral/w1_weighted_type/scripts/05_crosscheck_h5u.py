"""05_crosscheck_h5u.py -- full (non-orbital) SDP cross-check of theta and
theta' on H_5(U), complementing the S_5-orbital sparse SDP values.

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
"""
import json
import os
import time

import typelib as tl

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")


def main():
    out = {"counts": [1, 1, 1, 1, 1], "full_SDP_SCS": {}}
    for nonneg in [False, True]:
        t = time.time()
        val, st, N, E = tl.theta_full((1, 1, 1, 1, 1), nonneg=nonneg, solver="SCS")
        out["full_SDP_SCS"]["theta_prime" if nonneg else "theta"] = {
            "value": val, "status": st, "N": N, "edges": E,
            "seconds": round(time.time() - t, 2),
        }
        print(nonneg, val, st, flush=True)
    out["orbital_reference"] = {"theta": 29.999999977037632,
                                "theta_prime": 29.00181170690559}
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "05_crosscheck_h5u.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("wrote", os.path.join(OUT, "05_crosscheck_h5u.json"))


if __name__ == "__main__":
    main()
