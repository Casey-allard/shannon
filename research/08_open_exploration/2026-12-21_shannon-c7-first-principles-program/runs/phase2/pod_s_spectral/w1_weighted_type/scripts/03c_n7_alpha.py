"""03c_n7_alpha.py -- time-limited exact MILP for alpha of the two n=7 type
classes (2,2,1,1,1) and (3,1,1,1,1).  Records status, best lower bound and
MILP dual upper bound; exact only if status=0 (gap 0).

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
"""
import json
import os
import time

import typelib as tl

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")


def main():
    out = {"rows": []}
    for counts in [(2, 2, 1, 1, 1), (3, 1, 1, 1, 1)]:
        t = time.time()
        am = tl.alpha_milp(counts, time_limit=90)
        am["seconds"] = round(time.time() - t, 2)
        am["counts"] = list(counts)
        out["rows"].append(am)
        print(am, flush=True)
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "03c_n7_alpha.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("wrote", os.path.join(OUT, "03c_n7_alpha.json"))


if __name__ == "__main__":
    main()
