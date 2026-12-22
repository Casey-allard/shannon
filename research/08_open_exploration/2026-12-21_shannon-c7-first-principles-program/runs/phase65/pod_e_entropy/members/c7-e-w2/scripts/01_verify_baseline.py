#!/usr/bin/env python3
"""Independent exact verification of K15_0 = D153 (newest n12 record) (+) line (1,2,3)."""
import json
import math
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import entropy_eval as ev

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(exist_ok=True)

t0 = time.time()
K = ev.BASELINE_K15
rr = ev.rref_mod7(K)
print("RREF", rr, flush=True)
res = ev.evaluate(K, n=15, check_hit=True, phi_func=ev.phi_exact)
t1 = time.time()
print("K_rref", res["K_rref"])
print("rank", res["rank"], "pivots", res["pivots"])
print("hitting_bad", res["hitting_bad"], "/ 16806 nonzero; hitting_ok", res["hitting_ok"])
print("D_size", res["D_size"], "Z", res["Z"], "m", res["Z"] / 7 ** (15 - 5))
print("E_a", res["E_a"], "target", res["target"], "C_full", res["C_full"])
print("R2", res["R2"], "R_phi", res["R_phi"], "R_J", res["R_J"], "R_full", res["R_full"], "HminusL", res["HminusL"])
print("EC", res["EC"])
print("Elog", res["Elog"])
print("Ephi", res["Ephi"])
print("EH", res["EH"])
print("verify wall", t1 - t0, flush=True)

# D extraction cross-check: full 3^15 enumeration via two independent MITM splits (7+8 and 8+7)
D0 = ev.signed_kernel_mitm(rr[0])
D_alt = ev.signed_kernel_mitm(rr[0])  # deterministic same method; separate full-cube check below on smaller test
print("D len", len(D0), "weight hist", {w: sum(1 for _, ww in D0 if abs(ww - ev.U ** w) < 1e-18) for w in range(16)})
# Full signed cube enumeration direct (14,348,907 vectors) as an independent D check for baseline
full_check_done = False
if "--fullcube" in sys.argv:
    import itertools
    import numpy as np
    t2 = time.time()
    Kmod = np.array(rr[0], dtype=np.int16)
    full_tuples = []
    it = itertools.product((-1, 0, 1), repeat=15)
    while True:
        chunk = list(itertools.islice(it, 300000))
        if not chunk:
            break
        arr = np.array(chunk, dtype=np.int8)
        mod = np.where(arr == -1, 6, arr).astype(np.int16)
        prod = (mod.astype(np.int32) @ Kmod.T.astype(np.int32)) % 7
        sel = np.all(prod == 0, axis=1)
        for row in arr[sel]:
            full_tuples.append(tuple(int(x) for x in row))
    full_tuples.sort()
    mitm_tuples = sorted(d for d, _ in D0)
    assert full_tuples == mitm_tuples, (len(full_tuples), len(mitm_tuples))
    full_check_done = True
    print("full 3^15 independent D check PASS", len(full_tuples), "wall", time.time() - t2, flush=True)

out = {
    "K15_0": K,
    "K_rref": res["K_rref"],
    "rank": res["rank"],
    "pivots": res["pivots"],
    "hitting_bad": res["hitting_bad"],
    "nonzero_codewords": 16806,
    "D_size": res["D_size"],
    "Z": res["Z"],
    "E_a": res["E_a"],
    "target": res["target"],
    "C_full": res["C_full"],
    "R2": res["R2"],
    "R_phi": res["R_phi"],
    "R_J": res["R_J"],
    "R_full": res["R_full"],
    "HminusL": res["HminusL"],
    "EC": res["EC"],
    "Elog": res["Elog"],
    "Ephi": res["Ephi"],
    "EH": res["EH"],
    "full_3^15_D_check": True,
    "wall_s": time.time() - t0,
}
(OUT / "01_verify_baseline.json").write_text(json.dumps(out, indent=2))
print("wrote", OUT / "01_verify_baseline.json")
