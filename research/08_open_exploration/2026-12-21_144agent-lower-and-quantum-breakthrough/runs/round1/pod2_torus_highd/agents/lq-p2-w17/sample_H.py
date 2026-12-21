#!/usr/bin/env python3
"""Sample valid subspace bases L (dim k) and record (|F|, Fourier support s, base info)."""
import sys, json, time, random
import numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import quot, analyze_H

rng = random.Random(4242)


def rand_vec(support_choices=(2, 2, 3, 3, 4), entries=(1, 2, 6, 5, 1, 2, 3, 1)):
    while True:
        s = rng.choice(support_choices)
        coords = rng.sample(range(10), s)
        v = [0] * 10
        for c in coords:
            v[c] = rng.choice(entries) % 7
        # normalize first nonzero to 1
        for c in range(10):
            if v[c]:
                inv = pow(v[c], -1, 7)
                v = [(x * inv) % 7 for x in v]
                break
        if any(x in (2, 5) for x in v):
            return v


def struct(basis, k):
    rows, pivots = quot.rref(basis)
    if len(rows) != k or not quot.h_avoids_cube(rows):
        return None
    F, nonpiv, _ = quot.image_F(rows, pivots)
    t = len(nonpiv)
    N = 7 ** t
    ind = np.zeros(N); ind[F] = 1.0
    ev = np.fft.fftn(ind.reshape((7,) * t)).real
    s = int((np.abs(ev) > 1e-6).sum())
    return {"|F|": len(F), "s": s, "base_deg": len(F) // (N // s),
            "rows": [[int(x) for x in r] for r in rows],
            "pivots": [int(x) for x in pivots], "nonpiv": [int(x) for x in nonpiv]}


def main():
    k = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    budget = float(sys.argv[2]) if len(sys.argv) > 2 else 30.0
    outfn = f"sample_H_k{k}.json"
    seen = {}
    t0 = time.time()
    tries = 0; valid = 0
    while time.time() - t0 < budget:
        tries += 1
        basis = [rand_vec() for _ in range(k)]
        st = struct(basis, k)
        if st is None:
            continue
        valid += 1
        key = (st["|F|"], st["s"], st["base_deg"])
        if key not in seen:
            seen[key] = {"|F|": st["|F|"], "s": st["s"], "base_deg": st["base_deg"],
                         "rows": st["rows"], "pivots": st["pivots"], "nonpiv": st["nonpiv"]}
            print(f"t={time.time()-t0:.1f} tries={tries} valid={valid} NEW {key}", flush=True)
    print("tries", tries, "valid", valid, "distinct", len(seen))
    with open(outfn, "w") as fh:
        json.dump(list(seen.values()), fh, indent=1)


if __name__ == "__main__":
    main()
