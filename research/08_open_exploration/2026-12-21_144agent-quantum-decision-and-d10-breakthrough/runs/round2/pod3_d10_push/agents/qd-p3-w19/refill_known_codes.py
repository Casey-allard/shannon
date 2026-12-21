#!/usr/bin/env python3
"""Test whether translates of known d5 independent codes fit inside allowed(c)
for any large coset c (fibre size 341/348/359) of the canonical-PS d10 M=134753
witness.  A fit with |K|>|J_c| would replace the fibre and improve the d10
witness.

Codes tested:
  * I    = canonical Polak-Schrijver d5 code (367 points, 8 private pairs)
  * X    = canonical auxiliary X5 (367 points, a different translate/shift code)
  * seed = campaign d5 M367 seed (7 private pairs)
  * B    = I minus its 8 private-pair centres (359 points)
Exact FFT cross-correlation on the group Z7^5: zero entries of
forb ⋆ K give shifts t with (K+t)∩forbidden=∅; every hit is then re-verified
with exact integer bit checks.

Outputs: refill_known_codes.json
"""
import json
import time
from collections import Counter

import numpy as np

import an_lib as A

N = A.N


def bool_arr(ids):
    a = np.zeros(N, dtype=bool)
    a[np.fromiter(ids, dtype=np.int64)] = True
    return a


def int_to_bool(mask_int):
    b = np.unpackbits(np.frombuffer(mask_int.to_bytes((N + 7) // 8, "little"), dtype=np.uint8),
                      bitorder="little")[:N]
    return b.astype(bool)


def load_codes():
    with open("input_canonical_d5_base_data.json") as f:
        base = json.load(f)
    with open("input_d5_M367_seed.txt") as f:
        seed = [tuple(map(int, line.split())) for line in f if line.strip()]
    raw = {
        "I": base["canonical_PS_I5"], "X": base["X5"], "B": base["B5"],
        "seed": seed,
    }
    codes = {}
    for name, pts in raw.items():
        ids = sorted(A.enc(tuple(int(x) for x in p)) for p in pts)
        assert len(ids) == len(set(ids))
        codes[name] = ids
    return codes


def verify_shift_inside(K_ids, t_idx, allowed_int):
    """Exact check: (K+t) subset allowed_int, where t_idx = enc(t)."""
    tc = np.array(A.dec(t_idx), dtype=np.int64)
    # shift each K point by tc componentwise mod 7
    for k in K_ids:
        kc = np.array(A.dec(k), dtype=np.int64)
        sc = (kc + tc) % 7
        idx = int(sum(int(sc[j]) * A.POWL[j] for j in range(5)))
        if not ((allowed_int >> idx) & 1):
            return False
    return True


def main():
    t0 = time.time()
    doc, pts = A.load_witness_arrays("input_witness_d10_M134753_canonicalPS.json")
    an = A.build_anatomy(pts)
    fib = an["fib"]
    used = an["used"]
    al_int = an["allowed_int"]
    codes = load_codes()
    print("codes sizes", {k: len(v) for k, v in codes.items()})
    # precompute code FFTs: indicator array on group Z7^5
    Kfft = {}
    for name, ids in codes.items():
        arr = bool_arr(ids).reshape((7,) * 5).astype(np.float64)
        Kfft[name] = np.conj(np.fft.fftn(arr))
    large = sorted([c for c in used if len(fib[c]) >= 300])
    print("large cosets", len(large), "elapsed", round(time.time() - t0, 2))
    results = []
    improvements = []
    counts = Counter()
    for idx_c, c in enumerate(large):
        rec = {"coset_index": int(c), "coset": list(A.dec(c)), "fibre_size": len(fib[c]),
               "allowed_size": an["allowed_size"][c], "fits": {}}
        if an["allowed_size"][c] == N:
            # isolated size-367 coset: allowed(c) is the whole torus, so EVERY
            # translate (indeed every independent set in C7^5) fits.
            for name, ids in codes.items():
                rec["fits"][name] = {"code_size": len(ids), "n_valid_shifts": N,
                                     "valid_shifts_coords": "ALL (allowed(c)=Z7^5)"}
                counts[(len(fib[c]), name)] += N
            results.append(rec)
            continue
        forb_bool = int_to_bool(A.FULL ^ al_int[c])
        F = np.fft.fftn(forb_bool.reshape((7,) * 5).astype(np.float64))
        for name, ids in codes.items():
            corr = np.fft.ifftn(F * Kfft[name]).real
            cnt = np.rint(corr).astype(np.int64)
            zeros = np.flatnonzero(cnt.ravel() == 0)
            valid = []
            for z in zeros.tolist():
                if verify_shift_inside(ids, z, al_int[c]):
                    valid.append(z)
            rec["fits"][name] = {"code_size": len(ids), "n_valid_shifts": len(valid),
                                 "valid_shifts_coords": [list(A.dec(z)) for z in valid[:20]]}
            counts[(len(fib[c]), name)] += len(valid)
            if len(ids) > len(fib[c]) and valid:
                improvements.append({"coset_index": int(c), "coset": list(A.dec(c)),
                                     "old_size": len(fib[c]), "new_size": len(ids),
                                     "code": name,
                                     "shift": list(A.dec(valid[0]))})
        results.append(rec)
        if (idx_c + 1) % 100 == 0:
            print("processed", idx_c + 1, "elapsed", round(time.time() - t0, 1), flush=True)
    print("fit-count summary (fibre_size, code) -> total valid shifts:", dict(sorted(counts.items())))
    print("improvements found:", len(improvements))
    for imp in improvements[:20]:
        print("  ", imp)
    out = {
        "witness": "input_witness_d10_M134753_canonicalPS.json",
        "codes": {k: len(v) for k, v in codes.items()},
        "n_large_cosets": len(large),
        "fit_counts": {f"{k[0]}:{k[1]}": v for k, v in sorted(counts.items())},
        "improvements_found": improvements,
        "results": results,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    with open("refill_known_codes.json", "w") as f:
        json.dump(out, f, indent=1)
    print("wrote refill_known_codes.json elapsed", out["elapsed_sec"])


if __name__ == "__main__":
    main()
