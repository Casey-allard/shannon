#!/usr/bin/env python3
"""Exact identification of every fibre set of the canonical-PS d10 M=134753
witness against the canonical d5 Gao block sets, plus blocker-multiplicity
census (how many fibre points block each allowed point).  Output:
fibre_characterization.json
"""
import json
from collections import Counter, defaultdict

import numpy as np

import an_lib as A

N = A.N


def main():
    with open("input_canonical_d5_base_data.json") as f:
        base = json.load(f)
    named = {
        "I": base["canonical_PS_I5"], "X": base["X5"], "B": base["B5"],
        "R": base["R5_centers"], "PH": base["PH5"], "PV": base["PV5"],
        "X0": base["X05"], "XH": base["XH5"], "XV": base["XV5"],
    }
    sets = {k: set(A.enc(tuple(int(x) for x in p)) for p in v) for k, v in named.items()}
    # unions expected for the 341/348 cosets
    for a in ("X0",):
        for b in ("XH", "XV", "R", "PH", "PV"):
            sets[f"{a}U{b}"] = sets[a] | sets[b]
    _, pts = A.load_witness_arrays("input_witness_d10_M134753_canonicalPS.json")
    an = A.build_anatomy(pts)
    fib = an["fib"]
    used = an["used"]
    al_int = an["allowed_int"]
    al_size = an["allowed_size"]
    byset = defaultdict(list)
    for c in used:
        byset[tuple(sorted(fib[c]))].append(c)
    # match each unique fibre set to a named set (possibly a translation)
    out_sets = []
    for key, cs in sorted(byset.items(), key=lambda kv: (len(kv[0]), kv[0][:5])):
        F = set(int(x) for x in key)
        matches = []
        for name, S in sets.items():
            if len(S) != len(F):
                continue
            if S == F:
                matches.append({"name": name, "shift": [0, 0, 0, 0, 0]})
            else:
                s0 = next(iter(S))
                for f0 in (min(F),):
                    t = tuple((A.dec(f0)[j] - A.dec(s0)[j]) % 7 for j in range(5))
                    St = set(A.enc(tuple((A.dec(x)[j] + t[j]) % 7 for j in range(5))) for x in S)
                    if St == F:
                        matches.append({"name": name, "shift": list(t)})
                        break
        out_sets.append({"fibre_size": len(F), "n_cosets": len(cs),
                         "coset_indices": [int(c) for c in sorted(cs)],
                         "matches_translated_named_set": matches,
                         "example_coset": list(A.dec(sorted(cs)[0]))})
    print("unique fibre sets:", len(out_sets))
    for r in out_sets:
        print("size", r["fibre_size"], "n", r["n_cosets"], "matches", r["matches_translated_named_set"])
    # blocker multiplicity census per unique large fibre set inside one allowed set
    blocker = []
    for key, cs in sorted(byset.items(), key=lambda kv: len(kv[0])):
        k = len(key)
        if k < 300:
            continue
        c = sorted(cs)[0]
        al = al_int[c]
        arr = np.zeros(N, dtype=np.int32)
        arr[np.fromiter(key, dtype=np.int64)] = 1
        arr = arr.reshape((7,) * 5)
        out = arr.copy()
        for ax in range(5):
            out = out + np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax)
        cnt = out.ravel()
        al_ids = A.bits_to_indices(al)
        keep = np.ones(N, dtype=bool)
        keep[np.fromiter(key, dtype=np.int64)] = False
        m = np.zeros(N, dtype=bool)
        m[al_ids] = True
        m &= keep
        hist = Counter(cnt[m].tolist())
        allhist = Counter(cnt.tolist())
        blocker.append({
            "fibre_size": k, "n_cosets": len(cs),
            "allowed_size_of_example": int(al_size[c]),
            "blocker_multiplicity_hist_allowed_minus_fibre": {str(x): int(y) for x, y in sorted(hist.items())},
            "blocker_multiplicity_hist_all_torus": {str(x): int(y) for x, y in sorted(allhist.items())},
            "min_blocker_multiplicity_allowed_minus_fibre": int(min(hist)),
        })
    out = {
        "witness": "input_witness_d10_M134753_canonicalPS.json",
        "unique_fibre_sets": out_sets,
        "blocker_multiplicity_census": blocker,
        "note": "All fibres of a given size are a single fixed set (no coset-dependent translate).  Blockers are points q in the fibre confusable with v; an outside allowed point v is addable after removing R from the fibre iff blocker_set(v) is a subset of R.",
    }
    with open("fibre_characterization.json", "w") as f:
        json.dump(out, f, indent=1)
    print("wrote fibre_characterization.json")


if __name__ == "__main__":
    main()
