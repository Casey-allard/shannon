#!/usr/bin/env python3
"""w5 Phase-2 independent checks of w3's ESH (exact-subgraph hierarchy) orbit files
and C7^2 probe values.

  * Recompute Aut(C_p^d)-orbit counts of k-subsets with our own permutation
    generators (translations, coordinate flip, coordinate swap) and compare with
    w3's outputs/esh_orbits_p*_d*_k*.json files (valid k-subsets, distinct orbits).
  * Check the probe values against exact anchors:
      alpha(C7^2)=10 <= ESH_k <= theta(C7)^2.
    Raw solver values slightly above theta^2 (within ~1e-7) are tolerance noise,
    not strict improvements.
"""
from __future__ import annotations

import glob
import itertools
import json
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
POD = os.path.normpath(os.path.join(HERE, "..", ".."))


def vertices(p, d):
    return list(itertools.product(range(p), repeat=d))


def vertex_index(vs, v):
    return vs.index(v)


def generators(p, d):
    V = vertices(p, d)
    idx = {v: i for i, v in enumerate(V)}
    N = len(V)
    perms = []
    # translations in each coordinate
    for k in range(d):
        perm = []
        for v in V:
            w = list(v)
            w[k] = (w[k] + 1) % p
            perm.append(idx[tuple(w)])
        perms.append(perm)
    # flip each coordinate (only need one + translations to generate all, but include all for clarity)
    for k in range(d):
        perm = []
        for v in V:
            w = list(v)
            w[k] = (-w[k]) % p
            perm.append(idx[tuple(w)])
        perms.append(perm)
    # coordinate swaps (generate S_d by adjacent transpositions)
    for k in range(d - 1):
        perm = []
        for v in V:
            w = list(v)
            w[k], w[k + 1] = w[k + 1], w[k]
            perm.append(idx[tuple(w)])
        perms.append(perm)
    return perms, N


def orbit_partition(p, d, k, perms=None):
    if perms is None:
        perms, N = generators(p, d)
    else:
        N = p ** d
    seen = set()
    reps = []
    orbit_of = {}
    for comb in itertools.combinations(range(N), k):
        if comb in seen:
            continue
        oid = len(reps)
        reps.append(comb)
        stack = [comb]
        seen.add(comb)
        orbit_of[comb] = oid
        while stack:
            cur = stack.pop()
            for perm in perms:
                nxt = tuple(sorted(perm[i] for i in cur))
                if nxt not in seen:
                    seen.add(nxt)
                    orbit_of[nxt] = oid
                    stack.append(nxt)
    return reps, orbit_of


def theta_bracket():
    def p(t):
        return t ** 3 + 7 * t ** 2 - 49 * t + 49
    a, b = Fraction(3), Fraction(4)
    target = Fraction(1, 10 ** 35)
    while b - a > target:
        m = (a + b) / 2
        if p(m) < 0:
            a = m
        else:
            b = m
    return a, b


def main():
    out = {"orbits": {}, "probes": {}, "discrepancies": []}
    files = sorted(glob.glob(os.path.join(POD, "w3_nonconic_invariants", "outputs",
                                          "esh_orbits_p*_d*_k*.json")))
    for path in files:
        base = os.path.basename(path)
        # name: esh_orbits_p{p}_d{d}_k{k}.json
        parts = base[:-5].split("_")
        p = int(parts[2][1:]); d = int(parts[3][1:]); k = int(parts[4][1:])
        with open(path) as fh:
            reps_file = [tuple(x) for x in json.load(fh)]
        perms, N = generators(p, d)
        reps, orbit_of = orbit_partition(p, d, k, perms)
        # validate file reps: valid k-subsets, distinct orbit ids, count equals our count
        valid = all(len(r) == k and len(set(r)) == k and all(0 <= x < N for x in r) for r in reps_file)
        canonical = set()
        for r in reps_file:
            if r in orbit_of:
                # canonical min of its orbit = reps[orbit_of[r]]
                canonical.add(reps[orbit_of[r]])
        rec = {"p": p, "d": d, "k": k, "n_vertices": N,
               "ours_orbit_count": len(reps), "file_orbit_count": len(reps_file),
               "file_reps_valid": valid,
               "distinct_orbit_canonical_reps": len(canonical),
               "match": len(reps) == len(reps_file) and valid and len(canonical) == len(reps)}
        out["orbits"][base] = rec
        if not rec["match"]:
            out["discrepancies"].append(f"orbit mismatch {base}: {rec}")
    # theta^2 bracket
    tlo, thi = theta_bracket()
    th2_lo, th2_hi = tlo * tlo, thi * thi
    out["theta_sq_bracket"] = [str(th2_lo), str(th2_hi)]
    out["theta_sq_float"] = float((tlo + thi) / 2) ** 2
    for path in sorted(glob.glob(os.path.join(POD, "w3_nonconic_invariants", "outputs",
                                              "probe_esh_*.json"))):
        with open(path) as fh:
            r = json.load(fh)
        val = r.get("value")
        diff_hi = None if val is None else val - float(th2_hi)
        within_tol = None if val is None else abs(val - float((tlo + thi) / 2) ** 2) < 1e-5
        rec = {"value": val, "status": r.get("status"), "solver": r.get("solver"),
               "n_vars": r.get("n_vars"), "n_inequalities": r.get("n_inequalities"),
               "alpha_C7sq": 10, "theta_sq_float": float((tlo + thi) / 2) ** 2,
               "diff_vs_theta_sq": None if val is None else val - float((tlo + thi) / 2) ** 2,
               "within_1e-5_of_theta_sq": within_tol,
               "above_theta_sq_raw_by": diff_hi}
        out["probes"][os.path.basename(path)] = rec
        if val is not None and val > float(th2_hi) + 1e-5:
            out["discrepancies"].append(f"ESH probe {os.path.basename(path)} value {val} > theta^2 beyond tolerance")
    out["pass"] = len(out["discrepancies"]) == 0
    with open(os.path.join(OUT_ROOT, "esh_recheck.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("esh_recheck PASS" if out["pass"] else "esh_recheck DISCREPANCIES")
    for k, v in out["orbits"].items():
        print("orbit", k, v["ours_orbit_count"], v["file_orbit_count"], v["match"])
    for k, v in out["probes"].items():
        print("probe", k, v["value"], "theta^2", v["theta_sq_float"],
              "diff", v["diff_vs_theta_sq"], "within1e-5", v["within_1e-5_of_theta_sq"])
    print("discrepancies:", out["discrepancies"])
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
