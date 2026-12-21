#!/usr/bin/env python3
"""Exact verification (in Q(2cos(2pi/7))) that the integer+even distance
distribution of a hypothetical M=401 d=5 code satisfies every linear
Delsarte/Fourier constraint and the maximality second-moment inequality.

This does NOT assert existence of a code; it proves that the distance-
distribution LP/MILP relaxation (integer, antipodal-even, maximality moment)
cannot improve on alpha(C7^5)<=401.
"""
from __future__ import annotations
import json, math, sys, importlib.util
from fractions import Fraction as Fr
from pathlib import Path
import z7exact as Z

HERE = Path(__file__).resolve().parent
R1 = Path(__file__).resolve().parents[4] / 'round1' / 'pod3_lower_bound' / 'agents' / 'qd-p3-w08'
spec = importlib.util.spec_from_file_location('r1dlp', str(R1 / 'delsarte_lp.py'))
r1dlp = importlib.util.module_from_spec(spec); spec.loader.exec_module(r1dlp)


def verify(Nvec, types, M):
    nt = len(types)
    tidx = {tuple(t): i for i, t in enumerate(types)}
    zero = tidx[(5, 0, 0, 0)]
    sizes = [r1dlp.orbit_size(t) for t in types]
    edges = [i for i, t in enumerate(types) if t[2] == 0 and t[3] == 0 and t[1] >= 1]
    # T exact
    types2, tidx2, T = r1dlp.build_T(5)
    assert [tuple(t) for t in types2] == [tuple(t) for t in types]
    checks = {}
    checks['sum_eq_M2'] = (sum(Nvec) == M * M)
    checks['zero_eq_M'] = (Nvec[zero] == M)
    checks['edges_zero'] = all(Nvec[i] == 0 for i in edges)
    checks['nonnegative'] = all(x >= 0 for x in Nvec)
    checks['bounds_N_le_M_orbit'] = all(Nvec[i] <= M * sizes[i] for i in range(nt))
    checks['nonzero_even'] = all(Nvec[i] % 2 == 0 for i in range(nt) if i != zero)
    # exact Fourier signs
    neg = []
    minval = None
    for s in range(nt):
        acc = (Fr(0), Fr(0), Fr(0))
        for t in range(nt):
            c = T[s][t]
            if c == (0, 0, 0) or Nvec[t] == 0:
                continue
            w = Fr(int(Nvec[t]), int(sizes[t]))
            acc = (acc[0] + w * int(c[0]), acc[1] + w * int(c[1]), acc[2] + w * int(c[2]))
        sg = Z.k_sign(acc)
        if sg < 0:
            neg.append([s, list(types[s])])
        val = Z.k_float(acc)
        if minval is None or val < minval:
            minval = val
    checks['all_fourier_nonnegative_exact'] = (len(neg) == 0)
    # maximality second moment: S2_out >= S1^2/N_out
    vals = {0: 3, 1: 2, 2: 1, 3: 0}
    U = 0
    for i, t in enumerate(types):
        if i == zero:
            continue
        O = 1
        for c, n in enumerate(t):
            O *= vals[c] ** n
        U += int(Nvec[i]) * O
    S1 = 242 * M
    S2 = 242 * M + U
    Nout = 7 ** 5 - M
    checks['maximality_second_moment'] = (S2 * Nout >= S1 * S1)
    return {"M": M, "checks": checks, "fourier_negative_count": len(neg),
            "n_nonzero_even": checks['nonzero_even'],
            "min_fourier_float": float(minval),
            "U_overlap_sum": int(U), "S1_out": S1, "S2_out": int(S2),
            "N_out": Nout, "cauchy_ratio": S2 * Nout / (S1 * S1)}


def main():
    with open(HERE / 'outputs' / 'integer_even_distance_distribution_M401.json') as f:
        D = json.load(f)
    types = [tuple(int(x) for x in t) for t in D['types']]
    rep = verify(D['Nvec'], types, 401)
    # also verify any M<=400 witnesses recorded by the parity MILP script
    extra = {}
    pfile = HERE / 'outputs' / 'alpha5_parity_MILP.json'
    if pfile.exists():
        P = json.loads(pfile.read_text())
        for Mstr, Nv in P.get('witness_Nvec', {}).items():
            try:
                extra[Mstr] = verify(Nv, types, int(Mstr))
            except Exception as e:
                extra[Mstr] = {"error": str(e)}
    out = {"M401_integer_even_distance_distribution": rep,
           "other_feasible_M_from_parity_MILP": extra}
    (HERE / 'outputs' / 'm401_certificate_verification.json').write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1)[:4000])


if __name__ == '__main__':
    main()
