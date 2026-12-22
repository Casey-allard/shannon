#!/usr/bin/env python3
"""Phase 95 w1: propagation of the new F2-mixed records to composite lengths.

Uses exact additive Decimal R_phi (block products) from 06_decimal_candidates.json
plus authoritative factor tokens.  Reports new best values / deltas for the
brief thresholds n48,n51,n54,n57,n60 and related composites n63,n66,n69.
"""
from __future__ import annotations

import json
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
getcontext().prec = 160


def D(x):
    return Decimal(x)


def main():
    dec = json.loads((OUT / "06_decimal_candidates.json").read_text())
    cand = {c['tag']: c for c in dec['candidates']}
    fac = dec['factor_tokens']
    r3 = D(fac['n3']['R_phi'])
    r9 = D(fac['n9']['R_phi'])
    r12 = D(fac['n12']['R_phi'])
    r15 = D(fac['n15']['R_phi'])
    r18 = D(fac['n18']['R_phi'])
    r21 = D(fac['n21']['R_phi'])
    r30 = D(dec['Bdec_Rphi']['n30new'])

    # new records (best per nout)
    newrec = {}
    for c in dec['candidates']:
        if not c['improves_current']:
            continue
        n = c['nout']
        if n not in newrec or D(c['metrics']['R_phi']) < D(newrec[n]['metrics']['R_phi']):
            newrec[n] = c
    tokens = {n: D(c['metrics']['R_phi']) for n, c in newrec.items()}
    tokens[30] = r30
    old = {24: r21 + r3, 33: r21 + r12, 36: r21 + r15, 39: r21 + r18,
           42: 2 * r21, 45: 2 * r21 + r3,
           48: r30 + r18, 51: r30 + r21,
           57: 2 * r21 + r15, 60: 2 * r21 + r18, 63: 3 * r21,
           54: 2 * r21 + r12, 66: 3 * r21 + r3}
    # old n48/n51 as pre-Phase94 references too
    old48_pre94 = r21 + r18 + r9
    old51_pre94 = r21 + r30  # same as current improved baseline? n30 current is already Phase94
    out = dict(new_records={}, propagation={}, thresholds={})
    for n, c in sorted(newrec.items()):
        delta = old[n] - tokens[n]
        out['new_records'][str(n)] = dict(
            tag=c['tag'], Rphi=str(tokens[n]), Rphi_float=c['Rphi_float'],
            old_Rphi=str(old[n]), delta=str(delta), delta_float=float(delta))
        print(f"NEW n{n} {c['tag']}: Rphi={str(tokens[n])[:70]} delta={str(delta)[:24]}", flush=True)

    # propagation candidates: additive combinations of new records with old factors
    base_factors = {3: r3, 9: r9, 12: r12, 15: r15, 18: r18, 21: r21, 6: None}
    # compute specific new composites (all additive block products)
    old27 = r18 + r9
    vals = {}
    vals[54] = min(tokens[33] + r21, tokens[24] + r30, tokens[45] + r9)
    vals[57] = min(tokens[36] + r21, tokens[24] + tokens[33], r15 + tokens[42])
    vals[60] = min(tokens[39] + r21, tokens[24] + tokens[36], tokens[42] + r18)
    vals[63] = min(tokens[42] + r21, tokens[45] + r18, tokens[39] + tokens[24], tokens[33] + r30)
    vals[66] = min(tokens[45] + r21, tokens[33] + tokens[33], tokens[42] + tokens[24],
                   tokens[48] + r18, tokens[51] + r15)
    vals[69] = min(tokens[48] + r21, tokens[33] + tokens[36], tokens[24] + tokens[45],
                   tokens[51] + r18, tokens[42] + old27)
    oldvals = {54: old[54], 57: old[57], 60: old[60], 63: old[63], 66: old[66],
               69: old[48] + r21}
    # note n69 old baseline = old n48 + r21 = r21+r27+r21; current pre-phase used r30+r18+r21
    oldvals[69] = old[48] + r21
    for n in (54, 57, 60, 63, 66, 69):
        v = vals[n]
        d = oldvals[n] - v
        out['propagation'][str(n)] = dict(Rphi=str(v), Rphi_float=float(v),
                                          old=str(oldvals[n]), delta=str(d), delta_float=float(d))
        print(f"PROP n{n}: new={str(v)[:70]} delta={str(d)[:24]}", flush=True)

    # periodic families: n33_new + k*21 (k>=0), n36_new + k*21, n39_new + k*21,
    # n42_new + k*21, n48_new + k*21, n51_new + k*21
    fam = {}
    for base in (24, 33, 36, 39, 42, 45, 48, 51):
        vals_k = {}
        for k in range(0, 4):
            n = base + 21 * k
            v = tokens[base] + k * r21
            # old counterpart: pre-phase record + k*21
            oldbase = old[base]
            if base == 48 and k == 0:
                oldbase = r30 + r18 + 21 * 0
            vals_k[str(n)] = dict(Rphi=str(v), delta_vs_old=str((oldbase + k * r21) - v))
        fam[str(base)] = vals_k
    out['periodic_families'] = fam
    out['notes'] = [
        "All values are exact additive Decimal R_phi for block products of the new F2-mixed codes with factor records.",
        "n48 current baseline used is Phase94 n30new+n18 = 2.18578192322747821997...; pre-Phase94 n48 = n21+n27 = 2.186011801044858...",
        "n51 current baseline used is Phase94 n30new+n21 = 2.31253102973556926260...; pre-Phase94 n51 = n30_old+n21 = 2.312760907552949...",
        "n54 = n33_new + n21 (equivalently 2*n21 + F2-mixed n12 into one n21 factor).",
        "n57 = n36_new + n21 = n15 + n42_new (best single-column mix into one n21 factor of n21^2+n15).",
        "n60 = n39_new + n21 (best single-column mix into one n21 factor of n21^2+n18).",
    ]
    (OUT / "07_propagation.json").write_text(json.dumps(out, indent=1))
    print("saved", OUT / "07_propagation.json")


if __name__ == "__main__":
    main()
