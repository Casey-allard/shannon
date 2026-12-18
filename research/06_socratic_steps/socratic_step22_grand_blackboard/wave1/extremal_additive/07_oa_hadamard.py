#!/usr/bin/env python3
"""I8 probe: OA-strength of exact optima + Hadamard-order arithmetic obstruction for q=7 OAs."""
import json, itertools, math
import numpy as np
import sp_common as C

OUT = C.SIT + '/07_oa_hadamard_result.json'
HAD = [668, 716, 892, 1132, 1244, 1388, 1436, 1676, 1772, 1916, 1948, 1964]

def oa_dev(wordlist, d):
    k = len(wordlist); out = {}
    for t in range(1, min(d, 3) + 1):
        worst = 0.0; chi = 0.0; exact = True; nt = 0; worst_tup = None
        for cols in itertools.combinations(range(d), t):
            cnt = {}
            for w in wordlist:
                key = tuple(w[c] for c in cols); cnt[key] = cnt.get(key, 0) + 1
            exp = k / 7**t
            for key in itertools.product(range(7), repeat=t):
                c = cnt.get(key, 0); nt += 1
                chi += (c - exp)**2 / exp
                if abs(c - exp) > worst: worst = abs(c - exp); worst_tup = key
                if c != exp: exact = False
        out['t%d' % t] = dict(n_cells=nt, exact_OA=bool(exact), max_abs_dev=round(worst,3),
                              chi2=round(chi,2), chi2_per_cell=round(chi/nt,3))
    return out

def main():
    out = {'OA_witnesses': {}, 'hadamard': {}}
    for d in [2,3,4,5]:
        W = C.load_words(d); k = len(W)
        rec = oa_dev(W, d); rec['k'] = k; rec['k_mod_7'] = k % 7; rec['k_mod_49'] = k % 49
        out['OA_witnesses'][str(d)] = rec
        print('OA', d, json.dumps(rec), flush=True)
    # Hadamard order arithmetic
    hd = []
    for N in HAD:
        hd.append(dict(N=N, N_mod_49=N % 49, div49=(N % 49 == 0), N_mod_7=N % 7,
                       rao_max_len=(N-1)//6))
    out['hadamard'] = hd
    print('HAD mod49:', [(r['N'], r['N_mod_49']) for r in hd])
    # general fact: OA(N,m,7,2) => 49|N ; q-ary OA from Hadamard (2-level) has q=2, not 7
    out['hadamard_note'] = 'OA(N,m,7,2) requires 49|N; none of the 12 new orders is divisible by 49'
    json.dump(out, open(OUT, 'w'), indent=1)

if __name__ == '__main__': main()
