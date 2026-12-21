#!/usr/bin/env python3
"""Standalone CLI: certify a rational/integer block matrix as a d-representation
of C7 and enclose G_p(M)=sum sigma_i(M)^p/d with exact rational arithmetic.

Input JSON: {"d": 2, "M": [[int or "num/den" or [num,den], ...], ...]}
(or .npy integer array with --d D).  p list default 1/200,1/20,1/5,1/2.
Output: exact structure verification, rank, singular-value intervals and
certified comparison to theta(C7) (<theta or >=theta); never floats only.
"""
import sys, os, json, argparse
from fractions import Fraction as F
sys.set_int_max_str_digits(200000)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sharp_certifier as sc


def parse_rat(x):
    if isinstance(x, int):
        return F(x)
    if isinstance(x, str):
        return F(x)
    if isinstance(x, list) and len(x) == 2:
        return F(int(x[0]), int(x[1]))
    raise ValueError('bad rational ' + repr(x))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--json', default=None)
    ap.add_argument('--npy', default=None)
    ap.add_argument('--d', type=int, default=None)
    ap.add_argument('--p', default='1/200,1/20,1/5,1/2')
    ap.add_argument('--out', default=None)
    ap.add_argument('--bits', type=int, default=50)
    args = ap.parse_args()
    if args.json:
        with open(args.json) as f:
            data = json.load(f)
        d = int(data['d'])
        M = [[parse_rat(x) for x in row] for row in data['M']]
    else:
        import numpy as np
        A = np.load(args.npy)
        d = args.d
        M = [[F(int(x)) for x in row] for row in A.tolist()]
    ps = [F(x) for x in args.p.split(',')]
    res = {'d': d, 'shape': [len(M), len(M[0])], 'p_list': [str(p) for p in ps],
           'structure': {}, 'certificates': {}}
    ok, why = sc.verify_structure(M, d)
    res['structure'] = {'valid_d_representation': ok, 'reason': why}
    if not ok:
        print(json.dumps(res, indent=2))
        if args.out:
            json.dump(res, open(args.out, 'w'), indent=2)
        return 1
    for p in ps:
        r = sc.gp_interval(M, d, p, bits=args.bits, theta_bits=args.bits)
        def conv(v):
            if isinstance(v, F): return str(v)
            if isinstance(v, list): return [conv(x) for x in v]
            if isinstance(v, tuple): return [conv(x) for x in v]
            if isinstance(v, dict): return {k: conv(vv) for k, vv in v.items()}
            return v
        res['certificates'][str(p)] = conv(r)
        print('p', p, 'G_p in [', r['G_p_lower_float'], ',', r['G_p_upper_float'], ']',
              'above_theta', r['certified_above_or_equal_theta'],
              'below_theta', r['certified_below_theta'], flush=True)
    if args.out:
        with open(args.out, 'w') as f:
            json.dump(res, f, indent=2)
        print('wrote', args.out)
    return 0


if __name__ == '__main__':
    sys.exit(main())
