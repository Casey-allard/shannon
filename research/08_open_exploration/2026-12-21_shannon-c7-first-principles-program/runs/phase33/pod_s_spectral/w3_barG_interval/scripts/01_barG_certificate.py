#!/usr/bin/env python3
"""Phase 33: independent rational-interval certificate for support-conditioned barG at n9 baseline.
All arithmetic endpoints are Fractions; exp/log certified by Taylor enclosures in interval_lib."""
import itertools, json, math, os, sys, time
from fractions import Fraction as F
import numpy as np
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, 'scripts'))
from interval_lib import IV, ilog, iexp, ln2_iv
OUT = os.path.join(HERE, 'outputs'); os.makedirs(OUT, exist_ok=True)
P = 7
K = np.array([[4, 5, 0, 2, 5, 1, 1, 0, 0],
              [5, 3, 4, 5, 5, 6, 6, 1, 1],
              [0, 0, 0, 0, 0, 0, 1, 2, 3]], dtype=np.int64)

# ---------- polynomial helpers (integer coeff lists, increasing degree) ----------
def padd(a, b):
    n = max(len(a), len(b)); r = [F(0)] * n
    for i, x in enumerate(a): r[i] += x
    for i, x in enumerate(b): r[i] += x
    return r
def pmon(a):
    r = [F(0)] * (a + 1); r[a] = F(1); return r
def poly_eval(poly, u):
    # Horner interval
    r = IV(0)
    for c in reversed(poly): r = r * u + IV(c)
    return r

def main():
    t0 = time.time()
    # u1 root of u^3-2u^2-u+1=0; monotone decreasing on [0,1]
    def f(u): return u**3 - 2*u**2 - u + 1
    # coarse rigorous bracket width 1e-8 (root ~0.5549581320873712)
    lo = F(55495, 10**5); hi = F(55496, 10**5)
    assert f(lo) > 0 and f(hi) < 0
    u = IV(lo, hi)
    out = {'u1_interval': {'lo': str(lo), 'hi': str(hi), 'width': float(hi - lo),
                           'lo_dec': f'{float(lo):.18g}', 'hi_dec': f'{float(hi):.18g}'},
           'poly_min_u1': 'u^3-2u^2-u+1=0 root in (0,1), decreasing'}
    # D9 cap Kperp enumeration
    D9 = np.array(list(itertools.product((0, 1, 6), repeat=9)), dtype=np.int16)
    mask = np.all((D9 @ K.T) % P == 0, axis=1)
    ds = D9[mask]; a_d = np.sum(ds != 0, axis=1)
    assert len(ds) == 39
    out['D_size'] = int(len(ds)); out['Kperp_size'] = 7 ** 6
    # weight polynomials
    Zpoly = [F(0)] * 10
    for d, a in zip(ds, a_d): Zpoly[int(a)] += 1
    Z = poly_eval(Zpoly, u)
    # count polynomials by weight
    out['weight_counts'] = {str(a): int(np.sum(a_d == a)) for a in sorted(set(a_d.tolist()))}
    # prefix groups per level
    levels = []
    for lev in range(9):
        groups = {}
        for idx, d in enumerate(ds):
            key = tuple(int(x) for x in d[:lev])
            groups.setdefault(key, []).append(idx)
        recs = []
        atom_cache = {}
        counts = {}
        for key, ids in groups.items():
            Wp = [F(0)] * 10
            sub = {}
            for idx in ids:
                aa = int(a_d[idx]); Wp[aa] += 1
                sym = int(ds[idx, lev]); sp = sub.setdefault(sym, [F(0)] * 10); sp[aa] += 1
            s = len(sub)
            akey = tuple(sorted((sym, tuple(sp)) for sym, sp in sub.items()))
            if akey in atom_cache:
                Wiv, Civ, Yiv = atom_cache[akey]
            else:
                Ap = [F(0)] * 20
                for sp in sub.values():
                    for i, ci in enumerate(sp):
                        if ci == 0: continue
                        for j, cj in enumerate(sp):
                            if cj: Ap[i+j] += ci * cj
                Wiv = poly_eval(Wp, u); Aiv = poly_eval(Ap, u)
                Civ = Aiv / (Wiv * Wiv)
                Yiv = -ilog(Civ)
                atom_cache[akey] = (Wiv, Civ, Yiv)
            ck = (s, akey)
            if ck in counts:
                counts[ck][0] += 1
            else:
                counts[ck] = [1, s, Wiv, Civ, Yiv]
        recs = [{'s': v[1], 'Wiv': v[2], 'Civ': v[3], 'Yiv': v[4], 'mult': v[0]} for v in counts.values()]
        levels.append(recs)
    # moments / classes / barG
    level_out = []
    sum_barG = IV(0); sum_g = IV(0); sumneglogEC = IV(0)
    for lev in range(9):
        recs = levels[lev]
        mu = IV(0); EC = IV(0)
        for r in recs:
            p = (r['Wiv'] * IV(F(r['mult']))) / Z
            mu = mu + p * r['Yiv']; EC = EC + p * r['Civ']
        gl = mu + ilog(EC)
        sum_g = sum_g + gl
        sumneglogEC = sumneglogEC + (-ilog(EC))
        class_out = {}
        termsum = IV(0)
        for s in (1, 2, 3):
            cls = [r for r in recs if r['s'] == s]
            if not cls:
                class_out[str(s)] = {'mass': 0.0, 'empty': True}
                continue
            Wc = IV(0)
            for r in cls: Wc = Wc + r['Wiv'] * IV(F(r['mult']))
            a_s = Wc / Z
            mus = IV(0)
            for r in cls: mus = mus + r['Wiv'] * IV(F(r['mult'])) * r['Yiv']
            mus = mus / Wc
            ey2 = IV(0)
            for r in cls: ey2 = ey2 + r['Wiv'] * IV(F(r['mult'])) * (r['Yiv'] ** 2)
            ey2 = ey2 / Wc
            v = ey2 - mus * mus
            if v.lo < 0:
                v = IV(F(0), v.hi)  # true variance >=0; clamp lower
            if s == 1:
                Gs = IV(0)
            else:
                Ls = ilog(IV(F(s)))
                d = Ls - mus
                if d.lo <= 0:
                    raise RuntimeError(f'nonpositive d level{lev+1} s{s}: {d}')
                num = (d ** 2) * iexp(v / d) + v * iexp(-d)
                den = (d ** 2) + v
                Gs = ilog(num / den)
            term = a_s * iexp(Gs - mus)
            termsum = termsum + term
            class_out[str(s)] = {'mass': a_s, 'mu': mus, 'var': v, 'G': Gs}
        barG = mu + ilog(termsum)
        sum_barG = sum_barG + barG
        rec = {'level': lev + 1, 'num_prefixes': len(recs), 'mu': mu, 'EC': EC, 'g': gl,
               'barG': barG, 'classes': class_out,
               'barG_le_g_upper_minus_lower': float(barG.hi - gl.lo)}
        level_out.append(rec)
    # target and RJ
    Ea_num = IV(0)
    for d, a in zip(ds, a_d):
        Ea_num = Ea_num + IV(F(int(a))) * (u ** int(a))
    Ea = Ea_num / Z
    lninv = -ilog(u)
    target = Ea * lninv
    RJ = sumneglogEC - target
    rbar = RJ + sum_barG
    cbar = rbar / IV(F(9))
    certified = rbar.lo > 0
    # serialization
    def ivrec(x): return {'lo_dec': f'{float(x.lo):.18g}', 'hi_dec': f'{float(x.hi):.18g}',
                          'width': float(x.hi - x.lo), 'lo_rational': str(x.lo), 'hi_rational': str(x.hi)}
    out['summary'] = {'sum_barG': ivrec(sum_barG), 'sum_g': ivrec(sum_g), 'EC_log_sum': ivrec(sumneglogEC),
                      'Ea': ivrec(Ea), 'ln_inv_u': ivrec(lninv), 'target': ivrec(target), 'RJ': ivrec(RJ),
                      'rbar': ivrec(rbar), 'cbar': ivrec(cbar),
                      'certified_positive_rbar': bool(certified),
                      'rbar_lower_decimal': f'{float(rbar.lo):.18g}', 'rbar_lower_fraction': str(rbar.lo),
                      'cbar_lower_decimal': f'{float(cbar.lo):.18g}', 'cbar_lower_fraction': str(cbar.lo)}
    out['levels'] = []
    for rec in level_out:
        rr = {'level': rec['level'], 'num_prefixes': rec['num_prefixes'], 'mu': ivrec(rec['mu']),
              'EC': ivrec(rec['EC']), 'g': ivrec(rec['g']), 'barG': ivrec(rec['barG']),
              'barG_le_g_upper_minus_lower': rec['barG_le_g_upper_minus_lower'],
              'classes': {k: ({'mass': ivrec(v['mass']), 'mu': ivrec(v['mu']), 'var': ivrec(v['var']), 'G': ivrec(v['G'])}
                              if not v.get('empty') else {'empty': True}) for k, v in rec['classes'].items()}}
        out['levels'].append(rr)
    out['seconds'] = round(time.time() - t0, 2)
    with open(os.path.join(OUT, '01_barG_certificate.json'), 'w') as fh:
        json.dump(out, fh, indent=2)
    print('seconds', out['seconds'])
    print('u width', float(u.hi - u.lo))
    for rr in out['levels']:
        print('level', rr['level'], 'mu', rr['mu']['lo_dec'], 'g', rr['g']['lo_dec'], rr['g']['hi_dec'],
              'barG', rr['barG']['lo_dec'], rr['barG']['hi_dec'], 'width', rr['barG']['width'])
        for s, v in rr['classes'].items():
            if not v.get('empty'):
                print('   s', s, 'mass', v['mass']['lo_dec'], v['mass']['hi_dec'], 'mu', v['mu']['lo_dec'], 'v', v['var']['lo_dec'], v['var']['hi_dec'], 'G', v['G']['lo_dec'])
    for k in ['sum_barG', 'sum_g', 'EC_log_sum', 'Ea', 'target', 'RJ', 'rbar', 'cbar']:
        print(k, out['summary'][k]['lo_dec'], out['summary'][k]['hi_dec'], 'width', out['summary'][k]['width'])
    print('CERTIFIED', out['summary']['certified_positive_rbar'], 'rbar lower', out['summary']['rbar_lower_decimal'], 'cbar', out['summary']['cbar_lower_decimal'])


if __name__ == '__main__':
    main()
