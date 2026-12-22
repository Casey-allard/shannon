#!/usr/bin/env python3
"""Phase 95 w1: exact high-precision Decimal metrics for the F2 mixed records.

Decimal trie stats are computed freshly for the factor kernels and for the
cosets used by the mixture (n21 t=0,t*; n12 t=0,t12).  Composite B metrics
(n24=n21+n3, n27=n18+n9, n30new=n9 mixed with n21) and all candidate metrics
use exact Decimal coset-mixture formulas.  Direct Decimal trie stats are also
computed for the explicit n24 candidate D as an independent gold check.
"""
from __future__ import annotations

import json
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

import lib95 as M
import lib94_copy as L
import mixlib as X

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
PREC = 110


def D(s):
    return Decimal(s)


def ds(dct, keys=('R_phi', 'R2', 'R_J', 'R_full', 'Ea', 'target', 'Z', 'C_full')):
    return {k: str(dct[k]) for k in keys}


def combine_add(parts):
    """Exact additive metrics for a block product of the given Decimal parts."""
    out = {}
    for k in ('R_phi', 'R2', 'R_J', 'R_full', 'Ea', 'target'):
        out[k] = sum((p[k] for p in parts), Decimal(0))
    out['Z'] = Decimal(1)
    out['C_full'] = Decimal(1)
    for p in parts:
        out['Z'] *= p['Z']
        out['C_full'] *= p['C_full']
    out['EC_levels'] = []
    for p in parts:
        out['EC_levels'] += list(p['EC_levels'])
    out['D_size'] = int(np.prod([p['D_size'] for p in parts]))
    out['n'] = sum(p['n'] for p in parts)
    out['r'] = sum(p['r'] for p in parts)
    return out


def dec_mix(A0, At, Bdec, p0, pp, pm, nA):
    """Exact Decimal metrics for y=B first, x=A last, t_y in {0, +-tA}."""
    pmix = pp + pm
    out = {}
    out['R_phi'] = Bdec['R_phi'] + p0 * A0['R_phi'] + pmix * At['R_phi']
    out['R2'] = Bdec['R2'] + p0 * A0['R2'] + pmix * At['R2']
    Ea = Bdec['Ea'] + p0 * A0['Ea'] + pmix * At['Ea']
    out['Ea'] = Ea
    ln1u = L.dec_consts(PREC)[1]
    target = Ea * ln1u
    out['target'] = target
    Cfull = p0 * p0 * A0['C_full'] + (pp * pp + pm * pm) * At['C_full']
    out['C_full'] = Cfull
    out['R_full'] = -Cfull.ln() - target
    RJ = Bdec['R_J'] + (p0 * A0['target'] + pmix * At['target']) * 0
    rj_extra = Decimal(0)
    for lev in range(nA):
        ec = p0 * A0['EC_levels'][lev] + pmix * At['EC_levels'][lev]
        rj_extra += -ec.ln()
    out['R_J'] = Bdec['R_J'] + rj_extra - (p0 * A0['target'] + pmix * At['target'])
    out['Z'] = Bdec['Z'] * A0['Z']
    out['EC_levels'] = list(Bdec['EC_levels']) + [
        p0 * A0['EC_levels'][lev] + pmix * At['EC_levels'][lev] for lev in range(nA)]
    return out


def group_weights(col, wt, Z_B=None):
    """Exact Decimal group probabilities for y_j = 0,+1,-1 from weight counts."""
    u1 = L.dec_consts(PREC)[0]
    getcontext().prec = PREC + 12
    groups = {}
    for sign in (0, 1, -1):
        mask = (col == sign)
        h = {}
        for w in wt[mask].tolist():
            h[w] = h.get(w, 0) + 1
        s = sum((Decimal(c) * (u1 ** w) for w, c in h.items()), Decimal(0))
        groups[sign] = s
    Z = groups[0] + groups[1] + groups[-1]
    if Z_B is not None:
        # consistency check with Decimal trie Z
        pass
    return groups[0] / Z, groups[1] / Z, groups[-1] / Z, Z, groups


def main():
    t0 = time.time()
    getcontext().prec = PREC + 12
    # ---- fresh Decimal stats for factor records
    facts = {}
    for name in ('n3', 'n9', 'n12', 'n15', 'n18', 'n21'):
        f = M.build_factor_D(name)
        tb = time.time()
        st = L.decimal_stats_D(f['D'], f['wt'], n=f['n'], prec=PREC)
        st['n'] = f['n']; st['r'] = f['r']; st['D_size'] = len(f['D'])
        st['seconds'] = round(time.time() - tb, 2)
        facts[name] = st
        print('dec factor', name, 'sec', st['seconds'], 'Rphi', str(st['R_phi'])[:55], flush=True)

    # ---- Decimal cosets of A
    cosets = {}
    # n12
    T = L.ternary(12)
    Tm = L.ternary_mod(12).astype(np.int32)
    S = (Tm @ M.K12_NP.T.astype(np.int32)) % 7
    cc = L.encode_mod7(S)
    wtT = (T != 0).sum(axis=1).astype(np.int16)
    tA = M.K12_NP  # unused
    code12 = int(L.encode_mod7(X.TSTAR['n12'][None, :])[0])
    for lab, k in (('0', 0), ('t', code12)):
        idx = np.flatnonzero(cc == k)
        tb = time.time()
        st = L.decimal_stats_D(T[idx], wtT[idx], n=12, prec=PREC)
        st['size'] = int(len(idx)); st['sec'] = round(time.time() - tb, 2)
        cosets[f'n12_{lab}'] = st
        print('dec coset n12', lab, 'size', len(idx), 'sec', st['sec'],
              'Rphi', str(st['R_phi'])[:55], flush=True)
    # n21
    E = L.N21CosetEngine()
    for lab, vec in (('0', 0), ('t', X.TSTAR['n21'])):
        rows, wt = E.coset(vec)
        tb = time.time()
        st = L.decimal_stats_D(rows, wt, n=21, prec=PREC)
        st['size'] = int(len(rows)); st['sec'] = round(time.time() - tb, 2)
        cosets[f'n21_{lab}'] = st
        print('dec coset n21', lab, 'size', len(rows), 'sec', st['sec'],
              'Rphi', str(st['R_phi'])[:55], flush=True)

    # consistency: factor zero cosets vs coset list
    checks = {}
    for name in ('n12', 'n21'):
        z0 = facts[name]['Z']; zc = cosets[f'{name}_0']['Z']
        checks[f'{name}_Z_zero'] = str(z0)
        checks[f'{name}_Z_coset_eq'] = bool(z0 == zc)
        checks[f'{name}_Rphi_coset_eq'] = bool(facts[name]['R_phi'] == cosets[f'{name}_0']['R_phi'])
        print(name, 'Z coset eq', checks[f'{name}_Z_coset_eq'],
              'Rphi eq', checks[f'{name}_Rphi_coset_eq'], flush=True)

    # ---- Decimal component stats for B blocks
    Bdec = {k: facts[k] for k in ('n3', 'n9', 'n12', 'n15', 'n18', 'n21')}
    Bdec['n24'] = combine_add([facts['n21'], facts['n3']])
    Bdec['n27'] = combine_add([facts['n18'], facts['n9']])
    # n30new: A=n21, B=n9, j=5
    f9 = M.build_factor_D('n9')
    p0, pp, pm, Z9, _ = group_weights(f9['D'][:, 5], f9['wt'])
    Bdec['n30new'] = dec_mix(cosets['n21_0'], cosets['n21_t'], facts['n9'], p0, pp, pm, 21)
    Bdec['n30new']['D_size'] = 355543
    Bdec['n30new']['n'] = 30
    Bdec['n30new']['r'] = 10
    print('R30new Decimal', str(Bdec['n30new']['R_phi'])[:90], flush=True)

    # ---- candidate Decimal mixtures
    fB = {name: M.build_factor_D(name) for name in
          ('n3', 'n6', 'n9', 'n12', 'n15', 'n18', 'n21', 'n24', 'n27', 'n30new')}
    cands = []
    A12_0, A12_t = cosets['n12_0'], cosets['n12_t']
    A21_0, A21_t = cosets['n21_0'], cosets['n21_t']
    for cand in X.CANDIDATES:
        Aname, Bname, j, nout = cand['Aname'], cand['Bname'], cand['j'], cand['nout']
        A0, At = (A12_0, A12_t) if Aname == 'n12' else (A21_0, A21_t)
        nA = 12 if Aname == 'n12' else 21
        col = fB[Bname]['D'][:, j]
        p0, pp, pm, Zg, _ = group_weights(col, fB[Bname]['wt'])
        md = dec_mix(A0, At, Bdec[Bname], p0, pp, pm, nA)
        # current record Decimal
        cur = {
            'n24': facts['n21']['R_phi'] + facts['n3']['R_phi'],
            'n33': facts['n21']['R_phi'] + facts['n12']['R_phi'],
            'n36': facts['n21']['R_phi'] + facts['n15']['R_phi'],
            'n39': facts['n21']['R_phi'] + facts['n18']['R_phi'],
            'n42': 2 * facts['n21']['R_phi'],
            'n45': 2 * facts['n21']['R_phi'] + facts['n3']['R_phi'],
            'n48': Bdec['n30new']['R_phi'] + facts['n18']['R_phi'],
            'n51': Bdec['n30new']['R_phi'] + facts['n21']['R_phi'],
            'n30': Bdec['n30new']['R_phi'],
        }[f'n{nout}']
        rec = dict(tag=cand['tag'], Aname=Aname, Bname=Bname, j=j, nout=nout,
                   p_groups=dict(p0=str(p0), pp=str(pp), pm=str(pm)),
                   metrics={k: str(md[k]) for k in
                            ('R_phi', 'R2', 'R_J', 'R_full', 'Ea', 'target', 'C_full', 'Z')},
                   Rphi_float=float(md['R_phi']),
                   current_Rphi_dec=str(cur),
                   delta_dec=str(cur - md['R_phi']),
                   delta_float=float(cur - md['R_phi']),
                   improves_current=bool(md['R_phi'] < cur))
        cands.append(rec)
        print('dec', cand['tag'], 'Rphi', str(md['R_phi'])[:60],
              'delta', str(cur - md['R_phi'])[:24], 'improves', rec['improves_current'], flush=True)

    # ---- gold check: direct Decimal trie on explicit n24 candidate D
    c24 = [c for c in cands if c['tag'] == 'n24_A21_B3_j0'][0]
    U24 = X.build_U('n21', 'n3', {n: fB[n] for n in ('n3',)}, 0)
    # build explicit D using B component and cosets
    A = {name: X.add_full_A_tables(X.load_A(name)) for name in ('n12', 'n21')}
    B = {'n3': dict(D=fB['n3']['D'], wt=fB['n3']['wt'])}
    D24, wt24 = X.build_explicit_D(A['n21'], B['n3'], U24)
    tb = time.time()
    gold = L.decimal_stats_D(D24, wt24, n=24, prec=PREC)
    gold_sec = round(time.time() - tb, 2)
    gold_rec = dict(D_size=int(len(D24)), seconds=gold_sec,
                    R_phi=str(gold['R_phi']), R2=str(gold['R2']),
                    R_J=str(gold['R_J']), R_full=str(gold['R_full']),
                    Ea=str(gold['Ea']), target=str(gold['target']),
                    Z=str(gold['Z']), C_full=str(gold['C_full']))
    print('gold n24 direct Decimal sec', gold_sec, 'Rphi', gold_rec['R_phi'][:60], flush=True)
    # compare gold to mixture
    diffs = {k: str(gold[k] - Decimal(c24['metrics'][k])) for k in
             ('R_phi', 'R2', 'R_J', 'R_full', 'Ea', 'target', 'C_full', 'Z')}
    print('gold-mixture diffs:', {k: v[:20] for k, v in diffs.items()}, flush=True)

    out = dict(prec=PREC, checks=checks,
               factor_tokens={k: dict(R_phi=str(facts[k]['R_phi']), R2=str(facts[k]['R2']),
                                      R_J=str(facts[k]['R_J']), R_full=str(facts[k]['R_full']),
                                      Ea=str(facts[k]['Ea']), target=str(facts[k]['target']),
                                      Z=str(facts[k]['Z']), C_full=str(facts[k]['C_full']),
                                      D_size=int(facts[k]['D_size']), n=int(facts[k]['n']))
                              for k in facts},
               coset_tokens={k: dict(R_phi=str(v['R_phi']), R2=str(v['R2']),
                                     R_J=str(v['R_J']), R_full=str(v['R_full']),
                                     Ea=str(v['Ea']), target=str(v['target']),
                                     Z=str(v['Z']), C_full=str(v['C_full']),
                                     size=int(v['size']))
                             for k, v in cosets.items()},
               Bdec_Rphi={k: str(v['R_phi']) for k, v in Bdec.items()},
               candidates=cands, gold_n24=gold_rec, gold_n24_diffs=diffs,
               elapsed_sec=round(time.time() - t0, 2))
    (OUT / "06_decimal_candidates.json").write_text(json.dumps(out, indent=1))
    print('elapsed', out['elapsed_sec'], flush=True)


if __name__ == "__main__":
    main()
