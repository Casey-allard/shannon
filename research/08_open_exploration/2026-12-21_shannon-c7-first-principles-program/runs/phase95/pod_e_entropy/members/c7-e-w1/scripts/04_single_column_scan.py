#!/usr/bin/env python3
"""Phase 95 w1: verify hitting of factor records; scan single-column F2 mixes.

Discovers and quantifies new composite records by mixing:
  A = n21 (nonminimal coset t* = (0,0,3,0,0,6,0), gain delta21)
  A = n12 (nonminimal coset t12 = (0,0,0,5), gain delta12)
into every available factor block B (first block = y, A cosets last = x).
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

import lib95 as M
import lib94_copy as L

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"

CURRENT = {
    3: 0.152490662953650,
    6: 0.29684740434135826,
    9: 0.41896528721671098,
    12: 0.55908828028961521,
    15: 0.68748495605098632,
    18: 0.82014870366002817,
    21: 0.94689781016811920848,
    24: 1.0993884731217695325,
    27: 1.23911399087673914426,
    30: 1.36563321956745005411,
    33: 1.5059860904577344141,
    36: 1.6343827662191206,
    39: 1.7670465138281628,
    42: 1.8937956203362614,
    45: 2.0462862832899127,
    48: 2.18578192322747821997,
    51: 2.31253102973556926260,
    54: 2.4528839006258536,
    57: 2.58128057638722473636,
    60: 2.71394432399626658283,
    63: 2.8406934305043576,
}

TASKS = [
    ("n21", [("n3", "n24"), ("n6", "n27"), ("n9", "n30"), ("n12", "n33"),
             ("n15", "n36"), ("n18", "n39"), ("n21", "n42"), ("n24", "n45"),
             ("n27", "n48"), ("n30new", "n51")]),
    ("n12", [("n3", "n15"), ("n9", "n21"), ("n12", "n24"), ("n15", "n27"),
             ("n18", "n30"), ("n21", "n33")]),
]


def main():
    t0 = time.time()
    report = dict(factor_checks={}, single_column=[], best_by_length={})
    # hitting of all factor kernels
    for name, K in [("n3", M.K3_NP), ("n6", M.K6_NP), ("n9", M.K9_NP),
                    ("n12", M.K12_NP), ("n15", M.K15_NP), ("n18", M.K18_NP),
                    ("n21", L.K21_NP)]:
        h = L.hitting_report(K)
        r = L.rank_mod7(K)
        report['factor_checks'][name] = dict(rank=int(r), hitting=h,
                                             shape=list(K.shape))
        print("factor", name, "rank", r, "hit bad", h['bad_nonzero'], flush=True)

    # factor D tables and stats
    B = {}
    for name in ("n3", "n6", "n9", "n12", "n15", "n18", "n21", "n24", "n27"):
        f = M.build_factor_D(name)
        st = L.stats_D(f['D'], f['wt'], n=f['n'])
        f['R_phi'] = float(st['R_phi'])
        f['stats'] = st
        f['coord'] = M.coord_stats(f['D'], f['wt'])['coord']
        B[name] = f
        print("B", name, "size", len(f['D']), "Rphi", f['R_phi'],
              "best pnz", max(c['pnz'] for c in f['coord']), flush=True)
    f = M.build_factor_D('n30new')
    st = L.stats_D(f['D'], f['wt'], n=30)
    f['R_phi'] = float(st['R_phi'])
    f['stats'] = st
    f['coord'] = M.coord_stats(f['D'], f['wt'])['coord']
    B['n30new'] = f
    print("B n30new size", len(f['D']), "Rphi", f['R_phi'],
          "best pnz", max(c['pnz'] for c in f['coord']),
          "argbest", max(range(30), key=lambda j: f['coord'][j]['pnz']), flush=True)

    # load A tables
    A = {}
    for name in ("n12", "n21"):
        R = np.load(OUT / f"spectrum_n{name[1:]}_Rphi.npy")
        A[name] = dict(R=R, r=int(np.log(len(R)) / np.log(7)))
    tstar = {'n12': np.array([0, 0, 0, 5], dtype=np.int64),
             'n21': np.array([0, 0, 3, 0, 0, 6, 0], dtype=np.int64)}
    delta = {12: float(A['n12']['R'][0] - A['n12']['R'][M.L.encode_mod7(tstar['n12'][None, :])[0]]),
             21: float(A['n21']['R'][0] - A['n21']['R'][M.L.encode_mod7(tstar['n21'][None, :])[0]])}
    report['delta'] = delta
    print("delta12", delta[12], "delta21", delta[21], flush=True)
    # coset sizes for A at 0 and t*
    coset_sizes = {}
    for name in ("n12", "n21"):
        r = A[name]['r']
        vec = tstar[name]
        code = int(M.L.encode_mod7(vec[None, :])[0])
        if name == "n12":
            T = L.ternary(12)
            Tm = L.ternary_mod(12).astype(np.int32)
            S = (Tm @ M.K12_NP.T.astype(np.int32)) % 7
            cc = L.encode_mod7(S)
            sizes = dict(zero=int((cc == 0).sum()), tstar=int((cc == code).sum()))
        else:
            sizes = dict(zero=7721, tstar=7517)
        coset_sizes[name] = sizes
    report['coset_sizes'] = coset_sizes

    for Aname, pairs in TASKS:
        rA = A[Aname]['r']
        tA = tstar[Aname]
        for Bname, nout in pairs:
            nout_int = int(nout[1:]) if nout.startswith('n') else int(nout)
            fb = B[Bname]
            nB = fb['n']
            D_b, wt_b = fb['D'], fb['wt']
            best = None
            rows = []
            for j in range(nB):
                U = np.zeros((rA, nB), dtype=np.int64)
                U[:, j] = (-tA) % 7
                Rval, tc, tgt, p = M.eval_mix_formula(
                    U, D_b, wt_b, A[Aname]['R'], fb['R_phi'], rA)
                gain = fb['R_phi'] + float(A[Aname]['R'][0]) - Rval
                rows.append(dict(B=Bname, A=Aname, j=j, R=Rval, gain=gain))
                if best is None or Rval < best['R']:
                    best = dict(rows[-1])
            best['B'] = Bname
            best['A'] = Aname
            best['n_out'] = nout_int
            best['baseline'] = fb['R_phi'] + float(A[Aname]['R'][0])
            best['current_record'] = CURRENT[nout_int]
            best['improves_current'] = bool(best['R'] < CURRENT[nout_int] - 1e-12)
            best['gap_to_current'] = best['R'] - CURRENT[nout_int]
            j = best['j']
            c = fb['coord'][j]
            sz = coset_sizes[Aname]
            best['D_size_estimate'] = int(c['n0'] * sz['zero'] + (c['np'] + c['nm']) * sz['tstar'])
            best['pnz'] = c['pnz']
            best['all_columns_R'] = [r['R'] for r in rows]
            report['single_column'].append(best)
            print(f"A={Aname} B={Bname} n={nout}: best j={j} R={best['R']:.15f} "
                  f"gain={best['gain']:.9f} baseline={best['baseline']:.12f} "
                  f"current={best['current_record']:.12f} improves={best['improves_current']} "
                  f"gap={best['gap_to_current']:+.3e} D={best['D_size_estimate']}", flush=True)

    # best candidates per output length
    for rec in report['single_column']:
        n = rec['n_out']
        cur = report['best_by_length'].get(str(n))
        if rec['improves_current'] and (cur is None or rec['R'] < cur['R']):
            report['best_by_length'][str(n)] = rec
    report['elapsed_sec'] = round(time.time() - t0, 2)
    (OUT / "04_single_column_scan.json").write_text(json.dumps(report, indent=1))
    print("elapsed", report['elapsed_sec'])


if __name__ == "__main__":
    main()
