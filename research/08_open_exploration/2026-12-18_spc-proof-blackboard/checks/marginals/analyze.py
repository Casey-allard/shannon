#!/usr/bin/env python3
"""Compute C1 quantities and split / marginal statistics for every point of a pool file.

Usage: analyze.py pool.json stats.json
Each record: m, C1, Theta, D, Vh, E, lam_min, support, tags, gains (3 splits), relative gains, MI_p, MI_q,
m(p_k), m(p_rest), split pieces C1_k / C1_rest / kappa, CC = 2 sum_{k<l} Cov_q(a_k, a_l), sum_k E_k^2, q_x, pattern law.
"""
import json
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mlib import W3_of, kkt, load_json, stats  # noqa: E402

src, dst = Path(sys.argv[1]), Path(sys.argv[2])
D = load_json(src)
s = D['s']
W = W3_of(s)


def work(rec):
    r = kkt(W, rec['support'])
    st = stats(r[0], s, W)
    assert tuple(rec['support']) == r[2] and abs(st['m'] - rec['m']) < 1e-14 and abs(st['C1'] - rec['C1']) < 1e-10
    sp = st.pop('splits')
    st['gain'] = [x['gain'] for x in sp]
    st['relgain'] = [x['relgain'] for x in sp]
    st['MI_p'] = [x['MI_p'] for x in sp]
    st['MI_q'] = [x['MI_q'] for x in sp]
    st['m_rest'] = [x['m_rest'] for x in sp]
    st['C1_k_split'] = [x['C1_k'] for x in sp]
    st['C1_rest'] = [x['C1_rest'] for x in sp]
    st['kappa_split'] = [x['kappa_split'] for x in sp]
    st['covq_split'] = [x['covq_a'] for x in sp]
    st['tags'] = rec['tags']
    st['support_list'] = rec['support']
    return st


if __name__ == '__main__':
    with Pool(16) as Pl:
        out = Pl.map(work, D['points'], chunksize=8)
    dst.write_text(json.dumps({'s': s, 'm1': D['m1'], 'm2_branch': D['m2_branch'], 'T': D['T'], 'points': out}) + '\n')
    C1 = np.array([o['C1'] for o in out])
    m = np.array([o['m'] for o in out])
    bel = m <= D['T'] * (1 + 1e-13)                      # points on the line (BLK) count as below
    print('%d points, %d with m <= T, min C1 %.5f (m <= T: %.5f)' % (len(out), bel.sum(), C1.min(), C1[bel].min()))
