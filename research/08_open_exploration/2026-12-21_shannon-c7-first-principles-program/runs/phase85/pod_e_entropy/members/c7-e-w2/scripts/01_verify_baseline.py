#!/usr/bin/env python3
"""Phase85 w2: independent exact verification of pinned n15 K15 D563 baseline."""
import os, sys, json, time, math, hashlib, itertools
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); OUT = os.path.join(ROOT, 'outputs')
sys.path.insert(0, HERE)
import n15_lib as L
import dec_lib
from base_data import (K15, EXACT_BASELINE_RPHI, BASELINE_FLOAT_RPHI, BASELINE_R2,
                       BASELINE_RJ, BASELINE_RFULL, BASELINE_D)


def scalar_stats(D, wt):
    """Independent scalar prefix-trie stats (dict-based, no vectorized phi)."""
    u = L.U1
    w = [u ** int(x) for x in wt]
    Z = sum(w)
    p = [x / Z for x in w]
    wtl = [int(x) for x in wt]
    Ea = sum(pi * x for pi, x in zip(p, wtl))
    target = Ea * L.LN1U
    Cfull = sum(x * x for x in p)
    # per-level grouping by prefix tuples, accumulate masses
    groups = {(): Z}
    Dmat = [[int(x) for x in row] for row in D]
    Ephi = 0.0; Eneg = 0.0; EC = []
    for lev in range(D.shape[1]):
        child = {}
        for i in range(D.shape[0]):
            key = tuple(Dmat[i][:lev + 1])
            child[key] = child.get(key, 0.0) + w[i]
        bypar = {}
        for key, m in child.items():
            bypar.setdefault(key[:-1], []).append(m)
        ep = 0.0; en = 0.0; ec = 0.0
        for par, ms in bypar.items():
            M = groups[par]
            pi_ = M / Z
            s2 = sum(m * m for m in ms)
            C = s2 / (M * M)
            ph = 0.0
            for m in range(2, 8):
                for k in range(1, m):
                    l = m - k
                    v = m * C - 1.0
                    if v < -1e-13:
                        continue
                    d = math.sqrt(max(v, 0.0) / (k * l))
                    a = (1.0 - k * d) / m
                    b = a + d
                    if a < -1e-12 or b > 1.0 + 1e-12:
                        continue
                    aa = max(a, 0.0); bb = min(b, 1.0)
                    H = 0.0
                    if bb > 0: H -= k * bb * math.log(bb)
                    if aa > 0: H -= l * aa * math.log(aa)
                    if ph == 0.0 or H < ph:
                        ph = H
            if C <= 1.0 / 7.0 + 1e-15:
                ph = L.LN7
            ep += pi_ * ph
            en += pi_ * (-math.log(C))
            ec += pi_ * C
        Ephi += ep; Eneg += en; EC.append(ec)
        groups = child
    return {'R_phi': Ephi - target, 'R2': Eneg - target,
            'R_J': -sum(math.log(x) for x in EC) - target,
            'R_full': -math.log(Cfull) - target,
            'E_a': Ea, 'target': target, 'C_full': Cfull, 'Z': Z}


def main():
    t0 = time.time()
    os.makedirs(OUT, exist_ok=True)
    K = np.array(K15, dtype=np.int64) % 7
    checks = {}
    # 1) RREF / rank / pivots
    rr = L.rref_mod7(K)
    checks['rref_input'] = bool(rr is not None and np.array_equal(rr[0], K))
    checks['pivots'] = list(rr[1]) if rr else None
    checks['pivots_eq'] = checks['pivots'] == [0, 1, 2, 5, 9]
    checks['rank5'] = bool(rr is not None)
    # 2) hitting: vectorized chunked, scalar all-16806, projective-line check
    bad_vec = L.hitting_bad(K)
    bad_scalar = L.hitting_bad_scalar(K)
    # projective lines: canonical rep first nonzero = 1; check no bad line
    lines = 0; bad_lines = 0
    for ac in itertools.product(range(7), repeat=5):
        if not any(ac): continue
        first = next(x for x in ac if x != 0)
        if first != 1: continue
        lines += 1
        ok = False
        for j in range(15):
            v = sum(ac[r] * int(K[r, j]) for r in range(5)) % 7
            if v in (3, 4):
                ok = True; break
        if not ok: bad_lines += 1
    checks.update({'hitting_bad_vec': bad_vec, 'hitting_bad_scalar': bad_scalar,
                   'hitting_nonzero': 16806, 'hitting_ok': bad_vec == 0 and bad_scalar == 0,
                   'projective_lines': lines, 'bad_lines': bad_lines})
    # hit count distribution over all nonzero a
    V = (L._COf @ K.astype(np.float32)) % 7
    hits = ((V == 3) | (V == 4)).sum(axis=1).astype(np.int64)
    checks['hit_count_min'] = int(hits.min()); checks['hit_count_max'] = int(hits.max())
    checks['hit_count_mean'] = float(hits.mean())
    # 3) D via multiple MITM splits + direct kernel property
    sets = {}; Ds = {}
    for split in (7, 6, 8, 5, 9):
        D, wt = L.buildD(K, split=split)
        keys = L.dset_keys(D)
        sets[split] = keys
        Ds[split] = (D, wt)
        print(f'split {split}: D={len(D)}', flush=True)
    ref = sets[7]
    set_equal = {str(sp): bool(np.array_equal(sets[sp], ref)) for sp in sets}
    D7, wt7 = Ds[7]
    # every d satisfies d K^T = 0 mod 7 and entries in {0,1,6}
    syn = (D7.astype(np.int64) @ K.T) % 7
    kernel_ok = bool(np.all(syn == 0))
    # no duplicate signed vectors
    keys_all = D7.astype(np.int64) @ (7 ** np.arange(14, -1, -1))
    uniq_ok = len(np.unique(keys_all)) == len(D7)
    # independent D check: every signed vector satisfying kernel found? verified by split equality
    digest = hashlib.sha256(ref.astype(np.int64).tobytes()).hexdigest()
    wthist = {str(int(w)): int((wt7 == w).sum()) for w in np.unique(wt7)}
    checks.update({'D': int(len(D7)), 'D_eq_563': len(D7) == BASELINE_D,
                   'splits_set_equal': set_equal, 'kernel_property_ok': kernel_ok,
                   'unique_ok': bool(uniq_ok), 'D_digest_sorted_base7': digest,
                   'weight_hist': wthist})
    # 4) float stats vectorized + independent scalar trie
    st = L.stats_from_D(D7, wt7)
    sst = scalar_stats(D7, wt7)
    checks['float'] = {k: float(st[k]) for k in ('D', 'Z', 'E_a', 'target', 'C_full', 'R_phi', 'R2', 'R_J', 'R_full')}
    checks['float_scalar'] = {k: float(v) for k, v in sst.items()}
    checks['float_vs_scalar_maxdiff'] = float(max(abs(st[k] - sst[k]) for k in ('R_phi', 'R2', 'R_J', 'R_full', 'E_a', 'target', 'C_full', 'Z')))
    checks['float_vs_brief_Rphi_diff'] = float(st['R_phi'] - BASELINE_FLOAT_RPHI)
    checks['float_vs_brief_R2_diff'] = float(st['R2'] - BASELINE_R2)
    checks['float_vs_brief_RJ_diff'] = float(st['R_J'] - BASELINE_RJ)
    checks['float_vs_brief_Rfull_diff'] = float(st['R_full'] - BASELINE_RFULL)
    # 5) Decimal 80 and 160
    decs = {}
    for prec in (80, 160):
        dd = dec_lib.trie_decimal(D7, prec=prec)
        decs[str(prec)] = {k: dec_lib.dec_to_str(dd[k]) for k in ('R_phi', 'R2', 'R_J', 'R_full', 'Ea', 'target', 'C_full', 'Z', 'H', 'HminusL')}
        print(f'Decimal{prec} R_phi', decs[str(prec)]['R_phi'], flush=True)
    checks['decimal'] = decs
    rp80 = decs['80']['R_phi']
    checks['exact_prefix_match'] = rp80.startswith(EXACT_BASELINE_RPHI)
    from decimal import Decimal
    checks['decimal160_minus_80'] = dec_lib.dec_to_str(Decimal(decs['160']['R_phi']) - Decimal(rp80))
    checks['decimal160_agrees_first80'] = abs(Decimal(decs['160']['R_phi']) - Decimal(rp80)) < Decimal('1e-75')
    # exact baseline string from brief (50 digits) check
    checks['brief_exact_50digits_match'] = rp80.startswith("0.68748495605098631939137398114887346069579409853181")
    checks['all_checks_pass'] = bool(
        checks['rref_input'] and checks['pivots_eq'] and checks['hitting_ok'] and
        checks['D_eq_563'] and all(set_equal.values()) and kernel_ok and uniq_ok and
        checks['float_vs_scalar_maxdiff'] < 1e-11 and checks['exact_prefix_match'] and
        checks['decimal160_agrees_first80'])
    checks['elapsed'] = time.time() - t0
    checks['ts'] = time.time()
    with open(os.path.join(OUT, '01_baseline_validation.json'), 'w') as f:
        json.dump(checks, f, indent=1)
    summary = {
        'member': 'c7-e-w2', 'role': 'baseline_verification', 'all_checks_pass': checks['all_checks_pass'],
        'rank': 5, 'pivots': checks['pivots'], 'hitting_bad': bad_vec, 'D': len(D7),
        'float_R_phi': st['R_phi'], 'float_R2': st['R2'], 'float_R_J': st['R_J'], 'float_R_full': st['R_full'],
        'decimal80_R_phi': rp80, 'exact_prefix_match': checks['exact_prefix_match'],
        'splits_set_equal': set_equal, 'elapsed': checks['elapsed'],
    }
    with open(os.path.join(OUT, '01_baseline_summary.json'), 'w') as f:
        json.dump(summary, f, indent=1)
    print('VERIFY DONE', json.dumps(summary), flush=True)


if __name__ == '__main__':
    main()
