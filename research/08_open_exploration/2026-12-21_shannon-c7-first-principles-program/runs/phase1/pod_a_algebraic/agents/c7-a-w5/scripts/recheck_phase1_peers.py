#!/usr/bin/env python3
"""Read-only recheck of Phase-1 Pod A sibling deliverables (w1..w4, lead).
Verifies w1 clique-cover/lift witnesses (exact integer arithmetic) and reads
w2/w3/w4/lead outputs. Writes only inside c7-a-w5. --out PATH for JSON receipt.
"""
import sys, os, json, math, itertools, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENTS = os.path.abspath(os.path.join(HERE, '..', '..'))
Q = 7

def vid(p, d=4):
    v = 0
    for x in p:
        v = v * Q + x
    return v

def coords4(i):
    return tuple((i // (Q ** (3 - k))) % Q for k in range(4))

def nonedge_mask(i, coords):
    ci = coords[i]
    cj = np.array(coords)
    diff = (cj - np.array(ci)) % Q
    return ~np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1)

def recheck_w1():
    d = os.path.join(AGENTS, 'c7-a-w1')
    out = {}
    # --- clique cover json ---
    with open(os.path.join(d, 'outputs', '01_clique_cover_c7_3.json')) as f:
        cc = json.load(f)
    m3 = cc['C7^3']['milp_optimum']
    out['clique_cover_m3'] = m3
    chosen = cc['C7^3']['chosen_box_indices']
    chosen_coords = cc['C7^3']['chosen_box_coords']
    # verify cover independently from chosen box coordinates
    offs = list(itertools.product((0, 1), repeat=3))
    cov = set()
    boxes_clique = True
    for b in chosen_coords:
        pts = sorted({tuple((b[k] + o[k]) % Q for k in range(3)) for o in offs})
        cov.update(pts)
        for a, c in itertools.combinations(pts, 2):
            diff = [(c[k] - a[k]) % Q for k in range(3)]
            if not (all(x in (0, 1, 6) for x in diff) and any(x != 0 for x in diff)):
                boxes_clique = False
    out['w1_cover_size'] = len(chosen_coords)
    out['w1_cover_all_343'] = (len(cov) == 343)
    out['w1_cover_boxes_cliques'] = boxes_clique
    assert m3 == 49 and len(chosen_coords) == 49 and len(cov) == 343 and boxes_clique
    # --- lift witness npy exact check ---
    W = np.load(os.path.join(d, 'outputs', 'witness_C7_4_rank146.npy'))
    out['w1_witness_shape'] = list(W.shape)
    out['w1_witness_dtype'] = str(W.dtype)
    assert W.shape == (2401, 146)
    W64 = W.astype(np.int64)
    coords = [coords4(i) for i in range(2401)]
    # exact integer nonedge checking (unordered pairs considered once; check both signs is same as dot symmetric if W real)
    max_ne = -10**30
    min_ne = 10**30
    cnt = 0
    t0 = time.time()
    for i in range(2400):
        ne = nonedge_mask(i, coords)
        ne[:i + 1] = False
        dots = W64[i + 1:] @ W64[i]
        dv = dots[ne[i + 1:]]
        if dv.size:
            cnt += int(dv.size)
            max_ne = max(max_ne, int(dv.max()))
            min_ne = min(min_ne, int(dv.min()))
    assert cnt == 2401 * 2400 // 2 - 2401 * 80 // 2
    # rank mod prime
    def rank_mod(A, p):
        A = A.astype(np.int64) % p
        n, m = A.shape
        r = 0
        for c in range(m):
            piv = None
            for i in range(r, n):
                if A[i, c] % p != 0:
                    piv = i; break
            if piv is None:
                continue
            A[[r, piv]] = A[[piv, r]]
            inv = pow(int(A[r, c]), p - 2, p)
            A[r] = (A[r] * inv) % p
            col = A[:, c].copy()
            for i in range(n):
                if i != r and col[i] != 0:
                    A[i] = (A[i] - col[i] * A[r]) % p
            r += 1
        return r
    r1 = rank_mod(W64, 1000000007)
    r2 = rank_mod(W64, 1000000009)
    out['w1_witness'] = {
        'n_nonedges_unordered': cnt, 'max_nonedge_dot': max_ne, 'min_nonedge_dot': min_ne,
        'all_nonedges_negative': bool(max_ne < 0),
        'diag_min': int(np.min(np.sum(W64 * W64, axis=1))),
        'rank_mod_1e9+7': r1, 'rank_mod_1e9+9': r2, 'rank_Q': max(r1, r2),
        'time_s': round(time.time() - t0, 2),
    }
    assert max_ne < 0 and r1 == r2 == 146
    # --- lift json ---
    with open(os.path.join(d, 'outputs', '02_lift_C7_4.json')) as f:
        lj = json.load(f)
    out['w1_lift_json'] = {k: lj[k] for k in ['m3', 'rank_upper_bound', 'n_vertices', 'n_nonedges',
                                               'all_nonedges_negative', 'exact_rank_certificate']}
    assert lj['m3'] == 49 and lj['rank_upper_bound'] == 146 and lj['all_nonedges_negative']
    # --- truncated candidate files: check not strict (not improved <146) ---
    tr = {}
    for fn in sorted(os.listdir(os.path.join(d, 'outputs'))):
        if fn.startswith(('trunc_', 'opt_')) and fn.endswith('.npy'):
            V = np.load(os.path.join(d, 'outputs', fn))
            maxv = -10**30
            # float arrays: compute max nonedge dot (normalized or raw) quickly on a sample? do all chunks
            V2 = V.astype(np.float64)
            mx = -np.inf
            for i in range(2400):
                ne = nonedge_mask(i, coords)
                ne[:i + 1] = False
                dts = V2[i + 1:] @ V2[i]
                dv = dts[ne[i + 1:]]
                if dv.size:
                    mx = max(mx, float(dv.max()))
            tr[fn] = {'shape': list(V.shape), 'max_nonedge_dot': mx,
                      'strict_negative': bool(mx < 0)}
    out['w1_truncated_candidates'] = tr
    return out

def recheck_w2():
    d = os.path.join(AGENTS, 'c7-a-w2', 'outputs')
    out = {}
    with open(os.path.join(d, 'lower_bounds_and_lift_rate.json')) as f:
        lb = json.load(f)
    out['milp_d2_cover'] = lb['clique_cover_milp']['2'].get('cover_number')
    out['milp_d3_status'] = lb['clique_cover_milp']['3'].get('status')
    out['milp_d3_cover'] = lb['clique_cover_milp']['3'].get('cover_number')
    out['recurrence_lower_bound_present'] = 'recurrence' in str(lb.keys())
    # prior art audit exists with matches
    with open(os.path.join(d, 'prior_art_audit.json')) as f:
        pa = json.load(f)
    out['prior_art_files'] = len(pa['files'])
    try:
        with open(os.path.join(d, 'symmetric_bounds_c7_4.json')) as f:
            sb = json.load(f)
        out['symmetric_bounds_keys'] = list(sb.keys())
        # summarize any rank floors found
        out['symmetric_bounds_summary'] = str(sb)[:500]
    except Exception as e:
        out['symmetric_bounds_error'] = repr(e)
    out['note'] = 'w2 did not produce a strict vector coloring candidate; d=3 MILP timed out; symmetric floors reported 16/74/448 (log)'
    return out

def recheck_w3():
    d = os.path.join(AGENTS, 'c7-a-w3')
    files = []
    for root, _, fs in os.walk(d):
        for f in fs:
            files.append(os.path.join(root, f))
    return {'files_present': sorted(files),
            'note': 'no Phase1 w3 outputs present at this checkpoint' if not files else 'present'}

def recheck_w4():
    d = os.path.join(AGENTS, 'c7-a-w4', 'outputs')
    out = {}
    with open(os.path.join(d, 'gp_lower_bounds.json')) as f:
        lb = json.load(f)
    out['rows_best_above_theta'] = all(r['upper_search_best_documented'] > lb['theta']
                                         for r in lb['rows'])
    out['min_upper_search_best'] = min(r['upper_search_best_documented'] for r in lb['rows'])
    out['all_upper_clique_above_theta'] = all(r['upper_clique'] > lb['theta'] for r in lb['rows'])
    with open(os.path.join(d, 'gp_seeded_basin.json')) as f:
        sb = json.load(f)
    out['seeded_basin_any_improved'] = any(
        sb[dd][p].get('improved', False) for dd in sb for p in sb[dd])
    with open(os.path.join(d, 'diffev_gp.json')) as f:
        de = json.load(f)
    out['diffev_values'] = {k: v['value'] for k, v in de.items()}
    with open(os.path.join(d, 'clique_rep_certificate.json')) as f:
        cc = json.load(f)
    out['clique_rep_cert_q7'] = [c for c in cc['certificates'] if c['q'] == 7][0]
    return out

def main():
    res = {}
    for name, fn in [('c7-a-w1', recheck_w1), ('c7-a-w2', recheck_w2),
                     ('c7-a-w3', recheck_w3), ('c7-a-w4', recheck_w4)]:
        try:
            res[name] = fn()
            res[name]['status'] = 'PASS'
            print(name, 'PASS', flush=True)
        except Exception as e:
            res[name] = {'status': 'FAIL', 'error': repr(e)}
            print(name, 'FAIL', repr(e), flush=True)
    # lead outputs
    lead = {}
    for fn in ['clique_cover_c73_heuristic.json', 'gp_d2_general_search.json']:
        p = os.path.join(AGENTS, 'lead', 'outputs', fn)
        if os.path.exists(p):
            with open(p) as f:
                lead[fn] = json.load(f)
    res['lead'] = {'files_read': sorted(lead.keys()),
                   'clique_heuristic_best': lead.get('clique_cover_c73_heuristic.json', {}).get('best_cover_size'),
                   'gp_best_values': {k: v.get('best') for k, v in lead.get('gp_d2_general_search.json', {}).items()}}
    print(json.dumps(res, indent=2, default=str)[:4000], flush=True)
    if '--out' in sys.argv:
        with open(sys.argv[sys.argv.index('--out') + 1], 'w') as f:
            json.dump(res, f, indent=2, default=str)

if __name__ == '__main__':
    main()
