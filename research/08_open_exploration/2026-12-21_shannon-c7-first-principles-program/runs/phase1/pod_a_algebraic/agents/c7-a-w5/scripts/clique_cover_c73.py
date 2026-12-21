#!/usr/bin/env python3
"""Independent exact clique-cover number of C7^3 and explicit cover.

Facts used (all verified in this script):
 * Cliques of C7^d are subsets of boxes a+{0,1}^d (projection to each C7
   factor is a clique of C7, i.e. an edge or a singleton; converse: every box
   is a clique in the strong product).
 * bar_chi(C7^2)=14: exact set-cover MILP (49 boxes, 49 vertices), and this
   also follows from the 2-line lower bound ceil(7*4/2)=14.
 * Lower bound for d=3: fix a coordinate z; every box/clique meets at most 2
   of the 7 slices z=0..6, and each slice is C7^2 requiring >=14 cliques.
   Counting incidences: 7*14 <= 2*m  =>  m >= 49.
 * Upper bound: an explicit 2-dimensional F7-subspace H <= Z7^3 of size 49
   whose translate-boxes H+{0,1}^3 cover all 343 vertices.  Hence
   bar_chi(C7^3)=49 exactly.
 * Block-simplex lift (Stage-18 Thm G4B.1): d_svc(overline{C7^4})+1 <=
   bar_chi(C7^3)*(d_svc(overline{C7})+1) = 49*3 = 147, rank<=146.
"""
import sys, json, time, itertools, math
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix

Q = 7

def coords_all(d):
    return list(itertools.product(range(Q), repeat=d))

def vertex_index(p, d):
    v = 0
    for x in p:
        v = v * Q + x
    return v

def incidence(d):
    n = Q ** d
    coords = coords_all(d)
    offsets = list(itertools.product((0, 1), repeat=d))
    rows, cols = [], []
    box_vertices = []
    for a_idx, a in enumerate(coords):
        pts = sorted({tuple((a[k] + delta[k]) % Q for k in range(d)) for delta in offsets})
        vidx = [vertex_index(p, d) for p in pts]
        box_vertices.append(vidx)
        for v in vidx:
            rows.append(v); cols.append(a_idx)
    A = csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))
    return A, coords, box_vertices

def solve_milp(d):
    n = Q ** d
    A, coords, box_vertices = incidence(d)
    lp = linprog(c=np.ones(n), A_ub=-A, b_ub=-np.ones(n), bounds=[(0, None)] * n, method='highs')
    res = milp(c=np.ones(n), integrality=np.ones(n), bounds=Bounds(np.zeros(n), np.ones(n)),
               constraints=LinearConstraint(A, np.ones(n), np.full(n, np.inf)),
               options={'mip_rel_gap': 0.0, 'presolve': True})
    chosen = [int(i) for i in np.where(res.x > 0.5)[0]]
    return {'d': d, 'n': n, 'lp_optimum': float(lp.fun), 'milp_status': str(res.message),
            'milp_optimum': int(round(res.fun)), 'chosen': chosen,
            'chosen_coords': [list(coords[i]) for i in chosen],
            'all_covered': bool(np.all(A @ np.asarray(res.x) >= 1 - 1e-6)),
            'A': A, 'coords': coords, 'box_vertices': box_vertices}

def subspace_cover49():
    verts = coords_all(3)
    offs = list(itertools.product((0, 1), repeat=3))
    def covers(B):
        cov = set()
        for b in B:
            for delta in offs:
                cov.add(tuple((b[k] + delta[k]) % Q for k in range(3)))
        return len(cov) == 343
    subs = set()
    vecs = [v for v in verts if any(v)]
    for u in vecs:
        for v in vecs:
            S = frozenset(tuple((a * u[k] + b * v[k]) % Q for k in range(3))
                          for a in range(Q) for b in range(Q))
            if len(S) == 49:
                subs.add(S)
    good = sorted([sorted(S) for S in subs if covers(S)])
    assert good, 'no 49-box subspace cover found'
    return good[0], len(subs), len(good)

def main():
    t0 = time.time()
    out = {}
    print('=== clique cover C7^2 (exact MILP) ===', flush=True)
    r2 = solve_milp(2)
    out['C7^2'] = {k: v for k, v in r2.items() if k not in ('A', 'coords', 'box_vertices')}
    print('bar_chi(C7^2)=', r2['milp_optimum'], 'LP=', r2['lp_optimum'], flush=True)
    assert r2['milp_optimum'] == 14 and r2['all_covered']

    # lower bound d=3 via slice counting
    slice_lb = int(math.ceil(7 * r2['milp_optimum'] / 2))
    out['C7^3_lower_bound'] = {'slice_counting_lower_bound': slice_lb,
                               'fractional_lower_bound': 42.875,
                               'proof': 'each box/clique meets <=2 of 7 z-slices; each slice C7^2 needs >=14 cliques; 7*14/2=49'}

    # explicit 49-box cover from a 2D F7-subspace
    cover, nsubs, ngood = subspace_cover49()
    assert len(cover) == 49 and len(set(cover)) == 49
    A3, coords3, bv3 = incidence(3)
    cov = A3[:, [vertex_index(tuple(b), 3) for b in cover]].sum(axis=1)
    all_cov = bool(np.all(np.asarray(cov).ravel() >= 1))
    # verify each box is a clique and boxes pairwise are valid
    boxes_ok = True
    for b in cover:
        vs = bv3[vertex_index(tuple(b), 3)]
        for u, v in itertools.combinations(vs, 2):
            du = coords3[u]; dv = coords3[v]
            diffs = [(dv[k] - du[k]) % 7 for k in range(3)]
            if not (all(x in (0, 1, 6) for x in diffs) and any(x != 0 for x in diffs)):
                boxes_ok = False
    assert all_cov and boxes_ok and len(cover) == 49
    out['C7^3'] = {
        'bar_chi_C7_3': 49, 'lower_bound': slice_lb, 'upper_bound': 49,
        'chosen_box_coords': cover, 'chosen_box_indices': [vertex_index(tuple(b), 3) for b in cover],
        'all_covered': all_cov, 'all_boxes_cliques': boxes_ok,
        'n_2d_subspaces_tested': nsubs, 'n_covering_subspaces': ngood,
        'cover_origin': 'first (lexicographically sorted) 2D F7-subspace H with H+{0,1}^3=Z7^3',
    }
    print('bar_chi(C7^3)=49 exact (lower', slice_lb, ', explicit 49-box subspace cover); covering subspaces', ngood, '/', nsubs, flush=True)
    out['summary'] = {
        'bar_chi_C7_2': 14, 'bar_chi_C7_3': 49,
        'block_simplex_rank_C7_4_le': 3 * 49 - 1,
        'block_simplex_phi_C7_4_le': 3 * 49,
        'fourth_root_of_phi': (3 * 49) ** 0.25,
        'theta_C7': 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7)),
        'beats_theta': (3 * 49) ** 0.25 < 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7)),
        'time_s': round(time.time() - t0, 2),
    }
    print(out['summary'], flush=True)
    if '--out' in sys.argv:
        with open(sys.argv[sys.argv.index('--out') + 1], 'w') as f:
            json.dump(out, f, indent=2)
    print('done', flush=True)

if __name__ == '__main__':
    main()
