#!/usr/bin/env python3
"""Phase-2 independent G_p search and sharp-certificate receipts.

Search families (all tested on C7, d=2 and d=3):
  A. random rational/integer 0/±1 / small-integer block matrices (sparse densities)
  B. sparse support patterns with random small-integer blocks
  C. D7-symmetric (real symmetric block-circulant) family, gradient optimization
  D. general d=2 real edge-block gradient optimization (analytic SVD gradient)
  E. block-diagonal similarity D N D^{-1} samples around the clique witness N7
  F. clique witness exact rational certificate for reference p grid.
Writes outputs/search_gp_phase2.json (with --out) and prints summary.
"""
import sys, os, json, math, time, itertools
from fractions import Fraction as F
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sharp_certifier as sc

THETA = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
PS = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5]
PAIRS = []
for u in range(7):
    PAIRS.append((u, (u + 1) % 7))
    PAIRS.append((u, (u - 1) % 7))


def build_M(blocks, d):
    """blocks: dict (u,v)-> dxd real array; diagonal I_d; nonedges zero."""
    M = np.zeros((7 * d, 7 * d))
    for v in range(7):
        M[v * d:(v + 1) * d, v * d:(v + 1) * d] = np.eye(d)
    for (u, v), B in blocks.items():
        M[u * d:(u + 1) * d, v * d:(v + 1) * d] = B
    return M


def gp_num(M, d, p, tau=1e-10):
    s = np.linalg.svd(M, compute_uv=False)
    s = s[s > tau]
    return float(np.sum(s ** p)) / d


def struct_ok_num(M, d, tol=1e-9):
    for v in range(7):
        if np.max(np.abs(M[v * d:(v + 1) * d, v * d:(v + 1) * d] - np.eye(d))) > tol:
            return False
    for u in range(7):
        for v in range(7):
            if u != v and (u - v) % 7 not in (1, 6):
                if np.max(np.abs(M[u * d:(u + 1) * d, v * d:(v + 1) * d])) > tol:
                    return False
    return True


def encode_blocks(blocks, d):
    x = []
    for (u, v) in PAIRS:
        x.append(blocks.get((u, v), np.zeros((d, d))).ravel())
    return np.concatenate(x)


def decode_blocks(x, d):
    blocks = {}
    k = 0
    for (u, v) in PAIRS:
        blocks[(u, v)] = x[k:k + d * d].reshape(d, d)
        k += d * d
    return blocks


def obj_grad_real(x, d, p, tau=1e-11):
    blocks = decode_blocks(x, d)
    M = build_M(blocks, d)
    U, s, Vt = np.linalg.svd(M, full_matrices=False)
    mask = s > tau
    val = float(np.sum(s[mask] ** p)) / d
    w = np.zeros_like(s)
    w[mask] = p * (s[mask] ** (p - 1.0))
    G = ((U * w) @ Vt) / d
    g = []
    for (u, v) in PAIRS:
        g.append(G[u * d:(u + 1) * d, v * d:(v + 1) * d].ravel())
    return val, np.concatenate(g)


def bc_real_symmetric_objective(x, d, p, tau=1e-11):
    """Real D7-symmetric block-circulant: B_- = B_+^T, M symmetric."""
    Bp = x[:d * d].reshape(d, d)
    Bm = Bp.T
    M = np.zeros((7 * d, 7 * d))
    for i in range(7):
        for j in range(7):
            diff = (j - i) % 7
            if diff == 0: blk = np.eye(d)
            elif diff == 1: blk = Bp
            elif diff == 6: blk = Bm
            else: blk = np.zeros((d, d))
            M[i * d:(i + 1) * d, j * d:(j + 1) * d] = blk
    U, s, Vt = np.linalg.svd(M, full_matrices=False)
    mask = s > tau
    val = float(np.sum(s[mask] ** p)) / d
    w = np.zeros_like(s); w[mask] = p * (s[mask] ** (p - 1.0))
    G = ((U * w) @ Vt) / d
    g = np.zeros((d, d))
    for i in range(7):
        j = (i + 1) % 7
        g += G[i * d:(i + 1) * d, j * d:(j + 1) * d]
        j = (i - 1) % 7
        gg = G[i * d:(i + 1) * d, j * d:(j + 1) * d]
        g += gg.T  # derivative through B_- = B_+^T
    return val, g.ravel()


def main():
    t0 = time.time()
    rng = np.random.default_rng(202612212)
    out = {'theta': THETA, 'p_grid': PS, 'phase': 2}
    # ---- exact clique witness reference ----
    N = sc.clique_N7()
    certs = {}
    for p in [F(1, 200), F(1, 100), F(1, 50), F(1, 20), F(1, 10), F(1, 5), F(1, 2)]:
        r = sc.gp_interval(N, 2, p, bits=40, theta_bits=40)
        certs[str(p)] = {k: (str(v) if isinstance(v, F) else v) for k, v in r.items()
                         if k in ('p', 'rank', 'G_p_lower_float', 'G_p_upper_float',
                                  'certified_above_or_equal_theta', 'certified_below_theta')}
    out['clique_witness_certificates'] = certs
    print('clique certificates done', flush=True)

    # ---- A. random rational/integer matrices ----
    print('random integer/sparse scan...', flush=True)
    best_samples = []
    best_int = None
    count = 0
    for d, nsamp in [(2, 700), (3, 220)]:
        for s in range(nsamp):
            kind = s % 7
            blocks = {}
            if kind == 0:  # dense small integers {-1,0,1}
                for e in PAIRS:
                    blocks[e] = rng.integers(-1, 2, size=(d, d)).astype(float)
            elif kind == 1:  # sparse density
                rho = float(rng.choice([0.15, 0.3, 0.5, 0.8]))
                for e in PAIRS:
                    if rng.random() < rho:
                        blocks[e] = rng.integers(-2, 3, size=(d, d)).astype(float)
            elif kind == 2:  # gaussian scaled
                sca = float(rng.choice([0.25, 0.5, 1.0, 2.0]))
                for e in PAIRS:
                    blocks[e] = rng.normal(size=(d, d)) * sca
            elif kind == 3:  # rank1 blocks
                for e in PAIRS:
                    u = rng.normal(size=(d, 1)); v = rng.normal(size=(1, d))
                    blocks[e] = u @ v * float(rng.choice([0.5, 1.0, 2.0]))
            elif kind == 4:  # similarity D N7 D^-1 (d=2) else random sparse
                if d == 2:
                    D = np.zeros((14, 14))
                    for v in range(7):
                        B = rng.normal(size=(2, 2))
                        if abs(np.linalg.det(B)) < 1e-2:
                            B += np.eye(2)
                        D[2 * v:2 * v + 2, 2 * v:2 * v + 2] = B
                    Nf = np.array([[float(x) for x in row] for row in sc.clique_N7()])
                    M = D @ Nf @ np.linalg.inv(D)
                    for (u, v) in PAIRS:
                        blocks[(u, v)] = M[2 * u:2 * u + 2, 2 * v:2 * v + 2]
                else:
                    for e in PAIRS:
                        blocks[e] = rng.integers(-1, 2, size=(d, d)).astype(float)
            elif kind == 5:  # two-copy diagonal padding clique-like sparse
                for e in PAIRS:
                    if rng.random() < 0.25:
                        blocks[e] = rng.integers(-1, 2, size=(d, d)).astype(float)
            else:  # entries {-3..3}
                for e in PAIRS:
                    blocks[e] = rng.integers(-3, 4, size=(d, d)).astype(float)
            M = build_M(blocks, d)
            vals = [gp_num(M, d, p) for p in PS]
            mv = min(vals)
            if not np.isfinite(mv):
                continue
            count += 1
            best_samples.append((mv, d, vals, blocks, s, kind))
            is_int = all(np.max(np.abs(B - np.rint(B))) < 1e-12 for B in blocks.values())
            if is_int and (best_int is None or mv < best_int[0]):
                best_int = (mv, d, blocks.copy(), vals, s, kind)
    best_samples.sort(key=lambda t: t[0])
    out['random_integer_scan'] = {'n_tested': count,
                                  'best_overall': best_samples[0][0] if best_samples else None,
                                  'top': []}
    for mv, d, vals, blocks, s, kind in best_samples[:5]:
        out['random_integer_scan']['top'].append({'min_Gp': mv, 'd': d, 'kind': kind,
                                                  'profile': dict(zip(map(str, PS), vals))})
    print('random scan best', best_samples[0][0] if best_samples else None, flush=True)
    if best_int is not None:
        mv, dd, blocks_i, vals_i, si, ki = best_int
        Mi = build_M(blocks_i, dd)
        # build rational matrix (ints)
        from fractions import Fraction as Fr
        Mq = [[Fr(int(round(Mi[i, j]))) for j in range(Mi.shape[1])] for i in range(Mi.shape[0])]
        ok_i, why_i = sc.verify_structure(Mq, dd)
        cert_i = {}
        if ok_i:
            for pp in [F(1, 200), F(1, 20)]:
                rr = sc.gp_interval(Mq, dd, pp, bits=32, theta_bits=35)
                cert_i[str(pp)] = {'G_p_lower_float': rr['G_p_lower_float'],
                                   'G_p_upper_float': rr['G_p_upper_float'],
                                   'certified_above_or_equal_theta': rr['certified_above_or_equal_theta'],
                                   'certified_below_theta': rr['certified_below_theta'],
                                   'rank': rr['rank']}
            with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'outputs', 'best_integer_candidate.json'), 'w') as f:
                json.dump({'d': dd, 'M': [[int(round(Mi[i, j])) for j in range(Mi.shape[1])] for i in range(Mi.shape[0])]}, f)
        out['best_integer_candidate'] = {'min_Gp': mv, 'd': dd, 'kind': ki, 'valid_structure': ok_i,
                                         'certificates': cert_i,
                                         'profile': dict(zip(map(str, PS), vals_i))}

    # ---- B. sparse support patterns ----
    print('sparse support pattern scan...', flush=True)
    sparse_best = []
    for d in (2, 3):
        for active_k in range(1, 15):
            for trial in range(40):
                active = rng.choice(14, size=active_k, replace=False)
                blocks = {}
                for ai in active:
                    blocks[PAIRS[ai]] = rng.integers(-1, 2, size=(d, d)).astype(float)
                M = build_M(blocks, d)
                vals = [gp_num(M, d, p) for p in PS]
                sparse_best.append((min(vals), d, active_k, vals))
    sparse_best.sort(key=lambda t: t[0])
    out['sparse_support_scan'] = {'best': sparse_best[0][0],
                                  'top': [{'min_Gp': t[0], 'd': t[1], 'k_active_edges': t[2],
                                           'profile': dict(zip(map(str, PS), t[3]))}
                                          for t in sparse_best[:5]]}
    print('sparse best', sparse_best[0][0], flush=True)

    # ---- C. D7-symmetric gradient optimization ----
    print('D7-symmetric block-circulant gradient search...', flush=True)
    d7res = {}
    for d in (2, 3):
        for p in [0.005, 0.02, 0.1, 0.5]:
            best = (np.inf, None)
            starts = [np.zeros(d * d), np.eye(d).ravel() * 0.5]
            if d == 2:
                B = np.zeros(4); B[1] = 1.0; starts.append(B)  # Bp=E01
            starts += [rng.normal(size=d * d) * a for a in (0.2, 0.6, 1.2) for _ in range(2)]
            for x0 in starts:
                r = minimize(lambda x: bc_real_symmetric_objective(x, d, p), x0, jac=True,
                             method='L-BFGS-B', options={'maxiter': 300, 'ftol': 1e-14})
                if r.fun < best[0]:
                    best = (float(r.fun), r.x.copy())
            d7res[f'd{d}'] = d7res.get(f'd{d}', {})
            d7res[f'd{d}'][str(p)] = {'best': best[0], 'below_theta': bool(best[0] < THETA)}
    out['D7_symmetric_search'] = d7res
    print('D7 search done', flush=True)

    # ---- D. general d=2 real edge-block gradient ----
    print('general d=2 gradient optimization...', flush=True)
    gen = {}
    for p in [0.005, 0.02, 0.1]:
        best = (np.inf, None)
        starts = []
        # clique-like start: E01 on forward edges with one matching copy arrangement
        # simpler: random starts + 0 + sparse
        for _ in range(3):
            x0 = rng.normal(size=14 * 4) * float(rng.choice([0.2, 0.6, 1.5]))
            starts.append(x0)
        starts.append(np.zeros(56))
        for x0 in starts:
            r = minimize(lambda x: obj_grad_real(x, 2, p), x0, jac=True, method='L-BFGS-B',
                         options={'maxiter': 250, 'ftol': 1e-14})
            if r.fun < best[0]:
                best = (float(r.fun), r.x.copy())
        gen[str(p)] = {'best': best[0], 'below_theta': bool(best[0] < THETA),
                       'clique_bound': 3.5 * 2 ** p}
    out['general_d2_gradient'] = gen
    print('general d2 done', flush=True)

    # ---- E. similarity family samples ----
    print('similarity D N D^-1 samples...', flush=True)
    Nf = np.array([[float(x) for x in row] for row in sc.clique_N7()])
    simbest = (np.inf, None)
    for s in range(300):
        D = np.zeros((14, 14))
        for v in range(7):
            typ = s % 4
            if typ == 0: B = rng.normal(size=(2, 2)) * rng.choice([0.2, 0.5, 1.0, 2.0])
            elif typ == 1: B = np.eye(2) + 0.3 * rng.normal(size=(2, 2))
            elif typ == 2: B = rng.integers(-2, 3, size=(2, 2)).astype(float)
            else: B = rng.normal(size=(2, 2))
            if abs(np.linalg.det(B)) < 1e-2 or np.linalg.cond(B) > 1e6: B = B + 0.7 * np.eye(2)
            D[2 * v:2 * v + 2, 2 * v:2 * v + 2] = B
        M = D @ Nf @ np.linalg.inv(D)
        vals = [gp_num(M, 2, p) for p in PS]
        if min(vals) < simbest[0]:
            simbest = (min(vals), vals)
    out['similarity_family'] = {'n_samples': 300, 'best_min_Gp': simbest[0],
                                'profile': dict(zip(map(str, PS), simbest[1])) if simbest[1] else None}
    print('similarity best', simbest[0], flush=True)

    out['time_s'] = round(time.time() - t0, 2)
    print('DONE time', out['time_s'], flush=True)
    if '--out' in sys.argv:
        with open(sys.argv[sys.argv.index('--out') + 1], 'w') as f:
            json.dump(out, f, indent=2, default=str)


if __name__ == '__main__':
    main()
