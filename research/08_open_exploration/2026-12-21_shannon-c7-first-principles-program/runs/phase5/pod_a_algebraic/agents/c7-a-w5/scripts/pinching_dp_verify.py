#!/usr/bin/env python3
"""Independent verification of:
  (1) partition-pinching inequality ||sum_i P_i M P_i||_p^p <= k^{1-p}||M||_p^p
      for arbitrary orthogonal projections P_i summing to I (unequal ranks allowed),
      0<p<=1 (random + structured numerical tests; proof in README);
  (2) recursive DP lower bound for G_p on induced subgraphs of C7:
      bases independent-set exact |S|, alpha, block-identity |S|^p, K2=2^p;
      component additivity; all set-partition pinching k^{p-1} sum_i G_p(part_i);
  (3) reproduce lead threshold p* where DP bound >= theta(C7), bisection.
Writes JSON receipt with --out.
"""
import sys, os, json, math, itertools, functools
import numpy as np

TH7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))

def sum_p(s, p, rel=1e-9):
    s = np.asarray(s)
    if s.size == 0:
        return 0.0
    mx = float(s.max())
    if mx <= 0:
        return 0.0
    return float(np.sum((s[s > rel * mx] ** p)))

THLO = 3.2588407547461085
PS = [0.001, 0.005, 0.01, 0.02, 0.05, 0.08, 0.1, 0.12, 0.15, 0.2, 0.3, 0.5,
      0.6162986961, 0.8, 1.0]


def matrix_tests():
    rng = np.random.default_rng(2026)
    out = {}
    # ---- subadditivity: ||(A+B)||_p^p <= ||A||_p^p+||B||_p^p ----
    sub = {}
    for p in [0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 1.0]:
        maxratio = 0.0
        for t in range(1200):
            m = int(rng.choice([2, 3, 4, 6, 8]))
            kind = t % 8
            if kind == 0:
                A = rng.normal(size=(m, m)); B = rng.normal(size=(m, m))
            elif kind == 1:
                A = rng.normal(size=(m, m)) + 1j * rng.normal(size=(m, m))
                B = rng.normal(size=(m, m)) + 1j * rng.normal(size=(m, m))
            elif kind == 2:  # aligned
                U = rng.normal(size=(m, m)); A = U @ U.T; B = 0.7 * A
            elif kind == 3:  # anti-aligned
                U = rng.normal(size=(m, m)); A = U @ U.T; B = -0.7 * A
            elif kind == 4:  # rank-one
                A = np.outer(rng.normal(size=m), rng.normal(size=m))
                B = np.outer(rng.normal(size=m), rng.normal(size=m))
            elif kind == 5:  # diagonal
                A = np.diag(rng.normal(size=m)); B = np.diag(rng.normal(size=m))
            elif kind == 6:  # +/-1
                A = rng.integers(-1, 2, size=(m, m)).astype(float)
                B = rng.integers(-1, 2, size=(m, m)).astype(float)
            else:  # nilpotent / triangular
                A = np.triu(rng.normal(size=(m, m)), 1); B = rng.normal(size=(m, m)) * 0.3
            sa = np.linalg.svd(A, compute_uv=False)
            sb = np.linalg.svd(B, compute_uv=False)
            sab = np.linalg.svd(A + B, compute_uv=False)
            den = sum_p(sa, p) + sum_p(sb, p)
            ratio = float(sum_p(sab, p) / den) if den > 0 else 0.0
            maxratio = max(maxratio, ratio)
        sub[str(p)] = {'n_tests': 1200, 'max_ratio': maxratio, 'all_le_1': bool(maxratio <= 1 + 1e-10)}
    out['subadditivity_tests'] = sub

    # ---- pinching with arbitrary orthogonal projections (unequal ranks) ----
    pin = {}
    for p in [0.01, 0.05, 0.1, 0.3, 0.5, 0.9, 1.0]:
        maxratio = 0.0
        max_excess = 0.0
        for t in range(600):
            N = int(rng.choice([4, 6, 8, 10, 12]))
            # random unitary via QR
            Q, _ = np.linalg.qr(rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N)))
            # random composition of N into k>=2 positive ranks
            k = int(rng.integers(2, min(6, N) + 1))
            cuts = sorted(rng.choice(np.arange(1, N), size=k - 1, replace=False).tolist()) if k > 1 else []
            ranks = []
            prev = 0
            for c in cuts + [N]:
                ranks.append(c - prev); prev = c
            # projections P_i = Q E_i Q^*
            P = []
            start = 0
            for r in ranks:
                Qi = Q[:, start:start + r]
                P.append(Qi @ Qi.conj().T)
                start += r
            kind = t % 5
            if kind == 0:
                M = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))
            elif kind == 1:  # aligned with one projection (near equality J-like)
                v = Q[:, :ranks[0]]
                M = np.ones((N, N))
            elif kind == 2:
                M = np.diag(rng.normal(size=N))
            elif kind == 3:  # block-constant ones on projection supports
                M = np.zeros((N, N), dtype=complex)
                for Pi in P:
                    M += Pi
            else:
                M = rng.normal(size=(N, N))
            EM = sum(Pi @ M @ Pi for Pi in P)
            sM = np.linalg.svd(M, compute_uv=False)
            sE = np.linalg.svd(EM, compute_uv=False)
            lhs = sum_p(sE, p)
            rhs = float(k ** (1 - p) * sum_p(sM, p))
            if rhs > 0:
                maxratio = max(maxratio, lhs / rhs)
            max_excess = max(max_excess, lhs - rhs)
        pin[str(p)] = {'n_tests': 600, 'max_ratio_lhs_over_rhs': maxratio,
                       'max_lhs_minus_rhs': max_excess, 'all_valid': bool(maxratio <= 1 + 1e-9)}
    out['pinching_unequal_rank_tests'] = pin
    return out


# ---------------- DP over induced subgraphs of C7 ----------------
ADJ = [0] * 7
for i in range(7):
    ADJ[i] = (1 << ((i + 1) % 7)) | (1 << ((i - 1) % 7))


def is_indep(S):
    S = list(S)
    return all(not (ADJ[i] >> j & 1) for i in S for j in S if i < j)


def alpha_sub(S):
    S = list(S); best = 0
    for mask in range(1 << len(S)):
        T = [S[i] for i in range(len(S)) if (mask >> i) & 1]
        if is_indep(T):
            best = max(best, len(T))
    return best


def components(S):
    S = set(S); seen = set(); comps = []
    for v in S:
        if v in seen:
            continue
        stack = [v]; comp = set()
        while stack:
            x = stack.pop()
            if x in comp:
                continue
            comp.add(x); seen.add(x)
            for j in S:
                if j not in comp and (ADJ[x] >> j) & 1:
                    stack.append(j)
        comps.append(comp)
    return comps


def set_partitions(items):
    items = list(items)
    if not items:
        yield []; return
    first = items[0]
    for rest in set_partitions(items[1:]):
        yield [[first]] + [b[:] for b in rest]
        for i in range(len(rest)):
            nb = [b[:] for b in rest]; nb[i].append(first)
            yield nb


def compute_dp(p, use_component_additivity=True, use_pinching=True, use_block_identity=True,
               use_alpha=True, use_K2=True):
    """Return dict mask -> proven lower bound L[mask] on G_p(C7[mask])."""
    L = {}
    for size in range(1, 8):
        for S in itertools.combinations(range(7), size):
            mask = sum(1 << i for i in S)
            Sset = set(S)
            if is_indep(Sset):
                L[mask] = float(size)  # G_p(E_m)=m exact
                continue
            comps = components(Sset)
            if use_component_additivity and len(comps) > 1:
                L[mask] = sum(L[sum(1 << i for i in c)] for c in comps)
                continue
            best = 0.0
            if use_block_identity:
                best = max(best, float(size) ** p)
            if use_alpha:
                best = max(best, float(alpha_sub(Sset)))
            if use_K2 and size == 2:
                best = max(best, 2.0 ** p)
            if use_pinching and size > 2:
                for parts in set_partitions(S):
                    if len(parts) >= 2:
                        k = len(parts)
                        tot = 0.0
                        bad = False
                        for part in parts:
                            pm = sum(1 << i for i in part)
                            if pm == mask:
                                bad = True; break
                            tot += L[pm]
                        if not bad:
                            best = max(best, (k ** (p - 1)) * tot)
            L[mask] = best
    return L


def bisect_threshold(lo=0.08, hi=0.15, iters=60):
    for _ in range(iters):
        mid = (lo + hi) / 2
        L = compute_dp(mid)
        if L[(1 << 7) - 1] >= TH7:
            hi = mid
        else:
            lo = mid
    return lo, hi


def main():
    out = {}
    out['matrix_tests'] = matrix_tests()
    print('matrix tests done; any violation:',
          any(not v['all_le_1'] for v in out['matrix_tests']['subadditivity_tests'].values()) or
          any(not v['all_valid'] for v in out['matrix_tests']['pinching_unequal_rank_tests'].values()), flush=True)

    # base exact facts (brute checks)
    alpha_full = alpha_sub(set(range(7)))
    # independent induced subgraphs on C7 are disjoint unions of paths:
    out['bases'] = {
        'alpha(C7)': alpha_full,
        'independent_sets_exact_Gp_m': 'G_p(E_m)=m: m diagonal I_d blocks, all off-diagonal blocks forced 0, norm^p=md, /d=m',
        'K2_exact_Gp_2p': 'block identity gives >=2^p; matrix with all four dxd blocks I_d has singular values 2 (d times), norm^p/d=d 2^p/d=2^p',
        'component_additivity': 'G_p(G disjoint H)=G_p(G)+G_p(H): lower from block diagonal d-reps; upper by tensoring reps to common d=lcm(d1,d2) (norms divide by d)',
    }
    # check component additivity numerically at representation level with random block diag reps? (exact algebra enough)

    # reproduce lead DP values
    vals = {}
    for p in PS:
        L = compute_dp(p)
        vals[str(p)] = {'bound': L[127], 'above_theta': bool(L[127] >= TH7)}
        print('p', p, 'DP bound', L[127], 'theta', TH7, '>=?', L[127] >= TH7, flush=True)
    out['dp_values'] = vals

    # ablations at selected p to see each basis's role
    abl = {}
    for p in [0.1, 0.1238, 0.2, 0.5]:
        abl[str(p)] = {
            'full': compute_dp(p)[127],
            'no_pinching': compute_dp(p, use_pinching=False)[127],
            'no_block_identity': compute_dp(p, use_block_identity=False)[127],
            'no_component_additivity': compute_dp(p, use_component_additivity=False)[127],
            'only_alpha_and_blocks': compute_dp(p, use_pinching=False, use_component_additivity=False)[127],
        }
    out['ablations'] = abl

    # bisection reproduce lead p*
    lo, hi = bisect_threshold(0.08, 0.15, 60)
    out['threshold_bisection'] = {'lo': lo, 'hi': hi, 'mid': (lo + hi) / 2,
                                   'bound_at_mid': compute_dp((lo + hi) / 2)[127],
                                   'lead_reported_threshold': 0.12381835937499999,
                                   'matches_to_1e-5': abs((lo + hi) / 2 - 0.12381835937499999) < 1e-5}
    print('threshold', out['threshold_bisection'], flush=True)
    # independent check of log_7 theta threshold
    out['log7_theta'] = {'value': math.log(TH7) / math.log(7),
                         '7^p_eq_theta_at': math.log(TH7) / math.log(7),
                         'lead_value': 0.6162986960946102}
    # compare lead dp json
    lead1 = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'lead', 'outputs', 'gp_pinching_dp.json')
    lead2 = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'lead', 'outputs', 'gp_pinching_dp2.json')
    comp = {}
    if os.path.exists(lead1):
        with open(lead1) as f:
            d1 = json.load(f)
        diffs = [abs(d1[str(p)]['bound'] - vals[str(p)]['bound']) for p in PS if str(p) in d1]
        comp['lead_dp1_max_diff'] = max(diffs) if diffs else None
    if os.path.exists(lead2):
        with open(lead2) as f:
            d2 = json.load(f)
        diffs2 = [abs(d2[str(p)] - compute_dp(p)[127]) for p in PS if str(p) in d2]
        comp['lead_dp2_max_diff'] = max(diffs2) if diffs2 else None
        comp['lead_dp2_threshold'] = d2.get('threshold')
    out['comparison_to_lead'] = comp
    print('comparison', comp, flush=True)
    if '--out' in sys.argv:
        with open(sys.argv[sys.argv.index('--out') + 1], 'w') as f:
            json.dump(out, f, indent=2)
    print('DONE', flush=True)


if __name__ == '__main__':
    main()
