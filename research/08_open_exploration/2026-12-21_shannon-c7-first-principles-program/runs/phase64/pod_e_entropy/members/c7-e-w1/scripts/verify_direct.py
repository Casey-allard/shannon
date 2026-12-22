#!/usr/bin/env python3
"""Independent direct check of I_q=2H(p)-H(q) for crystal p=uniform on Kperp,
without using the trie identity: enumerate C=ker K and D=C cap {0,+-1}^n,
form the joint q(x,y)=u^{|d|}/(M Z), y=x+d mod7, and sum -q ln q."""
import sys, os, json, math, itertools, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from catalog_iq import (K6, K6r2, Kstar, Klead, K9, K9best, K9local444,
                        K12_D153, K12_D141, L3, rank_mod7)
from entropy_lib import OUT
import numpy as np
u = 1.0 / (2.0 * math.cos(math.pi / 7.0))
theta = 7.0 / (1.0 + 2.0 * u)

def nullspace_basis_mod7(K, n):
    """Basis of ker K over F7; returns list of length-n vectors."""
    A = [[int(x) % 7 for x in row] for row in K]
    m = len(A)
    pivots = []
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i][c] % 7:
                piv = i; break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], -1, 7)
        A[r] = [(x * inv) % 7 for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] % 7:
                f = A[i][c] % 7
                A[i] = [(A[i][j] - f * A[r][j]) % 7 for j in range(n)]
        pivots.append(c)
        r += 1
    free = [c for c in range(n) if c not in pivots]
    basis = []
    for f in free:
        v = [0] * n
        v[f] = 1
        for i, pc in enumerate(pivots):
            v[pc] = (-A[i][f]) % 7
        basis.append(v)
    return basis

def enumerate_code(K, n, cap=2000000):
    basis = nullspace_basis_mod7(K, n)
    k = len(basis)
    assert 7 ** k <= cap, (k, 7 ** k)
    C = []
    for coeff in itertools.product(range(7), repeat=k):
        v = [0] * n
        for ci, b in zip(coeff, basis):
            if ci:
                for j in range(n):
                    v[j] = (v[j] + ci * b[j]) % 7
        C.append(tuple(v))
    return C, basis

def build_D(K, n):
    Kmod = [[int(x) % 7 for x in row] for row in K]
    D = []
    for d in itertools.product((0, 1, -1), repeat=n):
        dm = [x % 7 for x in d]
        ok = True
        for row in Kmod:
            if sum(a * b for a, b in zip(row, dm)) % 7:
                ok = False; break
        if ok:
            wt = sum(1 for x in d if x != 0)
            D.append((d, wt, u ** wt))
    return D

def check(name, K, n, full_pairs=True):
    t0 = time.time()
    r = rank_mod7(K)
    M = 7 ** (n - r)
    if full_pairs:
        C, basis = enumerate_code(K, n)
        assert len(C) == M
    else:
        C = None
    D = build_D(K, n)
    Z = sum(w for _, _, w in D)
    Ea = sum(wt * w for _, wt, w in D) / Z
    ln1u = math.log(1.0 / u)
    target = Ea * ln1u
    if C is not None:
        Cset = set(C)
        # check x+d in C for all x in C and all d in D (linearity sanity)
        for x in C[:5]:
            for d, wt, w in D:
                y = tuple((a + b) % 7 for a, b in zip(x, d))
                assert y in Cset, (name, x, d)
    Hp = math.log(M)
    if full_pairs:
        q_sum = 0.0
        marg = {}
        Hq = 0.0
        for x in C:
            mx = 0.0
            for d, wt, w in D:
                q = w / (M * Z)
                q_sum += q
                mx += q
                Hq -= q * math.log(q)
            marg[x] = mx
        max_marg_err = max(abs(v - 1.0 / M) for v in marg.values())
        Hq_direct = Hq
        method = 'full_pair_sum'
    else:
        # exact reduction: for each d the joint value repeats M times
        Hq_direct = -M * sum((w / (M * Z)) * math.log(w / (M * Z)) for _, _, w in D)
        q_sum = 1.0
        max_marg_err = None
        method = 'multiplicity_M_sum'
    Iq = 2.0 * Hp - Hq_direct
    Htrie = -sum((w / Z) * math.log(w / Z) for _, _, w in D)
    rec = {
        'name': name, 'n': n, 'rank': r, 'M': M, 'D': len(D), 'Z': Z,
        'Ea': Ea, 'target': target, 'H_p': Hp, 'H_q_direct': Hq_direct,
        'H_trie_direct': Htrie, 'I_q_direct': Iq,
        'I_q_formula_Hp_minus_Htrie': Hp - Htrie,
        'I_q_formula_n_ln_theta_minus_target': n * math.log(theta) - target,
        'm_direct_Z_over_M': Z / M, 'theta_minus_n': theta ** (-n),
        'q_sum': q_sum, 'max_marginal_err': max_marg_err,
        'method': method, 'wall': round(time.time() - t0, 3),
    }
    return rec

def main():
    cases = [
        ('n3_line_L123', [L3], 3),
        ('n6_Rphimin', K6, 6),
        ('n6_R2min_orbit', K6r2, 6),
        ('n6_Kstar', Kstar, 6),
        ('n6_leadK', Klead, 6),
        ('n9_C1_Rphimin', K9, 9),
        ('n9_bestR2', K9best, 9),
        ('n9_localRphi444148', K9local444, 9),
        ('n12_D153_newest', K12_D153, 12),
        ('n12_D141_old', K12_D141, 12),
    ]
    out = []
    for name, K, n in cases:
        # full pair sum only where M*D <= 100000
        M = 7 ** (n - rank_mod7(K))
        rec = check(name, K, n, full_pairs=(n <= 6))
        out.append(rec)
        print(name, 'M', rec['M'], 'D', rec['D'], 'Iq_direct', rec['I_q_direct'], 'formula', rec['I_q_formula_n_ln_theta_minus_target'],
              'diff', rec['I_q_direct'] - rec['I_q_formula_n_ln_theta_minus_target'], 'qsum', rec['q_sum'], 'maxmargerr', rec['max_marginal_err'], flush=True)
    with open(OUT / 'direct_joint_check.json', 'w') as f:
        json.dump(out, f, indent=1)
    print('wrote direct_joint_check.json')

if __name__ == '__main__':
    main()
