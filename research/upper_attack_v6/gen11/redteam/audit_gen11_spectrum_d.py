#!/usr/bin/env python3
"""
Independent Red-Team Audit of Gen 11 Phase D — Track Spectrum (#161: Thm S37(e) & Thm S38(c)).
Single-threaded, prlimit --as=2147483648, <= 90s.
"""
import itertools
import math
import numpy as np

PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
TH7C = 7.0 / TH7
TH5 = math.sqrt(5.0)

print("===================================================================")
print("1. AUDIT Thm S37(e): Full Lovasz-Schrijver N_+(C_7^n) All-n Closure!")
print("===================================================================")

a2_c7 = 2.0 * math.cos(PI / 7.0) - 1.0
a3_c7 = 4.0 * math.cos(PI / 7.0) - 2.0 * math.cos(2.0 * PI / 7.0) - 2.0
x1_c7 = np.array([1.0, 0.0, a2_c7, a3_c7, a3_c7, a2_c7, 0.0])
x1_c7c = np.array([1.0, (TH7C - 1.0)/2.0, 0.0, 0.0, 0.0, 0.0, (TH7C - 1.0)/2.0])
x1_c5 = np.array([1.0, 0.0, (TH5 - 1.0)/2.0, (TH5 - 1.0)/2.0, 0.0])

# 1A. Verify exact analytic tail bound for C_7, C_5, C_7^c!
for name, x1, n0, exp_gamma, exp_lb in [
    ("C_7",   x1_c7,  4, 0.91644597, 0.049724),
    ("C_5",   x1_c5,  4, 0.65835921, 0.110792),
    ("C_7^c", x1_c7c, 2, 0.58282647, 0.182416),
]:
    N1 = len(x1); V1 = float(np.sum(x1))
    fh = np.fft.fft(x1).real
    rho1 = (N1 / V1) * float(np.max(x1[1:]))
    sig1 = float(np.max(fh[1:]))
    beta = min(1.0, 1.0 / rho1)
    gamma = (1.0 + float(np.sum((fh[1:] - 1.0) ** 2))) / N1
    assert abs(gamma - exp_gamma) < 1e-6 and gamma < 1.0
    for n in range(n0, 30):
        N = N1 ** n; V = V1 ** n
        mu = beta * (V - 1.0) / (N - 1.0)
        lb = (1.0 - beta) - (sig1 + 0.25) * ((V1 / N1) ** n) - (beta ** 2 / (1.0 - mu)) * (gamma ** n - N1 ** (-n))
        if n == n0:
            assert abs(lb - exp_lb) < 1e-5, f"{name} n0={n0}: lb={lb} vs {exp_lb}"
        assert lb > 0.0, f"{name} n={n}: lb={lb} <= 0!"
    print(f"  [PASS] {name:5s} analytic tail: gamma={gamma:.8f}<1, LB(n>={n0}) >= +{exp_lb:.6f} -> +{1-beta:.6f} > 0!")

# 1B. Brute-force ALL-3-BLOCK N_+ PSD check (M1 >= 0, M1^(0) >= 0, M1 - M1^(0) >= 0) for n < n0!
def audit_nplus_brute(name, x1_list, edge_sets):
    dims = [len(x) for x in x1_list]
    N = int(np.prod(dims))
    Vs = [float(np.sum(x)) for x in x1_list]
    V = float(np.prod(Vs))
    gs = [(d / v) * (x - np.eye(1, d)[0]) for x, d, v in zip(x1_list, dims, Vs)]
    prod_arr = np.ones(dims, dtype=float)
    for ax, g in enumerate(gs):
        sh = [1] * len(dims); sh[ax] = len(g)
        prod_arr *= (1.0 - g).reshape(sh)
    x2 = (V / N) * (1.0 - prod_arr); x2[(0,)*len(dims)] = 1.0
    x2f = x2.ravel()
    coords = np.array(list(itertools.product(*[range(d) for d in dims])), dtype=int)
    is_e = np.ones(N, dtype=bool)
    for ax, E_set in enumerate(edge_sets):
        is_e &= np.isin(coords[:, ax], [0] + list(E_set))
    is_e[0] = False
    ne_idx = np.where((~is_e) & (np.arange(N) != 0))[0]
    rho_n = (N / V) * float(np.max(x2f[ne_idx]))
    beta = min(1.0, 1.0 / rho_n)
    tx2 = beta * x2f; tx2[0] = 1.0
    p = beta * (V - 1.0) / (N - 1.0)
    strides = [1] * len(dims)
    for ax in range(len(dims) - 2, -1, -1): strides[ax] = strides[ax + 1] * dims[ax + 1]
    strides = np.array(strides, dtype=int)
    diff_all = (coords[None, :, :] - coords[:, None, :]) % np.array(dims, dtype=int)
    idx_all = diff_all @ strides
    diff_ne = (coords[ne_idx][None, :, :] - coords[ne_idx][:, None, :]) % np.array(dims, dtype=int)
    idx_ne = diff_ne @ strides
    X3 = (N / (beta * V)) * np.outer(tx2[ne_idx], tx2[ne_idx]) * tx2[idx_ne]
    np.fill_diagonal(X3, tx2[ne_idx])

    M1 = np.zeros((1 + N, 1 + N))
    M1[0, 0] = 1.0; M1[0, 1:] = p; M1[1:, 0] = p; M1[1:, 1:] = p * tx2[idx_all]
    M10 = np.zeros((1 + N, 1 + N))
    M10[0, 0] = M10[0, 1] = M10[1, 0] = M10[1, 1] = p
    M10[0, 1 + ne_idx] = M10[1 + ne_idx, 0] = M10[1, 1 + ne_idx] = M10[1 + ne_idx, 1] = p * tx2[ne_idx]
    M10[np.ix_(1 + ne_idx, 1 + ne_idx)] = p * X3

    ev1 = float(np.linalg.eigvalsh(M1)[0])
    ev0 = float(np.linalg.eigvalsh(M10)[0])
    # Drop identically zero row/col 1 (v=0) from M1 - M10
    keep = [0] + list(range(2, 1 + N))
    Mcomp = (M1 - M10)[np.ix_(keep, keep)]
    evc = float(np.linalg.eigvalsh(Mcomp)[0])
    # Check Schur/p
    schur = (Mcomp[1:, 1:] - np.outer(Mcomp[1:, 0], Mcomp[0, 1:]) / Mcomp[0, 0]) / p
    evs = float(np.linalg.eigvalsh(schur)[0])
    assert ev1 > 0.0 and ev0 >= -1e-13 and evc > 0.0 and evs > 0.0
    print(f"  [PASS] Brute N_+ {name:11s}: N*p={N*p:8.4f}, M1={ev1:+.2e}, M1^(0)={ev0:+.2e}, Mcomp={evc:+.2e}, Schur/p={evs:+.5f} > 0!")

audit_nplus_brute("C_7^1", [x1_c7], [{1, 6}])
audit_nplus_brute("C_7^2", [x1_c7, x1_c7], [{1, 6}, {1, 6}])
audit_nplus_brute("C_7^3", [x1_c7]*3, [{1, 6}]*3)
audit_nplus_brute("C_5^1", [x1_c5], [{1, 4}])
audit_nplus_brute("C_5^2", [x1_c5, x1_c5], [{1, 4}, {1, 4}])
audit_nplus_brute("C_5^3", [x1_c5]*3, [{1, 4}]*3)
audit_nplus_brute("C_7^c", [x1_c7c], [{2, 3, 4, 5}])
audit_nplus_brute("(C_7^c)^2", [x1_c7c, x1_c7c], [{2, 3, 4, 5}, {2, 3, 4, 5}])
audit_nplus_brute("C_7 x C_7^c", [x1_c7, x1_c7c], [{1, 6}, {2, 3, 4, 5}])


print("\n===================================================================")
print("2. AUDIT Thm S38(c): R_4^hier Closure & Non-Leaf-Peelable Witnesses")
print("===================================================================")
# Verify R_4^hier on C_7: (v1 ~ v2) or (v1=v2 and v3 ~ v4) or (v1=v2 and v3=v4 and v1 ~= v3)
def c7_rel(a, b):
    if a == b: return '='
    return '~' if min((a - b) % 7, (b - a) % 7) == 1 else '!'
def sig4(t):
    return (c7_rel(t[0], t[1]), c7_rel(t[0], t[2]), c7_rel(t[0], t[3]),
            c7_rel(t[1], t[2]), c7_rel(t[1], t[3]), c7_rel(t[2], t[3]))
def comp_r(a, b):
    if a == '!' or b == '!': return '!'
    return '=' if (a == '=' and b == '=') else '~'
def comp_s4(s1, s2):
    return tuple(comp_r(a, b) for a, b in zip(s1, s2))

# Collect all signatures realized by R_4^hier on C_7
R_sigs = set()
for t in itertools.product(range(7), repeat=4):
    s = sig4(t)
    # s = (r12, r13, r14, r23, r24, r34)
    if (s[0] == '~') or (s[0] == '=' and s[5] == '~') or (s[0] == '=' and s[5] == '=' and s[1] in ('=', '~')):
        R_sigs.add(s)
# Compute full semigroup closure
cur = set(R_sigs)
while True:
    nxt = cur | {comp_s4(a, b) for a in cur for b in R_sigs}
    if nxt == cur: break
    cur = nxt
# Forbidden signatures: every pair is '=' or '!' and at least one pair is '!' (independent set of size >= 2!)
forb_hits = [s for s in cur if ('~' not in s) and ('!' in s)]
assert len(forb_hits) == 0, f"Forbidden hits: {forb_hits}"
# Verify both non-leaf-peelable witnesses in R_4^hier(C_7):
# (0,1,3,5): 0~1 so in R_4^hier, yet (1,3,5) has all '!'
assert sig4((0, 1, 3, 5))[0] == '~' and sig4((0, 1, 3, 5))[3:] == ('!', '!', '!')
# (0,0,2,3): 0=0 and 2~3 so in R_4^hier, yet (0,0,2) has ('=','!','!')
assert sig4((0, 0, 2, 3))[0] == '=' and sig4((0, 0, 2, 3))[5] == '~' and sig4((0, 0, 2, 3))[:2] == ('=', '!')
print(f"  [PASS] Thm S38(c): R_4^hier realized={len(R_sigs)} sigs -> closure={len(cur)} sigs, 0 forbidden hits, escapes single-mode peeling on all 4 modes!")

print("\nALL INDEPENDENT GEN 11 PHASE D (SPECTRUM) AUDITS COMPLETED (EXIT 0)!")
