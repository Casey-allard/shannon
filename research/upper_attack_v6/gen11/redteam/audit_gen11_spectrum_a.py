#!/usr/bin/env python3
"""
Independent Red-Team Audit of Gen 11 Phase A — Track Spectrum (#155: Thm S37 & Thm S38)
+ Deep Red-Team Check: Does Thm S37's witness ALSO satisfy complement-localization M_1(y) - M_1^{(0)}(y) >= 0?!
Single-threaded, prlimit --as=2147483648, <= 90s.
"""
import itertools
import math
import sys
import numpy as np

PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
TH7C = 7.0 / TH7
TH5 = math.sqrt(5.0)

print("===================================================================")
print("1. AUDIT Thm S37(a)-(d): 10-Line All-n Lasserre-2 Collapse + M_1 - M_1^(0) Check")
print("===================================================================")

# 1A. Build exact 1D Lovasz primals x_1 on C_7, C_7^c, C_5
# On C_7: x1(0)=1, x1(+-1)=0, x1(+-2) = 2cos(pi/7) - 1, x1(+-3) = 4cos(pi/7) - 2cos(2pi/7) - 2
a2_c7 = 2.0 * math.cos(PI / 7.0) - 1.0
a3_c7 = 4.0 * math.cos(PI / 7.0) - 2.0 * math.cos(2.0 * PI / 7.0) - 2.0
x1_c7 = np.array([1.0, 0.0, a2_c7, a3_c7, a3_c7, a2_c7, 0.0])
fh_c7 = np.fft.fft(x1_c7).real
assert abs(fh_c7[0] - TH7) < 1e-12 and np.min(fh_c7) >= -1e-12
rho1_c7 = (7.0 / TH7) * float(np.max(x1_c7[1:]))
sig1_c7 = float(np.max(fh_c7[1:]))
assert abs(rho1_c7 - (1.0 + math.cos(2*PI/7)/math.cos(PI/7))) < 1e-12
assert abs(sig1_c7 - (7.0 - TH7) / 2.0) < 1e-12
assert rho1_c7 < 2.0 and sig1_c7 < 2.0

# On C_7^c: edges are {+-2, +-3}, non-edges are {+-1}; x1_c7c(0)=1, x1_c7c(+-1) = (TH7C - 1)/2
x1_c7c = np.array([1.0, (TH7C - 1.0)/2.0, 0.0, 0.0, 0.0, 0.0, (TH7C - 1.0)/2.0])
fh_c7c = np.fft.fft(x1_c7c).real
assert abs(fh_c7c[0] - TH7C) < 1e-12 and np.min(fh_c7c) >= -1e-12
assert abs((7.0 / TH7C) * np.max(x1_c7c[1:]) - sig1_c7) < 1e-12
assert abs(np.max(fh_c7c[1:]) - rho1_c7) < 1e-12

# On C_5: x1(0)=1, x1(+-1)=0, x1(+-2)=(sqrt(5)-1)/2
x1_c5 = np.array([1.0, 0.0, (TH5 - 1.0)/2.0, (TH5 - 1.0)/2.0, 0.0])
fh_c5 = np.fft.fft(x1_c5).real
assert abs(fh_c5[0] - TH5) < 1e-12 and np.min(fh_c5) >= -1e-12

def audit_s37_graph(name, x1_list, edge_sets):
    """Independently build x_2^(n), check exact Fourier formula, build brute-force M_3 AND M_1(y) - M_1^(0)(y)!"""
    dims = [len(x) for x in x1_list]
    N = int(np.prod(dims))
    Vs = [float(np.sum(x)) for x in x1_list]
    V = float(np.prod(Vs))
    gs = []
    for x, d, v in zip(x1_list, dims, Vs):
        g = (d / v) * x.copy(); g[0] = 0.0
        gs.append(g)
    # Build 1 - prod(1 - g_i(u_i)) on the N-grid
    prod_arr = np.ones(dims, dtype=float)
    for ax, g in enumerate(gs):
        sh = [1] * len(dims); sh[ax] = len(g)
        prod_arr *= (1.0 - g).reshape(sh)
    x2 = (V / N) * (1.0 - prod_arr)
    x2[(0,) * len(dims)] = 1.0
    # Check exact edge vanishing
    coords = np.array(list(itertools.product(*[range(d) for d in dims])), dtype=int)
    is_edge = np.ones(N, dtype=bool)
    for ax, E_set in enumerate(edge_sets):
        allowed = np.isin(coords[:, ax], [0] + list(E_set))
        is_edge &= allowed
    is_edge[0] = False
    x2_flat = x2.ravel()
    assert float(np.max(np.abs(x2_flat[is_edge]))) < 1e-15
    assert float(np.min(x2_flat)) >= -1e-15
    # Check exact closed-form FFT
    fh_num = np.fft.fftn(x2).real
    assert abs(fh_num[(0,)*len(dims)] - V) < 1e-11
    assert float(np.min(fh_num)) >= -1e-12
    # Build tilde_x2 and tilde_x3 via Thm S37(a)
    ne_idx = np.where((~is_edge) & (np.arange(N) != 0))[0]
    M = float(np.max(x2_flat[ne_idx]))
    beta = min(1.0, V / (N * M))
    tx2 = beta * x2_flat; tx2[0] = 1.0
    V_tilde = 1.0 + beta * (V - 1.0)
    # Build full brute-force M_3 on {0} U NE (size 1 + |NE|)
    k_ne = len(ne_idx)
    M3 = np.zeros((1 + k_ne, 1 + k_ne), dtype=float)
    M3[0, 0] = 1.0
    M3[0, 1:] = tx2[ne_idx]; M3[1:, 0] = tx2[ne_idx]
    # Fast index lookup for u - v mod dims
    strides = [1] * len(dims)
    for ax in range(len(dims) - 2, -1, -1):
        strides[ax] = strides[ax + 1] * dims[ax + 1]
    strides = np.array(strides, dtype=int)
    c_ne = coords[ne_idx]
    diff_ne = (c_ne[None, :, :] - c_ne[:, None, :]) % np.array(dims, dtype=int)
    diff_idx = diff_ne @ strides
    X3 = (N / (beta * V)) * np.outer(tx2[ne_idx], tx2[ne_idx]) * tx2[diff_idx]
    np.fill_diagonal(X3, tx2[ne_idx])
    M3[1:, 1:] = X3
    ev_m3 = float(np.linalg.eigvalsh(M3)[0])
    assert ev_m3 > 0.0, f"{name}: M3 min eig = {ev_m3} <= 0!"

    # RED-TEAM BONUS CHECK: Does full complement-localization M_1(y) - M_1^(0)(y) >= 0 ALSO hold?!
    # M_1(y) is (1+N) x (1+N) with y_empty = 1, y_{u} = V_tilde/N, y_{u,v} = (V_tilde/N) * tx2(v - u)!
    # M_1^(0)(y) is (1+N) x (1+N) supported on {empty} U {0} U NE, with:
    #   (empty, empty) = y_{0} = V_tilde/N, (empty, 0) = y_{0} = V_tilde/N, (empty, u) = y_{0,u} = (V_tilde/N)*tx2(u),
    #   (0, u) = (V_tilde/N)*tx2(u), (u, v) = (V_tilde/N)*X3(u,v) for u,v in NE, (0,0) = V_tilde/N, and 0 on E!
    diff_all = (coords[None, :, :] - coords[:, None, :]) % np.array(dims, dtype=int)
    idx_all = diff_all @ strides
    M1 = np.zeros((1 + N, 1 + N), dtype=float)
    M1[0, 0] = 1.0
    M1[0, 1:] = V_tilde / N; M1[1:, 0] = V_tilde / N
    M1[1:, 1:] = (V_tilde / N) * tx2[idx_all]
    M1_0 = np.zeros((1 + N, 1 + N), dtype=float)
    M1_0[0, 0] = V_tilde / N
    M1_0[0, 1] = V_tilde / N; M1_0[1, 0] = V_tilde / N; M1_0[1, 1] = V_tilde / N
    M1_0[0, 1 + ne_idx] = (V_tilde / N) * tx2[ne_idx]; M1_0[1 + ne_idx, 0] = M1_0[0, 1 + ne_idx]
    M1_0[1, 1 + ne_idx] = (V_tilde / N) * tx2[ne_idx]; M1_0[1 + ne_idx, 1] = M1_0[1, 1 + ne_idx]
    M1_0[np.ix_(1 + ne_idx, 1 + ne_idx)] = (V_tilde / N) * X3
    ev_comp = float(np.linalg.eigvalsh(M1 - M1_0)[0])
    print(f"  [PASS] {name:12s} (M3 {1+k_ne:3d}x{1+k_ne:3d}): val={V_tilde:8.4f}, min_eig(M3)={ev_m3:+.4e} > 0, min_eig(M1-M1^(0))={ev_comp:+.4e}")
    return V_tilde, ev_m3, ev_comp

audit_s37_graph("C_7^1", [x1_c7], [{1, 6}])
audit_s37_graph("C_7^2", [x1_c7, x1_c7], [{1, 6}, {1, 6}])
audit_s37_graph("C_7^3", [x1_c7]*3, [{1, 6}]*3)
audit_s37_graph("C_5^2", [x1_c5, x1_c5], [{1, 4}, {1, 4}])
audit_s37_graph("C_7^c", [x1_c7c], [{2, 3, 4, 5}])
audit_s37_graph("C_7 x C_7^c", [x1_c7, x1_c7c], [{1, 6}, {2, 3, 4, 5}])

# 1B. Check Prop S37(d) on C_7^1: Q_{(a,b),(c,d)} = G_{ac}G_{ad}G_{bc}G_{bd} fails PSD!
G7 = np.zeros((7, 7))
for i in range(7):
    for j in range(7):
        G7[i, j] = (7.0 / TH7) * x1_c7[(j - i) % 7]
pairs7 = [(a, b) for a in range(7) for b in range(a + 1, 7) if min((b - a) % 7, (a - b) % 7) >= 2]
Q7 = np.array([[G7[a, c] * G7[a, d] * G7[b, c] * G7[b, d] for (c, d) in pairs7] for (a, b) in pairs7])
ev_q7 = float(np.linalg.eigvalsh(Q7)[0])
assert abs(ev_q7 - (-1.085342)) < 1e-5
print(f"  [PASS] Prop S37(d): 4-point Hadamard Q on C_7 ({len(pairs7)} pairs) min_eig = {ev_q7:.6f} < 0!")


print("\n===================================================================")
print("2. AUDIT Thm S38(a): Complete 512/1,024-Rule 3-Tensor Classification")
print("===================================================================")

# Signatures (r12, r13, r23) in {'=', '~', '!'}^3
# Realizable non-diagonal signatures on C_7 (no K_3, i.e., no ('~','~','~')) and general (with K_3):
# Legal signatures must obey equality transitivity (if r12='=' then r13==r23, etc.):
all_sigs = []
for r12, r13, r23 in itertools.product(['=', '~', '!'], repeat=3):
    if r12 == '=' and r13 != r23: continue
    if r13 == '=' and r12 != r23: continue
    if r23 == '=' and r12 != r13: continue
    all_sigs.append((r12, r13, r23))
assert len(all_sigs) == 15  # (=,=,=), 4 forbidden, 9 non-K3, 1 K3
forb = {('!', '!', '!'), ('!', '!', '='), ('!', '=', '!'), ('=', '!', '!')}
cand_c7 = [s for s in all_sigs if s != ('=', '=', '=') and s not in forb and s != ('~', '~', '~')]
cand_gen = [s for s in all_sigs if s != ('=', '=', '=') and s not in forb]
assert len(cand_c7) == 9 and len(cand_gen) == 10

def compose_rel(a, b):
    if a == '!' or b == '!': return '!'
    if a == '=' and b == '=': return '='
    return '~'
def compose_sig(s1, s2):
    return (compose_rel(s1[0], s2[0]), compose_rel(s1[1], s2[1]), compose_rel(s1[2], s2[2]))

# Exhaustive check of ALL 2^9 = 512 rules on C_7 and 2^10 = 1,024 rules general!
for label, cands in [("C_7 (512 rules)", cand_c7), ("General (1,024 rules)", cand_gen)]:
    n_c = len(cands)
    closed_rules = []
    fail_m2 = 0; fail_m3 = 0; fail_hi = 0
    for mask in range(1 << n_c):
        S = {('=', '=', '=')} | {cands[i] for i in range(n_c) if (mask >> i) & 1}
        # Compute S^2, S^3, ... until closure
        S2 = {compose_sig(a, b) for a in S for b in S}
        if S2 & forb:
            fail_m2 += 1; continue
        S3 = {compose_sig(a, b) for a in S2 for b in S}
        if S3 & forb:
            fail_m3 += 1; continue
        cur = set(S3)
        while True:
            nxt = cur | {compose_sig(a, b) for a in cur for b in S}
            if nxt == cur: break
            cur = nxt
        if cur & forb:
            fail_hi += 1
        else:
            closed_rules.append(S)
    # Check maximal closed rules!
    max_rules = [R for R in closed_rules if not any(R < R2 for R2 in closed_rules)]
    assert len(max_rules) == 3, f"{label}: expected 3 maximal rules, got {len(max_rules)}"
    print(f"  [PASS] {label}: unsound={fail_m2+fail_m3+fail_hi} (m=2: {fail_m2}, m=3: {fail_m3}, m>=4: {fail_hi}), closed={len(closed_rules)}, maximal={len(max_rules)}!")
    if n_c == 9:
        assert fail_m2 == 352 and fail_m3 == 8 and fail_hi == 0 and len(closed_rules) == 152
    else:
        assert fail_m2 == 704 and fail_m3 == 16 and fail_hi == 0 and len(closed_rules) == 304

# Verify explicit C_7^2 & C_7^3 witnesses!
def c7_rel(a, b):
    if a == b: return '='
    return '~' if min((a - b) % 7, (b - a) % 7) == 1 else '!'
def prod_rel(u, v):
    if u == v: return '='
    return '~' if all(c7_rel(a, b) in ('=', '~') for a, b in zip(u, v)) else '!'

w2 = [(0, 0), (1, 3), (3, 1)]
assert all(prod_rel(w2[i], w2[j]) == '!' for i in range(3) for j in range(i + 1, 3))
assert (c7_rel(0, 1), c7_rel(0, 3), c7_rel(1, 3)) == ('~', '!', '!')
assert (c7_rel(0, 3), c7_rel(0, 1), c7_rel(3, 1)) == ('!', '~', '!')

w3 = [(0, 1, 0), (2, 0, 1), (1, 2, 2)]
assert all(prod_rel(w3[i], w3[j]) == '!' for i in range(3) for j in range(i + 1, 3))
for coord in range(3):
    sig = (c7_rel(w3[0][coord], w3[1][coord]), c7_rel(w3[0][coord], w3[2][coord]), c7_rel(w3[1][coord], w3[2][coord]))
    assert sig.count('~') == 2 and sig.count('!') == 1
print("  [PASS] Thm S38(a) witnesses {(0,0),(1,3),(3,1)} in C_7^2 & {(0,1,0),(2,0,1),(1,2,2)} in C_7^3 exact!")

print("\nALL INDEPENDENT GEN 11 PHASE A (SPECTRUM) AUDITS COMPLETED (EXIT 0)!")
