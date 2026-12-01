#!/usr/bin/env python3
"""Verify Gen 3 Phase A constants:
1. Exact 50 B_5-orbits (30 with x_5=0) for (13,8) Zonotope B&B.
2. Exact Theorem G5 active-line integer upper bounds u_tau for (13,8) MacWilliams CP-SAT.
3. Exact Theorem G6 2-slice eigenvalue sanity check on C5^2, C7^1, and S5_lin (k=4->5).
"""
import math, itertools

pi = math.pi
theta7 = 7 * math.cos(pi / 7) / (1 + math.cos(pi / 7))
c1_7 = 1.0 / (2 * math.cos(pi / 7))
gamma1 = 2 * math.cos(pi / 7) - 1
gamma2 = 1 - gamma1 ** 2

# 1. Exact B_5-orbits in F_7^5 \ {0, +-1}^5
all_orbs_5 = list(itertools.combinations_with_replacement(range(4), 5))
non_edge_orbs_5 = [o for o in all_orbs_5 if max(o) >= 2]
hyp_orbs_5 = [o for o in non_edge_orbs_5 if o[0] == 0]
print(f"B_5-orbits: total={len(all_orbs_5)}, non-edge={len(non_edge_orbs_5)}, in hyperplane x_5=0={len(hyp_orbs_5)}")

# 2. Exact Theorem G5 integer upper bounds u_tau on active line types for (13, 8)
d = 13
slack = (theta7 ** 13) / (7 ** 8) - 1.0
cyc_orbs = []
seen = set()
for n0 in range(d + 1):
    for n1 in range(d - n0 + 1):
        for n2 in range(d - n0 - n1 + 1):
            n3 = d - n0 - n1 - n2
            rep = min((n0,n1,n2,n3), (n0,n3,n1,n2), (n0,n2,n3,n1))
            if rep not in seen:
                seen.add(rep)
                cyc_orbs.append(rep)

forb = 0; small_u = 0; act_tot = 0
u_hist = {}
for (n0, n1, n2, n3) in cyc_orbs:
    if n0 == d: continue
    c = 0.0
    for (a1, a2, a3) in [(n1,n2,n3), (n3,n1,n2), (n2,n3,n1)]:
        if a3 == 0:
            c += 2.0 * (gamma1 ** a1) * (gamma2 ** a2)
    if c > 0:
        act_tot += 1
        u = int(math.floor(slack / c + 1e-12))
        if u == 0:
            forb += 1
        elif u <= 10:
            small_u += 1
            u_hist[u] = u_hist.get(u, 0) + 1
print(f"(13,8) active cyclic types: total={act_tot}, u=0 (forbidden)={forb}, 1<=u<=10={small_u}, hist(1..10)={dict(sorted(u_hist.items()))}")

# 3. Theorem G6 exact algebraic identities
print(f"2*c1_7 = {2*c1_7:.10f}, (1+2*c1_7)*theta7 = {(1+2*c1_7)*theta7:.10f}")
c1_5 = 1.0 / (2 * math.cos(pi / 5))
print(f"2*c1_5 = {2*c1_5:.10f}, (1+2*c1_5)*sqrt(5) = {(1+2*c1_5)*math.sqrt(5):.10f}")
# Check S5_lin k=4->5: |V_t|=49 independent, theta(G_U4)=106.231
th_u4 = 106.231
th_2c1_49 = 49 * (1 + 2 * c1_7)
print(f"S5_lin k=4->5: theta_2c1(Kbar_98) = {th_2c1_49:.6f}, ratio to theta(G_U4) = {th_2c1_49/th_u4:.6f}, log_gap = {math.log(th_u4/th_2c1_49):.6f} (exact step 4->5 gap = 0.02715)")
