#!/usr/bin/env python3
"""Phase 5: dimension-dependent H3 upper bound for rho_2.

Theorem. For nonempty finite graphs G,H,
  rho_2(G boxtimes H) <= C(G,H) * rho_2(G) * rho_2(H),
  C(G,H) = min( |V(G)|/rho_2(G), |V(H)|/rho_2(H) )
         <= min(|V(G)|, |V(H)|).
Proof: for feasible degree-4 pseudoexpectation mu on G boxtimes H, fix v in V(H);
nu_v(S)=mu(S x {v}) is feasible on G, with objective a_v <= rho_2(G). Similarly
eta_u on H with b_u <= rho_2(H). Summing a_v over v gives the product objective
O <= |V(H)| rho_2(G), and summing b_u gives O <= |V(G)| rho_2(H).
"""
import json
import math
import os

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs')
os.makedirs(OUT, exist_ok=True)

THETA7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
# recorded exact/solver values used as references
graphs = {
    'C5': dict(n=5, alpha=2, rho2=2.0, theta=math.sqrt(5)),
    'C7': dict(n=7, alpha=3, rho2=3.0, theta=THETA7),
    'C5sq': dict(n=25, alpha=5, rho2=5.0, theta=5.0),
    'C7sq': dict(n=49, alpha=10, rho2_lb=10.006281876191439,
                 rho2_ub=10.014761948714701, theta=THETA7 ** 2),
    'G27': dict(n=27, alpha=6, rho2=6.0000000004, theta=9.0000000009),
    'Q': dict(n=49, alpha=4, rho2_ub=4.00657, theta=5.216754752740535),
}

# pairs and measured R where available
pairs = [
    ('C5', 'C5', 1.25, 'exact alpha=theta=5 sandwich / rho(C5)=2'),
    ('C5', 'C7', 7.0 / 6.0, 'rho(C5 x C7)=7 exact; rho(C5)*rho(C7)=6'),
    ('C7', 'C7', None, 'R in [10/9, theta^2/9=1.22299]'),
    ('C5sq', 'C5sq', 1.0, 'C5^2 perfect-like: rho=5, rho(C5^4)=25 exact'),
    ('Q', 'Q', 21.0 / (4.00657 ** 2), 'alpha(Q^2)>=21, rho_2(Q)<=4.00657'),
]

out = {'theorem': 'rho_2(G boxtimes H) <= min(|V(G)|/rho_2(G), |V(H)|/rho_2(H)) rho_2(G) rho_2(H)',
       'corollary': 'C <= min(|V(G)|, |V(H)|) because rho_2 >= alpha >= 1',
       'graphs': graphs, 'pair_table': []}
for g, h, R, note in pairs:
    dg, dh = graphs[g], graphs[h]
    # valid upper constants using alpha lower bounds (always certified) and rho where exact
    C_alpha = min(dg['n'] / dg['alpha'], dh['n'] / dh['alpha'])
    # if rho2 exact given use it; else use alpha lower bound
    def rho_lb(d):
        return d.get('rho2', d.get('rho2_lb', d['alpha']))
    C_rho_lb = min(dg['n'] / rho_lb(dg), dh['n'] / rho_lb(dh))
    out['pair_table'].append(dict(G=g, H=h, R_measured=R,
                                  C_valid_using_alpha=C_alpha,
                                  C_valid_using_known_rho_lower=C_rho_lb,
                                  note=note))
    print(g, h, 'C_alpha', C_alpha, 'C_rho_lb', C_rho_lb, 'R', R)
with open(os.path.join(OUT, '01_h3_dim_bound.json'), 'w') as f:
    json.dump(out, f, indent=2)
