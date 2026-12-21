#!/usr/bin/env python3
"""Phase 5: quantitative lower bounds on a constant C in H3 and obstruction data.

If rho2(G boxtimes H) <= C rho2(G) rho2(H) holds for all G,H with one constant C, then:
 (a) C >= rho2(G^2)/rho2(G)^2 >= alpha(G^2)/rho2(G)^2 for every G.
 (b) Iterating on G: rho2(G^n) <= C^{n-1} rho2(G)^n; with alpha(G^n) <= rho2(G^n),
     alpha(G^n)^{1/n} <= C^{(n-1)/n} rho2(G) -> C rho2(G),
     hence Theta(G) <= C rho2(G), i.e. C >= Theta(G)/rho2(G) for every G.
"""
import json
import math
import os

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs')
os.makedirs(OUT, exist_ok=True)

THETA7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
# recorded values (Phase 1-4)
rhoQ_ub = 4.00657  # Phase-4 lead/w1 upper bound for rho2(Q)
alphaQ2_lb = 21
alphaQ3_lb = 84
alphaC5sq = 5
rhoC5 = 2.0

out = {}
out['forced_C_lower_bounds'] = {
    'from_C5_squared': {
        'formula': 'alpha(C5^2)/rho2(C5)^2 = 5/4',
        'value': 1.25,
        'evidence': 'rho2(C5)=2 exact/solver; alpha(C5^2)=5 exact'},
    'from_Q_squared': {
        'formula': 'alpha(Q^2)/rho2(Q)^2 >= 21/(4.00657^2)',
        'value': 21.0 / (rhoQ_ub ** 2),
        'evidence': 'alpha(Q^2)>=21 (Phase3), rho2(Q)<=4.00657 (Phase4 w1/lead)'},
    'from_Q_cubed_induction': {
        'formula': '(alpha(Q^3)/rho2(Q)^3)^(1/2) >= (84/4.00657^3)^(1/2)',
        'value': math.sqrt(84.0 / (rhoQ_ub ** 3)),
        'evidence': 'alpha(Q^3)>=84 recorded; weaker than Q^2 bound'},
    'from_Theta_over_rho_Q': {
        'formula': 'Theta(Q)/rho2(Q) >= sqrt(21)/rho2(Q) >= sqrt(21)/4.00657',
        'value': math.sqrt(21.0) / rhoQ_ub,
        'evidence': 'Theta(Q)>=sqrt(alpha(Q^2))>=sqrt(21)'},
    'from_Theta_over_rho_C5': {
        'formula': 'Theta(C5)/rho2(C5)=sqrt(5)/2',
        'value': math.sqrt(5.0) / 2.0,
        'evidence': 'Theta(C5)=sqrt5, rho2(C5)=2'},
    'from_C5_quartic_induction': {
        'formula': '(alpha(C5^4)/rho2(C5)^4)^(1/3)=(25/16)^(1/3)',
        'value': (25.0 / 16.0) ** (1.0 / 3.0),
        'evidence': 'alpha(C5^4)=25, rho2(C5)=2; weaker than 5/4'},
}
# d = theta / rho2 data recorded in Phase1 + Q
d_data = {
    'C5': math.sqrt(5) / 2.0,
    'C7': THETA7 / 3.0,
    'G27': 9.0 / 6.0,
    'Q(theta/rho2_ub)': 5.216754752740535 / rhoQ_ub,
    'C7sq(theta/rho2_ub)': (THETA7 ** 2) / 10.014761948714701,
    'Paley13_phase1': 1.2019,
    'Paley17_phase1': 1.3744,
    'Paley29_phase1': 1.3450,
    'Mycielski_comp_M0': 2.236068 / 2.0,
    'Mycielski_comp_M1': 2.399708 / 2.0,
    'Mycielski_comp_M2': 2.529419 / 2.0,
    'Mycielski_comp_M3': 2.638749 / 2.0,
}
out['theta_over_rho2_data'] = d_data
out['obstructions'] = {
    'marginal_method_tightness': (
        'The marginal/fiber proof gives C(G,H)=min(|G|/rho_G,|H|/rho_H)<=min(|G|,|H|); '
        'this is unbounded over graph pairs (e.g. complete graphs K_n have n/rho(K_n)=n), '
        'so it does not give a constant H3. It does prove H3 with linear size-dependent C.'),
    'theta_comparator': (
        'R(G,H)<=d(G)d(H), d(G)=theta(G)/rho2(G). Computed d reaches 1.5 at G27, '
        '1.374 at Paley17, 1.345 at Paley29, ~1.302 for Q, and increases along '
        'Mycielski complements 1.118..1.319 (Phase1). No universal bound on d is proved; '
        'if sup_G d(G)=infinity, this comparator cannot bound R by a constant.'),
    'necessary_condition_constant_H3': (
        'Constant-C H3 implies sup_G Theta(G)/rho2(G) <= C. Hence any graph family with '
        'Theta(G)/rho2(G) -> infinity refutes finite-constant H3. No such family proved here; '
        'Q gives only >=1.143 (Theta(Q)>=sqrt21, rho2(Q)<=4.00657).'),
    'falsifier_family': (
        'An explicit family G_k with Theta(G_k)/rho2(G_k)->infinity (e.g. alpha=2, rho2=2, '
        'Theta growing) would refute finite constant C. Mycielski complements have '
        'alpha=rho2=2 and theta 2.236->2.639 for k=0..3; Theta growth unknown.'),
}
with open(os.path.join(OUT, '02_obstruction_data.json'), 'w') as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))
