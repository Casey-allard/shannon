#!/usr/bin/env python3
"""Phase 11: exact t-parametrization max-atom and entropy lower bound for P_2.

t_x = theta^2 p_x; W^{otimes 2} t = 1, sum t = theta^2.  Since W>=0 with
diagonal 1, Wt=1 and t>=0 imply t_x<=1, hence p_x<=theta^{-2} EXACTLY.
For any probability with max atom <=m=theta^{-2}, entropy >= fill formula
-k m ln m - r ln r (k=floor(1/m), r=1-km).
"""
import json
import math
import os

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs')
os.makedirs(OUT, exist_ok=True)
u = 1.0 / (2.0 * math.cos(math.pi / 7.0))
th = 7.0 / (1.0 + 2.0 * u)
m = 1.0 / (th * th)
k = math.floor(1.0 / m)
r = 1.0 - k * m
Hmin = -k * m * math.log(m) - r * math.log(r)
Ln = 2.0 * math.log(th)
target = (17.0 / 16.0) * Ln
out = {
    'u1': u, 'theta': th, 'theta_squared': th * th,
    'M1_exact_theta_inv2': m,
    'max_atom_LP_value_phase10': 0.0908519722822264,
    'difference_LP_minus_exact': 0.0908519722822264 - m,
    'fill_k': k, 'fill_r': r,
    'H_lower_bound': Hmin, 'L_n': Ln, 'seventeen_sixteenths_L_n': target,
    'margin_over_Ln': Hmin - Ln, 'margin_over_17over16Ln': Hmin - target,
    'collision_target_p': 7.0 ** (-4.0 / 3.0),
    'collision_target_t_norm2': th ** 4 * 7.0 ** (-4.0 / 3.0),
    'sampled_p_norm2_phase8': 0.06317315630984954,
    'sampled_t_norm2': th ** 4 * 0.06317315630984954,
    'sampled_minH': 2.8465342631413293,
    'proved': {
        'exact': 't_x<=1 => p_x<=theta^{-2}; max-atom LP attains theta^{-2}; H>=fill(theta^{-2})=2.401648939 > L_n=2ln theta=2.398523775',
        'not_proved': '(17/16)L_n=2.548431511 entropy target and collision bound; no counterexample'},
    'note': '(17/16)*2ln(theta)=2.5484315111, not 2.3985237752; task text values differ.'}
with open(os.path.join(OUT, '01_exact_t_bounds.json'), 'w') as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))
