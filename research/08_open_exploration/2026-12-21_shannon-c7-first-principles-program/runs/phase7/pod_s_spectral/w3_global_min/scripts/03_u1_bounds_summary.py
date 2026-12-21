#!/usr/bin/env python3
"""Assemble Phase7 summary: analytic uniform-code bound, face sampling, s>u1 candidates."""
import json
import math
import os

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs')
u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
th = 7.0 / (1.0 + 2.0 * u1)
const = ((2.0 / 3.0) * math.log(7.0) - math.log(th)) / math.log(th)
floor = (17.0 / 16.0) * math.log(th)
with open(os.path.join(OUT, '02_face_search.json')) as f:
    fs = json.load(f)
out = {
    'u1': u1, 'theta': th, 'beta_target': 1.0 / 16.0,
    'rate_bound': 'k/n <= 1/3 by Alon-Furedi on P(m)=prod_j((m.g_j)^2-9); degree 2n >= 6k',
    'uniform_code_R_lower_analytic': const,
    'uniform_code_R_lower_note': 'R >= ((2/3)ln7 - ln theta)/ln theta since I_q <= n ln theta',
    'target_margin': const - 1.0 / 16.0,
    'entropy_floor_17over16_ln_theta_per_n': floor,
    'hyperplane_n3_HoverN': math.log(49.0) / 3.0,
    'hyperplane_n3_R': fs['hyperplane_n3']['R'],
    'face_sampling': {'n2': fs['2'], 'n3': fs['3']},
    's_gt_u1_known_candidates': {
        'pstar_n3_s0.6_R': 0.14528833,
        'hyperplane_n3_s0.6_KKT_nonglobal_R': 0.116944948,
        'n1_min_KKT_R_s0.6': 0.29152725,
        'n2_min_KKT_R_s0.6': 0.16360081,
        'n3_min_KKT_R_s0.6': 0.1272978422,
        'outside_window_n2_crystal_s0.7_0.95_R': [0.0607, 0.0616],
        'note': 'all recorded window candidates >1/16; outside-window crystals slightly below 1/16, outside [u1,3/5]. Global optimality p*/n2 s<1 open.'
    },
    'verdict': 'uniform-code class cannot violate beta<=1/16 or give ratio->0 (rate<=1/3, analytic R>=0.08173). Nonuniform u1 face: random samples R>=0.58; no counterexample; entropy-floor sufficient condition H>=(17/16)n ln theta not proved for all face points. s>u1 global minimizers: weak TRMI(1/16) open; all known window candidates pass.'
}
with open(os.path.join(OUT, '03_phase7_summary.json'), 'w') as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))
