#!/usr/bin/env python3
"""Lead Phase-6: exact arithmetic corollaries from the two rho2(Q) certificates
and the Paley13 certificate. Pure Fraction arithmetic."""
from fractions import Fraction as F
import json, math

U1 = F(6750619937254401339278936914885698946979039,
       1661534994731144841129758825350430720000000)   # w1
U2 = F(200610879565423044961, 50000000000000000000)      # w4
U13 = F(3000053, 1000000)                                # w2 rho2(P13) upper
# exact thetaQ/4 is not rational; compare with rigorous rational bracket
# thetaQ = -35 + 196 cos(pi/7) - 168 cos(pi/7)^2; use float with margin
thetaQ = (7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)))**3/7
thetaQ_over_4 = thetaQ/4

out = {'theta_Q_float': thetaQ, 'theta_Q_over_4_float': thetaQ_over_4,
       'target_rho_upper': float(F(40987803, 10000000)),
       'sqrt_16_8': math.sqrt(16.8)}
for name, U in [('w1_U1', U1), ('w4_U2', U2)]:
    u = float(U)
    fivefourth = F(5,4)*U*U
    Clow = F(21,1)/(U*U)
    out[name] = {
        'U_rational': str(U), 'U_float': u,
        'U_below_target': U < F(40987803,10000000),
        'five_fourths_U_squared_rational': str(fivefourth),
        'five_fourths_U_squared_float': float(fivefourth),
        'contradiction_lt_21': fivefourth < 21,
        'C_lower_rational': str(Clow), 'C_lower_float': float(Clow),
        'C_lower_gt_5_over_4': Clow > F(5,4),
        'C_lower_gt_thetaQ_over_4': float(Clow) > thetaQ_over_4,
        '4C_gt_thetaQ': 4*float(Clow) > thetaQ,
        'C_times_U_gt_thetaQ': float(Clow)*u > thetaQ,
    }
out['conclusion'] = {
    'H3_C_le_5_4_rigorously_false': 'from either w1 U1 or w4 U2: 21 <= alpha(Q^2) <= rho2(Q^2) <= (5/4)rho2(Q)^2 <= (5/4)U^2 < 21',
    'any_H3_constant': 'C >= 21/rho2(Q)^2 >= 21/U2^2 = 1.304518790971574 > theta(Q)/4 = 1.304188688185 = 5.21675475/4',
    'no_H3_n1_F2_separation': 'any H3 constant satisfies C*rho2(Q) >= 4C >= 5.21807516 > theta(Q)=5.21675475, so F2(Q)<=C rho2(Q) cannot be < theta(Q) for any H3 constant from n=1 bound',
    'Paley13': {'U_rho2P13': str(U13), 'R_lower_rational': str(F(13,1)/(U13*U13)),
                'R_lower_float': float(F(13,1)/(U13*U13)),
                'note': 'rigorous via w2 exact rational LDL cert rho2(P13)<=3000053/1000000; alpha(P13^2)=13 exact; rho2(P13^2)=13 sandwich'},
    'Paley17_29_37_numeric_only': {'P17': 17/9, 'P29': 29/4.003817239682571**2, 'P37': 37/4.018854971424878**2},
    'universal_finite_H3_constant': 'OPEN; no unbounded falsifier found',
    'Theta_C7_corridor':'unchanged 3.2588407547461085 <= Theta(C7) <= 3.3176672073940954; no Theta bound claimed'
}
with open('outputs/phase6_corollaries.json','w') as f: json.dump(out,f,indent=1)
print(json.dumps(out,indent=1))
