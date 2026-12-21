#!/usr/bin/env python3
"""Lead Phase-7 constants: u1, theta, coding rate bound corollary, HYPERPLANE data."""
import math, json
theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
u1=1/(2*math.cos(math.pi/7))
ln7=math.log(7); lnth=math.log(theta); lnu=math.log(u1)
rho_star=1-lnth/ln7
# uniform-code u1 minimizers: nDelta=(n-k)ln7-n ln theta; I_q=n(Lambda ln u1+ln theta)<=n ln theta
R_floor=((2/3)*ln7-lnth)/lnth
out={'theta':theta,'u1':u1,'ln7':ln7,'ln_theta':lnth,'ln_u1':lnu,
     'rho_star':rho_star,'rate_bound':'k/n <= 1/3 via Alon-Furedi on degree-2n P(m)=prod_j((m.g_j)^2-9)',
     'uniform_code_R_floor':R_floor,'target_1_16':1/16,'floor_gt_target':R_floor>1/16,
     'entropy_gap_target_17_16_L_per_n':(17/16)*lnth,
     'hyperplane_n3':{'H':2*ln7,'L':3*lnth,'nDelta':2*ln7-3*lnth,'R_using_L_denom':(2*ln7-3*lnth)/(3*lnth),
                      'R_actual':0.09341109194701235},
     'face_samples_min_R':{'n2':0.5801495821854155,'n3':0.7004765901471688},
     'verdict':'For u1 uniform-code minimizers TRMI(1/16) PROVED (R>=0.081726557>1/16); general nonuniform u1 face and s>u1 global minimizers OPEN; no certified-global ratio->0; universal finite beta>0 for all global minimizers not proved.'}
print(json.dumps(out,indent=1))
with open('outputs/phase7_constants.json','w') as f: json.dump(out,f,indent=1)
