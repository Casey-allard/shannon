#!/usr/bin/env python3
"""Independent arithmetic/logic audit of Pod S phase5 H3 constant incompatibility.
Reads h3_cert.json (Pod S w5) and recomputes:
  rho2(Q) <= r_upper=801313221161967/200000000000000 (from w1 rounded dual)
  H3 => C >= 21/rho2(Q)^2 >= 21/r_upper^2 = C_lower
  theta(Q)/4 = upper necessary threshold for F2(Q)<=C rho2(Q) to separate at rho2=4
  compare C_lower vs theta(Q)/4; check C=5/4 dead.
"""
import os,json,math
from fractions import Fraction as F
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs')
ROOT=os.path.normpath(os.path.join(HERE,'..','..','..','..','..'))
S=os.path.join(ROOT,'runs','phase5','pod_s_spectral','w5_h3_verify','outputs')
h=json.load(open(os.path.join(S,'h3_cert.json')))
r=F(801313221161967,200000000000000)
Clow=F(21,1)/(r*r)
cupper_dec=F('1.304188688185133')
# theta(Q)=theta(C7)^3/7, theta(C7)~3.3176672073940954
thetaQ=5.216754752740535
out={'rho2_upper_fraction':str(r),'rho2_upper_decimal':float(r),'C_lower_recomputed':str(Clow),'C_lower_decimal':float(Clow),
     'C_lower_matches_w5':str(Clow)==h['H3_C_bounds']['C_lower_from_r_upper_exact'],
     'theta_Q_over_4_approx':thetaQ/4,'C_lower_gt_theta_over_4':float(Clow)>thetaQ/4,
     'incompatibility_gap':float(Clow)-thetaQ/4,'C_5_over_4_dead':F(5,4)<Clow,
     'conditional_on_rho2_bound':'H3 constant C must be >=21/rho2(Q)^2. Using w1 rounded dual upper rho2(Q)<=4.006566105809835 (NUMERICAL dual rounding: min eig 8.24e-6, residual sum 0.006556; not exact-rational PSD certificate) gives C>=1.30820158. Separation F2(Q)<=C*rho2(Q)<theta(Q) requires C*rho2(Q)<theta(Q); since rho2(Q)>=4, a necessary condition is C<theta(Q)/4=1.304188688. These are incompatible; in particular C=5/4 dead. Valid conditional on the numerical rho2 upper bound.'}
with open(os.path.join(OUT,'audit_h3_incompatibility.json'),'w') as fh: json.dump(out,fh,indent=1)
for k,v in out.items(): print(k,':',v)
