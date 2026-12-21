#!/usr/bin/env python3
"""Independent audit Phase11 CE claims:
- a) n2 analytic t_x<=1 -> max atom theta^-2 -> fill entropy bound 2.401648939 > L2 but <17/16 L2.
- b) CE RHS values for uniform n1,n2,n3 and p_H n3; verify CE negative at uniform n2,n3 and below target at p_H => CE diagonal bound insufficient for global proof."""
import math,json,os
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs')
c=math.cos(math.pi/7); u1=1/(2*c); theta=7/(1+2*u1); ln=math.log
h=lambda x: -x*ln(x)-(1-x)*ln(1-x) if 0<x<1 else 0.0
ln_inv_u1=ln(1/u1)
e1=2*u1/(1+2*u1)  # per-coordinate E[a1] under uniform/u1
out={'theta':theta,'u1':u1,'ln_theta':ln(theta),'ln_inv_u1':ln_inv_u1,'e1':e1}
# n2 t bound
M=theta**-2; k=math.floor(1/M); r=1-k*M; Hfill=-k*M*ln(M)-r*ln(r)
out['n2_t_bound']={'M_theta_inv2':M,'k':k,'r':r,'Hfill':Hfill,'L2':2*ln(theta),'target17_L2':17/16*2*ln(theta),'Hfill_gt_L2':Hfill>2*ln(theta),'Hfill_lt_target17':Hfill<17/16*2*ln(theta)}
# uniform n CE: p=1/7^n, m=theta^-n, t=(theta/7)^n, m*sum t h(t)=h(t); E[a]=n*e1; CE=h(t)-n*e1*ln(1/u1)
uni={}
for n in [1,2,3]:
 t=(theta/7)**n; H=n*ln(7); L=n*ln(theta); CE=h(t)-n*e1*ln_inv_u1
 uni[str(n)]={'t':t,'h_t':h(t),'H':H,'L':L,'gap_H_minus_L':H-L,'CE_RHS':CE,'CE_negative':CE<0}
out['uniform_CE']=uni
# pH n3
L3=3*ln(theta); H3=ln(49); t=(1/49)/(theta**-3); Lambda=0.25474932103706683
CE3=h(t)-3*Lambda*ln_inv_u1
out['pH_n3']={'t':t,'h_t':h(t),'gap_H_minus_L':H3-L3,'CE_RHS':CE3,'weak_target_H_minus_L':17/16*L3-L3,'strong_target_H_minus_L':3*(2/3*ln(7)-ln(theta)),'CE_below_weak_target':CE3<(17/16*L3-L3),'CE_below_strong_target':CE3<3*(2/3*ln(7)-ln(theta))}
out['note']='n2 t_x<=1 -> p_x<=theta^-2 is exact analytic; fill entropy H>=2.401648939>L2 but <(17/16)L2=2.548431511 and <entropy floor. CE RHS for uniform n2=-0.086832451<n0 and n3=-0.590250<0 while actual gaps positive; p_H n3 CE=.117455862 below weak target3*.0749539=.22486 and strong .29403; therefore diagonal-atom CE bound cannot prove uniform positivity/target for all P_n. w5 audit log cosets note says CE RHS positive but its own data min_CE_RHS=-.555/all_CE_positive False: minor log-text inconsistency, data negative consistent with uniform/CE weakness; not a proof.'
with open(os.path.join(OUT,'audit_p11_ce.json'),'w') as f: json.dump(out,f,indent=1)
for k,v in out.items(): print(k,':',v)
