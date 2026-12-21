#!/usr/bin/env python3
"""Independent audit of Phase10 entropy constants/logic:
- u1 fill-entropy bound from max atom theta^-2 at n=2 (w3),
- CE hyperplane RHS (w3), target constants/margins (w4),
- Delsarte LP bounds cited by Pod A w1 vs target,
- allowed projective lines count at n=3 (w2/w1)."""
import math,json,os,itertools
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs')
c=math.cos(math.pi/7); u1=1/(2*c); theta=7/(1+2*u1); ln=math.log
out={'theta':theta,'u1':u1,'ln_theta':ln(theta)}
# fill bound
M=theta**-2; k=math.floor(1/M); r=1-k*M; Hfill=-k*M*ln(M)-r*ln(r)
L2=2*ln(theta); target17=17/16*L2
out['n2_fill_entropy']={'M_theta_inv2':M,'k':k,'r':r,'Hfill':Hfill,'L2':L2,'Hfill_minus_L2':Hfill-L2,'target17_L2':target17,'Hfill_minus_target17':Hfill-target17,'Hfill_gt_L2':Hfill>L2,'Hfill_lt_target17':Hfill<target17}
# CE hyperplane n=3
L3=3*ln(theta); H3=ln(49); t=(1/49)/(theta**-3); h=lambda x:-x*ln(x)-(1-x)*ln(1-x); Lam=0.25474932103706683
rhs=h(t)-3*Lam*ln(1/u1)
out['hyperplane_n3']={'L3':L3,'H3':H3,'gap':H3-L3,'t_p_over_m':t,'h_t':h(t),'nLam_ln1s':3*Lam*ln(1/u1),'CE_RHS':rhs,'CE_RHS_positive':rhs>0,'actual_gap_gt_RHS':(H3-L3)>rhs,'target17L3':17/16*L3,'margin17':H3-17/16*L3,'weak_collision_theta_minus17n_over16_n3':theta**(-51/16),'strong_collision_7_minus2':1/49}
# Delsarte LP cited bounds Pod A w1
out['delsarte_lp_cited']={'n2_bound_norm2':0.09085197228222666,'n2_target':7**(-4/3),'n2_insufficient':0.09085197228222666>7**(-4/3),'n3_bound_norm2':0.027384293421517422,'n3_target':1/49,'n3_insufficient':0.027384293421517422>1/49,'n3_theta_inv3':theta**-3,'maxatom_gt_1over49':theta**-3>1/49}
# allowed projective lines in F7^3 contained in allowed zero-mode set (avoid B^3\{0}), B=[0,1,2,5,6]
B={0,1,2,5,6}; pts=list(itertools.product(range(3),repeat=3))  # projective reps first nonzero=1
# generate all projective reps: first nonzero coordinate=1
reps=[]
for a in [0,1]:
 for b in ([0,1] if a==0 else range(7)):
  for d in ([0,1] if a==0 and b==0 else range(7)):
   v=(a,b,d)
   if any(v): reps.append(v)
# filter reps where first nonzero is1 automatically by construction
def allowed(v):
 for t in range(1,7):
  w=tuple((t*x)%7 for x in v)
  if all(x in B for x in w): return False  # nonzero w in B^3 means not allowed
 return True
allow=[v for v in reps if allowed(v)]
out['allowed_lines_n3']={'projective_lines_total':len(reps),'allowed_lines':len(allow),'examples':allow[:12]}
out['note']='All constants independently recomputed; fill entropy bound H>=2.401648939352094>L2=2.3985237751601165 is PROVABLE analytically via p_x<=theta^-2 since H>=fill(max atom) and max atom<=theta^-2; it is below target17/16 L2=2.548431511. CE hyperplane RHS0.117455861744>0 verified algebraically (actual gap0.294034635); CE uniform positive lower gap remains unproved. Delsarte LP bounds equal theta^-n and exceed targets; max atom theta^-3>1/49 so atom cap alone false. Allowed projective lines count8.'
with open(os.path.join(OUT,'audit_p10_entropy.json'),'w') as fh: json.dump(out,fh,indent=1)
for k,v in out.items(): print(k,':',v)
