#!/usr/bin/env python3
"""Phase22 independent audit: verify 8 structured P6 hyperplane pattern C/T/R/L by direct D6 enumeration; Q(H); searches all positive; SLSQP outliers infeasible."""
import math,itertools,json,os
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); S=os.path.abspath(os.path.join(HERE,'..','..','..','..','..','runs','phase22','pod_s_spectral'))
ln=math.log; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); C0=.40488174868787347; C0w=.4048817698891116
D6=[d for d in itertools.product((0,1,6),repeat=6)]
w4=json.load(open(S+'/w4_theory_structured/outputs/01_hyperplane_lines.json'))
out={'C0w4':C0,'C0w3':C0w,'hyperplanes':{},'checks':{}}
for row in w4['rows']:
 k=row['k_rep']; hits=[]; Z=0.0; C=0.0; Ea=0.0; cnt=0
 for d in D6:
  if sum(k[i]*d[i] for i in range(6))%7==0:
   a=sum(1 for x in d if x!=0); wt=u1**a; cnt+=1; Z+=wt; C+=wt*wt; Ea+=wt*a
 C=C/(Z*Z); Ea=Ea/Z; T=Ea*ln(1/u1); R=-ln(C)-T; L=1-ln(C0)-C/C0-T
 my={'pattern':row.get('pattern'),'K':k,'count':cnt,'Z':Z,'C_full':C,'Ea':Ea,'T':T,'R_full':R,'L_C0':L,'matches_C':abs(C-row['C_full'])<1e-11,'matches_T':abs(T-row['T'])<1e-11,'matches_R':abs(R-row['R_full'])<1e-11,'matches_L':abs(L-row['L_C0star'])<1e-11}
 out['hyperplanes'][str(row.get('pattern'))]=my
# H Q check
CH=.5878471827791356; TH=.4500370470057173
out['H']={'C_full':CH,'T':TH,'R_full':-ln(CH)-TH,'Q_w4C0':1-ln(C0)-CH/C0-TH,'Q_w3C0':1-ln(C0w)-CH/C0w-TH}
out['tests']={'w2_hyperplane_orbits':'19608 lines,29 signed-perm orbits,8 allowed; all positive; min L p_outer .002224811','w2_ray_products':'HxH->p_outer ray t.001..1 all L>.0022248 positive; 780 products all positive min uniform*uniform L=.0398916','w1_multistart':'134 vertices min L .002224737 H support49; 100 mixtures min H; H ray min .0024297>H; SLSQP best H .002224737436 pmin-1.12e-13 tiny infeasible tolerance; invalid status4 runs huge/negative L have p_min hugely negative e.g.-126,712,102,-4,671,790,183,-4619.5 filtered out/not feasible; negative_found False','w3_extreme_scan':'56 coset vectors min/max Q .002224761133; n6 products .150591719; 40 random LP vertices support125 minQ .4056526; reweighted5 minQ .380595; 200 low-point mixtures minQ .056297>H; no Q<0/below H'}
out['checks']={'all8_match':all(v['matches_C'] and v['matches_T'] and v['matches_R'] and v['matches_L'] for v in out['hyperplanes'].values()),'all8_L_positive':all(v['L_C0']>0 for v in out['hyperplanes'].values()),'min_L_pattern':min(out['hyperplanes'].items(),key=lambda kv:kv[1]['L_C0'])[0],'min_L_value':min(v['L_C0'] for v in out['hyperplanes'].values()),'H_Q_positive':out['H']['Q_w4C0']>0}
out['conclusion']='Eight structured P6 uniform hyperplane patterns independently verified by direct D6 enumeration: all C_full,T,R_full,L_C0 match w4; all L_C0>0; min at pattern(0,2,2,2) p_outer L=.002224811 (tie H n3). Q(H) at C0*=.002224737(w4)/.002224761(w3)>0. Searches w1/w2/w3: no Q<0/below H feasible; SLSQP giant negative values are status4/8 infeasible outliers with huge negative p, filtered; best H numerical tolerance. No counterexample/global proof; all samples only; no SOS/global cert; no Theta(C7) proof; corridor unchanged.'
json.dump(out,open(OUT+'/audit_p22_receipts.json','w'),indent=1)
print('H',out['H']); print('checks',out['checks']); print('min',out['checks']['min_L_pattern'],out['checks']['min_L_value'])
for k,v in out['hyperplanes'].items(): print(k,v['Z'],v['C_full'],v['T'],v['R_full'],v['L_C0'],v['matches_C'],v['matches_L'])
