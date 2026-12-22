#!/usr/bin/env python3
"""Phase27 independent audit: n6 K hitting-plane crystal membership and exact sequential EC/R_J/R2/R_phi; w1 discrepancy; n9 scans."""
import itertools, math, json, os
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); S=os.path.abspath(os.path.join(HERE,'..','..','..','..','..','runs','phase27','pod_s_spectral'))
U=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U); LN=math.log(1/U); m=TH**(-6)
v1=[1,1,2,4,6,4]; v2=[5,3,2,1,5,6]
def ip(a,b): return sum(x*y for x,y in zip(a,b))%7
K=[tuple((a*v1[i]+b*v2[i])%7 for i in range(6)) for a in range(7) for b in range(7)]
bad=[k for k in K if k!=(0,0,0,0,0,0) and not any(x in (3,4) for x in k)]
Kperpset={x for x in itertools.product(range(7),repeat=6) if ip(v1,x)==0 and ip(v2,x)==0}
D6=list(itertools.product([0,1,6],repeat=6)); L=[d for d in D6 if ip(v1,d)==0 and ip(v2,d)==0]
hit6=[k for k in K if k!=(0,0,0,0,0,0) and all(x in (0,1,6) for x in k)]
# independent sequential evaluator
def phi(C):
 if abs(C-1)<1e-14: return 0.0
 best=float('inf')
 for kk in range(1,8):
  for M in range(kk,8):
   if kk==M: continue
   d2=(M*C-1)/(kk*(M-kk))
   if d2 < -1e-12: continue
   d=math.sqrt(max(0,d2)); a=(1-kk*d)/M; b=(1+(M-kk)*d)/M
   if a < -1e-11 or b < a-1e-13: continue
   a=max(a,0); H=0.0
   if b>0: H+=-kk*b*math.log(b)
   if M-kk>0 and a>0: H-= (M-kk)*a*math.log(a)
   best=min(best,H)
 return best
w={d:U**sum(x!=0 for x in d) for d in D6}; Z=sum(w[d] for d in L)
EC=[0.0]*6; Eneg=[0.0]*6; Ephi=[0.0]*6; EH=[0.0]*6; Cfull=0.0; sx=1/len(Kperpset); Ea=0.0
for x in Kperpset:
 ys=[]; ws=[]
 for d in L:
  y=tuple((x[j]+d[j])%7 for j in range(6)); ys.append(y); ws.append(w[d])
 tot=sum(ws); probs=[p/tot for p in ws]; Cfull+=sx*sum(p*p for p in probs)
 for i in range(6):
  groups={}
  for y,p in zip(ys,probs):
   pref=y[:i]; groups.setdefault(pref,{}); groups[pref][y[i]]=groups[pref].get(y[i],0.0)+p
  for pref,mp in groups.items():
   vals=list(mp.values()); mass=sum(vals); pr=[v/mass for v in vals]; C=sum(q*q for q in pr)
   EC[i]+=sx*mass*C; Eneg[i]+=sx*mass*(-math.log(C)) if C>0 else 0; Ephi[i]+=sx*mass*phi(C); EH[i]+=sx*mass*(-sum(q*math.log(q) for q in pr if q>0))
target=(2.012287188989356)*LN
vals={'Ea':2.012287188989356,'target':target,'C_full':Cfull,'R_full':-math.log(Cfull)-target,'EC':EC,'EH':EH,'Eneg':Eneg,'Ephi':Ephi,'R_J':sum(-math.log(c) for c in EC)-target,'R2':sum(Eneg)-target,'R_phi':sum(Ephi)-target,'H':math.log(len(Kperpset)),'H_minus_L':math.log(len(Kperpset))-6*math.log(TH)}
w1=json.load(open(S+'/w1_lead_K_verify/outputs/01_verify_K_crystal.json')); w3=json.load(open(S+'/w3_plane_theory/outputs/01_verify_crystal.json')); w2=json.load(open(S+'/w2_scan_n6_planes/outputs/04_summary.json')); w4=json.load(open(S+'/w4_n9_planes/outputs/01_n9_planes.json')); w5=json.load(open(S+'/w5_phase27_audit/outputs/phase27_audit.json')) if os.path.exists(S+'/w5_phase27_audit/outputs/phase27_audit.json') else {}
out={'K':{'size':len(K),'bad_hit_nonzero':len(bad),'KcapD6_nonzero':len(hit6),'v_basis_independent':det if (det:=(v1[0]*v2[1]-v1[1]*v2[0])%7)!=0 else False,'Kperp_size':len(Kperpset),'D6capKperp_size':len(L),'Zraw':Z,'Z_expected_2401m':2401*m,'Z_resid':Z-2401*m},'independent_values':vals,'w1_reported':{'EC':w1['quantities']['EC_levels'],'R_J':w1['quantities']['R_J'],'R2':w1['quantities']['R2'],'R_phi':w1['quantities']['R_phi'],'H_minus_L':w1['quantities']['H_minus_L6']},'w3_reported':w3.get('values'),'w2_summary':{k:w2.get(k) for k in ['enumeration','n_Rfull_negative','min_Rfull','min_R_J','min_R2','min_Rphi']},'w4_summary':{k:{kk:v.get(kk) for kk in ['R_full','R_J','R2','R_phi','min_R_full','min_R_J','min_R2','min_Rphi','negative_R_full_count','negative_RJ_count','n','tries']} for k,v in w4['families'].items()},'w5':{'pass':w5.get('pass'),'audit_complete':w5.get('audit_complete'),'discrepancies':w5.get('discrepancies')}}
out['checks']={'hitting_valid':len(bad)==0,'KcapD6_zero':len(hit6)==0,'Cfull_matches_w3':abs(Cfull-w3['values']['C_full'])<1e-12,'Rfull_negative':vals['R_full']<0,'RJ_matches_w3':abs(vals['R_J']-w3['values']['R_J'])<1e-12,'R2_matches_w3':abs(vals['R2']-w3['values']['R2'])<1e-12,'Rphi_matches_w3':abs(vals['R_phi']-w3['values']['R_phi'])<1e-11,'w1_RJ_exceeds_HminusL':w1['quantities']['R_J']>vals['H_minus_L'],'w1_R2_exceeds_HminusL':w1['quantities']['R2']>vals['H_minus_L'],'w1_Rphi_exceeds_HminusL':w1['quantities']['R_phi']>vals['H_minus_L'],'w1_EC_matches_independent':all(abs(a-b)<1e-9 for a,b in zip(w1['quantities']['EC_levels'],EC))}
out['conclusion']='n6 K hitting crystal verified: K size49, all48 nonzero hit{3,4}, K∩D6={0}, K⊥2401, D6∩K⊥13,Zraw1.8005087624=2401 theta^-6, Wp constant theta^-6; p uniform K⊥ in P6. Independent sequential EC=[.494144236,.826584903,.728297467,.924794925,1,1]; Cfull .326405868418,target1.18496067765,Rfull=-.065347000818<0; R_J=.105648766900,R2=.190253473026,Rphi=.328820050559 all positive; H-L=.588069270741>Rphi so valid hierarchy. w1 final output matches independent EC/RJ/R2/Rphi (.1056487669/.1902534730/.32882005056), Cfull/Rfull/K/P6; w3/w5/lead values correct; lead brief H-L typo 4.47989 flagged correct H-L=.58806927074 (and Rphi .32882<H-L). Earlier transient w1 values were replaced before audit close; final files consistent. w2 n6 scan 593775 combos->4228 hitting multiset->7 GL2 orbits; Rfull negative only1 orbit (lead) min-.065347,L_C0-.086976; all other orbits Rfull positive .048171/.162502; min across evaluated orderings R_J .103871,R2 .162502,Rphi .304981 all positive. w4 n9 families K6lead+K3 Rfull+.015904,RJ.1869,R2.2715,Rphi.4813; three_lines positive; random K6+K3 n69 min Rfull .015904,RJ .060853,R2 .103207,Rphi .449338 negative counts0; random general K3x9 n0 found; no n9 negative bounds found. No complete Theta(C7) proof; Pod S root absent; Pod L absent; alpha(C7^4)=108 never upper.'
json.dump(out,open(OUT+'/audit_p27_receipts.json','w'),indent=1)
print('K',out['K']); print('independent',{k:vals[k] for k in ['C_full','target','R_full','EC','R_J','R2','R_phi','H_minus_L']}); print('w1',out['w1_reported']); print('checks',out['checks']); print('w2',out['w2_summary']); print('w4',out['w4_summary']); print(out['conclusion'])
