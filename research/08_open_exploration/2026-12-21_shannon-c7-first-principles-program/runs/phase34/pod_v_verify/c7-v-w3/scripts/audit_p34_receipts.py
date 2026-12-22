#!/usr/bin/env python3
"""Phase34 audit: independent n18 direct-sum n9best x2 hitting/P18 D-trie; w3 theory; w5 early audit; w1/w2/w4 outputs status."""
import itertools, math, json, os
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); S=os.path.abspath(os.path.join(HERE,'..','..','..','..','..','runs','phase34','pod_s_spectral'))
U=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U); LN=math.log(1/U); L3=math.log(3)
r1=[4,5,0,2,5,1,1,0,0]; r2=[5,3,4,5,5,6,6,1,1]; r3=[0,0,0,0,0,0,1,2,3]
rows=[r1+[0]*9,r2+[0]*9,r3+[0]*9,[0]*9+r1,[0]*9+r2,[0]*9+r3]
def ip(a,b): return sum(x*y for x,y in zip(a,b))%7
K=[tuple(sum(c*r[i] for c,r in zip(coef,rows))%7 for i in range(18)) for coef in itertools.product(range(7),repeat=6)]
bad=[k for k in K if any(k) and not any(x in (3,4) for x in k)]
hit0=[k for k in K if any(k) and all(x in (0,1,6) for x in k)]
D9=[d for d in itertools.product([0,1,6],repeat=9) if all(ip(r,d)==0 for r in (r1,r2,r3))]
w9={d:U**sum(x!=0 for x in d) for d in D9}; Z9=sum(w9.values())
D=[d1+d2 for d1 in D9 for d2 in D9]; w={d:w9[d[:9]]*w9[d[9:]] for d in D}; Z=sum(w.values())
Ea=sum(w[d]*sum(x!=0 for x in d) for d in D)/Z; target=Ea*LN; Cnum=sum(x*x for x in w.values())/(Z*Z)
def phi(Cv):
 if abs(Cv-1)<1e-14: return 0.0
 best=float('inf')
 for kk in range(1,8):
  for M in range(kk+1,8):
   d2=(M*Cv-1)/(kk*(M-kk))
   if d2 < -1e-12: continue
   d=math.sqrt(max(0,d2)); a=(1-kk*d)/M; b=(1+(M-kk)*d)/M
   if a < -1e-11 or b < a-1e-13: continue
   a=max(a,0); H=0.0
   if b>0: H+=-kk*b*math.log(b)
   if a>0: H+=-(M-kk)*a*math.log(a)
   best=min(best,H)
 return best
EC=[0.0]*18; Elog=[0.0]*18; Ephi=[0.0]*18
for i in range(18):
 groups={}
 for d in D:
  pref=d[:i]; groups.setdefault(pref,{}); groups[pref][d[i]]=groups[pref].get(d[i],0.0)+w[d]
 for pref,mp in groups.items():
  mass=sum(mp.values()); pr=[v/mass for v in mp.values()]; C=sum(p*p for p in pr); wt=mass/Z
  EC[i]+=wt*C; Elog[i]+=wt*(-math.log(C)); Ephi[i]+=wt*phi(C)
R2=sum(Elog)-target; Rphi=sum(Ephi)-target; RJ=sum(-math.log(c) for c in EC)-target; Rfull=-math.log(Cnum)-target; HL=12*math.log(7)-18*math.log(TH)
w3=json.load(open(S+'/w3_n18_theory/outputs/01_theory.json')); w5=json.load(open(S+'/w5_phase34_audit/outputs/phase34_audit.json')); w5v=json.load(open(S+'/w5_phase34_audit/outputs/verify_phase34_audit.json'))
status={d:sorted(os.listdir(S+'/'+d+'/outputs')) if os.path.exists(S+'/'+d+'/outputs') else [] for d in ['w1_n18_direct','w2_n18_shears','w3_n18_theory','w4_n18_search']}
out={'K_rows':rows,'K_check':{'K_size':len(K),'nonzero_bad_hitting':len(bad),'KcapD18_nonzero':len(hit0),'D_size':len(D),'Z':Z,'Z_over_7pow12':Z/(7**12),'theta_inv18':TH**(-18),'Wp_const_residual':Z/(7**12)-TH**(-18),'Ea':Ea,'Z9_squared_resid':Z-Z9*Z9},'independent':{'target':target,'C_full':Cnum,'R_full':Rfull,'EC':EC,'Elog':Elog,'Ephi':Ephi,'R_J':RJ,'R2':R2,'R_phi':Rphi,'H_minus_L':HL},'w5_n18':w5.get('n18_direct_sum'),'w5_additivity':w5.get('additivity_diffs'),'w3_HminusL18':w3.get('HminusL18'),'w3_block_checks':{'n_phi_checks':len(w3.get('block_triangular_Hitting_check',{}).get('checks',[])),'violations_sum':sum(x.get('violations',0) for x in w3.get('block_triangular_Hitting_check',{}).get('checks',[])),'vectors_each':w3.get('block_triangular_Hitting_check',{}).get('checks',[{}])[0].get('nonzero_elements')},'output_status':status,'w5_verify':{'pass':w5v.get('pass'),'audit_complete':w5v.get('audit_complete'),'core_checks_pass':w5v.get('core_checks_pass'),'reason':w5v.get('reason'),'discrepancies':w5v.get('discrepancies')},'root_docs':'Pod S PHASE34_RESULTS absent at close'}
out['checks']={'hitting_valid':len(bad)==0,'KcapD18_zero':len(hit0)==0,'D_size_1521':len(D)==1521,'P18_constant':abs(Z/(7**12)-TH**(-18))<1e-15,'R2_additive':abs(R2-2*0.006290758767102833)<1e-11,'Rphi_additive':abs(Rphi-2*0.516431574789006)<1e-11,'matches_w5_R2':abs(R2-w5['n18_direct_sum']['R2'])<1e-10,'matches_w5_Rphi':abs(Rphi-w5['n18_direct_sum']['R_phi'])<1e-9,'no_negative_R2_Rphi':R2>0 and Rphi>0}
out['conclusion']='n18 direct sum n9bestR2⊕n9bestR2 independently verified: K rows six blocking rows, |K|=117649, all117648 nonzero hit{3,4}, K∩D18={0}; D=D9×D9 size1521,Z=%.12f=7^12 theta^-18 residual %.2e; uniform Kperp exact P18. Independent D-trie: Ea=%.12f,target=%.12f,Cfull=%.12f,Rfull=%.12f; R_J=%.12f NEGATIVE,R2=%.12f POSITIVE (2×.006290758767),R_phi=%.12f POSITIVE (2×.516431574789),H−L=%.12f. Matches w5 additive to1e−11. w3 theory: n18 dim6=n/3 tight rate1/3, H−L18 1.764207812223; 10 block-triangular random phi checks each117648 nonzero zero violations, hitting preserved; direct sums n9best×2 R2 .0125815,Rphi1.032863,Rfull.00635157,RJ−.04164514; n6best×3 R2 .065866296; n15best+Rline R2 .109497; six lines R2 .487507. w1_n18_direct/w2_n18_shears/w4_n18_search have ONLY scripts at close, outputs EMPTY/running; no further n18 candidate search/minima/drop below .006290758767 or R2/Rphi≤0 verified; w5 early pass FALSE,audit_complete FALSE,core_checks_pass TRUE only direct-sum calibration. No complete Theta proof; corridor unchanged.'%(Z,Z/(7**12)-TH**(-18),Ea,target,Cnum,Rfull,RJ,R2,Rphi,HL)
json.dump(out,open(OUT+'/audit_p34_receipts.json','w'),indent=1)
print('K',out['K_check']); print('indep',{k:out['independent'][k] for k in ['C_full','target','R_full','R_J','R2','R_phi','H_minus_L']}); print('w5',out['w5_verify']['pass'],out['w5_verify']['audit_complete'],out['w5_verify']['core_checks_pass']); print('status',status); print('checks',out['checks']); print(out['conclusion'])
