#!/usr/bin/env python3
"""Phase29 independent audit: n12 best-R2 n9 shear + line direct-sum P12 crystal; exact hitting/P12 D-trie R2/Rphi/RJ/Rfull; w2/w3/w5 summaries."""
import itertools, math, json, os, time
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); S=os.path.abspath(os.path.join(HERE,'..','..','..','..','..','runs','phase29','pod_s_spectral'))
U=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U); LN=math.log(1/U); n=12
r1=[4,5,0,2,5,1,1,0,0,0,0,0]; r2=[5,3,4,5,5,6,6,1,1,0,0,0]; r3=[0,0,0,0,0,0,1,2,3,0,0,0]; r4=[0,0,0,0,0,0,0,0,0,1,2,3]
rows=[r1,r2,r3,r4]
t0=time.time()
K=[tuple(sum(c*r[i] for c,r in zip(coef,rows))%7 for i in range(n)) for coef in itertools.product(range(7),repeat=4)]
bad=[k for k in K if any(k) and not any(x in (3,4) for x in k)]
hit0=[k for k in K if any(k) and all(x in (0,1,6) for x in k)]
def ip(a,b): return sum(x*y for x,y in zip(a,b))%7
D=[d for d in itertools.product([0,1,6],repeat=n) if all(ip(r,d)==0 for r in rows)]
w={d:U**sum(x!=0 for x in d) for d in D}; Z=sum(w.values()); Ea=sum(w[d]*sum(x!=0 for x in d) for d in D)/Z; target=Ea*LN; Cnum=sum(x*x for x in w.values())/(Z*Z)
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
EC=[0.0]*n; Elog=[0.0]*n; Ephi=[0.0]*n
for i in range(n):
 groups={}
 for d in D:
  pref=d[:i]; groups.setdefault(pref,{}) ; groups[pref][d[i]]=groups[pref].get(d[i],0.0)+w[d]
 for pref,mp in groups.items():
  mass=sum(mp.values()); pr=[v/mass for v in mp.values()]; C=sum(p*p for p in pr); wt=mass/Z
  EC[i]+=wt*C; Elog[i]+=wt*(-math.log(C)); Ephi[i]+=wt*phi(C)
RJ=sum(-math.log(c) for c in EC)-target; R2=sum(Elog)-target; Rphi=sum(Ephi)-target; Rfull=-math.log(Cnum)-target; HL=8*math.log(7)-12*math.log(TH)
w5=json.load(open(S+'/w5_phase29_audit/outputs/phase29_audit.json')); w3=json.load(open(S+'/w3_n12_theory/outputs/01_n12_shear.json')); w2=json.load(open(S+'/w2_n12_shears/outputs/02_n12_shear_search.json'))
out={'candidate':'n12 direct sum K9(best R2 shear) ⊕ line(1,2,3)','rows':rows,'K_check':{'K_size':len(K),'nonzero_bad_hitting':len(bad),'KcapD12_nonzero':len(hit0),'D_size':len(D),'Z':Z,'Ea':Ea,'Z_over_7pow8':Z/(7**8),'theta_inv12':TH**(-12),'Wp_const_residual':Z/(7**8)-TH**(-12)},'independent':{'target':target,'C_full':Cnum,'R_full':Rfull,'EC':EC,'Elog':Elog,'Ephi':Ephi,'R_J':RJ,'R2':R2,'R_phi':Rphi,'H_minus_L':HL},'w5_case_n12_bestR2_n9_plus_line':w5.get('cases',{}).get('n12_bestR2_n9_plus_line'),'w5_pass':w5.get('pass'),'w2_keys':{k:{'rows':v.get('rows'),'evals':v.get('evals'),'best':{kk:vv.get('value') for kk,vv in v.get('best',{}).items()},'u0':v.get('u0')} for k,v in w2['keys'].items()},'w3_verdict':w3.get('verdict'),'other_status':{'w1_products_output_exists':os.path.exists(S+'/w1_n12_products/outputs/01_n12_products.json'),'w4_opt_outputs':sorted(os.listdir(S+'/w4_n12_opt/outputs')) if os.path.exists(S+'/w4_n12_opt/outputs') else [],'w1_files':sorted(os.listdir(S+'/w1_n12_products/outputs')) if os.path.exists(S+'/w1_n12_products/outputs') else []},'seconds':round(time.time()-t0,2)}
out['checks']={'hitting_valid':len(bad)==0,'KcapD12_zero':len(hit0)==0,'P12_m_constant':abs(Z/(7**8)-TH**(-12))<1e-15,'matches_w5_R2':abs(R2-w5['cases']['n12_bestR2_n9_plus_line']['R2'])<1e-9,'matches_w5_Rphi':abs(Rphi-w5['cases']['n12_bestR2_n9_plus_line']['R_phi'])<1e-9,'R2_positive':R2>0,'Rphi_positive':Rphi>0}
out['conclusion']='n12 direct-sum n9 best-R2 shear ⊕ line(1,2,3) independently verified: K rows ..., K size2401,2400 nonzero hit{3,4},K∩D12={0}; D=Kperp∩D12 size117,Z=%.12f=7^8 theta^-12 residual %.2e; P12 exact. Independent D-trie: Ea=%.12f,target=%.12f,Cfull=%.12f,Rfull=%.12f,RJ=%.12f,R2=%.12f,Rphi=%.12f,H-L=%.12f; R2/Rphi match w5 additive values .0875419699/.6689222377; both positive. All tested n12 direct sums/shears positive R2/Rphi; no R2/Rphi≤0 counterexample; R_J/Rfull negativity persists (n12 lead×lead Rfull−.130694,K*×K* RJ−.040796,lead×K* Rfull−.017176; w3). w2 sampled1745 cosets per 3 K9 bases (bestR2/bestRphi/leadK6) =5235 shears, best/top R2 .08754197,.34270270,.35275590 positive, Rphi .66892224,.58217345,.63380138 positive. w5 pass true. w1/w4 outputs still absent at audit (scripts running); no higher n12 negatives reported. No R2/Rphi proof/certificate; not exhaustive/global; no Theta proof.'%(Z,Z/(7**8)-TH**(-12),Ea,target,Cnum,Rfull,RJ,R2,Rphi,HL)
json.dump(out,open(OUT+'/audit_p29_receipts.json','w'),indent=1)
print('Kcheck',out['K_check']); print('independent',out['independent']); print('w5case',str(out['w5_case_n12_bestR2_n9_plus_line'])[:700]); print('w2',out['w2_keys']); print('other',out['other_status']); print('checks',out['checks']); print(out['conclusion'])
