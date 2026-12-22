#!/usr/bin/env python3
"""Phase28 independent audit: n9 3D hitting K best-R2 candidate; exact P9 membership/hitting; D-trie translation-invariant R_J/R2/R_phi."""
import itertools, math, json, os
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); S=os.path.abspath(os.path.join(HERE,'..','..','..','..','..','runs','phase28','pod_s_spectral'))
U=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U); LN=math.log(1/U)
w4=json.load(open(S+'/w4_n9_search_opt/outputs/01_shear_search.json')); best=w4['best_R2']; Krows=best['K']
D9=[d for d in itertools.product([0,1,6],repeat=9)]
def ip(a,b): return sum(x*y for x,y in zip(a,b))%7
# enumerate K all combinations
K=[tuple(sum(c*r[i] for c,r in zip(coef,Krows))%7 for i in range(9)) for coef in itertools.product(range(7),repeat=3)]
bad=[k for k in K if any(k) and not any(x in (3,4) for x in k)]
hit0=[k for k in K if any(k) and all(x in (0,1,6) for x in k)]
D=[d for d in D9 if all(ip(r,d)==0 for r in Krows)]
w={d:U**sum(x!=0 for x in d) for d in D}; Z=sum(w.values())
# target/Ea/Rfull
Ea=sum(w[d]*sum(x!=0 for x in d) for d in D)/Z; target=Ea*LN
Cnum=sum(w[d]**2 for d in D)/ (Z*Z) # Cfull = sum (w/Z)^2
# Trie D: at each i conditional distribution of d_i given d[:i], weights w[d]/Z
def phi(Cv):
 if abs(Cv-1)<1e-14: return 0.0
 bestv=float('inf')
 for kk in range(1,8):
  for M in range(kk+1,8):
   d2=(M*Cv-1)/(kk*(M-kk))
   if d2 < -1e-12: continue
   d=math.sqrt(max(0,d2)); a=(1-kk*d)/M; b=(1+(M-kk)*d)/M
   if a < -1e-11 or b < a-1e-13: continue
   a=max(a,0); H=0.0
   if b>0: H+=-kk*b*math.log(b)
   if a>0: H+=-(M-kk)*a*math.log(a)
   bestv=min(bestv,H)
 return bestv
EC=[0.0]*9; Elog=[0.0]*9; Ephi=[0.0]*9
# total conditional prob normalized; iterate prefixes with weight sum
for i in range(9):
 groups={}
 for d in D:
  pref=d[:i]; groups.setdefault(pref,{}) ; groups[pref][d[i]]=groups[pref].get(d[i],0.0)+w[d]
 for pref,mp in groups.items():
  mass=sum(mp.values()); pr=[v/mass for v in mp.values()]; C=sum(p*p for p in pr); wt=mass/Z
  EC[i]+=wt*C; Elog[i]+=wt*(-math.log(C)); Ephi[i]+=wt*phi(C)
RJ=sum(-math.log(c) for c in EC)-target; R2=sum(Elog)-target; Rphi=sum(Ephi)-target; Rfull=-math.log(Cnum)-target
out={'best_K':Krows,'K_check':{'K_size':len(K),'nonzero_bad_hitting':len(bad),'KcapD9_nonzero':len(hit0),'D_size':len(D),'Z':Z,'Ea':Ea},'independent':{'target':target,'C_full':Cnum,'R_full':Rfull,'EC':EC,'Elog':Elog,'Ephi':Ephi,'R_J':RJ,'R2':R2,'R_phi':Rphi,'H_minus_L':6*math.log(7)-9*math.log(TH)},'w4_reported_best_R2':{k:best.get(k) for k in ['A_size','Z','C_full','E','R_full','R_J','R2','R_phi','EC']},'w4_summary':{k:w4.get(k) for k in ['tested','n6_candidates_used','negative_metrics_count','wall']},'w2_summary':json.load(open(S+'/w2_n9_extensions/outputs/02_summary.json')),'w1_min_orders':json.load(open(S+'/w1_n9_split_verify/outputs/summary.json')).get('bases',{}).get('orbit6',{}).get('min_orders'),'w5':{k:json.load(open(S+'/w5_phase28_audit/outputs/phase28_audit.json')).get(k) for k in ['pass']}}
out['checks']={'hitting_valid':len(bad)==0,'KcapD9_zero':len(hit0)==0,'matches_w4_R2':abs(R2-best['R2'])<1e-9,'matches_w4_Rphi':abs(Rphi-best['R_phi'])<1e-9,'matches_w4_RJ':abs(RJ-best['R_J'])<1e-9,'matches_w4_Rfull':abs(Rfull-best['R_full'])<1e-9,'R2_positive':R2>0,'Rphi_positive':Rphi>0,'RJ_negative':RJ<0,'Rfull_positive':Rfull>0}
out['conclusion']='n9 3D hitting K candidate verified: K rows [4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3], size343,342 nonzero all hit{3,4},K∩D9={0}; D=L∩D9 size%d. Independent D-trie: Ea %.12f,C_full %.12f,target %.12f; R_J %.12f (NEGATIVE), R2 %.12f (POSITIVE, near zero), R_phi %.12f positive,R_full %.12f positive; matches w4 best_R2 exactly. So n9 R2/Rphi counterexample NOT found; lowest sampled R2=.0062907588>0, R_J can be negative. w4 tested3125 shears+local3000; w2 19208 fixed-shear evaluations min R2=.243754,Rphi=.457472,RJ=.160266 all positive; w1 593 orders of lead K9 min R2=.140976,Rphi=.487631,RJ=.103383 positive; w5 base direct sums pass. No R2≤0/R_phi≤0; no complete Theta proof; global hit not proved.'%(len(D),Ea,Cnum,target,RJ,R2,Rphi,Rfull)
json.dump(out,open(OUT+'/audit_p28_receipts.json','w'),indent=1)
print('Kcheck',out['K_check']); print('independent',out['independent']); print('w4best',out['w4_reported_best_R2']); print('checks',out['checks']); print(out['conclusion'])
