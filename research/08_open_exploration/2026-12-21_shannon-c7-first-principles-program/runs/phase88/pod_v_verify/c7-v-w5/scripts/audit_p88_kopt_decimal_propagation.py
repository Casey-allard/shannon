import numpy as np, itertools, json, os, time
from decimal import Decimal,getcontext
from fractions import Fraction
from collections import Counter,defaultdict
getcontext().prec=220
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'verify_lib_ref.py')).read().split("from collections import Counter")[0])
# high precision cos(pi/7) root of 8c^3-4c^2-4c+1 via Newton
c=Decimal('0.900968867902419126236102319507445051165919162131857150053642755199782859224453230344')
for _ in range(12):
 f=8*c**3-4*c**2-4*c+1; fp=24*c**2-8*c-4; c=c-f/fp
u=Decimal(1)/(2*c); ln1u=(2*c).ln()
print('cos',str(c)[:80],'u',str(u)[:80],'ln1u',str(ln1u)[:80])
cache={}
def phi_dec(C):
 if C in cache: return cache[C]
 if C==1:
  cache[C]=Decimal(0); return Decimal(0)
 best=None
 for m in range(1,8):
  if C*m==1:
   H=Decimal(m).ln(); best=H if best is None or H<best else best
  if m==1: continue
  for k in range(1,m):
   pp=Decimal(k)/Decimal(m); var=C/Decimal(m)-Decimal(1)/Decimal(m*m)
   if var<0: continue
   den=pp*(1-pp); d=(var/den).sqrt(); b=Decimal(1)/Decimal(m)+(1-pp)*d; a=Decimal(1)/Decimal(m)-pp*d
   if a<0 or b<0: continue
   H=Decimal(0)
   if b>0: H-=Decimal(k)*b*b.ln()
   if a>0: H-=Decimal(m-k)*a*a.ln()
   if best is None or H<best: best=H
 cache[C]=best; return best
def metrics_dec(K,D):
 D=np.asarray(D); n=len(K[0]); wt=[int(np.sum(x!=0)) for x in D]; q=[(u**k)/Z for k in wt] if False else None
 w=[u**k for k in wt]; Z=sum(w); q=[x/Z for x in w]; E=sum(p*k for p,k in zip(q,wt)); target=E*ln1u; Cfull=sum(p*p for p in q); Rfull=-Cfull.ln()-target
 EC=[]; El=[]; Ep=[]
 for i in range(n):
  g={}
  for j,d in enumerate(D):
   key=tuple(int(x) for x in d[:i]); val=int(d[i])
   if key not in g: g[key]={}
   g[key][val]=g[key].get(val,Decimal(0))+q[j]
  ec=Decimal(0); en=Decimal(0); ep=Decimal(0)
  for kk,mp in g.items():
   tot=sum(mp.values(),Decimal(0))
   if len(mp)==1:
    ec+=tot; continue
   cs=[(v/tot)**2 for v in mp.values()]; C=sum(cs,Decimal(0))
   ec+=tot*C; en+=tot*(-C.ln()); ep+=tot*phi_dec(C)
  EC.append(ec); El.append(en); Ep.append(ep)
 R2=sum(El)-target; Rphi=sum(Ep)-target; RJ=-sum(x.ln() for x in EC)-target
 return dict(Z=Z,Ea=E,target=target,Cfull=Cfull,R2=R2,Rphi=Rphi,RJ=RJ,Rfull=Rfull,HminusL=Z.ln(),EC=EC,Elog=El,Ephi=Ep)
K21=[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]
K15=[[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,0,0,0,6,0,3],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0],[0,0,0,0,0,0,0,0,0,1,0,0,5,0,3]]
K9old=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
w1=json.load(open('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase87/pod_e_entropy/members/c7-e-w1/outputs/04_summary.json'))
K9prevD41=w1['new_best']['K']; K9gsC=[[0,0,1,0,0,3,0,2,6],[1,4,0,5,0,6,1,3,1],[0,0,0,0,1,3,5,6,4]]
factors=[('n9_prevD41_phase87record',K9prevD41),('n9_gsC_D47_new',K9gsC),('n15',K15),('n21',K21)]
M={}; out={}
for lab,K in factors:
 t=time.time(); D=mitm_D(K); m=metrics_dec(K,D); M[lab]={'results':m}; print('DEC',lab,'D',len(D),'sec',round(time.time()-t,2),flush=True)
 for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']: print(' ',k,str(m[k])[:240]); out[lab]={k:str(m[k]) for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']}
def addprod(labels):
 fs=[M[lab]['results'] for lab in labels]; outm={}
 for k in ['Ea','target','R2','Rphi','RJ','Rfull','HminusL']: outm[k]=sum((f[k] for f in fs),Decimal(0))
 outm['Cfull']=Decimal(1); outm['Z']=Decimal(1)
 for f in fs: outm['Cfull']*=f['Cfull']; outm['Z']*=f['Z']
 outm['HminusL']=outm['Z'].ln(); return outm
cand30=addprod(['n21','n9_gsC_D47_new']); old30=addprod(['n15','n15']); prior30=addprod(['n21','n9_prevD41_phase87record']); print('=== n30 candidate n21+gsC_D47_new',flush=True)
for k,v in cand30.items(): print(k,str(v)[:260]); out['n30_candidate']={k:str(v) for k,v in cand30.items()}
print('=== n30 baseline n15^2',flush=True)
for k,v in old30.items(): print(k,str(v)[:260]); out['n30_baseline']={k:str(v) for k,v in old30.items()}
print('=== n30 candidate minus baseline Rphi',str(cand30['Rphi']-old30['Rphi']))
out['delta_n30_Rphi_candidate_minus_baseline']=str(cand30['Rphi']-old30['Rphi'])
out['n30_prior_D41_phase87record']={k:str(v) for k,v in prior30.items()}; out['delta_n30_Rphi_new_minus_priorD41']=str(cand30['Rphi']-prior30['Rphi']);
print('=== n30 prior D41 record Rphi',str(prior30['Rphi']))
print('=== delta n9 gsC lower prior D41 delta',str(M['n9_gsC_D47_new']['results']['Rphi']-M['n9_prevD41_phase87record']['results']['Rphi']))
print('=== delta new gsC n30 minus prior D41 n30 Rphi',str(cand30['Rphi']-prior30['Rphi']))
print('=== gsC n9 2x',str(2*M['n9_gsC_D47_new']['results']['Rphi']),'3x',str(3*M['n9_gsC_D47_new']['results']['Rphi']))
json.dump(out,open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','independent_phase88_kopt_decimal_propagation.json'),'w'),indent=1)
