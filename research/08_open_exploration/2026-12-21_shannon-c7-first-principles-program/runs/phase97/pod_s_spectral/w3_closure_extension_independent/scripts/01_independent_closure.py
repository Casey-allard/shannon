#!/usr/bin/env python3
"""Phase97 w3: independent reconstruction of recursive F2+additive Pareto closure and extension >300."""
import importlib.util,json,math,os,sys,time
from pathlib import Path
import numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
P96='runs/phase96/pod_e_entropy/members/c7-e-w1/scripts'
sys.path.insert(0,os.path.join(ROOT,P96));import lib96 as L
P=7;U=L.U;LN=L.LN1U
ATOMS=[3,6,9,12,15,18,21];F2A=[21,12]
# ---------- recompute atoms, pmax independently from D/wt ----------
def build_atoms():
 out={}
 for n in ATOMS:
  B=L.build_B('n%d'%n);D=B['D'];wt=B['wt'];w=U**wt.astype(float);Z=float(w.sum());p=w/Z
  pnz=[];cnt=[]
  for j in range(D.shape[1]):pnz.append(float(p[D[:,j]!=0].sum()))
  pmax=max(pnz);j=int(np.argmax(pnz))
  out[n]={'n':n,'R':float(B['R_phi']),'pmax':float(pmax),'j':j,'pnz':pnz,'R2':float(B['R2']),'RJ':float(B['RJ']),'Rfull':float(B['Rfull']),'Ea':float(B['Ea']),'target':float(B['target']),'Cfull':float(B['Cfull']),'Z':Z}
 return out
# ---------- independent q vectors for A cosets 0,t* ----------
def q_vectors():
 q={}
 for A in F2A:
  nA=A;t=L.TSTAR['n%d'%A]
  if A==12:
   T=L.L.ternary(12);Tm=L.L.ternary_mod(12).astype(np.int32);S=(Tm@L.M.K12_NP.T.astype(np.int32))%7;cc=L.L.encode_mod7(S)
   def rows(code):
    idx=np.flatnonzero(cc==code);return T[idx],(T[idx]!=0).sum(axis=1).astype(np.int16)
  else:
   E=L.L.N21CosetEngine()
   def rows(code):return E.coset(int(code))
  qq=[]
  for c in (0,1):
   code=int(L.L.encode_mod7(((c*t)%7)[None,:])[0]);X,wt=rows(code);w=U**wt.astype(float);Z=float(w.sum());qq.append(np.array([float(w[X[:,k]!=0].sum()/Z) for k in range(X.shape[1])]))
  q[A]=qq
 return q
def H(A,p,q):return max(p,float(((1-p)*q[A][0]+p*q[A][1]).max()))
def closure(atoms,q,N=300):
 dp={n:{round(atoms[n]['pmax'],14):dict(R=atoms[n]['R'],pmax=atoms[n]['pmax'],comp=('atom',n))} for n in atoms}
 tabs={A:L.scalar_coset_table('n%d'%A).tolist() for A in F2A};R0={A:tabs[A][0] for A in F2A};delta={A:tabs[A][0]-tabs[A][1] for A in F2A}
 maxF={}
 for n in range(3,N+1,3):
  cand=dict(dp.get(n,{}))
  for a in range(3,n-2,3):
   b=n-a
   if b<3 or a not in dp or b not in dp:continue
   A_=dp[a];B_=dp[b]
   for sa in A_.values():
    for sb in B_.values():
     R=sa['R']+sb['R'];pm=max(sa['pmax'],sb['pmax']);key=round(pm,14)
     if key not in cand or R<cand[key]['R']-1e-15:cand[key]=dict(R=R,pmax=pm,comp=('add',a,b))
  for A in F2A:
   m=n-A
   if m<3 or m not in dp:continue
   for sm in dp[m].values():
    pnew=H(A,sm['pmax'],q);R=sm['R']+R0[A]-delta[A]*sm['pmax'];key=round(pnew,14)
    if key not in cand or R<cand[key]['R']-1e-15:cand[key]=dict(R=R,pmax=pnew,comp=('f2',A,m))
  states=sorted(cand.values(),key=lambda s:(s['R'],-s['pmax']));pruned=[];best_pm=-1.0
  for s in states:
   if s['pmax']>best_pm+1e-13:pruned.append(s);best_pm=s['pmax']
  dp[n]={round(s['pmax'],14):s for s in pruned};maxF[n]=len(pruned)
 return dp,maxF
def main():
 t0=time.time();print('building atoms...',flush=True);atoms=build_atoms();print('atoms',{n:(atoms[n]['R'],atoms[n]['pmax'],atoms[n]['j']) for n in atoms},'sec',round(time.time()-t0,2),flush=True)
 q=q_vectors();print('q',{A:[list(map(float,q[A][0])),list(map(float,q[A][1]))] for A in F2A},flush=True)
 # load Phase96 reference
 ref=json.load(open(os.path.join(ROOT,'runs/phase96/pod_e_entropy/members/c7-e-w1/outputs/05_nested_closure.json')))
 refmap={r['n']:r for r in ref['closure']}
 dp,maxF=closure(atoms,q,300);print('N300 done sec',round(time.time()-t0,2),'maxF',max(maxF.values()),flush=True)
 diffR=[];diffpm=[];diffcomp=[];frontmismatch=[]
 for n in range(3,301,3):
  best=min(dp[n].values(),key=lambda s:s['R']);rr=refmap[n]
  diffR.append(abs(best['R']-rr['R_new']));diffpm.append(abs(best['pmax']-rr['pmax']))
  if best['comp']!=tuple(rr['comp']):diffcomp.append((n,best['comp'],rr['comp']))
  if len(dp[n])!=rr['frontier_size']:frontmismatch.append((n,len(dp[n]),rr['frontier_size']))
 print('N300 compare max_dR',max(diffR),'max_dpm',max(diffpm),'comp_mismatch',len(diffcomp),'frontier_mismatch',len(frontmismatch),diffcomp[:3],frontmismatch[:3],flush=True)
 # exact receipt validation: compare n45 DP best to w5 audited exact
 w5=json.load(open(os.path.join(ROOT,'runs/phase96/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase96_nested_audit.json')))
 # find candidate n45 exact in candidates
 cands=w5.get('candidates',[]);print('w5 candidates type',type(cands),len(cands) if hasattr(cands,'__len__') else '',flush=True)
 # baseline current records Phase96 w5 propagation
 cur96=json.load(open(os.path.join(ROOT,'runs/phase96/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase96_propagation_audit.json')))['new_DP_records']
 # extend
 NMAX=int(os.environ.get('NMAX','900'));t1=time.time();dp2,maxF2=closure(atoms,q,NMAX);print('extend N',NMAX,'sec',round(time.time()-t1,2),'maxF',max(maxF2.values()),'total',round(time.time()-t0,2),flush=True)
 # summarize
 rows=[];beyond=[]
 for n in range(3,NMAX+1,3):
  best=min(dp2[n].values(),key=lambda s:s['R']);old=float(cur96.get(str(n),{}).get('R_phi')) if isinstance(cur96.get(str(n)),dict) and 'R_phi' in cur96.get(str(n),{}) else None
  # inspect cur96 record structure if needed
  if old is None:
   v=cur96.get(str(n));old=float(v['R_phi']) if isinstance(v,dict) and 'R_phi' in v else None
  row={'n':n,'R':best['R'],'pmax':best['pmax'],'comp':best['comp'],'frontier_size':len(dp2[n])}
  if old is not None:row['R_current96']=old;row['delta_vs_current96']=old-best['R'];row['improves_current96']=bool(best['R']<old-1e-12)
  if n>300:beyond.append(row)
  rows.append(row)
 # save
 out={'atoms':{str(n):{k:v for k,v in a.items() if k!='pnz'} for n,a in atoms.items()},'q':{str(A):[q[A][0].tolist(),q[A][1].tolist()] for A in F2A},'N300_check':{'max_dR':max(diffR),'max_dpm':max(diffpm),'comp_mismatch':diffcomp,'frontier_mismatch':frontmismatch,'frontier_dist':{str(k):maxF[k] for k in maxF}},'NMAX':NMAX,'elapsed':round(time.time()-t0,2),'max_frontier':max(maxF2.values()),'rows':rows,'beyond300':beyond,'current96_sample':list(cur96.items())[:2],'improved_beyond300_count':sum(1 for r in beyond if r.get('improves_current96',False))}
 json.dump(out,open(os.path.join(OUT,'01_independent_closure.json'),'w'),indent=1)
 print('saved; beyond300 count',len(beyond),'sample',beyond[:2],flush=True)
if __name__=='__main__':main()
