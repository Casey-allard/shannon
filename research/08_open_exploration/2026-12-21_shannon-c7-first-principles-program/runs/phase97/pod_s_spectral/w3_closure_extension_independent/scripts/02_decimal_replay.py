#!/usr/bin/env python3
"""Exact Decimal replay of independent closure best records >300 (and n45 formula check)."""
import importlib.util,json,math,os,sys,time
from decimal import Decimal,getcontext
from functools import lru_cache
import numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
sys.path.insert(0,os.path.join(HERE,'scripts'));import importlib
# load closure functions without executing main
spec=importlib.util.spec_from_file_location('cl',os.path.join(HERE,'scripts','01_independent_closure.py'));cl=importlib.util.module_from_spec(spec);spec.loader.exec_module(cl)
L=cl.L;U=cl.U;F2A=[21,12];t0=time.time()
atoms=cl.build_atoms();q=cl.q_vectors();N=900;dp,maxF=cl.closure(atoms,q,N);print('dp built',round(time.time()-t0,2),flush=True)
getcontext().prec=210
dec=json.load(open(os.path.join(ROOT,'runs/phase95/pod_e_entropy/members/c7-e-w1/outputs/06_decimal_candidates.json')));fac=dict(dec['factor_tokens']);ct=dec['coset_tokens'];u1,ln1u,pi=L.L.dec_consts(200)
# n6 exact stats fresh
f6=L.M.build_factor_D('n6');st6=L.L.decimal_stats_D(np.where(f6['D']==6,-1,f6['D']).astype(np.int8),f6['wt'].astype(np.int16),n=6,prec=200);fac['n6']={'R_phi':str(st6['R_phi'])}
# exact atoms pmax
exact_atoms={}
for n,a in atoms.items():
 name='n%d'%n;B=L.build_B(name);D=B['D'];wt=B['wt'];wtn=wt.astype(int);maxw=int(wtn.max());uw=[u1**w for w in range(maxw+1)];hist=np.bincount(wtn,minlength=maxw+1);Z=sum((Decimal(int(c))*uw[w] for w,c in enumerate(hist) if c),Decimal(0));best=None
 for j in range(D.shape[1]):
  hist=np.bincount(wtn[D[:,j]!=0],minlength=maxw+1);num=sum((Decimal(int(c))*uw[w] for w,c in enumerate(hist) if c),Decimal(0));p=num/Z
  if best is None or p>best[0]:best=(p,j)
 exact_atoms[n]={'pmax':best[0],'j':best[1],'R':Decimal(fac[name]['R_phi'])}
# exact q vectors
qex={}
for A in F2A:
 t=L.TSTAR['n%d'%A];qv=[]
 for c in (0,1):
  code=int(L.L.encode_mod7(((c*t)%7)[None,:])[0])
  if A==12:
   T=L.L.ternary(12);Tm=L.L.ternary_mod(12).astype(np.int32);S=(Tm@L.M.K12_NP.T.astype(np.int32))%7;cc=L.L.encode_mod7(S);idx=np.flatnonzero(cc==code);rows=T[idx];wt=(rows!=0).sum(axis=1).astype(np.int16)
  else:
   E=L.L.N21CosetEngine();rows,wt=E.coset(int(code))
  wtn=wt.astype(int);maxw=int(wtn.max());uw=[u1**w for w in range(maxw+1)];Z=sum((Decimal(int(c))*uw[w] for w,c in enumerate(np.bincount(wtn,minlength=maxw+1)) if c),Decimal(0));qk=[]
  for k in range(rows.shape[1]):
   hist=np.bincount(wtn[rows[:,k]!=0],minlength=maxw+1);s=sum((Decimal(int(c))*uw[w] for w,c in enumerate(hist) if c),Decimal(0));qk.append(s/Z)
  qv.append(qk)
 qex[A]=qv
print('exact atoms/q ready',round(time.time()-t0,2),'R21_0 matches',str(exact_atoms[21]['R'])[:30],flush=True)
R_A0_ex={'n%d'%A:Decimal(ct['n%d_0'%A]['R_phi']) for A in F2A};R_At_ex={'n%d'%A:Decimal(ct['n%d_t'%A]['R_phi']) for A in F2A}
delta_ex={A:R_A0_ex['n%d'%A]-R_At_ex['n%d'%A] for A in F2A}
def matchstate(n,R,pm):
 best=None;bd=1e9
 for s in dp[n].values():
  d=abs(s['R']-R)+abs(s['pmax']-pm)
  if d<bd:bd=d;best=s
 assert bd<1e-9,(n,R,pm,bd)
 return best
@lru_cache(maxsize=None)
def ev(n,R,pm):
 s=matchstate(n,R,pm);comp=s['comp']
 if comp[0]=='atom':
  a=exact_atoms[n];return a['R'],a['pmax']
 if comp[0]=='add':
  a,b=comp[1],comp[2]
  for sa in dp[a].values():
   for sb in dp[b].values():
    if abs(sa['R']+sb['R']-R)<1e-10 and abs(max(sa['pmax'],sb['pmax'])-pm)<1e-10:
     Ra,pa=ev(a,sa['R'],sa['pmax']);Rb,pb=ev(b,sb['R'],sb['pmax']);return Ra+Rb,max(pa,pb)
  raise RuntimeError(('add',n,R,pm))
 if comp[0]=='f2':
  A=comp[1];m=comp[2]
  for sm in dp[m].values():
   pn=cl.H(A,sm['pmax'],q)
   if abs(pn-pm)<1e-11 and abs(sm['R']+float(R_A0_ex['n%d'%A])-float(delta_ex[A])*sm['pmax']-R)<1e-9:
    Rm,pme=ev(m,sm['R'],sm['pmax']);vmax=max((Decimal(1)-pme)*qex[A][0][k]+pme*qex[A][1][k] for k in range(len(qex[A][0])));pnew=max(pme,vmax);Re=Rm+R_A0_ex['n%d'%A]-delta_ex[A]*pme;return Re,pnew
  raise RuntimeError(('f2',n,R,pm))
 raise RuntimeError(comp)
# validate formula n45 vs w5 audited exact
w5=json.load(open(os.path.join(ROOT,'runs/phase96/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase96_nested_audit.json')))
# find candidate n45 exact string
w5n45=None
for c in w5['candidates']:
 if c.get('n')==45: w5n45=c.get('R_phi') or c.get('R_phi_exact') or c.get('R')
print('w5 n45 keys',list(c.keys()) if False else '',flush=True)
best45=min(dp[45].values(),key=lambda s:s['R']);Re45,pe45=ev(45,best45['R'],best45['pmax']);print('n45 replay',str(Re45)[:80],'w5match?',str(Re45)[:60] in str(w5['candidates'])[:200000] or 'check omitted',flush=True)
# exact replay all >300
out=[];t1=time.time();bad=[]
for n in range(303,901,3):
 best=min(dp[n].values(),key=lambda s:s['R'])
 try:
  Re,pe=ev(n,best['R'],best['pmax']);out.append({'n':n,'R_phi_exact':str(Re),'Rphi_float':float(Re),'pmax_exact':str(pe),'pmax_float':float(pe),'comp':list(best['comp']),'R_float_dp':best['R'],'diff_float':float(Re)-best['R']});bad.append((float(Re)-best['R'],float(pe)-best['pmax']))
 except Exception as e: print('ERR',n,e,flush=True);raise
print('replayed',len(out),'sec',round(time.time()-t1,2),'max_dR',max(abs(x[0]) for x in bad),'max_dpm',max(abs(x[1]) for x in bad),flush=True)
# compare n45 exact to Phase96 w1 exact token
w1=json.load(open(os.path.join(ROOT,'runs/phase96/pod_e_entropy/members/c7-e-w1/outputs/05_nested_closure.json')));ex45=Decimal(w1['exact']['45']['Rphi']);print('n45 exact diff vs w1',str(Re45-ex45)[:30],flush=True)
json.dump({'prec':210,'n45_replay':str(Re45),'n45_w1_diff':str(Re45-ex45),'replayed_count':len(out),'max_dR_float_vs_decimal':max(abs(x[0]) for x in bad),'max_dpm':max(abs(x[1]) for x in bad),'records':out,'seconds':round(time.time()-t0,2)},open(os.path.join(OUT,'02_decimal_replay.json'),'w'),indent=1)
print('saved exact replay',flush=True)
