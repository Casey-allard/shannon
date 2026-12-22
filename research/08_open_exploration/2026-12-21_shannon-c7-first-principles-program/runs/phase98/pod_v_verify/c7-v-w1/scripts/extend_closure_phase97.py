#!/usr/bin/env python3
"""Independent Phase97 recursive closure DP extension with rank/D metadata. Atoms n3..n21; operations additive direct product (R sum,pmax max) and nested single-column F2 A=n21/n12 (R'=R_B+R_A0-delta_A pmax_B; pmax'=H_A(pmax_B)). Compare Phase96 exact final; extend N (argv1 default600); compare additive-only baseline of Phase95 current primitives."""
import sys,json,time,itertools,pickle,gzip,math
from pathlib import Path
import numpy as np
N=int(sys.argv[1]) if len(sys.argv)>1 else 600
P=Path('outputs');root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program'
load=lambda p:json.load(open(P/p));rl=lambda p:json.load(open(root+'/'+p));mp=load('own_map_fixedpoints_phase97.json');q21=( [float(x) for x in mp['A']['n21']['q0']],[float(x) for x in mp['A']['n21']['qt']]);q12=([float(x) for x in mp['A']['n12']['q0']],[float(x) for x in mp['A']['n12']['qt']]);Q={'n21':q21,'n12':q12}
R_A0={'n21':float(mp['A']['n21']['R0']),'n12':float(mp['A']['n12']['R0'])};deltaA={'n21':float(mp['A']['n21']['delta']),'n12':float(mp['A']['n12']['delta'])};nA={'n21':21,'n12':12};rankA={'n21':7,'n12':4};D_A={'n21':(7721,7517),'n12':(153,149)}
def HA(A,p):
 q0,qt=Q[A];best=-1.0;arg=-1
 for k in range(len(q0)):
  v=(1.0-p)*q0[k]+p*qt[k]
  if v>best:best=v;arg=k
 return (best,arg) if best>p else (p,-1)
# build atom D sets to get counts at pmax coordinate and D size
K3=np.array([[1,2,3]],dtype=np.int64)
def enum(K):
 X=np.array(list(itertools.product((-1,0,1),repeat=K.shape[1])),dtype=np.int8);return X[np.all((X.astype(np.int64)@K.T)%7==0,axis=1)]
D3=enum(K3);fa=rl('runs/phase91/pod_s_spectral/w1_factor_audit/outputs/01_factor_audit.json');K6=np.array(fa['n6_K6min_D11']['K_rows'],dtype=np.int64);D6=enum(K6);K9=np.array([[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]],dtype=np.int64);D9=enum(K9)
D12=pickle.load(gzip.open(root+'/runs/phase95/pod_v_verify/c7-v-w1/outputs/own_n33_candidate_D_phase95.pkl.gz','rb'));D30,W30=D12;D21s=pickle.load(gzip.open(root+'/runs/phase94/pod_v_verify/c7-v-w1/outputs/own_n30_candidate_D_phase94.pkl.gz','rb'));D30full,W30full=D21s
# extract coset zeros as before
prefs=list({tuple(int(v) for v in row) for row in D30full[:,:9]});yrep=next(p for p in prefs if p[5]==0);mask=np.all(D30full[:,:9]==np.array(yrep,dtype=np.int8),axis=1);D21=D30full[mask,9:]
prefs12=list({tuple(int(v) for v in row) for row in D30[:,:21]});arep=next(p for p in prefs12 if p[10]==0);mask12=np.all(D30[:,:21]==np.array(arep,dtype=np.int8),axis=1);D12zero=D30[mask12,21:]
# plus cosets for A count metadata
yrep_p=next(p for p in prefs if p[5]==1);maskp=np.all(D30full[:,:9]==np.array(yrep_p,dtype=np.int8),axis=1);D21plus=D30full[maskp,9:]
arep_p=next(p for p in prefs12 if p[10]==-1);maskp12=np.all(D30[:,:21]==np.array(arep_p,dtype=np.int8),axis=1);D12plus=D30[maskp12,21:]
cntA={'n21':{},'n12':{}}
for A,D0,Dp in [('n21',D21,D21plus),('n12',D12zero,D12plus)]:
 cntA[A]['0_0']=[int(np.sum(D0[:,k]==0)) for k in range(D0.shape[1])];cntA[A]['0_nz']=[int(D0.shape[0]-x) for x in cntA[A]['0_0']];cntA[A]['p_0']=[int(np.sum(Dp[:,k]==0)) for k in range(Dp.shape[1])];cntA[A]['p_nz']=[int(Dp.shape[0]-x) for x in cntA[A]['p_0']];print('cntA',A,'sizes',D0.shape[0],Dp.shape[0],'arg13',[(k,cntA[A]['0_0'][k],cntA[A]['0_nz'][k],cntA[A]['p_0'][k],cntA[A]['p_nz'][k]) for k in ([13] if A=='n21' else [10])])
D15raw=pickle.load(open(root+'/runs/phase81/pod_v_verify/c7-v-w1/outputs/own_Dsets_phase81.pkl','rb'))['D15'];D15=np.array([d for d,w,t in D15raw],dtype=np.int8)
from own_n18new_eval import D_mitm
K18=np.array(rl('runs/phase79/pod_v_verify/c7-v-w1/outputs/own_factors_phase79.json')['n18_D2069']['K'],dtype=np.int64);D18=D_mitm(K18.tolist());D18=np.array([d for d,w,t in D18],dtype=np.int8)
Ds={3:D3,6:D6,9:D9,12:D12zero,15:D15,18:D18,21:D21};ranks={3:1,6:2,9:3,12:4,15:5,18:6,21:7};Uval=0.5549581320873711914221948
atoms={}
for n,X in Ds.items():
 wt=np.count_nonzero(X,axis=1);w=Uval**wt;Z=float(w.sum());pn=[]
 for j in range(X.shape[1]):
  m=X[:,j]!=0;pn.append(float(w[m].sum()/Z))
 j=int(np.argmax(pn));pm=pn[j];cz=int(np.sum(X[:,j]==0));cnz=int(len(X)-cz);atoms[n]={'R':float(load('source_w2_recursive_closure_exact180.json')['atoms'][str(n)]['R']),'pmax':pm,'rank':ranks[n],'D':len(X),'cz':cz,'cnz':cnz,'j':j,'comp':('atom',n)};print('atom',n,'pmax',pm,'counts',cz,cnz,'D',len(X),flush=True)
# DP
dp={n:{round(a['pmax'],14):dict(a)} for n,a in atoms.items()};maxfs=0
t0=time.time()
for n in range(3,N+1,3):
 cand={}
 for s in dp.get(n,{}).values():cand[round(s['pmax'],14)]=dict(s)
 # additive a<=b
 for a in range(3,n//2+1,3):
  b=n-a
  if a not in dp or b not in dp:continue
  for sa in dp[a].values():
   for sb in dp[b].values():
    R=sa['R']+sb['R'];pm=sa['pmax'] if sa['pmax']>=sb['pmax'] else sb['pmax'];key=round(pm,14);cur=cand.get(key)
    if cur is None or R<cur['R']-1e-15:
     src=sa if sa['pmax']>=sb['pmax'] else sb
     cand[key]={'R':R,'pmax':pm,'rank':sa['rank']+sb['rank'],'D':sa['D']*sb['D'],'cz':src['cz'],'cnz':src['cnz'],'comp':('add',a,b)}
 # F2
 for A in ['n21','n12']:
  m=n-nA[A]
  if m<3 or m not in dp:continue
  for sm in dp[m].values():
   pnew,argk=HA(A,sm['pmax']);R=sm['R']+R_A0[A]-deltaA[A]*sm['pmax'];key=round(pnew,14);cur=cand.get(key)
   if cur is None or R<cur['R']-1e-15:
    Dnew=sm['cz']*D_A[A][0]+sm['cnz']*D_A[A][1]
    if argk==-1:
     cz=sm['cz']*D_A[A][0];cnz=sm['cnz']*D_A[A][1]
    else:
     cz=sm['cz']*cntA[A]['0_0'][argk]+sm['cnz']*cntA[A]['p_0'][argk];cnz=sm['cz']*cntA[A]['0_nz'][argk]+sm['cnz']*cntA[A]['p_nz'][argk]
    cand[key]={'R':R,'pmax':pnew,'rank':sm['rank']+rankA[A],'D':Dnew,'cz':cz,'cnz':cnz,'comp':('f2',A,m,argk)}
 states=sorted(cand.values(),key=lambda s:(s['R'],-s['pmax']));pr=[]
 best=-1.0
 for s in states:
  if s['pmax']>best+1e-13:pr.append(s);best=s['pmax']
 dp[n]={round(s['pmax'],14):s for s in pr};maxfs=max(maxfs,len(pr))
print('DP N',N,'sec',round(time.time()-t0,2),'maxfront',maxfs,flush=True)
# save summary; rank/D for states whose pmax coordinate stays B (arg=-1) are exact; for arg!=-1 cz/cnz placeholder not used for R/rank/D? D uses only sm counts exact; rank exact; cz/cnz only needed for future nested D when this state selected as B! Need fix counts for arg!=-1 eventually; for now store D/rank exact independent of cz? Dnew used sm cz/cnz which are exact for existing state; yes if previous state's cz/cnz maybe placeholder wrong when selected arg!=-1. We'll detect/fix separately.
best={}
for n in range(3,N+1,3):
 st=min(dp[n].values(),key=lambda s:s['R']);best[n]={'R':st['R'],'pmax':st['pmax'],'rank':st['rank'],'D':st['D'],'comp':st['comp'],'frontier':len(dp[n])}
# compare Phase96 exact R for <=300
phase96={int(k):float(v['R']) for k,v in load('source_w2_recursive_closure_exact180.json')['all_best_24_300'].items()};md=max(abs(best[n]['R']-phase96[n]) for n in phase96 if n in best);print('phase96 allbest maxdiff',md,flush=True)
# additive-only baseline from Phase95 current primitives (atoms+8 bases+n27,n30) values from w5 p95
w95=rl('runs/phase95/pod_e_entropy/members/c7-e-w5/submission.json');prim={n:atoms[n]['R'] for n in atoms};prim.update({27:float(w95['baseline_n27']['R_phi_decimal300']),30:float(w95['baseline_n30_new']['R_phi_decimal300'])});E=load('own_eight_base_records_exact_phase95.json');
for r in E['records']:prim[r['n']]=float(r['exact']['R_phi'])
INF=1e99;base=[INF]*(N+1);base[0]=0.0
# unbounded additive min-plus coin DP
for n in range(3,N+1,3):
 b=INF;bc=None
 for L,R in prim.items():
  if L<=n and base[n-L]+R<b:b=base[n-L]+R;bc=L
 base[n]=b
strict=[]
for n in range(303,N+1,3):
 if best[n]['R']<base[n]-1e-12:strict.append({'n':n,'R':best[n]['R'],'additive_baseline':base[n],'gain':base[n]-best[n]['R'],'rank':best[n]['rank'],'D':best[n]['D'],'pmax':best[n]['pmax'],'comp':best[n]['comp']})
print('strict beyond300',len(strict),'of',len(list(range(303,N+1,3))),'first',strict[:2],'last',strict[-2:],flush=True)
imp_le=[{'n':n,'R':best[n]['R'],'phase96':phase96.get(n),'diff':best[n]['R']-phase96.get(n,0)} for n in range(3,301,3) if n in phase96 and best[n]['R']<phase96[n]-1e-12];print('improved <=300 vs Phase96',len(imp_le),imp_le[:3],flush=True)
out={'N':N,'seconds':round(time.time()-t0,2),'maxfront':maxfs,'phase96_maxdiff':md,'atoms':{str(n):{k:v for k,v in a.items()} for n,a in atoms.items()},'best_24_300_check':{str(n):best[n] for n in range(3,301,3)},'strict_lower_vs_additive_baseline_gt300_count':len(strict),'strict_lower_gt300':strict,'improved_le300_vs_phase96':imp_le,'allbest':{str(n):best[n] for n in range(3,N+1,3)}};json.dump(out,open(P/('own_closure_extend_N%d_phase97.json'%N),'w'),indent=1)
print('written N',N,flush=True)
