#!/usr/bin/env python3
r"""Phase100 rank>=2 F2 analysis/search: A=n21/n12 over B=n21,n24new,n30new."""
import itertools,json,math,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
P=7; U1=1/(2*math.cos(math.pi/7)); gamma=.04507545880914533; pstar=.5260475418008436
sys.path.insert(0,str(root/'phase96/pod_e_entropy/members/c7-e-w1/scripts')); import lib96 as L96
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
R21=np.load(root/'phase94/pod_e_entropy/members/c7-e-w1/work/R21_spec.npy').astype(float).ravel()
spec95=json.load(open(root/'phase95/pod_s_spectral/w2_n12_coset_spectrum/outputs/01_n12_coset_spectrum.json')); R12=np.array([z['Rphi_coset'] for z in spec95['spectrum']],dtype=float)
t21=np.array([0,0,3,0,0,6,0],dtype=np.int64); t12=np.array([0,0,0,5],dtype=np.int64)
def enc(t):
 t=np.asarray(t,dtype=np.int64)%7; v=0;p=1
 for d in t: v+=int(d)*p;p*=7
 return v
# build B21
B21=L96.build_B('n21'); D21=np.asarray(B21['D'],dtype=np.int64); wt21=B21['wt']; p21=U1**wt21.astype(float); p21/=p21.sum(); print('B21',D21.shape,flush=True)
# build cosets n21 0,±t for n24/n30
K21=np.array(json.load(open(root/'phase91/pod_s_spectral/w1_factor_audit/outputs/01_factor_audit.json'))['n21_current_D7721']['K_rows'],dtype=np.int64)
D10=np.array(list(itertools.product([0,1,6],repeat=10)),dtype=np.int8); D11=np.array(list(itertools.product([0,1,6],repeat=11)),dtype=np.int8)
SLd=np.zeros((7,len(D10)),dtype=np.int64); SRd=np.zeros((7,len(D11)),dtype=np.int64)
for q in range(7): SLd[q]=((D10.astype(np.int16)@K21[q,:10].astype(np.int16))%7).astype(np.int64); SRd[q]=((D11.astype(np.int16)@K21[q,10:].astype(np.int16))%7).astype(np.int64)
codeL=np.zeros(len(D10),dtype=np.int64); codeR=np.zeros(len(D11),dtype=np.int64)
for q in range(7): codeL+=SLd[q]*(7**q); codeR+=SRd[q]*(7**q)
ordL=np.argsort(codeL,kind='stable'); uq,st,ct=np.unique(codeL[ordL],return_index=True,return_counts=True); mp={int(c0):(int(s),int(n)) for c0,s,n in zip(uq,st,ct)}
def coset21(t):
 t=np.asarray(t,dtype=np.int64)%7; need=((t[:,None]-SRd)%7); needc=np.zeros(len(D11),dtype=np.int64)
 for q in range(7): needc+=need[q]*(7**q)
 blocks=[]
 for j,cc0 in enumerate(needc.tolist()):
  info=mp.get(cc0)
  if info:
   s,n=info; li=ordL[s:s+n]; blocks.append(np.concatenate([D10[li],np.tile(D11[j],(n,1))],axis=1).astype(np.int8))
 return np.concatenate(blocks,axis=0)
C0=coset21(np.zeros(7,dtype=np.int64)); Cp=coset21(t21); Cm=coset21((-t21)%7); print('cosets',len(C0),len(Cp),len(Cm),flush=True)
# B24new nested: K24 candidate A=n21,B=n3, y first3 D3, x coset n21 syndrome -U y with U at col0=-t*
w5=json.load(open(root/'phase95/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase95_single_column_audit.json')); cand={c['n']:c for c in w5['candidates']}
K24=np.array(cand[24]['K_new_rows'],dtype=np.int64); K3=K24[-1,:3]; T3=np.array(list(itertools.product([0,1,6],repeat=3)),dtype=np.int64); D3=T3[(T3@K3)%7==0]; print('D3',D3.tolist(),flush=True)
# top U K24[:7,:3]
U24=K24[:7,:3]
parts=[]; p24=[]
for y in D3:
 sy=(-(U24@y))%7; key='zero' if np.all(sy==0) else ('plus' if np.array_equal(sy,t21) else ('minus' if np.array_equal(sy,(-t21)%7) else None))
 if key is None: raise Exception('unexpected syndrome '+str(sy))
 C={'zero':C0,'plus':Cp,'minus':Cm}[key]; rows=np.concatenate([np.tile(y,(len(C),1)),C],axis=1).astype(np.int64); parts.append(rows)
 w=U1**np.sum(rows!=0,axis=1); p24.append(w/w.sum()*0+0) # fix below
D24=np.concatenate(parts,axis=0); wt24=np.sum(D24!=0,axis=1); p24=U1**wt24.astype(float); p24/=p24.sum(); print('B24new',D24.shape,flush=True)
# B30new via lib96
B30=L96.build_B('n30new'); D30=np.asarray(B30['D'],dtype=np.int64); wt30=B30['wt']; p30=U1**wt30.astype(float); p30/=p30.sum(); print('B30new',D30.shape,flush=True)
Bs={'n21':(D21,p21),'n24new':(D24,p24),'n30new':(D30,p30)}
# pmax coords
out={'gamma':gamma,'pstar':pstar,'B_stats':{},'A_scalar':{}}
for bn,(D,p) in Bs.items():
 pnz=[float(p[np.mod(D[:,j],7)!=0].sum()) for j in range(D.shape[1])]; jmax=int(np.argmax(pnz))
 out['B_stats'][bn]={'L':D.shape[1],'D':len(D),'pmax':pnz[jmax],'jmax':jmax,'pzero':float(p[np.all(D==0,axis=1)].sum()),'pnz_top5':sorted([float(x) for x in pnz],reverse=True)[:5]}
 print('Bstat',bn,out['B_stats'][bn],flush=True)
# cost evaluators for A=n21 / n12 given U rows r x L
def evalU(A,U,D,p):
 r=U.shape[0]; S=(-(U@D.T))%7; # shape r x m
 if A=='n21': R=R21; rr=7
 else: R=R12; rr=4
 code=np.zeros(len(p),dtype=np.int64)
 for q in range(r): code+=np.mod(S[q],7).astype(np.int64)*(7**q)
 return float(p@R[code]),code
# A constants
R21_0=float(R21[0]); R21_min=float(R21.min()); delta21=R21_0-R21_min; c21=float(np.min(R21[R21>R21_0+1e-9])-R21_0); r21=c21/delta21
R12_0=float(R12[0]); R12_min=float(R12.min()); delta12=R12_0-R12_min; r12=1 # compute next above0
# n12 next above zero excluding min cosets ±t12
idx12=[enc(t12),enc((-t12)%7),0]; c12=float(np.min(np.delete(R12,idx12))-R12_0); r12=c12/delta12
out['A_scalar']={'n21':{'R0':R21_0,'Rmin':R21_min,'delta':delta21,'c':c21,'r':r21,'required_eff_p':pstar,'Omax':(1-pstar)/(1+r21)},'n12':{'R0':R12_0,'Rmin':R12_min,'delta':delta12,'c':c12,'r':r12,'Rmin_rate':R12_min/12,'gamma':gamma,'impossible_rate_note':'Rmin/12=.046294699>gamma; any B with rate>=gamma gives total rate>gamma regardless U'}}
print('scalar',out['A_scalar'],flush=True)
# search rank1 P1max for each B: v in F7^L, P1=Pr(v.y in ±1)
rng=np.random.default_rng(20261000); out['P1_search']={}; t0=time.time()
for bn,(D,p) in Bs.items():
 L=D.shape[1]
 def P1(v):
  c=np.mod(D@np.asarray(v,dtype=np.int64),7); return float(p[(c==1)|(c==6)].sum())
 vals=[]
 for j in range(L):
  v=np.zeros(L,dtype=np.int64); v[j]=1; vals.append((P1(v),j))
 best=max(vals)
 # random + hillclimb mutations
 for _ in range(400):
  v=rng.integers(0,7,size=L)
  if not np.any(v): continue
  val=P1(v)
  if val>best[0]: best=(val,v.copy())
 # SA from best
 if isinstance(best[1],np.ndarray):
  cur=best[1].copy()
 else:
  cur=np.zeros(L,dtype=np.int64); cur[int(best[1])]=1
 curv=P1(cur); bestv=cur.copy(); bestval=curv; ev=20
 maxit=2000 if bn!='n30new' else 350
 for st in range(maxit):
  if time.time()-t0>25: break
  v2=cur.copy(); mode=int(rng.integers(0,3))
  if mode==0:
   i=int(rng.integers(0,L)); v2[i]=(v2[i]+int(rng.integers(1,7)))%7
  elif mode==1:
   i=int(rng.integers(0,L)); v2[i]=int(rng.integers(1,7))
  else:
   i=int(rng.integers(0,L)); k=int(rng.integers(0,L)); v2[i]=(v2[i]+int(rng.integers(1,7))*v2[k])%7
  if not np.any(v2): continue
  val=P1(v2); ev+=1; temp=.002*(1-st/maxit)+2e-5
  if val>curv or rng.random()<math.exp((val-curv)/temp): cur=v2; curv=val
  if val>bestval+1e-15: bestval=val; bestv=v2.copy()
 out['P1_search'][bn]={'P1_best':float(bestval),'v_best':bestv.tolist(),'pmax':out['B_stats'][bn]['pmax'],'exceeds_pstar':bool(bestval>pstar+1e-12),'evals':ev,'sec':round(time.time()-t0,2)}
 print('P1',bn,out['P1_search'][bn],flush=True)
# rank2/3 explicit U search minimizing cost c_A for A=n21/n12 over each B
out['rank_ge2_search']={}
for Aname in ['n21','n12']:
 r=7 if Aname=='n21' else 4; R0=R21_0 if Aname=='n21' else R12_0; delta=delta21 if Aname=='n21' else delta12
 for bn,(D,p) in Bs.items():
  L=D.shape[1]; basecost=evalU(Aname,np.zeros((r,L),dtype=np.int64),D,p)[0]
  best=(1e9,None); n_ev=0; t05=time.time()
  if bn=='n30new': nrand=30; maxit=40
  elif bn=='n24new': nrand=150; maxit=400
  else: nrand=300; maxit=800
  # targeted rank2 from top two coordinates around t* or random vectors: U rows both t* coefficients
  for _ in range(nrand):
   if time.time()-t05>8: break
   U=rng.integers(0,7,size=(r,L))
   # sometimes rank2 enforce by rows combinations
   if r>=2 and rng.random()<0.5:
    U[1]=(U[1]+int(rng.integers(1,7))*U[0])%7
   val,_=evalU(Aname,U,D,p); n_ev+=1
   if val<best[0]-1e-15: best=(val,U.copy())
  # local hillclimb from best (if none use random)
  cur=best[1].copy() if best[1] is not None else rng.integers(0,7,size=(r,L)); curv=evalU(Aname,cur,D,p)[0]; n_ev+=1
  if curv<best[0]: best=(curv,cur.copy())
  for st in range(maxit):
   if time.time()-t05>8: break
   U2=cur.copy(); mode=int(rng.integers(0,4))
   if mode==0:
    i=int(rng.integers(0,r)); j=int(rng.integers(0,L)); U2[i,j]=(U2[i,j]+int(rng.integers(1,7)))%7
   elif mode==1:
    i=int(rng.integers(0,r)); j=int(rng.integers(0,L)); U2[i,j]=int(rng.integers(0,7))
   elif mode==2:
    i=int(rng.integers(0,r)); k=int(rng.integers(0,r)); U2[i]=(U2[i]+int(rng.integers(1,7))*U2[k])%7
   else:
    i=int(rng.integers(0,r)); j=int(rng.integers(0,L)); k=int(rng.integers(0,r));
    if k!=i: U2[i]=(U2[i]+int(rng.integers(1,7))*U2[k])%7
   val,_=evalU(Aname,U2,D,p); n_ev+=1; temp=.0004*(1-st/maxit)+2e-5
   if val<curv or rng.random()<math.exp(-(val-curv)/temp): cur=U2; curv=val
   if val<best[0]-1e-15: best=(val,U2.copy())
  eff=(R0-best[0])/delta
  out['rank_ge2_search'][f'{Aname}_{bn}']={'best_cost':float(best[0]),'base_cost':basecost,'effective_p':float(eff),'pstar':pstar,'gain_delta':float((basecost-best[0])/delta),'exceeds_pstar':bool(eff>pstar+1e-12),'best_U':best[1].tolist(),'evals':n_ev,'sec':round(time.time()-t05,2)}
  print('rank search',Aname,bn,out['rank_ge2_search'][f'{Aname}_{bn}'],flush=True)
# lower bound / conclusion
out['no_go_bound']={'Q_bound':'Any U with image containing ±t* line: Q=Pr(Uy∈±t*) ≤ P1max(B)=max_v Pr(v·y∈±1); if image misses line Q=0. Cost c_A(U)=R0−delta Q + Σ_bad penalty ≥R0−delta Q. Effective p=(R0−c_A)/delta ≤ Q + (penalty contributions? negative) ≤ P1max(B). If P1max(B)≤p* for all B=n21,n24new,n30new, no rank>=2 U can beat gamma.','searched_P1_max':{k:v['P1_best'] for k,v in out['P1_search'].items()},'pstar':pstar}
out['seconds']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_rank2_nogo.json','w'),indent=2); print('DONE',out['seconds'],flush=True)
