#!/usr/bin/env python3
import os,sys,json,time,math
import numpy as np
MY=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); CR=os.path.abspath(os.path.join(os.path.dirname(__file__),'../../../../..'))
# build D_Bnew24 from old D3 and A21 cosets; load D_Bnew33 saved
D30=np.load(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/candidate94_Dnew.npy'); y5=D30[:,5]; X=D30[:,9:]; A21={'0':np.unique(X[y5==0],axis=0),'plus':np.unique(X[y5==1],axis=0),'minus':np.unique(X[y5==-1],axis=0)}
D33=np.load(CR+'/runs/phase95/pod_v_verify/c7-v-w4/outputs/candidate95_n33_Dnew.npy').astype(np.int8)
rows=[]
for y,target in [((-1,-1,1),'minus'),((0,0,0),'0'),((1,1,-1),'plus')]:
 Xc=A21[target]; yy=np.tile(np.array(y,dtype=np.int8),(len(Xc),1)); rows.append(np.concatenate([yy,Xc],axis=1))
D24=np.concatenate(rows,axis=0).astype(np.int8); print('D24new',D24.shape,'D33new',D33.shape,flush=True)
# coset rewards n21 from exact/normalized float values
RA0=float(json.load(open(CR+'/runs/phase95/pod_e_entropy/members/c7-e-w1/outputs/06_decimal_candidates.json'))['Bdec_Rphi']['n21']); Rmin=0.946302473908208; d21=.000595336259903839; R2=1.0258501554244877; R3=1.0709741718441768
reward=np.array([0,d21,-(R2-RA0),-(R3-RA0),-(R3-RA0),-(R2-RA0),d21])
with open(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/_exact94_A0_dec.json') as f: u=float(json.load(f)['u'])
# Actually load correct RB by matching Bnew target
XN=json.load(open(CR+'/runs/phase96/pod_v_verify/c7-v-w4/outputs/audit_phase96_nested_candidates_clean.json'))
def getRB(Bn):
 for x in XN['candidates']:
  if x['B_new']==Bn: return float(x['Rphi_Bnew'] if 'Rphi_Bnew' in x else 0)
 return None
# Bnew Rphi exact in X? candidates contain? print keys
print('XN keys',list(XN['candidates'][0].keys()),flush=True)
# load from Phase95 expanded records Bnew stats
P95=json.load(open(CR+'/runs/phase95/pod_v_verify/c7-v-w4/outputs/audit_phase95_expanded_records_clean.json'))['candidates']; RB={24:float(P95['24']['Rphi_exact']),33:float(P95['33']['Rphi_exact'])}
rng=np.random.default_rng(970728)
def search(Bn,D,target,current,B_R,seconds=15):
 wt=np.sum(D!=0,axis=1); w=(uF**wt) if False else np.power(u,wt.astype(float)); w=w/w.sum(); N,nc=D.shape
 def score(a): r=(D@a)%7; return float(np.dot(w,reward[r]))
 # single cols
 singles=[(score((lambda a:(a.__setitem__(j,1),a)[1])(np.zeros(nc,dtype=np.int64))),j) for j in range(nc)]; singles.sort(reverse=True)
 best=singles[0][0]; ba=np.zeros(nc,dtype=np.int64); ba[singles[0][1]]=1; t0=time.time(); ev=1+len(singles)
 # coordinate descent from top 4 and random 3
 def cd(a):
  r=(D@a)%7; sc=float(np.dot(w,reward[r]))
  for it in range(20):
   imp=False
   for j in rng.permutation(nc):
    y=D[:,j]; old=int(a[j]); bv=old; bs=sc; br=None
    for val in range(7):
     if val==old: continue
     rr=(r+((val-old)*y))%7; s=float(np.dot(w,reward[rr]))
     if s>bs+1e-15: bs=s; bv=val; br=rr
    if bv!=old: a[j]=bv; sc=bs; r=br; imp=True
   if not imp: break
  return a,sc
 for _,j in singles[:4]:
  a=np.zeros(nc,dtype=np.int64); a[j]=1; a,sc=cd(a); ev+=100
  if sc>best: best=sc; ba=a.copy()
 for _ in range(3):
  a=np.zeros(nc,dtype=np.int64); a[int(rng.integers(nc))]=1; a,sc=cd(a); ev+=100
  if sc>best: best=sc; ba=a.copy()
 # SA from best
 a=ba.copy(); cur=best; it=0
 while time.time()-t0<seconds:
  j=int(rng.integers(nc)); nv=int(rng.integers(0,7));
  if nv==a[j]: continue
  a2=a.copy(); a2[j]=nv; s=score(a2); ev+=1; it+=1
  T=max(1e-9,0.00015*(1-(time.time()-t0)/seconds))
  if s>cur or rng.random()<math.exp((s-cur)/T):
   a=a2; cur=s
   if s>best: best=s; ba=a2.copy()
 Rnew=B_R+RA0-best; delta=Rnew-current
 return {'Bnew':Bn,'target_n':target,'single_best':{'gain':singles[0][0],'j':singles[0][1]},'best_gain':best,'best_ell':ba.tolist(),'Rphi_best_float':Rnew,'current_float':current,'delta_vs_current':delta,'improves_current':bool(Rnew<current-1e-10),'upper_gain':float(reward.max()*w[np.any(D!=0,axis=1)].sum()),'SA_iters':it,'seconds':round(time.time()-t0,2)}
out={}
for Bn,D,target,current in [(24,D24,45,2.0458388268806997),(33,D33,54,2.4507313918908054)]:
 r=search(Bn,D,target,current,RB[Bn],seconds=12); out[str(Bn)]=r; print('SEARCH',Bn,r,flush=True)
json.dump({'phase':97,'method':'rank1 general ell on nested Bnew24,nested Bnew33 for A=n21; objective reward table; coordinate descent+SA; note single-column current uses U=-t* e_j equivalent ell e_j','results':out},open(MY+'/outputs/audit_phase97_nested_rank1_search.json','w'),indent=2); print('DONE')