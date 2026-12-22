#!/usr/bin/env python3
r"""Phase72 n21 D6207 / n24 D22759 order/edit/shear search with compact safe evaluator."""
import itertools,json,math,sys,time,functools
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
@functools.lru_cache(maxsize=None)
def phic(Cr): return T.phi(Cr)
def evald_safe(D,w,n):
 # compact group IDs no base-7 overflow at n24
 w=np.asarray(w,float); w=w/w.sum(); ml=len(w); gid=np.zeros(ml,dtype=np.int64); EC=[];Eneg=[];Ephi=[]
 for i in range(n):
  digit=D[:,i]; pair=gid*7+digit
  upair,newgid=np.unique(pair,return_inverse=True)
  nold=int(gid.max())+1 if ml else 0
  mp=np.bincount(gid,weights=w,minlength=nold)
  mq=np.bincount(newgid,weights=w,minlength=len(upair))
  old_of_pair=upair//7
  grp=(mq/np.maximum(mp[old_of_pair],1e-300))**2
  C=np.bincount(old_of_pair,weights=grp,minlength=nold); C=np.clip(C,1/7,1)
  EC.append(float(np.sum(mp*C))); Eneg.append(float(np.sum(mp*(-np.log(C))))); ph=np.array([phic(round(float(c),11)) for c in C]); Ephi.append(float(np.sum(mp*ph))); gid=newgid
 target=float(np.sum(w*np.sum(D!=0,axis=1))*LN)
 return {'D':ml,'R2':float(np.sum(Eneg)-target),'Rphi':float(np.sum(Ephi)-target),'RJ':-float(np.sum(np.log(EC)))-target,'Rfull':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'Cfull':float(np.sum(w*w)),'EC':EC}
def kern(rows,n):
 D=np.array(list(itertools.product([0,1,6],repeat=n)),dtype=np.int64); mask=np.ones(len(D),bool)
 for r in rows: mask &= ((D@np.array(r,dtype=np.int64))%P)==0
 return D[mask]
def prod(A,B): return np.array([np.concatenate([a,b]) for a in A for b in B],dtype=np.int64)
D9box=np.array(list(itertools.product([0,1,6],repeat=9)),dtype=np.int64)
def D18_MITM(K):
 K=np.asarray(K,dtype=np.int64)%P; SL=np.zeros(len(D9box),dtype=np.int64); SR=np.zeros(len(D9box),dtype=np.int64)
 for r in K: SL=SL*P+((D9box@r[:9])%P); SR=SR*P+((D9box@r[9:])%P)
 by={}
 for i,c in enumerate(SL.tolist()): by.setdefault(c,[]).append(i)
 pairs=[]
 for j,c in enumerate(SR.tolist()):
  t=c; ds=[0]*6
  for q in range(5,-1,-1): ds[q]=t%7; t//=7
  need=0
  for q in range(6): need=need*7+((-ds[q])%7)
  if need in by:
   for i in by[need]: pairs.append((i,j))
 D=np.empty((len(pairs),18),dtype=np.int64)
 for q,(i,j) in enumerate(pairs): D[q,:9]=D9box[i]; D[q,9:]=D9box[j]
 return D
co6=np.array(list(itertools.product(range(7),repeat=6)),dtype=np.int16); co7=np.array(list(itertools.product(range(7),repeat=7)),dtype=np.int16)
def hit6(K):
 V=(co6@(np.asarray(K,dtype=np.int16))%7); ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; return bool(ok.all()),int(np.sum(~ok))
def hit7(K):
 V=(co7@(np.asarray(K,dtype=np.int16))%7); ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; return bool(ok.all()),int(np.sum(~ok))
K18=np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],dtype=np.int64)
K6=np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=np.int64); KL=np.array([[1,2,3]],dtype=np.int64)
D18=D18_MITM(K18); D6=kern(K6,6); Dline=kern(KL,3)
w18=U1**np.sum(D18!=0,axis=1); w6=U1**np.sum(D6!=0,axis=1); wl=U1**np.sum(Dline!=0,axis=1)
r18=evald_safe(D18,w18,18); r6=evald_safe(D6,w6,6); rl=evald_safe(Dline,wl,3)
D21=prod(D18,Dline); w21=U1**np.sum(D21!=0,axis=1); r21=evald_safe(D21,w21,21)
D24=prod(D18,D6); w24=U1**np.sum(D24!=0,axis=1); r24=evald_safe(D24,w24,24)
K21=np.zeros((7,21),dtype=np.int64); K21[:6,:18]=K18; K21[6,18:]=KL
K24=np.zeros((8,24),dtype=np.int64); K24[:6,:18]=K18; K24[6:,18:]=K6
print('BASE D18',len(D18),'D21',len(D21),'Rphi21',r21['Rphi'],'R2',r21['R2'],'D24',len(D24),'Rphi24',r24['Rphi'],'R2',r24['R2'],flush=True)
out={'K18_rows':K18.tolist(),'K21_rows':K21.tolist(),'K24_rows':K24.tolist(),'base_n21':{k:r21[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']},'base_n24':{k:r24[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}}
t0=time.time(); rng=np.random.default_rng(20261272); BUDGET=100.0
# quick rank/hit baseline
print('baseline rank/hit21',T.rank_mod(K21.tolist(),21),hit7(K21)[1],'rank/hit24',T.rank_mod(K24.tolist(),24),'sec',round(time.time()-t0,1),flush=True)
# sign flips
for nm,D,w,K,n in [('n21',D21,w21,K21,21),('n24',D24,w24,K24,24)]:
 Ds=D.copy(); Ds[:,0]=(-Ds[:,0])%P; rs=evald_safe(Ds,w,n); out['sign_flip_'+nm]={'Rphi':rs['Rphi'],'R2':rs['R2'],'Rphi_diff':rs['Rphi']-(r21['Rphi'] if nm=='n21' else r24['Rphi']),'R2_diff':rs['R2']-(r21['R2'] if nm=='n21' else r24['R2'])}; print('signflip',nm,out['sign_flip_'+nm],flush=True)
# order searches
def order_search(nm,D,w,base,n,randN,annealN):
 cache={}
 def ev(p):
  p=tuple(int(x) for x in p)
  if p not in cache: cache[p]=evald_safe(D[:,p],w,n)
  return cache[p]
 best=(base['Rphi'],tuple(range(n)),base); bestR2=(base['R2'],tuple(range(n)),base); bestRJ=(base['RJ'],tuple(range(n)),base)
 for a in range(n):
  for b in range(a+1,n):
   p=list(range(n)); p[a],p[b]=p[b],p[a]; rr=ev(p)
   if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr); print('ORDER IMPROVE',nm,best[0],p,flush=True)
   if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
   if rr['RJ']<bestRJ[0]-1e-14: bestRJ=(rr['RJ'],tuple(p),rr)
 for _ in range(randN):
  if time.time()-t0>BUDGET*0.55: break
  p=rng.permutation(n).tolist(); rr=ev(p)
  if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr); print('RAND IMPROVE',nm,best[0],p,flush=True)
  if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
  if rr['RJ']<bestRJ[0]-1e-14: bestRJ=(rr['RJ'],tuple(p),rr)
 perm=list(best[1]); cur=best[0]; aev=0
 for st in range(annealN):
  if time.time()-t0>BUDGET*0.70: break
  a,b=rng.choice(n,2,replace=False); p=perm[:]; p[a],p[b]=p[b],p[a]; rr=ev(p); aev+=1
  temp=.002*(1-st/annealN)+1e-5
  if rr['Rphi']<cur or rng.random()<math.exp(-(rr['Rphi']-cur)/temp): perm=p; cur=rr['Rphi']
  if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr); print('ANNEAL IMPROVE',nm,best[0],p,flush=True)
  if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
  if rr['RJ']<bestRJ[0]-1e-14: bestRJ=(rr['RJ'],tuple(p),rr)
 print('ORDER',nm,'unique',len(cache),'bestRphi',best[0],'bestR2',bestR2[0],bestR2[1],'sec',round(time.time()-t0,1),flush=True)
 return {'unique_evals':len(cache),'swaps':n*(n-1)//2,'random_perms':randN,'anneal_evals':aev,'best_Rphi':{'value':best[0],'perm':list(best[1]),'R2':best[2]['R2']},'best_R2':{'value':bestR2[0],'perm':list(bestR2[1]),'Rphi':bestR2[2]['Rphi']},'best_RJ':{'value':bestRJ[0],'perm':list(bestRJ[1]),'Rphi':bestRJ[2]['Rphi']}}
out['order_n21']=order_search('n21',D21,w21,r21,21,40,80); out['order_n24']=order_search('n24',D24,w24,r24,24,20,40)
json.dump(out,open(OUT/'01_deep.json','w'),indent=2)
# n21 single edits in K18 block/free columns sample 60
srt=time.time(); E21=[]; tried=0; hitk=0; rankk=0
free18=[4,6,7,8,10,11,12,13,14,15,16,17]
while tried<60 and time.time()-srt<15:
 i=int(rng.integers(0,6)); j=int(rng.choice(free18)); val=int(rng.integers(0,P));
 if val==K18[i,j]: val=(val+1)%P
 tried+=1; K18p=K18.copy(); K18p[i,j]=val
 if T.rank_mod(K18p.tolist(),18)!=6: continue
 rankk+=1; ok,bad=hit6(K18p)
 if not ok: continue
 hitk+=1; D18p=D18_MITM(K18p); D21p=prod(D18p,Dline); w=U1**np.sum(D21p!=0,axis=1); rr=evald_safe(D21p,w,21); E21.append({'edit':[i,j,val],'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2'],'RJ':rr['RJ'],'K18_rows':K18p.tolist()})
E21.sort(key=lambda z:z['Rphi']); out['n21_single_edits_sample']={'tried':tried,'rankok':rankk,'hitting':hitk,'seconds':round(time.time()-srt,1),'best_Rphi':E21[0] if E21 else None,'top5':[{k:v for k,v in e.items() if k!='K18_rows'} for e in E21[:5]]}; print('n21 edits',tried,rankk,hitk,E21[0]['Rphi'] if E21 else None,'sec',round(time.time()-srt,1),flush=True)
# n21 lower-left line shear t random20
srt=time.time(); ll21=[]
for _ in range(20):
 tvec=rng.integers(0,P,size=18); mask=np.all((D18@tvec)%P==0,axis=1); Dsub=D18[mask]
 if len(Dsub)==0: continue
 Dp=prod(Dsub,Dline); w=U1**np.sum(Dp!=0,axis=1); rr=evald_safe(Dp,w,21); ll21.append({'D':len(Dp),'Rphi':rr['Rphi'],'R2':rr['R2'],'RJ':rr['RJ']})
ll21.sort(key=lambda z:z['Rphi']); out['n21_lower_left_line_shear']={'samples':len(ll21),'seconds':round(time.time()-srt,1),'best_Rphi':ll21[0] if ll21 else None,'all_best5':ll21[:5]}; print('ll21',ll21[:3],flush=True)
# n24 single edits K18 block sample16 + K6 row sample12
srt=time.time(); E24=[]; tried24=0; hit24=0
while tried24<16 and time.time()-srt<12:
 i=int(rng.integers(0,6)); j=int(rng.choice(free18)); val=int(rng.integers(0,P));
 if val==K18[i,j]: val=(val+1)%P
 tried24+=1; Kp=K18.copy(); Kp[i,j]=val
 if T.rank_mod(Kp.tolist(),18)!=6: continue
 ok,bad=hit6(Kp)
 if not ok: continue
 hit24+=1; Dp=D18_MITM(Kp); D24p=prod(Dp,D6); w=U1**np.sum(D24p!=0,axis=1); rr=evald_safe(D24p,w,24); E24.append({'edit':[i,j,val],'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2'],'K18_rows':Kp.tolist()})
E24.sort(key=lambda z:z['Rphi']); out['n24_single_edits_K18_sample']={'tried':tried24,'hitting':hit24,'seconds':round(time.time()-srt,1),'best_Rphi':E24[0] if E24 else None,'top3':[{k:v for k,v in e.items() if k!='K18_rows'} for e in E24[:3]]}; print('n24 editsK18',tried24,hit24,E24[0]['Rphi'] if E24 else None,'sec',round(time.time()-srt,1),flush=True)
# n24 lower-left K6 shear t5,t6 random20
srt=time.time(); ll24=[]
for _ in range(20):
 t5=rng.integers(0,P,size=18); t6=rng.integers(0,P,size=18); mask=np.all((D18@t5)%P==0,axis=1)&np.all((D18@t6)%P==0,axis=1); Dsub=D18[mask]
 if len(Dsub)==0: continue
 Dp=prod(Dsub,D6); w=U1**np.sum(Dp!=0,axis=1); rr=evald_safe(Dp,w,24); ll24.append({'D':len(Dp),'Rphi':rr['Rphi'],'R2':rr['R2'],'RJ':rr['RJ']})
ll24.sort(key=lambda z:z['Rphi']); out['n24_lower_left_K6_shear']={'samples':len(ll24),'seconds':round(time.time()-srt,1),'best_Rphi':ll24[0] if ll24 else None,'all_best5':ll24[:5]}; print('ll24',ll24[:3],flush=True)
out['seconds_total']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_deep.json','w'),indent=2); print('DONE sec',out['seconds_total'],flush=True)
