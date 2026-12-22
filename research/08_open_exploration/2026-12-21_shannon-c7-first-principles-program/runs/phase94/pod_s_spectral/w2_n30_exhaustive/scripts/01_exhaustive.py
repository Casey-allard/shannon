#!/usr/bin/env python3
r"""Phase94 n30=n21(D7721)⊕n9Kopt(D47) local structural probes; factor block-preserving exact MITM+full C++ hitting; cross-block sampled via hitmitm only."""
import itertools,json,math,sys,time,functools,subprocess
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
@functools.lru_cache(maxsize=None)
def phic(Cr): return T.phi(Cr)
def ev(D,w,n):
 w=np.asarray(w,float); w=w/w.sum(); ml=len(w); gid=np.zeros(ml,dtype=np.int64); EC=[];Eneg=[];Ephi=[]
 for i in range(n):
  pair=gid*7+D[:,i]; up,g=np.unique(pair,return_inverse=True); nold=int(gid.max())+1 if ml else 0; mp=np.bincount(gid,weights=w,minlength=nold); mq=np.bincount(g,weights=w,minlength=len(up)); op=up//7; grp=(mq/np.maximum(mp[op],1e-300))**2; C=np.clip(np.bincount(op,weights=grp,minlength=nold),1/7,1); EC.append(float(np.sum(mp*C))); Eneg.append(float(np.sum(mp*(-np.log(C))))); ph=np.array([phic(round(float(c),11)) for c in C]); Ephi.append(float(np.sum(mp*ph))); gid=g
 target=float(np.sum(w*np.sum(D!=0,axis=1))*LN); return {'D':ml,'R2':float(np.sum(Eneg)-target),'Rphi':float(np.sum(Ephi)-target),'RJ':-float(np.sum(np.log(EC)))-target,'Rfull':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'Cfull':float(np.sum(w*w)),'EC':EC}
# MITM n21 split10+11 and n9 split4+5
D10=np.array(list(itertools.product([0,1,6],repeat=10)),dtype=np.int8); D11=np.array(list(itertools.product([0,1,6],repeat=11)),dtype=np.int8); D10i=D10.astype(np.int16); D11i=D11.astype(np.int16)
NEG21=np.zeros(7**7,dtype=np.int64); tt=np.arange(7**7,dtype=np.int64); pl=1
for _ in range(7): dg=tt%7; NEG21+=((7-dg)%7)*pl; tt//=7; pl*=7
def DM21(K):
 K=np.asarray(K,dtype=np.int64)%P; SL=np.zeros(len(D10),dtype=np.int64); SR=np.zeros(len(D11),dtype=np.int64)
 for r in K: SL=SL*7+((D10i@r[:10].astype(np.int16))%7); SR=SR*7+((D11i@r[10:].astype(np.int16))%7)
 o=np.argsort(SL,kind='stable'); ss=SL[o]; uq,starts,cnts=np.unique(ss,return_index=True,return_counts=True); need=NEG21[SR]; pos=np.searchsorted(uq,need); pv=pos.copy(); pv[pos>=len(uq)]=0; valid=(pos<len(uq))&(uq[pv]==need); idxR=np.nonzero(valid)[0]; cr=cnts[pv[idxR]]
 if len(idxR)==0: return np.zeros((0,21),dtype=np.int64)
 total=int(cr.sum()); st=np.repeat(starts[pv[idxR]],cr); offs=np.arange(total)-np.repeat(np.cumsum(cr)-cr,cr); li=st+offs; ri=np.repeat(idxR,cr); return np.concatenate([D10[o[li]].astype(np.int64),D11[ri].astype(np.int64)],axis=1)
D4=np.array(list(itertools.product([0,1,6],repeat=4)),dtype=np.int8); D5=np.array(list(itertools.product([0,1,6],repeat=5)),dtype=np.int8); D4i=D4.astype(np.int16); D5i=D5.astype(np.int16)
NEG9=np.zeros(7**3,dtype=np.int64); tt=np.arange(7**3,dtype=np.int64); pl=1
for _ in range(3): dg=tt%7; NEG9+=((7-dg)%7)*pl; tt//=7; pl*=7
def DM9(K):
 K=np.asarray(K,dtype=np.int64)%P; SL=np.zeros(len(D4),dtype=np.int64); SR=np.zeros(len(D5),dtype=np.int64)
 for r in K: SL=SL*7+((D4i@r[:4].astype(np.int16))%7); SR=SR*7+((D5i@r[4:].astype(np.int16))%7)
 o=np.argsort(SL,kind='stable'); ss=SL[o]; uq,starts,cnts=np.unique(ss,return_index=True,return_counts=True); need=NEG9[SR]; pos=np.searchsorted(uq,need); pv=pos.copy(); pv[pos>=len(uq)]=0; valid=(pos<len(uq))&(uq[pv]==need); idxR=np.nonzero(valid)[0]; cr=cnts[pv[idxR]]
 if len(idxR)==0: return np.zeros((0,9),dtype=np.int64)
 total=int(cr.sum()); st=np.repeat(starts[pv[idxR]],cr); offs=np.arange(total)-np.repeat(np.cumsum(cr)-cr,cr); li=st+offs; ri=np.repeat(idxR,cr); return np.concatenate([D4[o[li]].astype(np.int64),D5[ri].astype(np.int64)],axis=1)
def hit_cpp(K):
 Karr=np.asarray(K,dtype=np.int32); tmp=OUT/'K_hit_tmp.bin'; Karr.tofile(tmp); k,n=Karr.shape
 r=subprocess.run([str(HERE/'hitmitm'),str(tmp),str(k),str(n)],capture_output=True,text=True); rc=r.returncode; txt=(r.stdout or '').strip(); return rc==0,txt
# seeds
d=json.load(open(root/'phase91/pod_s_spectral/w1_factor_audit/outputs/01_factor_audit.json')); K21=np.array(d['n21_current_D7721']['K_rows'],dtype=np.int64)
K9=np.array([[1,4,0,5,0,6,1,3,1],[0,0,1,0,0,3,0,2,6],[0,0,0,0,1,3,5,6,4]],dtype=np.int64)
K30=np.zeros((10,30),dtype=np.int64); K30[:7,:21]=K21; K30[7:,21:]=K9
t0=time.time(); D21=DM21(K21); D9=DM9(K9); w21=U1**np.sum(D21!=0,axis=1); w9=U1**np.sum(D9!=0,axis=1); r21=ev(D21,w21,21); r9=ev(D9,w9,9); rank=T.rank_mod(K30.tolist(),30)
base={'D':len(D21)*len(D9),'Z':float(w21.sum()*w9.sum()),'Rphi':r21['Rphi']+r9['Rphi'],'R2':r21['R2']+r9['R2'],'RJ':r21['RJ']+r9['RJ'],'Rfull':r21['Rfull']+r9['Rfull'],'Ea':r21['Ea']+r9['Ea'],'target':r21['target']+r9['target'],'Cfull':r21['Cfull']*r9['Cfull'],'EC':r21['EC']+r9['EC']}
okbase,txtbase=hit_cpp(K30)
print('BASE D',base['D'],'rank',rank,'Rphi',base['Rphi'],'R2',base['R2'],'RJ',base['RJ'],'ok',okbase,txtbase[:60],flush=True)
out={'K30_identity_rows':K30.tolist(),'base':base,'rank':rank,'hitting_check':{'ok':okbase,'raw':txtbase},'Z':base['Z']}
BUDGET=52.0; counters={}; archive=[]; Dmin=base['D']; Dmax=base['D']
def track(cat,K30hash,factstats,D,tmp_r):
 global Dmin,Dmax
 c=counters.setdefault(cat,{'tried':0,'rank':0,'hit_factor':0,'evaluated':0}); c['tried']+=1
 Dmin=min(Dmin,D); Dmax=max(Dmax,D); c['evaluated']+=1
 rec={'cat':cat,'D':D,'Rphi':tmp_r['Rphi'],'R2':tmp_r['R2'],'RJ':tmp_r['RJ'],'K_rows':None}; archive.append(rec)
 if rec['Rphi']<base['Rphi']-1e-10: print('LOWER?',cat,rec['Rphi'],D,flush=True)
def save():
 archive.sort(key=lambda z:z['Rphi']); aR2=sorted(archive,key=lambda z:z['R2']); aRJ=sorted(archive,key=lambda z:z['RJ'])
 sm={'counters':counters,'evaluated_total':len(archive),'D_range':[Dmin,Dmax],'best_Rphi':{k:v for k,v in archive[0].items() if k!='K_rows'} if archive else None,'best_R2':{k:v for k,v in aR2[0].items() if k!='K_rows'} if archive else None,'best_RJ':{k:v for k,v in aRJ[0].items() if k!='K_rows'} if archive else None,'lower_count':sum(1 for z in archive if z['Rphi']<base['Rphi']-1e-9),'seconds':round(time.time()-t0,1),'budget':time.time()-t0>BUDGET}
 tmp={'base':base,'rank':rank,'Z':base['Z'],'counters':counters,'evaluated_total':len(archive),'D_range':[Dmin,Dmax],'best_Rphi':sm['best_Rphi'],'best_R2':sm['best_R2'],'best_RJ':sm['best_RJ'],'lower_count':sm['lower_count'],'seconds':sm['seconds'],'archive':archive[:20]}; json.dump(tmp,open(OUT/'checkpoint.json','w'),indent=2); return sm
# 1 exhaustive single-entry WITHIN blocks: n21 block7*21*6=882; n9 block3*9*6=162
for r in range(7):
 for c in range(21):
  for v in range(P):
   if v==K21[r,c]: continue
   if time.time()-t0>BUDGET: break
   K21p=K21.copy(); K21p[r,c]=v
   if T.rank_mod(K21p.tolist(),21)!=7: continue
   oks,_=hit_cpp(K21p)
   if not oks: continue
   D21p=DM21(K21p); r21p=ev(D21p,U1**np.sum(D21p!=0,axis=1),21); rt={'Rphi':r21p['Rphi']+r9['Rphi'],'R2':r21p['R2']+r9['R2'],'RJ':r21p['RJ']+r9['RJ']}; track('single_n21block',r21p['D'],None,len(D21p)*len(D9),rt); archive[-1]['K_rows']=K21p.tolist(); archive[-1]['K9_rows']=K9.tolist()
   # fix K_rows=K21p
   archive[-1]['K_rows']=K21p.tolist()
  if time.time()-t0>BUDGET: break
 if time.time()-t0>BUDGET: break
print('single_n21 done',counters.get('single_n21block'),'sec',round(time.time()-t0,1),flush=True); save()
for r in range(3):
 for c in range(9):
  for v in range(P):
   if v==K9[r,c]: continue
   if time.time()-t0>BUDGET: break
   K9p=K9.copy(); K9p[r,c]=v
   if T.rank_mod(K9p.tolist(),9)!=3: continue
   oks,_=hit_cpp(K9p)
   if not oks: continue
   D9p=DM9(K9p); r9p=ev(D9p,U1**np.sum(D9p!=0,axis=1),9); rt={'Rphi':r21['Rphi']+r9p['Rphi'],'R2':r21['R2']+r9p['R2'],'RJ':r21['RJ']+r9p['RJ']}; track('single_n9block',r9p['D'],None,len(D21)*len(D9p),rt); archive[-1]['K_rows']=K9p.tolist()
  if time.time()-t0>BUDGET: break
 if time.time()-t0>BUDGET: break
print('single_n9 done',counters.get('single_n9block'),'sec',round(time.time()-t0,1),flush=True); save()
# 2 column scalings within blocks all: n21 21*5=105; n9 9*5=45
for j in range(21):
 for c in range(2,P):
  if time.time()-t0>BUDGET: break
  Kp=K21.copy(); Kp[:,j]=(c*Kp[:,j])%P
  if T.rank_mod(Kp.tolist(),21)!=7: continue
  oks,_=hit_cpp(Kp)
  if not oks: continue
  Dp=DM21(Kp); rp=ev(Dp,U1**np.sum(Dp!=0,axis=1),21); rt={'Rphi':rp['Rphi']+r9['Rphi'],'R2':rp['R2']+r9['R2'],'RJ':rp['RJ']+r9['RJ']}; track('col_scale_n21',rp['D'],None,len(Dp)*len(D9),rt); archive[-1]['K_rows']=Kp.tolist()
 if time.time()-t0>BUDGET: break
for j in range(9):
 for c in range(2,P):
  if time.time()-t0>BUDGET: break
  Kp=K9.copy(); Kp[:,j]=(c*Kp[:,j])%P
  if T.rank_mod(Kp.tolist(),9)!=3: continue
  oks,_=hit_cpp(Kp)
  if not oks: continue
  Dp=DM9(Kp); rp=ev(Dp,U1**np.sum(Dp!=0,axis=1),9); rt={'Rphi':r21['Rphi']+rp['Rphi'],'R2':r21['R2']+rp['R2'],'RJ':r21['RJ']+rp['RJ']}; track('col_scale_n9',rp['D'],None,len(D21)*len(Dp),rt); archive[-1]['K_rows']=Kp.tolist()
 if time.time()-t0>BUDGET: break
print('scale done',counters.get('col_scale_n21'),counters.get('col_scale_n9'),'sec',round(time.time()-t0,1),flush=True); sm=save()
# 3 order swaps within n21 block and n9 block factorized (cross-block interleavings invariant)
for a in range(21):
 for b in range(a+1,21):
  if time.time()-t0>BUDGET: break
  p=list(range(21)); p[a],p[b]=p[b],p[a]; Kp=K21[:,p]; rp=ev(D21[:,p],w21,21); rt={'Rphi':rp['Rphi']+r9['Rphi'],'R2':rp['R2']+r9['R2'],'RJ':rp['RJ']+r9['RJ']}; track('order_swap_n21',rp['D'],None,base['D'],rt); archive[-1]['K_rows']=none if False else Kp.tolist(); archive[-1]['perm21']=p
 if time.time()-t0>BUDGET: break
print('order n21 done',counters.get('order_swap_n21'),'sec',round(time.time()-t0,1),flush=True); sm=save()
# validation of best
best=archive[0] if archive else None
out['summary']=sm; out['seconds_total']=round(time.time()-t0,1);
if best:
 # best K_rows is factor rows (n21 if cat n21 etc); build full K30 blockdiag for validation
 if 'n21' in best['cat'] or best['cat']=='single_n21block': Kfull=np.zeros((10,30),dtype=np.int64); Kfull[:7,:21]=np.array(best['K_rows']); Kfull[7:,21:]=K9
 elif best['cat']=='single_n9block' or best['cat']=='col_scale_n9': Kfull=np.zeros((10,30),dtype=np.int64); Kfull[:7,:21]=K21; Kfull[7:,21:]=np.array(best['K_rows'])
 else: Kfull=K30.copy()
 okb,txtb=hit_cpp(Kfull); rankb=T.rank_mod(Kfull.tolist(),30)
 # stats already additive from factor; no direct full D30 materialization for edit (D product count only) unless baseline
 out['best_validated']={'K30_rows':Kfull.tolist(),'D_product':best['D'],'rank':rankb,'full_hitting_ok':okb,'raw':txtb,'Rphi':best['Rphi'],'R2':best['R2'],'RJ':best['RJ'],'note':'blockdiag factor full MITM D rebuilt; additive stats; full hitting via direct-sum/factor+C++'}
out['propagation']={'genuine_lower':sm['lower_count']>0,'delta':best['Rphi']-1.365863097384830186889 if best else None,'note':'n30+21k each lower by delta if genuine; n51 from2.312760907553; n57 candidate2.6049770882615118 beats2.581280576387225 only if delta>.0236965118743'}
json.dump(out,open(OUT/'01_exhaustive.json','w'),indent=2); json.dump([{k:v for k,v in z.items() if k!='K_rows'} for z in archive[:20]],open(OUT/'02_archive_top.json','w'),indent=2); print('DONE',sm,'sec',out['seconds_total'],flush=True)
