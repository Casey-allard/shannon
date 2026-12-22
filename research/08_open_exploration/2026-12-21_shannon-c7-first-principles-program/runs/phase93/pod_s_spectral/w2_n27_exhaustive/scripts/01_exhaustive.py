#!/usr/bin/env python3
r"""Phase93 exhaustive local probes around n27=n18(D2069)⊕n9Kopt(D47); full MITM D27 + full hitting40M for accepted."""
import itertools,json,math,sys,time,functools,subprocess
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
@functools.lru_cache(maxsize=None)
def phic(Cr): return T.phi(Cr)
def ev(D,w,n=27):
 w=np.asarray(w,float); w=w/w.sum(); ml=len(w); gid=np.zeros(ml,dtype=np.int64); EC=[];Eneg=[];Ephi=[]
 for i in range(n):
  pair=gid*7+D[:,i]; up,g=np.unique(pair,return_inverse=True); nold=int(gid.max())+1 if ml else 0; mp=np.bincount(gid,weights=w,minlength=nold); mq=np.bincount(g,weights=w,minlength=len(up)); op=up//7; grp=(mq/np.maximum(mp[op],1e-300))**2; C=np.clip(np.bincount(op,weights=grp,minlength=nold),1/7,1); EC.append(float(np.sum(mp*C))); Eneg.append(float(np.sum(mp*(-np.log(C))))); ph=np.array([phic(round(float(c),11)) for c in C]); Ephi.append(float(np.sum(mp*ph))); gid=g
 target=float(np.sum(w*np.sum(D!=0,axis=1))*LN); return {'D':ml,'R2':float(np.sum(Eneg)-target),'Rphi':float(np.sum(Ephi)-target),'RJ':-float(np.sum(np.log(EC)))-target,'Rfull':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'Cfull':float(np.sum(w*w)),'EC':EC}
D13=np.array(list(itertools.product([0,1,6],repeat=13)),dtype=np.int8); D14=np.array(list(itertools.product([0,1,6],repeat=14)),dtype=np.int8); D13i=D13.astype(np.int16); D14i=D14.astype(np.int16)
def negcode(codes):
 t=codes.copy(); out=np.zeros(len(codes),dtype=np.int64); pl=1
 for _ in range(9): dg=t%7; out+=((7-dg)%7)*pl; t//=7; pl*=7
 return out
def DM27(K):
 K=np.asarray(K,dtype=np.int64)%P; SL=np.zeros(len(D13),dtype=np.int64); SR=np.zeros(len(D14),dtype=np.int64)
 for r in K: SL=SL*7+((D13i@r[:13].astype(np.int16))%7); SR=SR*7+((D14i@r[13:].astype(np.int16))%7)
 o=np.argsort(SL,kind='stable'); ss=SL[o]; uq,starts,cnts=np.unique(ss,return_index=True,return_counts=True); need=negcode(SR); pos=np.searchsorted(uq,need); pv=pos.copy(); pv[pos>=len(uq)]=0; valid=(pos<len(uq))&(uq[pv]==need); idxR=np.nonzero(valid)[0]; cr=cnts[pv[idxR]]
 if len(idxR)==0: return np.zeros((0,27),dtype=np.int64)
 total=int(cr.sum()); st=np.repeat(starts[pv[idxR]],cr); offs=np.arange(total)-np.repeat(np.cumsum(cr)-cr,cr); li=st+offs; ri=np.repeat(idxR,cr); return np.concatenate([D13[o[li]].astype(np.int64),D14[ri].astype(np.int64)],axis=1)
rng=np.random.default_rng(20261293)
SCREEN=rng.integers(0,7,size=(4000,9),dtype=np.int16); SCREEN[0]=1
def hit_screen(K):
 V=(SCREEN@K.astype(np.int16))%7; ok=np.any((V==3)|(V==4),axis=1); return bool(ok.all()),int(np.sum(~ok))
def hit_full(K,prog=False):
    Karr=np.asarray(K,dtype=np.int32); tmp=OUT/'K_hit_tmp.bin'; Karr.tofile(tmp)
    r=subprocess.run([str(HERE/'hit27'),str(tmp)],capture_output=True,text=True)
    rc=r.returncode; out=(r.stdout or '').strip().splitlines(); bad=0
    if rc!=0: bad=1
    else: bad=0
    try: tmp.unlink()
    except: pass
    return (rc==0),bad
# K27 blockdiag n18 D2069 + n9 Kopt D47
# CORRECT current n27 = n18new D2069 ⊕ n9 Kopt D47
K18=np.array(json.load(open(root/'phase79/pod_s_spectral/w2_n36_n39/outputs/01_lifts.json'))['factors']['n18new']['K_rows'],dtype=np.int64)
K9=np.array(json.load(open(root/'phase88/pod_e_entropy/PHASE88_RESULTS.json'))['new_records']['n9_order_optimized_record']['K'],dtype=np.int64)
K0=np.zeros((9,27),dtype=np.int64); K0[:6,:18]=K18; K0[6:,18:]=K9
t0=time.time(); D0=DM27(K0); w0=U1**np.sum(D0!=0,axis=1); r0=ev(D0,w0); rank0=T.rank_mod(K0.tolist(),27)
print('BASE D',len(D0),'rank',rank0,'Rphi',r0['Rphi'],'R2',r0['R2'],'RJ',r0['RJ'],'EC0..',r0['EC'][:5],flush=True)
out={'K27_identity_rows':K0.tolist(),'base':{k:r0[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']},'rank':rank0,'Z':float(w0.sum()),'baseline_hit_note':'n18 factor full117648 bad0 and n9 factor full342 bad0; direct-sum theorem gives all7^9-1 nonzero hit0bad; Phase89/92 verified factors.'}
BUDGET=32.0; counters={}; archive=[]; Dmin=len(D0); Dmax=len(D0); checkpoint=OUT/'checkpoint.json'
def consider(cat,K2,order_perm=None):
 global Dmin,Dmax
 if time.time()-t0>BUDGET: return None
 c=counters.setdefault(cat,{'tried':0,'rank9':0,'screened':0,'screen_reject':0,'full_hit_pass':0,'full_hit_reject':0,'evaluated':0,'Dmin':10**9,'Dmax':0}); c['tried']+=1
 if T.rank_mod(K2.tolist(),27)!=9: return None
 c['rank9']+=1
 if order_perm is not None:
  # order only: D invariant, hitting invariant, rank9; evaluate D[:,perm]
  D2=D0[:,order_perm]; w2=w0; okf=True
  c['screened']+=1; c['full_hit_pass']+=1
 else:
  oks,bads=hit_screen(K2)
  if not oks: c['screen_reject']+=1; return None
  c['screened']+=1
  okf,badf=hit_full(K2)
  if not okf: c['full_hit_reject']+=1; return None
  c['full_hit_pass']+=1
  D2=DM27(K2); w2=U1**np.sum(D2!=0,axis=1)
 rr=ev(D2,w2); c['evaluated']+=1; c['Dmin']=min(c['Dmin'],rr['D']); c['Dmax']=max(c['Dmax'],rr['D']); Dmin=min(Dmin,rr['D']); Dmax=max(Dmax,rr['D'])
 rec={'cat':cat,'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2'],'RJ':rr['RJ'],'K_rows':K2.tolist(),'perm':order_perm}; archive.append(rec)
 if rr['Rphi']<r0['Rphi']-1e-10: print('LOWER?',cat,rr['Rphi'],rr['D'],flush=True)
 return rec
def save():
 archive.sort(key=lambda z:z['Rphi']); archR2=sorted(archive,key=lambda z:z['R2']); archRJ=sorted(archive,key=lambda z:z['RJ'])
 summary={'counters':counters,'evaluated_total':len(archive),'D_range':[Dmin,Dmax],'best_Rphi':{k:v for k,v in archive[0].items() if k!='K_rows'} if archive else None,'best_R2':{k:v for k,v in archR2[0].items() if k!='K_rows'} if archive else None,'best_RJ':{k:v for k,v in archRJ[0].items() if k!='K_rows'} if archive else None,'lower_count':sum(1 for z in archive if z['Rphi']<r0['Rphi']-1e-9),'seconds':round(time.time()-t0,1),'budget_hit':time.time()-t0>BUDGET}
 tmp={'base':out['base'],'rank':rank0,'Z':out['Z'],'counters':counters,'evaluated_total':len(archive),'D_range':[Dmin,Dmax],'best_Rphi':summary['best_Rphi'],'best_R2':summary['best_R2'],'best_RJ':summary['best_RJ'],'lower_count':summary['lower_count'],'seconds':summary['seconds'],'archive_top':archive[:20],'complete':not summary['budget_hit']}; json.dump(tmp,open(checkpoint,'w'),indent=2)
 return summary
# 1 exhaustive single-entry 1458
for r in range(9):
 for c in range(27):
  for v in range(P):
   if v==K0[r,c]: continue
   K2=K0.copy(); K2[r,c]=v; consider('single_entry',K2)
print('single done',counters.get('single_entry'),'sec',round(time.time()-t0,1),flush=True); save()
# 2 exhaustive column scaling 162
for j in range(27):
 for c in range(2,P):
  K2=K0.copy(); K2[:,j]=(c*K2[:,j])%P; consider('col_scale',K2)
print('scale done',counters.get('col_scale'),'sec',round(time.time()-t0,1),flush=True); save()
# 3 all one-coordinate insertions 27*26=702 (order)
for a in range(27):
 for b in range(27):
  if a==b: continue
  p=list(range(27)); x=p.pop(a); p.insert(b,x); consider('insertion_single',K0[:,p],order_perm=p)
print('insertions done',counters.get('insertion_single'),'sec',round(time.time()-t0,1),flush=True); save()
# 4 all swaps 351 (order)
for a in range(27):
 for b in range(a+1,27):
  p=list(range(27)); p[a],p[b]=p[b],p[a]; consider('swap_single',K0[:,p],order_perm=p)
print('swaps done',counters.get('swap_single'),'sec',round(time.time()-t0,1),flush=True); save()
# 5 shears exhaustive all j!=k,c=1..6 (4212) if budget
for j in range(27):
 for k in range(27):
  if j==k: continue
  for c in range(1,P):
   if time.time()-t0>BUDGET: break
   K2=K0.copy(); K2[:,j]=(K2[:,j]+c*K2[:,k])%P; consider('col_shear',K2)
  if time.time()-t0>BUDGET: break
 if time.time()-t0>BUDGET: break
print('shear done',counters.get('col_shear'),'sec',round(time.time()-t0,1),flush=True); save()
# 6 gauges/signs/random two-entry/block etc if budget
# all 512? n27 signs sample100; rowGL sample30
for _ in range(100):
 if time.time()-t0>BUDGET: break
 signs=rng.choice([1,6],size=27); K2=(K0*signs[None,:])%P; consider('sign_flip_sample100',K2)
for _ in range(30):
 if time.time()-t0>BUDGET: break
 while True:
  G=rng.integers(0,P,size=(9,9))
  if T.rank_mod(G.tolist(),P)==9: break
 K2=(G@K0)%P; consider('rowGL_sample30',K2)
for _ in range(200):
 if time.time()-t0>BUDGET: break
 K2=K0.copy(); r1,c1=int(rng.integers(0,9)),int(rng.integers(0,27)); r2,c2=int(rng.integers(0,9)),int(rng.integers(0,27)); K2[r1,c1]=int(rng.integers(0,P)); K2[r2,c2]=int(rng.integers(0,P)); consider('two_entry_random200',K2)
print('extra done sec',round(time.time()-t0,1),flush=True); summary=save()
# validate best if archive
best=None
if archive:
 best=archive[0]; Kb=np.array(best['K_rows'],dtype=np.int64); Db=DM27(Kb); wb=U1**np.sum(Db!=0,axis=1); rb=ev(Db,wb); okb,badb=hit_full(Kb); rankb=T.rank_mod(Kb.tolist(),27)
 out['best_validated']={'K_rows':Kb.tolist(),'perm':best.get('perm'),'D':len(Db),'rank':rankb,'hitting_all40353606_bad':badb,**{k:rb[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}}
newlow=bool(best and out['best_validated']['Rphi']<r0['Rphi']-1e-9)
base_rphi_ref=1.2391139908767391443
out['propagation']={'genuine_lower':newlow,'delta_vs_ref':out['best_validated']['Rphi']-base_rphi_ref if best else None,'n27_new':out['best_validated']['Rphi'] if best else r0['Rphi'],'n48_from2.186011801045':2.186011801045-(base_rphi_ref-out['best_validated']['Rphi']) if newlow else 2.186011801045,'n69_from3.132909611212979':3.132909611212979-(base_rphi_ref-out['best_validated']['Rphi']) if newlow else 3.132909611212979,'n90_from4.079807421381099':4.079807421381099-(base_rphi_ref-out['best_validated']['Rphi']) if newlow else 4.079807421381099,'note':'n111..n237 each lower by delta if genuine'}
out['summary']=summary; out['seconds_total']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_exhaustive.json','w'),indent=2); json.dump(archive[:30],open(OUT/'02_archive_top.json','w'),indent=2); print('DONE',summary,'sec',out['seconds_total'],flush=True)
