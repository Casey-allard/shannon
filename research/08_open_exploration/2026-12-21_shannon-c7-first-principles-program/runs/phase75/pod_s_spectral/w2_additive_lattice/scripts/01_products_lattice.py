#!/usr/bin/env python3
r"""Phase75 N=n21new(D7633) additive variants; full MITM for N, direct compact eval n24."""
import itertools,json,math,sys,time,functools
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
def kern(rows,n):
 D=np.array(list(itertools.product([0,1,6],repeat=n)),dtype=np.int64); mask=np.ones(len(D),bool)
 for r in rows: mask &= ((D@np.array(r,dtype=np.int64))%P)==0
 return D[mask]
def prod(A,B): return np.array([np.concatenate([a,b]) for a in A for b in B],dtype=np.int64)
D10=np.array(list(itertools.product([0,1,6],repeat=10)),dtype=np.int8); D11=np.array(list(itertools.product([0,1,6],repeat=11)),dtype=np.int8)
NEG=np.zeros(7**7,dtype=np.int64); tmp=np.arange(7**7,dtype=np.int64); place=1
for _ in range(7): dig=tmp%7; NEG+=((7-dig)%7)*place; tmp//=7; place*=7
def DM(K):
 K=np.asarray(K,dtype=np.int64)%P; SL=np.zeros(len(D10),dtype=np.int64); SR=np.zeros(len(D11),dtype=np.int64)
 for r in K: SL=SL*7+((D10@r[:10].astype(np.int64))%P); SR=SR*7+((D11@r[10:].astype(np.int64))%P)
 o=np.argsort(SL,kind='stable'); ss=SL[o]; uq,starts,cnts=np.unique(ss,return_index=True,return_counts=True); need=NEG[SR]; pos=np.searchsorted(uq,need); pv=pos.copy(); pv[pos>=len(uq)]=0; valid=(pos<len(uq))&(uq[pv]==need); idxR=np.nonzero(valid)[0]; cr=cnts[pv[idxR]]
 if len(idxR)==0: return np.zeros((0,21),dtype=np.int64)
 total=int(cr.sum()); st=np.repeat(starts[pv[idxR]],cr); offs=np.arange(total)-np.repeat(np.cumsum(cr)-cr,cr); li=st+offs; ri=np.repeat(idxR,cr); return np.concatenate([D10[o[li]].astype(np.int64),D11[ri].astype(np.int64)],axis=1)
K=np.array([[1,0,0,0,0,0,0,1,0,0,4,0,2,0,1,5,0,0,0,3,0],[0,1,0,0,0,0,0,3,0,0,0,0,0,0,6,0,0,0,3,2,0],[0,0,1,0,0,0,0,0,0,0,0,3,5,0,0,0,0,5,0,0,0],[0,0,0,1,0,0,0,0,4,3,0,4,0,0,6,0,2,0,6,0,1],[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0],[0,0,0,0,0,1,0,0,2,0,0,2,0,0,0,0,0,0,0,0,4],[0,0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,3,0,0]],dtype=np.int64)
K6=np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=np.int64); K9=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=np.int64); KL=np.array([[1,2,3]],dtype=np.int64)
t0=time.time(); D=DM(K); w=U1**np.sum(D!=0,axis=1); rN=ev(D,w,21); rankN=T.rank_mod(K.tolist(),21)
co7=np.array(list(itertools.product(range(7),repeat=7)),dtype=np.int16); V=(co7@K.astype(np.int16))%7; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; bad=int(np.sum(~ok))
print('N D',len(D),'rank',rankN,'hitbad',bad,'Rphi',rN['Rphi'],'R2',rN['R2'],'sec',round(time.time()-t0,1),flush=True)
Dline=kern(KL,3); D6=kern(K6,6); D9=kern(K9,9); rl=ev(Dline,U1**np.sum(Dline!=0,axis=1),3); r6=ev(D6,U1**np.sum(D6!=0,axis=1),6); r9=ev(D9,U1**np.sum(D9!=0,axis=1),9)
out={'N_n21new':{'K_rows':K.tolist(),'rank':rankN,'hitting_all823542':bool(ok.all()),'hitting_bad':bad,'Z':float(w.sum()),**{k:rN[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}},'factors':{'H3':{**{k:rl[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull']}},'K6min':{**{k:r6[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull']}},'n9C1':{**{k:r9[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull']}}}}
# n24=N⊕line direct compact eval D=22899, full additive/EC compare
D24=prod(D, Dline); w24=U1**np.sum(D24!=0,axis=1); r24=ev(D24,w24,24); K24=np.zeros((8,24),dtype=np.int64); K24[:7,:21]=K; K24[7,21:]=KL
rank24=T.rank_mod(K24.tolist(),24); add24={'Rphi':rN['Rphi']+rl['Rphi'],'R2':rN['R2']+rl['R2'],'RJ':rN['RJ']+rl['RJ'],'Rfull':rN['Rfull']+rl['Rfull'],'Ea':rN['Ea']+rl['Ea'],'target':rN['target']+rl['target'],'Cfull':rN['Cfull']*rl['Cfull']}
out['n24_N_plus_L3']={'K_rows':K24.tolist(),'rank':rank24,'D':len(D24),'Z':float(w24.sum()),'hitting_note':'direct sum of hitting N (first21) and hitting L3 (last3): all5764800/0bad by direct-sum theorem; full enum not run','direct_compact_eval':{k:r24[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']},'additive':add24,'diff_Rphi':r24['Rphi']-add24['Rphi'],'diff_R2':r24['R2']-add24['R2'],'diff_RJ':r24['RJ']-add24['RJ'],'diff_Rfull':r24['Rfull']-add24['Rfull']}
print('N24 D',len(D24),'rank',rank24,'Rphi',r24['Rphi'],'R2',r24['R2'],'RJ',r24['RJ'],'Rfull',r24['Rfull'],'Ea',r24['Ea'],'target',r24['target'],'Cfull',r24['Cfull'],'diff',out['n24_N_plus_L3']['diff_Rphi'],flush=True)
# all8 hitting lines equality
lines=[]
for a,b,c in itertools.product(range(P),repeat=3):
 if (a,b,c)==(0,0,0): continue
 first=next(x for x in (a,b,c) if x!=0)
 if first!=1: continue
 v=[a,b,c]
 if all(any((t*x)%P in (3,4) for x in v) for t in range(1,P)):
  Dk=kern([v],3); rr=ev(Dk,U1**np.sum(Dk!=0,axis=1),3); lines.append({'line':v,'Rphi':rr['Rphi'],'R2':rr['R2'],'RJ':rr['RJ'],'Rfull':rr['Rfull']})
out['all8_lines']=lines; print('lines',len(lines),'uniqueRphi',set(round(z['Rphi'],14) for z in lines),flush=True)
# additive variants expected (no direct for huge D)
factors=[('N',21,rN['Rphi'],rN['R2'],rN['RJ'],rN['Rfull'],rN['Ea'],rN['target'],rN['Cfull']),('L3',3,rl['Rphi'],rl['R2'],rl['RJ'],rl['Rfull'],rl['Ea'],rl['target'],rl['Cfull']),('K6min',6,r6['Rphi'],r6['R2'],r6['RJ'],r6['Rfull'],r6['Ea'],r6['target'],r6['Cfull']),('n9C1',9,r9['Rphi'],r9['R2'],r9['RJ'],r9['Rfull'],r9['Ea'],r9['target'],r9['Cfull']),('n12new',12,.5590882802896164,.3340663669789663,None,-.1444046802902026,None,None,.10772813676838937),('n15final',15,.6874849560509868,.425035448063415,None,-.27497497505775,None,None,.0605687373390242),('n18new',18,.8201487036600299,.5210083565049737,None,-.3661345472349429,None,None,.03408358381113028)]
variants={}
for nm,ls in [('n27_N_plus_K6min',['N','K6min']),('n30_N_plus_n9C1',['N','n9C1']),('n33_N_plus_n12new',['N','n12new']),('n36_N_plus_n15final',['N','n15final']),('n42_N_squared',['N','N'])]:
 dd={}; length=0
 for nmf in ls:
  f=[x for x in factors if x[0]==nmf][0]; length+=f[1]
  for key,idx in [('Rphi',2),('R2',3),('RJ',4),('Rfull',5),('Ea',6),('target',7),('Cfull',8)]:
   if f[idx] is not None: dd[key]=dd.get(key,0)+f[idx]
  dd['D']=dd.get('D',1)*({'N':7633,'L3':3,'K6min':11,'n9C1':41,'n12new':153,'n15final':563,'n18new':2069}[nmf])
 variants[nm]={'n':length,'combo':ls,**dd}
print('variants',variants,flush=True); out['other_additive_variants']=variants
# lattice DP with factors lengths N21,L3,H3,K6min,n9C1,n12new,n15final,n18new
Rphis=[('L3',3,.1524906629536505),('K6min',6,.2968474043413578),('n9C1',9,.429682791149131),('n12new',12,.5590882802896164),('n15final',15,.6874849560509868),('n18new',18,.8201487036600299),('N',21,rN['Rphi'])]
dp={0:(0.0,[])}
for n in range(1,43):
 best=None
 for nm,L,v in Rphis:
  if n>=L and n-L in dp:
   cand=dp[n-L][0]+v; combo=dp[n-L][1]+[nm]
   if best is None or cand<best[0]-1e-15: best=(cand,combo)
 if best is not None: dp[n]=best
refs={15:.6874849560509868,18:.8201487036600299,21:rN['Rphi'],24:r24['Rphi'],27:1.2465732363406032,30:1.3749699121019736}
tab={}
for n in range(15,43):
 if n in dp:
  val,combo=dp[n]; row={'additive_min_Rphi':val,'combo':combo}
  if n in refs: row['reference']=refs[n]; row['diff_vs_ref']=val-refs[n]
  tab[str(n)]=row
out['additive_lattice']={'table':tab,'note':'factors L3(3),K6min(6),n9C1(9),n12new(12),n15final(15),n18new(18),N(21); additive identity-order minima; compare refs current records n15,n18,n21,n24(new),n27,n30'}
print('LATTICE',json.dumps(tab),flush=True)
out['seconds_total']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_products_lattice.json','w'),indent=2); print('DONE sec',out['seconds_total'],flush=True)
