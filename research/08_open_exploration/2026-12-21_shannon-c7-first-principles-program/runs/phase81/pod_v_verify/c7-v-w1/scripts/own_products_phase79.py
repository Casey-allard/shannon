#!/usr/bin/env python3
"""Own Phase79 additive products: factors validated; blockdiag exact RREF; D product; hist convolution; additive/multiplicative metrics; direct n27 Cartesian D check."""
import sys,json,time,math
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from own_n18new_eval import rref,D_mitm,stats
ROOT=Path(__file__).resolve().parents[1]
fac=json.load(open(ROOT/'outputs'/'own_factors_phase79.json'))
F={k:v['own'] for k,v in fac.items()}; Ks={k:v['K'] for k,v in fac.items()}
def blockdiag(blocks):
 n=sum(len(b[0]) for b in blocks);cols=[];off=0
 for b in blocks:
  m=len(b[0]);cols.append((off,m));off+=m
 rows=[]
 for b,(o,m) in zip(blocks,cols):
  for r in b:rows.append([0]*o+r+[0]*(n-o-m))
 return rows
def prod(names):
 blocks=[Ks[n] for n in names];K=blockdiag(blocks);R,piv=rref(K)
 rank=sum(F[n]['rank'] for n in names);D=1;Z=1.0;C=1.0;hists=[]
 sums={k:0.0 for k in ['R_phi','R2','RJ','Rfull','Ea','target']};HminusL=0.0;EC=[]
 for n in names:
  f=F[n];D*=f['D'];Z*=f['Z'];C*=f['Cfull']
  for k in sums:sums[k]+=f[k]
  HminusL+=math.log(f['Z']);EC+=f['EC']
  h=np.zeros(max(int(w) for w in f['weight_hist'])+1,dtype=object)
  for w,c in f['weight_hist'].items():h[int(w)]=int(c)
  hists.append(h)
 h=hists[0]
 for hh in hists[1:]:h=np.convolve(h,hh)
 hist={str(i):int(c) for i,c in enumerate(h) if c}
 return {'names':names,'n':len(K[0]),'K':K,'rref_is_blockK':R==K,'rank':rank,'RREF_rank':len(R),'pivots':piv,'D':int(D),'hist_sum':int(sum(hist.values())),'weight_hist':hist,'Z':Z,'exp_HminusL':math.exp(HminusL),'Cfull':C,'HminusL_logZ':HminusL,'Ea':sums['Ea'],'target':sums['target'],'newton_Ea_from_hist':float(sum(int(w)*c for w,c in hist.items())/D),'R_phi':sums['R_phi'],'R2':sums['R2'],'RJ':sums['RJ'],'Rfull':sums['Rfull'],'EC':EC,'EC_len':len(EC)}
out={};spec=[('n24',['n21_D7721','line123']),('n27',['n21_D7721','n6best']),('n33',['n21_D7721','n12_D153']),('n36',['n21_D7721','n15_D563']),('n39',['n21_D7721','n18_D2069']),('n42',['n21_D7721','n21_D7721']),('n45',['n21_D7721','n24']),('n48_A_n24sq',['n24','n24']),('n48_B_n21_n27',['n21_D7721','n21_D7721','n6best'])];t0=time.time()
# add n24 to factor registry for repeated use
F['n24']=None
for name,names in spec:
 if name=='n45':
  r24=out['n24'];F['n24']={k:r24[k] for k in ['rank','D','Z','Cfull','Ea','target','R_phi','R2','RJ','Rfull','EC','weight_hist']};Ks['n24']=blockdiag([Ks['n21_D7721'],Ks['line123']])
 r=prod(names);out[name]=r;print(name,'n',r['n'],'rank',r['rank'],'piv',r['pivots'],'blockK->RREF same',r['rref_is_blockK'],'D',r['D'],'histsum',r['hist_sum'],'Z',r['Z'],'Cfull',r['Cfull'],'Rphi',r['R_phi'],'R2',r['R2'],'RJ',r['RJ'],'Rfull',r['Rfull'],'Ea',r['Ea'],'target',r['target'],'HminusL',r['HminusL_logZ'],'newtonEa_diff',r['newton_Ea_from_hist']-r['Ea'],flush=True)
# direct Cartesian n27 check
D21=D_mitm(Ks['n21_D7721']);D6=D_mitm(Ks['n6best']);Dprod=[(a[0]+b[0],a[1]+b[1],a[2]*b[2]) for a in D21 for b in D6];st=stats(Dprod,27);r27=out['n27'];chk={'D21':len(D21),'D6':len(D6),'Dprod':len(Dprod),'stats_D':st['D'],'stats_Z':st['Z'],'stats_Ea':st['Ea'],'stats_target':st['target'],'stats_Cfull':st['Cfull'],'stats_R_phi':st['R_phi'],'stats_R2':st['R2'],'stats_RJ':st['RJ'],'stats_Rfull':st['Rfull'],'diff':{k:st[k]-r27[k] for k in ['Z','Ea','target','Cfull','R_phi','R2','RJ','Rfull']}};out['direct_n27_cartesian_check']=chk;print('DIRECT n27 Cartesian check',chk,flush=True)
out['wall']=round(time.time()-t0,2);json.dump(out,open(ROOT/'outputs'/'own_products_phase79.json','w'),indent=1)
