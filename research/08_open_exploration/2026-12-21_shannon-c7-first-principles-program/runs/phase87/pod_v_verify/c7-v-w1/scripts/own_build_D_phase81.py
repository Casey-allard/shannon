#!/usr/bin/env python3
"""Build exact D sets for product-order audit from own factor MITM kernels; own stats on permuted D."""
import sys,json,time,pickle,math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from own_n18new_eval import D_mitm,stats
ROOT=Path(__file__).resolve().parents[1];F=json.load(open(ROOT.parents[2]/'phase79/pod_v_verify/c7-v-w1/outputs/own_factors_phase79.json'))
t=time.time();Ds={}
for n in ['n21_D7721','n6best','n12_D153','n15_D563']:
 d=D_mitm(F[n]['K']);Ds[n]=d;print(n,len(d),'cum',round(time.time()-t,2),flush=True)
# construct product Ds (concatenate vector, weights sum, t product)
D27=[(a[0]+b[0],a[1]+b[1],a[2]*b[2]) for a in Ds['n21_D7721'] for b in Ds['n6best']]
print('D27 built',len(D27),round(time.time()-t,2),flush=True)
# save compact tuple lists via pickle for reuse within scope
pickle.dump({'D21':Ds['n21_D7721'],'D6':Ds['n6best'],'D12':Ds['n12_D153'],'D15':Ds['n15_D563'],'D27':D27},open(ROOT/'outputs'/'own_Dsets_phase81.pkl','wb'))
# identity own baseline using canonical blockdiag order
st=stats(D27,27);print('own D27 identity stats',{k:st[k] for k in ['D','Z','Ea','target','Cfull','R_phi','R2','RJ','Rfull']},flush=True);print('EC',st['EC']);print('seconds',round(time.time()-t,2))
out={'D27_len':len(D27),'D21_len':len(Ds['n21_D7721']),'D6_len':len(Ds['n6best']),'D12_len':len(Ds['n12_D153']),'D15_len':len(Ds['n15_D563']),'identity_stats':st,'order':list(range(27)),'seconds':round(time.time()-t,2)}
json.dump(out,open(ROOT/'outputs'/'own_D27_identity_phase81.json','w'),indent=1)
