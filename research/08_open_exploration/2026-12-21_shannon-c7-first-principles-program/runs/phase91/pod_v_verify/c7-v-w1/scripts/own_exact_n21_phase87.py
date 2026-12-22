#!/usr/bin/env python3
"""Own high-precision Decimal stats for n21 D7721 factor from saved full D set; exact additive n30 witness."""
import sys,json,pickle,time
from decimal import Decimal
from collections import Counter
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import own_exact_n9_phase87 as ex9
D0=ex9.D0;D1=ex9.D1;U=ex9.U;LN1U=ex9.LN1U
def exact_stats_D(D,n):
 t0=time.time();Z=sum(U**w for d,w,t in D);Ea=sum(Decimal(w)*(U**w) for d,w,t in D)/Z;target=Ea*LN1U;Cfull=sum(((U**w)/Z)**2 for d,w,t in D)
 EC=[D0]*n;EL=[D0]*n;EP=[D0]*n;cache={}
 def phi_cached(C):
  v=cache.get(C)
  if v is None:v=ex9.dphi(C);cache[C]=v
  return v
 def rec(items,depth,den):
  groups={}
  for d,w,t in items:
   z=d[depth];groups[z]=groups.get(z,D0)+U**w
  mass=den/Z;qs=[v/den for v in groups.values()];C=sum(v*v for v in qs)
  EC[depth]+=mass*C;EL[depth]+=-mass*C.ln();EP[depth]+=mass*phi_cached(C)
  if depth==n-1:return
  for z,v in groups.items():rec([it for it in items if it[0][depth]==z],depth+1,v)
 rec(D,0,Z);Rphi=sum(EP)-target;R2=sum(EL)-target;RJ=-sum(x.ln() for x in EC)-target;Rfull=-Cfull.ln()-target
 return {'D':len(D),'n':n,'Z':str(Z),'Ea':str(Ea),'target':str(target),'Cfull':str(Cfull),'HminusL':str(Z.ln()),'EC':[str(x) for x in EC],'R_phi':str(Rphi),'R2':str(R2),'RJ':str(RJ),'Rfull':str(Rfull),'phi_cache':len(cache),'wall':round(time.time()-t0,2)}
if __name__=='__main__':
 root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program'
 D=pickle.load(open(root+'/runs/phase81/pod_v_verify/c7-v-w1/outputs/own_Dsets_phase81.pkl','rb'))['D21']
 r=exact_stats_D(D,21);print('own n21 exact', {k:r[k] for k in ['D','Z','Ea','target','Cfull','R_phi','R2','RJ','Rfull','phi_cache','wall']});json.dump(r,open('outputs/own_exact_n21_additive_phase87.json','w'),indent=1)
 # combine with new n9 canonical exact from own
 n9=json.load(open('outputs/own_all_new_n9_minimizers_phase87.json'))
 n30={k:str(Decimal(r[k])+Decimal(n9[k])) for k in ['R_phi','R2','RJ','Rfull','Ea','target']}
 n30['Z']=str(Decimal(r['Z'])*Decimal(n9['Z_exact']));n30['Cfull']=str(Decimal(r['Cfull'])*Decimal(n9['Cfull_exact']));n30['D']=7721*int(n9['D_ranges'][0]);n30['rank']=10;n30['n']=30;n30['HminusL']=str(Decimal(n30['Z']).ln())
 cur30={'R_phi':'1.374969912101972638782747962297746921391588197063639487425773986052489468869285469220524117391033280'}
 print('n30 candidate exact', {k:n30[k] for k in ['R_phi','R2','RJ','Rfull','Ea','target','Cfull','Z','D','rank']});print('delta vs current n30 Rphi',Decimal(n30['R_phi'])-Decimal(cur30['R_phi']))
 json.dump({'n21_exact':r,'new_n9_exact':{k:n9[k] for k in ['R_phi_exact','R2_exact','RJ_exact','Rfull_exact','Ea_exact','target_exact','Cfull_exact','Z_exact','hist','D_ranges','minimizer_count','all_exact_metrics_equal_180digits']},'n30_new_candidate_exact':n30,'current_n30_exact_Rphi':cur30['R_phi'],'delta_Rphi_vs_current_n30':str(Decimal(n30['R_phi'])-Decimal(cur30['R_phi']))},open('outputs/own_n30_new_exact_additive_phase87.json','w'),indent=1)
