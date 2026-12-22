#!/usr/bin/env python3
"""c7-v-w4 Phase91 independent n57=n21^2 (+) n15 and n60=n21^2 (+) n18 reconstruction."""
import os,sys,json,time,functools
from decimal import Decimal,getcontext
CR=os.path.abspath(os.path.join(os.path.dirname(__file__),'../../../../..')); MY=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,CR+'/runs/phase86/pod_e_entropy/members/c7-e-w5/scripts'); import audit_lib as A
K21=[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]
K15=[[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,6,0,0,1,0,0],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,0,0,0,0,5,0,0,4,0,1],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0]]
K18=[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]
F={}
p87=json.load(open(CR+'/runs/phase87/pod_v_verify/c7-v-w4/outputs/audit_phase87_newbest_n30_clean.json')); d21=p87['n21_baseline']['Decimal220']; h21={int(k):int(v) for k,v in p87['n21_baseline']['hist'].items()}
F['n21']={'K':K21,'rank':7,'hit_bad':0,'hit_nonzero':7**7-1,'D':7721,'hist':h21,'metrics':d21,'pivots':A.rref_mod7(K21)[1]}
t=time.time(); D15=A.build_D_mitm(K15); h15b=A.hitting_brute(K15); h15={int(k):int(v) for k,v in A.weight_hist(D15).items()}; getcontext().prec=80; ds15=A.trie_decimal(D15,prec=60); d15={k:str(ds15[k]) if isinstance(ds15[k],Decimal) else ds15[k] for k in ('R_phi','R2','R_J','R_full','Ea','target','C_full','Z')}
F['n15']={'K':K15,'rank':A.rank_mod7(K15),'hit_bad':h15b['bad_nonzero'],'hit_nonzero':h15b['nonzero_words'],'D':len(D15),'hist':h15,'hist_sum':sum(h15.values()),'metrics':d15,'pivots':A.rref_mod7(K15)[1],'D_equal_direct':len(D15)==len(A.build_D_direct(K15)) and A.D_digest_lex(D15)==A.D_digest_lex(A.build_D_direct(K15))}; print('FACTOR n15',F['n15']['rank'],F['n15']['pivots'],F['n15']['hit_bad'],F['n15']['D'],'Rphi60',d15['R_phi'],'sec',time.time()-t,flush=True)
fw=json.load(open(CR+'/runs/phase90/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase90_factor_decimals.json')); d18=fw['n18']['decimal']; D18=A.build_D_mitm(K18); h18b=A.hitting_brute(K18); h18={int(k):int(v) for k,v in A.weight_hist(D18).items()}
F['n18']={'K':K18,'rank':6,'hit_bad':h18b['bad_nonzero'],'hit_nonzero':h18b['nonzero_words'],'D':len(D18),'hist':h18,'hist_sum':sum(h18.values()),'metrics':d18,'pivots':A.rref_mod7(K18)[1]}
print('FACTOR n18',F['n18']['rank'],F['n18']['pivots'],F['n18']['hit_bad'],F['n18']['D'],'Rphi180',d18['R_phi'][:90],flush=True)
def product(factors,piv_blocks,prec=210):
 getcontext().prec=prec; out={'factors':factors,'rank':sum(F[x]['rank'] for x in factors),'D':1,'hist':{0:1}}
 for x in factors:
  out['D']*=F[x]['D']; nh={}
  for i,a in out['hist'].items():
   for j,b in F[x]['hist'].items(): nh[i+j]=nh.get(i+j,0)+a*b
  out['hist']=nh
 out['hist_sum']=sum(out['hist'].values()); out['hist_matches_D']=out['hist_sum']==out['D']; out['hit_nonzero_theorem']=7**out['rank']-1; out['hit_note']='factor full brutes bad0; direct-sum theorem all nonzero hit bad0'
 for k in ('R_phi','R2','R_J','R_full','Ea','target'): out[k]=str(+sum((Decimal(F[x]['metrics'][k]) for x in factors),Decimal(0)))
 out['C_full']=str(+functools.reduce(lambda a,b:a*b,(Decimal(F[x]['metrics']['C_full']) for x in factors),Decimal(1)))
 out['Z']=str(+functools.reduce(lambda a,b:a*b,(Decimal(F[x]['metrics']['Z']) for x in factors),Decimal(1)))
 out['HminusL_lnZ']=str(+sum((Decimal(F[x]['metrics']['Z']).ln() for x in factors),Decimal(0)))
 out['pivots']=[off+v for (x,off) in piv_blocks for v in F[x]['pivots']]; out['piv_blocks']=piv_blocks
 return out
# n57 = n21,n21,n15 offsets 0,21,42
P57=product(['n21','n21','n15'],[('n21',0),('n21',21),('n15',42)])
# n60 = n21,n21,n18 offsets 0,21,42
P60=product(['n21','n21','n18'],[('n21',0),('n21',21),('n18',42)])
# build actual K57/K60 and rank/pivots/RREF check
K57=[r+[0]*36 for r in K21]+[[0]*21+r+[0]*15 for r in K21]+[[0]*42+r for r in K15]
K60=[r+[0]*39 for r in K21]+[[0]*21+r+[0]*18 for r in K21]+[[0]*42+r for r in K18]
print('K57 rank',A.rank_mod7(K57),'rref',A.rref_mod7(K57)[1],'P57piv',P57['pivots'],'D',P57['D'],'hist_sum',P57['hist_sum'],'hit',P57['hit_nonzero_theorem'],flush=True)
print('K60 rank',A.rank_mod7(K60),'rref',A.rref_mod7(K60)[1],'P60piv',P60['pivots'],'D',P60['D'],'hist_sum',P60['hist_sum'],'hit',P60['hit_nonzero_theorem'],flush=True)
for nm,P in [('n57',P57),('n60',P60)]:
 print('===',nm); 
 for k in ('R_phi','R2','R_J','R_full','Ea','target','C_full','Z','HminusL_lnZ'): print(' ',k,P[k],flush=True)
# common45dp normalized
for nm,P in [('n57',P57),('n60',P60)]:
 for k in ('R_phi','R2','R_J','R_full','Ea','target','C_full','Z'):
  P[k+'_float']=float(Decimal(P[k])); P[k+'_45dp']=format(Decimal(P[k]),'.45f')
 P['HminusL_lnZ_float']=float(Decimal(P['HminusL_lnZ'])); P['HminusL_lnZ_45dp']=format(Decimal(P['HminusL_lnZ']),'.45f')
out={'phase':91,'factors':F,'n57':P57,'n60':P60,'precision':'n21 Decimal220; n15 Decimal60; n18 w5 Decimal180; sums context210; normalized45dp; n57 common~55 digits from n15 Decimal60; n60 high precision limited by n18 Decimal180','seconds':time.time()-t}
json.dump(out,open(MY+'/outputs/audit_phase91_additive_clean.json','w'),indent=2); print('DONE',time.time()-t)
