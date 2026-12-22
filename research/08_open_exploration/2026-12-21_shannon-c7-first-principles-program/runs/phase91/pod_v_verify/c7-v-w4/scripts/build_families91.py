#!/usr/bin/env python3
"""Phase91 c7-v-w4 formula/rank/D/hist/additive metrics audit of PodS periodic families."""
import os,sys,json,time,functools
from decimal import Decimal,getcontext
CR=os.path.abspath(os.path.join(os.path.dirname(__file__),'../../../../..')); MY=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
A91=json.load(open(MY+'/outputs/audit_phase91_additive_clean.json')); F=A91['factors']; w4=json.load(open(CR+'/runs/phase91/pod_s_spectral/w4_refreshed_dp/outputs/01_refreshed_dp.json'))
d21=F['n21']['metrics']; h21={int(k):int(v) for k,v in F['n21']['hist'].items()}; d15=F['n15']['metrics']; d18=F['n18']['metrics']; h18={int(k):int(v) for k,v in F['n18']['hist'].items()}
p88=json.load(open(CR+'/runs/phase88/pod_v_verify/c7-v-w4/outputs/audit_phase88_parentK_equiv_clean.json')); d9=p88['parentK']['Decimal230']; h9={int(k):int(v) for k,v in p88['parentK']['hist'].items()}
a89=json.load(open(CR+'/runs/phase89/pod_v_verify/c7-v-w4/outputs/audit_phase89_additive_clean.json')); d6=a89['factors']['n6']['metrics']; h6={int(k):int(v) for k,v in a89['factors']['n6']['hist'].items()}
for nm in ('n21','n15','n18','n9','n6'):
 pass
def conv(hs):
 out={0:1}
 for h in hs:
  nh={}
  for i,a in out.items():
   for j,b in h.items(): nh[i+j]=nh.get(i+j,0)+a*b
  out=nh
 return out
def summet(fnames,keys=('R_phi','R2','R_J','R_full','Ea','target')):
 mets={'n21':d21,'n15':d15,'n18':d18,'n9':d9,'n6':d6}; out={}
 for k in keys: out[k]=str(+sum((Decimal(mets[n][k]) for n in fnames),Decimal(0)))
 out['C_full']=str(+functools.reduce(lambda a,b:a*b,(Decimal(mets[n]['C_full']) for n in fnames),Decimal(1)))
 out['Z']=str(+functools.reduce(lambda a,b:a*b,(Decimal(mets[n]['Z']) for n in fnames),Decimal(1)))
 out['HminusL']=str(+sum((Decimal(mets[n]['Z']).ln() for n in fnames),Decimal(0)))
 return out
getcontext().prec=250
out={'phase':91,'note':'Independent additive families from factors: n21 D7721 rank7 hit823542bad0; n15 D563 rank5 hit16806bad0; n18 D2069 rank6 hit117648bad0; n9 K_ORDER D47 rank3 hit342bad0; n6 D11 rank2 hit32bad0. n21 Decimal220,n9 Decimal230,n18 w5 Decimal180,n15/n6 Decimal60; sums context250 normalized45dp; HminusL=lnZ additive. w4/w5 float tables compared.','n27fam':[],'C9fam':[]}
# n27 family k=0..10 ; n=27+21k ; factors n18,n9,+k*n21 ; existing k0=n27,k1=n48 ; new explicit improvements k2..10 n69..237
w4n={x['n']:x for x in w4['n27_driven_periodic']}
for k in range(0,11):
 n=27+21*k; fac=['n18','n9']+['n21']*k; new=summet(fac); hist=conv([h18,h9]+[h21]*k); D=97243*7721**k; rank=9+7*k
 assert sum(hist.values())==D
 ent={'family':'n27','k':k,'n':n,'composition':'n18+n9+'+str(k)+'*n21','rank':rank,'D':D,'hist_sum':sum(hist.values()),'hist_sum_matches_D':sum(hist.values())==D,'hit_nonzero_theorem':7**rank-1,'hit_note':'direct-sum theorem factor full bad0 (n18,n9,n21); all nonzero hit bad0','new_metrics':new}
 # old/noC min = (k+1)*n21+n6
 old=summet(['n21']*(k+1)+['n6']); Dold=7721**(k+1)*11; ent['old_noC_decomp']=['n21']*(k+1)+['n6']; ent['old_noC_D']=Dold; ent['old_noC_rank']=9+7*k; ent['old_noC_metrics']=old
 for key in ('R_phi','R2','R_J','R_full','Ea','target','C_full','Z'):
  ent['new_'+key+'_45dp']=format(Decimal(new[key]),'.45f'); ent[key+'_float']=float(Decimal(new[key])); ent['old_'+key+'_float']=float(Decimal(old[key]))
 ent['delta_new_minus_old_Rphi']=str(Decimal(new['R_phi'])-Decimal(old['R_phi']))
 ent['delta_new_minus_old_R2']=str(Decimal(new['R2'])-Decimal(old['R2']))
 ent['delta_new_minus_old_Rfull']=str(Decimal(new['R_full'])-Decimal(old['R_full']))
 ent['classification']='existing n27 new Phase90' if k==0 else ('existing n48 Phase89' if k==1 else 'newly recorded additive improvement over old/noC DP minimum; prior explicit report absent per w4 search')
 if k>=2 and n in w4n:
  w=w4n[n]; ent['w4_Rphi']=w['metrics']['R_phi']; ent['w4_noC_Rphi']=w['noC_min']['R_phi']; ent['w4_D']=w['metrics']['D']; ent['w4_rank']=w['metrics']['rank']; ent['D_rank_match_w4']=(w['metrics']['D']==D and w['metrics']['rank']==rank); ent['Rphi_abs_diff_vs_w4']=abs(ent['R_phi_float']-w['metrics']['R_phi']); ent['w4_improvement']=w.get('improvement_vs_noC')
 out['n27fam'].append(ent)
# C9 family k=0..10 ; n=9+21k ; factors n9 + k*n21 ; existing k0 n9,k1 n30,k2 n51 ; new k3..10 n72..219
w4c={x['n']:x for x in w4['C9_driven_periodic']}
for k in range(0,11):
 n=9+21*k; fac=['n9']+['n21']*k; new=summet(fac); hist=conv([h9]+[h21]*k); D=47*7721**k; rank=3+7*k; assert sum(hist.values())==D
 ent={'family':'C9','k':k,'n':n,'composition':'n9+'+str(k)+'*n21','rank':rank,'D':D,'hist_sum':sum(hist.values()),'hist_sum_matches_D':sum(hist.values())==D,'hit_nonzero_theorem':7**rank-1,'hit_note':'direct-sum theorem factor full bad0 (n9,n21); all nonzero hit bad0','new_metrics':new}
 if k>=1:
  old=summet(['n21']*(k-1)+['n15','n15']); Dold=7721**(k-1)*563**2; ent['old_noC_decomp']=['n21']*(k-1)+['n15','n15']; ent['old_noC_D']=Dold; ent['old_noC_rank']=rank; ent['old_noC_metrics']=old
  ent['delta_new_minus_old_Rphi']=str(Decimal(new['R_phi'])-Decimal(old['R_phi'])); ent['delta_new_minus_old_R2']=str(Decimal(new['R2'])-Decimal(old['R2'])); ent['delta_new_minus_old_Rfull']=str(Decimal(new['R_full'])-Decimal(old['R_full']))
  for key in ('R_phi','R2','R_J','R_full','Ea','target','C_full','Z'): ent['old_'+key+'_float']=float(Decimal(old[key]))
 else: ent['delta_new_minus_old_Rphi']=None; ent['old_note']='k=0 n9 existing; no old/noC family predecessor'
 for key in ('R_phi','R2','R_J','R_full','Ea','target','C_full','Z'):
  ent['new_'+key+'_45dp']=format(Decimal(new[key]),'.45f'); ent[key+'_float']=float(Decimal(new[key]))
 ent['classification']='existing n9 Phase88' if k==0 else ('existing n30 record' if k==1 else ('existing n51 Phase89 record' if k==2 else 'newly recorded additive improvement over old/noC DP minimum; prior explicit report absent per w4 search'))
 if k>=1 and n in w4c:
  w=w4c[n]; ent['w4_Rphi']=w['metrics']['R_phi']; ent['w4_noC_Rphi']=w['noC_min']['R_phi']; ent['w4_D']=w['metrics']['D']; ent['w4_rank']=w['metrics']['rank']; ent['D_rank_match_w4']=(w['metrics']['D']==D and w['metrics']['rank']==rank); ent['Rphi_abs_diff_vs_w4']=abs(ent['R_phi_float']-w['metrics']['R_phi']); ent['w4_improvement']=w.get('improvement_vs_noC')
 out['C9fam'].append(ent)
out['summary']={'n27fam_new_explicit_improvements':[x['n'] for x in out['n27fam'] if x['k']>=2],'C9fam_new_explicit_improvements':[x['n'] for x in out['C9fam'] if x['k']>=3],'n27fam_improvement_Rphi':out['n27fam'][2]['delta_new_minus_old_Rphi'],'C9fam_improvement_Rphi':out['C9fam'][3]['delta_new_minus_old_Rphi'],'all_w4_D_rank_match':all(x.get('D_rank_match_w4',True) for x in out['n27fam']+out['C9fam']),'max_abs_Rphi_diff_vs_w4':max(x.get('Rphi_abs_diff_vs_w4',0) for x in out['n27fam']+out['C9fam']),'prior_explicit_n69plus_report_found':w4['prior_output_search_phase69_90'].get('explicit_prior_additive_min_report_found')}
json.dump(out,open(MY+'/outputs/audit_phase91_families_clean.json','w'),indent=2)
print(json.dumps(out['summary'],indent=1)); print('n27fam n,newRphi,oldRphi,delta,D'); 
for x in out['n27fam']: print(x['n'],x['new_R_phi_45dp'],x['old_R_phi_float'],x['delta_new_minus_old_Rphi'][:40],x['D'],x['rank'])
print('C9fam'); 
for x in out['C9fam']: print(x['n'],x['new_R_phi_45dp'],x.get('old_R_phi_float'),str(x['delta_new_minus_old_Rphi'])[:40],x['D'],x['rank'])
