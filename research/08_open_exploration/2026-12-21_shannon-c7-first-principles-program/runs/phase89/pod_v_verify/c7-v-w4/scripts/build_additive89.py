import os,sys,json,time,functools
from decimal import Decimal,getcontext
CR=os.path.abspath(os.path.join(os.path.dirname(__file__),'../../../../..')); MY=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); t0=time.time(); sys.path.insert(0,CR+'/runs/phase86/pod_e_entropy/members/c7-e-w5/scripts'); import audit_lib as A
K={'n21':[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],
'n18':[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],
'n12':[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],
'n9':[[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]],'n6':[[1,0,3,4,6,2],[0,1,0,3,2,0]]}
F={}; p87=json.load(open(CR+'/runs/phase87/pod_v_verify/c7-v-w4/outputs/audit_phase87_newbest_n30_clean.json')); d21=p87['n21_baseline']['Decimal220']; hist21={int(k):int(v) for k,v in p87['n21_baseline']['hist'].items()}
p88=json.load(open(CR+'/runs/phase88/pod_v_verify/c7-v-w4/outputs/audit_phase88_parentK_equiv_clean.json')); d9=p88['parentK']['Decimal230']; hist9={int(k):int(v) for k,v in p88['parentK']['hist'].items()}
F['n21']={'K':K['n21'],'rank':7,'hit_bad':0,'D':7721,'hist':hist21,'metrics':d21,'pivots':[0,1,2,3,4,7,11]}
F['n9']={'K':K['n9'],'rank':3,'hit_bad':0,'D':47,'hist':hist9,'metrics':d9,'pivots':[0,2,4]}
for nm in ['n18','n12','n6']:
 Kx=K[nm]; rank=A.rank_mod7(Kx); hit=A.hitting_brute(Kx); Dm=A.build_D_mitm(Kx); Dd=A.build_D_direct(Kx); hist={int(k):int(v) for k,v in A.weight_hist(Dm).items()}; getcontext().prec=80; t=time.time(); ds=A.trie_decimal(Dm,prec=60); dec={k:str(ds[k]) if isinstance(ds[k],Decimal) else ds[k] for k in ('R_phi','R2','R_J','R_full','Ea','target','C_full','Z','D_size')}
 F[nm]={'K':Kx,'rank':rank,'hit_bad':hit['bad_nonzero'],'D':len(Dm),'D_equal_direct':len(Dm)==len(Dd) and A.D_digest_lex(Dm)==A.D_digest_lex(Dd),'hist':hist,'hist_sum':sum(hist.values()),'metrics':dec,'pivots':A.rref_mod7(Kx)[1]}; print('FACTOR',nm,'rank',rank,'hitbad',hit['bad_nonzero'],'D',len(Dm),'pivots',F[nm]['pivots'],'hist',hist,'Rphi60',dec['R_phi'],'sec',round(time.time()-t,2),flush=True)
def product(factors,piv_blocks):
 getcontext().prec=100
 out={'factors':factors,'rank':sum(F[x]['rank'] for x in factors),'D':1,'hist':{0:1}}
 for x in factors:
  out['D']*=F[x]['D']; nh={}
  for i,a in out['hist'].items():
   for j,b in F[x]['hist'].items(): nh[i+j]=nh.get(i+j,0)+a*b
  out['hist']=nh
 out['hist_sum']=sum(out['hist'].values()); out['hist_matches_D']=out['hist_sum']==out['D']
 for k in ('R_phi','R2','R_J','R_full','Ea','target'): out[k]=str(+sum((Decimal(F[x]['metrics'][k]) for x in factors),Decimal(0)))
 out['C_full']=str(+functools.reduce(lambda a,b:a*b,(Decimal(F[x]['metrics']['C_full']) for x in factors),Decimal(1)))
 out['Z']=str(+functools.reduce(lambda a,b:a*b,(Decimal(F[x]['metrics']['Z']) for x in factors),Decimal(1)))
 out['pivots']=[off+v for (x,off) in piv_blocks for v in F[x]['pivots']]; out['piv_blocks']=piv_blocks
 for k in ('R_phi','R2','R_J','R_full','Ea','target','C_full','Z'): out[k+'_float']=float(Decimal(out[k]))
 print('PRODUCT',factors,'rank',out['rank'],'D',out['D'],'hist_sum',out['hist_sum'],'match',out['hist_matches_D'],'pivots',out['pivots'],flush=True)
 for k in ('R_phi','R2','R_J','R_full','Ea','target','C_full','Z'): print(' ',k,out[k],flush=True)
 return out
P48=product(['n21','n18','n9'],[('n21',0),('n18',21),('n9',39)])
P51=product(['n9','n21','n21'],[('n9',0),('n21',9),('n21',30)])
P54=product(['n21','n12','n21'],[('n21',0),('n12',21),('n21',33)])
Pold48=product(['n21','n21','n6'],[('n21',0),('n21',21),('n6',42)])
getcontext().prec=140
out={'phase':89,'factors':F,'n48':P48,'n51':P51,'n54':P54,'old_n48_n21sq_plus_n6':Pold48,'precision_note':'factors n18/n12/n6 Decimal60; n21 Decimal220/n9 Decimal230 then sums/products normalized context100; exact D/hist integers; floats included','seconds':time.time()-t0}
json.dump(out,open(MY+'/outputs/audit_phase89_additive_clean.json','w'),indent=2)
for nm,new,old in [('n48',P48,Pold48),('n51',P51,None),('n54',P54,None)]:
 print('COMPARE',nm,'newRphi',new['R_phi'],'oldRphi',old['R_phi'] if old else ('prior2.3218677222700927' if nm=='n51' else 'prior2.4528839006258547'))
 if old: print(' delta',str(Decimal(new['R_phi'])-Decimal(old['R_phi'])))
print('DONE',round(time.time()-t0,2))
