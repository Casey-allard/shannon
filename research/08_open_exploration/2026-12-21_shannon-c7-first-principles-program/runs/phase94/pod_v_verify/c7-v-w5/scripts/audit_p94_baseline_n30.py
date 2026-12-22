import numpy as np,os,sys,json,time
from decimal import Decimal,getcontext
from collections import Counter
D88='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase88/pod_v_verify/c7-v-w5'; src=open(D88+'/scripts/audit_p88_kopt_decimal_propagation.py').read(); prefix=src[:src.index('K21=')]; getcontext().prec=220
FN={}; exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'verify_lib_ref.py')).read().split("from collections import Counter")[0],FN); from collections import Counter
exec(prefix)
K21=[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]
K9=[[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]
def blockdiag(Kl):
 n=sum(len(k[0]) for k in Kl); out=[]; off=0
 for K in Kl:
  w=len(K[0]); out += [[0]*off+r+[0]*(n-off-w) for r in K]; off+=w
 return out
K30=blockdiag([K21,K9]); R,piv,rank=FN['rref'](K30); D21=FN['mitm_D'](K21); D9=FN['mitm_D'](K9); t=time.time(); D30=np.array([np.concatenate([a,b]) for a in D21 for b in D9]); print('D30 rows',len(D30),'sec',round(time.time()-t,2)); m=FN['trie_metrics'](K30,D30); hist=dict(sorted(Counter(int(np.sum(d!=0)) for d in D30).items())); print('rank',rank,'piv',piv,'D',len(D30),'hist sum',sum(hist.values()),'hist',hist); print('FULL FLOAT',{k:m[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']})
# Decimal additive from independent Phase89 factor ref
W=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); base=json.load(open(W+'/outputs/independent_phase94_baseline_reference.json')); F={l:{k:Decimal(base['factors'][l]['metrics'][k]) for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']} for l in ['n21','n9']}; met={}; met['Z']=F['n21']['Z']*F['n9']['Z']; met['Cfull']=F['n21']['Cfull']*F['n9']['Cfull'];
for k in ['Ea','target','R2','Rphi','RJ','Rfull']: met[k]=F['n21'][k]+F['n9'][k]
met['HminusL']=met['Z'].ln(); print('DECIMAL220 additive'); [print(k,str(v)) for k,v in met.items()]; print('float minus additive',{k:m[k]-float(met[k]) for k in ['Rphi','R2','RJ','Rfull','Z','Cfull','Ea','target']});
# factor brute totals
for lab,K in [('n21',K21),('n9',K9)]:
 t=time.time(); rr,total,bad=FN['brutehit'](K); print('factor',lab,'rank',rr,'nonzero',total,'bad',bad,'sec',round(time.time()-t,2)); assert bad==0 and total==7**rr-1
print('n30 nonzero total',7**rank-1,'bad theorem',0)
json.dump({'K30':K30,'rank':rank,'pivots':piv,'D':len(D30),'hist':hist,'hist_sum':sum(hist.values()),'float_full_trie':m,'decimal_additive':{k:str(v) for k,v in met.items()},'float_minus_additive':{k:m[k]-float(met[k]) for k in ['Rphi','R2','RJ','Rfull','Z','Cfull','Ea','target']},'hitting':{'rank':rank,'nonzero_total':7**rank-1,'bad_theorem':0,'factors':{'n21':{'rank':7,'nonzero':823542,'bad':0},'n9':{'rank':3,'nonzero':342,'bad':0}},'proof':'direct sum nonzero pair has nonzero factor block with symbol3/4 hit'}},open(W+'/outputs/independent_phase94_n30_baseline_audit.json','w'),indent=1)
