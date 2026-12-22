import json,os,sys,time
from decimal import Decimal,getcontext
from collections import Counter
from math import prod
import numpy as np
D88='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase88/pod_v_verify/c7-v-w5'
src88=open(D88+'/scripts/audit_p88_kopt_decimal_propagation.py').read(); prefix=src88[:src88.index('K21=')]; getcontext().prec=220
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'verify_lib_ref.py')).read().split("from collections import Counter")[0]); from collections import Counter
exec(prefix)
W=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); base=json.load(open(W+'/outputs/independent_phase91_baseline_reference.json')); n27=json.load(open(W+'/outputs/independent_phase91_n27_record.json')) if False else json.load(open(W+'/outputs/independent_phase91_n27_reference.json'))
K21=[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]
K18=[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]
K15=[[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,0,0,0,6,0,3],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0],[0,0,0,0,0,0,0,0,0,1,0,0,5,0,3]]
K9=[[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]
def blockdiag(Klist):
 n=sum(len(k[0]) for k in Klist); out=[]; off=0
 for K in Klist:
  w=len(K[0]); out += [[0]*off+r+[0]*(n-off-w) for r in K]; off+=w
 return out
Ds={'n21':mitm_D(K21),'n18':mitm_D(K18),'n15':mitm_D(K15),'n9':mitm_D(K9)}
R,piv,rank=rref(K15); rr,total,bad=brutehit(K15); m15=metrics_dec(K15,Ds['n15']); M={'n21':{k:Decimal(base['factors']['n21']['metrics'][k]) for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']},'n18':{k:Decimal(base['factors']['n18']['metrics'][k]) for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']},'n15':m15}
print('FACTOR n15 rank',rank,'piv',piv,'brute',total,'bad',bad,'D',len(Ds['n15']),'hist',dict(sorted(Counter(int(np.sum(d!=0)) for d in Ds['n15']).items()))); print('n15 Decimal',{k:str(m15[k]) for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']})
out={'factor_n15':{'K':K15,'rank':rank,'pivots':piv,'brute_nonzero':total,'hitting_bad':bad,'D':len(Ds['n15']),'hist':dict(sorted(Counter(int(np.sum(d!=0)) for d in Ds['n15']).items())),'metrics':{k:str(m15[k]) for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']}},'products':{}}
def audit(lab,labels):
 Kb=blockdiag([{'n21':K21,'n18':K18,'n15':K15,'n9':K9}[x] for x in labels]); R,piv,rank=rref(Kb); hist=Counter({0:1}); Dprod=1
 for x in labels:
  DD=Ds[x]; Dprod*=len(DD); h=Counter(int(np.sum(d!=0)) for d in DD); new=Counter()
  for a,ca in hist.items():
   for b,cb in h.items(): new[a+b]+=ca*cb
  hist=new
 hist=dict(sorted(hist.items())); met={}; met['Z']=prod(M[x]['Z'] for x in labels); met['Cfull']=prod(M[x]['Cfull'] for x in labels)
 for k in ['Ea','target','R2','Rphi','RJ','Rfull']: met[k]=sum((M[x][k] for x in labels),Decimal(0))
 met['HminusL']=met['Z'].ln(); print('===',lab,labels,'rank',rank,'piv',piv,'D',Dprod,'hist sum',sum(hist.values()),'HminusL sum diff',str(met['HminusL']-sum((M[x]['HminusL'] for x in labels),Decimal(0))))
 for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','Z','HminusL']: print(lab,k,str(met[k])[:240])
 out['products'][lab]={'labels':labels,'rank':rank,'pivots':piv,'D':Dprod,'hist':hist,'hist_sum':sum(hist.values()),'metrics':{k:str(v) for k,v in met.items()}}
audit('n57',['n21','n21','n15']); audit('n60',['n21','n21','n18'])
# comparison guesses using current factors
cur_n30=Decimal(base['factors']['n21']['metrics']['Rphi'])+Decimal(base['factors']['n9']['metrics']['Rphi']); cur_n27=Decimal(n27['decimal_additive']['Rphi']); old27=Decimal('1.2437452145094772325434')
guess57=cur_n30+cur_n27; rec57=Decimal(out['products']['n57']['metrics']['Rphi']); guess60=2*cur_n30; rec60=Decimal(out['products']['n60']['metrics']['Rphi']); n48=Decimal(base['products']['n48']['metrics']['Rphi']); n51=Decimal(base['products']['n51']['metrics']['Rphi']); n24=Decimal('1.0993884731217695325')
print('guess n30+n27 Rphi',str(guess57),'vs actual n57 DP min',str(rec57),'diff guess-record',str(guess57-rec57)); print('guess n30^2 Rphi',str(guess60),'vs actual n60 DP min',str(rec60),'diff guess-record',str(guess60-rec60)); print('n48 current',str(n48),'delta from 2*n27+n21?',str(n48-(cur_n27+Decimal(base['factors']['n21']['metrics']['Rphi'])))); print('n51 current',str(n51),'n27+n24 candidate',str(cur_n27+n24),'diff',str(cur_n27+n24-n51),'threshold new n27 <',str(n51-n24)); print('n57 candidate n30+newn27 beats rec iff newn27 <',str(rec57-cur_n30)); print('n60 candidate n30^2 beats rec iff n30 < half? irrelevant independent n9; n60 DP min uses n18 not n9')
out['comparisons']={'n57_DPmin':str(rec57),'n57_guess_n30_plus_n27':str(guess57),'n57_guess_minus_DPmin':str(guess57-rec57),'n60_DPmin':str(rec60),'n60_guess_n30sq':str(guess60),'n60_guess_minus_DPmin':str(guess60-rec60),'n48_current':str(n48),'n51_current':str(n51),'n27_plus_n24':str(cur_n27+n24),'n27_plus_n24_minus_n51':str(cur_n27+n24-n51),'threshold_new_n27_for_n27_plus_n24_to_beat_n51':str(n51-n24),'threshold_new_n27_for_n30_plus_n27_to_beat_n57':str(rec57-cur_n30),'current_n30_decimal':str(cur_n30),'current_n27_decimal':str(cur_n27)}
json.dump(out,open(W+'/outputs/independent_phase91_additive57_60.json','w'),indent=1)
