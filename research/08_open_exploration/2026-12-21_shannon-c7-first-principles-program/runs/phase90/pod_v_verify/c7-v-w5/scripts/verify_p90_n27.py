import numpy as np,json,os,time
from decimal import Decimal,getcontext
from collections import Counter
getcontext().prec=220
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'verify_lib_ref.py')).read().split("from collections import Counter")[0]); from collections import Counter
W=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); A=json.load(open(W+'/outputs/independent_phase90_baseline_reference.json')); F=A['factors']; P=A['products']
K18=[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]
K9=[[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]
K21=[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]
def blockdiag(Klist):
 n=sum(len(k[0]) for k in Klist); out=[]; off=0
 for K in Klist:
  w=len(K[0]); out += [[0]*off+r+[0]*(n-off-w) for r in K]; off+=w
 return out
def histconv(labels):
 hist=Counter({0:1})
 for x in labels:
  h=Counter({int(k):v for k,v in F[x]['hist'].items()}); new=Counter()
  for a,ca in hist.items():
   for b,cb in h.items(): new[a+b]+=ca*cb
  hist=new
 return dict(sorted(hist.items()))
K27=blockdiag([K18,K9]); R,piv,rank=rref(K27); D18=mitm_D(K18); D9=mitm_D(K9); t=time.time(); D27=np.array([np.concatenate([a,b]) for a in D18 for b in D9]); m=trie_metrics(K27,D27); hist=dict(sorted(Counter(int(np.sum(d!=0)) for d in D27).items())); print('N27 blockdiag[n18,n9] rank',rank,'piv',piv,'D',len(D27),'hist sum',sum(hist.values()),'trie sec',round(time.time()-t,2)); print('hist',hist); print('FULL FLOAT trie',{k:m[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']})
# additive Decimal from independently audited factors at prec220
met={}; met['Z']=Decimal(F['n18']['metrics']['Z'])*Decimal(F['n9']['metrics']['Z']); met['Cfull']=Decimal(F['n18']['metrics']['Cfull'])*Decimal(F['n9']['metrics']['Cfull'])
for k in ['Ea','target','R2','Rphi','RJ','Rfull']: met[k]=Decimal(F['n18']['metrics'][k])+Decimal(F['n9']['metrics'][k])
met['HminusL']=met['Z'].ln(); print('ADDITIVE Decimal220:'); [print(k,str(v)) for k,v in met.items()]
# float additive diff
fl={k:m[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']}; print('float full vs additive deltas',{k:fl[k]-float(met[k]) for k in ['Rphi','R2','RJ','Rfull','Z','Cfull','Ea','target']})
# check n27+n21 rank/D/hist/additive equals current n48
K48b=blockdiag([K27,K21]); R48,piv48,rank48=rref(K48b); Dprod=len(D27)*7721; hist48=Counter({0:1})
for h in [Counter({int(k):v for k,v in hist.items()}),Counter({int(k):v for k,v in F['n21']['hist'].items()})]:
 new=Counter()
 for a,ca in hist48.items():
  for b,cb in h.items(): new[a+b]+=ca*cb
 hist48=new
 hist48=dict(sorted(hist48.items())); rphi48=met['Rphi']+Decimal(F['n21']['metrics']['Rphi']); print('N27+n21=blockdiag[n18,n9,n21] rank',rank48,'piv',piv48,'D',Dprod,'hist sum',sum(hist48.values()),'hist current n48 equal',hist48=={int(k):v for k,v in P['n48']['hist'].items()}); print('Rphi n27+n21',str(rphi48)); print('current n48 reference Rphi',P['n48']['metrics']['Rphi']); print('delta',str(rphi48-Decimal(P['n48']['metrics']['Rphi'])))
# compare w5 decimals
w5='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase90/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase90_propagation_audit_baseline.json'; T=json.load(open(w5))['targets']['n27']; addw=T['decimal_additive_prediction']; print('W5 comparison:')
for k in ['R_phi','R2','R_J','R_full','HminusL','Ea','target']:
 mine=str(met[{'R_phi':'Rphi','R_J':'RJ','R_full':'Rfull'}.get(k,k)]); w=addw[k]; n=0
 for a,b in zip(mine,w):
  if a!=b: break
  n+=1
 print(k,'w5',w[:90],'matches first digits',n,'len mine',len(mine))
print('W5 n27 rank',T['rank'],'piv',T['pivots'],'D',T['D'],'hist sum',sum(T['D_product_weight_hist'].values()),'float trie Rphi',T['float_product_trie']['R_phi'],'record old',T['record_comparison']['current_record_Rphi_decimal'],'delta',T['record_comparison']['delta_vs_current_record_decimal'])
out={'K27':K27,'rank':rank,'pivots':piv,'D':len(D27),'hist':hist,'hist_sum':sum(hist.values()),'float_full_trie':m,'decimal_additive':{k:str(v) for k,v in met.items()},'float_minus_additive':{k:fl[k]-float(met[k]) for k in ['Rphi','R2','RJ','Rfull','Z','Cfull','Ea','target']},'n27_plus_n21_n48':{'labels':['n18','n9','n21'],'rank':rank48,'pivots':piv48,'D':Dprod,'hist_sum':sum(hist48.values()),'hist_equals_current_n48':hist48=={int(k):v for k,v in P['n48']['hist'].items()},'Rphi_additive':str(rphi48),'delta_vs_current_n48':str(rphi48-Decimal(P['n48']['metrics']['Rphi'])),'Rphi_current_n48':P['n48']['metrics']['Rphi']},'comparison':{'old_n27_record_Rphi':'1.2437452145094772325434','new_n27_Rphi':str(met['Rphi']),'delta_new_minus_old':str(met['Rphi']-Decimal('1.2437452145094772325434')),'strict_lower_old':met['Rphi']<Decimal('1.2437452145094772325434')},'hitting':{'definition':'brutehit counts nonzero F7^rank coefficient vectors whose codeword has NO coordinate in {3,4}; bad0 means every nonzero combo hits at least one of symbol3/4','n18_brute':{'rank':F['n18']['rank'],'nonzero':7**F['n18']['rank']-1,'bad':F['n18']['hitting_bad']},'n9_brute':{'rank':F['n9']['rank'],'nonzero':7**F['n9']['rank']-1,'bad':F['n9']['hitting_bad']},'n27_nonzero':7**rank-1,'n27_bad_theorem':0,'proof':'direct sum: nonzero (a,b) over F7×F7; if a≠0 block n18 has a symbol3/4; if b≠0 block n9 has a symbol3/4; at least one nonzero gives combined codeword a hit. Therefore all 7^9−1=40353606 nonzero combos hit bad0.'}}
json.dump(out,open(W+'/outputs/independent_phase90_n27_record.json','w'),indent=1)
