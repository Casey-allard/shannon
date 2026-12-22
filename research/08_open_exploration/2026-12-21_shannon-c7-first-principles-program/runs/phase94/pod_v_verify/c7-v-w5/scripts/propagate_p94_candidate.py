import json,os,sys
from decimal import Decimal,getcontext
getcontext().prec=250
D0='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase94'; W=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
w1=json.load(open(D0+'/pod_e_entropy/members/c7-e-w1/outputs/05_decimal_new_best.json'))['new_best']; base=json.load(open(W+'/outputs/independent_phase94_baseline_reference.json')); F={l:{k:Decimal(base['factors'][l]['metrics'][k]) for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']} for l in ['n21','n18','n9']}
# independent constants from our Decimal240 candidate computation
lines=open(W+'/outputs/verify_p94_candidate_decimal_output.txt').read().splitlines(); const={}
keys=['Z','Ea','target','Cfull','Rfull','HminusL']
for line in lines:
 if line.startswith('Z '):
  parts=line.split()
  for i,tok in enumerate(parts[:-1]):
   if tok in keys: const[tok]=Decimal(parts[i+1])
C={k:Decimal(w1[k]) for k in ['R_phi','R2','R_J','R_full','Ea','target','C_full']}; C['Z']=const['Z']; C['HminusL']=const['HminusL']; C['Rphi']=C.pop('R_phi'); C['RJ']=C.pop('R_J'); C['Rfull']=C.pop('R_full'); C['R2']=C['R2']; C['Ea']=C['Ea']; C['target']=C['target']; C['Cfull']=C.pop('C_full')
# compare w1 vs our independent where same
print('independent Z',const['Z']); print('independent Ea',const['Ea']); print('w1 Ea',w1['Ea']); print('independent Cfull',const['Cfull']); print('w1 Cfull',w1['C_full']); print('independent Rfull',const['Rfull']); print('w1 Rfull',w1['R_full']); print('independent HminusL',const['HminusL']);
base30={k:F['n21'][k]+F['n9'][k] for k in ['Ea','target','R2','Rphi','RJ','Rfull']}; base30['Z']=F['n21']['Z']*F['n9']['Z']; base30['Cfull']=F['n21']['Cfull']*F['n9']['Cfull']; base30['HminusL']=base30['Z'].ln(); delta=base30['Rphi']-C['Rphi']; print('baseline30 additive Rphi',base30['Rphi']); print('candidate Rphi',C['Rphi']); print('DELTA baseline-candidate',delta); print('candidate-baseline diff',C['Rphi']-base30['Rphi']); print('candidate R2 positive?',C['R2']>0,'R2',C['R2'])
out={'candidate_metrics':{k:str(v) for k,v in C.items()},'baseline_n30_additive':{k:str(v) for k,v in base30.items()},'delta_baseline_minus_candidate_Rphi':str(delta),'delta_candidate_minus_baseline_Rphi':str(C['Rphi']-base30['Rphi']),'records':{}}
def addprod(label,extra_factors,k21=0,k18=0):
 labels=extra_factors; met={}; Z=C['Z']; Cfull=C['Cfull']; H=C['HminusL']; rank=10; D=Decimal(355543); Rphi=C['Rphi']; R2=C['R2']; RJ=C['RJ']; Rfull=C['Rfull']; Ea=C['Ea']; target=C['target']
 for lab in labels:
  Z*=F[lab]['Z']; Cfull*=F[lab]['Cfull']; H+=F[lab]['HminusL']; rank+={ 'n21':7,'n18':6}[lab]; D*= {'n21':Decimal(7721),'n18':Decimal(2069)}[lab]; Rphi+=F[lab]['Rphi']; R2+=F[lab]['R2']; RJ+=F[lab]['RJ']; Rfull+=F[lab]['Rfull']; Ea+=F[lab]['Ea']; target+=F[lab]['target']
 # use direct product/log sums carefully; H recompute lnZ; target/Ea sums
 met={'Z':Z,'Cfull':Cfull,'HminusL':Z.ln(),'Rphi':Rphi,'R2':R2,'RJ':RJ,'Rfull':Rfull,'Ea':Ea,'target':target}
 out['records'][label]={'labels':['n30new']+labels,'rank':rank,'D':str(D),'metrics':{k:str(v) for k,v in met.items()}}; print(label,'rank',rank,'D',str(D),'Rphi',str(Rphi)); print('  R2',str(R2)); print('  RJ',str(RJ)); print('  Rfull',str(Rfull)); print('  Ea',str(Ea)); print('  target',str(target)); print('  Cfull',str(Cfull)); print('  Z',str(Z)); print('  HminusL',str(Z.ln()))
addprod('n51=n30new_plus_n21',['n21']); addprod('n48=n30new_plus_n18',['n18'])
for k in range(0,11):
 lab=f'periodicB_k{k}_n{30+21*k}'; addprod(lab,['n21']*k)
out['thresholds']={'new30':str(C['Rphi']),'beat_n60_n30sq_threshold':'1.356972161998133291','new30_below_n60_threshold':C['Rphi']<Decimal('1.356972161998133291'),'beat_n45_n30n15_threshold':'1.35880132724','new30_below_n45_threshold':C['Rphi']<Decimal('1.35880132724'),'beat_n54_n30n24_threshold':'1.35349542750','new30_below_n54_threshold':C['Rphi']<Decimal('1.35349542750'),'beat_n57_n30n27_threshold':'1.34216658551','new30_below_n57_threshold':C['Rphi']<Decimal('1.34216658551'),'beat_n42_n30n12_threshold':'1.33470734005','new30_below_n42_threshold':C['Rphi']<Decimal('1.33470734005')}
print('thresholds',out['thresholds'])
json.dump(out,open(W+'/outputs/independent_phase94_candidate_propagation.json','w'),indent=1)
