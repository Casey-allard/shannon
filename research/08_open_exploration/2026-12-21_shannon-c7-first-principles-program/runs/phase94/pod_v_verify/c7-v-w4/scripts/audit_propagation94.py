import json,os
from decimal import Decimal,getcontext
CR=os.path.abspath(os.path.join(os.path.dirname(__file__),'../../../../..')); MY=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); getcontext().prec=100
w2=json.load(open(CR+'/runs/phase94/pod_v_verify/c7-v-w2/outputs/candidate_exact180_coset.json'))['combined']; C={k:Decimal(w2[wk]) for k,wk in [('R_phi','R_phi'),('R2','R2'),('R_J','R_J'),('R_full','R_full'),('Ea','Ea'),('target','target'),('C_full','C_half'),('Z','Z'),('HminusL','HminusL')]}
base=json.load(open(MY+'/outputs/audit_phase94_n30_baseline_clean.json'))['n30_candidate']['exact_sums']; H='2.94034635370452191066314219371390987833471469544154107382444513779084173140105972347518518532551716389929531942223751717563249437237040150551201415540488798539366939080428829813275'; base.setdefault('HminusL',H); base={k:Decimal(base[k]) for k in base}
p87=json.load(open(CR+'/runs/phase87/pod_v_verify/c7-v-w4/outputs/audit_phase87_newbest_n30_clean.json')); d21r=p87['n21_baseline']['Decimal220']; d21={k:Decimal(d21r[k]) for k in ('R_phi','R2','R_J','R_full','Ea','target','C_full','Z')}
fw=json.load(open(CR+'/runs/phase90/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase90_factor_decimals.json')); d18r=fw['n18']['decimal']; d18={k:Decimal(d18r[k]) for k in ('R_phi','R2','R_J','R_full','Ea','target','C_full','Z')}
T=json.load(open(MY+'/outputs/audit_phase94_thresholds_clean.json'))['current_records']; n15=Decimal(T['n15']); n12=Decimal(T['n12']); n27=Decimal('1.23911399087673914426274184135993288820436368936666614206829564647499359169266428902904371873090347634032322146689181108880061221287344795640826222399906062200307579236643454621345')
keys=('R_phi','R2','R_J','R_full','Ea','target','C_full','Z'); delta={k:C[k]-base[k] for k in keys}
def lifted(extra):
 out={}
 for k in ('R_phi','R2','R_J','R_full','Ea','target'): out[k]=str(C[k]+extra[k])
 for k in ('C_full','Z'): out[k]=str(C[k]*extra[k])
 out['HminusL']=str((C['Z']*extra['Z']).ln()); return out
new51=lifted(d21); new51.update({'D':355543*7721,'rank':17,'pivots':[0,2,4,5,9,10,11,12,13,20,30,31,32,33,34,37,41]})
new48=lifted(d18); new48.update({'D':355543*2069,'rank':16,'pivots':[0,2,4,5,9,10,11,12,13,20,30,31,32,33,35,39]})
print('new51', {k:str(new51[k])[:100] for k in new51}); print('new48',{k:str(new48[k])[:100] for k in new48})
fam=[]
for k in range(0,11):
 ent={'k':k,'n':30+21*k,'rank':10+7*k,'D':355543*(7721**k),'pivots':[0,2,4,5,9,10,11,12,13,20]+[30+21*j+x for j in range(k) for x in (0,1,2,3,4,7,11)]}
 for key in ('R_phi','R2','R_J','R_full','Ea','target'): ent[key]=str(C[key]+k*d21[key])
 ent['C_full']=str(C['C_full']*(d21['C_full']**k)); ent['Z']=str(C['Z']*(d21['Z']**k)); ent['HminusL']=str((C['Z']*(d21['Z']**k)).ln()); fam.append(ent)
 if k>=1: print('Bfam',ent['n'],'rank',ent['rank'],'D',ent['D'],'Rphi',ent['R_phi'][:95])
checks={}
for label,val,cur in [('n30_squared',2*C['R_phi'],Decimal(T['n60_n21sq_plus_n18'])),('n30+n15',C['R_phi']+n15,Decimal('2.0462862832898887')),('n30+n24',C['R_phi']+Decimal('1.0993884731217696'),Decimal(T['n54_n21sq_plus_n12'])),('n30+n27',C['R_phi']+n27,Decimal(T['n57_n21sq_plus_n15'])),('n30+n12',C['R_phi']+n12,Decimal(T['n42_n21sq']))]:
 checks[label]={'candidate_sum':str(val),'current_record':str(cur),'beats_current':bool(val<cur),'margin_current_minus_candidate':str(cur-val)}
print('CHECKS',json.dumps(checks,indent=1))
out={'phase':94,'candidate_n30_exact':{k:str(C[k]) for k in C},'baseline_n30_exact':{k:str(base[k]) for k in base},'delta_new_minus_baseline':{k:str(delta[k]) for k in keys},'strict_lower':bool(C['R_phi']<base['R_phi']),'precision_note':'candidate exact strings from PodV w2 independent exact180 coset additive receipt, independently matched by our D rebuild + exact Decimal80 additive prefix through >=77 digits; propagated sums/products Decimal context100. Cfull/Z multiplicative; HminusL=lnZ.','new_n30_record':{'rank':10,'D':355543,'pivots':[0,2,4,5,9,10,11,12,13,20],'R_phi':str(C['R_phi']),'R2':str(C['R2']),'RJ':str(C['R_J']),'Rfull':str(C['R_full']),'Ea':str(C['Ea']),'target':str(C['target']),'Cfull':str(C['C_full']),'Z':str(C['Z']),'HminusL':str(C['HminusL'])},'new_n51_record':new51,'new_n48_record':new48,'periodic_B_new':fam,'threshold_checks':checks,'note':'New n30 D=355543 rank10 hit all282475248 nonzero bad0 via factor theorem; n51/n48/periodic B lower Rphi byDelta; D_n51=355543*7721=2745147503; D_n48=355543*2069=735618467; D_B_k=355543*7721^k; threshold combinations do NOT beat current n60,n45,n54,n57,n42.'}
json.dump(out,open(MY+'/outputs/audit_phase94_propagation_new_records_clean.json','w'),indent=2,default=str); print('DONE')
