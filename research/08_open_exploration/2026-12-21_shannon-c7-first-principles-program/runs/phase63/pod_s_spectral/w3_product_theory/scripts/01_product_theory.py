#!/usr/bin/env python3
"""Phase 63: n12new D153 .559088 product theory n15/n18/n21 additivity/per-symbol/gains/b* margins."""
import json,math,os
OUT=os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs');os.makedirs(OUT,exist_ok=True)
new={'n':12,'Rphi':0.5590882802896164,'R2':0.3340663669789663,'RJ':0.25179456745262874,'Rfull':-0.1444046802902026,'D':153,'target':2.372549157898806}
H3={'n':3,'Rphi':0.1524906629536501,'R2':0.08125121108865319,'Rfull':0.08125121108865319,'D':3,'target':0.450037047374}
n6={'n':6,'Rphi':0.296847404346,'R2':0.17195478995,'D':11}
n9={'n':9,'Rphi':0.429682791149129,'R2':0.261451487648,'D':41,'Rfull':-0.047144442520558}
def prod(a,b):
 n=a['n']+b['n'];r={'n':n,'Rphi':a['Rphi']+b['Rphi'],'R2':a['R2']+b['R2'],'D':a['D']*b['D']}
 r['per_symbol']=r['Rphi']/n;r['gap']=r['Rphi']-r['R2']
 if 'Rfull' in a and 'Rfull' in b:r['Rfull']=a['Rfull']+b['Rfull']
 if 'RJ' in a and 'RJ' in b:r['RJ']=a['RJ']+b['RJ']
 return r
prods={'n15_new_H3':prod(new,H3),'n18_new_n6min':prod(new,n6),'n21_new_n9bestRphi':prod(new,n9)}
base_per={'n9':n9['Rphi']/9,'n12new':new['Rphi']/12}
old={'n15_old_D141H3':0.7217439711627707,'n18_old_n9phi2':0.8593655822778619,'n18_old_D141K6min':0.8661007125431222,'n21_old_D141n9phi':0.9989360993582488,'n21_old_n9phi2_H3':1.011856245232}
improvements={}
for k,v in prods.items():improvements[k]={'Rphi':v['Rphi'],'per_symbol':v['per_symbol'],'better_than_n9_per_symbol':v['per_symbol']<base_per['n9'],'gap':v['gap']}
# b* margins
beta=[-0.942052341731368,-0.9785199086074096,2.8857124840418833,-1.943660142410515]
# H3 EC known; EC2
C1=.5878471827791363;EC_H=[C1,1,1];EC2_H=[C1*C1,1,1];sumln_H=-(H3['target']+H3['R2'])
mH=beta[0]*3+beta[1]*sumln_H+beta[2]*sum(EC_H)+beta[3]*sum(EC2_H)-H3['target']
m_new=0.45825476804553533;m_n9=0.4168408796
out={'new':new,'factors':{'H3':H3,'n6min':n6,'n9bestRphi':n9},'products':prods,'base_per_symbol':base_per,'improvements':improvements,'old_baselines':old,'delta_vs_old':{k:prods[k]['Rphi']-old[ok] for k,ok in [('n15_new_H3','n15_old_D141H3'),('n18_new_n6min','n18_old_n9phi2'),('n21_new_n9bestRphi','n21_old_D141n9phi')]},'bstar_margins':{'new_n12':m_new,'H3':mH,'n9bestRphi':m_n9,'n15_new_H3':m_new+mH,'n21_new_n9':m_new+m_n9},'additivity_facts':['Rphi,R2,RJ,Rfull,target,Ea additive under tensor product; Cfull multiplicative; gap Rphi-R2 additive; b* linear lower-bound margin additive.','Product conditionals factor and are independent of interleaved other-block prefix; any coordinate order gives same multiset of per-level conditional laws => Rphi,R2,RJ,Rfull order-invariant for products (unlike nonproduct).','Tensor product cannot lower sum of factor Rphi: Rphi(product)=sum exactly; only non-product shears/twists may lower below additive.','Equality Rphi=R2 for product iff all factor conditionals uniform on supports C=1/m a.s.; all factors here strict gaps.']}
with open(os.path.join(OUT,'01_product_theory.json'),'w') as f:json.dump(out,f,indent=2)
print(json.dumps(out['products'],indent=1));print('per',base_per);print('improvements',improvements);print('margins',out['bstar_margins'])
