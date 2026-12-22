#!/usr/bin/env python3
"""Independent propagation audit: all 91 multiples of3 24..300 composed from eight verified base new records + old factors n3,15,18,21; exact additive metrics and rank/D metadata."""
import json,sys,itertools
from decimal import Decimal,getcontext
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent));import own_exact_n9_phase87 as ex9
D0=ex9.D0;U=ex9.U;LN1U=ex9.LN1U;dphi=ex9.dphi
getcontext().prec=200
P=Path('outputs');root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program';load=lambda p:json.load(open(P/p));rl=lambda p:json.load(open(root+'/'+p))
mets=['R_phi','R2','RJ','Rfull','Ea','target']
# components eight bases
E=load('own_eight_base_records_exact_phase95.json');base={}
for r in E['records']:
 n=r['n'];ex=r['exact'];base[n]={'exact':{k:ex[k] for k in mets+['Cfull','Z','HminusL']},'rank':r['rank'],'D':r['D_formula'],'pivots':r['pivots'],'kind':'new base n%d A=%d B=%d j=%d'%(n,r['A'],r['B'],r['j'])}
# old factors exact
f89=load('own_factors_additive_phase89.json');f91=load('own_additive_n57_n60_phase91.json')
n21=f89['factors_exact']['n21'];n18=f89['factors_exact']['n18'];n15=f91['n15_exact'];n12=f89['factors_exact']['n12']
# n3 exact tiny
K3=np.array([[1,2,3]],dtype=np.int64);rows=[];wts=[]
for y in itertools.product((-1,0,1),repeat=3):
 yy=np.array(y,dtype=np.int64)
 if np.all((yy@K3.T)%7==0):rows.append(yy);wts.append(int(np.count_nonzero(yy)))
rows=np.array(rows,dtype=np.int8);wts=np.array(wts,dtype=np.int64);weights=[U**int(w) for w in wts];Z3=sum(weights);Ea3=sum(weights[i]*Decimal(int(wts[i])) for i in range(len(rows)))/Z3;target3=Ea3*LN1U;Cfull3=sum((weights[i]/Z3)**2 for i in range(len(rows)))
# tiny exact levels n3
EC3=[D0]*3;EL3=[D0]*3;EP3=[D0]*3
elems=[(tuple(int(x) for x in rows[i]),weights[i],int(wts[i])) for i in range(len(rows))]
def rec(el,depth,den):
 groups={}
 for d,w,wt in el:z=d[depth];groups[z]=groups.get(z,D0)+w
 mass=den/Z3;qs=[v/den for v in groups.values()];C=sum(v*v for v in qs);EC3[depth]+=mass*C;EL3[depth]+=-mass*C.ln();EP3[depth]+=mass*dphi(C)
 if depth==2:return
 for z,v in groups.items():rec([e for e in el if e[0][depth]==z],depth+1,v)
rec(elems,0,Z3);n3={'R_phi':str(sum(EP3)-target3),'R2':str(sum(EL3)-target3),'RJ':str(-sum(x.ln() for x in EC3)-target3),'Rfull':str(-Cfull3.ln()-target3),'Ea':str(Ea3),'target':str(target3),'Cfull':str(Cfull3),'Z':str(Z3),'HminusL':str(Z3.ln())}
def fx(d):
 o={k:d[k] for k in mets+['Cfull','Z']};o['HminusL']=str(Decimal(o['Z']).ln());return o
base[3]={'exact':n3,'rank':1,'D':'3','kind':'old n3 L3'};base[15]={'exact':fx(n15),'rank':5,'D':'563','kind':'old n15 D563'};base[18]={'exact':fx(n18),'rank':6,'D':'2069','kind':'old n18 D2069'};base[21]={'exact':fx(n21),'rank':7,'D':'7721','kind':'old n21 D7721'}
print('Bases:',[(n,base[n]['rank'],base[n]['D'],base[n]['exact']['R_phi'][:50]) for n in sorted(base)],flush=True)
w2=rl('runs/phase95/pod_e_entropy/members/c7-e-w2/submission.json');w5=rl('runs/phase95/pod_e_entropy/members/c7-e-w5/submission.json');rows=w2['propagation']['rows'];k5=w5['propagation']['key_new_records'];print('rows',len(rows),'w5 key records',len(k5),flush=True)
out={'bases':base,'n3_exact':n3,'propagation':[],'checks':{'n_rows':len(rows),'all_multiples3_24_300':len(rows)==91,'max_w5_diff':None,'min_delta_float':None,'all_strict_lower':True}}
maxdiff=Decimal(0);mind=1e9
for row in rows:
 n=row['n'];comp=row['composition'];assert sum(L*c for L,c in comp)==n
 ex={k:str(sum(Decimal(base[L]['exact'][k])*c for L,c in comp)) for k in mets};C=Decimal(1);Z=Decimal(1);rk=0;D=1
 for L,c in comp:
  C*=Decimal(base[L]['exact']['Cfull'])**c;Z*=Decimal(base[L]['exact']['Z'])**c;rk+=base[L]['rank']*c;D*=int(base[L]['D'])**c
 ex['Cfull']=str(C);ex['Z']=str(Z);ex['HminusL']=str(Z.ln())
 # checks
 w2float=float(row['new']);newf=float(Decimal(ex['R_phi']));oldf=float(row['old']);delta=oldf-newf
 diffw2=abs(newf-w2float);w5diff=None
 if str(n) in k5:
  w5val=Decimal(k5[str(n)]['new_R_phi']);w5diff=abs(Decimal(ex['R_phi'])-w5val);maxdiff=max(maxdiff,w5diff)
 if delta<=0:out['checks']['all_strict_lower']=False
 mind=min(mind,delta)
 rec={'n':n,'composition':comp,'rank':rk,'D':str(D),'exact':ex,'w2_new':row['new'],'old_float':row['old'],'delta_float':delta,'abs_diff_own_vs_w2_float':diffw2,'abs_diff_own_vs_w5_exact':str(w5diff) if w5diff is not None else None}
 out['propagation'].append(rec)
out['checks']['max_w5_diff']=str(maxdiff);out['checks']['min_delta_float']=mind;out['checks']['all_w5_key_rows_checked']=all(str(r['n']) in k5 for r in rows)
json.dump(out,open(P/'own_expanded_eight_and_propagation_phase95.json','w'),indent=1);print('CHECKS',out['checks'],flush=True)
for r in out['propagation'][:8]+out['propagation'][8:12]+out['propagation'][-4:]:print(r['n'],r['composition'],'rank',r['rank'],'D',r['D'][:45],'Rphi',r['exact']['R_phi'][:95],'delta',r['delta_float'],'w5diff',r['abs_diff_own_vs_w5_exact'],flush=True)
