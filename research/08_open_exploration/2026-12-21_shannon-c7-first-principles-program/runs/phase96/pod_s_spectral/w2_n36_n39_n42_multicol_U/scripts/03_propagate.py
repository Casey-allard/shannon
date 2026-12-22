#!/usr/bin/env python3
import json
from decimal import Decimal,getcontext
from pathlib import Path
OUT=Path(__file__).resolve().parent.parent/'outputs'
getcontext().prec=80
p=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase94/pod_e_entropy/members/c7-e-w2/outputs/07_propagation.json')
d=json.load(open(p)); f={int(k):Decimal(v) for k,v in d['baseline_factors_80'].items()}; f[30]=Decimal(d['R30_new_80'])
newf={36:Decimal('1.6340958666409497'),39:Decimal('1.7667507189301117'),42:Decimal('1.8934998254351576')}
def dp(factors,N=300):
 best=[None]*(N+1); best[0]=(Decimal(0),[])
 for n in range(1,N+1):
  for L,val in factors.items():
   if L<=n and best[n-L] is not None:
    cand=(best[n-L][0]+val,best[n-L][1]+[L])
    if best[n] is None or cand[0]<best[n][0]: best[n]=cand
 return best
old=dp(f,300); new=dp({**f,**newf},300)
rows=[]
for n in range(1,301):
 if old[n] is None: continue
 if new[n][0] < old[n][0]-Decimal('1e-9'):
  rows.append({'n':n,'old':str(old[n][0]),'new':str(new[n][0]),'delta':str(new[n][0]-old[n][0]),'old_comp':old[n][1],'new_comp':new[n][1]})
out={'new_factor_values':{str(k):str(v) for k,v in newf.items()},'improved_lengths':[r['n'] for r in rows],'count':len(rows),'rows':rows,'note':'additive DP factors baseline primitives {3,6,9,12,15,18,21,30new} plus new n36,n39,n42 primitives; lengths<=300'}
json.dump(out,open(OUT/'03_propagation.json','w'),indent=2); print('improved',len(rows),[r['n'] for r in rows]); print([(r['n'],r['new_comp']) for r in rows[:20]])
