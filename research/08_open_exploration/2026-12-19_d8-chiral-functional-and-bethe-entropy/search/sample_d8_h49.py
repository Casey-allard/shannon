#!/usr/bin/env python3
import random,itertools,json,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'results'
def rref2(rows):
 rows=[list(map(lambda x:x%7,r)) for r in rows]; piv=[]; rr=0
 for c in range(8):
  q=next((i for i in range(rr,2) if rows[i][c]),None)
  if q is None: continue
  rows[rr],rows[q]=rows[q],rows[rr]; inv=pow(rows[rr][c],5,7); rows[rr]=[x*inv%7 for x in rows[rr]]
  for i in range(2):
   if i!=rr and rows[i][c]: f=rows[i][c]; rows[i]=[(rows[i][j]-f*rows[rr][j])%7 for j in range(8)]
  piv.append(c); rr+=1
  if rr==2: break
 return tuple(tuple(r) for r in rows),tuple(piv)
def analyze(rows):
 rr,piv=rref2(rows)
 if len(piv)<2: return None
 # full support: for each coord not all piv rows zero
 if any(rr[0][j]==0 and rr[1][j]==0 for j in range(8)): return None
 # valid check all 48 nonzero H vectors not in B1
 for a in range(7):
  for b in range(7):
   if a==0 and b==0: continue
   h=[(a*rr[0][j]+b*rr[1][j])%7 for j in range(8)]
   if all(x in (0,1,6) for x in h): return None
 # quotient syndrome for B1: eliminate pivot cols by subtracting pivot values*rr rows
 free=[j for j in range(8) if j not in piv]
 synd=set()
 for u in itertools.product((0,1,6),repeat=8):
  a=u[piv[0]]; b=u[piv[1]]
  y=[(u[j]-a*rr[0][j]-b*rr[1][j])%7 for j in range(8)]
  synd.add(tuple(y[j] for j in free))
 return {'rref':[list(r) for r in rr],'piv':list(piv),'free':free,'deg_sp':len(synd)-1,'edges':(len(synd)-1)*117649//2}
if __name__=='__main__':
 rng=random.Random(20261219); seen={}; rowsout=[]
 for trial in range(int(sys.argv[1]) if len(sys.argv)>1 else 500):
  # random full-support rows deliberately
  b=[[rng.randrange(7) for _ in range(8)] for _ in range(2)]
  if any(all(r[j]==0 for j in range(8)) for r in b): continue
  # require not proportional
  rr,piv=rref2(b)
  if len(piv)<2: continue
  if rr in seen: continue
  a=analyze(rr)
  if a is None: continue
  seen[rr]=1; rowsout.append(a)
 print('valid unique sampled',len(rowsout)); rowsout.sort(key=lambda x:x['deg_sp'])
 print('degree min/median/max',rowsout[0]['deg_sp'],rowsout[len(rowsout)//2]['deg_sp'],rowsout[-1]['deg_sp'])
 print('top10',[(r['deg_sp'],r['rref']) for r in rowsout[:10]])
 (OUT/'d8_h49_random_sample.json').write_text(json.dumps({'n_sampled':len(rowsout),'top':rowsout[:30],'all':rowsout},indent=1)+'\n')
