import itertools, json, sys, time
import numpy as np
from fractions import Fraction as F
sys.path.insert(0,'.')
from msquad_core import from_graph6, exact_q, graph6_string, strong_product, cycle, complement, path
from enum_small import unlabeled
from scan_pairs import q_num
from enum6 import unlabeled6

t0=time.time()
g6=[]
data=json.load(open('small_graphs6_q.json'))
for o in data:
    A=from_graph6(6, int(graph6_string(A) if False else 0)) if False else None
# rebuild A from graph6 via bit parsing helper
def parse_graph6(s):
    n=len(s); A=[[False]*n for _ in range(n)]; k=0
    for i in range(n):
        for j in range(i+1,n):
            if s[k]=='1': A[i][j]=A[j][i]=True
            k+=1
    return A
for o in data:
    g6.append({'name':'n6_'+o['graph6'],'A':parse_graph6(o['graph6']),'n':6,'q':F(o['q'])})
small=[]
for n in range(1,6):
    for A in unlabeled(n):
        q,_,_=exact_q(A)
        small.append({'name':f'n{n}_{graph6_string(A)}','A':A,'n':n,'q':q})
print('loaded g6',len(g6),'small',len(small),'time %.1f'%(time.time()-t0), flush=True)
hits=[]; near=[]
t=time.time()
cnt=0
for G in g6:
    for H in small:
        cnt+=1
        A=strong_product(G['A'],H['A'])
        qest,x=q_num(A,starts=16,iters=500,seed=1000+cnt)
        qGH=float(G['q']*H['q']); gap=qest-qGH
        if gap<-1e-7:
            hits.append((G['name'],H['name'],G['n'],H['n'],float(G['q']),float(H['q']),qGH,qest,gap,x.tolist()))
            print('HIT',hits[-1][:9],flush=True)
        elif gap<2e-4:
            near.append((gap,G['name'],H['name'],qGH,qest))
    if cnt%500==0:
        print('scanned',cnt,'hits',len(hits),'near',len(near),'time %.1f'%(time.time()-t),flush=True)
print('DONE n6 x n<=5 hits',len(hits),'near',len(near),'time %.1f'%(time.time()-t))
pos=sorted(n for n in near if n[0]>1e-9)
print('closest positive:')
for n in pos[:20]: print(n)
with open('scan6_results.json','w') as f: json.dump({'hits':hits,'near':near},f,indent=1,default=str)
