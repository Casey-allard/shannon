import sys, time, json
import numpy as np
from fractions import Fraction as F
sys.path.insert(0, '.')
from msquad_core import exact_q, strong_product, cycle, complement, path
from scan_pairs import q_num

def build(nm):
    n=len(nm) if isinstance(nm,tuple) else None
    return nm

graphs={}
graphs['C5']=cycle(5); graphs['C7']=cycle(7); graphs['Cbar7']=complement(cycle(7))
graphs['C7^2']=strong_product(cycle(7),cycle(7)); graphs['Cbar7^2']=strong_product(complement(cycle(7)),complement(cycle(7)))
graphs['C7xCbar7']=strong_product(cycle(7),complement(cycle(7)))
graphs['K2']=[[False,True],[True,False]]
def complete(n): return [[i!=j for j in range(n)] for i in range(n)]
graphs['K3']=complete(3); graphs['K4']=complete(4)
qcache={}
t0=time.time()
for nm,A in graphs.items():
    q,x=q_num(A, starts=64, iters=3000, seed=7)
    qcache[nm]=q
    print('q',nm,len(A),'%.10f'%q,'time %.1f'%(time.time()-t0), flush=True)
print('--- pair tests')
pairs=[('C7','C7'),('Cbar7','Cbar7'),('C7','Cbar7'),('C7^2','C7'),('C7^2','Cbar7'),('C7^2','C5'),('C7','C7xCbar7'),('Cbar7','C7xCbar7'),('C7','K2'),('Cbar7','K2'),('C7^2','K2')]
for a,b in pairs:
    qa=qcache.get(a) or q_num(graphs[a],starts=48,iters=2000,seed=3)[0]
    qb=qcache.get(b) or q_num(graphs[b],starts=48,iters=2000,seed=3)[0]
    t=time.time()
    A=strong_product(graphs[a],graphs[b])
    qp,x=q_num(A, starts=16 if len(A)>100 else 48, iters=800 if len(A)>100 else 3000, seed=11)
    gap=qp-qa*qb
    print('PAIR',a,b,'dim',len(A),'qprod %.10f'%qp,'qGqH %.10f'%(qa*qb),'gap %.3e'%gap,'time %.1f'%(time.time()-t), flush=True)
