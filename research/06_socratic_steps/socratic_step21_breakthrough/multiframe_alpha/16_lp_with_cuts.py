#!/usr/bin/env python3
"""Clique LP + valid alpha-367 cuts (prefix U_lowe, G710/G3frame/Gbridge900/part3 intersections with U6)."""
import numpy as np, itertools, time, json, glob
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, vstack
R='/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/multiframe_alpha'
T='/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m'
S18='/home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic'
P=np.loadtxt(T+'/frames/U_lowe_K6.txt',dtype=np.int64); n=len(P); code={tuple(r):i for i,r in enumerate(P.tolist())}
offs=list(itertools.product([0,1],repeat=5)); cl=set()
for base in itertools.product(range(7),repeat=5):
    mem=[]
    for o in offs:
        q=tuple((base[j]+o[j])%7 for j in range(5))
        if q in code: mem.append(code[q])
    if len(mem)>=2: cl.add(tuple(sorted(mem)))
cl=list(cl)
rows=[]; cols=[]
for j,c in enumerate(cl): rows+=[j]*len(c); cols+=list(c)
Ac=csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(len(cl),n))
def idxof(fn):
    Q=np.loadtxt(fn,dtype=int); return [code[tuple(r)] for r in Q.tolist() if tuple(r) in code]
cuts={}; cuts['U2']=idxof(T+'/frames/U_lowe_K2.txt'); cuts['U3']=idxof(T+'/frames/U_lowe_K3.txt'); cuts['U4']=idxof(T+'/frames/U_lowe_K4.txt'); cuts['U5']=idxof(T+'/frames/U_lowe_K5.txt')
for nm,p in [('g710',S18+'/g710_verts.txt'),('g3frame',S18+'/g3frame_verts.txt'),('gbridge900',S18+'/gbridge900_verts.txt')]:
    cuts[nm]=idxof(p)
for k in range(4): cuts[f'part3_{k}']=idxof(T+f'/m1/part3_union_{k}.txt')
print({k:len(v) for k,v in cuts.items()})
# verify alphas of these sets known 367 from json
for f in ['alpha_g710.json','alpha_g3frame.json','alpha_gbridge900.json']+[f'alpha_part3_union_{k}.json' for k in range(4)]:
    d=json.load(open(T+'/m1/'+f)); print(f, d.get('status'), d.get('alpha_lb'), d.get('alpha_ub'))
def solve(cutnames):
    A=list([Ac]); b=list(np.ones(len(cl)))
    for k in cutnames:
        row=np.zeros(n); row[cuts[k]]=1; A.append(csr_matrix(row[None,:])); b.append(367.0)
    A=vstack(A); b=np.array(b)
    res=linprog(-np.ones(n), A_ub=A, b_ub=b, bounds=(0,None), method='highs')
    return res
for cn in [[], ['U2','U3','U4','U5'], list(cuts.keys())]:
    t0=time.time(); res=solve(cn); print(len(cn),'cuts LP', -res.fun if res.status==0 else res.status, '%.1fs'%(time.time()-t0), flush=True)
    if cn==list(cuts.keys()): np.save(R+'/results/cliquelp_K6_withcuts_x.npy', res.x)