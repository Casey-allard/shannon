#!/usr/bin/env python3
"""Exact optimal d=2 code moment matrices: rank M1, M2 under several natural measures."""
import numpy as np, itertools, json

q=7; n=2; N=49
coords=list(itertools.product(range(q), repeat=n))
def is_adj(i,j):
    di=(coords[i][0]-coords[j][0])%q; dj=(coords[i][1]-coords[j][1])%q
    return min(di,q-di)<=1 and min(dj,q-dj)<=1 and (i!=j)
adj=np.zeros((N,N),bool)
for i in range(N):
    for j in range(N):
        if i!=j and is_adj(i,j): adj[i,j]=True
states=[()] + [(v,) for v in range(N)] + [(u,v) for u in range(N) for v in range(u+1,N) if not adj[u,v]]
assert len(states)==1030
codes=[tuple(map(int,l.split())) for l in open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt') if l.strip()]
assert len(codes)==980
codes=[[i//7 if False else (i//7, i%7) for i in c] for c in codes]

def indicator_y(C):
    # C: list of 10 vertices (indices 0..48)
    Sset=set(C)
    y=np.zeros(len(states))
    for i,st in enumerate(states):
        if all(v in Sset for v in st): y[i]=1.0
    return y

def y_to_M(y):
    # M2 is (1030 x 1030) with union entries; reconstruct via state index
    idx={s:i for i,s in enumerate(states)}
    M=np.zeros((1030,1030))
    for i,s in enumerate(states):
        for j in range(i,1030):
            u=tuple(sorted(set(s)|set(states[j])))
            if all(v in ( ) for v in () ):
                pass
            # find union index
            M[i,j]=y[idx[u]] if u in idx else 0.0
            M[j,i]=M[i,j]
    return M

# rank via gram representation: G[i,x]=1[state_i subset of C_x] (for measures over explicit atoms)
def gram_rank(atoms, states=states):
    A=np.zeros((len(states),len(atoms)))
    for j,C in enumerate(atoms):
        Sset=set(C)
        for i,st in enumerate(states):
            if all(v in Sset for v in st): A[i,j]=1.0
    sv=np.linalg.svd(A, compute_uv=False)
    r1=np.linalg.matrix_rank(A[:50], tol=1e-8)
    return int((sv>1e-8).sum()), r1, sv

out={}
# (a) point mass indicator for a few codes
for ci in [0,1]:
    C=codes[ci]
    sv,r1,_=gram_rank([C])
    out[f'point_{ci}']=dict(rank_M2=int(sv), rank_M1=int(r1))
print('point mass ranks', out)

# (b) translation orbit of one code (49 translates, unique)
C=codes[0]
transl=[]
for t in coords:
    tr=sorted(set(((x[0]+t[0])%7,(x[1]+t[1])%7) for x in C))
    tr=tuple(tr)
    if tr not in transl: transl.append(tr)
print('orbit size', len(transl))
# represent each translate as vertex indices
idx_of={c:i for i,c in enumerate(coords)}
atoms=[[idx_of[x] for x in tr] for tr in transl]
sv,r1,_=gram_rank(atoms)
out['translation_orbit']=dict(rank_M2=int(sv), rank_M1=int(r1), size=len(atoms))
print('translation orbit:',out['translation_orbit'])

# (c) uniform over all 980 optima
atoms=[[i//7*1 for i in ()] for _ in ()]
atoms=[[ (w[0]*7+w[1]) for w in c] for c in codes]
sv,r1,_=gram_rank(atoms)
out['all980']=dict(rank_M2=int(sv), rank_M1=int(r1), size=len(atoms))
print('all980 ranks', out['all980'])
sv,r1,svals=gram_rank(atoms)
print('top singular values', np.round(svals[:20],4), 'tail', np.round(svals[-5:],6))

# (d) full Aut-orbit? skip for now.
json.dump(out, open('/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase1/rigidity-bound/exact_code_moments.json','w'), indent=1)
print('saved')
