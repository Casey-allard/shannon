import itertools, json, sys, time
from fractions import Fraction as F
sys.path.insert(0, '.')
from msquad_core import from_graph6, exact_q, graph6_string

def canon_deg(n, A):
    deg=[sum(row) for row in A]
    # group by degree
    groups={}
    for i,d in enumerate(deg): groups.setdefault(d,[]).append(i)
    ordered=[]
    for d in sorted(groups): ordered.append(groups[d])
    perms=[list(itertools.permutations(g)) for g in ordered]
    best=None
    for combo in itertools.product(*perms):
        perm=[x for g in combo for x in g]
        bits=0;k=0
        for i in range(n):
            for j in range(i+1,n):
                if A[perm[i]][perm[j]]: bits|=1<<k
                k+=1
        if best is None or bits<best: best=bits
    return best

def unlabeled6():
    seen={}
    m=15
    for bits in range(1<<m):
        A=from_graph6(6,bits)
        c=canon_deg(6,A)
        if c not in seen: seen[c]=A
    return list(seen.values())

if __name__=='__main__':
    t=time.time(); gs=unlabeled6(); print('unlabeled n=6:',len(gs),'enum %.1fs'%(time.time()-t))
    out=[]
    for idx,A in enumerate(gs):
        q,info,sing=exact_q(A)
        out.append({'n':6,'graph6':graph6_string(A),'q':str(q),'q_float':float(q),'support':list(info[0]),'x':[str(v) for v in info[1]],'edges':sum(sum(r) for r in A)//2})
    with open('small_graphs6_q.json','w') as f: json.dump(out,f,indent=1)
    print('done %.1fs'%(time.time()-t))
    vals=sorted(set(o['q'] for o in out),key=lambda s:F(s))
    print('distinct q values',len(vals),[str(v) for v in vals[:25]])
