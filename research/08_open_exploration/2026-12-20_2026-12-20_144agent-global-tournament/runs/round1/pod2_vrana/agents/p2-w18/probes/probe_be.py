import numpy as np, time, json
from probe_hom import cycle, comp, path, petersen, empty

def min_fill_order(n, edges):
    adj=[set() for _ in range(n)]
    for u,v in edges:
        adj[u].add(v); adj[v].add(u)
    remaining=set(range(n)); order=[]
    while remaining:
        best=None; best_score=None
        for v in remaining:
            nb=adj[v]&remaining
            # fill count among neighbors not adjacent
            fill=0
            nl=list(nb)
            for i in range(len(nl)):
                for j in range(i+1,len(nl)):
                    if nl[j] not in adj[nl[i]]: fill+=1
            score=(fill,len(nb))
            if best_score is None or score<best_score:
                best_score=score; best=v
        nb=adj[best]&remaining
        nl=list(nb)
        for i in range(len(nl)):
            for j in range(i+1,len(nl)):
                adj[nl[i]].add(nl[j]); adj[nl[j]].add(nl[i])
        remaining.remove(best); order.append(best)
    return order

def hom_count_be(A,B):
    n=A.shape[0]; m=B.shape[0]
    edges=[(i,j) for i in range(n) for j in range(i+1,n) if A[i,j]]
    order=min_fill_order(n,edges)
    order_pos={v:i for i,v in enumerate(order)}
    factors=[]
    for (u,v) in edges:
        if order_pos[u] < order_pos[v]:
            factors.append(((u,v), B.astype(np.int64).copy()))
        else:
            factors.append(((v,u), B.astype(np.int64).T.copy()))
    for v in order:
        rel=[f for f in factors if v in f[0]]
        others=[f for f in factors if v not in f[0]]
        if not rel:
            # isolated var -> multiply count by m
            overall=None
            # accumulate into others by multiplying by m: handle at end
            factors=[(sc,(tab*m).astype(np.int64)) for sc,tab in others]
            # actually if no factors at all
            if not factors:
                # no edges at all
                pass
            continue
        scope=sorted(set().union(*[set(sc) for sc,_ in rel]))
        # ensure v first for sum convenience? build union order with v last
        uscope=[s for s in scope if s!=v]+[v]
        shape=tuple(m for _ in uscope)
        prod=np.ones(shape,dtype=np.int64)
        for sc,tab in rel:
            # reshape tab to uscope order
            axes=[uscope.index(s) for s in sc]
            # tab axes correspond to sc order; need transpose to axes sorted? construct via einsum-like
            # expand dims
            t=tab
            shape_t=[m if s in sc else 1 for s in uscope]
            # reorder tab dimensions to match uscope order (non-singleton)
            perm=[sc.index(s) for s in uscope if s in sc]
            t=np.transpose(t,perm).reshape(shape_t)
            prod*=t
        summed=prod.sum(axis=len(uscope)-1,dtype=np.int64)
        newscope=tuple(uscope[:-1])
        others.append((newscope,summed))
        factors=others
    # multiply remaining factors
    if not factors:
        return int(m**n)
    scope=sorted(set().union(*[set(sc) for sc,_ in factors]))
    shape=tuple(m for _ in scope)
    prod=np.ones(shape,dtype=np.int64)
    for sc,tab in factors:
        shape_t=[m if s in sc else 1 for s in scope]
        perm=[sc.index(s) for s in scope if s in sc]
        prod*=np.transpose(tab,perm).reshape(shape_t)
    return int(prod.sum(dtype=np.int64))

if __name__=='__main__':
    C5=cycle(5); C7=cycle(7); C9=cycle(9); Pet=petersen()
    K2=np.array([[False,True],[True,False]])
    base={'K2':K2,'P6':path(6),'C5':C5,'C7':C7,'Cbar7':comp(C7),'C9':C9,'Pet':Pet,
          'Kbar2':comp(K2),'Pbar6':comp(path(6)),'C9bar':comp(C9),'Petbar':comp(Pet)}
    names=list(base)
    t0=time.time()
    mat={}
    for a in names:
        for b in names:
            c=hom_count_be(base[a],base[b]); mat[a+'->'+b]=c
    print('time',time.time()-t0)
    # compare to probe_hom2_out
    prev=json.load(open('probe_hom2_out.json'))
    bad=[]
    for k,v in prev.items():
        if v is not None and k in mat and mat[k]!=v: bad.append((k,v,mat[k]))
    print('mismatches',bad)
    for k in ['C9->C9bar','C9->Petbar','Pet->C9bar','C7->C5','C7->Cbar7','C5->Pet','C9->C7','Pbar6->Cbar7','Cbar7->C9bar']:
        print(k,mat[k])
    json.dump(mat,open('hom_mat_be.json','w'),indent=1,sort_keys=True)
