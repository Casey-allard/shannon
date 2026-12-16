import numpy as np, json, itertools, math
from scipy.optimize import linprog

Q=7
def close(x,y):
    return all((a-b)%Q in (0,1,6) for a,b in zip(x,y))

def bags_for(code, axis, d):
    # code: list of tuples; returns list of 7 sorted lists of tuples after greedy maximal extension + padded to a
    n=d-1
    alpha_prev=[1,3,10,33,108][n]
    bags=[set() for _ in range(7)]
    for w in code:
        c=w[axis]; suf=tuple(x for i,x in enumerate(w) if i!=axis)
        bags[c].add(suf); bags[(c-1)%Q].add(suf)
    # greedy maximal extension in universe order
    universe=list(itertools.product(range(7), repeat=n))
    for bi in range(7):
        b=bags[bi]
        for y in universe:
            if y in b: continue
            if all(not close(y,z) for z in b): b.add(y)
    # verify independence and size<=alpha
    for b in bags:
        L=sorted(b); assert len(L)<=alpha_prev, (len(L),alpha_prev)
        for x,y in itertools.combinations(L,2): assert not close(x,y)
    return [sorted(b) for b in bags], alpha_prev

def legal_masks(Y, alpha):
    # returns list over r=0..6 of boolean (alpha x alpha) legal step masks, with padded dummies
    n=len(Y); res=[]
    for r in range(Q):
        A=Y[r]; B=Y[(r+1)%Q]; la=len(A); lb=len(B)
        sa={x:i for i,x in enumerate(A)}; sb={x:i for i,x in enumerate(B)}
        shared={i:sb[x] for i,x in enumerate(A) if x in sb}
        sharedB=set(shared.values())
        mask=np.zeros((alpha,alpha),dtype=bool)
        for i in range(alpha):
            for j in range(alpha):
                if i<la and j<lb:
                    if i in shared:
                        mask[i,j]=(j==shared[i])
                    elif j in sharedB: continue
                    else: mask[i,j]=close(A[i],B[j])
                elif i<la and j>=lb: mask[i,j]=True
                elif i>=la and j<lb:
                    if j in sharedB: continue
                    mask[i,j]=True
                else: mask[i,j]=True
        res.append(mask)
    return res

def all_loops(masks, alpha):
    # BFS over mappings: state = tuple of images of layer-0 labels after applying f_0..f_r
    states={tuple(range(alpha))}
    for r in range(Q):
        M=masks[r]
        nxt=set()
        # enumerate all legal bijections at step r (as permutations of 0..alpha-1)
        perms=[perm for perm in itertools.permutations(range(alpha)) if all(M[i,perm[i]] for i in range(alpha))]
        for st in states:
            for p in perms:
                nxt.add(tuple(p[st[i]] for i in range(alpha)))
        states=nxt
    return states

def odd_cycles(perm):
    seen=set(); oc=0
    for i in range(len(perm)):
        if i in seen: continue
        ln=0; j=i
        while j not in seen: seen.add(j); j=perm[j]; ln+=1
        oc += ln%2
    return oc

def gamma_exact(loops, alpha):
    # LP over conv(loops): max t s.t. t <= 1/2 + (1/(2a)) sigma^T P sigma for all sigma in {+-1}^a
    loops=list(loops); L=len(loops)
    sigs=list(itertools.product([-1,1], repeat=alpha))
    c=np.zeros(L+1); c[-1]=-1.0  # maximize t
    A_ub=[]; b_ub=[]
    for s in sigs:
        row=np.zeros(L+1); row[-1]=1.0
        for k,P in enumerate(loops):
            val=sum(s[i]*s[P[i]] for i in range(alpha))
            row[k]=-(0.5 + 0.5*val/alpha)
        A_ub.append(row); b_ub.append(0.0)
    A_eq=np.zeros((1,L+1)); A_eq[0,:L]=1.0; b_eq=[1.0]
    bounds=[(0,1)]*L+[(None,None)]
    res=linprog(c,A_ub=np.array(A_ub),b_ub=np.array(b_ub),A_eq=A_eq,b_eq=b_eq,bounds=bounds,method='highs')
    return -res.fun, res.x[:L] if res.success else None

if __name__=='__main__':
    sets=[tuple(int(x) for x in line.split()) for line in open('980_optima.txt')]
    verts=[(a,b) for a in range(7) for b in range(7)]
    codes=[[verts[i] for i in S] for S in sets]
    # test one code
    for ci in [0]:
        for ax in [0,1]:
            bags,a=bags_for(codes[ci],ax,2)
            masks=legal_masks(bags,a)
            loops=all_loops(masks,a)
            g,w=gamma_exact(loops,a)
            print('code',ci,'axis',ax,'bagsizes',[len(b) for b in bags],'nloops',len(loops),'gamma_exact',g,'odd dist',sorted(set(odd_cycles(p) for p in loops)))