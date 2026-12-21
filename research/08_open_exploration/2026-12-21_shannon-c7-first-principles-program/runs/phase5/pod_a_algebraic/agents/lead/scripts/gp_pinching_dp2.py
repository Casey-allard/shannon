"""DP lower bounds for G_p on induced subgraphs of C7 with component additivity:
G_p(G disjoint H)=G_p(G)+G_p(H) exactly; base independent sets/alpha; block identity |S|^p;
partition pinching k^{p-1} sum. Add full C7 floor Theta_lo=3.2588407547461085."""
import numpy as np, itertools, math, json, os, functools
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); os.makedirs(OUT,exist_ok=True)
TH7=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); THLO=3.2588407547461085
adj=[0]*7
for i in range(7): adj[i]=(1<<((i+1)%7))|(1<<((i-1)%7))
def is_indep(S): return all(not (adj[i]>>j)&1 for i in S for j in S if i<j)
def alpha_sub(S):
    S=list(S); best=0
    for mask in range(1<<len(S)):
        T=[S[i] for i in range(len(S)) if (mask>>i)&1]
        if is_indep(T): best=max(best,len(T))
    return best
def components(S):
    S=set(S); seen=set(); comps=[]
    for v in S:
        if v in seen: continue
        stack=[v]; comp=set()
        while stack:
            x=stack.pop()
            if x in comp: continue
            comp.add(x); seen.add(x)
            for j in S:
                if j not in comp and (adj[x]>>j)&1: stack.append(j)
        comps.append(comp)
    return comps
def set_partitions(items):
    items=list(items)
    if not items:
        yield []; return
    first=items[0]
    for rest in set_partitions(items[1:]):
        # first as new block
        yield [[first]]+[b[:] for b in rest]
        for i in range(len(rest)):
            nb=[b[:] for b in rest]; nb[i].append(first)
            yield nb
def compute(p):
    L={}
    for size in range(1,8):
        for S in itertools.combinations(range(7),size):
            mask=sum(1<<i for i in S); Sset=set(S)
            if is_indep(Sset): L[mask]=float(size); continue
            # disconnected: exact additive
            comps=components(Sset)
            if len(comps)>1:
                L[mask]=sum(L[sum(1<<i for i in c)] for c in comps); continue
            best=max(float(size)**p, float(alpha_sub(Sset)))
            if size==2: best=max(best, 2.0**p)
            else:
                # all partitions into >=2 parts (proper subsets)
                for parts in set_partitions(S):
                    if len(parts)>=2:
                        k=len(parts)
                        tot=0.0
                        for part in parts:
                            pm=sum(1<<i for i in part)
                            if pm==mask: tot=None; break
                            tot+=L[pm]
                        if tot is not None:
                            best=max(best, k**(p-1)*tot)
            L[mask]=best
    full=(1<<7)-1
    return max(L[full], THLO) if False else L[full]
if __name__=='__main__':
    out={}
    for p in [0.02,0.05,0.08,0.1,0.12,0.13,0.14,0.15,0.2,0.3,0.5]:
        val=compute(p); out[str(p)]=val
        print('p',p,'DP2 bound',val,'theta',TH7,'beats',val>=TH7,flush=True)
    # bisection for smallest p where bound >= theta
    lo,hi=0.08,0.15
    for _ in range(10):
        mid=(lo+hi)/2
        if compute(mid)>=TH7: hi=mid
        else: lo=mid
        out.setdefault('bisect',[]).append([mid,compute(mid)])
    print('threshold p* ~',hi,'bound',compute(hi))
    out['threshold']=hi
    with open(os.path.join(OUT,'gp_pinching_dp2.json'),'w') as f: json.dump(out,f,indent=2)
