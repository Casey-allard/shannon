"""DP lower bounds for G_p(Gamma) on induced subgraphs of C7 using
(a) alpha, (b) block-identity |S|^p, (c) pinching over any partition into k>=2 parts:
G_p(Gamma) >= k^{p-1} sum_i G_p(Gamma[part_i])."""
import numpy as np, itertools, math, json, os, functools
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); os.makedirs(OUT,exist_ok=True)
TH7=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
# C7 adjacency bitmask
adj=[0]*7
for i in range(7):
    adj[i]=(1<<((i+1)%7))|(1<<((i-1)%7))
def is_independent(S):
    return all(not (adj[i] & (1<<j)) for i in S for j in S if i<j)
def alpha_subset(S):
    # brute force max independent subset
    best=0
    S=list(S)
    for mask in range(1<<len(S)):
        T=[S[i] for i in range(len(S)) if (mask>>i)&1]
        if is_independent(T): best=max(best,len(T))
    return best
def partitions(S):
    # generate all set partitions of S; yield list of parts
    S=list(S)
    def rec(idx, blocks):
        if idx==len(S):
            if len(blocks)>=2: yield [tuple(b) for b in blocks]
            return
        x=S[idx]
        for b in blocks:
            b.append(x)
            yield from rec(idx+1,blocks)
            b.pop()
        blocks.append([x])
        yield from rec(idx+1,blocks)
        blocks.pop()
    yield from rec(0,[])

@functools.lru_cache(maxsize=None)
def alpha_tuple(T): return alpha_subset(T)

def lower_bounds(p):
    # compute for all subsets by increasing size; returns dict mask->L
    L={}
    for size in range(1,8):
        for S in itertools.combinations(range(7),size):
            mask=sum(1<<i for i in S)
            if size==1:
                L[mask]=1.0; continue
            a=alpha_subset(S)
            if is_independent(S):
                L[mask]=float(size)  # G_p(E_size)=size exact
                continue
            # block identity
            best=max(float(size)**p, float(a))
            # K2 exact
            if size==2:
                best=max(best, 2.0**p)
            else:
                # try partitions into parts (use memo bounds for proper subsets)
                for parts in partitions(S):
                    if any(len(part)==size for part in parts): continue
                    k=len(parts)
                    tot=0.0
                    ok=True
                    for part in parts:
                        pmask=sum(1<<i for i in part)
                        tot+=L[pmask]
                    val=k**(p-1)*tot
                    if val>best: best=val
            L[mask]=best
    return L
if __name__=='__main__':
    out={}
    full=(1<<7)-1
    for p in [0.001,0.005,0.01,0.02,0.05,0.08,0.1,0.12,0.15,0.2,0.3,0.5,0.6162986961,0.8,1.0]:
        L=lower_bounds(p)
        val=L[full]
        out[str(p)]={'bound':val,'beats_theta':bool(val>=TH7),'theta':TH7,
                     'compare_7p':7.0**p,'compare_3.25884':3.2588407547461085}
        print('p',p,'DP bound',val,'theta',TH7,'beats?',val>=TH7,flush=True)
    with open(os.path.join(OUT,'gp_pinching_dp.json'),'w') as f: json.dump(out,f,indent=2)
