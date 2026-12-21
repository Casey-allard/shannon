import json, collections, os, itertools
root=os.getcwd()
prior='../2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w07/gadget.json'
with open(prior) as f: g=json.load(f)
with open(os.path.join(root,'seeds/d10_M134705.json')) as f: d10=json.load(f)
with open(os.path.join(root,'seeds/d5_M367.txt')) as f: d5=[tuple(map(int,l.split())) for l in f if l.strip()]
pts=set(tuple(p) for p in d10['points'])
T=lambda L:set(tuple(x) for x in L)
I=T(d5); R=T(g['R']); Q=T(g['P_V']); X0=T(g['X0']); XH=T(g['XH']); XV=T(g['XV']); PH=T(g['P_H'])
B=I-R
print('PH==R',PH==R)
blocks=[('B',B,'B',B),('R1X0',R,X0,'R',X0),('R1XH',R,XH,'R',XH),('Q1XV',Q,XV,'Q',XV),('X01R',X0,R,'X0',R),('XH1Q',XH,Q,'XH',Q),('XV1R',XV,R,'XV',R)]
# fix tuple
blocks=[('BxB',B,B),('RxX0',R,X0),('RxXH',R,XH),('QxXV',Q,XV),('X0xR',X0,R),('XHxQ',XH,Q),('XVxR',XV,R)]
U=set()
for nm,A,C in blocks:
    for x in A:
        for y in C: U.add(x+y)
print('union equals seed?',U==pts, len(U))
def conf5(a,b): return all(min((a[i]-b[i])%7,(b[i]-a[i])%7)<=1 for i in range(5))
def indep(S):
    L=sorted(S)
    return all(not conf5(L[i],L[j]) for i in range(len(L)) for j in range(i+1,len(L)))
def crossind(S,T):
    return all(not conf5(a,b) for a in S for b in T)
sets={'B':B,'R':R,'Q':Q,'X0':X0,'XH':XH,'XV':XV}
for nm,S in sets.items(): print('indep',nm,len(S),indep(S))
print('block pair separation:')
for i in range(len(blocks)):
    for j in range(i+1,len(blocks)):
        n1,A1,C1=blocks[i]; n2,A2,C2=blocks[j]
        ok1=crossind(A1,A2); ok2=crossind(C1,C2)
        # find a coordinate k such that all a in A1,b in A2 have cyc diff >1 at k? maybe varying k per pair
        print(f'{n1:7s} {n2:7s} first={ok1} second={ok2} pairs={len(A1)*len(A2)}/{len(C1)*len(C2)}')
# where do conflicts within each set occur? derive bucket sizes for prefix coords
import numpy as np
for nm,S in sets.items():
    L=sorted(S)
    arr=np.array(L)
    for k in range(1,6):
        sizes=collections.Counter(tuple(r[:k]) for r in L)
        # candidate pairs: same/adjacent bucket? Actually count pairs with prefix coordinate differences <=1 all k
        # use for each x number of y with same bucket? Better analyze distribution of first k coords mod something
    print(nm,'first coord histogram',collections.Counter(r[0] for r in L))
# total cross-independence pair checks needed if choosing cheapest separation per block pair
tot=0
for i in range(len(blocks)):
    for j in range(i+1,len(blocks)):
        n1,A1,C1=blocks[i]; n2,A2,C2=blocks[j]
        if crossind(A1,A2): tot+=len(A1)*len(A2)
        else: tot+=len(C1)*len(C2)
print('naive total cross pair checks with cheapest sep',tot)
# pairwise within sets total pairs
print('within pairs',sum(len(S)*(len(S)-1)//2 for S in sets.values()))
# Determine if cross-independence for some block pairs holds via a coordinate-restricted table
for i in range(len(blocks)):
    for j in range(i+1,len(blocks)):
        n1,A1,C1=blocks[i]; n2,A2,C2=blocks[j]
        def sepcoord(S,T):
            # find coords where all pairs differ by >=2
            good=[]
            for k in range(5):
                good.append(all(((a[k]-b[k])%7) in (2,3,4,5) for a in S for b in T))
            return [k for k in range(5) if good[k]]
        s1=sepcoord(A1,A2)
        if s1: print(n1,n2,'separated first by coords',s1)
        else:
            s2=sepcoord(C1,C2)
            # weighted distance coordinate maybe
            print(n1,n2,'NOT global first coord sep; second coords',s2)
