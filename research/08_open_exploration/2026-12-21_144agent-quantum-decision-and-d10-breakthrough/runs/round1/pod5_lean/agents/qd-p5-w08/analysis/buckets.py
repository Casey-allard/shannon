import json, os, collections, itertools
root=os.getcwd()
prior='../2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w07/gadget.json'
with open(prior) as f: g=json.load(f)
with open(os.path.join(root,'seeds/d5_M367.txt')) as f: d5=[tuple(map(int,l.split())) for l in f if l.strip()]
T=lambda L:[tuple(x) for x in L]
I=T(d5); X0=T(g['X0']); XH=T(g['XH']); XV=T(g['XV']); B=[x for x in I if x not in set(T(g['R']))]; R=T(g['R']); Q=T(g['P_V'])
def near(a,b): return min((a-b)%7,(b-a)%7)<=1
def cyc(a,b):
    m=min((a-b)%7,(b-a)%7); return m
def cand_count_k(S,k):
    groups=collections.defaultdict(list)
    for x in S: groups[x[:k]].append(x)
    keys=sorted(groups)
    total=0; nearpairs=0
    for ii,ka in enumerate(keys):
        # within
        n=len(groups[ka]); total+=n*(n-1)//2
        for kb in keys[ii+1:]:
            if all(near(ka[j],kb[j]) for j in range(k)):
                nearpairs+=1
                total+=len(groups[ka])*len(groups[kb])
    return len(keys),nearpairs,total
for nm,S in [('I',I),('X0',X0),('B',B)]:
    for k in [1,2,3,4]:
        print(nm,'k',k,cand_count_k(S,k))
# cross pair counts for chosen cross checks
def cross_count(S,T,k=0):
    if k==0: return len(S)*len(T)
    groupsA=collections.defaultdict(list); groupsB=collections.defaultdict(list)
    for x in S: groupsA[x[:k]].append(x)
    for y in T: groupsB[y[:k]].append(y)
    total=0
    for ka,A in groupsA.items():
        for kb,C in groupsB.items():
            if all(near(ka[j],kb[j]) for j in range(k)): total+=len(A)*len(C)
    return total
for nm,S,T in [('R-X0',R,X0),('B-Q',B,Q),('B-XV',B,XV),('R-XH',R,XH),('R-XV',R,XV),('Q-XH',Q,XH)]:
    print('cross',nm,len(S)*len(T),'k1',cross_count(S,T,1),'k2',cross_count(S,T,2))
# print sets for Lean generation
print('I len',len(I),'B',len(B),'R',len(R),'Q',len(Q),'X0',len(X0),'XH',len(XH),'XV',len(XV))
print('B len check',len(B),'I=B∪R?',set(B)|set(R)==set(I),'disjoint',set(B).isdisjoint(R))
print('X partition?',set(X0)|set(XH)|set(XV)==set(T(g['X'])), set(X0).isdisjoint(XH),set(X0).isdisjoint(XV),set(XH).isdisjoint(XV))
# print sorted lists as Python literals to a file for generation
