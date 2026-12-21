import json, collections, os, itertools
root=os.getcwd()
prior='../2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w07/gadget.json'
with open(prior) as f: g=json.load(f)
with open(os.path.join(root,'seeds/d10_M134705.json')) as f: d10=json.load(f)
with open(os.path.join(root,'seeds/d5_M367.txt')) as f: d5=[tuple(map(int,l.split())) for l in f if l.strip()]
pts=set(tuple(p) for p in d10['points'])
T=lambda L:set(tuple(x) for x in L)
I=T(d5); B=T(g['I'])-T(g['R']); R=T(g['R']); PH=T(g['P_H']); PV=T(g['P_V']); X=T(g['X']); X0=T(g['X0']); XH=T(g['XH']); XV=T(g['XV'])
print('sizes',len(I),len(B),len(R),len(PH),len(PV),len(X),len(X0),len(XH),len(XV))
blocks=[('B',B,'B',B),('R',R,'X0',X0),('PH',PH,'XH',XH),('PV',PV,'XV',XV),('X0',X0,'R',R),('XH',XH,'PV',PV),('XV',XV,'PH',PH)]
U=set()
for a,A,b,C in blocks:
    for x in A:
        for y in C: U.add(x+y)
print('materialized equals seed?',U==pts,len(U),len(pts),len(U-pts),len(pts-U))
# actual fibers from seed
fib=collections.defaultdict(set)
for p in pts: fib[p[:5]].add(p[5:])
groups=collections.defaultdict(set)
# group halves by exact fiber set
sets=collections.defaultdict(list)
for h,f in fib.items(): sets[frozenset(f)].append(h)
for f,hs in sets.items():
    print('half group size',len(hs),'fiber size',len(f))
    for nm,S in [('B',B),('R',R),('PH',PH),('PV',PV),('X0',X0),('XH',XH),('XV',XV),('X',X)]:
        if set(hs)==S: print('  halves =',nm)
        # union relations
    for nm,S in [('B',B),('R',R),('PH',PH),('PV',PV),('X0',X0),('XH',XH),('XV',XV),('X',X)]:
        if f==S: print('  fiber =',nm)
    for nm,S in [('B',B),('R',R),('PH',PH),('PV',PV),('X0',X0),('XH',XH),('XV',XV),('X',X)]:
        for nm2,S2 in [('B',B),('R',R),('PH',PH),('PV',PV),('X0',X0),('XH',XH),('XV',XV)]:
            if f==S|S2: print('  fiber =',nm,'union',nm2)
            if set(hs)==S|S2: print('  halves =',nm,'union',nm2)
# test candidate block pairs and separation
def conf5(a,b): return all(min((a[i]-b[i])%7,(b[i]-a[i])%7)<=1 for i in range(5))
def indep(S):
    L=list(S)
    return all(not conf5(L[i],L[j]) for i in range(len(L)) for j in range(i+1,len(L)))
def crossind(S,T):
    return all(not conf5(a,b) for a in S for b in T)
for nm,S in [('B',B),('R',R),('PH',PH),('PV',PV),('X0',X0),('XH',XH),('XV',XV)]:
    print('indep',nm,indep(S))
print('cross checks')
for i in range(len(blocks)):
    for j in range(i+1,len(blocks)):
        n1,A1,C1=blocks[i]; n2,A2,C2=blocks[j]
        ok1=crossind(A1,A2)
        print(n1,n2,'firstcross',ok1, 'secondcross', False if ok1 else crossind(C1,C2))
