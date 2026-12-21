import json, collections, os
root=os.getcwd()
with open(os.path.join(root,'seeds/d10_M134705.json')) as f: d10=json.load(f)
with open(os.path.join(root,'seeds/d5_M367.txt')) as f: d5=[tuple(map(int,l.split())) for l in f if l.strip()]
pts=[tuple(p) for p in d10['points']]
A=set(d5)
half=collections.defaultdict(list)
for p in pts: half[p[:5]].append(p[5:])
fib={h:tuple(sorted(v)) for h,v in half.items()}
cnt=collections.Counter(fib.values())
print('fiber sets: (size, multiplicity, subset of A?)')
for s,k in sorted(cnt.items(), key=lambda kv:(-len(kv[0]),kv[0])):
    print('size',len(s),'count',k,'inA',sum(1 for x in s if x in A),'inP?',s[0])
P=[s for s in cnt if len(s)==363][0]
Pp=[s for s in cnt if len(s)==358][0]
Q1=[s for s in cnt if len(s)==4 and s[0] in A][0]
Q2s=[s for s in cnt if len(s)==4 and s[0] not in A]
R=[s for s in cnt if len(s)==9][0]
print('P size',len(P),'P subset A',set(P)<=A,'A-P',sorted(A-set(P)))
print('Pp size',len(Pp),'Pp subset P',set(Pp)<=set(P),'P-Pp',sorted(set(P)-set(Pp)),'Pp-P',sorted(set(Pp)-set(P)),'Pp subset A',set(Pp)<=A)
print('Q1',Q1,'Q1==A-P?',set(Q1)==A-set(P),'subset A',set(Q1)<=A,'Q1 disjoint P',set(Q1).isdisjoint(P))
print('Q2 sets',len(Q2s),[ (len(s), sum(1 for x in s if x in A)) for s in Q2s])
# unify Q2 (all should be same? count 9 means one set repeated 9)
print('Q2 distinct',len(set(Q2s)),'Q2=',Q2s[0])
print('R=',R,'R subset A',set(R)<=A)
# halves groups
for nm,S in [('P',P),('Pp',Pp),('Q1',Q1),('Q2',Q2s[0]),('R',R)]:
    hs=set(h for h,ff in fib.items() if ff==S)
    print('fiber',nm,'halves count',len(hs),'inA',len(hs&A),'extra',len(hs-A),'extra sample',sorted(hs-A)[:6])
    if len(hs&A)<=10: print('  inA halves',sorted(hs&A))
# halves with P fiber are A minus? which 4 A elements have Pp fiber?
hP=set(h for h,ff in fib.items() if ff==P)
hPp=set(h for h,ff in fib.items() if ff==Pp)
print('A minus hP',sorted(A-hP),'hPp',sorted(hPp),'equal?',hPp==A-hP)
# print all extra half sets names
extra358=set(h for h,ff in fib.items() if ff==Q1)
extra9=set(h for h,ff in fib.items() if ff==Q2s[0])
extra4=set(h for h,ff in fib.items() if ff==R)
print('extra358 size',len(extra358),'extra9',len(extra9),'extra4',len(extra4))
from collections import defaultdict
print('extra358 sample first run',sorted(extra358)[:10])
# examine extra358 relation to Pp/P: maybe = P shifted by vector? try translation search over 7^5
import itertools
def shift(S,v): return set(tuple((x[i]+v[i])%7 for i in range(5)) for x in S)
def findtrans(S,T):
    for v in itertools.product(range(7),repeat=5):
        if shift(S,v)==T: return v
    return None
for Sname,S in [('P',P),('Pp',Pp),('Q1',Q1),('Q2',Q2s[0]),('R',R),('A',A),('extra358',extra358),('extra9',extra9),('extra4',extra4)]:
    for Tname,T in [('extra358',extra358),('extra9',extra9),('extra4',extra4)]:
        if len(S)!=len(T): continue
        v=findtrans(S,T)
        if v is not None: print('TRANSLATION',Sname,Tname,v)
# maybe extra358 = P translated by (0,0,0,0,0) in some coordinates? let's compare to A: are they union of translates of P?
print('extra358 in A?',len(extra358&A),'intersect P',len(extra358&set(P)),'intersect Pp',len(extra358&set(Pp)))
print('extra9 in A?',len(extra9&A),'intersect P',len(extra9&set(P)),'intersect Pp',len(extra9&set(Pp)))
print('extra4 in A?',len(extra4&A))
