import json, collections, os
root=os.getcwd()
with open(os.path.join(root,'seeds/d10_M134705.json')) as f: d10=json.load(f)
with open(os.path.join(root,'seeds/d5_M367.txt')) as f: d5=[tuple(map(int,l.split())) for l in f if l.strip()]
pts=[tuple(p) for p in d10['points']]
A=set(d5)
half=collections.defaultdict(list)
for p in pts: half[p[:5]].append(p[5:])
fibers={h:tuple(sorted(v)) for h,v in half.items()}
sets=collections.Counter(fibers.values())
by={}
for s in sets:
    hs=set(h for h,ff in fibers.items() if ff==s)
    by[len(s),('inA' if hs<=A else 'extra'), tuple(sorted(hs))[:2]]= hs
# label named
sP=[s for s in sets if len(s)==363][0]
P=set(sP)
Pp=[s for s in sets if len(s)==358][0]
Pp=set(Pp)
Qs=[set(s) for s in sets if len(s)==4]
R=[set(s) for s in sets if len(s)==9][0]
print('P in A',P<=A,'|P|',len(P))
print('Pp in P',Pp<=P,'|P|',len(P),'|Pp|',len(Pp),'P-Pp',len(P-Pp),'Pp-P',len(Pp-P))
print('Pp in A',Pp<=A, 'Pp == P\\5?', P-Pp)
print('A-P',sorted(A-P))
print('Q1 in A',Qs[0]<=A,'Q1==A-P',Qs[0]==(A-P),'Q2 in A',Qs[1]<=A)
print('Q1, Q2',Qs[0],Qs[1])
print('R',sorted(R))
# which half set has Pp fibers: is it A\(P\Pp)?
hs_p=[h for h,ff in fibers.items() if ff==tuple(sorted(Pp))]
print('halves with Pp fiber count',len(hs_p),'inA',sum(1 for h in hs_p if h in A))
print('halves with P fiber count',sum(1 for h,ff in fibers.items() if ff==tuple(sorted(P))),'inA',sum(1 for h,ff in fibers.items() if ff==tuple(sorted(P)) and h in A))
# group extra halves by fiber set
for idx,s in enumerate([tuple(sorted(P)),tuple(sorted(Pp)),tuple(sorted(Qs[0])),tuple(sorted(Qs[1])),tuple(sorted(R))]):
    hs=[h for h,ff in fibers.items() if ff==s]
    ex=sorted(h for h in hs if h not in A)
    print('fiber set',idx,'len',len(s),'total halves',len(hs),'extra halves',len(ex),'inA halves',len(hs)-len(ex))
    if ex and len(ex)<=12: print('  ex',ex)
    if len(ex)==358: print('  ex head',ex[:5])
# Store as bit patterns to discover translations: maybe extra halves = P shifted by some vector?
def trans(S,v): return set(tuple((a+b)%7 for a,b in zip(x,v)) for x in S)
# look for extra half set = P + v or Q etc
extra358=set(h for h,ff in fibers.items() if ff==tuple(sorted(Qs[0])) and h not in A)
extra9=set(h for h,ff in fibers.items() if ff==tuple(sorted(Qs[1])) and h not in A)
extra4=set(h for h,ff in fibers.items() if ff==tuple(sorted(R)) and h not in A)
Ppminus=P-Pp
print('candidate originals for extra358: sizes',len(extra358),len(extra9),len(extra4))
for name,S in [('P',P),('Pp',Pp),('Q0',Qs[0]),('Q1',Qs[1]),('R',R),('A',A),('P\\Pp',Ppminus)]:
    for T,nameT in [(extra358,'extra358'),(extra9,'extra9'),(extra4,'extra4')]:
        if len(S)!=len(T): continue
        # test translations
        found=None
        for v in __import__('itertools').product(range(7),repeat=5):
            if all(tuple((a+b)%7 for a,b in zip(x,v)) in T for x in S):
                found=v; break
        if found: print('TRANSLATION',name,'->',nameT,'by',found)
# Also membership subsets: is extra358 subset of something? union relationships with P etc
for name,T in [('extra358',extra358),('extra9',extra9),('extra4',extra4)]:
    print(name,'|T|',len(T),'inP',len(T&P),'inPp',len(T&Pp),'inQ0',len(T&Qs[0]),'inQ1',len(T&Qs[1]),'inR',len(T&R),'in A',len(T&A))
print('Ppminus',len(Ppminus),sorted(Ppminus))
print('extra4 equals?',sorted(extra4),'R?',R==extra4)
# check whether all fiber sets are f-images of P? maybe each is translate or affine.
