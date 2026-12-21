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
print('distinct fiber sets and counts:')
for s,k in sets.items(): print(k,len(s),s[:12], 'in A?', sum(1 for x in s if x in A),'/',len(s))
# label
P=max(sets,key=lambda s:len(s)) # 363
P358=[s for s in sets if len(s)==358][0]
Rs=[s for s in sets if len(s)==9]
Qs=[s for s in sets if len(s)==4]
print('P subset A?', set(P)<=A, 'P size',len(P))
print('P358 size',len(P358),'P-P358',set(P)-set(P358),'P358-P',set(P358)-set(P))
print('A-P',A-set(P),'P-A',set(P)-A)
print('num Q sets',len(Qs))
for q in Qs: print('Q',len(q),'inA',sum(1 for x in q if x in A),'subset P?',set(q)<=set(P),'q=',q)
R=Rs[0]
print('R',len(R),'inA',sum(1 for x in R if x in A),'subset P?',set(R)<=set(P),'R=',R)
for i,q in enumerate(Qs):
    print('R-Q',i,set(R)-set(q),'Q-R',set(q)-set(R))
# group fibers by size and set
for s,k in sets.items():
    hs=sorted(h for h,ff in fibers.items() if ff==s)
    print('\n=== fiber set len',len(s),'count',k,'inA halves',sum(1 for h in hs if h in A),'/',len(hs))
    print('halves in A? sample', [x for x in hs[:5]], 'extra sample',[x for x in hs if x not in A][:5])
    print('halves set size',len(set(hs)),'subset A count',sum(1 for h in hs if h in A))
    print('distinct extra halves',len([h for h in hs if h not in A]))
# identity of first halves that are in A: which A elements?
# list original A elements by fiber size
orig=sorted([(len(fibers[a]),a) for a in A if a in fibers])
print('A elements with fibers sizes', collections.Counter(z[0] for z in orig))
# are extra halves constructed? e.g. A shifted?
extra=set(h for h in fibers if h not in A)
print('extra count',len(extra))
# check if extra related to R or Q by translation
print('extra sample by fiber set')
for s,k in sets.items():
    ex=[h for h,ff in fibers.items() if ff==s and h not in A]
    if ex:
        print('for fiber size',len(s),'extra count',len(ex),'sample',sorted(ex)[:10])
