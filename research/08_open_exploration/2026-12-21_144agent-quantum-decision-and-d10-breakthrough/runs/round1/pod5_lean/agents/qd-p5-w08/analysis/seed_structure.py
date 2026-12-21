import json, collections, hashlib, os
root=os.getcwd()
d10=json.load(open(os.path.join(root,'seeds/d10_M134705.json')))
pts=[tuple(p) for p in d10['points']]
print('claimed',d10['claimed_M'],'len',len(pts),'unique',len(set(pts)),'d',d10['d'])
d5=[tuple(map(int,l.split())) for l in open(os.path.join(root,'seeds/d5_M367.txt')) if l.strip()]
print('d5',len(d5),len(set(d5)))
# hash
print('sha256 seed',hashlib.sha256(open(os.path.join(root,'seeds/d10_M134705.json'),'rb').read()).hexdigest())
# first half fibers
half=collections.Counter(p[:5] for p in pts)
print('distinct halves',len(half))
sizes=collections.Counter(half.values())
print('fiber size histogram',sizes)
# order runs by point order
runs=[]
for h in [p[:5] for p in pts]:
    if runs and runs[-1][0]==h: runs[-1][1]+=1
    else: runs.append([h,1])
print('runs count',len(runs))
print('first 30 run sizes',[r[1] for r in runs[:30]])
print('run size histogram',collections.Counter(r[1] for r in runs))
# second half sets by fiber type
by_size=collections.defaultdict(list)
for h,c in half.items():
    pts_h=[p[5:] for p in pts if p[:5]==h]
    by_size[c].append((h,tuple(sorted(pts_h))))
for c, arr in by_size.items():
    print('=== fibers of size',c,'count',len(arr))
    secsets=collections.Counter(x[1] for x in arr)
    print(' distinct second halves sets',len(secsets))
    for s,k in secsets.most_common(10):
        print('  count',k,'len',len(s),'head',s[:4])
    # first halves in these fibers: are they in d5 set?
    hs=[x[0] for x in arr]
    d5set=set(d5)
    print(' first halves in d5:',sum(1 for x in hs if x in d5set),'/',len(hs))
    extra=[x for x in hs if x not in d5set]
    print(' extra halves:',extra[:20])
