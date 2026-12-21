import json,collections,os,hashlib
root=os.getcwd()
wpath='runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json'
with open(wpath) as f: d=json.load(f)
with open(wpath,'rb') as f: sha=hashlib.sha256(f.read()).hexdigest()
pts=[tuple(p) for p in d['points']]
rows=collections.defaultdict(set)
for p in pts: rows[p[:5]].add(p[5:])
grp=collections.defaultdict(set)
for h,f in rows.items(): grp[frozenset(f)].add(h)
# sort groups by descending fiber size, descending half count, lex first half
groups=sorted(grp.items(), key=lambda kv:(-len(kv[0]),-len(kv[1]),sorted(kv[1])[0]))
rects=[]
for i,(f,hs) in enumerate(groups):
    rects.append({'H':sorted(hs),'F':sorted(list(f))})
    print(i,'H',len(hs),'F',len(f),'prod',len(hs)*len(f))
assert len(rects)==9 and sum(len(r['H'])*len(r['F']) for r in rects)==134753
U=set()
for r in rects:
    for a in r['H']:
        for b in r['F']: U.add(a+b)
assert U==set(pts)
def near(a,b): return all(min((a[k]-b[k])%7,(b[k]-a[k])%7)<=1 for k in range(5))
def conf(A,B): return sum(1 for a in A for b in B if near(a,b))
# check internal factor packings and pair separations
for i in range(9):
    H=rects[i]['H']; F=rects[i]['F']
    def internal(S):
        return sum(1 for a in range(len(S)) for b in range(a+1,len(S)) if near(tuple(S[a]),tuple(S[b])))
    assert internal(H)==0 and internal(F)==0,(i,internal(H),internal(F))
sep=[]
for i in range(9):
    for j in range(i+1,9):
        Hi,Fi=rects[i]['H'],rects[i]['F']; Hj,Fj=rects[j]['H'],rects[j]['F']
        cH=conf(Hi,Hj); cF=conf(Fi,Fj)
        assert cH==0 or cF==0,(i,j,cH,cF)
        # choose side with smaller product (cost), prefer H on tie
        if cH==0 and cF==0:
            side='H' if len(Hi)*len(Hj)<=len(Fi)*len(Fj) else 'F'
        elif cH==0: side='H'
        else: side='F'
        sep.append({'i':i,'j':j,'side':side,'Hconf':cH,'Fconf':cF,
                    'pairsH':len(Hi)*len(Hj),'pairsF':len(Fi)*len(Fj)})
print('separations:')
for s in sep: print(s)
out={'seed_sha256':sha,'M':len(pts),'rects':rects,'separations':sep}
with open('runs/round2/pod5_lean_round2/agents/qd-p5-w08/analysis/nine_data.json','w') as f: json.dump(out,f)
