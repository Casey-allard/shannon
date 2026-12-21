import json,os,collections,hashlib
root=os.getcwd()
w=os.path.join(root,'runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json')
with open(w) as f: d=json.load(f)
with open(w,'rb') as f: sha=hashlib.sha256(f.read()).hexdigest()
pts=[tuple(p) for p in d['points']]
print('sha',sha,'M',d['claimed_M'],len(pts),len(set(pts)))
rows=collections.defaultdict(set)
for p in pts: rows[p[:5]].add(p[5:])
print('distinct halves',len(rows))
print('fiber size hist',collections.Counter(len(v) for v in rows.values()))
sets=collections.Counter(tuple(sorted(v)) for v in rows.values())
print('distinct fiber sets',len(sets))
for s,c in sorted(sets.items(), key=lambda kv:-len(kv[0]))[:20]:
    hs=sorted(h for h,f in rows.items() if tuple(sorted(f))==s)
    print('fiber len',len(s),'count',c,'halves',len(hs),'sample halves',hs[:3],'sample fiber',s[:2])
