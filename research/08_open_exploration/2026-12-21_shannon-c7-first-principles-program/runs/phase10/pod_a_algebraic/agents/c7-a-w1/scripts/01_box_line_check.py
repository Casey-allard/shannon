import itertools, json, math
B={0,1,2,5,6}
def norm_vec(v): return tuple((x%7) for x in v)
def scalar(k,v): return tuple((k*x)%7 for x in v)
# n=2 projective lines
lines2=[]
seen=set()
for v in itertools.product(range(7),repeat=2):
    if v==(0,0): continue
    nv=norm_vec(v)
    # normalize first nonzero to1
    first=next(x for x in nv if x!=0)
    inv=pow(first,5,7)
    key=tuple((x*inv)%7 for x in nv)
    if key in seen: continue
    seen.add(key)
    pts=[scalar(k,key) for k in range(1,7)]
    bad=[p for p in pts if all(x in B for x in p)]
    lines2.append({'dir':key,'bad_in_B2':bad,'avoids_B2':len(bad)==0})
print('n2 lines',len(lines2),'avoiding',sum(l['avoids_B2'] for l in lines2))
print([l for l in lines2 if l['avoids_B2']][:5])
# n=3 lines
seen=set(); lines3=[]; avoid=0
for v in itertools.product(range(7),repeat=3):
    if v==(0,0,0): continue
    first=next(x for x in v if x!=0); inv=pow(first,5,7)
    key=tuple((x*inv)%7 for x in v)
    if key in seen: continue
    seen.add(key)
    pts=[scalar(k,key) for k in range(1,7)]
    bad=[p for p in pts if all(x in B for x in p)]
    if not bad: avoid+=1
    if not bad and len(lines3)<5: lines3.append(key)
print('n3 lines',len(seen),'avoiding',avoid,'examples',lines3)
