import itertools, json, time
import sp_common as C
d=3; W=C.load_words(d); S=set(W); k=len(S)
def sub(x,dd): return tuple((x[i]-dd[i])%7 for i in range(d))
def add(x,dd): return tuple((x[i]+dd[i])%7 for i in range(d))
shifts=[t for t in itertools.product(range(7),repeat=d) if any(t)]
out={}
for r in [4,5]:
    thr=(k+r-1)//r
    ov={}
    for dd in shifts:
        B={x for x in S if sub(x,dd) in S}
        if len(B)>=thr: ov[dd]=B
    keys=list(ov); print('r',r,'candidates',len(keys),'thr',thr,flush=True)
    found=0; tried=0; t0=time.time()
    for comb in itertools.combinations(keys, r-1):
        B=set(ov[comb[0]])
        for dd in comb[1:]: B &= ov[dd]
        if len(B)<thr: continue
        tried+=1
        U=set(B)
        for dd in comb: U |= {add(x,dd) for x in B}
        if U==S: found+=1
    print('r',r,'combos tried(after filter)',tried,'found',found,'secs',round(time.time()-t0,1),flush=True)
    out[str(r)]=dict(candidates=len(keys),tried=tried,found=found)
json.dump(out, open(C.SIT+'/r2_decomp33_r45_exhaustive.json','w'), indent=1)
