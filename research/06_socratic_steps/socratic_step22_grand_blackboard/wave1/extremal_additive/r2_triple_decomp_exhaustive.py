import itertools, json, time, collections
import sp_common as C
out={}
for d in [3,4,5]:
    W=C.load_words(d); S=set(W); k=len(S)
    def sub(x,dd): return tuple((x[i]-dd[i])%7 for i in range(d))
    def add(x,dd): return tuple((x[i]+dd[i])%7 for i in range(d))
    shifts=[t for t in itertools.product(range(7),repeat=d) if any(t)]
    ov={}
    for dd in shifts:
        B={x for x in S if sub(x,dd) in S}
        if len(B)>=max(2, (k+2)//3): ov[dd]=B
    print('d',d,'shifts with overlap>=k/3:',len(ov),'of',len(shifts),'max overlap', max(len(ov[x]) for x in ov) if ov else 0)
    found=[]; tried=0; t0=time.time()
    keys=list(ov)
    for i in range(len(keys)):
        d1=keys[i]
        for j in range(i+1,len(keys)):
            d2=keys[j]
            B=ov[d1] & ov[d2]
            if len(B)<max(2,(k+2)//3): continue
            tried+=1
            U=B | {add(x,d1) for x in B} | {add(x,d2) for x in B}
            if U==S: found.append((d1,d2))
    print('d',d,'pairs considered',tried,'triple decompositions found',len(found),'secs',round(time.time()-t0,1),flush=True)
    out[str(d)]=dict(k=k,n_overlap_candidates=len(ov),pairs_tried=tried,n_triple_decomp=len(found),examples=found[:3])
json.dump(out, open(C.SIT+'/r2_triple_decomp_exhaustive.json','w'), indent=1)
