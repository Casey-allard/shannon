import itertools, json, time
import sp_common as C
out={}
for d in [3,4,5]:
    W=C.load_words(d); S=set(W); k=len(S)
    def sub(x,dd): return tuple((x[i]-dd[i])%7 for i in range(d))
    shifts=[t for t in itertools.product(range(7),repeat=d) if any(t)]
    for r in ([2,3] if d>3 else [2,3,4,5]):
        thr=(k+r-1)//r
        ov={}
        for p in shifts:
            B={x for x in S if sub(x,p) in S}
            if len(B)>=thr: ov[p]=B
        keys=list(ov); found=0; tried=0; t0=time.time()
        for comb in itertools.combinations(keys, r-1):
            M=set(ov[comb[0]])
            for p in comb[1:]: M &= ov[p]
            if len(M)<thr: continue
            # d_i = -p_i ; U = M union (M+d_i)
            U=set(M)
            for p in comb:
                U |= {tuple((x[i]-p[i])%7 for i in range(d)) for x in M}
            tried+=1
            if U==S: found+=1
        print('d',d,'r',r,'cand',len(keys),'tried',tried,'found',found,'secs',round(time.time()-t0,1), flush=True)
        out[f'd{d}_r{r}']=dict(candidates=len(keys),tried=tried,found=found)
json.dump(out, open(C.SIT+'/r2_decomp_exhaustive_corrected.json','w'), indent=1)
