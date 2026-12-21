#!/usr/bin/env python3
"""k=2: random 2-dim subspaces H <= F7^5, quotient G=F7^3, greedy MIS.
Independent randomized/GL-based cross-check; flags any |I|>=8 -> M=392 witness."""
import numpy as np, json, time, sys
from d5q import rref2, quotient_map, quotient_F
from d5qfast import shift_tables_fast, greedy_mis_fast
from k2lib import valid_H2

def main():
    n_valid_target=int(sys.argv[1]) if len(sys.argv)>1 else 6000
    seed=int(sys.argv[2]) if len(sys.argv)>2 else 20261221
    ntrials=int(sys.argv[3]) if len(sys.argv)>3 else 8
    rng=np.random.default_rng(seed)
    seen=set(); n_valid=0
    best=(-1,None); histF={}; histI={}
    t0=time.time(); n_tested=0
    while n_valid < n_valid_target:
        U=rng.integers(0,7,size=(2,5)).astype(np.int64)
        M,piv=rref2(U[0],U[1])
        if M is None: continue
        key=(tuple(M[0].tolist()),tuple(M[1].tolist()),tuple(piv))
        if key in seen: continue
        seen.add(key); n_tested+=1
        if not valid_H2(M[0],M[1]): continue
        n_valid+=1
        Pm=quotient_map(M,piv)
        F=quotient_F(Pm)
        histF[len(F)]=histF.get(len(F),0)+1
        sh=shift_tables_fast(3,F)
        I=greedy_mis_fast(sh,343,rng,n_trials=ntrials)
        nI=len(I); histI[nI]=histI.get(nI,0)+1
        if nI>best[0]:
            best=(nI,(M.tolist(),list(map(int,piv)),len(F),[int(x) for x in I]))
            print(f'[{n_valid}] new best |I|={nI} |F|={len(F)} piv={piv} rows={M.tolist()} t={time.time()-t0:.1f}',flush=True)
        if nI>=8:
            json.dump({'kind':'k2_coset','rows':M.tolist(),'pivots':list(map(int,piv)),'F':F,'I':[int(x) for x in I],'size':49*nI,'nF':len(F)},open('HIT_k2.json','w'),indent=1)
            print('HIT k=2 |I|>=8',nI,'M=',49*nI,flush=True)
            break
        if n_valid%500==0:
            print(f'valid={n_valid} tested={n_tested} best|I|={best[0]} histI={dict(sorted(histI.items()))} t={time.time()-t0:.1f}',flush=True)
            json.dump({'n_valid':n_valid,'n_tested':n_tested,'best_I':best[0],'best':best[1],'histF':dict(sorted(histF.items())),'histI':dict(sorted(histI.items())),'seconds':time.time()-t0},open('k2_progress.json','w'),indent=1)
    res={'n_valid_tested':n_valid,'n_unique_seen':n_tested,'best_I':best[0],'best':best[1],'histF':dict(sorted(histF.items())),'histI':dict(sorted(histI.items())),'seconds':time.time()-t0,'seed':seed}
    json.dump(res,open(f'k2_sample_{seed}.json','w'),indent=1)
    print('DONE n_valid',n_valid,'best_I',best[0],'histI',dict(sorted(histI.items())))

if __name__=='__main__': main()
