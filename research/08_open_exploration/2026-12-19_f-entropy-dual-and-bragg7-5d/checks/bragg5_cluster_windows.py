#!/usr/bin/env python3
"""5D seed_d5_367 radius-2 cluster windows: freeze S\\B_2(c), exact CP-SAT on allowed set."""
import itertools,json
from pathlib import Path
import numpy as np
from bragg5_window_search import solve_mis, bitset_adj_matrix, SEED
HERE=Path(__file__).resolve().parent
OUT=HERE/'bragg5_cluster_windows_results.json'

def main():
    S=np.loadtxt(SEED,dtype=np.int16); allpts=np.array(list(itertools.product(range(7),repeat=5)),dtype=np.int16)
    D=np.minimum((S[:,None,:]-S[None,:,:])%7,(S[None,:,:]-S[:,None,:])%7).max(2)
    rng=np.random.default_rng(20261225); centers=[int(x) for x in rng.choice(len(S),12,replace=False)]
    out={'centers':centers,'windows':[]}; best=365
    for c in centers:
        cl=np.where(D[c]<=2)[0]; F=np.delete(S,cl,axis=0)
        d=np.minimum((allpts[:,None,:]-F[None,:,:])%7,(F[None,:,:]-allpts[:,None,:])%7)
        allowed=(d<=1).all(2).any(1)==False; P=allpts[allowed]; A=bitset_adj_matrix(P)
        val,ch,st=solve_mis(A); total=len(F)+(val or 0)
        rec={'center':c,'cluster':int(len(cl)),'freeze':int(len(F)),'n_allowed':int(len(P)),'total':int(total),'status':st}
        if total>=368:
            np.save(HERE/f'witness_bragg5_cluster_{c}.npy', P[ch].astype(np.int8)); rec['witness_file']=f'witness_bragg5_cluster_{c}.npy'
        out['windows'].append(rec); print(rec,flush=True); best=max(best,total)
    out['best']=best; OUT.write_text(json.dumps(out,indent=1)+'\n'); print('BEST',best,flush=True)
if __name__=='__main__': main()
