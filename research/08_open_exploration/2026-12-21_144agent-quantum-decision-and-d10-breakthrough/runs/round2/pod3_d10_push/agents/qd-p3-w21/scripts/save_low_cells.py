import sys, time, json
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
sys.path.insert(0,str(HERE))
from d10lib import Fibers, build_nb5, N5CELLS, load_witness
from blocker_census import boxcnt5
from exact_low_swap import build_C, WITNESS
def main():
    t0=time.time(); pts,obj=load_witness(WITNESS); nb=build_nb5(); fb=Fibers(pts,nb)
    C=build_C(fb); print("C built",time.time()-t0,flush=True)
    occ=np.zeros((N5CELLS,N5CELLS),dtype=bool)
    # occupied mask sparse via keys
    out={}
    for k in range(1,5):
        idx=np.argwhere(C==k)
        keys=(idx[:,0].astype(np.int32)*N5CELLS+idx[:,1].astype(np.int32))
        if k==1:
            occset=np.zeros(N5CELLS*N5CELLS,dtype=bool) if False else None
            # filter occupied via set
            occ_keys=set(int(x)*N5CELLS+int(y) for x,y in zip(fb.pref,fb.suff))
            keys=np.array([int(v) for v in keys if int(v) not in occ_keys],dtype=np.int32)
        out[f"k{k}"]=keys
        print("k",k,len(keys),"time",time.time()-t0,flush=True)
    np.savez_compressed(OUT/"low_cells_k1_4.npz",**out)
    print("saved",time.time()-t0)
if __name__=='__main__': main()
