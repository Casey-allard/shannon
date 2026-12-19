#!/usr/bin/env python3
"""Short 1-swap tabu walk in the 64-corner phason universe from the K8 witness."""
import itertools, json, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; ROOT=HERE.parents[3]
sys.path.insert(0,str(ROOT/'research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track2_bragg'))
from run_lb_q1_calib import enumerate_lattice_points, build_phason_candidates
import bragg6_search as bs
PHI=np.array([0.6906357738886119,0.5312917746372371,0.14358339727614278,0.8092107999015096,0.5703667322401602,0.16009387953885745])
W=np.array([7**i for i in range(5,-1,-1)],dtype=np.int64)

def make_bl(U,S,inS):
    offs=np.array(list(itertools.product([-1,0,1],repeat=6))); offs=np.delete(offs,np.all(offs==0,axis=1),axis=0)
    counts=np.zeros(len(U),np.int16); which=np.full(len(U),-1,np.int64)
    for i0 in range(0,len(U),500):
        u=U[i0:i0+500]; bl=inS[((u[:,None,:]+offs[None,:,:])%7).reshape(-1,6)@W].reshape(len(u),728)
        c=bl.sum(1); counts[i0:i0+len(u)]=c
        ii=np.where(c==1)[0]
        for k in ii:
            j=int(np.argmax(bl[k])); which[i0+k]=int(((u[k]+offs[j])%7)@W)
    return counts,which

def main():
    B=bs.toeplitz_b6(); det,ptsi,pts=enumerate_lattice_points(B)
    sc,verts=build_phason_candidates(pts,K=64,mode='closest_box',phi=PHI); U=np.array(verts,np.int16)
    S=np.load(HERE/'witness_toeplitz_bestphase_K8.npy').astype(np.int16)
    rng=np.random.default_rng(20261223); best=len(S); bestS=S.copy(); rec={'start':best,'steps':0,'improved':False}
    inS=np.zeros(117649,bool); inS[S@W]=True
    for step in range(200):
        counts,which=make_bl(U,S,inS)
        outside=~inS[U@W]
        c0=np.where(outside&(counts==0))[0]
        if len(c0):
            add=U[c0[:min(len(c0),1)]]; S=np.vstack([S,add]); inS[add@W]=True
            if len(S)>best: best=len(S); bestS=S.copy(); rec['improved']=True; print('add',best,step,flush=True)
            continue
        c1=np.where(outside&(counts==1))[0]
        if len(c1)==0: print('no count1 at',step,flush=True); break
        i=int(rng.choice(c1)); v=int(which[i]); u=U[i]
        # swap: remove v (one S row) add u
        loc=np.where((S@W)==v)[0]
        if len(loc)==0: continue
        S[loc[0]]=u; inS[v]=False; inS[u@W]=True
        rec['steps']=step+1
        if step%20==0: print('step',step,'size',len(S),'best',best,'c1',len(c1),flush=True)
    rec['best']=best; rec['final']=len(S); rec['improved']=bool(best>1099)
    np.save(HERE/'witness_toeplitz_bestphase_K8_tabu.npy',bestS.astype(np.int8))
    (HERE/'bragg6_tabu_results.json').write_text(json.dumps(rec,indent=1)+'\n')
    print('BEST',best,flush=True)

if __name__=='__main__': main()
