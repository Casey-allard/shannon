#!/usr/bin/env python3
r"""Extract the implied Fano-Galois and 3-AP triple counts from the saved A41-1 moment vectors.

The Lasserre-2 moment vector y is indexed by B_4\ltimes Z_7^4 orbits of independent sets
of size <= 4.  For an ordered pair (x,y), z is determined by one linear relation.  If
the resulting set {x,y,z} is independent its moment is looked up through the saved
VID_rep pair-state table.  The sum is the implied ordered triple count.
"""
import gzip,json,pickle
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
CAMP=HERE.parent
ROOT=CAMP.parents[2]
A41=ROOT/'research/08_open_exploration/2026-12-19_a41-1-c7pow4-unconditional'
D=4; N=7**D; POWS=7**np.arange(D-1,-1,-1,dtype=np.int64)

def enc(a): return a.astype(np.int64)@POWS

def load_maps():
    meta=np.load(A41/'verifier_metadata.npz')
    coords=np.array(np.unravel_index(np.arange(N),(7,)*D),dtype=np.int32).T
    neg=((-coords)%7)@POWS
    two=(2*coords)%7
    is_ne_2h=np.any(np.minimum(two,7-two)>=2,axis=1)
    seen={0}; H=[]; idx_to_st=np.full(N,-1,dtype=np.int32); idx_to_st[0]=0
    for i in range(1,N):
        if i in seen: continue
        seen.add(i); seen.add(int(neg[i]))
        if is_ne_2h[i]: H.append(i)
    for p,h in enumerate(H): idx_to_st[h]=1+p; idx_to_st[neg[h]]=1+p
    assert len(H)==int(meta['n_st'])-1
    ti=meta['triu_i']; tj=meta['triu_j']; m=(ti==0)
    rep0=np.full(int(meta['n_st']),-1,dtype=np.int32); rep0[tj[m]]=meta['triu_to_rep'][m]
    repg=np.full(int(meta['n_st']),-1,dtype=np.int32); repg[tj[m]]=meta['triu_to_g'][m]
    assert np.all(rep0>=0) and np.all(repg>=0)
    return meta,coords,idx_to_st,rep0,repg

def implied_counts(y,meta,coords,idx_to_st,rep0,repg):
    nv=int(meta['n_vars']); yp=np.r_[y,0.0].astype(np.float64); VID=meta['VID_rep_pad']
    M=N*float(y[0]); CF=CA=M; assert N==len(coords)
    # all x==y are fixed points of both relations and contribute y_singleton, N times.
    for x in coords:
        mask=(coords!=x).any(axis=1); Y=coords[mask]
        zF=(-(x+2*Y)*2)%7; zA=((x+Y)*4)%7 # Fano: -(x+2y)/4 ; 3-AP: (x+y)/2
        for rel,zv in (('F',zF),('A',zA)):
            u=(Y-x)%7; v=(zv-x)%7             # translate x to origin: triple {0,u,v}
            h=((u-v)*4)%7; c=((u+v)*4)%7    # other pair is c +- h
            st=idx_to_st[enc(h)]
            ok=st>=0
            orb=np.full(len(Y),-1,dtype=np.int32)
            if np.any(ok):
                cidx=enc(c[ok]); gi=repg[st[ok]]
                orb[ok]=VID[rep0[st[ok]],meta['geff_ginv_v'][gi,cidx]]
            good=orb>=0 # sentinel invalid entries -> 0 moment
            tot=float(yp[orb[good]].sum()) if np.any(good) else 0.0
            if rel=='F': CF+=tot
            else: CA+=tot
    base=M**3/N
    return {'M':M,'baseline_M3_over_7d':base,'Fano_count':CF,'Fano_ratio':CF/base,'AP_count':CA,'AP_ratio':CA/base}

def read_champion(d,fn):
    p=ROOT/f'research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/{fn}'
    pts=np.array([list(map(int,l.split())) for l in p.read_text().splitlines() if l.strip()],dtype=np.int16)
    return pts

def champion_counts(pts):
    d=pts.shape[1]; n=7**d; pows=7**np.arange(d-1,-1,-1,dtype=np.int64)
    C=np.array(np.unravel_index(np.arange(n),(7,)*d),dtype=np.int16).T
    S=np.zeros(n,dtype=bool); S[(pts.astype(np.int64)@pows)]=True
    CF=CA=0
    for x in pts:
        zF=(-(x[None,:]+2*pts)*2)%7; zA=((x[None,:]+pts)*4)%7
        CF+=int(S[zF@pows].sum()); CA+=int(S[zA@pows].sum())
    M=len(pts); base=M**3/n
    return {'d':d,'M':M,'Fano_count':int(CF),'Fano_ratio':float(CF/base),'AP_count':int(CA),'AP_ratio':float(CA/base),'baseline_M3_over_7d':base}

def consistency_sample(y,meta,coords,idx_to_st,rep0,repg,ns=700):
    """Check that the three root choices give the same orbit (invalid sentinels normalized to -1)."""
    rng=np.random.default_rng(42); nv=int(meta['n_vars']); ok=0
    def orbit_root(root,o1,o2):
        u=(o1-root)%7; v=(o2-root)%7; h=((u-v)*4)%7; c=((u+v)*4)%7
        st=int(idx_to_st[enc(h[None,:])[0]])
        if st<0: return -1
        oid=int(meta['VID_rep_pad'][rep0[st],meta['geff_ginv_v'][repg[st],enc(c[None,:])[0]]])
        return -1 if oid<0 or oid>=nv else oid
    for _ in range(ns):
        x=coords[rng.integers(len(coords))]; yv=coords[rng.integers(len(coords))]; z=((x+yv)*4)%7
        if np.array_equal(x,yv) or np.array_equal(z,x) or np.array_equal(z,yv): continue
        os=[orbit_root(a,b,c) for a,b,c in ((x,yv,z),(yv,z,x),(z,x,yv))]
        if len(set(os))!=1: return {'sample_ok':False,'example':[x.tolist(),yv.tolist(),z.tolist()],'orbs':os}
        ok+=1
    return {'sample_ok':True,'checked':ok}

def main():
    meta,coords,idx_to_st,rep0,repg=load_maps(); z=np.load(A41/'a41_1_moment_vectors.npz')
    res={'definition':{'relation_Fano':'x + 2 y + 4 z = 0 mod 7','relation_3AP':'x + y = 2 z mod 7','ordered':'all ordered triples (x,y,z) in S^3; diagonal x=y=z included','baseline':'M^3 / 7^d; M = 7^d y_singleton for the SDP pseudomoment'},
         'a41_1':{},'real_champions':{},'consistency':{}}
    for sg in ('pos','sgn'):
        y=z['y_'+sg]; res['a41_1'][sg]=implied_counts(y,meta,coords,idx_to_st,rep0,repg)
        res['consistency'][sg]=consistency_sample(y,meta,coords,idx_to_st,rep0,repg)
    seeds={4:('seed_d4_108.txt',108),5:('seed_d5_367.txt',367),6:('seed_d6_1109.txt',1109),7:('seed_d7_3686.txt',3686)}
    for d,(fn,mm) in seeds.items():
        pts=read_champion(d,fn); assert len(pts)==mm; res['real_champions'][f'd{d}']=champion_counts(pts)
    (HERE/'3body_bispectra.json').write_text(json.dumps(res,indent=1)+'\n')
    print(json.dumps(res['a41_1'],indent=1)); print({d:(x['AP_ratio'],x['Fano_ratio']) for d,x in res['real_champions'].items()})

if __name__=='__main__': main()
