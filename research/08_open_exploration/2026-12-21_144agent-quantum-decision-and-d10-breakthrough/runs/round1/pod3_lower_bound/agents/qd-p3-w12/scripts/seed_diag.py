#!/usr/bin/env python3
"""Diagnostics on the d8 M=12143 seed: blocker histogram, layer counts, per-coordinate
autocorrelation, private-neighbour counts."""
import json, time, numpy as np
from bp_engine import Grid, Q

def main():
    g=Grid(8)
    pts=g.parse_seed('../../../../../seeds/d8_M12143.txt')
    M=len(pts); flat=g.flat_of(pts)
    ind=np.zeros(g.shape,dtype=np.float32); ind.reshape(-1)[flat]=1.0
    t=time.time(); cov=g.box3(ind); print('box3 time',time.time()-t)
    c=np.rint(cov).astype(np.int32).ravel()
    out=np.ones(g.N,dtype=bool); out[flat]=False
    co=c[out]
    hist=np.bincount(co,minlength=int(co.max())+1)
    print('covered cells',int((c>0).sum()),'of',g.N)
    print('blocker histogram outside:',{int(i):int(h) for i,h in enumerate(hist) if h})
    print('sum c outside',int(co.sum()),'M*6560',M*6560,'diff',int(co.sum())-M*6560)
    # layer counts
    for j in range(8):
        lc=np.bincount(pts[:,j],minlength=7)
        print('layer coord',j,lc.tolist())
    # pairwise autocorrelation at small shifts via FFT of indicator
    t=time.time(); F=np.fft.fftn(ind); ac=np.fft.ifftn(F*np.conj(F)).real; ac=np.rint(ac).astype(np.int64)
    print('fft+ac time',time.time()-t)
    print('autocorr at 0',int(ac[0,0,0,0,0,0,0,0]))
    for sh in [(1,0,0,0,0,0,0,0),(0,1,0,0,0,0,0,0),(1,1,0,0,0,0,0,0),(1,1,1,0,0,0,0,0),(0,0,0,1,0,0,0,0),(0,0,0,0,0,0,0,1),(1,1,1,1,1,1,1,1),(2,0,0,0,0,0,0,0)]:
        print('autocorr',sh,int(ac[sh]))
    # blockers of private neighbours: which centres
    priv_centres=np.zeros(g.N,dtype=np.int32)
    # for each outside vertex with c==1 find its blocker? we can get by scanning shifts around it.
    # cheaper: for each seed point, count how many outside vertices have it as unique blocker:
    # do via marking? compute for each seed point number of its N[v] cells with coverage==1 and not seed
    covgrid=np.rint(cov).astype(np.uint8)
    print('private vertices (coverage==1 outside):',int((covgrid.ravel()[out]==1).sum()))
    res={"M":M,"blocker_hist_outside":{str(int(i)):int(h) for i,h in enumerate(hist) if h},
         "coverage_cells":int((cov>0).sum()),"sum_c_outside":int(co.sum()),"M_times_6560":int(M*6560)}
    json.dump(res,open('outputs/seed_diag.json','w'),indent=1)

if __name__=='__main__':
    main()
