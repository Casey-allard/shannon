#!/usr/bin/env python3
"""p101-w1: heuristic max p_+ over W*:
 (a) exhaustive all t supported on <=k pivot-basis coordinates (FFT Radon transform) k=1..kmax
 (b) coordinate-ascent / random restarts on full F7^d."""
import json, sys, time, itertools
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; MEM=HERE.parent; OUT=MEM/'outputs'
pstar=0.526047541800843515323827385989659804076866996857
pair={}
for name in ['n21','n24new','n30new']:
    f=np.load(OUT/f'pairs_{name}.npz'); pair[name]=dict(z=f['z'].astype(np.int64)%7,q=f['q'],d=int(f['d']),N=int(f['N']))
# FFT of g on F7
gvec=np.zeros(7); gvec[1]=1; gvec[6]=1
ghat=np.fft.fft(gvec).real
def digit_idx(a,k):
    # a array (M,) base7 digits
    digs=np.empty((len(a),k),dtype=np.int64); tmp=a.copy()
    for j in range(k-1,-1,-1):
        digs[:,j]=tmp%7; tmp//=7
    return digs
def enumerate_support(name,kmax):
    z=pair[name]['z']; q=pair[name]['q']; d=pair[name]['d']; N=pair[name]['N']; qsum=float(q.sum())
    best=(-1,None); recs=[]
    t0=time.time(); evals=0
    for k in range(1,kmax+1):
        M=7**k
        idx=np.arange(M)
        digs=digit_idx(idx,k)
        # perms for scaling by lam: map a -> (lam*a mod7)
        perm=[]
        for lam in range(7):
            nd=(lam*digs)%7; ni=np.zeros(M,dtype=np.int64)
            for j in range(k): ni=ni*7+nd[:,j]
            perm.append(ni)
        bk=(-1,None)
        for S in itertools.combinations(range(d),k):
            S=list(S)
            # group rows by tuple z[:,S]
            keys=np.zeros(N,dtype=np.int64)
            for jj,c in enumerate(S): keys=keys*7+z[:,c]
            h=np.bincount(keys,weights=q,minlength=M)
            F=np.fft.fftn(h.reshape((7,)*k)).ravel()
            p=np.zeros(M)
            for r in range(1,7):
                p+=ghat[r]*(F[perm[r]] if r!=0 else 0).real
            # note p(a)=(1/7) sum_r ghat[r] F[-r a]; perm[r] should map a->(-r a)
            p/=7.0
            # correct sign: use perm of -r
            p=np.full(M,2.0*qsum/7.0)
            for r in range(1,7):
                rn=(-r)%7
                p+=ghat[r]*F[perm[rn]].real/7.0
            p=np.where(np.arange(M)==0,0.0,p)
            valid=idx!=0
            i=int(np.argmax(np.where(valid,p,-1)))
            if p[i]>bk[0]: bk=(float(p[i]),dict(S=S,a=[int(x) for x in digs[i]],t=None))
            evals+=M-1
        # get full t vector from best a digits on S
        S=bk[1]['S']; a=bk[1]['a']; tv=np.zeros(d,dtype=np.int64); tv[S]=a
        bk=(bk[0],dict(S=S,a=a,t=tv.tolist()))
        print(name,'k',k,'best',bk[0],'S',S,'a',a,'sec',round(time.time()-t0,1),flush=True)
        recs.append(dict(k=k,best=bk[0],S=S,a=a,t=tv.tolist(),evals=evals))
        if bk[0]>best[0]: best=bk
    return best,recs
def hill(name,seed,nrestarts=20):
    z=pair[name]['z']; q=pair[name]['q']; d=pair[name]['d']; N=pair[name]['N']
    rng=np.random.default_rng(seed)
    q32=q.astype(np.float32)
    best=(-1,None)
    t0=time.time()
    for it in range(nrestarts):
        # start: random sparse or dense
        if it%3==0:
            t=np.zeros(d,dtype=np.int64); t[rng.integers(d)]=int(rng.integers(1,7))
            # plus a few coords
            for _ in range(int(rng.integers(1,d+1))):
                t[rng.integers(d)]=int(rng.integers(0,7))
        else:
            t=rng.integers(0,7,size=d,dtype=np.int64)
        V=(z@t)%7
        cur=float(q[(V==1)|(V==6)].sum())
        for sweep in range(60):
            improved=False
            best_move=(0,None,None)
            for j in range(d):
                col=z[:,j]; base=cur
                # evaluate changes
                for c in range(1,7):
                    Vc=(V+c*col)%7
                    sc=float(q[(Vc==1)|(Vc==6)].sum())
                    if sc>cur+1e-15:
                        # accept best improvement immediately? record
                        if sc>best_move[0]: best_move=(sc,j,c)
                # apply best found for j if any
                if best_move[0]>cur:
                    cur=best_move[0]; t[j]=(t[j]+best_move[2])%7
                    V=(V+best_move[2]*z[:,j])%7
                    improved=True; best_move=(0,None,None)
            if not improved: break
        if cur>best[0]: best=(cur,t.copy(),it,sweep)
        if time.time()-t0>float(__import__('os').environ.get('HC_SEC','60')): break
    return best
out={}
for name in ['n21','n24new','n30new']:
    d=pair[name]['d']
    kmax=4
    b,recs=enumerate_support(name,kmax)
    # hill
    hc=hill(name,1010101+int(name[-1]=='1')*0+len(name))
    print(name,'SUPPORT BEST',b[0],'t',b[1]['t'],'| HILL',hc[0],'t',hc[1].tolist(),'restart',hc[2],'sweep',hc[3],flush=True)
    out[name]=dict(d=d,support={str(r['k']):dict(best=r['best'],S=r['S'],a=r['a'],t=r['t']) for r in recs},
                   support_best=b[0],support_best_t=b[1]['t'],
                   hill_best=hc[0],hill_t=hc[1].tolist(),hill_restart=int(hc[2]),hill_sweep=int(hc[3]))
(OUT/'02_search.json').write_text(json.dumps(out,indent=1))
print('DONE')
