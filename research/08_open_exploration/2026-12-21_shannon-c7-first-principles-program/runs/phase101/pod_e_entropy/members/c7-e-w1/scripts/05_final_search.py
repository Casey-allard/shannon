#!/usr/bin/env python3
"""p101-w1 final: D_B-specific search for max_{ell on W*} p_+(ell), exact residue
distributions p0,p+-1,p+-2,p+-3 and outer gains G_A for A=n21,n12.
- exhaustive over ambient support <=K (Radon/FFT with FULL Fourier sum incl r=0)
- exhaustive over W-pivot-basis support <=4 (from 02_search, corrected)
- coordinate-ascent hill over ambient F7^n and over pivot F7^d.
Normalization: Z=1+2 sum_pairs u^w, q_pair=2u^w/Z, sum q = 1-1/Z;
p_+(a)=sum_i q_i 1[a.y_i in {+-1}]; zero row residue 0 always."""
import json, time, itertools, os
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; MEM=HERE.parent; OUT=MEM/'outputs'
pstar=Decimal("0.526047541800843515323827385989659804076866996857")
pstar_f=float(pstar)
delta={'n21':Decimal("0.0005953362599038391942498867357669559662406273107438504453"),
       'n12':Decimal("0.003551895255437099902947")}
# losses from brief
loss={'n21':(Decimal("0.07895234525637"),Decimal("0.12407636167606")),
      'n12':(Decimal("0.095527431604666"),Decimal("0.12033793581885"))}
# more precise delta via phase100 strings
delta={'n21':Decimal("0.0005953362599038391942498867357669559662406273107438504453"),
       'n12':Decimal("0.003551895255437099902947")}
names=['n21','n24new','n30new']
meta=json.loads((OUT/'01_prep.json').read_text())['rep']
gvec=np.zeros(7); gvec[1]=1; gvec[6]=1
ghat=np.fft.fft(gvec).real
def digit_idx(a,k):
    digs=np.empty((len(a),k),dtype=np.int64); tmp=a.copy()
    for j in range(k-1,-1,-1):
        digs[:,j]=tmp%7; tmp//=7
    return digs
out={}
for name in names:
    f=np.load(OUT/f'pairs_{name}.npz'); z=f['z'].astype(np.int64)%7; q=f['q']; d=int(f['d']); N=int(f['N'])
    g=np.load(OUT/f'ambient_{name}.npz'); Y=g['Y'].astype(np.int64)%7; n=Y.shape[1]
    Z=float(f['Z']); qsum=float(q.sum())
    t0=time.time()
    def pplus_vec(v,Ym=Y,qm=q):
        vv=(Ym@(np.asarray(v,dtype=np.int64)%7))%7
        return float(qm[(vv==1)|(vv==6)].sum())
    rec={'d':d,'n':n,'N':N,'Z':Z,'coord_pplus':meta[name]['coord_pplus'],
         'coord_max':max(meta[name]['coord_pplus']),'coord_argmax':int(np.argmax(meta[name]['coord_pplus']))}
    # --- ambient support exhaustive k=1..3 ---
    best=(-1,None,None)
    Kmax=3
    for k in range(1,Kmax+1):
        M=7**k; idx=np.arange(M); digs=digit_idx(idx,k)
        perm=[]
        for lam in range(7):
            nd=(lam*digs)%7; ni=np.zeros(M,dtype=np.int64)
            for j in range(k): ni=ni*7+nd[:,j]
            perm.append(ni)
        bk=(-1,None); t1=time.time()
        for S in itertools.combinations(range(n),k):
            S=list(S)
            keys=np.zeros(N,dtype=np.int64)
            for jj,c in enumerate(S): keys=keys*7+Y[:,c]
            h=np.bincount(keys,weights=q,minlength=M)
            F=np.fft.fftn(h.reshape((7,)*k)).ravel()
            p=np.full(M,2.0*qsum/7.0)  # r=0 term
            for r in range(1,7):
                p+=ghat[r]*F[perm[(-r)%7]].real/7.0
            # remove double: note r=0 only once; ghat[0]=2 term = 2*qsum/7
            valid=idx!=0
            i=int(np.argmax(np.where(valid,p,-1e18)))
            if p[i]>bk[0]: bk=(float(p[i]),dict(S=S,a=[int(x) for x in digs[i]]))
        tv=np.zeros(n,dtype=np.int64); tv[bk[1]['S']]=bk[1]['a']
        direct=pplus_vec(tv)
        print(name,'ambient k',k,'best',bk[0],'direct',direct,'S',bk[1]['S'],'a',bk[1]['a'],'sec',round(time.time()-t1,1),flush=True)
        rec[f'amb_support_{k}']={'best':bk[0],'S':bk[1]['S'],'a':bk[1]['a'],'direct_check':direct}
        if direct>best[0]: best=(direct,tv.copy(),dict(k=k,S=bk[1]['S'],a=bk[1]['a']))
    # --- hill climb ambient from current best + coordinate starts + random ---
    rng=np.random.default_rng(1010101+len(name))
    def hill(a0, max_sweeps=12):
        a=np.asarray(a0,dtype=np.int64)%7
        V=(Y@a)%7
        cur=float(q[(V==1)|(V==6)].sum())
        for sw in range(max_sweeps):
            improved=False
            for j in range(n):
                col=Y[:,j]; bm=(cur,0)
                for c in range(1,7):
                    Vc=(V+c*col)%7
                    sc=float(q[(Vc==1)|(Vc==6)].sum())
                    if sc>bm[0]+1e-15: bm=(sc,c)
                if bm[1]:
                    c=bm[1]; a[j]=(a[j]+c)%7; V=(V+c*col)%7; cur=bm[0]; improved=True
            if not improved: break
        return cur,a
    starts=[best[1]]+[np.eye(n,dtype=np.int64)[j] for j in range(n)]
    for _ in range(int(os.environ.get('NHILL','6'))):
        v=rng.integers(0,7,size=n,dtype=np.int64); starts.append(v)
    hb=(-1,None)
    for st in starts:
        sc,aa=hill(st)
        if sc>hb[0]: hb=(sc,aa.copy())
    print(name,'hill best',hb[0],'a',hb[1].tolist(),'sec',round(time.time()-t0,1),flush=True)
    rec['hill_best']=hb[0]; rec['hill_a']=[int(x) for x in hb[1]]
    if hb[0]>best[0]: best=(hb[0],hb[1].copy(),dict(k='hill',a=[int(x) for x in hb[1]]))
    rec['best_p_plus']=float(best[0]); rec['best_a']=[int(x) for x in best[1]]
    rec['best_kind']=best[2]
    rec['below_pstar']=bool(best[0]<=pstar_f)
    # --- full distribution for best candidate, high precision Decimal ---
    getcontext().prec=80
    U=Decimal(f['u'].item()) if False else Decimal(str(f['u']))
    # compute exact Decimal p_c from integer weight counts per residue
    a=np.asarray(best[1],dtype=np.int64)
    vals=(Y@a)%7
    # pair masses: need wt per pair -> recompute from q? store wt not in npz pairs (wt yes)
    wtp=f['wt']
    Zdec=Decimal(str(meta[name]['Z'])) if 'Z' in meta[name] else None
    # compute Zdec from weight histogram of full D
    hist=meta[name]['wt_counts']
    Zdec=Decimal(1)+Decimal(2)*sum(Decimal(int(c))*U**int(w) for w,c in hist.items())
    paircounts={}
    for c in range(7):
        idxs=np.flatnonzero(vals==c)
        # sum over pairs of u^wt
        s=sum((U**int(wtp[i]) for i in idxs), Decimal(0))
        paircounts[c]=str(Decimal(2)*s/Zdec)
    # p_c for pair classes: c and -c combine for c=1,2,3; 0
    p={}
    for c in range(7):
        p[c]=sum(Decimal(paircounts[k]) for k in range(7) if (k%7)==c)
    rec['dist_best']=dict(p0=str(p[0]+Decimal(1)/Zdec),p1=str(p[1]),p2=str(p[2]),p3=str(p[3]),
                          p4=str(p[4]),p5=str(p[5]),p6=str(p[6]),
                          p_pm1=str(p[1]+p[6]),p_pm2=str(p[2]+p[5]),p_pm3=str(p[3]+p[4]))
    # gains G_A = delta*p+ - loss2*p2 - loss3*p3
    pp=Decimal(rec['dist_best']['p_pm1']); p2=Decimal(rec['dist_best']['p_pm2']); p3=Decimal(rec['dist_best']['p_pm3'])
    rec['gains']={}
    for A in ['n21','n12']:
        dA=delta[A]; l2,l3=loss[A]
        G=dA*pp-l2*p2-l3*p3
        rec['gains'][A]=str(G)
    # p-raise fixed point check: map p_new <= max_c ((1-p) p0? ...) not needed here; report p_+
    rec['p_plus_minus_pstar']=str(Decimal(rec['dist_best']['p_pm1'])-pstar)
    out[name]=rec
    print(name,'BEST p_+',rec['best_p_plus'],'pstardiff',rec['best_p_plus']-pstar_f,'dist',rec['dist_best'],'gains',rec['gains'],flush=True)
(OUT/'05_final_search.json').write_text(json.dumps(out,indent=1))
print('DONE')
