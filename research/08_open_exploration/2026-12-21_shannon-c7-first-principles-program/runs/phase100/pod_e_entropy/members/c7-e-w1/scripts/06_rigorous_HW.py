#!/usr/bin/env python3
"""p100-w1 RIGOROUS residual hyperplane bound.

For B in {n21,n24new,n30new}: D_B = signed kernel of K_B, W=span_F7(D_B).
Enumerates ALL nonzero functionals on W (i.e. a mod W^perp) exactly via
branch-and-bound over a basis of W built from low-weight signed-kernel pairs.

Key identity: choose basis rows b_1..b_d of W from D_B, write every signed-kernel
row y as y = sum_j lam_yj b_j over F7.  A functional on W is determined by
t_j = a.b_j in F7; then a.y = sum_j lam_yj t_j.  Recursively assign t_0..t_{d-1};
once all support<=q rows of lam are determined, their outside-pair masses are
added to a lower bound.  Prune if lower bound >= c.  If the only leaf below c is
t=0 (the zero functional), every nonzero functional on W has outside mass >=c,
so H_W=1-min_outside <= 1-c.  Run with c=0.09=0.09: proves H_W<=0.91 for all
three B (outer thresholds H_thr21=.9894596, H_thr12=.9318243).
Also run c=0.09092 to locate the exact optimum / optimal functional."""
import sys, json, time
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; MEM=HERE.parent; RUNS=MEM.parents[3]
sys.path.insert(0,str(RUNS/'phase97/pod_e_entropy/members/c7-e-w1/scripts'))
import lib96 as L
U=float(L.U); OUT=MEM/'outputs'
rep=json.load(open(OUT/'01_build_B.json'))
INV7=[0,1,4,5,2,3,6]
def inv7mat(B):
    d=B.shape[0]; A=np.hstack([B%7,np.eye(d,dtype=np.int64)])
    for c in range(d):
        nz=np.flatnonzero(A[c:,c]); assert len(nz)>0
        pr=c+int(nz[0])
        if pr!=c: A[[c,pr]]=A[[pr,c]]
        iv=INV7[int(A[c,c])]; A[c]=(A[c]*iv)%7
        for i in range(d):
            if i!=c and A[i,c]: A[i]=(A[i]-A[i,c]*A[c])%7
    return A[:,d:]
def get_pairs(D,wt):
    nz=np.flatnonzero(wt>0); mp={tuple((D[i]%7).tolist()):int(i) for i in nz}
    pairs=[];used=set()
    for i in nz:
        if int(i) in used: continue
        j=mp[tuple(((-D[i])%7).tolist())]
        assert i!=j
        used.add(int(i));used.add(int(j));pairs.append((int(i),int(j),int(wt[i])))
    return pairs
def run_bnb(tag,c,best_mode=False):
    D=np.load(OUT/f'D_{tag}.npy').astype(np.int64)%7
    wt=np.load(OUT/f'wt_{tag}.npy').astype(np.int64)
    p=U**wt.astype(np.float64); Z=float(p.sum()); p=p/Z
    d=rep[tag]['dimW']; piv=rep[tag]['pivW']; z=D[:,piv]%7
    pairs=get_pairs(D,wt)
    pairs_sorted=sorted(pairs,key=lambda x:x[2])
    basis=[]; basis_idx=[]
    for a,b,w in pairs_sorted:
        cand=basis+[z[a]]
        r,_=L.rank_rows(np.array(cand))
        if r==len(cand): basis.append(z[a]); basis_idx.append((a,b,w))
        if len(basis)==d: break
    B=np.array(basis,dtype=np.int64); Binv=inv7mat(B)
    reps=np.array([z[a] for a,b,w in pairs],dtype=np.int64)
    lam=(reps@Binv)%7
    assert np.array_equal((lam@B)%7,reps)
    masses=np.array([float(p[a]+p[b]) for a,b,w in pairs])
    det=[]
    for depth in range(d):
        rows=[i for i in range(len(pairs)) if int(np.flatnonzero(lam[i]).max() if (lam[i]!=0).any() else -1)==depth]
        mm=np.array([masses[i] for i in rows],dtype=np.float64)
        co=np.array([lam[i,:depth+1] for i in rows],dtype=np.int64).reshape(len(rows),depth+1)
        det.append((mm,co))
    stats=dict(nodes=0,leaves=0,nonzero_leaves=0,best_nz=1e9,best_t=None)
    cur=[0]*d
    def rec(depth,cost):
        stats['nodes']+=1
        if cost>=c: return
        if depth==d:
            stats['leaves']+=1
            if cost>1e-12:
                stats['nonzero_leaves']+=1
                if cost<stats['best_nz']:
                    stats['best_nz']=cost; stats['best_t']=cur.copy()
            return
        mm,co=det[depth]
        if len(mm)==0:
            for tv in range(7):
                cur[depth]=tv; rec(depth+1,cost)
            return
        base=(co[:,:depth]@np.array(cur[:depth],dtype=np.int64))%7 if depth>0 else np.zeros(len(mm),dtype=np.int64)
        last=co[:,depth]
        for tv in range(7):
            vals=(base+last*tv)%7
            add=float(mm[vals!=0].sum())
            nc=cost+add
            if nc<c:
                cur[depth]=tv; rec(depth+1,nc)
        cur[depth]=0
    rec(0,0.0)
    return dict(stats=stats,d=d,B=B,Binv=Binv,pairs=pairs,basis_idx=basis_idx,lam=lam,masses=masses,p=p,z=z,D=D,wt=wt,Z=Z,piv=piv)
report={}
for tag in ('n21','n24new','n30new'):
    t0=time.time()
    r9=run_bnb(tag,0.09)
    s=r9['stats']
    print(tag,'c=.09 nodes',s['nodes'],'leaves',s['leaves'],'nonzero_leaves',s['nonzero_leaves'],'best_nz',s['best_nz'],'sec',round(time.time()-t0,2),flush=True)
    assert s['nonzero_leaves']==0 and s['leaves']==1 and abs(s['best_nz']-1e9)<1
    # locate optimum bracket
    lo=run_bnb(tag,0.090915)['stats']; hi=run_bnb(tag,0.09092)['stats']
    print(tag,'c=.090915 leaves',lo['leaves'],'nz',lo['nonzero_leaves'],'| c=.09092 leaves',hi['leaves'],'nz',hi['nonzero_leaves'],'best_nz',hi['best_nz'],flush=True)
    # reconstruct optimal functional on W and ambient a
    bst=hi['best_t']; B=r9['B']; Binv=r9['Binv']; d=r9['d']; z=r9['z']; D=r9['D']; p=r9['p']; piv=r9['piv']; masses=r9['masses']; pairs=r9['pairs']; wt=r9['wt']
    tvec=np.array(bst,dtype=np.int64)
    # t = v B^T -> v = t (Binv)^T
    v=(tvec@Binv.T)%7
    # direct evaluation on original D rows
    # ambient a supported on piv
    a=np.zeros(rep[tag]['n'],dtype=np.int64); a[piv]=v
    valsD=(D@a)%7
    q0=float(p[valsD==0].sum()); outmass=float(p[valsD!=0].sum())
    # verify via lam: (lam@t)==(z@v)
    reps_pair=z[[aa for aa,bb,ww in pairs]]
    assert np.array_equal((r9['lam']@tvec)%7,(reps_pair@v)%7)
    print(tag,'optimal a_ambient',a.tolist(),'q0',repr(q0),'outmass',repr(outmass),'best_nz',repr(hi['best_nz']),'diff',outmass-hi['best_nz'],flush=True)
    # high precision Decimal outside mass of optimal a (polynomial in u)
    getcontext().prec=100
    # compute u Decimal via high precision cos: reuse Decimal from lib94? use mpmath? use exact root via Decimal Newton
    pi_dec=Decimal('3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628034825342117067982148086513282306647')
    # u=1/(2cos(pi/7)); compute cos via Taylor
    x=pi_dec/Decimal(7)
    term=Decimal(1); csum=Decimal(1)
    for k in range(1,80):
        term=-term*x*x/Decimal((2*k-1)*(2*k))
        csum+=term
    u_dec=Decimal(1)/(2*csum)
    # group violated rows by weight (pair masses =2u^w/Z)
    viol_mass=sum(Decimal(2)*u_dec**int(w) for i,(aa,bb,w) in enumerate(pairs) if ((r9['lam'][i]@tvec)%7)!=0)
    Z_dec=Decimal(1)+sum(Decimal(2)*u_dec**int(w) for aa,bb,w in pairs)
    out_dec=viol_mass/Z_dec
    print(tag,'Decimal outmass',str(out_dec)[:70],'Z_dec',str(Z_dec)[:40],'u_dec',str(u_dec)[:40],flush=True)
    report[tag]=dict(c_proved=0.09,H_W_upper=0.91,nodes_c09=s['nodes'],leaves_c09=s['leaves'],nonzero_leaves_c09=s['nonzero_leaves'],
                     nodes_c090915=lo['nodes'],leaves_c090915=lo['leaves'],nonzero_leaves_c090915=lo['nonzero_leaves'],
                     nodes_c09092=hi['nodes'],leaves_c09092=hi['leaves'],nonzero_leaves_c09092=hi['nonzero_leaves'],
                     min_outside_float=outmass,q0_float=q0,best_nz_bnb=hi['best_nz'],best_t_basis=[int(x) for x in bst],
                     v_effective=[int(x) for x in v],a_ambient=[int(x) for x in a],
                     Z_float=r9['Z'],Z_decimal=str(Z_dec)[:80],outmass_decimal=str(out_dec)[:80],
                     basis_rows=[(int(aa),int(bb),int(ww)) for aa,bb,ww in r9['basis_idx']],
                     sec=round(time.time()-t0,2))
    (OUT/'06_rigorous_HW.json').write_text(json.dumps(report,indent=1))
print('ALL DONE; proved for all B: every nonzero functional on W has P_B(a.y!=0)>=0.09, H_W<=0.91')
