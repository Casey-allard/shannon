import sys, json, itertools, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C

def main():
    d=5
    with open(C.HERE/'atoms_points.json') as f: ptsall=json.load(f)
    pts=[tuple(p) for p in ptsall['5']]
    pairs,hist=C.private_pairs_census(pts,d)
    R=[r for r,q in pairs]; Q=[q for r,q in pairs]
    def conf(a,b): return all(min((a[i]-b[i])%7,(b[i]-a[i])%7)<=1 for i in range(d))
    def indep(S):
        for i in range(len(S)):
            for j in range(i+1,len(S)):
                if conf(S[i],S[j]): return False
        return True
    offs=np.array(list(itertools.product((-1,0,1),repeat=d)),dtype=np.int64)
    pow7=np.array([7**(d-1-i) for i in range(d)],dtype=np.int64)  # C-order flat index matching reshape((7,)*d)
    N=7**d
    def neigh(p):
        q=(np.array(p,dtype=np.int64)[None,:]+offs)%7
        return (q*pow7[None,:]).sum(axis=1)
    Nr=[neigh(r) for r in R]; Nq=[neigh(q) for q in Q]
    Iflat=np.zeros(N,dtype=np.float64); Iflat[[sum(p[i]*int(pow7[i]) for i in range(d)) for p in pts]]=1.0
    F=np.fft.rfftn(Iflat.reshape((7,)*d))
    rows=[]
    t0=time.time()
    for state in itertools.product((0,1,2), repeat=7):
        sel=[i for i in range(7) if state[i]>0]
        if not sel: continue
        PH=[R[i] if state[i]==1 else Q[i] for i in sel]
        PV=[Q[i] if state[i]==1 else R[i] for i in sel]
        if not(indep(PH) and indep(PV)): continue
        mPH=np.zeros(N,dtype=bool); mPV=np.zeros(N,dtype=bool)
        for i in sel:
            st=state[i]
            if st==1: mPH[Nr[i]]=True; mPV[Nq[i]]=True
            else: mPH[Nq[i]]=True; mPV[Nr[i]]=True
        Z=mPH&mPV
        G=np.fft.rfftn(Z.astype(np.float64).reshape((7,)*d))
        corr=np.rint(np.fft.irfftn(np.conj(F)*G,s=(7,)*d,axes=tuple(range(d)))).astype(np.int64)
        minov=int(corr.min()); shift=tuple(int(v) for v in np.unravel_index(int(np.argmin(corr)),(7,)*d))
        rows.append({'state':list(state),'sel':sel,'t':len(sel),'minov':minov,'s':len(pts)-minov,'Zsize':int(Z.sum()),'shift':shift})
    print('states',len(rows),'sec',round(time.time()-t0,2))
    for t in range(1,8):
        rr=[r for r in rows if r['t']==t]
        if not rr: continue
        best=max(rr,key=lambda r:r['s'])
        bestt=max(rr,key=lambda r:(r['s']-len(pts),r['t']))
        print('t',t,'count',len(rr),'best s',best['s'],'minov',best['minov'],'state',best['state'],'shift',best['shift'],'Zsize',best['Zsize'])
    with open(C.HERE/'d5_orientations.json','w') as f: json.dump(rows,f)
if __name__=='__main__': main()
