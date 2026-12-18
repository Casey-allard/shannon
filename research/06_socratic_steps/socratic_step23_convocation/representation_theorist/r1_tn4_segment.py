"""Step 23 / representation_theorist: is the tight-SCS n=4 tracial point salvageable by a
convex segment to the valid feasible point xf = r7_penalty_x?  Objective at x(t)=(1-t)xp+t xf:
  121.234920 - t*0.104718.  Need t<0.7905 to beat theta^4=121.152193.  Feasibility is tested
exactly: all 38 reduced PSD blocks >= 0 and all rho2 >= 0."""
import numpy as np, sys, time, json
sys.path.insert(0, '/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
from r3_sdp_min import svec_pairs

BASE='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/'
n=4; N=7**4; TH4=121.152193
t0=time.time()
od=S.orbit_data(n); blocks=S.build_blocks(n,od,verbose=False)
print('built %.1fs'%(time.time()-t0), flush=True)
nt=od['nvar']; nr2=od['nr2']; ne=len(od['eqs'])
E=np.zeros((ne,nt))
for k,(a,b) in enumerate(od['eqs']): E[k,a]+=1; E[k,b]-=1
x_s=np.load(BASE+'r5_scs_tight_x.npy')
xf=np.load(BASE+'r7_penalty_x.npy')
xp=x_s-E.T@np.linalg.solve(E@E.T,E@x_s)
print('eq xp',np.abs(E@xp).max(),'eq xf',np.abs(E@xf).max(),flush=True)
print('val xp %.6f xf %.6f'%(N*xp[0],N*xf[0]),flush=True)
pairs_cache=[svec_pairs(bl['m']) for bl in blocks]
def mineig(xx):
    mn=1e30; arg=None
    for bi,(bl,prs) in enumerate(zip(blocks,pairs_cache)):
        v=bl['bconst']+bl['B']@xx; m=bl['m']; Bm=np.empty((m,m))
        for kk,(i,j) in enumerate(prs):
            if i==j: Bm[i,i]=v[kk]
            else: Bm[i,j]=Bm[j,i]=v[kk]/np.sqrt(2.0)
        ev=float(np.linalg.eigvalsh(Bm).min())
        if ev<mn: mn=ev; arg=(bi,bl['kind'],bl['lam'],bl['m'])
    return mn,arg
print('mineig xp',mineig(xp),'mineig xf',mineig(xf),'minrho2 xf',xf[1:1+nr2].min(),flush=True)
for t in [0.0,0.001,0.01,0.05,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.79,0.85,0.9,0.95,1.0]:
    xx=(1-t)*xp+t*xf
    mn,arg=mineig(xx)
    print('t=%.3f mineig %.3e arg %s obj %.4f minrho2 %.2e'%(t,mn,arg,N*xx[0],xx[1:1+nr2].min()),flush=True)
lo,hi=0.0,1.0
if mineig(xf)[0]>=-1e-12 and mineig(xp)[0]<0:
    for _ in range(40):
        mid=0.5*(lo+hi); mn,_=mineig((1-mid)*xp+mid*xf)
        if mn>=0: hi=mid
        else: lo=mid
    print('threshold t* ~ %.6f obj %.4f'%(hi,(1-hi)*N*xp[0]+hi*N*xf[0]),flush=True)
    print('beats theta^4?', (1-hi)*N*xp[0]+hi*N*xf[0] > TH4)
print('done %.1fs'%(time.time()-t0))
