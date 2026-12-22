import sys,time
import numpy as np
sys.path.insert(0,'scripts'); import lib97 as L
AD=L.ACosetData(); atoms=L.build_atoms(); N=9999
RA0={A:float(AD.R_table_float(A)[0]) for A in L.F2_A}
DEL={A:float(AD.R_table_float(A)[0]-AD.R_table_float(A)[AD.coset_code(A,1)]) for A in L.F2_A}
# replicate DP but record top-2 distinct R per n (not pruning cand by p? best R always in cand)
t0=time.time()
dp={}
for n,a in atoms.items(): dp[n]=[(a['R'],a['pmax'])]
mingap={}; worst=[]
for n in range(3,N+1,3):
    cand=list(dp.get(n,[]))
    # store as (R,p) only; but need full candidates not just Pareto? For best R, pruning doesn't remove min-R state (it keeps first in order). For second best need all ops, can compute from dp frontiers.
    for aa in range(3,n//2+1,3):
        bb=n-aa
        if aa not in dp or bb not in dp: continue
        for sa in dp[aa]:
            for sb in dp[bb]: cand.append((sa[0]+sb[0], max(sa[1],sb[1])))
    for A in L.F2_A:
        m=n-A
        if m<3 or m not in dp: continue
        q0,qt=AD.q0[A],AD.qt[A]
        for sm in dp[m]:
            v=(1-sm[1])*q0+sm[1]*qt; pn=max(sm[1],float(v.max()))
            cand.append((sm[0]+RA0[A]-DEL[A]*sm[1], pn))
    cand.sort(key=lambda x:x[0])
    best=cand[0]
    # second best with R significantly different (or different p)
    sec=None
    for r,p in cand[1:]:
        if r>best[0]+1e-11:
            sec=(r,p); break
    gap=sec[0]-best[0] if sec else float('inf')
    worst.append((gap,n,best,sec,len(cand)))
    order=sorted(range(len(cand)),key=lambda i:(cand[i][0],-cand[i][1]))
    pr=[]; bestp=-1.0
    for i in order:
        r,p=cand[i]
        if p>bestp+1e-13: pr.append((r,p)); bestp=p
    dp[n]=pr
worst.sort()
print('N',N,'time',round(time.time()-t0,2))
print('smallest gaps beyond300:')
for w in [x for x in worst if x[1]>300][:15]: print(w)
print('smallest gaps overall:')
for w in worst[:15]: print(w)
