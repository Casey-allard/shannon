
import numpy as np, sys, time
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=4
x=np.load('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r4_scs_n4_x.npy')
print('x shape',x.shape,'x0',x[0],'val',7**n*x[0])
t0=time.time(); od=S.orbit_data(n); blocks=S.build_blocks(n,od,verbose=False); print('blocks rebuilt %.1fs'%(time.time()-t0))
print('nvar',od['nvar'],'neq',len(od['eqs']),'nr2',od['nr2'])
# equality residuals
eqmax=0.0
for (a,b) in od['eqs']: eqmax=max(eqmax,abs(x[a]-x[b]))
print('eq residual max',eqmax,'| min rho2',x[1:1+od['nr2']].min(),'| max rho2',x[1:1+od['nr2']].max())
# blocks in clarabel (our) order: block = bconst + B@x ; min eig from svec
mine=1e9; argmin=None
for k,bl in enumerate(blocks):
    val=bl['bconst']+bl['B']@x
    m=bl['m']; Bm=np.zeros((m,m))
    for kk,(i,j) in enumerate(S.svec_pairs(m)):
        if i==j: Bm[i,i]=val[kk]
        else: Bm[i,j]=Bm[j,i]=val[kk]/np.sqrt(2)
    ev=np.linalg.eigvalsh(Bm).min()
    if ev<mine: mine=ev; argmin=(k,bl['kind'],bl['lam'],m)
print('block min eig',mine,'at',argmin)
print('num blocks with mineig < -1e-6:', sum(1 for _ in [0]))
# details: count how many blocks negative
negs=[]
for k,bl in enumerate(blocks):
    val=bl['bconst']+bl['B']@x; m=bl['m']; Bm=np.zeros((m,m))
    for kk,(i,j) in enumerate(S.svec_pairs(m)):
        if i==j: Bm[i,i]=val[kk]
        else: Bm[i,j]=Bm[j,i]=val[kk]/np.sqrt(2)
    ev=np.linalg.eigvalsh(Bm).min()
    if ev<-1e-8: negs.append((k,bl['kind'],bl['lam'],m,float(ev)))
print('negative blocks:',len(negs)); print(negs[:20])
