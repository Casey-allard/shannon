import numpy as np, math, json, itertools
u1 = 1/(2*math.cos(math.pi/7)); th = 7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
A = np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
def W(s): return np.eye(7)+s*A
def kronpow(M,n):
    R=np.array([[1.0]])
    for _ in range(n): R=np.kron(R,M)
    return R
def ent(p):
    q=p[p>0]; return float(-(q*np.log(q)).sum())
def h2(x):
    x=float(x)
    if x<=0 or x>=1: return 0.0
    return -x*math.log(x)-(1-x)*math.log(1-x)
def F(s,x): return h2(x)+x*math.log(2*s)
def Finv(s,d):
    lo,hi=0.0,2*s/(1+2*s)
    if d>=F(s,hi): return hi
    for _ in range(200):
        mid=0.5*(lo+hi)
        if F(s,mid)<d: lo=mid
        else: hi=mid
    return 0.5*(lo+hi)
p1=np.load('q1_p1.npy').ravel(); p2=np.load('p2star.npy').ravel(); p3=np.load('p3_best.npy').ravel()
out={}
# ---------- A. u1 numbers, identity, entropy-slope ----------
tab=[]
for nm,p,n in [('p1',p1,1),('p2',p2,2),('p3best',p3,3)]:
    Wn=kronpow(W(u1),n); m=float(p@Wn@p); H=ent(p); D=(H+math.log(m))/n
    eps=1e-6; dm=(float(p@kronpow(W(u1+eps),n)@p)-float(p@kronpow(W(u1-eps),n)@p))/(2*eps)
    lam=u1*dm/m/n
    # direct H(Y|X) from q for n<=3
    q=(Wn*np.outer(p,p))/m
    HYX=ent(q.ravel())-H
    HYXid=n*(D+lam*math.log(1/u1))
    row=dict(name=nm,n=n,m=m,H=H,Delta=D,Lambda=lam,F_of_Lambda=F(u1,lam),F_minus_Delta=F(u1,lam)-D,
             Finv_Delta=Finv(u1,D),Delta_over_ln1s=D/math.log(1/u1),HYX_direct=HYX,HYX_identity=HYXid,
             m_times_theta_n=m*th**n)
    tab.append(row)
    print('%-6s n=%d m=%.12f H=%.8f D=%.8f lam=%.8f F(lam)-D=%.5f Finv(D)=%.5f delta/ln(1/s)=%.4f HYX=%.6f id=%.6f'%(nm,n,m,H,D,lam,F(u1,lam)-D,Finv(u1,D),D/math.log(1/u1),HYX,HYXid))
out['u1_table']=tab
# ---------- B. entropy-energy inequality ----------
rng=np.random.default_rng(20261216); ee=[]
for s in [u1,0.6,1.0]:
    for n in [1,2]:
        Wn=kronpow(W(s),n); worst=1e9; worst2=1e9
        for t in range(500):
            p=rng.dirichlet(rng.uniform(0.05,3.0)*np.ones(7**n))
            H=ent(p); m2=float(p@p); mw=float(p@Wn@p)
            v=H+math.log(mw); v2=H+math.log(m2)
            if v<worst: worst=v
            if v2<worst2: worst2=v2
        ee.append(dict(s=s,n=n,min_H_plus_log_m=worst,min_H_plus_log_sump2=worst2))
        print('EE s=%.4f n=%d  min(H+log m)=%.3e  min(H+log sum p^2)=%.3e'%(s,n,worst,worst2))
# equality example: uniform on independent set
p=np.zeros(49); idx=[0,2*7+4]; p[idx]=0.5; print('EE equality example H+logm=',ent(p)+math.log(float(p@kronpow(W(u1),2)@p)))
out['entropy_energy']=ee
# ---------- C. true-minimizer grid (from minimizers_grid.npz) ----------
z=np.load('minimizers_grid.npz'); ss=[u1,0.56,0.58,0.60,0.62]
gridtab=[]
for n in [1,2,3,4]:
    for s in ss:
        k='v%d_%.6f'%(n,s); m,H,D,lam,kkt=[float(x) for x in z[k]]
        gridtab.append(dict(n=n,s=s,m=m,H=H,Delta=D,Lambda=lam,kkt=kkt,Finv=Finv(s,D),FminusD=F(s,lam)-D))
        print('grid n=%d s=%.4f D=%.6f lam=%.6f Finv=%.5f F-D=%.4f'%(n,s,D,lam,Finv(s,D),F(s,lam)-D))
out['grid']=gridtab
out['product_check']={}
for s in ss:
    sa='%.6f'%s; p1v=z['p1_'+sa].ravel(); p2v=z['p2_'+sa].ravel(); p3v=z['p3_'+sa].ravel(); p4v=z['p4_'+sa].ravel()
    out['product_check'][sa]=dict(d4=float(np.abs(p4v-np.kron(p2v,p2v)).max()), d3=float(np.abs(p3v-np.kron(p1v,p2v)).max()))
    print('prod s=%.4f d4=%.3e d3=%.3e'%(s,out['product_check'][sa]['d4'],out['product_check'][sa]['d3']))
# ---------- D. concavity on the numeric grids ----------
num=json.load(open('itgap_numbers_numeric.json')); conc={}
for n in ['2','3','4']:
    rows=num[n]; ss_=np.array([r['s'] for r in rows]); mm=np.array([r['m'] for r in rows])
    sl=np.diff(mm)/np.diff(ss_); dd=np.diff(sl)
    conc[n]=dict(max_slope_increase=float(dd.max()), concave=bool(dd.max()<=1e-10), npoints=len(rows))
    print('concavity n=%s max slope increase %.3e concave %s'%(n,dd.max(),dd.max()<=1e-10))
out['concavity']=conc
# ---------- E. conditional gap numbers ----------
c06=0.18153518; f06=Finv(0.60,0.18153518)
gap_pt=f06*(1-u1/0.60)
print('s0=.60: Finv(c)=%.5f; concavity-based I_n lower bound=%.6f => Theta<=%.4f'%(f06,gap_pt,th*math.exp(-gap_pt)))
# interval version: integrate Finv(c) ds/s
sgrid=np.linspace(u1,0.60,2001); val=np.array([Finv(s,c06) for s in sgrid])
Iint=float(np.trapezoid(val/sgrid,sgrid))
print('interval IT-GAP c=.1815 on [u1,.6]: I_n>=%.6f => Theta<=%.4f'%(Iint,th*math.exp(-Iint)))
out['conditional_gap']=dict(c=0.18153518,s0=0.60,Finv=f06,pointwise_concavity_gap=gap_pt,theta_bound=th*math.exp(-gap_pt),integral_gap=Iint,theta_bound_int=th*math.exp(-Iint))
json.dump(out,open('verify_all.json','w'),indent=1)
print('wrote verify_all.json')