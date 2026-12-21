"""Objective R_phi and R2 on P_3 at u1 with analytic gradients (JAX-free).

p vector ordered index x0*49+x1*7+x2; W=W0^{tensor3}, W0=I+u1 A(C7).
For each i=0,1,2 conditional row A_i[x,pre,yi]=sum_{suffix} p_y W_xy;
Z=sum_yi A; r=A/Z; C=sum r^2.
E f(C) = (1/m) sum_{x,pre} p_x Z f(C).
d/dA_j of Z f(C) = f(C)+2 f'(C)(r_j-C) =: h_j.
grad_p = (1/m)[explicit sum Z f(C) + W^T diag(p) h grouped by prefix/yi].
target = n Lambda ln(1/u1)= (ln(1/u1)/m) p^T K p, K=W * a(x,y).
"""
import math,os,time
import numpy as np
P7=7; U1=1.0/(2.0*math.cos(math.pi/7.0)); TH=7.0/(1.0+2.0*U1); M=TH**(-3)
LNINV=math.log(1.0/U1)

def build_W():
 A=np.zeros((7,7)); 
 for i in range(7): A[i,(i+1)%7]=A[(i+1)%7,i]=1.0
 W0=np.eye(7)+U1*A; W=np.kron(np.kron(W0,W0),W0)
 B=np.eye(7)+A
 # adjacency count matrix a(x,y)=# coords adjacent; W nonzero only if all equal/adjacent
 an=(np.kron(np.kron(A,B),B)+np.kron(np.kron(B,A),B)+np.kron(np.kron(B,B),A))
 K=W*an
 return W,K,W0

def phi_vec(C):
    C=np.clip(np.asarray(C,dtype=float),1.0/7.0,1.0)
    best=np.full(C.shape, np.inf)
    # m=1 only C=1 -> entropy0
    best=np.where(np.abs(C-1.0)<1e-14,0.0,best)
    for m in range(2,8):
        # C >= 1/m required? for distribution on m positive atoms collision >=1/m
        var=C/m - 1.0/(m*m)
        okbase=var>=-1e-14
        var=np.maximum(var,0.0)
        for k in range(1,m):
            p=k/m
            d=np.sqrt(np.maximum(var/(p*(1-p)),0.0))
            b=1.0/m + (1.0-p)*d
            a=1.0/m - p*d
            ok=okbase & (a>=-1e-12) & (b>=-1e-12)
            aa=np.maximum(a,0.0); bb=np.maximum(b,0.0)
            H=np.zeros_like(C)
            mask=bb>0; H[mask]+= -k*bb[mask]*np.log(bb[mask])
            mask=aa>0; H[mask]+= -(m-k)*aa[mask]*np.log(aa[mask])
            best=np.where(ok & (H<best), H, best)
    return best

def phi_deriv(C,h=2e-6):
    C=np.asarray(C,dtype=float)
    Cp=np.clip(C+h,1.0/7.0,1.0); Cm=np.clip(C-h,1.0/7.0,1.0)
    return (phi_vec(Cp)-phi_vec(Cm))/(Cp-Cm+1e-300)

def objective(p,kind='both',need_grad=True):
    p=np.asarray(p,dtype=float)
    P=p.reshape(7,7,7); W,K,W0=build_W()
    # arrays A_i
    As=[]
    A0=np.empty((343,1,7)); A1=np.empty((343,7,7)); A2=np.empty((343,49,7))
    for x in range(343):
        x0=x//49; x1=(x//7)%7; x2=x%7
        w0=W[0:7,0:7] if False else None
        # W0 rows recompute cheaply
    for x in range(343):
        x0=x//49; x1=(x//7)%7; x2=x%7
        w0=W0[x0]; w1=W0[x1]; w2=W0[x2]
        A0[x,0,:]=w0*np.einsum('abc,b,c->a',P,w1,w2)
        A1[x,:,:]=np.outer(w0,w1)*np.einsum('abc,c->ab',P,w2)
        A2[x,:,:]=(W[x].reshape(7,7,7)*P).reshape(49,7)
    As=[A0,A1,A2]
    # adjacency count matrix for target; W,K from cache
    # compute terms
    Ephi=E2=target=0.0
    grad_phi=np.zeros(343); grad_R2=np.zeros(343)
    if need_grad: grad_target=2.0*(LNINV/M)*(K@p)
    else: grad_target=np.zeros(343)
    target=float((LNINV/M)*(p@(K@p)))
    # shape info per i: number prefixes
    pre_counts=[1,7,49]
    for i,A in enumerate(As):
        Z=A.sum(axis=2)  # (343,P)
        Pn=pre_counts[i]
        # valid rows: p_x>0 and Z>0
        good=Z>1e-300
        Zsafe=np.where(good,Z,1.0)
        r=A/Zsafe[:,:,None]
        C=(r*r).sum(axis=2)
        Cc=np.clip(C,1e-300,1.0)
        if kind in ('phi','both'):
            f=phi_vec(C); fp=phi_deriv(C)
        else:
            f=None;fp=None
        f2=-np.log(Cc)
        fp2=-1.0/Cc
        if kind in ('phi','both'):
            h=f[:,:,None]+2*fp[:,:,None]*(r-C[:,:,None])
            h=np.where(good[:,:,None],h,0.0)
            # E contribution
            contrib=np.where(good,p[:,None]*Z*f,0.0)
            Ephi+=float(contrib.sum()/M)
            # gradient
            expl=np.where(good, Z*f, 0.0).sum(axis=1)/M
            grad_phi+=expl
            # implicit: for each y determine pre/yi; Hvec x,y
            # build index arrays
            y0=np.arange(343)//49; y1=(np.arange(343)//7)%7; y2=np.arange(343)%7
            if i==0:
                hxy=h[:,0,:][:,y0]  # h[x,0,y0] shape x,y
            elif i==1:
                hxy=h[np.arange(343)[:,None], y0[None,:], y1[None,:]]
            else:
                pre_idx=y0*7+y1
                hxy=h[np.arange(343)[:,None], pre_idx[None,:], y2[None,:]]
            # sum_x p_x W_xy hxy[x,y]
            imp=( (p[:,None]*W*hxy).sum(axis=0) )/M
            grad_phi+=imp
        if kind in ('R2','both'):
            h2=f2[:,:,None]+2*fp2[:,:,None]*(r-C[:,:,None])
            h2=np.where(good[:,:,None],h2,0.0)
            contrib2=np.where(good,p[:,None]*Z*f2,0.0)
            E2+=float(contrib2.sum()/M)
            expl2=np.where(good,Z*f2,0.0).sum(axis=1)/M
            grad_R2+=expl2
            y0=np.arange(343)//49; y1=(np.arange(343)//7)%7; y2=np.arange(343)%7
            if i==0:
                hxy2=h2[:,0,:][:,y0]
            elif i==1:
                hxy2=h2[np.arange(343)[:,None], y0[None,:], y1[None,:]]
            else:
                pre_idx=y0*7+y1
                hxy2=h2[np.arange(343)[:,None], pre_idx[None,:], y2[None,:]]
            imp2=((p[:,None]*W*hxy2).sum(axis=0))/M
            grad_R2+=imp2
    out={}
    if kind in ('phi','both'):
        Rphi=Ephi-target; out['Rphi']=float(Rphi); out['Ephi']=float(Ephi)
        if need_grad: out['grad_Rphi']=grad_phi-grad_target
    if kind in ('R2','both'):
        R2=E2-target; out['R2']=float(R2); out['EneglnC']=float(E2)
        if need_grad: out['grad_R2']=grad_R2-grad_target
    out['target']=float(target)
    return out

_CACHE=None
def BUILD():
    global _CACHE
    if _CACHE is None: _CACHE=build_W()
    return _CACHE

if __name__=='__main__':
    W,K,W0=BUILD()
    # p1
    su=U1; den=5-su-su*su; a=1/den; b=(1-su)/den; c=(1+su-su*su)/den
    p1=np.zeros(7); p1[[0,1,2,3,5]]=[a,b,b,a,c]
    Hidx=[x0*49+x1*7+x2 for x0 in range(7) for x1 in range(7) for x2 in range(7) if (x0+2*x1+3*x2)%7==0]
    pH=np.zeros(343); pH[Hidx]=1/49
    t=time.time(); r=objective(pH,need_grad=True); print('H time',time.time()-t,r['Rphi'],r['R2'],r['target'])
    t=time.time(); r2=objective(np.ones(343)/343,need_grad=True); print('unif time',time.time()-t,r2['Rphi'],r2['R2'],r2['target'])
    # finite diff gradient test random direction
    rng=np.random.default_rng(0); v=rng.normal(size=343); v/=np.linalg.norm(v); eps=1e-6
    rp=objective(pH+eps*v,need_grad=False); rm=objective(pH-eps*v,need_grad=False)
    print('FD phi',(rp['Rphi']-rm['Rphi'])/(2*eps),'analytic',r['grad_Rphi']@v)
    print('FD R2',(rp['R2']-rm['R2'])/(2*eps),'analytic',r['grad_R2']@v)
