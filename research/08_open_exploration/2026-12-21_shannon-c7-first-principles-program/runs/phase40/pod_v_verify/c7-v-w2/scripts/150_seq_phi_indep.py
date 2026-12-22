import itertools, math, json, sys
import numpy as np

def phi_enum(C, return_r=False):
    """Exact min Shannon entropy over 7-symbol distributions with sum squares C. Enumerate support m<=7, k at b>a>=(0) plus uniform."""
    C=float(C)
    if C < 1/7 - 1e-12 or C > 1+1e-12: raise ValueError(C)
    if abs(C-1.0)<1e-15:
        return (0.0, [1]+[0]*6) if return_r else 0.0
    best=(float('inf'),None)
    # candidate supports of size m, m1=k atoms at b, m2=m-k at a
    for m in range(1,8):
        # uniform support m C=1/m
        if abs(C-1.0/m)<1e-13:
            r=[1.0/m]*m+[0.0]*(7-m); H=-sum(x*math.log(x) for x in r if x>0)
            if H<best[0]: best=(H,r)
        for k in range(1,m):
            # k atoms at b>a, m-k atoms at a; sum kb+(m-k)a=1, sum k b^2+(m-k)a^2=C
            # S=b-a; S^2 = (m C - 1)/(k(m-k)); a=(1-kS)/m; b=a+S
            num=m*C-1.0
            if num < -1e-10: continue
            S=math.sqrt(max(num,0.0)/(k*(m-k)))
            a=(1.0-k*S)/m
            if a < -1e-9: continue
            a=max(a,0.0); b=a+S
            r=[b]*k+[a]*(m-k)+[0.0]*(7-m)
            H=-sum(x*math.log(x) for x in r if x>0)
            if H<best[0]: best=(H,r)
    if best[1] is None:
        raise RuntimeError(("no phi",C))
    # verify constraints
    H,r=best; s1=sum(r); s2=sum(x*x for x in r)
    assert abs(s1-1)<1e-9 and abs(s2-C)<1e-8, (C,H,s1,s2,r)
    return (H,r) if return_r else H

def W1(s):
    W=np.zeros((7,7))
    for i in range(7):
        W[i,i]=1.0
        W[i,(i+1)%7]=s; W[i,(i-1)%7]=s
    return W

def sequential(p, n, s, m=None, verbose=False):
    p=np.asarray(p,float); p=p/p.sum()
    W1x=W1(s)
    # W tensor entry product; apply to p via repeated 1D multiplication
    P=p.reshape((7,)*n)
    Wp=P.copy()
    for ax in range(n):
        Wp=np.moveaxis(np.tensordot(W1x,Wp,axes=(1,ax)),0,ax)
    if m is None: m=float(p @ Wp.reshape(-1))
    Wp=Wp.reshape(-1)
    # K[x,y]=p_y Wp? Wp[y]=sum_z W_yz p_z = (W p)_y. W symmetric. K_x(y)=p_y W_xy/m; Wp for fixed y not row; need build K rows via W tensor multiply along all axes of vector for each x expensive.
    # Instead K[x,y]=p_y W(x,y)/m; compute W rows by apply W1 along each coordinate of delta_x. Vectorized: Wop(P) gives (W P)[x]=sum_y W_xy P[y]. For K rows need W_xy for each x,y; we can compute K = (W applied to p? no).
    # Build K by applying W1 along each axis to a tensor indexed [y] then transpose? K[x,y]=p_y W_xy/m. W_xy=prod W1[xj,yj]. For fixed x, as function y it's product; compute by multiplying along axes for each x (343 etc) maybe okay n<=6 7^n * 7^n too big for n6? 7^12 huge. But K has support limited p_y support; for n6 HxH support2401, x support2401 ->5.7M manageable; p2 n? n3 support? 125 etc. Better compute rows only x in support p.
    supp=np.where(p>0)[0]; xs=[np.unravel_index(i,(7,)*n) for i in supp]
    # For each x, W row over all y = kron of W1[x_j,:]; restrict to support indices; K= p_y*row/m
    rows={}; EC=[0.0]*n; EH_i=[0.0]*n; Ephi_i=[0.0]*n; maxC=[0.0]*n; minC=[1.0]*n
    total_px=0.0; total_H=0.0; total_phi=0.0
    # store q_i distribution for level stats
    for xi,xcoord in enumerate(xs):
        px=float(p[supp[xi]])
        # row weight vector product over y full 7^n; use outer product factors
        fac=[W1x[xcoord[j],:] for j in range(n)]
        # compute sequential prefix weights and conditional distributions directly by dynamic/marginal
        # K_x(y)=prod factors_j(y_j)*p_y/m; p_y tensor P
        Krow=np.ones((7,)*n)
        for j in range(n): Krow=Krow*fac[j].reshape([7 if k==j else 1 for k in range(n)])
        Krow=Krow*P/m
        # prefix weights for i: sum over y_i.. of Krow for each prefix
        # compute marginals via successive sums from last axis
        marg=Krow.copy()
        # prefix sums S_i for i=0..n: sum over y_i... y_{n-1} for fixed prefix y< i. S_0=sum K=1; S_n=K.
        S=[None]*(n+1); S[n]=Krow
        for i in range(n-1,-1,-1):
            S[i]=S[i+1].sum(axis=i)
        # S[i] shape (7,)*i ; prefix probability under K_x
        for i in range(n):
            # q_i(y_i|prefix)=S[i+1][prefix,y_i]/S[i][prefix]
            Si=S[i]; Snext=S[i+1]
            # for each nonzero prefix
            it=np.ndindex(*((7,)*i)) if i>0 else [()]
            for pref in it:
                w=float(Si[pref]) if i>0 else float(Si)
                if w<=0: continue
                qv=np.array(Snext[pref])/w
                # normalize tiny error
                qv=np.maximum(qv,0); qv=qv/qv.sum()
                C=float(np.sum(qv*qv))
                # entropy
                nz=qv[qv>0]; H=-float(np.sum(nz*np.log(nz)))
                ph=phi_enum(C)
                weight=px*w
                EC[i]+=weight*C; EH_i[i]+=weight*H; Ephi_i[i]+=weight*ph
                maxC[i]=max(maxC[i],C); minC[i]=min(minC[i],C)
        total_px+=px
        # unweighted total checks
    # HYX sum EH_i
    EH=sum(EH_i); Ephi=sum(Ephi_i)
    return {"n":n,"s":s,"m":m,"E_C":EC,"EH_i":EH_i,"Ephi_i":Ephi_i,"EH":EH,"Ephi":Ephi,"sum_px":float(total_px),"maxC":maxC,"minC":minC,"R_phi":Ephi, "rangeC":[min(minC),max(maxC)]}

def H(p):
    p=np.asarray(p,float); return float(-np.sum([x*math.log(x) for x in p if x>0]))
