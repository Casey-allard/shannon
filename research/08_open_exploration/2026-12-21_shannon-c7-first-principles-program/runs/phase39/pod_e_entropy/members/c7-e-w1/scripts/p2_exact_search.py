#!/usr/bin/env python3
"""Phase-23: exact/high-precision P2 evaluator; exact p2 in Q(u1) membership/KKT;
R_J,B2,R2 values; sample P2 LP vertices and seek below-p2/negative."""
import sys, os, json, math, time
from fractions import Fraction as F
from decimal import Decimal, getcontext
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import linprog
from entropy_lib import tensor_W, adj_count_matrix, OUT, U1, THETA, states
from fast_rj import fast_metrics
from optimize_rj import build_face

# field Q(u), u^3=2u^2+u-1
def add(a,b): return tuple(a[i]+b[i] for i in range(3))
def sub(a,b): return tuple(a[i]-b[i] for i in range(3))
def mul(a,b):
 c=[F(0)]*5
 for i in range(3):
  for j in range(3): c[i+j]+=a[i]*b[j]
 return (c[0]-c[3]-2*c[4],c[1]+c[3]+c[4],c[2]+2*c[3]+5*c[4])
def smul(a,c): return tuple(x*c for x in a)
def inv(a):
 prod=[mul(a,e) for e in [(F(1),F(0),F(0)),(F(0),F(1),F(0)),(F(0),F(0),F(1))]]
 aug=[[prod[j][i] for j in range(3)]+[F(1) if i==0 else F(0)] for i in range(3)]
 for c in range(3):
  p=next(r for r in range(c,3) if aug[r][c]!=0); aug[c],aug[p]=aug[p],aug[c]
  pv=aug[c][c]; aug[c]=[x/pv for x in aug[c]]
  for r in range(3):
   if r!=c and aug[r][c]!=0:
    f=aug[r][c]; aug[r]=[aug[r][j]-f*aug[c][j] for j in range(4)]
 return tuple(aug[i][3] for i in range(3))
Z=(F(0),F(0),F(0)); ONE=(F(1),F(0),F(0)); U=(F(0),F(1),F(0))
def ua(a):
 r=ONE
 for _ in range(a): r=mul(r,U)
 return r

def dec_of(coef,uDec):
 return Decimal(coef[0].numerator)/Decimal(coef[0].denominator)+ (Decimal(coef[1].numerator)/Decimal(coef[1].denominator))*uDec + (Decimal(coef[2].numerator)/Decimal(coef[2].denominator))*uDec*uDec

def main():
    out={}; getcontext().prec=70
    # high precision u root
    a=Decimal(0.55); b=Decimal(0.56)
    def p(u): return u*u*u-2*u*u-u+1
    for _ in range(250):
        mid=(a+b)/2
        if p(mid)>0: a=mid
        else: b=mid
    uD=(a+b)/2
    with open(OUT/'exact_p2_weights.json') as f: ep=json.load(f)
    support=ep['support']; st=states(2); S=set(support); p2f=np.zeros(49)
    weights_exact=[]
    for rec in ep['weights_exact_Q_u']:
        idx=rec['index']; c=(F(rec['coef_u0']),F(rec['coef_u1']),F(rec['coef_u2'])); weights_exact.append((idx,c)); p2f[idx]=rec['float']
    p2f=p2f/p2f.sum()
    # exact W_u1^2 p = theta^-2 1 all 49 states
    ti=smul(add(ONE,smul(U,2)),F(1,7)) # theta^-1
    m_ex=mul(ti,mul(ti,ti)) # theta^-3? wait theta^-1 squared multiply ti*ti
    m_ex=mul(ti,ti) # theta^-2
    W_exact={}
    def Wxy(x,y):
        a=0
        for ux,uy in zip(st[x],st[y]):
            d=(ux-uy)%7
            if d in (1,6): a+=1
            elif d!=0: return None
        return a
    membership=True; maxdiff=None
    for x in range(49):
        acc=Z
        for y,py in weights_exact:
            a=Wxy(x,y)
            if a is not None: acc=add(acc,mul(ua(a),py))
        if acc!=m_ex: membership=False; maxdiff=(x,acc,m_ex); break
    # exact EC0,EC1 and E[a]
    EC0=Z; EC1=Z; Ea=Z
    invm=inv(m_ex)
    # precompute p_y/m and compatible list
    pm=[(y,mul(py,invm)) for y,py in weights_exact]
    for x,px in weights_exact:
        pairs=[]
        for y,pyoverm in pm:
            a=Wxy(x,y)
            if a is not None:
                k=mul(pyoverm,ua(a)); pairs.append((st[y],k,a)); Ea=add(Ea,mul(px,smul(k,F(a))))
        # level0 groups y0
        g0={}
        for yd,k,a in pairs:
            g0[yd[0]]=add(g0.get(yd[0],Z),k)
        C0=Z
        for z,v in g0.items(): C0=add(C0,mul(v,v))
        EC0=add(EC0,mul(px,C0))
        # level1: for each y0, den=g0[y0], contrib sum k^2/den
        for z,den in g0.items():
            if den==Z: continue
            num=Z
            for yd,k,a in pairs:
                if yd[0]==z: num=add(num,mul(k,k))
            EC1=add(EC1,mul(px,mul(num,inv(den))))
    Lam_ex=smul(Ea,F(1,2))
    target_ex=smul(Ea,None) if False else None
    # decimal evaluation of exact values at uD
    def ld(coef): return dec_of(coef,uD)
    u_dec=uD; log1u=-u_dec.ln(); ln2=Decimal(2).ln()
    EC0d=ld(EC0); EC1d=ld(EC1); Ead=ld(Ea); Lamd=Ead/2; targetd=Ead*log1u
    z0=1-EC0d; z1=1-EC1d; RJd=-EC0d.ln()-EC1d.ln()-targetd
    B2d=z0+z1+(z0*z0+z1*z1)/2-targetd
    # R2 needs E[-ln C_i]; compute exact moments/distribution? use float collision moments known or compute via leaf walk using p2f
    from collision_moments import moments
    mom=moments(p2f,U1,2,float(m_ex[0])+float(m_ex[1])*U1+float(m_ex[2])*U1*U1)
    out['p2_exact']=dict(support=support,n_weights=len(weights_exact),membership_Wp_eq_theta_minus2_1_all49=membership,
        exact_EC0=[str(v) for v in EC0],exact_EC1=[str(v) for v in EC1],exact_Ea=[str(v) for v in Ea],
        EC0_float=float(EC0d),EC1_float=float(EC1d),Ea_float=float(Ead),Lambda_float=float(Lamd),target_float=float(targetd),
        R_J_decimal=str(RJd)[:50],B2_decimal=str(B2d)[:50],R_J_float=float(RJd),B2_float=float(B2d),
        R2_float=mom['RJ'] if False else None,TK_mean_float=mom['TK_mean'][:4],Var=mom['Var'],Cov=mom['Cov'])
    print('EXACT p2 membership',membership,'EC0',EC0,'EC1',EC1)
    print('dec EC',float(EC0d),float(EC1d),'target',float(targetd),'RJ',float(RJd),'B2',float(B2d))
    # verify known p1^2, uniform, S20 B2
    u=U1; den=5-u-u*u; p1=np.zeros(7); p1[0]=1/den; p1[1]=p1[2]=(1-u)/den; p1[3]=1/den; p1[5]=(1+u-u*u)/den
    pts=[('p2',p2f,u,2,float(m_ex[0])+float(m_ex[1])*U1+float(m_ex[2])*U1*U1),('p1^2',np.kron(p1,p1),u,2,THETA**-2),('uniform n2',np.ones(49)/49,u,2,((1+2*u)/7)**2)]
    with open(OUT/'n2_minimizers.json') as f: J2=json.load(f); p2s6=np.array([o for o in J2 if abs(o['s']-.6)<1e-12][0]['p']); m2s6=[o for o in J2 if abs(o['s']-.6)<1e-12][0]['m']
    pts.append(('S20 s=.6',p2s6,.6,2,m2s6))
    vals=[]
    for name,p,s,n,m in pts:
        fm=fast_metrics(p,s,n,m=m,W=tensor_W(s,n),A=adj_count_matrix(n).astype(float)); z=[1-c for c in fm['EC']]
        B2=sum(z)+0.5*sum(x*x for x in z)-fm['target']
        vals.append(dict(name=name,RJ=fm['RJ'],B2=B2,EC=fm['EC'],target=fm['target']))
        print('VAL',name,'RJ',fm['RJ'],'B2',B2)
    out['known_values']=vals
    # P2 LP vertices random
    N,W,A,B,p0=build_face(2); stt=states(2); rng=np.random.default_rng(2301); nvert=1200; vrows=[]; bestRJ=(1e9,None); bestB2=(1e9,None)
    seen=set(); t0=time.time()
    for t in range(nvert):
        c=rng.standard_normal(49); res=linprog(B.T@c,A_ub=-B,b_ub=p0,bounds=[(None,None)]*B.shape[1],method='highs')
        if not res.success: continue
        p=np.maximum(p0+B@res.x,0); p=p/p.sum(); fm=fast_metrics(p,U1,2,W=W,A=A); z=[1-c for c in fm['EC']]
        B2=sum(z)+0.5*sum(x*x for x in z)-fm['target']
        key=tuple(np.round(p,9));
        if key in seen: continue
        seen.add(key); rec=dict(support=int((p>1e-10).sum()),RJ=float(fm['RJ']),B2=float(B2),EC=[float(x) for x in fm['EC']])
        vrows.append(rec)
        if fm['RJ']<bestRJ[0]: bestRJ=(float(fm['RJ']),rec,p.copy())
        if B2<bestB2[0]: bestB2=(float(B2),rec,p.copy())
    out['vertices']=dict(n_trials=nvert,n_unique=len(view) if False else len(vrows),wall=round(time.time()-t0,1),
        min_RJ=bestRJ[0],min_RJ_info=bestRJ[1],min_B2=bestB2[0],min_B2_info=bestB2[1],
        below_p2_RJ=[r for r in vrows if r['RJ']<0.2346965315],below_p2_B2=[r for r in vrows if r['B2']<0.226114669],
        negative_RJ=[r for r in vrows if r['RJ']<=0],negative_B2=[r for r in vrows if r['B2']<=0],
        support_size_hist={str(k):sum(1 for r in vrows if r['support']==k) for k in sorted(set(r['support'] for r in vrows))},
        top20_RJ=sorted(vrows,key=lambda r:r['RJ'])[:20],top20_B2=sorted(vrows,key=lambda r:r['B2'])[:20])
    print('verts unique',len(vrows),'min RJ',bestRJ[0],'min B2',bestB2[0],'below p2',len(out['vertices']['below_p2_RJ']),len(out['vertices']['below_p2_B2']),'neg',len(out['vertices']['negative_RJ']),len(out['vertices']['negative_B2']))
    with open(OUT/'p2_exact_search.json','w') as f: json.dump(out,f,indent=1)
    print('wrote')
if __name__=='__main__': main()
