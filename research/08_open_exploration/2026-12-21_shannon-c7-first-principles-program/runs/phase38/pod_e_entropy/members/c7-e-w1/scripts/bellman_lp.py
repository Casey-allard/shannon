#!/usr/bin/env python3
"""Phase-20: finite prefix-tree Bellman LP / backward harmonic potential for
operators A (C-collisions, R_rep) and B (path probabilities, R_full).
Root is artificial empty prefix; complete block of k=min(3,n) coordinates.
LP: minimize V(root) s.t. V(root)-(1/D) sum w_leaf V(leaf)>=0, V(leaf)>=1.
Minimum root = Eprod/D = exp(-R + n c) for one block (or D^blocks for n6).
Also verifies nonproduct n6 mixture R_full=.11489899 by exact leaf enumeration."""
import sys, os, json, math, itertools, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, csr_matrix
from entropy_lib import tensor_W, OUT, U1, THETA, states, pstar_numpy
c_H=0.0812512110886527/3.0
c_cap=0.0191498317  # RETRACTED Phase19 value; mixture corrected R_full/6=.06720027>c_H

def digits_support(n,p):
    st=states(n); S=[i for i,v in enumerate(p) if v>1e-14]
    coords=np.array([st[i] for i in S],dtype=np.int64)
    return st,S,coords

def row_pairs_vec(xd, coords, p, support, s, n, m):
    support=np.asarray(support,dtype=np.int64)
    diff=(coords - xd[None,:])%7
    allowed=(diff==0)|(diff==1)|(diff==6)
    mask=allowed.all(axis=1)
    ys=support[mask]
    if len(ys)==0: return []
    a=(diff[mask]!=0).sum(axis=1).astype(int)
    py=p[ys]; kvals=py*(s**a)/m
    return [(tuple(int(v) for v in coords[mask][i]),float(kvals[i]),int(a[i]),int(ys[i])) for i in range(len(ys))]

def leaf_weights(p,s,n,m,kind='generic',collect=False):
    st,S,coords=digits_support(n,p); p=p/p.sum(); weightsA=[]; weightsB=[]; E=0.0; leaves=0
    for x in S:
        xd=np.array(st[x]); pairs=row_pairs_vec(xd,coords,p,S,s,n,m)
        pairs=[(yd,k) for yd,k,a,y in pairs]
        E+=p[x]*sum(k*a for _,k,a,_ in row_pairs_vec(xd,coords,p,S,s,n,m))
        px=p[x]
        def rec(ps,depth,prodC,prodq,collect_here):
            nonlocal leaves
            if depth==n:
                leaves+=1
                if collect_here:
                    weightsA.append(px*prodq*prodC); weightsB.append(px*prodq*prodq)
                return px*prodq*prodC, px*prodq*prodq
            groups={}
            for yd,k in ps:
                z=yd[depth]; groups[z]=groups.get(z,0.0)+k
            den=sum(groups.values())
            if den<=1e-300: return 0.0,0.0
            qz={z:v/den for z,v in groups.items()}; C=sum(v*v for v in qz.values())
            sa=0.0; sb=0.0
            for z,v in qz.items():
                sub=[(yd,k) for yd,k in ps if yd[depth]==z]
                ca,cb=rec(sub,depth+1,prodC*C,prodq*v,collect_here)
                sa+=v*ca; sb+=v*v*cb
            return C*sa, sb
        # rec collects via append inside leaf; note recursive returns are unused for sums? they duplicate; use collect
        rec(pairs,0,1.0,1.0,collect)
    return dict(E=E,leaves=leaves,sumA=float(sum(weightsA)) if collect else None,sumB=float(sum(weightsB)) if collect else None,weightsA=weightsA,weightsB=weightsB)

# Faster correct recursive sum + optional leaf collection
def eval_tree(p,s,n,m,collect=False):
    st,S,coords=digits_support(n,p); p=p/p.sum(); wA=[]; wB=[]; E=0.0; leaves=0
    for x in S:
        xd=np.array(st[x]); raw=row_pairs_vec(xd,coords,p,S,s,n,m)
        pairs=[(yd,k) for yd,k,a,y in raw]
        E+=p[x]*sum(k*a for _,k,a,_ in raw)
        px=p[x]
        def rec(ps,depth,prodC,prodq):
            nonlocal leaves
            if depth==n:
                leaves+=1
                if collect:
                    wA.append(px*prodq*prodC); wB.append(px*prodq*prodq)
                return px*prodq*prodC, px*prodq*prodq
            groups={}
            for yd,k in ps:
                z=yd[depth]; groups[z]=groups.get(z,0.0)+k
            den=sum(groups.values())
            if den<=1e-300: return 0.0,0.0
            qz={z:v/den for z,v in groups.items()}; C=sum(v*v for v in qz.values())
            sa=0.0; sb=0.0
            for z,v in qz.items():
                sub=[(yd,k) for yd,k in ps if yd[depth]==z]
                ca,cb=rec(sub,depth+1,prodC*C,prodq*v)
                sa+=v*ca; sb+=v*v*cb
            return C*sa, sb
        # accumulate leaf weight sums from recursion directly instead of lists
        def recsum(ps,depth,prodC,prodq):
            nonlocal leaves
            if depth==n:
                leaves+=1
                return px*prodq*prodC, px*prodq*prodq
            groups={}
            for yd,k in ps:
                z=yd[depth]; groups[z]=groups.get(z,0.0)+k
            den=sum(groups.values())
            if den<=1e-300: return 0.0,0.0
            qz={z:v/den for z,v in groups.items()}; C=sum(v*v for v in qz.values())
            sa=0.0; sb=0.0
            for z,v in qz.items():
                sub=[(yd,k) for yd,k in ps if yd[depth]==z]
                ca,cb=recsum(sub,depth+1,prodC*C,prodq*v)
                sa+=ca; sb+=cb
            return sa,sb
        va,vb=recsum(pairs,0,1.0,1.0)
        # above recursion wrong for collect weights? We use direct leaf recursion for sums in separate pass below if collect.
        if collect:
            def leafwalk(ps,depth,prodC,prodq):
                nonlocal leaves
                if depth==n:
                    wA.append(px*prodq*prodC); wB.append(px*prodq*prodq); return
                groups={}
                for yd,k in ps:
                    z=yd[depth]; groups[z]=groups.get(z,0.0)+k
                den=sum(groups.values())
                if den<=1e-300: return
                qz={z:v/den for z,v in groups.items()}; C=sum(v*v for v in qz.values())
                for z,v in qz.items():
                    sub=[(yd,k) for yd,k in ps if yd[depth]==z]
                    leafwalk(sub,depth+1,prodC*C,prodq*v)
            leafwalk(pairs,0,1.0,1.0)
    if not collect:
        # recompute sums via direct full recursion simpler
        pass
    return E,wA,wB,leaves

def sums_from_tree(p,s,n,m):
    # straightforward collect leaves then sum (memory okay for n<=6 candidates)
    st,S,coords=digits_support(n,p); p=p/p.sum(); sumA=0.0; sumB=0.0; E=0.0; leaves=0
    for x in S:
        xd=np.array(st[x]); raw=row_pairs_vec(xd,coords,p,S,s,n,m); pairs=[(yd,k) for yd,k,a,y in raw]
        E+=p[x]*sum(k*a for _,k,a,_ in raw); px=p[x]
        def walk(ps,depth,prodC,prodq):
            nonlocal sumA,sumB,leaves
            if depth==n:
                leaves+=1; sumA+=px*prodq*prodC; sumB+=px*prodq*prodq; return
            groups={}
            for yd,k in ps:
                z=yd[depth]; groups[z]=groups.get(z,0.0)+k
            den=sum(groups.values())
            if den<=1e-300: return
            qz={z:v/den for z,v in groups.items()}; C=sum(v*v for v in qz.values())
            for z,v in qz.items():
                sub=[(yd,k) for yd,k in ps if yd[depth]==z]
                walk(sub,depth+1,prodC*C,prodq*v)
        walk(pairs,0,1.0,1.0)
    return E,sumA,sumB,leaves

def collect_leaves(p,s,n,m):
    st,S,coords=digits_support(n,p); p=p/p.sum(); wA=[]; wB=[]; E=0.0; leaves=0
    for x in S:
        xd=np.array(st[x]); raw=row_pairs_vec(xd,coords,p,S,s,n,m); pairs=[(yd,k) for yd,k,a,y in raw]
        E+=p[x]*sum(k*a for _,k,a,_ in raw); px=p[x]
        def walk(ps,depth,prodC,prodq):
            nonlocal leaves
            if depth==n:
                leaves+=1; wA.append(px*prodq*prodC); wB.append(px*prodq*prodq); return
            groups={}
            for yd,k in ps:
                z=yd[depth]; groups[z]=groups.get(z,0.0)+k
            den=sum(groups.values())
            if den<=1e-300: return
            qz={z:v/den for z,v in groups.items()}; C=sum(v*v for v in qz.values())
            for z,v in qz.items():
                sub=[(yd,k) for yd,k in ps if yd[depth]==z]
                walk(sub,depth+1,prodC*C,prodq*v)
        walk(pairs,0,1.0,1.0)
    return E,wA,wB,leaves

def solve_lp(weights,D):
    # variables [Vroot, Vleaf_1..Vleaf_L], min Vroot
    L=len(weights); w=np.array(weights,float)
    A=np.zeros((1,L+1)); A[0,0]=-1.0; A[0,1:]=w/D
    c=np.zeros(L+1); c[0]=1.0
    bounds=[(0,None)]+[(1,None)]*L
    res=linprog(c,A_ub=A,b_ub=np.array([0.0]),bounds=bounds,method='highs')
    if not res.success: return None
    V=res.x; slack=A@V # should0; leaf slacks V_leaf-1
    return dict(min_root=float(V[0]),leaves=L,V_root=float(V[0]),V_leaf_min=float(V[1:].min()),V_leaf_max=float(V[1:].max()),V_leaf_mean=float(V[1:].mean()),
                harmonic_root=float(w.sum()/D),diff=float(V[0]-w.sum()/D),root_slack=float(slack[0]),nonconstant=bool(abs(V[0]-1)>1e-9 or V[1:].max()>1+1e-9))

def main():
    u=U1; den=5-u-u*u; p1=np.zeros(7); p1[0]=1/den; p1[1]=p1[2]=(1-u)/den; p1[3]=1/den; p1[5]=(1+u-u*u)/den
    with open(OUT/'n2_minimizers.json') as f: J2=json.load(f)
    p2=np.array([o for o in J2 if abs(o['s']-u)<1e-12][0]['p']); m2=[o for o in J2 if abs(o['s']-u)<1e-12][0]['m']
    p2s6=np.array([o for o in J2 if abs(o['s']-.6)<1e-12][0]['p']); m2s6=[o for o in J2 if abs(o['s']-.6)<1e-12][0]['m']
    S=states(3); Hidx=[i for i,x in enumerate(S) if (x[0]+2*x[1]+3*x[2])%7==0]; pH=np.zeros(343); pH[Hidx]=1/49
    S62=[3,18,20,29,30,34,38,39,43,48,54,57,59,64,67,73,74,98,108,117,118,127,131,132,137,139,140,142,143,152,162,171,176,178,193,194,196,205,207,214,216,218,229,231,240,258,266,268,275,276,278,280,290,292,295,300,302,305,307,310,319,337]
    S65=[10,20,22,23,29,30,34,39,43,45,48,54,57,59,61,64,73,74,79,98,108,117,118,127,131,132,137,139,140,142,152,162,171,172,176,178,193,194,196,205,207,214,216,227,229,231,240,258,266,268,275,276,278,280,281,283,290,292,300,301,302,304,306,319,337]
    def solve_support(n,s,Sl):
        W=tensor_W(s,n); k=len(Sl); M=np.zeros((k+1,k+1)); b=np.zeros(k+1); M[:k,:k]=W[np.ix_(Sl,Sl)]; M[:k,k]=-1; M[k,:k]=1; b[k]=1
        sol=np.linalg.solve(M,b); pp=np.zeros(7**n); pp[Sl]=sol[:k]; return pp,float(sol[k])
    pS62,mS62=solve_support(3,.6,S62); pS65,mS65=solve_support(3,.6,S65)
    pts=[('p1',p1,u,1,THETA**-1),('p1^2',np.kron(p1,p1),u,2,THETA**-2),('p2',p2,u,2,m2),('n2 S20',p2s6,.6,2,m2s6),
         ('p1^3',np.kron(p1,np.kron(p1,p1)),u,3,THETA**-3),('p1xp2',np.kron(p1,p2),u,3,THETA**-1*m2),('H u1',pH,u,3,THETA**-3),('H s=.6',pH,.6,3,179/6125),
         ('uniform n3',np.ones(343)/343,u,3,((1+2*u)/7)**3),('S62',pS62,.6,3,mS62),('S65',pS65,.6,3,mS65),('p*',pstar_numpy(),.6,3,2218112/77998197)]
    out=[]; t0=time.time()
    for name,p,s,n,m in pts:
        print('LP',name,flush=True)
        E,wA,wB,leaves=collect_leaves(p,s,n,m); target=E*math.log(1/s); Lam=E/n
        D=math.exp(-target-n*c_H)
        lpA=solve_lp(wA,D); lpB=solve_lp(wB,D)
        rec=dict(name=name,n=n,s=float(s),m=m,Lambda=Lam,target=target,c=c_H,D=D,E=E,leaves=leaves,
                 EZ=float(sum(wA)),C_full=float(sum(wB)),R_rep=-math.log(sum(wA))-target,R_full=-math.log(sum(wB))-target,
                 LP_A=lpA,LP_B=lpB,harmonic_root_A=math.exp(-(-math.log(sum(wA))-target)+n*c_H),harmonic_root_B=math.exp(-(-math.log(sum(wB))-target)+n*c_H))
        out.append(rec)
        print('  leaves',leaves,'EZ',rec['EZ'],'Cfull',rec['C_full'],'Rrep',rec['R_rep'],'Rfull',rec['R_full'],'LP roots',lpA['min_root'] if lpA else None,lpB['min_root'] if lpB else None,'harmonic',rec['harmonic_root_A'],rec['harmonic_root_B'],flush=True)
    # n6 product/mixture verification and roots
    n6=[]
    pHH=np.kron(pH,pH); mHH=THETA**-6
    Hidx2=[i for i,x in enumerate(states(3)) if (x[0]+2*x[1]+4*x[2])%7==0]
    pH2=np.zeros(343); pH2[Hidx2]=1/49; pH2H2=np.kron(pH2,pH2)
    p_mix=0.8*pHH+0.2*pH2H2; p_mix=p_mix/p_mix.sum()
    for name,p,m in [('HxH n6',pHH,mHH),('nonproduct mix 0.8HxH+0.2H2xH2',p_mix,THETA**-6)]:
        print('N6 exact tree',name,flush=True); t1=time.time()
        E,sumA,sumB,leaves=sums_from_tree(p,u,6,m); target=E*math.log(1/u); Lam=E/6
        Rrep=-math.log(sumA)-target; Rfull=-math.log(sumB)-target
        rec=dict(name=name,n=6,s=float(u),m=m,Lambda=Lam,target=target,E=E,leaves=leaves,EZ=sumA,C_full=sumB,R_rep=Rrep,R_full=Rfull,
                 c_H=c_H,c_cap=c_cap,c_cap_exact=Rfull/6,root_A_cH=math.exp(-Rrep+6*c_H),root_B_cH=math.exp(-Rfull+6*c_H),
                 root_A_cap=math.exp(-Rrep+6*c_cap),root_B_cap=math.exp(-Rfull+6*c_cap),root_A_cap_exact=math.exp(-Rrep+6*(Rfull/6)) if Rfull>0 else None,
                 D_block_cH=math.exp(-3*Lam*math.log(1/u)-3*c_H),D_block_cap=math.exp(-3*Lam*math.log(1/u)-3*c_cap),wall=round(time.time()-t1,1))
        n6.append(rec); print('  done',name,'leaves',leaves,'EZ',sumA,'Cfull',sumB,'Rrep',Rrep,'Rfull',Rfull,'rootB_cH',rec['root_B_cH'],'rootA_cH',rec['root_A_cH'],'cap',Rfull/6,'wall',rec['wall'],flush=True)
    with open(OUT/'bellman_lp.json','w') as f: json.dump(dict(n123=out,n6=n6,c_H=c_H,c_cap=c_cap,total_wall=round(time.time()-t0,1)),f,indent=1)
    print('wrote',OUT/'bellman_lp.json')
if __name__=='__main__': main()
