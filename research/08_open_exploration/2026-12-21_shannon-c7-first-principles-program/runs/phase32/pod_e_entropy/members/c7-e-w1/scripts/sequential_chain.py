#!/usr/bin/env python3
"""Phase-14: exact sequential conditional rows q_i(y_i|x,y_<i), collisions C_i,
entropies H(q_i), scalar phi(C_i), chain rule H-L=sum E H(q_i)-n Lambda ln(1/s),
R_phi=sum E phi(C_i)-n Lambda ln(1/s)."""
import sys, os, json, math, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, features, OUT, U1, THETA, states, pstar_numpy
from phi_collision import phi, hdist, collision

def sequential_stats(name,p,s,n,m=None,kind=''):
    p=np.asarray(p,float); p=p/p.sum(); st=states(n)
    if m is None: m=float(p@tensor_W(s,n)@p)
    S=[i for i,v in enumerate(p) if v>1e-14]
    EC=[0.0]*n; EH=[0.0]*n; EP=[0.0]*n; ER=[0.0]*n; Cmin=[1.0]*n; Cmax=[0.0]*n
    prefix_counts=[0]*n; E=0.0; rowsum_err=0.0; EZ=0.0; candidate=0.0
    for x in S:
        xd=st[x]; px=p[x]; pairs=[]
        for off in itertools.product((0,1,-1),repeat=n):
            yd=tuple((xd[i]+off[i])%7 for i in range(n)); y=0
            for v in yd: y=y*7+v
            py=p[y]
            if py<=1e-14: continue
            a=sum(1 for o in off if o!=0)
            k=py*(s**a)/m
            pairs.append((yd,k,a))
            E+=px*k*a
        rowsum_err=max(rowsum_err,abs(sum(k for _,k,_ in pairs)-1.0))
        candidate += px*sum(k*k for _,k,_ in pairs)
        Cm={}
        # groups for each level i
        for i in range(n):
            groups={}
            for yd,k,a in pairs:
                key=yd[:i]; z=yd[i]
                arr=groups.get(key)
                if arr is None: arr=[0.0]*7; groups[key]=arr
                arr[z]+=k
            for key,arr in groups.items():
                den=sum(arr)
                if den<=1e-16: continue
                vec=[v/den for v in arr]
                C=collision(vec); H=hdist(vec); ph=phi(C); w=px*den; Cm[(i,key)]=C
                EC[i]+=w*C; EH[i]+=w*H; EP[i]+=w*ph; ER[i]+=w*(-math.log(C)) if C>1e-300 else 0.0
                if w>1e-16:
                    if C<Cmin[i]: Cmin[i]=C
                    if C>Cmax[i]: Cmax[i]=C
                prefix_counts[i]+=1
        for yd,k,a in pairs:
            prod=1.0
            for i in range(n): prod*=Cm[(i,yd[:i])]
            EZ+=px*k*prod
    Hp=float(-(p[p>1e-300]*np.log(p[p>1e-300])).sum()); L=-math.log(m); gap=Hp-L
    EHtot=sum(EH); EPtot=sum(EP); ERtot=sum(ER); target=E*math.log(1/s); Lambda=E/n; Rrep=-math.log(EZ)-target
    return dict(name=name,n=n,s=float(s),kind=kind,m=m,H=Hp,L=L,gap=Hp-L,Delta=gap/n,Lambda=Lambda,E=E,Eq_a=E,EZ=EZ,candidate=candidate,candidate_minus_EZ=candidate-EZ,Rrep=Rrep,R2_minus_Rrep=ERtot-target-Rrep,jensen_identity_res=ERtot-(-math.log(EZ))-(ERtot+math.log(EZ)),
                EC_levels=EC,EH_levels=EH,Ephi_levels=EP,ER2_levels=ER,Cmin=Cmin,Cmax=Cmax,
                EH=EHtot,Ephi=EPtot,ER2=ERtot,target=target,Rphi=EPtot-target,R2=ERtot-target,gap_minus_target=gap-target,
                loss=EHtot-EPtot,rowsum_err=rowsum_err,prefix_counts=prefix_counts,
                identity_err=abs((EHtot-target)-gap),Rphi_minus_gap_minus_loss=abs((EPtot-target)-((gap)-(EHtot-EPtot))))

def hlist(vals):
    return [float(x) for x in vals]

def main():
    with open(OUT/'n2_minimizers.json') as f: J2=json.load(f)
    with open(OUT/'n3_minimizers.json') as f: J3=json.load(f)
    with open(OUT/'n1_exact.json') as f: J1=json.load(f)
    u=U1; den=5-u-u*u; p1=np.zeros(7); p1[0]=1/den; p1[1]=p1[2]=(1-u)/den; p1[3]=1/den; p1[5]=(1+u-u*u)/den
    p2=np.array([o for o in J2 if abs(o['s']-u)<1e-12][0]['p']); m2=[o for o in J2 if abs(o['s']-u)<1e-12][0]['m']
    p2s6=np.array([o for o in J2 if abs(o['s']-.6)<1e-12][0]['p']); m2s6=[o for o in J2 if abs(o['s']-.6)<1e-12][0]['m']
    S=states(3); Hidx=[i for i,x in enumerate(S) if (x[0]+2*x[1]+3*x[2])%7==0]; pH=np.zeros(343); pH[Hidx]=1/49
    S62=[3,18,20,29,30,34,38,39,43,48,54,57,59,64,67,73,74,98,108,117,118,127,131,132,137,139,140,142,143,152,162,171,176,178,193,194,196,205,207,214,216,218,229,231,240,258,266,268,275,276,278,280,290,292,295,300,302,305,307,310,319,337]
    S65=[10,20,22,23,29,30,34,39,43,45,48,54,57,59,61,64,73,74,79,98,108,117,118,127,131,132,137,139,140,142,152,162,171,172,176,178,193,194,196,205,207,214,216,227,229,231,240,258,266,268,275,276,278,280,281,283,290,292,300,301,302,304,306,319,337]
    def solve_support(n,s,Sl):
        W=tensor_W(s,n); k=len(Sl); M=np.zeros((k+1,k+1)); b=np.zeros(k+1); M[:k,:k]=W[np.ix_(Sl,Sl)]; M[:k,k]=-1; M[k,:k]=1; b[k]=1
        sol=np.linalg.solve(M,b); pp=np.zeros(7**n); pp[Sl]=sol[:k]; return pp,float(sol[k])
    pS62,mS62=solve_support(3,.6,S62); pS65,mS65=solve_support(3,.6,S65)
    # S20 n2 s=.6 support from stored p
    pS20=p2s6; mS20=m2s6
    rows=[]
    # n1
    rows.append(sequential_stats('p1',p1,u,1,m=THETA**-1,kind='face vertex'))
    rows.append(sequential_stats('uniform n1',np.ones(7)/7,u,1,m=(1+2*u)/7,kind='u1 uniform global'))
    # n2
    rows.append(sequential_stats('p1^2',np.kron(p1,p1),u,2,m=THETA**-2,kind='product u1'))
    rows.append(sequential_stats('p2',p2,u,2,m=m2,kind='face vertex'))
    rows.append(sequential_stats('uniform n2',np.ones(49)/49,u,2,m=((1+2*u)/7)**2,kind='u1 uniform global'))
    rows.append(sequential_stats('p1s6',np.array([float(r['weights'].get(str(i),[0,1])[0])/float(r['weights'].get(str(i),[0,1])[1]) for i in range(7)]) if False else p1,u,1,m=THETA**-1,kind='placeholder'))
    rows.pop() # remove placeholder, n1 only u1 p1 used
    # n3
    rows.append(sequential_stats('p1^3',np.kron(p1,np.kron(p1,p1)),u,3,m=THETA**-3,kind='product u1'))
    rows.append(sequential_stats('p1xp2',np.kron(p1,p2),u,3,m=(THETA**-1)*m2,kind='product u1'))
    rows.append(sequential_stats('p2xp1',np.kron(p2,p1),u,3,m=(THETA**-1)*m2,kind='product u1'))
    rows.append(sequential_stats('H u1',pH,u,3,m=THETA**-3,kind='global u1 hyperplane'))
    rows.append(sequential_stats('H s=.6',pH,.6,3,m=179/6125,kind='KKT/SOSC non-global'))
    rows.append(sequential_stats('uniform n3',np.ones(343)/343,u,3,m=((1+2*u)/7)**3,kind='u1 uniform global'))
    rows.append(sequential_stats('S62',pS62,.6,3,m=mS62,kind='local KKT'))
    rows.append(sequential_stats('S65',pS65,.6,3,m=mS65,kind='local KKT'))
    rows.append(sequential_stats('p*',pstar_numpy(),.6,3,m=2218112/77998197,kind='global candidate'))
    rows.append(sequential_stats('n2 S20 s=.6',pS20,.6,2,m=mS20,kind='global candidate'))
    # n4 products
    p1_4=np.kron(np.kron(p1,p1),np.kron(p1,p1))
    rows.append(sequential_stats('p1^4',p1_4,u,4,m=THETA**-4,kind='product u1'))
    rows.append(sequential_stats('p2^2',np.kron(p2,p2),u,4,m=m2*m2,kind='product u1'))
    rows.append(sequential_stats('p1^2 x p2',np.kron(np.kron(p1,p1),p2),u,4,m=(THETA**-2)*m2,kind='product u1'))
    rows.append(sequential_stats('p1 x p2 x p1',np.kron(np.kron(p1,p2),p1),u,4,m=(THETA**-1)*m2*(THETA**-1),kind='product u1'))
    # save
    with open(OUT/'sequential_chain.json','w') as f: json.dump(dict(rows=rows,note='Sequential conditional rows under K_x(y); C_i=collision of 7-symbol q_i; phi(C)=minimum 7-symbol entropy at collision C. EH=sum E H(q_i), Ephi=sum E phi(C_i), target=nLambda ln(1/s)=E_q[a]ln(1/s); Rphi=Ephi-target; loss=EH-Ephi.'),f,indent=1)
    for r in rows:
        print('%-17s n%d s%.3f Rphi=%+.6f Ephi=%.6f target=%.6f EH=%.6f gap=%.6f loss=%.6f EC=%s Cmin=%s Cmax=%s ident_err=%.2e'%(r['name'],r['n'],r['s'],r['Rphi'],r['Ephi'],r['target'],r['EH'],r['gap'],r['loss'],hlist(r['EC_levels']),hlist(r['Cmin']),hlist(r['Cmax']),r['identity_err']))
if __name__=='__main__': main()
