#!/usr/bin/env python3
"""Phase-32 w1: exact per-level C_i/Y_i distributions, means/variances,
support sizes and sharp mean+variance envelope G(mu,v;L) at n9 best-R2 shear.
Tests L=ln3, per-level L_i=ln(smax_i), and support-class-split envelope."""
import sys, os, json, math, itertools, time
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from phi_collision import phi
from entropy_lib import OUT
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln1u=math.log(1/u)
K=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
Z0=2.4159773526158617

def G(mu,v,L):
    if v<=1e-18: return 0.0
    d=L-mu
    if d<=1e-15: return 0.0
    return float(math.log((d*d*math.exp(v/d)+v*math.exp(-d))/(d*d+v)))

def two_point(mu,v,L):
    if v<=1e-18: return [(1.0,mu)]
    d=L-mu; a=mu-v/d; p=v/(d*d+v)
    return [(1-p,a),(p,L)]

def main():
    t0=time.time()
    # D0 offsets: syndrome Kd=0
    D0=[]
    for off in itertools.product((0,1,-1),repeat=9):
        vec=np.array([0 if x==0 else x for x in off],dtype=np.int64)%7
        s=(K@vec)%7
        if int(s[0])==0 and int(s[1])==0 and int(s[2])==0:
            wt=sum(1 for x in off if x!=0); D0.append((off,u**wt))
    Z=sum(w for d,w in D0)
    atoms=[[] for _ in range(9)]; nodes=[0]*9; EC=np.zeros(9); EL=np.zeros(9); EH=np.zeros(9); EP=np.zeros(9)
    def rec(items,depth,den):
        groups={}
        for d,w in items:
            z=d[depth]; groups[z]=groups.get(z,0.0)+w
        mass=den/Z; q={z:v/den for z,v in groups.items()}
        C=sum(v*v for v in q.values()); Y=-math.log(C); H=-sum(v*math.log(v) for v in q.values() if v>0); ph=phi(C); s=len(groups)
        nodes[depth]+=1; atoms[depth].append((float(mass),float(C),float(Y),int(s)))
        EC[depth]+=mass*C; EL[depth]+=mass*Y; EH[depth]+=mass*H; EP[depth]+=mass*ph
        if depth==8: return
        for z,v in groups.items():
            sub=[(d,w) for d,w in items if d[depth]==z]
            rec(sub,depth+1,v)
    rec(D0,0,Z)
    # E[a] from D0
    Ea=sum(w*sum(1 for x in d if x!=0) for d,w in D0)/Z; target=Ea*ln1u
    levels=[]
    sumG_ln3=0.0; sumG_smax=0.0; sumG_class=0.0; sumG_actual=0.0
    for i in range(9):
        at=atoms[i]; wsum=sum(a[0] for a in at)
        mu=sum(a[0]*a[2] for a in at); ey2=sum(a[0]*a[2]**2 for a in at); v=ey2-mu*mu
        ECi=sum(a[0]*a[1] for a in at); g=mu+math.log(ECi); G3=G(mu,v,math.log(3))
        smax=max(a[3] for a in at); Ls=math.log(smax) if smax>1 else 0.0; Gs=G(mu,v,Ls) if smax>1 else 0.0
        # support classes
        class_info=[]; Gclass=0.0
        for s in [1,2,3]:
            cc=[a for a in at if a[3]==s]; wc=sum(a[0] for a in cc)
            if wc<=0: continue
            mc=sum(a[0]*a[2] for a in cc)/wc; vc=sum(a[0]*(a[2]-mc)**2 for a in cc)/wc
            Lc=math.log(s) if s>1 else 0.0
            gc=G(mc,vc,Lc) if s>1 else 0.0; Gclass+=wc*gc
            class_info.append(dict(s=s,mass=wc,mu=mc,var=vc,L=Lc,G=gc,contribution=wc*gc))
        # group unique C/Y values
        hist={}
        for mass,C,Y,s in at:
            key=(round(C,12),round(Y,12),s); hist[key]=hist.get(key,0.0)+mass
        # two-point check for global L=ln3
        tp=two_point(mu,v,math.log(3)) if v>1e-18 else [(1.0,mu)]
        mean_tp=sum(p*y for p,y in tp); var_tp=sum(p*(y-mean_tp)**2 for p,y in tp); g_tp=mean_tp+math.log(sum(p*math.exp(-y) for p,y in tp))
        levels.append(dict(level=i,nodes=nodes[i],mass_sum=wsum,EC=float(ECi),mu=float(mu),var=float(v),sd=math.sqrt(max(v,0)),EY2=float(ey2),ElnC=float(EL[i]),EH=float(EH[i]),Ephi=float(EP[i]),g_actual=float(g),g_minus_G_ln3=float(g-G3),
                           G_ln3=G3,G_smax_L=Gs,L_smax=Ls,smax=smax,support_counts_unweighted={str(s):sum(1 for a in at if a[3]==s) for s in [1,2,3]},support_mass={str(s):sum(a[0] for a in at if a[3]==s) for s in [1,2,3]},support_classes=class_info,G_class=Gclass,class_shortfall=float(g-Gclass),
                           atoms=[dict(mass=a[0],C=a[1],Y=a[2],s=a[3]) for a in at],hist=[dict(C=k[0],Y=k[1],s=k[2],weight=w) for k,w in sorted(hist.items())],
                           twopoint_mu=mean_tp,twopoint_var=var_tp,twopoint_g=g_tp,twopoint_formula_resid=g_tp-G3))
        sumG_ln3+=G3; sumG_smax+=Gs; sumG_class+=Gclass; sumG_actual+=g
    Ea_total=Ea; target=Ea_total*ln1u
    RJ=float(np.sum(-np.log(EC))-target); R2=float(EL.sum()-target); Rphi=float(EP.sum()-target); HL=float(EH.sum()-target)
    out=dict(K=K.tolist(),D0_size=len(D0),Z=float(Z),Ea=float(Ea_total),target=float(target),EC=EC.tolist(),EL=EL.tolist(),EH=EH.tolist(),Ephi=EP.tolist(),
             R_J=RJ,R2=R2,R_phi=Rphi,HminusL=HL,gap=R2-RJ,sum_g=sumG_actual,
             sumG_Lln3=sumG_ln3,sumG_smax=sumG_smax,sumG_class=sumG_class,
             RJ_plus_Gln3=RJ+sumG_ln3,RJ_plus_Gsmax=RJ+sumG_smax,RJ_plus_Gclass=RJ+sumG_class,
             shortfall_Lln3=RJ+sumG_ln3,shortfall_smax=RJ+sumG_smax,shortfall_class=RJ+sumG_class,
             levels=levels,wall=round(time.time()-t0,3))
    print('D0',len(D0),'Z',Z,'Ea',Ea,'target',target,'RJ',RJ,'R2',R2,'gap',R2-RJ)
    print('sumG ln3',sumG_ln3,'RJ+G',RJ+sumG_ln3,'sumG smax',sumG_smax,'RJ+G',RJ+sumG_smax,'sumG class',sumG_class,'RJ+G',RJ+sumG_class)
    for r in levels: print('lev',r['level'],'nodes',r['nodes'],'EC',round(r['EC'],6),'mu',round(r['mu'],6),'var',round(r['var'],6),'smax',r['smax'],'supportmass',{k:round(v,4) for k,v in r['support_mass'].items()},'g',round(r['g_actual'],6),'G3',round(r['G_ln3'],6),'Gs',round(r['G_smax_L'],6),'Gclass',round(r['G_class'],6))
    with open(OUT/'envelope_n9.json','w') as f: json.dump(out,f,indent=1)
    print('wrote wall',out['wall'])
if __name__=='__main__': main()
