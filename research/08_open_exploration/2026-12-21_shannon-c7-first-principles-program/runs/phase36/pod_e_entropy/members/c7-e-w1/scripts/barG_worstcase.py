#!/usr/bin/env python3
"""Phase-33 w1: actual support-conditioned barG at n9 levels from Phase32
atoms, and distribution-free worst-case barG over admissible support<=3
Y distributions with same global first three moments. Explicit adversary:
all prefixes support size3, Gauss two-point distribution matching moments;
barG collapses to base G2."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from entropy_lib import OUT
import numpy as np
u=0.5549581320873712; theta=7/(1+2*u)
def G(mu,v,L):
    if v<=1e-18: return 0.0
    d=L-mu
    if d<=1e-15: return 0.0
    return float(math.log((d*d*math.exp(v/d)+v*math.exp(-d))/(d*d+v)))

def moments(at):
    w=np.array([a['mass'] for a in at]); y=np.array([a['Y'] for a in at])
    m1=float(w@y); m2=float(w@y**2); m3=float(w@y**3); mu=m1; v=m2-m1*m1
    return mu,v,m2,m3

def gauss2(mu,v,m2,m3):
    # orthogonal degree2 y^2+alpha y+beta: alpha*m1+beta*m0=-m2; alpha*m2+beta*m1=-m3
    A=np.array([[mu,1.0],[m2,mu]]); b=np.array([-m2,-m3]); alpha,beta=np.linalg.solve(A,b)
    disc=alpha*alpha-4*beta
    if disc<0: disc=0.0
    y1=(-alpha-math.sqrt(disc))/2; y2=(-alpha+math.sqrt(disc))/2
    w1=(y2-mu)/(y2-y1) if abs(y2-y1)>1e-15 else 0.5
    w2=1-w1
    nodes=[(w1,y1),(w2,y2)]
    mean=sum(w*y for w,y in nodes); var=sum(w*(y-mean)**2 for w,y in nodes); m3q=sum(w*y**3 for w,y in nodes)
    return nodes,dict(mean=mean,var=var,m3=m3q,res_mean=mean-mu,res_var=var-v,res_m3=m3q-m3)

def main():
    with open(OUT/'envelope_n9.json') as f: env=json.load(f)
    rows=[]; sum_actual_barG=0.0; sum_G2=0.0; sum_adv_barG=0.0
    for lev in env['levels']:
        i=lev['level']; at=lev['atoms']; mu,v,m2,m3=moments(at); L=math.log(3)
        G2=G(mu,v,L) if v>1e-18 else 0.0
        # actual support classes
        classes=[]; term=0.0
        for s in [1,2,3]:
            cc=[a for a in at if a['s']==s]; wc=sum(a['mass'] for a in cc)
            if wc<=0: continue
            mc=sum(a['mass']*a['Y'] for a in cc)/wc; vc=sum(a['mass']*(a['Y']-mc)**2 for a in cc)/wc
            Lc=math.log(s) if s>1 else 0.0
            Gc=G(mc,vc,Lc) if (s>1 and vc>1e-18) else 0.0
            classes.append(dict(s=s,mass=wc,mu=mc,var=vc,G=Gc,exp_term=wc*math.exp(Gc-mc)))
            term+=wc*math.exp(Gc-mc)
        barG_actual=mu+math.log(term)
        # adversary: all mass tagged support3; explicit Gauss2 matching m1,m2,m3 (or degenerate)
        if v<=1e-18:
            if mu>1e-15:
                nodes=[(1.0,mu)]; quad={'mean':mu,'var':0.0,'m3':mu**3,'res_mean':0.0,'res_var':0.0,'res_m3':0.0}; feasible3=True
            else:
                nodes=[(1.0,0.0)]; quad={'mean':0.0,'var':0.0,'m3':0.0,'res_mean':0.0,'res_var':0.0,'res_m3':0.0}; feasible3=False
        else:
            nodes,quad=gauss2(mu,v,m2,m3); feasible3=all(y>=-1e-12 and y<=L+1e-12 for w,y in nodes)
        # all-class3 barG: class mass1, conditional mu,v=global, G_s=G2, term=exp(G2-mu)
        barG_adv=mu+math.log(math.exp(G2-mu)) if G2>0 else 0.0
        # actual g of adversarial two-point quadrature
        g_quad=quad['mean']+math.log(sum(w*math.exp(-y) for w,y in nodes))
        rows.append(dict(level=i,mu=mu,var=v,m2=m2,m3=m3,central3=m3-3*mu*m2+2*mu**3,G2=G2,barG_actual=barG_actual,actual_minus_barG=lev['g_actual']-barG_actual,g_actual=lev['g_actual'],classes=classes,
                         adversarial_nodes=[[float(w),float(y)] for w,y in nodes],adversarial_all_support3=feasible3,quad_residuals=quad,adversarial_g=float(g_quad),barG_worst=float(barG_adv)))
        sum_actual_barG+=barG_actual; sum_G2+=G2; sum_adv_barG+=barG_adv
        print('level',i,'mu',round(mu,6),'v',round(v,7),'G2',round(G2,9),'barG_actual',round(barG_actual,9),'barG_worst',round(barG_adv,9),'nodes',[(round(w,5),round(y,6)) for w,y in nodes],'feas3',feasible3,'quad_res',quad['res_m3'])
    out=dict(rows=rows,sum_G2=sum_G2,sum_barG_actual=sum_actual_barG,sum_barG_worst=sum_adv_barG,
             R_J=env['R_J'],R2=env['R2'],sum_g=env['sum_g'],RJ_plus_G2=env['R_J']+sum_G2,RJ_plus_barG_actual=env['R_J']+sum_actual_barG,RJ_plus_barG_worst=env['R_J']+sum_adv_barG,
             shortfall_G2=-env['R_J']-sum_G2,shortfall_barG_actual=-env['R_J']-sum_actual_barG,shortfall_barG_worst=-env['R_J']-sum_adv_barG,
             note='Adversary tags all prefixes support size3; barG uses only class conditional mu,v; any Y in (0,ln3] realizable by q on3 symbols. Gauss2 nodes match global m1,m2,m3; barG_worst=G2 independent of m3. Actual barG is crystal-specific and positive .0271107; distribution-free worst-case is G2 .0198785 < -RJ .02082257.')
    with open(OUT/'barG_worstcase.json','w') as f: json.dump(out,f,indent=1)
    print('SUMS G2',sum_G2,'barG_actual',sum_actual_barG,'barG_worst',sum_adv_barG,'-RJ',-env['R_J'])
    print('RJ+G2',env['R_J']+sum_G2,'RJ+barGactual',env['R_J']+sum_actual_barG,'RJ+barGworst',env['R_J']+sum_adv_barG)
if __name__=='__main__': main()
