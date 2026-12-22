#!/usr/bin/env python3
"""Phase-25: one-coordinate slices p_a=p(a,.)/w_a at u1; test membership in
P_{n-1} (energy vs theta^{-(n-1)}, KKT residual on/off support, Fourier bad
zeros); compute slice R_J,R2; H line-slice and p2 slices; HxH factored slice."""
import sys, os, json, math, itertools, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, OUT, U1, THETA, states, pstar_numpy
from bellman_lp import digits_support, row_pairs_vec

def rj_r2(p,s):
    p=np.asarray(p,float); p=p/p.sum(); n=int(round(math.log(len(p),7))); st=states(n)
    W=tensor_W(s,n); m=float(p@W@p); S=[i for i,v in enumerate(p) if v>1e-15]; coords=np.array([st[i] for i in S],dtype=np.int64)
    EC=np.zeros(n); EL=np.zeros(n); E=0.0; leaves=0
    for x in S:
        xd=np.array(st[x]); raw=row_pairs_vec(xd,coords,p,S,s,n,m); pairs=[(yd,k) for yd,k,a,y in raw]
        if not pairs: continue
        E+=p[x]*sum(k*a for _,k,a,_ in raw); px=p[x]
        def walk(ps,depth,prodq,Cvals):
            nonlocal EC,EL,leaves
            if depth==n:
                w=px*prodq; leaves+=1
                for i,c in enumerate(Cvals):
                    EC[i]+=w*c; EL[i]+=w*(-math.log(c))
                return
            groups={}
            for yd,k in ps:
                z=yd[depth]; groups[z]=groups.get(z,0.0)+k
            den=sum(groups.values())
            if den<=1e-300: return
            qz={z:v/den for z,v in groups.items()}; C=sum(v*v for v in qz.values())
            for z,v in qz.items():
                sub=[(yd,k) for yd,k in ps if yd[depth]==z]
                walk(sub,depth+1,prodq*v,Cvals+(C,))
        walk(pairs,0,1.0,())
    target=E*math.log(1/s)
    RJ=float(np.sum(-np.log(EC))-target); R2=float(np.sum(EL)-target)
    return dict(n=n,s=float(s),m=m,E=E,target=target,EC=EC.tolist(),EL=EL.tolist(),RJ=RJ,R2=R2,leaves=leaves)

_bad_masks={}
def bad_mask(n):
    if n not in _bad_masks:
        badset={0,1,2,5,6}; mask=np.zeros((7,)*n,bool)
        for idx in itertools.product(range(7),repeat=n):
            if idx!=(0,)*n and all(v in badset for v in idx): mask[idx]=True
        _bad_masks[n]=mask
    return _bad_masks[n]

def face_test(p,s_face=U1):
    p=np.asarray(p,float); p=p/p.sum(); n=int(round(math.log(len(p),7)))
    W=tensor_W(s_face,n); m=THETA**(-n); v=W@p; e=float(p@v); r=v-m; supp=p>1e-11
    hat=np.fft.fftn(p.reshape((7,)*n)); mask=bad_mask(n); babs=np.abs(hat[mask]); maxbad=float(babs.max()) if babs.size else 0.0; cntbad=int(np.sum(babs>1e-9))
    on=r[supp]; off=r[~supp] if np.any(~supp) else np.array([0.0])
    return dict(n=n,s_face=float(s_face),support=int(supp.sum()),energy=e,m_target=float(m),energy_excess=float(e-m),abs_energy_excess=float(abs(e-m)),
                residual_maxabs=float(np.max(np.abs(r))),residual_min=float(r.min()),residual_max=float(r.max()),
                residual_on_support_min=float(on.min()),residual_on_support_max=float(on.max()),residual_off_support_maxabs=float(np.max(np.abs(off))),
                kkt_ineq_ok=bool(on.min()>=-1e-8),max_bad_fourier=maxbad,count_bad_fourier=cntbad,is_face=bool(maxbad<1e-8 and abs(e-m)<1e-8 and np.max(np.abs(r))<1e-8))

def slices_first(p):
    p=np.asarray(p,float); p=p/p.sum(); n=int(round(math.log(len(p),7))); out=[]
    for a in range(7):
        inds=[a*(7**(n-1))+z for z in range(7**(n-1))]
        w=float(p[inds].sum())
        if w<=1e-14: continue
        pa=p[inds]/w
        out.append((a,w,pa))
    return out

def main():
    u=U1; den=5-u-u*u; p1=np.zeros(7); p1[0]=1/den; p1[1]=p1[2]=(1-u)/den; p1[3]=1/den; p1[5]=(1+u-u*u)/den
    with open(OUT/'exact_p2_weights.json') as f: ep=json.load(f); p2=np.zeros(49)
    for rec in ep['weights_exact_Q_u']: p2[rec['index']]=rec['float']
    p2=p2/p2.sum()
    S3=states(3); Hidx=[i for i,x in enumerate(S3) if (x[0]+2*x[1]+3*x[2])%7==0]; pH=np.zeros(343); pH[Hidx]=1/49
    with open(OUT/'n2_minimizers.json') as f: J2=json.load(f); p2s6=np.array([o for o in J2 if abs(o['s']-.6)<1e-12][0]['p']); m2s6=[o for o in J2 if abs(o['s']-.6)<1e-12][0]['m']
    S62=[3,18,20,29,30,34,38,39,43,48,54,57,59,64,67,73,74,98,108,117,118,127,131,132,137,139,140,142,143,152,162,171,176,178,193,194,196,205,207,214,216,218,229,231,240,258,266,268,275,276,278,280,290,292,295,300,302,305,307,310,319,337]
    S65=[10,20,22,23,29,30,34,39,43,45,48,54,57,59,61,64,73,74,79,98,108,117,118,127,131,132,137,139,140,142,152,162,171,172,176,178,193,194,196,205,207,214,216,227,229,231,240,258,266,268,275,276,278,280,281,283,290,292,300,301,302,304,306,319,337]
    # local solve_support
    def solve_support(n,s,Sl):
        W=tensor_W(s,n); k=len(Sl); M=np.zeros((k+1,k+1)); b=np.zeros(k+1); M[:k,:k]=W[np.ix_(Sl,Sl)]; M[:k,k]=-1; M[k,:k]=1; b[k]=1
        sol=np.linalg.solve(M,b); pp=np.zeros(7**n); pp[Sl]=sol[:k]; return pp,float(sol[k])
    pS62,mS62=solve_support(3,.6,S62); pS65,mS65=solve_support(3,.6,S65)
    cands=[('p1',p1,u),('p1^2',np.kron(p1,p1),u),('p2',p2,u),('S20',p2s6,.6),('p1^3',np.kron(p1,np.kron(p1,p1)),u),('p1xp2',np.kron(p1,p2),u),('H u1',pH,u),('H s=.6',pH,.6),('uniform n3',np.ones(343)/343,u),('S62',pS62,.6),('S65',pS65,.6),('p*',pstar_numpy(),.6),('p1^4',np.kron(np.kron(p1,p1),np.kron(p1,p1)),u),('p2^2',np.kron(p2,p2),u),('uniform n2',np.ones(49)/49,u)]
    allrows=[]; t0=time.time()
    for name,p,s in cands:
        n=int(round(math.log(len(p),7)))
        if n==1:
            allrows.append(dict(candidate=name,n=n,s=float(s),no_slices=True,note='n=1: slice is n=0 trivial; parent R_J/R2='+str(rj_r2(p,s)))); continue
        for a,w,pa in slices_first(p):
            ft=face_test(pa,u); rr=rj_r2(pa,s)
            allrows.append(dict(candidate=name,n=n,s=float(s),a=a,mass=w,support=int((pa>1e-11).sum()),face=ft,slice=rr))
        print('done',name,'slices',sum(1 for r in allrows if r['candidate']==name),flush=True)
    # H line-slice exact affine parameterizations for each a
    Hlines=[]
    for a in range(7):
        pts=[]
        for t in range(7):
            x1=(3*a+2*t)%7; x2=t%7; pts.append((x1,x2))
        qa=np.zeros(49)
        for x1,x2 in pts: qa[x1*7+x2]+=1/7
        rr=rj_r2(qa,u); ft=face_test(qa,u)
        Hlines.append(dict(a=a,points_xy=pts,w=1/7,face=ft,slice=rr))
    # HxH special first-coordinate slices q_a (n2 line) tensor H (n3)
    RH=rj_r2(pH,u); Hvals=dict(RJ=RH['RJ'],R2=RH['R2'],EC=RH['EC'],target=RH['target'])
    HxH=[]
    with open(OUT/'exact_p2_weights.json') as f: pass
    q0=np.zeros(49)
    for x1,x2 in [(3*a+2*t,a*0) for a in range(7) for t in range(7)]: pass
    for a in range(7):
        qa=np.zeros(49)
        for t in range(7):
            x1=(3*a+2*t)%7; x2=t%7; qa[x1*7+x2]=1/7
        rq=rj_r2(qa,u); ftq=face_test(qa,u)
        # factored n5 slice: energy factor
        e5=ftq['energy']*THETA**(-3); m5=THETA**(-5)
        resmax=THETA**(-3)*ftq['residual_maxabs']
        # bad Fourier of product = bad of qa times zero Fourier of H (=1/49)
        maxbad=ftq['max_bad_fourier']*(1/49); cntbad=ftq['count_bad_fourier']
        facface=bool(ftq['is_face'])
        HxH.append(dict(a=a,mass=1/7,support=7*49,energy=e5,m_target=m5,energy_excess=e5-m5,residual_maxabs=resmax,residual_on_support_min=THETA**(-3)*ftq['residual_on_support_min'],residual_on_support_max=THETA**(-3)*ftq['residual_on_support_max'],max_bad_fourier=maxbad,count_bad_fourier=cntbad,is_face=facface,
                        slice=dict(RJ=rq['RJ']+Hvals['RJ'],R2=rq['R2']+Hvals['R2'],EC=rq['EC']+Hvals['EC'],target=rq['target']+Hvals['target'])))
        print('HxH slice',a,'face',facface,'energy excess',e5-m5,'RJ',rq['RJ']+Hvals['RJ'],flush=True)
    out=dict(rows=allrows,H_line_slices=Hlines,H_values=Hvals,HxH_slices=HxH,u1=U1,theta=THETA,total_wall=round(time.time()-t0,1),
             face_criterion='P_{n-1}=kerR_{n-1} cap Delta: W^{n-1}p=theta^{-(n-1)}1 all states; bad Fourier frequencies coords in {0,1,2,5,6} excluding zero must vanish')
    with open(OUT/'slice_study.json','w') as f: json.dump(out,f,indent=1)
    # compact summary print
    from collections import defaultdict
    grp=defaultdict(list)
    for r in allrows: grp[r['candidate']].append(r)
    for name,rows in grp.items():
        if rows and 'face' in rows[0]:
            print('SUMMARY',name,'nsl',len(rows),'facecount',sum(1 for r in rows if r['face']['is_face']),'energy excess range',min(r['face']['energy_excess'] for r in rows),max(r['face']['energy_excess'] for r in rows),'R_J range',min(r['slice']['RJ'] for r in rows),max(r['slice']['RJ'] for r in rows),'maxbadmax',max(r['face']['max_bad_fourier'] for r in rows))
    print('wrote')
if __name__=='__main__': main()
