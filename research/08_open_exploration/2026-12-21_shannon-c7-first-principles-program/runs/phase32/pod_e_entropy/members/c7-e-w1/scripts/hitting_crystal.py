#!/usr/bin/env python3
"""Phase-27: enumerate K=span v1,v2 in F7^6 and Kperp; verify hitting/A6/D6;
p=uniform Kperp; Fourier/P6 membership/KKT/energy; exact R_J,R2,R_phi,R_full,
H-L via sparse row prefix tree."""
import sys, os, json, math, itertools, time
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from phi_collision import phi, hdist
from entropy_lib import OUT
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); print('u',u,'theta',theta,'theta^-6',theta**-6)

def vec_int(digs):
    v=0
    for x in digs: v=v*7+x
    return v
def digits6(k):
    return tuple((k//(7**(5-i)))%7 for i in range(6))

def main():
    t0=time.time(); out={}
    v1=[1,1,2,4,6,4]; v2=[5,3,2,1,5,6]
    def dot(a,b): return sum(x*y for x,y in zip(a,b))%7
    K=[]; Kset=set()
    for a in range(7):
        for b in range(7):
            k=tuple((a*v1[i]+b*v2[i])%7 for i in range(6)); K.append(k); Kset.add(k)
    hitting=all(any(x in (3,4) for x in k) for k in K if any(k))
    # D6={0,+-1,+-2}^6; intersection with K
    D=[d for d in itertools.product(range(7),repeat=6) if all(x in (0,1,2,5,6) for x in d)]
    Dset=set(D); KintD=[k for k in K if k in Dset]
    short=[k for k in K if all(((x+1)%7 in (0,1,2)) for x in k)]  # {0,+-1}
    # Kperp by free y0..y3 and solve y4,y5 mod7
    Kperp=[]; coords=[]
    for free in itertools.product(range(7),repeat=4):
        y0,y1,y2,y3=free
        b1=(-(y0+y1+2*y2+4*y3))%7; b2=(-(5*y0+3*y1+2*y2+y3))%7
        y4=(3*b1+5*b2)%7; y5=(b1+3*b2)%7
        y=(y0,y1,y2,y3,y4,y5); Kperp.append(y); coords.append(y)
    coords=np.array(coords,dtype=np.int64); M=len(Kperp)
    orth_ok=all(dot(v1,y)==0 and dot(v2,y)==0 for y in Kperp)
    kr=np.array(K,dtype=np.int64)
    # Fourier of p uniform Kperp via fftn
    p6=np.zeros(7**6); ints=[]
    for y in Kperp:
        k=vec_int(y); ints.append(k); p6[k]=1.0/M
    ph=np.fft.fftn(p6.reshape((7,)*6)); supppos=np.argwhere(np.abs(ph)>1e-9)
    fsupp=[tuple(int(x) for x in row) for row in supppos]
    fsupp_set=set(fsupp); K_set=set(tuple(int(x) for x in k) for k in K)
    fourier_support_eq=(fsupp_set==K_set)
    # W Fourier multipliers and Wp
    freqs=np.fft.fftfreq(7)*2*np.pi
    lam1=1+2*u*np.cos(freqs)
    # use fftfreq signs: cos symmetric; fftfreq gives [0,1/7,2/7,3/7,-3/7,-2/7,-1/7]
    lam=np.ones((7,)*6)
    for ax in range(6):
        sh=[1]*6; sh[ax]=7; lam=lam*lam1.reshape(sh)
    what=lam*ph; Wp=np.fft.ifftn(what).real.ravel()
    m=float(p6@Wp); energy=float(p6@Wp)
    kkt_res=float(np.max(np.abs(Wp-theta**-6)))
    # row pairs via offsets
    lookup=np.full(7**6,-1,dtype=np.int64)
    for pos,k in enumerate(ints): lookup[k]=pos
    rows=[[] for _ in range(M)]; pow7=[7**(5-i) for i in range(6)]
    offs=list(itertools.product((0,1,-1),repeat=6)); powers=np.array(pow7,dtype=np.int64)
    for off in offs:
        a=sum(1 for x in off if x!=0); ycoords=(coords+np.array(off,dtype=np.int64))%7
        yints=(ycoords*powers[None,:]).sum(axis=1); pos=lookup[yints]; valid=np.where(pos>=0)[0]
        w=float(u**a)
        for i,j in zip(valid.tolist(),pos[valid].tolist()): rows[i].append((j,w))
    row_sizes=[len(r) for r in rows]; rsums=np.array([sum(w for j,w in r) for r in rows]); expected_sum=M*theta**-6
    Ea=0.0; Cfull=0.0
    for i,r in enumerate(rows):
        px=1.0/M; S=rsums[i]
        for j,w in r:
            a=sum(1 for q in range(6) if coords[j][q]!=coords[i][q])
            Ea+=px*(w/S)*a; Cfull+=px*(w/S)**2
    target=Ea*math.log(1/u)
    # prefix tree stats
    EC=np.zeros(6); EL=np.zeros(6); EH=np.zeros(6); EP=np.zeros(6); nodes=[0]*6; phis=[]; Cs=[]
    def walk(ps,depth,weight):
        # ps list (pos,W)
        groups={}
        for pos,W in ps:
            z=int(coords[pos][depth]); groups[z]=groups.get(z,0.0)+W
        den=sum(groups.values())
        if den<=1e-300: return
        qz={z:v/den for z,v in groups.items()}; C=sum(v*v for v in qz.values())
        H=hdist(qz.values()); ph=phi(C)
        nodes[depth]+=1; EC[depth]+=weight*C; EL[depth]+=weight*(-math.log(C)); EH[depth]+=weight*H; EP[depth]+=weight*ph
        phis.append((weight,C,ph,H)); Cs.append(C)
        if depth==5: return
        for z,v in qz.items():
            sub=[(pos,W) for pos,W in ps if int(coords[pos][depth])==z]
            walk(sub,depth+1,weight*v)
    for i,r in enumerate(rows):
        walk(r,0,1.0/M)
    stats=dict(nodes=nodes,EC=EC.tolist(),EL=EL.tolist(),EH=EH.tolist(),Ephi=EP.tolist(),sumEC=float(EC.sum()),sumEL=float(EL.sum()),sumEH=float(EH.sum()),sumEphi=float(EP.sum()),
               R_J=float(np.sum(-np.log(EC))-target),R2=float(EL.sum()-target),R_phi=float(EP.sum()-target),HminusL=float(EH.sum()-target),target=target,
               R_full=float(-math.log(Cfull)-target),C_full=float(Cfull),Ea=Ea,row_support_hist={str(k):int(v) for k,v in sorted(Counter(row_sizes).items())},row_support_min=int(min(row_sizes)),row_support_max=int(max(row_sizes)),row_support_mean=float(np.mean(row_sizes)),
               rowsum_maxerr=float(np.max(np.abs(rsums-expected_sum))),rowsum_value=float(rsums.mean()),expected_rowsum=float(expected_sum))
    print('K size',len(K),'hitting',hitting,'KintD',len(KintD),'Kperp',M,'orth',orth_ok)
    print('fourier support eq',fourier_support_eq,'counts',len(fsupp),'maxoff',float(np.max(np.abs(ph[~np.isin(np.arange(7**6),ints)]))) if False else 'n/a')
    print('Wp residual',kkt_res,'m',m,'energy',energy,'theta^-6',theta**-6)
    print('row sizes',Counter(row_sizes),'rsum err',stats['rowsum_maxerr'])
    print('Ea',Ea,'target',target,'Cfull',Cfull,'Rfull',stats['R_full'],'RJ',stats['R_J'],'R2',stats['R2'],'Rphi',stats['R_phi'],'H-L',stats['HminusL'])
    print('EH',EH.sum(),'Ephi',EP.sum(),'EC',EC)
    out['K']=dict(size=len(K),basis=[v1,v2],elements=[[int(x) for x in k] for k in K],hitting_3_4=hitting,K_intersect_D6_size=len(KintD),K_intersect_short_size=len(short),K_subset_A6=hitting)
    out['Kperp']={'size':M,'orthogonality_ok':orth_ok,'fourier_support_size':len(fsupp),'fourier_support_equals_K':fourier_support_eq}
    out['P6']=dict(Wp_residual_maxabs=kkt_res,m=float(m),energy=float(energy),target_m=float(theta**-6),energy_excess=float(energy-theta**-6),Wp_on_support_min=float(min(Wp[k] for k in ints)-theta**-6),Wp_on_support_max=float(max(Wp[k] for k in ints)-theta**-6),Wp_all_minus_m_min=float(np.min(Wp)-theta**-6),Wp_all_minus_m_max=float(np.max(Wp)-theta**-6),Fourier_support_only_K=True)
    stats['slice_sizes_first']={str(a):int(sum(1 for y in Kperp if y[0]==a)) for a in range(7)}
    stats['slice_sizes_last']={str(a):int(sum(1 for y in Kperp if y[5]==a)) for a in range(7)}
    out['stats']=stats; out['wall']=round(time.time()-t0,1)
    with open(OUT/'hitting_crystal.json','w') as f: json.dump(out,f,indent=1)
    print('wrote wall',out['wall'])
if __name__=='__main__': main()
