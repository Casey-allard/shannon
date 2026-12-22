#!/usr/bin/env python3
"""Phase 31 (c7-e-w3): H-periodic p_q on n9 best-R2 K; quotient reduction, syndrome weights, vertex baseline."""
import itertools,json,math
from pathlib import Path
from collections import defaultdict
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
P=7; n=9; u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log; ln1u=math.log(1/u)
R=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
box=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int64)
syn=(box@R.T)%7
Z=defaultdict(float); cnt=defaultdict(int); offsets=defaultdict(list)
for row,s in zip(box,syn):
    t=tuple(int(x) for x in s); wt=sum(1 for x in row if x!=0); w=u**wt
    Z[t]+=w; cnt[t]+=1; offsets[t].append((tuple(int(1 if x==1 else (-1 if x==6 else 0)) for x in row),w,wt))
Zvals=list(Z.values()); print("syndromes",len(Z),"Z min/max",min(Zvals),max(Zvals),"count min/max",min(cnt.values()),max(cnt.values()))
print("Z0",Z[(0,0,0)],"|H|theta^-9",7**6*theta**-9,"Z0*343",Z[(0,0,0)]*343,"(1+2u)^9",(1+2*u)**9)
# baseline q=delta_0: row weights mu_0 over D0 (syndrome0 offsets); trie
def phi(C):
    C=float(C)
    if C>=1-1e-15:return 0.0
    if C<=1/7+1e-15:return math.log(7)
    best=1e9
    for mm in range(1,8):
        if C<1.0/mm-1e-12:continue
        for k in range(1,mm):
            d2=(C-1/mm)*mm/(k*(mm-k))
            if d2<-1e-14:continue
            dl=math.sqrt(max(d2,0.0)); aa=1/mm-k*dl/mm; b=aa+dl
            if aa<-1e-12:continue
            aa=max(aa,0.0)
            H=-k*(b*math.log(b) if b>0 else 0.0)-(mm-k)*(aa*math.log(aa) if aa>0 else 0.0)
            if H<best:best=H
    return best
def evaluate_offsets(off):
    # off list (d,w,wt), weights normalized by Z0
    D=[(d,w/Z[(0,0,0)],wt) for d,w,wt in off]; Ea=sum(a*w for d,w,a in D); target=Ea*ln1u
    Pi=[]; Eneg=[]; Ephi=[]
    for i in range(n):
        groups=defaultdict(lambda: defaultdict(float))
        for d,w,a in D: groups[d[:i]][d[i]]+=w
        Ei=neg=ph=0.0
        for pref,mp in groups.items():
            wp=sum(mp.values()); C=sum((v/wp)**2 for v in mp.values())
            Ei+=wp*C; neg+=wp*(-ln(C)); ph+=wp*phi(C)
        Pi.append(Ei); Eneg.append(neg); Ephi.append(ph)
    return dict(R_J=sum(-ln(x) for x in Pi)-target,R2=sum(Eneg)-target,R_phi=sum(Ephi)-target,Ea=Ea,target=target,EC=Pi,Eneg=Eneg,Ephi=Ephi,D_size=len(D))
base=evaluate_offsets(offsets[(0,0,0)])
print("vertex baseline",base["R2"],base["R_phi"],base["R_J"],"Ea",base["Ea"],"D",base["D_size"])
# uniform q formula R2=Rphi=9*uniform n1 value .70359941.. (also H(q)+HL minus etc); report known
out=dict(K_rows=R.tolist(),syndrome_count=len(Z),syndrome_weight_min=min(Zvals),syndrome_weight_max=max(Zvals),syndrome_count_offsets_min=min(cnt.values()),syndrome_count_offsets_max=max(cnt.values()),Z0=Z[(0,0,0)],Z0_times343=Z[(0,0,0)]*343,sum_total=(1+2*u)**9,
         vertex_baseline=base,
         theory=dict(fourier="p_q(x)=q(Kx)/|H|, H=Kperp, |H|=7^6. For h in H, character k·h trivial iff k in Hperp=K; so Fourier support p_q subset K. Nonzero k in K hits{3,4}; W^{tensor9} eigenvalue product zero; constant mode gives Wp=theta^-9 1. Thus p_q in P9 for every q; energy theta^-9; KKT equality.",
                     quotient="Offsets d in box {0,+-1}^9 (3^9=19683). Syndrome t=Kd in F7^3; per-syndrome total weight W(t)=sum_{d:Kd=t}W_d is constant across all343 t (=Z0=2.41597735261586=|H|theta^-9), although counts vary39-65. Row at X=x syndrome s has P(Y=x+d|s)=q(s+Kd)W_d/Z0. X syndrome distribution q(s). Correct average: for each s compute collision trie with offset weights q(s+t)W_d/Z0, then average E[-lnC_i],Ephi,Ea over s weighted q(s). Single trie using q(Kd)W_d/Z0 is valid only at s=0 (or q uniform/translation-invariant); it is NOT the row law for general q.",
                     vertices="q=delta_s: p uniform on affine coset s+H; all343 vertices are translates, W translation-invariant => same R2=.006290758767,Rphi=.429682791149,RJ=-.0208225701,Rfull=.003175785, H-L=.882103906111. So every vertex attains the baseline.",
                     mixtures="For q=(1-t)delta_0+t delta_g, X syndrome s=0 (prob1-t) has row offs (1-t)mu_0+t mu_g; s=g (prob t) has row offs t mu_0+(1-t)mu_{-g}, where mu_s=W_d1_{Kd=s}/Z0. Correct mixture functional averages over these two X syndromes; not equal to a single trie q(Kd)W/Z unless t=0. Translation g->-g gives same unordered pair (t->1-t). Uniform q=1/343 gives p uniform F7^9, R2=Rphi=9*.70359941=6.3323947, far above vertices. Interior can be above endpoints; no concavity theorem; pairwise/full simplex could in principle dip below vertex; must be scanned numerically (w2/w4).",
                     obstruction="No analytic obstruction to R2<=0; vertex R2 .00629 tiny, Rphi .42968 robust; RJ/Rfull already fail. Pairwise mixtures/concavity unproved; no negative found in theory here. No overclaim."))
with open(OUT/"01_quotient_theory.json","w") as f:json.dump(out,f,indent=1)
