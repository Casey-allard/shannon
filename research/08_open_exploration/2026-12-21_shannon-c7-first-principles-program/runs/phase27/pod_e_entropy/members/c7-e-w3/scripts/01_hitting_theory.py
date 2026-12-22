#!/usr/bin/env python3
"""Phase 27 (c7-e-w3): theory check of n=6 hitting-plane uniform K^perp minimizer.
K=span v1,v2; p uniform on K^perp; verify hitting/D6/Fourier/face/energy/KKT and exact bounds."""
import itertools, json, math
from pathlib import Path
from collections import defaultdict
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
P=7; n=6; u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log; ln1u=math.log(1/u)
v1=np.array([1,1,2,4,6,4],dtype=int); v2=np.array([5,3,2,1,5,6],dtype=int)
def dot(a,b): return int(sum(int(x)*int(y) for x,y in zip(a,b))%P)
K=sorted(set(tuple((a*v1+b*v2)%7) for a in range(7) for b in range(7)))
Kset=set(K)
hitting=all(any(x in (3,4) for x in k) for k in K if any(k))
D6=set(itertools.product((-1,0,1),repeat=n))
inter=[k for k in K if tuple(int(x) for x in k) in {tuple(int(z)%7 for z in d) for d in D6}]
# simpler using residues 0,1,6
inter=[k for k in K if all(x in (0,1,6) for x in k)]
box2=[k for k in K if all(x in (0,1,2,5,6) for x in k)]
S=np.array(list(itertools.product(range(7),repeat=n)),dtype=np.int16)
mask=((S@v1)%7==0)&((S@v2)%7==0); S=S[mask]
# nonzero codewords of Kperp in D6
S_D6=[z for z in S if all(x in (0,1,6) for x in z) and any(z)]
# K weight distribution and hitting counts
wt=defaultdict(int)
for k in K:
    if any(k): wt[sum(1 for x in k if x!=0)]+=1
hitcounts=defaultdict(int)
for k in K:
    if any(k): hitcounts[sum(1 for x in k if x in (3,4))]+=1
# Fourier eigenvalue zero check
def lam(k): return 1+2*u*math.cos(2*math.pi*k/7)
lamvals={k:lam(k) for k in range(7)}
max_prod_nonzero=0.0
for k in K:
    if any(k):
        prod=1.0
        for x in k: prod*=lam(x)
        max_prod_nonzero=max(max_prod_nonzero,abs(prod))
# W1 tensor apply
W1=np.zeros((7,7))
for i in range(7): W1[i,i]=1; W1[i,(i+1)%7]=u; W1[i,(i-1)%7]=u
p=np.zeros(7**n); p[np.ravel_multi_index(S.T, (7,)*n)]=1.0/len(S)
def applyW(vec):
    Q=vec.reshape((7,)*n)
    for ax in range(n):
        Q=np.moveaxis(np.tensordot(W1,Q,axes=(1,ax)),0,ax)
    return Q.reshape(-1)
Wp=applyW(p); m=float(p@Wp); theta6=theta**(-6)
maxres=float(np.max(np.abs(Wp-theta6)))
# row at x=0 on support: weights w(d)=W_0d
weights=[]
for d in S:
    d=tuple(int(x) for x in d)
    # d is in {0,...,6}^6; difference from0; W nonzero if all coords 0,1,6
    w=1.0; a=0; ok=True
    for x in d:
        if x==0: pass
        elif x in (1,6): w*=u; a+=1
        else: ok=False; break
    if ok: weights.append((d,w,a))
Z=sum(w for d,w,a in weights); Ea=sum(w*a for d,w,a in weights)/Z; target=Ea*ln1u
Cx=sum((w/Z)**2 for d,w,a in weights)

def phi(C):
    C=float(C)
    if C>=1.0-1e-15: return 0.0
    if C<=1/7+1e-15: return math.log(7)
    best=1e9
    for mm in range(1,8):
        if C < 1.0/mm-1e-12: continue
        for k in range(1,mm):
            d2=(C-1.0/mm)*mm/(k*(mm-k))
            if d2 < -1e-14: continue
            dlt=math.sqrt(max(d2,0.0)); aa=1.0/mm-k*dlt/mm; b=aa+dlt
            if aa < -1e-12: continue
            aa=max(aa,0.0)
            H=-k*(b*math.log(b) if b>0 else 0.0)-(mm-k)*(aa*math.log(aa) if aa>0 else 0.0)
            if H<best: best=H
    return best
P_i=[]; Eneg=[]; Ephi=[]
for i in range(n):
    groups=defaultdict(lambda: defaultdict(float))
    for d,w,a in weights:
        groups[d[:i]][int(d[i])]+=w/Z
    Ei=neg=ph=0.0
    for pref,mp in groups.items():
        wp=sum(mp.values()); C=sum((v/wp)**2 for v in mp.values())
        Ei+=wp*C; neg+=wp*(-ln(C)); ph+=wp*phi(C)
    P_i.append(Ei); Eneg.append(neg); Ephi.append(ph)
RJ=sum(-ln(v) for v in P_i)-target
R2=sum(Eneg)-target
Rphi=sum(Ephi)-target
Rfull=-ln(Cx)-target
# R_rep: E_q[prod C_i] along paths d with probs w/Z
EZ=0.0
for d,w,a in weights:
    # prefix C for this path
    prod=1.0
    for i in range(n):
        # prefix mass and children masses over weights
        pref=d[:i]; pm=0.0; child=defaultdict(float)
        for dd,ww,aa in weights:
            if dd[:i]==pref:
                pm+=ww/Z
                if i<n:
                    if dd[:i+1]==d[:i+1] or True: pass
        # C_i at prefix = sum over symbols child^2 / pm^2
        pmass=sum(ww for dd,ww,aa in weights if dd[:i]==pref)/Z
        if pmass<=0: c=1.0
        else:
            ch=defaultdict(float)
            for dd,ww,aa in weights:
                if dd[:i]==pref: ch[int(dd[i])]+=ww/Z
            c=sum((v/pmass)**2 for v in ch.values())
        prod*=c
    EZ+=(w/Z)*prod
Rrep=-ln(EZ)-target
Hp=ln(len(S)); HL=Hp-n*ln(theta)
out=dict(K_size=len(Kset),basis=[v1.tolist(),v2.tolist()],hitting=hitting,
         K_hit_coord_hist=dict(hitcounts),K_weight_hist=dict(wt),
         D6_definition="{-1,0,1}^6 residues {0,1,6}",
         K_intersect_D6_nonzero=[k for k in inter if any(k)],K_intersect_box2_nonzero=[k for k in box2 if any(k)],
         Kperp_size=len(S),Kperp_nonzero_in_D6_count=len(S_D6),Kperp_nonzero_in_D6_examples=[z.tolist() for z in S_D6[:5]],
         lam={str(k):lamvals[k] for k in range(7)},max_abs_lambda_prod_on_nonzeroK=max_prod_nonzero,
         theta=theta,u1=u,m=m,theta_minus6=theta6,max_abs_Wp_minus_theta_minus6=maxres,energy_matches=abs(m-theta6)<1e-14,
         support=len(S),row_nonzero_neighbors=len(weights),row_weight_sum_Z=Z,
         Ea=Ea,Lambda=Ea/n,target=target,H_p=Hp,L_n=n*ln(theta),H_minus_L=HL,
         C_full=Cx,R_full=Rfull,R_J=RJ,R2=R2,R_phi=Rphi,R_rep=Rrep,
         EC_levels=P_i,Eneg_levels=Eneg,Ephi_levels=Ephi,
         lead_values=dict(Ea=2.012287189,C_full=.3264058684,R_full=-.0653470008,R_J=.105648767,R2=.190253473,R_phi="~.32882"),
         corrections=dict(H_minus_L="lead brief printed ~4.47989; correct ln2401-6ln(theta)=.588069270740905; actual H(p)=ln2401=7.783640596, L6=6ln(theta)=7.195571325",
                          R_full_vs_HL="R_full=-.065347<0 but valid R_full<=H-L=.588069>0; R_full negative does not refute H-L or R_J/R2/Rphi positivity"),
         theory=dict(face="W1 Fourier eigenvalues lam_k=1+2u1 cos(2pi k/7) vanish iff k=3,4. Uniform p on K^perp has Fourier support K (annihilator). Hitting means every nonzero k in K has a coordinate 3/4, hence product eigenvalue0; constant mode gives Wp=theta^-6*1. Thus p in P6, energy theta^-6, KKT equality; attains DNN lower bound -> exact u1 global minimizer.",
                     D6="D6={-1,0,1}^6. If k in K nonzero, hitting gives coordinate3 or4, which is not in {0,1,6}; so k notin D6. Thus K intersect D6={0} is immediate from hitting (also K intersect {0,+-1,+-2}^6={0}). Equivalent Fourier statement: p-hat(k)=0 for all nonzero k in D6 (no low-frequency modes); extra property, not needed for Wp=theta^-6. It does NOT make K^perp an independent set: 12 nonzero D6 codewords exist; E[a]=2.012>0; call it hitting-plane face minimizer, not independent crystal.",
                     bounds="R_full uses full-row collision C_full and Jensen, too crude here (negative -.065347). R_J=.105649>0, R2=.190253>0, Rphi=.328820>0; R_rep computed here; actual H-L=.58806927>0. R_full<=H-L still holds; negative lower bound does not refute entropy positivity. R_J/R2/Rphi remain valid positive at this point; this is a counterexample only to R_full as a uniform positive lower bound target."))
with open(OUT/"01_hitting_theory.json","w") as f: json.dump(out,f,indent=1)
print("K",len(K),"hitting",hitting,"K∩D6",inter,"box2",box2,"Kperp",len(S),"D6 nonzero in Kperp",len(S_D6))
print("m",m,"theta^-6",theta6,"maxres",maxres,"energy ok",abs(m-theta6)<1e-14)
print("Ea",Ea,"target",target,"Hp",Hp,"HL",HL)
print("Cfull",Cx,"Rfull",Rfull,"RJ",RJ,"R2",R2,"Rphi",Rphi,"Rrep",Rrep)
print("EC",P_i)
print("Eneg",Eneg)
print("Ephi",Ephi)
