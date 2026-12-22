#!/usr/bin/env python3
"""Independent audit n=6 hitting-plane crystal K=span v1,v2; p uniform on K^⊥.
Verify hitting {3,4}, K∩D6={0}, p membership W^{⊗6}p=theta^-6 1, E[a], Cfull,Rfull,RJ,R2,Rphi,H-L."""
import itertools, math, json
P=7; n=6; u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log
v1=(4,2,1,4,3,0); v2=(4,3,1,1,0,2)
def dot(a,b): return sum(x*y for x,y in zip(a,b))%P
K=sorted(set(tuple((a*v1[i]+b*v2[i])%P for i in range(n)) for a in range(P) for b in range(P)))
hitting=all(any(k[i] in (3,4) for i in range(n)) for k in K if any(k))
# D6={-1,0,1}^6
D6=set(itertools.product((-1,0,1),repeat=n))
inter=[k for k in K if all(v in (0,1,6) for v in k)]
S=[y for y in itertools.product(range(P),repeat=n) if dot(v1,y)==0 and dot(v2,y)==0]
Sset=set(S)
def weight(d):
    w=1.0; a=0
    for x in d:
        if x==0: pass
        elif x in (1,6): w*=u; a+=1
        else: return 0.0,a
    return w,a
# x=0 row since translation invariant on S
weights=[]; ea=0.0; Z=0.0
for d in S:
    w,a=weight(d)
    if w>0:
        weights.append((d,w)); Z+=w; ea+=w*a
assert abs(Z/2401-theta**(-6))<1e-15, (Z/2401,theta**(-6))
m=theta**(-6)
ea/=Z; target=ea*ln(1/u)
Cx=sum((w/Z)**2 for d,w in weights)
# sequential conditional over prefixes of d (y at x=0)
P_i=[]; Eneg=[]; Ephi_parts=[]
def phi(C):
    C=float(C)
    if C>=1.0-1e-15: return 0.0
    if C<=1/7+1e-15: return math.log(7)
    best=1e9
    for mm in range(1,8):
        if C < 1.0/mm - 1e-12: continue
        for k in range(1,mm):
            d2=(C-1.0/mm)*mm/(k*(mm-k))
            if d2 < -1e-14: continue
            dlt=math.sqrt(max(d2,0.0)); a=1.0/mm - k*dlt/mm; b=a+dlt
            if a < -1e-12: continue
            a=max(a,0.0)
            H=-k*(b*math.log(b) if b>0 else 0.0)-(mm-k)*(a*math.log(a) if a>0 else 0.0)
            if H<best: best=H
    return best
# build tree weights by prefixes
from collections import defaultdict
for i in range(n):
    groups=defaultdict(lambda: defaultdict(float))
    for d,w in weights:
        pref=d[:i]; sym=d[i]; groups[pref][sym]+=w/Z
    Ei=0.0; neg=0.0; ph=0.0
    for pref,mp in groups.items():
        wp=sum(mp.values())
        C=sum((v/wp)**2 for v in mp.values())
        Ei+=wp*C; neg+=wp*(-ln(C)); ph+=wp*phi(C)
    P_i.append(Ei); Eneg.append(neg); Ephi_parts.append(ph)
RJ=sum(-ln(v) for v in P_i)-target
R2=sum(Eneg)-target
Rphi=sum(Ephi_parts)-target
Rfull=-ln(Cx)-target
out={"K_size":len(K),"hitting_{3,4}_all_nonzero":hitting,"K_intersect_D6_only0":len(inter)==1 and inter[0]==(0,0,0,0,0,0),"K_basis_v1":v1,"K_basis_v2":v2,"K_perp_size":len(S),"support":{"n":6,"size":len(S),"p_uniform_on_Kperp":True},"W6p_check":"Rayleigh m=Z/2401","m":Z/2401,"theta_minus6":theta**(-6),"m_matches_theta_minus6":abs(Z/2401-theta**(-6))<1e-14,"Ea":ea,"target":target,"EC_levels":P_i,"Eneg_lnC_levels":Eneg,"Ephi_levels":Ephi_parts,"C_full":Cx,"R_full":Rfull,"R_J":RJ,"R2":R2,"R_phi":Rphi,"H_p":ln(2401),"H_minus_L":ln(2401)+ln(m),"lead_values":{"Ea":2.012287189,"C_full":0.3264058684,"R_full":-0.0653470008,"R_J":0.105648767,"R2":0.190253473,"R_phi":"~.32882"},"rows_nonzero_neighbors":len(weights)}
print(json.dumps(out,indent=2))
