"""Phase 20 corrected: actual mixture R_full/R_rep and Bellman harmonic roots.
CORRECTION: earlier phase19 mixture double-counted p_y; here row weights are
raw W_xy and K_x(y)=p_y W_xy/m (multiplied once), matching C_full=sum p_x C_x."""
import json,math,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u=1.0/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log; cH=0.027083737029551063
def W1():
    W=np.zeros((7,7))
    for i in range(7): W[i,i]=1; W[i,(i+1)%7]=u; W[i,(i-1)%7]=u
    return W
W3=W1()
for _ in range(2): W3=np.kron(W3,W1())
D3=np.zeros((7,7))
for i in range(7): D3[i,(i+1)%7]=u; D3[i,(i-1)%7]=u
M1=np.zeros_like(W3)
for site in range(3):
    mats=[D3 if j==site else W1() for j in range(3)]
    M=mats[0]
    for j in range(1,3): M=np.kron(M,mats[j])
    M1+=M
def supp(k,c=0): return np.array([x for x in range(343) if sum(k[t]*((x//(7**(2-t)))%7) for t in range(3))%7==c])
H1=supp((1,2,3)); H2=supp((1,2,4))
# p6 dict lam=.8 H1xH1 +.2 H2xH2
pdict={}
for x1 in H1:
    for x2 in H1: pdict[(int(x1),int(x2))]=pdict.get((int(x1),int(x2)),0.0)+0.8/2401
for x1 in H2:
    for x2 in H2: pdict[(int(x1),int(x2))]=pdict.get((int(x1),int(x2)),0.0)+0.2/2401
supp6=[int(x1*343+x2) for (x1,x2) in pdict]
p6=np.zeros(117649)
for (x1,x2),v in pdict.items(): p6[x1*343+x2]=v
p6/=p6.sum(); posset=set(supp6)
unionblock=sorted(set(int(v) for v in list(H1)+list(H2)))
# block neighbors raw W and a
nbu={}
for x in unionblock:
    arr=[]
    xd=[(x//(7**(2-t)))%7 for t in range(3)]
    for y in unionblock:
        if W3[x,y]!=0:
            yd=[(y//(7**(2-t)))%7 for t in range(3)]
            a=sum(1 for t in range(3) if (yd[t]-xd[t])%7 in (1,6))
            arr.append((int(y),float(W3[x,y]),a))
    nbu[x]=arr
# build raw row entries for support6
row={}
for x in supp6:
    x1,x2=divmod(x,343); ent=[]
    for y1,w1,a1 in nbu[x1]:
        for y2,w2,a2 in nbu[x2]:
            y=y1*343+y2
            if y in posset: ent.append((y,w1*w2,a1+a2))
    row[x]=ent
# m/Cfull/Lambda
m=0.0; Cfull=0.0; E=0.0
for x in supp6:
    px=float(p6[x]); s=0.0; cx=0.0; ex=0.0
    for y,w,a in row[x]:
        py=float(p6[y]); s+=py*w
        if px>0:
            cx+= (py*w/m)**2 if m>0 else 0.0
    # accumulate after m computed separately
    pass
# m from first row sums (all same)
m=sum(float(p6[y])*w for y,w,a in row[supp6[0]])
for x in supp6:
    px=float(p6[x]); Cx=0.0; Ex=0.0
    for y,w,a in row[x]:
        py=float(p6[y]); K=py*w/m; Cx+=K*K; Ex+=py*w*a
    Cfull+=px*Cx; E+=px*Ex/m
Lam=E/6; target=6*Lam*ln(1/u); Rfull=-ln(Cfull)-target
# E Z / R_rep via prefix recursion on normalized K rows
EZ=0.0; Elog=0.0
for x in supp6:
    px=float(p6[x]); ent=[(y,float(p6[y])*w) for y,w,a in row[x] if p6[y]>0]
    rs=sum(v for y,v in ent)
    rr=[(y,v/rs) for y,v in ent]
    def rec(i,pref,prob,prod,neglog):
        if i==6: return prob*prod, prob*neglog
        groups={}
        for y,v in rr:
            dy=[(y//(7**(5-t)))%7 for t in range(6)]
            if i==0 or tuple(dy[:i])==pref: groups[dy[i]]=groups.get(dy[i],0.0)+v
        tot=sum(groups.values())
        if tot<=0: return 0.0,0.0
        C=sum((val/tot)**2 for val in groups.values())
        z=0.0; l=0.0
        for a,val in groups.items():
            z1,l1=rec(i+1,pref+(a,),val,prod*C,neglog-ln(C)); z+=z1; l+=l1
        return z,l
    zx,lx=rec(0,(),1.0,1.0,0.0); EZ+=px*zx; Elog+=px*lx
Rrep=-ln(EZ)-target
# HxH values known; compute root and harmonic V stats for mixture and HxH at cH
rho6=math.exp(-6*Lam*ln(1/u)-6*cH)  # rho^6
rootB=math.exp(-Rfull+6*cH); rootA=math.exp(-Rrep+6*cH)
res={"correction":"Earlier mixture (0.8HxH+0.2H2xH2) calculation double-counted p_y in row entries; corrected C_full=.199885639488, target=1.206808258269, R_full=.403201620267, R_full/6=.06720027>c_H. Prior lower-cap claim is RETRACTED; c_H=.02708374 restored.",
 "u1":u,"c_H":cH,"mixture":{"m":m,"Lambda":Lam,"target":target,"C_full":Cfull,"R_full":Rfull,"R_full_over_n":Rfull/6,
   "E_Z":EZ,"R_rep":Rrep,"R_rep_over_n":Rrep/6,"R2":Elog-target,"ElogZ":Elog,"support":len(supp6)},
 "roots_at_cH":{"HxH":{"R_full":0.1625024221773027,"R_rep":0.16250242217730326,"root_B":math.exp(-0.1625024221773027+6*cH),"root_A":math.exp(-0.16250242217730326+6*cH)},
   "mixture":{"root_B":rootB,"root_A":rootA,"root_B_formula":"exp(-R_full+6cH)","root_A_formula":"exp(-R_rep+6cH)"}},
 "critical_c":{"mixture_R_full_over_n":Rfull/6,"mixture_R_rep_over_n":Rrep/6,"H_R_full_over_n":0.027083737029551063,"uniform_floor":"cH restored as uniform target; mixture .0672>cH so no c reduction needed"}}
(OUT/"02_mixture_rep_potential.json").write_text(json.dumps(res,indent=2,default=str))
print("mixture m",m,"Lam",Lam,"Cfull",Cfull,"target",target,"Rfull",Rfull,"Rfull/n",Rfull/6,"EZ",EZ,"Rrep",Rrep,"Rrep/n",Rrep/6,flush=True)
print("roots at cH",res["roots_at_cH"],flush=True)
