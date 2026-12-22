#!/usr/bin/env python3
"""Independent verify n9 shear K (Pod S w4 best R2): hitting, P9 membership, R_J/R2/Rphi/Rfull via D-trie."""
import itertools,math,json
from collections import defaultdict
P=7;n=9;u=1/(2*math.cos(math.pi/7));theta=7/(1+2*u);ln=math.log
rows=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
def dot(a,b): return sum(x*y for x,y in zip(a,b))%P
# K combos
K=[tuple(sum(at[t]*rows[t][i] for t in range(3))%P for i in range(n)) for at in itertools.product(range(P),repeat=3)]
Kset=set(K); Kzero=(0,)*n
hitting=all(any(v in (3,4) for v in k) for k in Kset if k!=Kzero)
# D = K⊥ ∩ {-1,0,1}^9
D=[]
for d in itertools.product((-1,0,1),repeat=n):
 if all(dot(r,d)==0 for r in rows): D.append(d)
Z=0.0; ea=0.0; weights=[]
for d in D:
 wt=sum(1 for x in d if x!=0); w=u**wt; weights.append((tuple(x%7 for x in d),w)); Z+=w; ea+=w*wt
ea/=Z; target=ea*ln(1/u)
Nperp=7**(n-3); m=Z/Nperp
Cx=sum((w/Z)**2 for d,w in weights)
# trie weights d mod7 (d entry -1=6); prefix coordinates direct values in {0,1,6} enough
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
   dl=math.sqrt(max(d2,0.0)); a=1.0/mm-k*dl/mm; b=a+dl
   if a < -1e-12: continue
   a=max(a,0.0); H=-k*(b*math.log(b) if b>0 else 0)-(mm-k)*(a*math.log(a) if a>0 else 0)
   if H<best: best=H
 return best
P_i=[]; neg=[]; ph=[]
for i in range(n):
 groups=defaultdict(lambda: defaultdict(float))
 for d,w in weights:
  groups[d[:i]][d[i]]+=w/Z
 Ei=0.0; en=0.0; ep=0.0
 for pref,mp in groups.items():
  wp=sum(mp.values()); C=sum((v/wp)**2 for v in mp.values())
  Ei+=wp*C; en+=wp*(-ln(C)); ep+=wp*phi(C)
 P_i.append(Ei); neg.append(en); ph.append(ep)
RJ=sum(-ln(v) for v in P_i)-target; R2=sum(neg)-target; Rphi=sum(ph)-target; Rfull=-ln(Cx)-target
out={"rows":rows,"K_size":len(Kset),"K_nonzero":len(Kset)-1,"hitting_{3,4}":hitting,"D_size":len(D),"Z":Z,"Nperp":Nperp,"m":m,"theta_minus9":theta**(-9),"m_matches_theta_minus9":abs(m-theta**(-9))<1e-15,"E_a":ea,"Lambda":ea/9,"target":target,"EC_levels":P_i,"Eneg_levels":neg,"Ephi_levels":ph,"C_full":Cx,"R_full":Rfull,"R_J":RJ,"R2":R2,"R_phi":Rphi,"H_p":ln(Nperp),"H_minus_L":ln(Nperp)+ln(m),"w4_record":{"R_J":-0.020822570099733095,"R2":0.006290758767102833,"R_phi":0.516431574789006,"R_full":0.003175784868793885,"C_full":0.1915275531742884,"E":2.8012439555457234,"Z":2.4159773526158603,"A_size":39}}
print(json.dumps(out,indent=2))
