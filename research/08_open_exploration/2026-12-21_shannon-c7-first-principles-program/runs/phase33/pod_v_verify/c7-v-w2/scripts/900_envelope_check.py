import itertools,math,json
from collections import defaultdict
import numpy as np
from scipy.optimize import linprog
u=1/(2*math.cos(math.pi/7)); ln=math.log; L=math.log(3)
K=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
D=[]
for d in itertools.product((0,1,6),repeat=9):
 if not np.all((K@np.array(d))%7==0): continue
 d=tuple(-1 if x==6 else x for x in d); wt=sum(1 for x in d if x!=0); D.append((d,u**wt,wt))
Z=sum(w for d,w,a in D); Ea=sum(w*a for d,w,a in D)/Z; target=Ea*math.log(1/u)
print("D",len(D),"Z",Z,"Ea",Ea,"target",target)
def Gformula(mu,v,L):
 if v<=0: return 0.0
 d=L-mu
 return math.log((d*d*math.exp(v/d)+v*math.exp(-d))/(d*d+v))
def Glp(mu,v,L,N=30001):
 ys=np.linspace(0,L,N); f=np.exp(-ys)
 Aeq=np.vstack([np.ones(N),ys,ys*ys]); beq=np.array([1.0,mu,mu*mu+v])
 r=linprog(f,A_eq=Aeq,b_eq=beq,bounds=(0,None),method='highs')
 assert r.success,r.message
 return mu+math.log(r.fun)
print("\nFormula/LP checks at actual n9 levels:")
levels=[]; sumG=0; sumGbar=0; sumg=0; R2=0; RJ=0
for i in range(9):
 groups=defaultdict(lambda: defaultdict(float))
 for d,w,a in D: groups[d[:i]][d[i]]+=w/Z
 recs=[]
 for pref,mp in groups.items():
  wp=sum(mp.values()); C=sum((v/wp)**2 for v in mp.values()); s=sum(1 for v in mp.values() if v>1e-15); Y=-math.log(C); recs.append((wp,s,C,Y))
 mu=sum(wp*Y for wp,s,C,Y in recs); var=sum(wp*(Y-mu)**2 for wp,s,C,Y in recs); EC=sum(wp*C for wp,s,C,Y in recs); g=mu+math.log(EC)
 G=Gformula(mu,var,L); Glpv=Glp(mu,var,L) if var>0 else 0.0
 # support conditioned
 classes=defaultdict(list)
 for wp,s,C,Y in recs: classes[s].append((wp,Y,C))
 lower=0.0; parts=[]
 for s,arr in classes.items():
  mass=sum(wp for wp,Y,C in arr); mus=sum(wp*Y for wp,Y,C in arr)/mass; vs=sum(wp*(Y-mus)**2 for wp,Y,C in arr)/mass; Ls=math.log(s) if s>1 else 0.0
  Gs=Gformula(mus,vs,Ls) if s>1 and vs>0 else 0.0
  lower+=mass*math.exp(Gs-mus); parts.append((s,mass,mus,vs,Ls,Gs))
 Gbar=mu+math.log(lower)
 levels.append(dict(i=i+1,EC=EC,mu=mu,var=var,g=g,G=G,Glp=Glpv,Gbar=Gbar,parts=parts))
 sumG+=G; sumGbar+=Gbar; sumg+=g; R2+=mu; RJ+=-math.log(EC)
R2-=target; RJ-=target
print("levels:")
for r in levels:
 print(" i",r["i"],"EC",round(r["EC"],8),"mu",round(r["mu"],8),"var",round(r["var"],8),"g",round(r["g"],8),"G",round(r["G"],8),"G-LP",r["G"]-r["Glp"],"Gbar",round(r["Gbar"],8),"short_g-Gbar",r["g"]-r["Gbar"],"parts",[(s,round(m,4),round(mus,5),round(vs,6),round(Gs,8)) for s,m,mus,vs,Ls,Gs in r["parts"]])
print("RJ",RJ,"R2",R2,"gap",R2-RJ,"sumg",sumg,"sumG",sumG,"RJ+sumG",RJ+sumG,"shortfall",-RJ-sumG)
print("sumGbar",sumGbar,"RJ+sumGbar",RJ+sumGbar,"gap-sumGbar",(R2-RJ)-sumGbar)
# LP formula comparisons random
print("\nrandom formula vs grid LP mu+lnminE:")
for mu,var in [(.2,.01),(.4,.05),(.6,.05),(.8,.02),(.5,.1),(.9,.01)]:
 print(mu,var,Gformula(mu,var,L),Glp(mu,var,L),Gformula(mu,var,L)-Glp(mu,var,L))
# w4 all crystal table
p="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase32/pod_e_entropy/members/c7-e-w4/outputs/envelope_all.json"
with open(p) as f: w=json.load(f)
print("\nw4 table rows",len(w["rows"]))
for r in w["rows"]:
 print(r["label"],"RJ",round(r["R_J"],8),"sumG",round(r["sumG_Lln3"],8),"RJ+sumG",round(r["R_J_plus_sumG"],8),"shortfall_to_zero",round(r["shortfall_to_zero"],8))
# w3 support json values
p="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase32/pod_e_entropy/members/c7-e-w3/outputs/01_envelope_support.json"
with open(p) as f: t=json.load(f)
print("\nw3 sumG",t["sumG"],"sumG_support",t["sumG_support"],"RJ_plus_sumG_support",t["RJ_plus_sumG_support"],"shortfall",t["support_shortfall"])
