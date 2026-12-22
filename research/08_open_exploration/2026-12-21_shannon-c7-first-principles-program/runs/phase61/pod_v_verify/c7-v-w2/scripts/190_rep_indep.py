import math, json, numpy as np, itertools
u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); ln2=math.log(2)

def W1(s):
 W=np.zeros((7,7))
 for i in range(7): W[i,i]=1; W[i,(i+1)%7]=s; W[i,(i-1)%7]=s
 return W

def rep_stats(name,p,n,s,m=None):
 p=np.asarray(p,float); p=p/p.sum(); P=p.reshape((7,)*n); W1x=W1(s)
 # m from p^T W p
 Wp=P.copy()
 for ax in range(n): Wp=np.moveaxis(np.tensordot(W1x,Wp,axes=(1,ax)),0,ax)
 if m is None: m=float(p@Wp.reshape(-1))
 supp=np.where(p>0)[0]; xs=[np.unravel_index(i,(7,)*n) for i in supp]
 EZ=0.0; cand=0.0; sumEH=0.0; sumElogC=0.0
 for xi,xcoord in enumerate(xs):
  px=float(p[supp[xi]]); fac=[W1x[xcoord[j],:] for j in range(n)]
  row=np.ones((7,)*n)
  for j in range(n): row=row*fac[j].reshape([7 if k==j else 1 for k in range(n)])
  K=row*P/m
  # candidate full-row collision sum_y K_x(y)^2
  cand+=px*float((K*K).sum())
  # prefix tree dynamic over positive prefixes
  pref_state={(): (1.0,1.0,0.0)}  # weight, prod C, accumulated E H (weighted? we'll compute separately)
  # We'll compute E_Z and E[sum log C] by traversing levels
  Ezx=0.0; Elogx=0.0; EHx=0.0
  states={(): (1.0,1.0)}  # weight, prod factor
  for i in range(n):
   new={}
   for pref,(w,pr) in states.items():
    # need conditional qv: sum K over suffix given prefix. Compute via slicing K with prefix fixed and summing axes i..n-1 except y_i? Use K tensor pref + slice.
    # index K[tuple(pref)+(slice(None),)+(slice(None),)*(n-i-1)]
    idx=tuple(pref)+(slice(None),)+(slice(None),)*(n-i-1)
    vals=np.array(K[idx])
    qv=vals.sum(axis=tuple(range(1,vals.ndim))) if vals.ndim>1 else vals
    tot=float(qv.sum())
    if tot<=0: continue
    qv=qv/tot
    C=float(np.sum(qv*qv))
    Hq=-float(np.sum(qv[qv>0]*np.log(qv[qv>0])))
    EHx+=w*Hq; Elogx+=w*(-math.log(C))
    for yi in np.nonzero(qv>0)[0]:
     yy=int(yi); newpref=pref+(yy,); ww=w*float(qv[yy]); new[newpref]=(ww,pr*C)
   states=new
  for pref,(w,pr) in states.items(): Ezx+=w*pr
  EZ+=px*Ezx; sumEH+=px*EHx; sumElogC+=px*Elogx
 Rrep=-math.log(EZ)- (sumEH-sumEH) # placeholder
 # target=ns Lambda ln1/s; compute mu from a distribution using q? Need E_q[a]. compute separately via known q_a or from H/E? Earlier support script. We'll compute mu using W1 and a values.
 mu=0.0
 # derive target from sumEH - gap? gap H-L known; target=EH-gap; easier compute m,L,H
 H=-float(np.sum(p[p>0]*np.log(p[p>0]))); L=-math.log(m); gap=H-L; target=sumEH-gap
 Rrep=-math.log(EZ)-target; R2=sumElogC-target
 print(f"{name}: n={n} s={s} m={m:.12g} H={H:.10f} L={L:.10f} gap={gap:.10f} target={target:.10f} EZ={EZ:.12f} cand_fullrow={cand:.12f} cand-EZ={cand-EZ:+.12e} EH={sumEH:.10f} ElogC={sumElogC:.10f} Rrep={Rrep:.10f} R2={R2:.10f} R2-Rrep={R2-Rrep:.10f}")
 return {"name":name,"n":n,"s":s,"m":m,"H":H,"L":L,"gap":gap,"target":target,"EZ":EZ,"cand":cand,"EH":sumEH,"ElogC":sumElogC,"Rrep":Rrep,"R2":R2}

if __name__=="__main__":
 den=5-u1-u1*u1; p1=np.zeros(7); p1[0]=1/den; p1[1]=(1-u1)/den; p1[2]=(1-u1)/den; p1[3]=1/den; p1[5]=(1+u1-u1*u1)/den
 with open("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json") as fh: dd=json.load(fh)
 p2=np.array(next(r["p"] for r in dd if abs(r.get("s",0)-u1)<1e-12),float)
 states=[(a,b,c) for a in range(7) for b in range(7) for c in range(7)]; pH=np.zeros(343)
 for i,(a,b,c) in enumerate(states):
  if (a+2*b+3*c)%7==0: pH[i]=1/49
 rows=[]
 rows.append(rep_stats("p1",p1,1,u1)); rows.append(rep_stats("p2",p2,2,u1)); rows.append(rep_stats("p1^2",np.kron(p1,p1),2,u1)); rows.append(rep_stats("p1^3",np.kron(np.kron(p1,p1),p1),3,u1)); rows.append(rep_stats("p1xp2",np.kron(p1,p2),3,u1)); rows.append(rep_stats("H n3 u1",pH,3,u1)); rows.append(rep_stats("H n3 s=.6",pH,3,.6,(1+2*.6**3)/49)); rows.append(rep_stats("uniform n1",np.ones(7)/7,1,u1)); rows.append(rep_stats("uniform n2",np.ones(49)/49,2,u1)); rows.append(rep_stats("uniform n3",np.ones(343)/343,3,u1))
 # HxH via product E Z and Rrep additive
 rH=rows[5]; EZ_HxH=rH["EZ"]**2; Rrep_HxH=2*rH["Rrep"]; print("HxH n6: EZ=(EZ_H)^2=",EZ_HxH,"Rrep=2*H=",Rrep_HxH,"=2*.08125121 expected; target2*.450037047=.900074094; R2=2*R2H=",2*rH["R2"])
