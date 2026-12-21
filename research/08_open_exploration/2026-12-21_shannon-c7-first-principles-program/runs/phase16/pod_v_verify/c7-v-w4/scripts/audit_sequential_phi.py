#!/usr/bin/env python3
"""Independent audit of Pod E phase14 sequential row-entropy / scalar collision bound phi(C)
for p1(n1), uniform(n1,n2,n3), hyperplane H(n3,u1 and s=.6). Implements phi(C) enumeration independently."""
import itertools, math, json, numpy as np
P=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1)
def phi(C):
    C=float(C)
    if C>=1.0-1e-15: return 0.0
    if C<=1/7+1e-15: return math.log(7)
    best=1e9; bestpar=None
    for m in range(1,8):
        if C < 1.0/m - 1e-12: continue
        for k in range(1,m): # k high b, m-k low a
            d2=(C-1.0/m)*m/(k*(m-k))
            if d2 < -1e-14: continue
            d=math.sqrt(max(d2,0.0)); a=1.0/m - k*d/m; b=a+d
            if a < -1e-12: continue
            a=max(a,0.0)
            H=-k*(b*math.log(b) if b>0 else 0.0)-(m-k)*(a*math.log(a) if a>0 else 0.0)
            if H<best: best=H; bestpar=(m,k,a,b)
    return best
def Wmat(s):
    W=np.zeros((7,7))
    for i in range(7):
        W[i,i]=1; W[i,(i+1)%7]=s; W[i,(i-1)%7]=s
    return W
def audit(name,n,s,p,reported):
    p=np.array(p,dtype=float); N=7**n
    W=Wmat(s); # build M as kron for n up to3
    M=np.array([[1.0]])
    for _ in range(n): M=np.kron(M,W)
    m=float(p@M@p); L=-math.log(m)
    supp=p>1e-15; H=float(-np.sum(p[supp]*np.log(p[supp])))
    # K rows for x with p_x>0; q
    K=np.zeros((N,N)); q=np.zeros((N,N))
    for x in range(N):
        if p[x]>1e-15:
            row=p*M[x]/m; K[x]=row; q[x]=p[x]*row
    # sequential conditional entropy and C
    d=7
    EH_levels=[]; Ephi_levels=[]; EC_levels=[]; Cmin=[]; Cmax=[]; prefix_counts=[]
    # flatten tuples product order; works n=1..3
    states=[tuple(t) for t in itertools.product(range(P),repeat=n)]
    # For each coordinate i, group prefix (x, y_<i)
    for i in range(n):
        # enumerate x, prefix y[:i], compute unnorm. weights sum over remaining suffix y_i.. under k_x
        EH=0.0; Ephi=0.0; EC=0.0; cmin=1.0; cmax=0.0; cnt=0
        # build array of K reshaped? Use dict states.
        for x in range(N):
            if p[x]<=1e-15: continue
            # iterate prefix tuples length i
            for pref in itertools.product(range(P),repeat=i):
                # sum K[x,y] over all y with y[:i]=pref
                ks=0.0; mass=0.0
                # calculate prefix weight under q: sum_{y: prefix} p_x K_x(y)
                # We can iterate all y
                # cache suffix sums by y_i
                vals=[0.0]*P
                for y in range(N):
                    st=states[y]
                    if st[:i]!=pref: continue
                    k=K[x,y]
                    if k!=0.0: vals[st[i]]+=k
                Z=sum(vals)
                if Z<=0: continue
                probs=[v/Z for v in vals]; weight=p[x]*Z
                Hi=-sum(v*math.log(v) for v in probs if v>0)
                Ci=sum(v*v for v in probs)
                EH+=weight*Hi; Ephi+=weight*phi(Ci); EC+=weight*Ci
                cmin=min(cmin,Ci); cmax=max(cmax,Ci); cnt+=1
        EH_levels.append(EH); Ephi_levels.append(Ephi); EC_levels.append(EC); Cmin.append(cmin); Cmax.append(cmax); prefix_counts.append(cnt)
    gap=H-L; Lambda=float(np.sum(q*(np.zeros((N,N)) if False else 0))) # compute E[a]
    # compute Ea
    # a(x,y)=#adjacent coords; build
    Ea=0.0
    for x in range(N):
        sx=states[x]
        for y in range(N):
            if q[x,y]==0: continue
            sy=states[y]; a=sum(1 for j in range(n) if (sy[j]-sx[j])%P in (1,6))
            Ea+=q[x,y]*a
    Lambda=Ea/n; target=n*Lambda*math.log(1/s)
    out={"name":name,"n":n,"s":s,"m":m,"H":H,"L":L,"gap":gap,"Ea":Ea,"Lambda":Lambda,"target":target,
         "EH_levels":EH_levels,"Ephi_levels":Ephi_levels,"EC_levels":EC_levels,"Cmin":Cmin,"Cmax":Cmax,"prefix_counts":prefix_counts,
         "EH":sum(EH_levels),"Ephi":sum(Ephi_levels),"Rphi":sum(Ephi_levels)-target,"loss":sum(EH_levels)-sum(Ephi_levels),
         "rowsum_max_err":float(np.max(np.abs(q.sum(axis=1)-p))),"reported":reported}
    print(json.dumps(out,indent=1)); return out
# p1 from n1 collision extremal
rho=u1
p1=[(1+2*rho*math.cos(2*math.pi*3*x/7))/7 for x in range(7)]
# hyperplane H
Hstates=[x for x in itertools.product(range(P),repeat=3) if (x[0]+2*x[1]+3*x[2])%P==0]
pH=[1/49 if x in set(Hstates) else 0.0 for x in itertools.product(range(P),repeat=3)]
# reported values from w1 sequential_chain
rep=json.load(open("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase14/pod_e_entropy/members/c7-e-w1/outputs/sequential_chain.json"))["rows"]
def find(name): return next((r for r in rep if r["name"]==name),None)
allout=[]
allout.append(audit("p1",1,u1,p1,find("p1")))
for n in (1,2,3):
    allout.append(audit(f"uniform n{n}",n,u1,[1/7**n]*(7**n),find(f"uniform n{n}")))
allout.append(audit("H n3 u1",3,u1,pH,find("H n3 u1")))
allout.append(audit("H n3 s=.6",3,.6,pH,find("H n3 s=.6")))
# summary comparison
for o in allout:
    r=o["reported"]
    if r:
        print("COMPARE",o["name"],"Ephi diff",o["Ephi"]-r["Ephi"],"Rphi diff",o["Rphi"]-r["Rphi"],"EH diff",o["EH"]-r["EH"],"EC diff",[a-b for a,b in zip(o["EC_levels"],r["EC_levels"])])
