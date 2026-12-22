#!/usr/bin/env python3
"""High-precision Decimal full-trie evaluation of R_phi (and R2/RJ/Rfull) for D7721.
Two-valued extremizer verified against full m=2..7 loop.
Usage: 06_decimal_eval.py [prec] [order_json ...]
Each order_json: {"order":[...]} or list of ints; default evaluates identity and known candidates.
Writes outputs/06_decimal_eval.json.
"""
import json, math, os, sys, time
from decimal import Decimal, getcontext, localcontext
import numpy as np

HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.normpath(os.path.join(HERE,"..","outputs"))
D=np.load(os.path.join(OUT,"D7721.npy")); wt=np.load(os.path.join(OUT,"wt7721.npy")).astype(np.int64)
m,n=D.shape
dig=D.astype(np.int64).copy(); dig[dig==6]=-1; dig+=1

prec=int(sys.argv[1]) if len(sys.argv)>1 else 120
getcontext().prec=prec
D0=Decimal(0); D1=Decimal(1); D2=Decimal(2); D3=Decimal(3); D7=Decimal(7)

def dec_u():
    x=Decimal("0.554958132087371191422194836175")
    for _ in range(200):
        f=x*x*x-D2*x*x-x+D1
        fp=D3*x*x-D4*x-D1
        nx=x-f/fp
        if nx==x: break
        x=nx
    return +x
D4=Decimal(4)

def phi_dec(C):
    if C>=D1: return D0
    if C<=D1/D3: return D3.ln()
    with localcontext() as ctx:
        ctx.prec=prec+10
        if C>=Decimal("0.5"):
            s=(D2*C-D1).sqrt()
            a=(D1-s)/D2; b=(D1+s)/D2
            h=D0
            if a>0: h-=a*a.ln()
            if b>0: h-=b*b.ln()
            return +h
        s=((D3*C-D1)/D2).sqrt()
        a=(D1-D2*s)/D3
        b=(D1+s)/D3
        h=D0
        if a>0: h-=a*a.ln()
        if b>0: h-=D2*b*b.ln()
        return +h

# verify phi_dec against full m=2..7 two-valued extremizer on grid
def phi_full(C):
    if C>=D1: return D0
    if C<=D1/D7: return D7.ln()
    best=None
    for mm in range(2,8):
        val=mm*C-D1
        if val<0: continue
        for k in range(1,mm):
            l=mm-k
            dd=(val/Decimal(k*l)).sqrt()
            a=(D1-k*dd)/Decimal(mm); b=a+dd
            if a<Decimal("-1e-50") or b<=0: continue
            h=D0
            if b>0: h-=Decimal(k)*b*b.ln()
            if a>0: h-=Decimal(l)*a*a.ln()
            if best is None or h<best: best=h
    if best is None: raise ValueError(C)
    return best

u=dec_u()
powu=[D1]
for k in range(1,n+1): powu.append(powu[-1]*u)
w=[powu[int(x)] for x in wt]
Z=sum(w,D0)
p=[x/Z for x in w]
Ea=sum((p[i]*Decimal(int(wt[i])) for i in range(m)),D0)
ln1u=(-u.ln())
target=Ea*ln1u
Cfull=sum((x*x for x in p),D0)
out={"prec":prec,"u":str(u),"Z_digits":len(str(Z)),"Ea":str(Ea),"target":str(target)[:80],
     "Rfull":str(-Cfull.ln()-target),"orders":{}}

# quick phi verification grid
maxdiff=Decimal(0)
for C in [Decimal("0.34"),Decimal("0.4"),Decimal("0.45"),Decimal("0.5"),Decimal("0.6"),Decimal("0.75")]:
    a=phi_dec(C); b=phi_full(C)
    if abs(a-b)>maxdiff: maxdiff=abs(a-b)
out["phi_piecewise_vs_full_maxdiff"]=str(maxdiff)
print("phi_dec diff",maxdiff,"prec",prec,flush=True)

def eval_order(order, label):
    t0=time.time()
    order=[int(x) for x in order]
    keys=np.zeros(m,dtype=np.int64)
    Ephi=D0; Eneg=D0; RJsum=D0
    nphi=0
    # cache phi values keyed by C string (exact same rounded Decimal)
    cache={}
    for lev,j in enumerate(order):
        # sort rows by PARENT prefix key; then split by coordinate j

        idx=np.argsort(keys,kind="stable")
        ks=keys[idx]
        # boundary positions
        ch=np.flatnonzero(np.r_[True, ks[1:]!=ks[:-1]])
        ch=np.r_[ch, m]
        # digit column at j (for child labels; not needed for masses? need child masses)
        col=dig[idx,j]
        E_level=D0; Eneg_level=D0; EC_level=D0
        for gi in range(len(ch)-1):
            a0=ch[gi]; a1=ch[gi+1]
            if a1-a0==1 and lev>0:
                # singleton group: C=1, phi=0; but if all remaining coords no split; skip
                # still need EC level contribution: gm*C=gm, add below
                gi_gm=w[idx[a0]]/Z
                EC_level+=gi_gm
                continue
            c0=D0; c1=D0; c2=D0
            for r in range(a0,a1):
                i=int(idx[r]); val=int(col[r])
                if val==0: c0+=p[i]
                elif val==1: c1+=p[i]
                else: c2+=p[i]
            gm=c0+c1+c2
            ss=c0*c0+c1*c1+c2*c2
            C=ss/(gm*gm)
            EC_level+=ss/gm
            if C<D1:
                key=str(C)
                ph=cache.get(key)
                if ph is None:
                    ph=phi_dec(C); cache[key]=ph; nphi+=1
                E_level+=gm*ph
                Eneg_level+=gm*(-C.ln())
        Ephi+=E_level; Eneg+=Eneg_level; RJsum+=-EC_level.ln()
        keys=keys*3+dig[:,j]
    res={"order":order,"Rphi":str(Ephi-target),"R2":str(Eneg-target),"RJ":str(RJsum-target),
         "Rfull":str(-Cfull.ln()-target),"Ephi":str(Ephi),"n_phi_new":nphi,
         "seconds":round(time.time()-t0,2)}
    print(label,"Rphi",res["Rphi"][:min(len(res["Rphi"]),90)],"R2",res["R2"][:50],"sec",res["seconds"],flush=True)
    out["orders"][label]=res

eval_order(list(range(n)),"identity")
# heuristic best
eval_order([0,1,2,3,4,5,6,7,20,11,18,8,19,9,16,12,17,10,13,15,14],"heuristic_best_03")
# alternative structural order from brief
eval_order([0,1,2,3,4,7,9,5,6,8,10,11,12,13,14,15,16,17,18,19,20],"brief_alt_piv_0123479_tail")
# extra JSON orders from argv
for path in sys.argv[2:]:
    with open(path) as f: obj=json.load(f)
    if isinstance(obj,dict):
        if "order" in obj: eval_order(obj["order"],os.path.basename(path))
        elif "orders" in obj:
            for k,v in obj["orders"].items(): eval_order(v if isinstance(v,list) else v["order"],os.path.basename(path)+":"+k)
        else:
            for k,v in obj.items():
                if isinstance(v,list) and len(v)==n: eval_order(v,os.path.basename(path)+":"+k)
                elif isinstance(v,dict) and "order" in v and len(v["order"])==n: eval_order(v["order"],os.path.basename(path)+":"+k)
    elif isinstance(obj,list):
        if obj and isinstance(obj[0],int): eval_order(obj,os.path.basename(path))
        else:
            for i,v in enumerate(obj): eval_order(v if isinstance(v,list) else v["order"],os.path.basename(path)+":"+str(i))
with open(os.path.join(OUT,"06_decimal_eval.json"),"w") as f: json.dump(out,f,indent=1)
print("WROTE 06_decimal_eval.json")
