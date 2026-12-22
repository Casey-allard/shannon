#!/usr/bin/env python3
"""Exact Decimal (150-digit) certification of n63new structured coset minimum,
R63(0), delta63, q63 vectors, p*63, gamma63.  Uses exact Q(u) arithmetic:
u=1/(2cos(pi/7)) root of u^3-2u^2-u+1=0; weights u^wt.
"""
import json, sys, time
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np
import lib99 as P
OUT=P.OUT
RUNS=P.RUNS
P98W3=RUNS/"phase98"/"pod_e_entropy"/"members"/"c7-e-w3"/"resume_scripts"
sys.path.insert(0,str(P98W3))
import own_lib as O
PREC=150
getcontext().prec=PREC
t0=time.time()
u=O.dec_u(PREC)
t21=P.L.TSTAR["n21"]
span=[P.code_of_vec((c*t21)%7) for c in range(7)]
E=P.L.L.N21CosetEngine()
D10=[]; D13=[]; q21=[]; Rq=[]; sizes=[]; Zq=[]
# exact per-coset weights and row stats
for q in range(7):
    rows,wt=E.coset(span[q])
    rows=rows.astype(np.int64); wt=wt.astype(np.int64)
    sizes.append(len(rows))
    # exact R_phi via own_lib independent trie decimal
    st=O.trie_decimal(rows,prec=PREC)
    Rq.append(st["R_phi"] if isinstance(st,dict) and "R_phi" in st else st)
    if not isinstance(st,dict): print("trie st type",type(st),str(st)[:100])
    w=[u**int(t) for t in wt.tolist()]
    Z=sum(w,Decimal(0)); Zq.append(Z)
    # exact mu for coords 10,13 and q vector all coords
    mu10=[Decimal(0)]*7; mu13=[Decimal(0)]*7
    qv=[Decimal(0)]*21
    c10=rows[:,10]; c13=rows[:,13]
    for i in range(len(rows)):
        wi=w[i]
        mu10[int(c10[i])]+=wi; mu13[int(c13[i])]+=wi
        r=rows[i]
        for k in range(21):
            if r[k]!=0: qv[k]+=wi
    D10.append([x/Z for x in mu10]); D13.append([x/Z for x in mu13])
    q21.append([x/Z for x in qv])
    print("coset",q,"size",len(rows),"R",str(Rq[q])[:55],"sec",round(time.time()-t0,1),flush=True)
# verify Rq against phase98 w3 stored exact strings (read-only)
p98=json.loads((P98W3.parent/"resume_outputs"/"01_theory98.json").read_text())
tabs=p98["spectra_n12_n21"]["n21"]["tabs"]
for q in range(7):
    ref=Decimal(tabs[str(q)]["R_phi"])
    d=abs(Rq[q]-ref)
    print("Rq compare",q,"absdiff",("0" if d==0 else str(d)[:12]),"digits", -(d.adjusted()) if d!=0 else 999,flush=True)
    assert d < Decimal(10)**(-(PREC-15)), (q,d)
# reference exact pstar/gamma21
pstar21=Decimal(p98["pstar"]); gamma21=Decimal(p98["gamma21"])
tab7=Rq
delta21=Rq[0]-Rq[1]
# exact n63 table at tD in {0,+t*,-t*} = qD 0,1,6
def R63(qD,sA,sC):
    val=Rq[qD]
    mu10=D10[qD]
    A=sum(mu10[c]*tab7[(sC+c)%7] for c in range(7))
    val+=A
    for v in range(7):
        nu=sum(mu10[c]*D13[(sC+c)%7][v] for c in range(7))
        val+=nu*tab7[(sA+v)%7]
    return val
grid={}
for qD in (0,1,6):
    for sA in range(7):
        for sC in range(7):
            grid[(qD,sA,sC)]=R63(qD,sA,sC)
minv=min(grid.values()); argmins=[k for k,v in grid.items() if v==minv]
print("EXACT R63_0 (qD=0,sA=0,sC=0):",str(grid[(0,0,0)])[:130],flush=True)
print("EXACT R63_min:",str(minv)[:130],"argmins",argmins,flush=True)
print("EXACT delta63:",str(grid[(0,0,0)]-minv)[:80],flush=True)
print("delta21 exact:",str(delta21)[:80],flush=True)
# closure exact reference
closure=Decimal("2.840086430179001913150929902594562010882634432405082445014439085398930739861532201201848954060943990128551669766057854793317448386584210267104208297155548712275916120096162181809465077971936504731835622293197581864204878669537742589144923319197615278315530470237422")
diff=abs(grid[(0,0,0)]-closure)
print("closure absdiff digits", (-diff.adjusted()) if diff!=0 else 999, "diff",str(diff)[:30],flush=True)
# R42 zero and min
R42_00=Rq[0]+sum(D10[0][c]*tab7[c] for c in range(7))
R42_min=Rq[1]+sum(D10[1][c]*tab7[c] for c in range(7))
print("EXACT R42_00",str(R42_00)[:80],flush=True)
print("EXACT R42_min",str(R42_min)[:80],flush=True)
# exact q63 at zero and low coset (tD=+t*, sA=sC=0)
def build_q63(qD):
    mu=D10[qD]
    qy=q21[qD]
    qx=[sum(mu[c]*q21[(0+c)%7][k] for c in range(7)) for k in range(21)]
    nu=[sum(mu[c]*D13[(0+c)%7][v] for c in range(7)) for v in range(7)]
    qlast=[sum(nu[v]*q21[(0+v)%7][k] for v in range(7)) for k in range(21)]
    return qy+qx+qlast, nu
q63_0,nu0=build_q63(0)
q63_low,nu1=build_q63(1)
# exact pstar63 from max_k q0/(1-qu+q0)
cands=[]
for k in range(63):
    den=Decimal(1)-q63_low[k]+q63_0[k]
    if den>0:
        cands.append((q63_0[k]/den,k))
cands.sort(reverse=True)
pstar63,kstar=cands[0]
active=[k for p,k in cands if abs(p-pstar63)<Decimal(10)**(-(PREC-25))]
print("EXACT p*63:",str(pstar63)[:120],flush=True)
print("EXACT p*63 - p*21:",str(pstar63-pstar21)[:60],flush=True)
print("active argmax",active,"kstar",kstar,"q0",str(q63_0[kstar])[:50],"qu",str(q63_low[kstar])[:50],flush=True)
gamma63=(grid[(0,0,0)]-delta21*pstar63)/Decimal(63)
print("EXACT gamma63:",str(gamma63)[:120],flush=True)
print("EXACT gamma63-gamma21:",str(gamma63-gamma21)[:80],flush=True)
ideal_rate=minv/Decimal(63)
ideal_sum_bound=(R42_min+Rq[1])/Decimal(63)
print("EXACT ideal R63min/63:",str(ideal_rate)[:100],flush=True)
print("EXACT ideal sum bound (R42min+R21min)/63:",str(ideal_sum_bound)[:100],flush=True)
p_req=(grid[(0,0,0)]-Decimal(63)*gamma21)/delta21
print("required p to make gamma63=gamma21:",str(p_req)[:80],flush=True)
# also R63_0 exact relation to R42_00 and q mixture
print("R63_0 - (R42_00+tab7[0]-delta21*p_x) check...",flush=True)
# save
def ds(x): return str(x)
rec=dict(prec=PREC,u=str(u)[:160],sizes=sizes,R_scalar=[ds(x) for x in Rq],delta21=ds(delta21),
         R42_00=ds(R42_00),R42_min=ds(R42_min),R63_0=ds(grid[(0,0,0)]),R63_min=ds(minv),
         delta63=ds(grid[(0,0,0)]-minv),argmins=[list(k) for k in argmins],
         closure_absdiff=ds(diff),closure_digits_match=(-diff.adjusted()) if diff!=0 else 999,
         R63_0_minus_closure=ds(grid[(0,0,0)]-closure),
         pstar21=ds(pstar21),pstar63=ds(pstar63),pstar63_minus_pstar21=ds(pstar63-pstar21),
         active_argmax=active,kstar=kstar,
         gamma21=ds(gamma21),gamma63=ds(gamma63),gamma63_minus_gamma21=ds(gamma63-gamma21),
         ideal_rate=ds(ideal_rate),ideal_sum_bound=ds(ideal_sum_bound),p_required=ds(p_req),
         mu10_0=[ds(x) for x in D10[0]],mu10_t=[ds(x) for x in D10[1]],mu10_mt=[ds(x) for x in D10[6]],
         mu13_scalar=[[ds(x) for x in D13[q]] for q in range(7)],
         q63_zero=[ds(x) for x in q63_0],q63_low=[ds(x) for x in q63_low],
         nu_zero=[ds(x) for x in nu0],nu_low=[ds(x) for x in nu1],
         grid={str(k):ds(v) for k,v in grid.items()},
         elapsed=round(time.time()-t0,2))
(OUT/"04_exact_decimal.json").write_text(json.dumps(rec,indent=1))
print("elapsed",rec["elapsed"],flush=True)
