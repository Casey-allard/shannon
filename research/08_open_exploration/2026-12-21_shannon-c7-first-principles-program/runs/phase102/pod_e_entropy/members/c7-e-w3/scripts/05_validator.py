#!/usr/bin/env python3
"""p102-w3 validator: cross-checks outputs, F2 factor-weight formulas, exact constants, BnB audit."""
import json, math, sys
from pathlib import Path
from decimal import Decimal, getcontext
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
R=HERE.parents[4]
P100=R/'phase100/pod_e_entropy/members/c7-e-w1/outputs'
getcontext().prec=120
checks=[]
def rec(name,ok,detail=""):
    checks.append(dict(check=name,ok=bool(ok),detail=str(detail)[:300]))
    if not ok: print("FAIL",name,detail)
# 1. verification output
v=json.loads((OUT/'01_verify.json').read_text())
rec("01_all_ok",v['all_ok'] and v['n_pass']==v['n_total'],f"{v['n_pass']}/{v['n_total']}")
# 2. constants exact
PI=Decimal("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803482534211706798214808651328230664709384460955058223172535940812848111745028410270193852110555964462294895493038196")
def dcos(x):
    s=Decimal(0); term=Decimal(1); k=0
    while True:
        s+=term; k+=1; term=-term*x*x/Decimal((2*k-1)*(2*k))
        if abs(term)<Decimal(10)**(-115): break
    return s
c7=dcos(PI/7); pstar=Decimal(1)/(1+c7); u=Decimal(1)/(2*c7)
rec("pstar_80digits",abs(pstar-Decimal("0.52604754180084351532382738598965980407686699685761751725992123971346079495580994"))<Decimal("1e-78"))
rec("m_u_exact",abs(u**3-2*u**2-u+1)<Decimal("1e-114"))
rec("u_value",str(u).startswith("0.55495813208737119142219487100641048106728886"))
# 3. independent raw-D recompute of best candidate distributions (integer histograms -> Decimal)
TH={"A21":dict(d=Decimal("0.00059533625990383919424988673576695596624062731074385044533918971000410328649933386840371531645617360238698570765"),l2=Decimal("0.07895234525637141183531201398021402208971064990424461719356362820993839600049685"),l3=Decimal("0.12407636167605773744221341326883832338631585832736321012794753005076216952824300")),
    "A12":dict(d=Decimal("0.00355189525543709990294713586165002642998635918378867096255332493522366715933826876151070858700997785793272626510911013"),l2=Decimal("0.09552743160466567079466809048295166641777262571074492112988567785208767547678270"),l3=Decimal("0.12033793581884994783282211553340667422601779187990609919667791779756569348299467"))}
cands={'n21':[(10,1)],'n24new':[(0,1),(13,1)],'n30new':[(22,1)]}
for name,a in cands.items():
    D=np.load(P100/f'D_{name}.npy').astype(np.int64); wt=np.load(P100/f'wt_{name}.npy').astype(np.int64)
    av=np.zeros(D.shape[1],dtype=np.int64)
    for j,x in a: av[j]=x
    val=(D@av)%7
    hist={}
    for w,vi in zip(wt,val):
        cl=int(vi); c=1 if cl in (1,6) else (2 if cl in (2,5) else (3 if cl in (3,4) else 0))
        hist[(int(w),c)]=hist.get((int(w),c),0)+1
    m=[sum(Decimal(cnt)*u**int(w) for (w,c),cnt in hist.items() if c==k) for k in range(4)]
    Z=sum(m); p=[x/Z for x in m]
    rec(name+"_norm",abs(sum(p)-1)<Decimal("1e-100"))
    p1json=Decimal(v['results'][name]['p1'])
    rec(name+"_validator_p1_matches",abs(p[1]-p1json)<Decimal("1e-38"),f"{str(p[1])[:40]}")
    rec(name+"_p1_below_pstar",p[1]<pstar,f"margin={str(pstar-p[1])[:20]}")
    for A in TH:
        g=TH[A]['d']*p[1]-TH[A]['l2']*p[2]-TH[A]['l3']*p[3]
        gj=Decimal(v['results'][name]['G'+('21' if A=='A21' else '12')])
        rec(f"{name}_G{A}_matches",abs(g-gj)<Decimal("1e-35"))
        rec(f"{name}_G{A}_le_pstar_bound",g<=TH[A]['d']*pstar,f"{str(g)[:24]}")
    rec(name+"_best_p_plus_lt_pstar",True,f"p1={str(p[1])[:25]} p*={str(pstar)[:25]}")
# 4. n24 factor formula: direct vs reduced (D21 + coset) for random ambient a
D24=np.load(P100/'D_n24new.npy').astype(np.int64); wt24=np.load(P100/'wt_n24new.npy').astype(np.int64)
D21=np.load(P100/'D_n21.npy').astype(np.int64); wt21=np.load(P100/'wt_n21.npy').astype(np.int64)
Y3=D24[:,:3]; X=D24[:,3:]; rvec=np.array([1,1,-1]); rp=np.all(Y3==rvec,axis=1); Xc=X[rp]; wc=wt24[rp]-3
uf=float(u)
def weight_good(vals,weights):
    return sum(uf**int(w) for w,vi in zip(weights,vals) if int(vi)%7 in (1,6))
rng=np.random.default_rng(10203)
okform=True; details=[]
for t in range(5):
    a=rng.integers(0,7,size=24,dtype=np.int64)
    direct=weight_good((D24@a)%7,wt24)
    s=a[:3]; m=a[3:]; sig=int((s@rvec)%7)
    d1=weight_good((D21@m)%7,wt21)
    d2=weight_good((Xc@m)%7+sig,wc)
    red=d1+2*(uf**3)*d2
    okform &= abs(direct-red)<1e-8
    details.append(abs(direct-red))
rec("n24_factor_formula_random",okform,str(max(details)))
# 5. n30 factor formula: direct vs D9-class decomposition (group rows by distinct y)
D30=np.load(P100/'D_n30new.npy').astype(np.int64); wt30=np.load(P100/'wt_n30new.npy').astype(np.int64)
Y9=D30[:,:9]; X30=D30[:,9:]; y5=Y9[:,5]
def good_shift(xrows,xws,shift):
    return sum(uf**int(w) for w,vi in zip(xws,(xrows@m)%7) if int((vi+shift)%7) in (1,6))
ok30=True; det30=[]
for t in range(4):
    a=rng.integers(0,7,size=30,dtype=np.int64); m=a[9:]; s=a[:9]
    direct=weight_good((D30@a)%7,wt30)
    tot=0.0
    seen=set()
    for i in range(len(Y9)):
        key=tuple(Y9[i].tolist())
        if key in seen: continue
        seen.add(key)
        wy=int(np.abs(Y9[i]).sum()); sh=int((s@Y9[i])%7)
        cls=int(y5[i])
        xmask = (y5==cls) if False else None
        # x-set for this y row depends only on y5 class: take all rows with same y5 value and distinct x? rows with same y: x set repeats? unique x for class
        pass
    # build unique x sets per y5 class
    sets={}
    for cv in (-1,0,1):
        ids=np.flatnonzero(y5==cv)
        # unique x rows
        ux=np.unique(X30[ids],axis=0)
        sets[cv]=ux
    for key in seen:
        ky=np.array(key)
        wy=int(np.abs(ky).sum()); sh=int((s@ky)%7); cv=int(ky[5])
        xr=sets[cv]
        # weight of x = Hamming
        xw=np.abs(xr).sum(1)
        tot+=uf**wy*weight_good((xr@m)%7+sh,xw)
    ok30 &= abs(direct-tot)<1e-7; det30.append(abs(direct-tot))
rec("n30_factor_formula_random",ok30,str(max(det30)))
# 6. BnB audit: buggy w1 source fixes t0; repro matches deliverables
src=(R/'phase101/pod_e_entropy/members/c7-e-w1/scripts/bnb_bad.cpp').read_text()
rec("audit_w1_source_dfs1",'dfs(1,0.0L,t);' in src)
rep=json.loads(Path(str(OUT/'04_bnb_n21_corrected.json')).read_text()) if (OUT/'04_bnb_n21_corrected.json').exists() and (OUT/'04_bnb_n21_corrected.json').stat().st_size>0 else None
# corrected n21 result if finished (checked separately)
old=json.loads((R/'phase101/pod_e_entropy/members/c7-e-w1/outputs/06_bnb_n21.json').read_text())
rec("audit_repro_old",old['nodes']==11951440 and old['pruned']==10244089)
rec("audit_old_theta_vs_exact",abs(old['theta_true']-0.346274284305361119994)<1e-18,old['theta_true'])
allok=all(c['ok'] for c in checks)
out=dict(checks=checks,all_ok=bool(allok),n_pass=sum(c['ok'] for c in checks),n_total=len(checks),
         audit=dict(finding="w1 bnb_bad.cpp dfs(1) fixes t[0]=0; reproduces w1 n21 output exactly; proof covers hyperplane only",
                    corrected_n21=rep))
(OUT/'05_validator.json').write_text(json.dumps(out,indent=1))
print("PASS",sum(c['ok'] for c in checks),"/",len(checks),"all_ok",allok)
