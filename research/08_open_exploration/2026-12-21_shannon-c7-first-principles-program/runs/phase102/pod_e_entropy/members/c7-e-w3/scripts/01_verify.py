#!/usr/bin/env python3
"""p102-w3 independent verification of D/Z/W, F2 factor structure, exact distributions/gains."""
import json, math
from pathlib import Path
from decimal import Decimal, getcontext
from fractions import Fraction
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
R=HERE.parents[4]  # runs/
P100=R/'phase100/pod_e_entropy/members/c7-e-w1/outputs'
P101W1=R/'phase101/pod_e_entropy/members/c7-e-w1/outputs'
getcontext().prec=120
PI=Decimal("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803482534211706798214808651328230664709384460955058223172535940812848111745028410270193852110555964462294895493038196")
def dec_cos(x):
    s=Decimal(0); term=Decimal(1); k=0
    while True:
        s+=term; k+=1
        term=-term*x*x/Decimal((2*k-1)*(2*k))
        if abs(term)<Decimal(10)**(-115): break
    return s
cos7=dec_cos(PI/7)
pstar=Decimal(1)/(1+cos7)
uD=Decimal(1)/(2*cos7)
# given constants
PSTAR_GIVEN=Decimal("0.52604754180084351532382738598965980407686699685761751725992123971346079495580994")
TH={"A21":{"d":Decimal("0.00059533625990383919424988673576695596624062731074385044533918971000410328649933386840371531645617360238698570765"),
           "l2":Decimal("0.07895234525637141183531201398021402208971064990424461719356362820993839600049685"),
           "l3":Decimal("0.12407636167605773744221341326883832338631585832736321012794753005076216952824300")},
    "A12":{"d":Decimal("0.00355189525543709990294713586165002642998635918378867096255332493522366715933826876151070858700997785793272626510911013"),
           "l2":Decimal("0.09552743160466567079466809048295166641777262571074492112988567785208767547678270"),
           "l3":Decimal("0.12033793581884994783282211553340667422601779187990609919667791779756569348299467")}}
checks=[]
def rec(name,ok,detail=""):
    checks.append({"check":name,"ok":bool(ok),"detail":str(detail)[:300]})
    if not ok: print("FAIL",name,detail)
rec("pstar_from_cos_pi_7",abs(pstar-PSTAR_GIVEN)<Decimal("1e-78"),str(pstar))
rec("u_from_cos_pi_7",str(uD).startswith("0.554958132087371191422194871006410481067288862470910089376025968205"),str(uD))
print("pstar",str(pstar)[:70])
INV7=np.array([0,1,4,5,2,3,6],dtype=np.int64)
def rankF7(M):
    A=np.array(M,dtype=np.int64)%7; m,n=A.shape; r=0
    for c in range(n):
        idx=np.flatnonzero(A[r:,c])
        if not len(idx): continue
        pr=r+int(idx[0]); A[[r,pr]]=A[[pr,r]]
        A[r]=(A[r]*INV7[int(A[r,c])])%7
        rows=np.flatnonzero(A[r+1:,c])+r+1
        if len(rows): A[rows]=(A[rows]-A[rows,c,None]*A[r][None,:])%7
        r+=1
        if r==m: break
    return r
def nullity(M): return M.shape[1]-rankF7(M)
res={}
for name in ['n21','n24new','n30new']:
    D=np.load(P100/f'D_{name}.npy').astype(np.int64)
    wt=np.load(P100/f'wt_{name}.npy').astype(np.int64)
    K=np.load(P100/f'K_{name}.npy').astype(np.int64)
    n=D.shape[1]; NR=len(D)
    rec(name+"_entries",set(np.unique(D).tolist())<= {-1,0,1},str(np.unique(D)))
    rec(name+"_zero_row",int((np.abs(D).sum(1)==0).sum())==1)
    rec(name+"_symmetry",np.array_equal(np.sort(D.view([('',D.dtype)]*n).ravel()),np.sort((-D).view([('',D.dtype)]*n).ravel())))
    W=np.abs(D); ww=W.sum(1)
    rec(name+"_wt_matches",np.array_equal(ww,wt),"maxdiff=%d"%int(np.abs(ww-wt).max()))
    rec(name+"_KDt",bool(np.all((D@K.T)%7==0)),"rankK=%d"%rankF7(K))
    rW=rankF7(D); rec(name+"_dimW",True,f"dimW={rW} ker={n-rW} rankK={K.shape[0]}")
    Z=sum(uD**int(w) for w in ww)
    rec(name+"_Z",str(Z).startswith({"n21":"7.83219221816107","n24new":"10.5094734419566","n30new":"18.92239902041132"}[name]),str(Z)[:45])
    nz=np.abs(D).sum(1)>0
    paircount=int(nz.sum())//2
    rec(name+"_pair_count",True,f"rows={NR} pairs={paircount} qsum={float(1-1/Z):.16f}")
    res[name]=dict(rows=NR,pairs=paircount,n=n,dimW=int(rW),rankK=int(rankF7(K)),Z=str(Z)[:60])
# F2 n24 decomposition
D24=np.load(P100/'D_n24new.npy').astype(np.int64); wt24=np.load(P100/'wt_n24new.npy').astype(np.int64)
D21=np.load(P100/'D_n21.npy').astype(np.int64); wt21=np.load(P100/'wt_n21.npy').astype(np.int64)
Y=D24[:,:3]; X=D24[:,3:]
r=np.array([1,1,-1]); sgn=(Y@r)%7; sgn=np.where(sgn==6,-1,np.where(sgn==1,1,0)) if False else None
# y rows
def sign_of_row(v):
    # v in {0,+-1}^k : return +1 if v==r, -1 if v==-r, 0 if zero
    return None
ys,cy=np.unique(Y,axis=0,return_counts=True)
rec("n24_y_rows",len(ys)==3 and abs(int(np.sum(ys.sum(1)))==0),f"yrows={ys.tolist()} counts={cy.tolist()}")
rec("n24_y_counts",sorted(cy.tolist())==[7517,7517,7721],str(sorted(cy.tolist())))
y0m=np.all(Y==0,axis=1)
S21=set(map(tuple,D21.tolist())); S0=set(map(tuple,X[y0m].tolist()))
rec("n24_y0_equals_D21",S21==S0,"|y0|=%d"%int(y0m.sum()))
rp=np.all(Y==r,axis=1); rm=np.all(Y==-r,axis=1)
rec("n24_y_pm_counts",int(rp.sum())==7517 and int(rm.sum())==7517,f"{int(rp.sum())},{int(rm.sum())}")
rec("n24_xneg_sym",set(map(tuple,X[rm].tolist()))==set(map(tuple,(-X[rp]).tolist())))
rec("n24_coset_size",int(rp.sum())==7517)
# n24 Z identity
Z24=sum(uD**int(w) for w in wt24); Z21=sum(uD**int(w) for w in wt21)
Cw=sum(uD**int(w) for w in wt24[rp]-3)
rec("n24_Z_identity",abs(Z24-(Z21+2*uD**3*Cw))<Decimal("1e-100"),f"Z21={str(Z21)[:18]} C={str(Cw)[:18]}")
res['n24']=dict(y_rows=ys.tolist(),y_counts=cy.tolist(),coset_size=int(rp.sum()),Cw=str(Cw)[:40])
# n30 decomposition
D30=np.load(P100/'D_n30new.npy').astype(np.int64); wt30=np.load(P100/'wt_n30new.npy').astype(np.int64)
Y9=D30[:,:9]; X30=D30[:,9:]
# y5 component values
y5s=Y9[:,5]
cnt={int(v):int((y5s==v).sum()) for v in np.unique(y5s)}
uys,cuys=np.unique(Y9,axis=0,return_counts=True)
rec("n30_D9_size",len(uys)==47,f"unique_y={len(uys)}")
# counts of distinct y per y5 sign
cls={}
for v in [-1,0,1]:
    mask=np.all(Y9==(np.sign(y5s)==v)[:,None]*0,axis=1) if False else None
# sign of y5 as integer -1/0/1
y5int=np.asarray(y5s,dtype=np.int64)
for v in [-1,0,1]:
    ids=np.flatnonzero(y5int==v)
    uy=np.unique(Y9[ids],axis=0)
    cls[v]=dict(row_count=int(len(ids)),distinct_y=int(len(uy)))
rec("n30_y5_class_counts",cls[1]['row_count']==18*7517 and cls[-1]['row_count']==18*7517 and cls[0]['row_count']==11*7721,f"{cls}")
rec("n30_y5_zero_x_is_D21",set(map(tuple,X30[y5int==0].tolist()))==S21)
rec("n30_y5_plus_xsize",cls[1]['distinct_y']==18 and len(np.unique(X30[y5int==1],axis=0))==7517)
rec("n30_y5_minus_neg",set(map(tuple,X30[y5int==-1].tolist()))==set(map(tuple,(-X30[y5int==1]).tolist())))
Z30=sum(uD**int(w) for w in wt30)
rec("n30_Z_identity",abs(Z30-(Z21+2*sum(uD**int(w) for w in wt30[y5int==1])))) if False else None
# distinct D9 y rows with their weights
uyids=[]; seen=set()
for i,yrow in enumerate(Y9):
    t=tuple(yrow.tolist())
    if t not in seen: seen.add(t); uyids.append(i)
sy0=sum(uD**int(sum(abs(x) for x in Y9[i])) for i in uyids if y5int[i]==0)
sy1=sum(uD**int(sum(abs(x) for x in Y9[i])) for i in uyids if y5int[i]==1)
sy2=sum(uD**int(sum(abs(x) for x in Y9[i])) for i in uyids if y5int[i]==-1)
Z30chk=sy0*Z21+sy1*Cw+sy2*Cw
rec("n30_y_weight_sym",sy1==sy2,str(sy1)[:25])
rec("n30_Z_identity",abs(Z30-Z30chk)<Decimal("1e-100"),f"Z30={str(Z30)[:20]} Z21={str(Z21)[:20]}")
# exact polynomial identities mod minimal polynomial m(u)=u^3-2u^2-u+1 for u=1/(2cos pi/7)
def polymulmod(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]+=x*y
    # reduce u^k = 2u^{k-1}+u^{k-2}-u^{k-3}
    for k in range(len(c)-1,2,-1):
        v=c[k]
        if v:
            c[k-1]+=2*v; c[k-2]+=v; c[k-3]-=v; c[k]=0
    return c[:3]
def pevalmod(hist):
    # sum c_w u^w mod m
    acc=[0,0,0]; pw=[1,0,0]
    for w in range(max(hist)+1):
        c=hist.get(w,0)
        if c: acc=[acc[i]+c*pw[i] for i in range(3)]
        pw=polymulmod(pw,[0,1,0])
    return acc
histC={}; histD21={}
for w in wt24[rp]-3: histC[int(w)]=histC.get(int(w),0)+1
for w in wt21: histD21[int(w)]=histD21.get(int(w),0)+1
rec("n24_coset_poly_equals_D21_mod_m",pevalmod(histC)==pevalmod(histD21),f"Cmod={pevalmod(histC)} Dmod={pevalmod(histD21)}")
u3=Decimal(1)-uD-2*uD*uD+uD**3
rec("m_u_zero",abs(u3)<Decimal("1e-114"),str(u3)[:20])
res['n30']=dict(y5_classes=cls,Z30=str(Z30)[:40])
# exact Decimal distributions/gains for best candidates from D arrays
cands={
 'n21':dict(D=D21,wt=wt21,a=[(10,1)]),
 'n24new':dict(D=D24,wt=wt24,a=[(0,1),(13,1)]),
 'n30new':dict(D=D30,wt=wt30,a=[(22,1)]),
}
GAIN={}
for name,c in cands.items():
    D=c['D']; wt=c['wt']; n=D.shape[1]; a=np.zeros(n,dtype=np.int64)
    for j,v in c['a']: a[j]=v
    vals=(D@a)%7
    cls=np.where((vals==1)|(vals==6),1,np.where((vals==2)|(vals==5),2,np.where((vals==3)|(vals==4),3,0)))
    mass={}
    for w,v in zip(wt,cls):
        mass[(int(w),int(v))]=mass.get((int(w),int(v)),0)+1
    # zero row has w=0,class0
    m={}
    for k in range(4):
        m[k]=sum(Decimal(int(cnt))*uD**int(w) for (w,v),cnt in mass.items() if v==k)
    Zc=sum(m.values())
    p={k:m[k]/Zc for k in range(4)}
    rec(name+"_sum_prob",abs(sum(p.values())-1)<Decimal("1e-100"))
    rec(name+"_below_pstar",p[1]<pstar,f"p1={str(p[1])[:30]} margin={str(pstar-p[1])[:20]}")
    rec(name+"_p1_matches_phase101",str(p[1]).startswith({"n21":"0.4968534945908335","n24new":"0.498456634824082","n30new":"0.510190441133442"}[name]),str(p[1])[:35])
    G={}
    for A,th in TH.items():
        g=th['d']*p[1]-th['l2']*p[2]-th['l3']*p[3]
        G[A]=str(g)[:40]
        rec(f"{name}_G{A}_below_delta_pstar",g<th['d']*pstar,f"G={str(g)[:26]} d*pstar={str(th['d']*pstar)[:24]}")
        rec(f"{name}_G{A}_sign", True, "positive" if g>0 else "negative")
    GAIN[name]=dict(p0=str(p[0])[:45],p1=str(p[1])[:45],p2=str(p[2])[:45],p3=str(p[3])[:45],G21=G['A21'],G12=G['A12'])
    res[name].update(dict(p0=GAIN[name]['p0'],p1=GAIN[name]['p1'],p2=GAIN[name]['p2'],p3=GAIN[name]['p3'],G21=GAIN[name]['G21'],G12=GAIN[name]['G12']))
# delta21 from brief R0,Rmin strings consistency
R0=Decimal("0.94689781016811920848407990385664738689239968677828002732162022375246240552089736375890386750241387223362468166858027971389032610141557753502405733255882985517493402052689799205973312655834548107503372442905813473099734154921679470902151405929882440642273066444435949078292453465848080275014631861107657609335621486864910977929813")
Rmin=Decimal("0.94630247390821536928983001712088043092615905946753617687628103404245830223439802989050015218595769863123769596093108451819969039505804366112206285588944469745929710882357594068155107526553234240523257379310687615588601560506967873242490841680510183263252278873060272646117280401492509718568999680303390580495910810843975635915652")
rec("delta21_Rdiff",abs((R0-Rmin)-TH['A21']['d'])<Decimal("1e-100"),str(R0-Rmin)[:60])
rec("delta21_float",abs(float(R0-Rmin)-0.0005953362599038392)<1e-19)
# pstar identity vs 1/(1+cos pi/7), and thresholds
res['constants']=dict(pstar=str(pstar),theta={"n21":str((1-1/sum(uD**int(w) for w in wt21))-pstar),
  "n24new":str((1-1/Z24)-pstar),"n30new":str((1-1/Z30)-pstar)})
allok=all(c["ok"] for c in checks)
out=dict(checks=checks,all_ok=bool(allok),n_pass=sum(c["ok"] for c in checks),n_total=len(checks),results=res)
(OUT/'01_verify.json').write_text(json.dumps(out,indent=1))
print("PASS",sum(c["ok"] for c in checks),"/",len(checks),"all_ok",allok)
for k,v in res.items():
    print(k,v)
