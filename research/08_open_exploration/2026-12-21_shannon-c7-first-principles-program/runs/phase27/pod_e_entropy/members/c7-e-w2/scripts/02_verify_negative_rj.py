"""Independent verification of negative R_J for a hitting 2D K (uniform K^perp)."""
import itertools,json,math
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
u=1.0/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log
v1=np.array([4,2,1,4,3,0]); v2=np.array([4,3,1,1,0,2])
# hitting check all 48 nonzero combos
hits=[]
for a in range(7):
    for b in range(7):
        if a==0 and b==0: continue
        k=(a*v1+b*v2)%7
        hits.append(any(x in (3,4) for x in k))
print("hitting all 48:",all(hits), "n allowed vectors",sum(hits))
# D6 intersection nonzero? D6={0,+-1,+-2}^6
Dvals=[0,1,2,5,6]
intd=0
for a in range(7):
    for b in range(7):
        if a==0 and b==0: continue
        k=(a*v1+b*v2)%7
        if all(int(x) in Dvals for x in k): intd+=1
print("K nonzero in B^6 (D6) count:",intd)
# H=K^perp list and H cap cube
H=[]
for x in itertools.product(range(7),repeat=6):
    xv=np.array(x)
    if int(v1@xv)%7==0 and int(v2@xv)%7==0: H.append(x)
print("|H|",len(H))
Hcube=[]
for h in itertools.product((-1,0,1),repeat=6):
    hv=np.array(h)%7
    if int(v1@hv)%7==0 and int(v2@hv)%7==0: Hcube.append(h)
print("Hcapcube",len(Hcube),Hcube)
wt=[sum(1 for t in h if t!=0) for h in Hcube]; weights=[u**w for w in wt]; z=sum(weights); q=[w/z for w in weights]
E=sum(qi*w for qi,w in zip(q,wt)); Lam=E/6; target=6*Lam*ln(1/u); Cfull=sum(qi*qi for qi in q); Rfull=-ln(Cfull)-target
# independent sequential recursion using coordinate values h_i in {-1,0,1} for prefix matching
EC=[0.0]*6; Elog=[0.0]*6
def rec(i,pref,indices):
    if i==6: return
    groups={}
    for j in indices: groups.setdefault(Hcube[j][i],[]).append(j)
    tot=sum(q[j] for idx in groups.values() for j in idx)
    if tot<=0: return
    for a,idxs in groups.items():
        w=sum(q[j] for j in idxs); pr=w/tot
        EC[i]+=pr*pr
        # Wait weighting over prefixes needs conditional distribution; recursive call needs prefix probability
        pass
# proper recursion with prefix probability
EC=[0.0]*6; Elog=[0.0]*6
def rec2(i,indices,prob):
    groups={}
    for j in indices: groups.setdefault(Hcube[j][i],[]).append(j)
    tot=sum(q[j] for idx in groups.values() for j in idx)
    if tot<=0: return
    for a,idxs in groups.items():
        w=sum(q[j] for j in idxs); pr=w/tot; C=sum((w2/tot)**2 for w2 in [sum(q[j] for j in idx2) for idx2 in groups.values()])
        # accumulate once per node, not per group
        pass
# simpler recursive expectation accumulating with prefix probability
EC=[0.0]*6; Elog=[0.0]*6
def rec3(i,indices,prob):
    if i==6: return
    groups={}
    for j in indices: groups.setdefault(Hcube[j][i],[]).append(j)
    ws={a:sum(q[j] for j in idxs) for a,idxs in groups.items()}
    tot=sum(ws.values())
    if tot<=0: return
    C=sum((w/tot)**2 for w in ws.values())
    EC[i]+=prob*C; Elog[i]+=prob*(-ln(C))
    for a,idxs in groups.items():
        if i<5: rec3(i+1,idxs,prob*ws[a]/tot)
rec3(0,list(range(len(Hcube))),1.0)
RJ=-sum(ln(x) for x in EC)-target; R2=sum(Elog)-target
print("E",E,"Lambda",Lam,"target",target,"C_full",Cfull,"R_full",Rfull)
print("EC",EC,"R_J",RJ,"R2",R2)
print("H-L actual",ln(2401)-6*ln(theta))
# direct joint q check via x=0 only: K_0(y)=p_yW/m for y in H; verify row sum and E using direct H states differences
p={x:1/2401 for x in H}; m=theta**(-6)
# K row x=0: y in H with coords in {-1,0,1}; weight p_y u^wt(y)/m
qdict={y:float(p[y])*(u**sum(1 for t in y if t!=0))/m for y in H if all(t in (0,1,6) for t in y)}
print("direct row sum",sum(qdict.values()),"row support",len(qdict),"Cx",sum(v*v for v in qdict.values()))
print("row weights check q vs Hcube", sorted([(tuple((-1 if t==6 else t) for t in y),qdict[y]) for y in qdict])[:3])
out={"v1":v1.tolist(),"v2":v2.tolist(),"hitting_count":sum(hits),"K_nonzero_in_B6":intd,"H_size":len(H),"Hcube_size":len(Hcube),"Hcube":Hcube,"wt_counts":{str(w):wt.count(w) for w in sorted(set(wt))},"E_a":E,"Lambda":Lam,"target":target,"C_full":Cfull,"R_full":Rfull,"EC":EC,"R_J":RJ,"R2":R2,"H_minus_L_actual":ln(2401)-6*ln(theta)}
(OUT/"02_verify_negative_rj.json").write_text(json.dumps(out,indent=2))
