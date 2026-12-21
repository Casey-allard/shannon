#!/usr/bin/env python3
"""Phase 16 / w4: core vectorized R_phi/R2 evaluator at u1 n=3."""
import itertools,json,math,pathlib
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_core_values.json'
P=7;n=3
U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1); M=TH**(-n); TARGET=None
# W=W_{u1}^{otimes 3}
W1=np.zeros((P,P))
for i in range(P):
    W1[i,i]=1.0; W1[i,(i+1)%P]=U1; W1[i,(i-1)%P]=U1
W=np.array([[1.0]])
for _ in range(n): W=np.kron(W,W1)
verts=list(itertools.product(range(P),repeat=n))
Hidx=[i for i,v in enumerate(verts) if (v[0]+2*v[1]+3*v[2])%P==0]
pH=np.zeros(P**n); pH[Hidx]=1/49
# adjacency count matrix a(x,y) for q energy
A=np.zeros((P,P))
for i in range(P): A[i,(i+1)%P]=A[i,(i-1)%P]=1.0
O7=np.ones((P,P))
A3=np.zeros((P**n,P**n))
for coord in range(n):
    mats=[A if j==coord else O7 for j in range(n)]
    term=np.array([[1.0]])
    for mat in mats: term=np.kron(term,mat)
    A3=A3+term
# Target = n Lambda ln(1/u1); Lambda=E_q[a]/n. For p in face q; compute target from q at a point.
# For any p in face m=M; E_q[a]=sum q*A3.
LN1U=math.log(1/U1)

def phi_vec(C):
    C=np.asarray(C,dtype=float); C=np.clip(C,1/7,1.0)
    best=np.full(C.shape,np.inf)
    for m in range(1,8):
        best=np.minimum(best, np.where(np.abs(C-1/m)<1e-13, math.log(m), best))
        if m==1: continue
        for k in range(1,m):
            p=k/m; var=C/m-1.0/(m*m)
            ok=var>=-1e-14
            var=np.maximum(var,0.0)
            d=np.sqrt(var/(p*(1-p)))
            b=1/m+(1-p)*d; a=1/m-p*d
            ok=ok&(a>=-1e-12)&(b>=-1e-12)
            aa=np.maximum(a,0.0); bb=np.maximum(b,0.0)
            H=np.zeros_like(C)
            mask=bb>0; H[mask]-=k*bb[mask]*np.log(bb[mask])
            mask=aa>0; H[mask]-=(m-k)*aa[mask]*np.log(aa[mask])
            best=np.where(ok, np.minimum(best,H), best)
    return best

def eval_R(p,need_rows=False):
    p=np.asarray(p,dtype=float)
    Q=(p[:,None]*p[None,:]*W)/M
    # target fixed for face points; but for off-face finite diff tangent sum=0 etc m should stay M linearly; use M constant
    Ephi=0.0; Eneg=0.0; EH=0.0; Eadj=0.0
    rows=[]
    for i in range(n):
        # reshape Q as (N, 7^i, 7, 7^(n-i-1)); sum future suffix
        pref_count=7**i; future=7**(n-i-1)
        mass=Q.reshape(p.size,pref_count,7,future).sum(axis=3)
        Ppref=mass.sum(axis=2)
        mask=Ppref>1e-15
        dist=np.zeros_like(mass)
        dist[mask]=mass[mask]/Ppref[mask,None]
        w=Ppref[mask]
        C=(dist[mask]*dist[mask]).sum(axis=1)
        Ep=float(np.sum(w*phi_vec(C)))
        En=float(np.sum(w*(-np.log(C))))
        Hq=-np.sum(np.where(dist[mask]>0,dist[mask]*np.log(np.where(dist[mask]>0,dist[mask],1.0)),0.0),axis=1)
        Eh=float(np.sum(w*Hq))
        Ephi+=Ep; Eneg+=En; EH+=Eh
        rows.append({'i':i,'E_phi':Ep,'E_neglnC':En,'E_H':Eh,'C_mean':float(np.sum(w*C))})
    Ea=float(np.sum(Q*A3))
    target=Ea*LN1U
    return {'Ephi':Ephi,'Eneg':Eneg,'EH':EH,'Ea':Ea,'target':target,'Rphi':Ephi-target,'R2':Eneg-target,'rows':rows}

if __name__=='__main__':
    rH=eval_R(pH)
    print('H',json.dumps(rH,indent=1))
    u=np.ones(P**n)/(P**n)
    ru=eval_R(u); print('uniform',ru['Rphi'],ru['R2'],ru['Ephi'],ru['target'])
    # verify target via p_H formula
    print('target',TARGET,'EphiH',rH['Ephi'],'EnegH',rH['Eneg'])
    OUT.write_text(json.dumps({'H':rH,'uniform':ru,'u1':U1,'theta':TH,'m':M},indent=2)+'\n')
