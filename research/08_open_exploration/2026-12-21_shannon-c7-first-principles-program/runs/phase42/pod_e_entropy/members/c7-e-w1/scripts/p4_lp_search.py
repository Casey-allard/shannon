#!/usr/bin/env python3
"""Phase-42 w1: full P4 face LP A=R^{tensor4} (625x2401,nnz50625),
b=theta^-4 1; verify known crystals; sample random-objective HiGHS vertices;
evaluate arbitrary face p R2/Rphi by dense prefix DP."""
import sys, os, json, math, time, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.sparse import csr_matrix, kron
from scipy.optimize import linprog
from phi_collision import phi
from entropy_lib import tensor_W, adj_count_matrix, U1, THETA, OUT
u=U1; theta=THETA; N=7**4; M=5**4; W=tensor_W(u,4); WA=W*adj_count_matrix(4)

def eval_p(p):
    p=np.asarray(p,float); m=float(p@W@p); K=(p[None,:]*W)/m; Kt=K.reshape((N,7,7,7,7))
    EC=np.zeros(4); EL=np.zeros(4); EH=np.zeros(4); EP=np.zeros(4)
    for i in range(4):
        axes=tuple(range(i+2,5)); counts=Kt.sum(axis=axes) if axes else Kt.copy()
        den=counts.sum(axis=-1); num=(counts*counts).sum(axis=-1); mask=den>1e-13
        d=np.where(mask,den,1.0); C=np.where(mask,num/(d*d),1.0)
        qs=counts/d[...,None]; qpos=qs>1e-300; qsafe=np.where(qpos,qs,1.0); logs=np.where(qpos,qsafe*np.log(qsafe),0.0); H=-logs.sum(axis=-1)
        pshape=(N,)+(1,)*i; px=p.reshape(pshape); weights=px*den
        EC[i]=float((px*np.where(mask,num/d,0.0)).sum())
        EL[i]=float((weights*np.where(mask,-np.log(C),0.0)).sum())
        EH[i]=float((weights*H).sum())
        # phi loop over active atoms
        Cact=C[mask]; Wact=weights[mask]; phi_vals=np.fromiter((phi(float(c)) for c in Cact),dtype=float,count=len(Cact))
        EP[i]=float((Wact*phi_vals).sum())
    E=float(p@WA@p/m); target=E*math.log(1/u)
    Cfull=float((p*(K*K).sum(axis=1)).sum())
    return dict(m=float(m),Ea=E,target=float(target),EC=EC.tolist(),EL=EL.tolist(),EH=EH.tolist(),Ephi=EP.tolist(),C_full=Cfull,
                R_J=float(np.sum(-np.log(EC))-target),R2=float(EL.sum()-target),R_phi=float(EP.sum()-target),R_full=float(-math.log(Cfull)-target),HminusL=float(EH.sum()-target))

def kperp_p(K,n=4):
    Kmod=np.array(K,dtype=np.int64)%7
    allv=np.array(list(itertools.product(range(7),repeat=n)),dtype=np.int64)
    idx=np.where(np.all((allv@Kmod.T)%7==0,axis=1))[0]; p=np.zeros(7**n); p[idx]=1/len(idx); return p,len(idx)

def main():
    t0=time.time(); W1=tensor_W(u,1); R=W1[:5,:]
    A=csr_matrix(R)
    for _ in range(3): A=kron(A,csr_matrix(R),format='csr')
    b=(theta**-4)*np.ones(M)
    out={'A_shape':list(A.shape),'A_nnz':int(A.nnz),'b_value':float(theta**-4),'R_rank':int(np.linalg.matrix_rank(R)),'theoretical_rank':M}
    print('A',A.shape,A.nnz,'rank',np.linalg.matrix_rank(R),flush=True)
    den=5-u-u*u; p1=np.zeros(7); p1[0]=1/den; p1[1]=p1[2]=(1-u)/den; p1[3]=1/den; p1[5]=(1+u-u*u)/den
    p14=np.kron(np.kron(p1,p1),np.kron(p1,p1))
    S3=[x[0]*49+x[1]*7+x[2] for x in itertools.product(range(7),repeat=3) if (x[0]+2*x[1]+3*x[2])%7==0]
    pH=np.zeros(343); pH[S3]=1/49; pHp1=np.kron(pH,p1)
    known={}
    for nm,p in [('p1^4',p14),('Hxp1',pHp1)]:
        tt=time.time(); r=eval_p(p); known[nm]=dict(support=int((p>1e-13).sum()),sum=float(p.sum()),A_resid=float(np.max(np.abs(A@p-b))),eval=r,wall=round(time.time()-tt,2)); print('KNOWN',nm,'R2',r['R2'],'Rphi',r['R_phi'],'time',known[nm]['wall'],flush=True)
    out['known']=known
    rng=np.random.default_rng(4201); verts=[]
    nsolve=30
    for k in range(nsolve):
        if k<20: c=rng.standard_normal(N); kind='gauss'
        elif k<25:
            c=np.zeros(N); idx=rng.choice(N,size=200,replace=False); c[idx]=rng.standard_normal(200); kind='sparse200'
        else:
            # structured objective: maximize/minimize mass on a random subset / random crystal-like indicator
            c=np.zeros(N); idx=rng.choice(N,size=20,replace=False); c[idx]=rng.choice([-1.0,1.0],size=20); kind='sparse20pm'
        tt=time.time(); res=linprog(c,A_eq=A,b_eq=b,bounds=(0,None),method='highs',options={'presolve':True}); ts=time.time()-tt
        if not res.success:
            verts.append(dict(k=k,kind=kind,status=int(res.status),success=False,message=str(res.message),solve_wall=round(ts,2))); print('SOLVE FAIL',k,res.status,flush=True); continue
        p=res.x; supp=p>1e-10; tt=time.time(); r=eval_p(p); te=time.time()-tt
        rec=dict(k=k,kind=kind,status=int(res.status),success=True,objective=float(res.fun),solve_wall=round(ts,3),eval_wall=round(te,3),support=int(supp.sum()),sum=float(p.sum()),minp=float(p.min()),maxp=float(p.max()),A_resid=float(np.max(np.abs(A@p-b))),metrics=r)
        verts.append(rec)
        print('V',k,kind,'supp',rec['support'],'R2',round(r['R2'],9),'Rphi',round(r['R_phi'],9),'solve',rec['solve_wall'],'eval',rec['eval_wall'],flush=True)
    out['vertices']=verts
    ok=[v for v in verts if v.get('success')]
    if ok:
        bestR2=min(ok,key=lambda v:v['metrics']['R2']); bestRphi=min(ok,key=lambda v:v['metrics']['R_phi']); bestRJ=min(ok,key=lambda v:v['metrics']['R_J'])
        out['summary']={'n_solves':nsolve,'n_success':len(ok),'min_R2':bestR2['metrics']['R2'],'min_R2_k':bestR2['k'],'min_Rphi':bestRphi['metrics']['R_phi'],'min_Rphi_k':bestRphi['k'],'min_RJ':bestRJ['metrics']['R_J'],'min_RJ_k':bestRJ['k'],
         'support_min':min(v['support'] for v in ok),'support_max':max(v['support'] for v in ok),'support_values':sorted(set(v['support'] for v in ok)),
         'solve_wall_total':round(sum(v['solve_wall'] for v in ok),2),'eval_wall_total':round(sum(v['eval_wall'] for v in ok),2)}
        print('SUMMARY',out['summary'],flush=True)
    out['wall']=round(time.time()-t0,2)
    with open(OUT/'p4_lp_search.json','w') as f: json.dump(out,f,indent=1)
    print('wrote wall',out['wall'])
if __name__=='__main__': main()
