#!/usr/bin/env python3
r"""Phase26: equality crystals for R_J(p)=sum_a w_a R_J(p_a) on C7^{boxtimes n}, u1."""
import itertools, json, math, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
U=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U); LN=math.log(1/U)
def W1(s=U):
    W=np.zeros((7,7))
    for i in range(7): W[i,i]=1; W[i,(i+1)%7]=s; W[i,(i-1)%7]=s
    return W
def ops(n,s=U):
    W=W1(s); D=np.zeros((7,7))
    for i in range(7): D[i,(i+1)%7]=s; D[i,(i-1)%7]=s
    for _ in range(n-1): W=np.kron(W,W1(s))
    M1=np.zeros_like(W)
    for site in range(n):
        mats=[D if j==site else W1(s) for j in range(n)]
        M=mats[0]
        for j in range(1,n): M=np.kron(M,mats[j])
        M1+=M
    digs=np.array([[(x//(7**(n-1-t)))%7 for t in range(n)] for x in range(7**n)],dtype=np.int8)
    return W,M1,digs
OPS={n:ops(n) for n in [1,2,3]}
def ev(p,n,s=U):
    W,M1,digs=OPS[n]; p=np.maximum(np.asarray(p,float),0); p=p/p.sum(); m=float(p@(W@p))
    E=float(p@(M1@p))/m if m>0 else 0.0; target=E*math.log(1/s)
    supp=np.where(p>1e-14)[0]; EC=np.zeros(n); Elog=np.zeros(n)
    for x in supp:
        px=float(p[x]); ent=[(y,float(p[y])*float(W[x,y])) for y in range(7**n) if W[x,y]!=0 and p[y]>1e-14]
        rs=sum(v for y,v in ent)
        if rs<=0: continue
        row=[(y,v/rs) for y,v in ent]
        def rec(i,pref,prob):
            groups={}
            for y,v in row:
                if i==0 or tuple(int(t) for t in digs[y][:i])==pref: groups[int(digs[y][i])]=groups.get(int(digs[y][i]),0.0)+v
            tot=sum(groups.values())
            if tot<=0: return
            C=sum((val/tot)**2 for val in groups.values()); EC[i]+=px*prob*C; Elog[i]+=px*prob*(-math.log(C))
            if i<n-1:
                for a,val in groups.items():
                    if val>0: rec(i+1,pref+(a,),val)
        rec(0,(),1.0)
    RJ=float(-np.sum(np.log(EC))-target) if np.all(EC>0) else None; R2=float(np.sum(Elog)-target)
    return {'n':n,'m':m,'E_adj':E,'target':target,'EC':[float(x) for x in EC],'R_J':RJ,'R2':R2,'support':int(len(supp))}
def slices(p,n):
    p=np.asarray(p,float); p=p/p.sum(); arr=p.reshape([7]*n); out=[]
    for a in range(7):
        sl=arr[a].ravel(); w=float(sl.sum())
        if w<=1e-15: continue
        st=ev(sl/(w),n-1) if n>1 else None
        out.append({'a':a,'w':w,'R_J':0.0 if st is None else st['R_J'],'m':1.0 if st is None else st['m'],'support':1 if st is None else st['support']})
    return out
def is_ind_set(S,adj):
    S=list(S)
    return all(not adj[i,j] for ii,i in enumerate(S) for j in S[ii+1:])
def surplus(p,n):
    p=np.asarray(p,float); p=p/p.sum(); st=ev(p,n); ss=slices(p,n)
    wsum=sum(z['R_J']*z['w'] for z in ss); D=st['R_J']-wsum
    first=np.flatnonzero(p.reshape(7,-1).sum(axis=1)>1e-15)
    first_ind=all(((a-b)%7) not in (1,6) for ii,a in enumerate(first) for b in first[ii+1:])
    return {'stats':st,'n_slices':len(ss),'weighted_RJ':wsum,'surplus_D':D,'first_support':[int(x) for x in first],'first_marginal_independent':bool(first_ind),'slices':ss}
out={}
# independent sets S1={0,2,4} product sets
S1=[0,2,4]; Wn={n:OPS[n][0] for n in [1,2,3]}
S={1:S1,2:[a*7+b for a in S1 for b in S1],3:[a*49+b*7+c for a in S1 for b in S1 for c in S1]}
for n in [1,2,3]:
    adj=(Wn[n]-np.eye(7**n))>0
    rec={'set_size':len(S[n]),'independent':bool(is_ind_set(S[n],adj)),'tested':[]}
    rng=np.random.default_rng(100+n)
    weights_list=[('uniform',np.ones(len(S[n]))/len(S[n]))]+[('dirichlet%d'%k,rng.dirichlet(np.ones(len(S[n])))) for k in range(3)]
    for nm,w in weights_list:
        p=np.zeros(7**n); p[S[n]]=w
        if n>=2:
            sr=surplus(p,n); rec['tested'].append({'weights':nm,'R_J':sr['stats']['R_J'],'R2':sr['stats']['R2'],'target':sr['stats']['target'],'EC_minmax':[min(sr['stats']['EC']),max(sr['stats']['EC'])],'E_adj':sr['stats']['E_adj'],'surplus_D':sr['surplus_D'],'first_marginal_independent':sr['first_marginal_independent'],'n_slices':sr['n_slices'],'weighted_RJ':sr['weighted_RJ'],'all_slices_crystal':all(abs(z['R_J'])<1e-10 for z in sr['slices'])})
        else:
            st=ev(p,1); rec['tested'].append({'weights':nm,'R_J':st['R_J'],'R2':st['R2'],'target':st['target'],'EC_minmax':[min(st['EC']),max(st['EC'])],'E_adj':st['E_adj']})
    out['crystal_n%d'%n]=rec
# product family B: w on independent S1 (n1) tensor arbitrary r
rng=np.random.default_rng(7)
wS=np.array([.2,.3,.5]); wvec=np.zeros(7); wvec[S1]=wS
rn1=np.ones(7)/7
p_n2=np.kron(wvec,rn1)
p_n3=np.kron(wvec,np.ones(49)/49)
out['product_crystal_tensor_rest']={'n2_w_independent_x_uniform7':surplus(p_n2,2),'n3_w_independent_x_uniform49':surplus(p_n3,3)}
# arbitrary differing slices with first marginal independent (n2)
p_diff=np.zeros(49); rng=np.random.default_rng(9)
r_u=np.ones(7)/7; r_ind=np.zeros(7); r_ind[S1]=1/3; r_d=np.zeros(7); r_d[0]=1.0
for a,w_a,r in [(0,.2,r_u),(2,.3,r_ind),(4,.5,r_d)]: p_diff[a*7:(a+1)*7]=w_a*r
out['diff_slices_first_independent']=surplus(p_diff,2)
# uniform full, uniform on union of disjoint crystals n1 and n2
pfull1=np.ones(7)/7; pfull2=np.ones(49)/49
out['full_uniform']={'n1':ev(pfull1,1),'n2':surplus(pfull2,2)}
union1=np.ones(7); union1[6]=0; union1=union1/union1.sum()  # S1 union {1,3,5} = {0,1,2,3,4,5}
out['union_crystals_n1']=ev(union1,1)
# random distributions/supports n1,n2; search D=0 beyond families
rng=np.random.default_rng(123); recs=[]
# n1 all supports/sample random weights; n1 D = R_J(p)-R_J(p) slices? n=1 slice n0 R_J=0, surplus=R_J; equality D=0 iff R_J=0
for t in range(60):
    p=rng.dirichlet(np.ones(7)); st=surplus(p,1) if False else None
    st=ev(p,1); recs.append({'n':1,'kind':'dirichlet_full','R_J':st['R_J'],'E_adj':st['E_adj'],'D':st['R_J']})
for t in range(120):
    n=2; p=rng.dirichlet(np.ones(49)); sr=surplus(p,2); recs.append({'n':2,'kind':'dirichlet_full','R_J':sr['stats']['R_J'],'E_adj':sr['stats']['E_adj'],'D':sr['surplus_D'],'first_ind':sr['first_marginal_independent']})
for t in range(100):
    n=2; k=int(rng.integers(1,15)); supp=rng.choice(49,size=k,replace=False); p=np.zeros(49); p[supp]=rng.dirichlet(np.ones(k)); sr=surplus(p,2)
    adj=(Wn[2]-np.eye(49))>0; indep=is_ind_set(supp,adj)
    recs.append({'n':2,'kind':'random_support','k':k,'indep_support':bool(indep),'R_J':sr['stats']['R_J'],'E_adj':sr['stats']['E_adj'],'D':sr['surplus_D'],'first_ind':sr['first_marginal_independent']})
for t in range(30):
    n=3; p=rng.dirichlet(np.ones(343)); sr=surplus(p,3); recs.append({'n':3,'kind':'dirichlet_full','R_J':sr['stats']['R_J'],'E_adj':sr['stats']['E_adj'],'D':sr['surplus_D'],'first_ind':sr['first_marginal_independent']})
out['random_search']=recs
# summarize equality D=0 cases outside predicted
def pred_eq(r):
    if r['n']==1: return r['E_adj']<1e-12
    return (r.get('indep_support',False) or r.get('first_ind',False))
out['random_summary']={'n_total':len(recs),'n_D_zero':sum(abs(r['D'])<1e-9 for r in recs),'D_zero_outside_pred':sum(abs(r['D'])<1e-9 and not pred_eq(r) for r in recs),'min_D_positive':min((r['D'] for r in recs if r['D']>1e-9),default=None),'min_D_all':min(r['D'] for r in recs)}
# P_n membership residual for equality reps
W3=OPS[3][0]; W2=OPS[2][0]; W1m=OPS[1][0]; m1=1/TH; m2=1/TH**2; m3=1/TH**3
def pres(p,n):
    W=OPS[n][0]; m=(1/TH)**n; r=float(np.linalg.norm(W@p-m*np.ones(7**n)))
    return {'n':n,'residual_Wp_m1_l2':r,'max_abs_residual':float(np.max(np.abs(W@p-m))),'m':m,'p_min':float(np.min(p))}
pS1=np.zeros(7); pS1[S1]=1/3
pS2=np.zeros(49); pS2[S[2]]=1/9
pS3=np.zeros(343); pS3[S[3]]=1/27
out['P_n_membership']={'crystal_n1':pres(pS1,1),'crystal_n2':pres(pS2,2),'crystal_n3':pres(pS3,3),'product_crystal_x_uniform7':pres(p_n2,2)}
# direct Wp values for crystal n1
out['P_n_membership']['crystal_n1_Wp_values']=[float(x) for x in (W1m@pS1)]
with open(OUT/'01_equality_crystals.json','w') as f: json.dump(out,f,indent=2)
print('crystal tests:')
for n in [1,2,3]:
    rec=out['crystal_n%d'%n]; print(' n',n,'size',rec['set_size'],'indep',rec['independent'])
    for z in rec['tested'][:2]: print('  ',z)
print('product n2',out['product_crystal_tensor_rest']['n2_w_independent_x_uniform7']['stats']['R_J'],'D',out['product_crystal_tensor_rest']['n2_w_independent_x_uniform7']['surplus_D'])
print('product n3',out['product_crystal_tensor_rest']['n3_w_independent_x_uniform49']['stats']['R_J'],'D',out['product_crystal_tensor_rest']['n3_w_independent_x_uniform49']['surplus_D'])
print('diff slices',out['diff_slices_first_independent']['stats']['R_J'],out['diff_slices_first_independent']['weighted_RJ'],out['diff_slices_first_independent']['surplus_D'])
print('random summary',out['random_summary']); print('P_n',out['P_n_membership'])
