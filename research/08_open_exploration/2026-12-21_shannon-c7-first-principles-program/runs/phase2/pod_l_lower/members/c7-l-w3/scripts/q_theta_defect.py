#!/usr/bin/env python3
"""q_theta_defect.py -- optimal dual/spectral data of Q_H and Fourier-defect / umbrella tests.

Q_H = Cayley graph on Z7^2 with connection set S_H from H=<(1,2,3)>; theta_Q=theta(C7)^3/7.
Solves the translation-invariant dual LP for theta(Q_H), extracts w(a)=theta_Q+Yhat(a),
builds the flat orthonormal representation G=(M+J)/theta_Q, and computes:
  * theta(Q_H)=theta_Q, number of positive dual eigenvalues, min/max positive;
  * Fourier defect phi_Q for all 735 maximum independent 4-sets;
  * umbrella identity for an alpha=4 set and for a greedy 16-set in Q_H^2;
  * Fourier defect phi_{Q^2} for the 16-set using the explicit product dual
    muhat_2(a)=w(a1)w(a2)-49^2 delta_{a,0}.
Outputs: outputs/q_theta_defect.json
"""
import itertools, json, math, os, random
import numpy as np
from scipy.optimize import linprog
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); os.makedirs(OUT,exist_ok=True)
P=7; TH=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); THQ=TH**3/7
B=(1,2,3)
red=lambda x: ((x[1]-x[0]*B[1])%P,(x[2]-x[0]*B[2])%P)
S=sorted({red(x) for x in itertools.product((-1,0,1),repeat=3) if any(x)})
Sset=set(S); S0=Sset|{(0,0)}
chars=list(itertools.product(range(7),repeat=2)); V=chars; idx={v:i for i,v in enumerate(V)}; N=49
def related(u,v):
    return ((u[0]-v[0])%P,(u[1]-v[1])%P) in S0
adj=[[False]*N for _ in range(N)]
for i in range(N):
    for j in range(N):
        if i!=j and ((V[j][0]-V[i][0])%P,(V[j][1]-V[i][1])%P) in Sset: adj[i][j]=True
# dual LP
A=np.array([[math.cos(2*math.pi*((a[0]*s[0]+a[1]*s[1])%7)/7) for s in S] for a in chars])
A_ub=np.hstack([-A,-np.ones((N,1))]); b=np.zeros(N); b[0]=-49.0
c=np.zeros(len(S)+1); c[-1]=1
res=linprog(c,A_ub=A_ub,b_ub=b,bounds=[(None,None)]*(len(S)+1),method='highs')
assert res.status==0
y_raw=res.x[:-1]; t=float(res.x[-1])
# symmetrise the convolution kernel y(s)=y(-s): LP columns for s and -s are identical
y=np.zeros(len(S))
for j,s in enumerate(S):
    sm=(( -s[0])%7,(-s[1])%7)
    jm=S.index(sm)
    y[j]=0.5*(y_raw[j]+y_raw[jm])
w=A.dot(y)+t          # w(a)=theta_Q+Yhat(a)
mu=w.copy(); mu[0]-=49.0
pos=[i for i in range(N) if mu[i]>1e-7]
zero=[i for i in range(N) if abs(mu[i])<=1e-7]
mu_pos=[float(mu[i]) for i in pos]
# active rank
active=[i for i in range(N) if abs(mu[i])<1e-7]
Mact=np.hstack([A[active],np.ones((len(active),1))])
rank=int(np.linalg.matrix_rank(Mact))
# y by orbits maybe just save full y (S order)
# ---- flat representation G=(M+J)/theta_Q; M=theta I-J+Y, Y entries y at S
G=np.zeros((N,N))
for i in range(N):
    for j in range(N):
        d=((V[j][0]-V[i][0])%P,(V[j][1]-V[i][1])%P)
        Yij = y[S.index(d)] if d in Sset else 0.0
        Mij = (THQ if i==j else 0.0) - 1.0 + Yij
        G[i,j]=(Mij + 1.0)/THQ
evals,evecs=np.linalg.eigh(G)
# G has zero eigenvalues on w=0; rank = #w>0
rankG=int(np.sum(evals>1e-8))
# build U rows u_x with Gram G: U = evecs_pos * sqrt(evals_pos) (N x r)
posG=evals>1e-8
U=evecs[:,posG]*np.sqrt(evals[posG])[None,:]
# handle c: solve U c = theta_Q^{-1/2} 1
z=np.ones(N)/math.sqrt(THQ)
cvec,*_=np.linalg.lstsq(U,z,rcond=None)
# extend c to unit if norm<1 (usually minimal norm =1 since 1 in range)
nrm=float(np.linalg.norm(cvec))
if nrm<1:
    # add an extra dimension: pad U with zero column, c with sqrt(1-nrm^2)
    ext=math.sqrt(max(0.0,1-nrm*nrm)); U=np.hstack([U,np.zeros((N,1))]); cvec=np.concatenate([cvec,[ext]])
# ---- independent 4-sets
ind4=[]
for comb in itertools.combinations(range(N),4):
    if all(not adj[a][b] for a,b in itertools.combinations(comb,2)): ind4.append(comb)
def ft(SsetIdx,a):
    # Fourier transform of indicator on V of Q_H (characters a in Z7^2)
    return sum(np.exp(-2j*math.pi*((a[0]*V[i][0]+a[1]*V[i][1])%7)/7.0) for i in SsetIdx)
# compute phi for all alpha4 sets (sum over positive chars except a=0? mu positive set excludes 0 automatically)
phi4=[]; energy4=[]
for comb in ind4:
    tot=0.0
    for a in pos:
        tot+=abs(ft(comb,chars[a]))**2
    phi=tot/(N*4.0); phi4.append(phi); energy4.append(tot)
def weighted_defect(comb):
    # (1/49) sum_{mu>0} mu(a)|hat|^2 should = |S|(theta_Q-|S|)
    tot=sum(float(mu[a])*abs(ft(comb,chars[a]))**2 for a in pos)/(N)
    return tot
wd4=[weighted_defect(comb) for comb in ind4]
# ---- greedy 16-set in Q_H^2
verts4=list(itertools.product(range(7),repeat=4))
def pair_indep(u,v):
    d0=((u[0]-v[0])%7,(u[1]-v[1])%7); d1=((u[2]-v[2])%7,(u[3]-v[3])%7)
    return not (d0 in S0 and d1 in S0)
rng=random.Random(1); best=[]
for trial in range(6):
    order=verts4[:]; rng.shuffle(order); ch=[]
    for u in order:
        if all(pair_indep(u,v) for v in ch): ch.append(u)
    if len(ch)>len(best): best=ch
S16=best
assert all(pair_indep(u,v) for u,v in itertools.combinations(S16,2))
# Fourier transform on Q_H^2: characters a=(a1,a2) in (Z7^2)^2
# positive characters: w(a1)>0 and w(a2)>0, excluding a1=a2=0
posw=[i for i in range(N) if w[i]>1e-7]
def ft2(SsetIdx,a1,a2):
    return sum(np.exp(-2j*math.pi*((chars[a1][0]*u[0]+chars[a1][1]*u[1]+chars[a2][0]*u[2]+chars[a2][1]*u[3])%7)/7.0) for u in SsetIdx)
tot2=0.0; wd2=0.0
for a1 in posw:
    for a2 in posw:
        if a1==0 and a2==0: continue
        val=abs(ft2(S16,a1,a2))**2
        tot2+=val
        mu2=w[a1]*w[a2]-(49.0**2 if (a1==0 and a2==0) else 0.0)
        wd2+=mu2*val/(49.0**2)
phi2=tot2/(49.0**2*len(S16))
delta1=1-4/THQ; delta2=1-len(S16)/THQ**2
out={
 'theta_C7':TH,'theta_Q':THQ,'theta_Q_exact':'theta(C7)^3/7 = 5.21675475274054...',
 'dual_LP':{'t':t,'t_minus_theta_Q':t-THQ,'num_S':len(S),'active_constraints':len(active),'active_rank':rank,
    'variables':len(S)+1,'unique_invariant_dual_vertex': rank==len(S)+1,
    'w_distinct':sorted(set(round(float(x),9) for x in w)),
    'w_positive_indices':pos,'w_positive_count':len(pos),'w_zero_count':int(np.sum(np.abs(w)<1e-7)),
    'w_at_zero':float(w[0]),'mu_positive_min':min(mu_pos),'mu_positive_max':max(mu_pos),
    'y_values_by_S':{str(s):float(y[j]) for j,s in enumerate(S)}},
 'flat_rep':{'G_rank':rankG,'G_eigs_nonzero':[float(x) for x in evals[posG]],
    'c_norm':float(np.linalg.norm(cvec)),'c_dot_U_minmax':[float((U@cvec).min()),float((U@cvec).max())],
    'expected_c_dot':1/math.sqrt(THQ),'G_diag_err':float(np.max(np.abs(np.diag(G)-1))),
    'G_nonkernel_nonedge_max':float(max(abs(G[i,j]) for i in range(N) for j in range(N) if i!=j and not adj[i][j]))},
 'alpha4':{'count':len(ind4),'theta_Q':THQ,'delta':delta1,
    'phi_min':float(min(phi4)),'phi_max':float(max(phi4)),'phi_mean':float(np.mean(phi4)),
    'phi_bounds':[THQ*delta1/max(mu_pos),THQ*delta1/min(mu_pos)],
    'weighted_defect_max_abs_err':float(max(abs(x-4*(THQ-4)) for x in wd4)),
    'example_set':[list(V[i]) for i in ind4[0]],
    'umbrella_capture_example':float(sum((float(U[i]@cvec))**2 for i in ind4[0])),
    'umbrella_defect_from_vectors':float(1-sum((float(U[i]@cvec))**2 for i in ind4[0]))},
 'S16_in_Q_H_squared':{'size':len(S16),'theta_Q_sq':THQ**2,'delta':delta2,
    'phi_2':phi2,'phi_2_bounds':[THQ**2*delta2/(49.0*max(mu_pos)),THQ**2*delta2/(min(mu_pos)**2)],
    'weighted_defect_lhs':wd2,'weighted_defect_rhs':len(S16)*(THQ**2-len(S16)),
    'weighted_defect_abs_err':abs(wd2-len(S16)*(THQ**2-len(S16))),
    'S16_list':[list(u) for u in S16]},
}
with open(os.path.join(OUT,'q_theta_defect.json'),'w') as fh: json.dump(out,fh,indent=2)
print(json.dumps({k:v for k,v in out.items() if k not in ('S16_in_Q_H_squared',)},indent=2)[:4000])
print('S16',len(S16),'phi2',phi2,'bounds',out['S16_in_Q_H_squared']['phi_2_bounds'],'wd err',out['S16_in_Q_H_squared']['weighted_defect_abs_err'])
