"""w2_passband_typeLP.py  (Round 2, spectral_architect)

Attack on H22-006 (pass-band leakage): can the delta_d gap be bounded from OA/type-level constraints?
We use the Q-psi symmetrised Delsarte type-LP (qpsi_lib from the type_lp_beyond seat, unchanged):
  variables a_t (t = freq type), a_{d,0,0,0}=1, edge-type a_t=0, Delsarte phi_m.a>=0 (m!=0),
  OA(T): phi_m.a=0 for wt(m)<=T, maximize sum_t a_t.
P_pass(a) = sum_t a_t c_t / 7^d,  c_t = sum_{m: m_3=0} K_m(t)   (identity verified on witnesses).
Questions:
  Q1. what is min/max P_pass on the Q-psi OPTIMAL FACE (sum a = theta^d) for each (d,T)?
  Q2. compare min P_pass to threshold (theta/7)^d: does the type-level optimum-face data force a gap?
  Q3. does OA strength T force the gap to grow?
"""
import json, math, os, sys
import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
SIB = os.path.join(os.path.dirname(HERE), 'type_lp_beyond')
sys.path.insert(0, SIB)
from qpsi_lib import build_K, edge_mask, pair_type_law_from_set

THETA = 7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))
CERT = '/home/callard/shannon/external/c7_proof_bundle/certificates'
GRID = '/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/qpsi_cert/results/04_grid.json'

CACHE = {}
def data(d):
    if d in CACHE: return CACHE[d]
    ex = build_K(d, exact=True)
    ty = ex['types']; N = ex['N']; ka = ex['K_alg']
    al = 2.0*math.cos(2.0*math.pi/7.0)
    K = ka[0].astype(float) + ka[1].astype(float)*al + ka[2].astype(float)*al**2
    phi = K/N[:, None]
    i0 = ty.index(tuple([d]+[0]*3))
    em = edge_mask(ty)
    wt = np.array([sum(t[1:]) for t in ty])
    m3 = np.array([t[3] for t in ty])
    c = K[m3 == 0].sum(axis=0)
    CACHE[d] = dict(d=d, ty=ty, N=N, phi=phi, i0=i0, em=em, wt=wt, n=len(ty), c=c, K=K)
    return CACHE[d]

def build_rows(D, T):
    n=D['n']; phi=D['phi']; i0=D['i0']; wt=D['wt']; em=D['em']
    Drows = np.array([m for m in range(n) if m != i0], dtype=int)
    Orows = np.array([m for m in range(n) if m != i0 and wt[m] <= T], dtype=int)
    # equalities: anchor + OA
    E = [np.eye(n)[i0]]
    for m in Orows: E.append(phi[m])
    E = np.vstack(E) if E else np.zeros((0,n))
    b = np.zeros(len(E)); b[0] = 1.0
    A_ub = -phi[Drows]; b_ub = np.zeros(len(Drows))
    bounds = [(0.0, 0.0) if em[i] else (0.0, None) for i in range(n)]
    return E, b, A_ub, b_ub, bounds

def lp(obj, E, b, A_ub, b_ub, bounds):
    return linprog(obj, A_ub=A_ub, b_ub=b_ub, A_eq=E, b_eq=b, bounds=bounds, method='highs')

def run(d, T, Tmax):
    D=data(d); n=D['n']; c=D['c']; thr=(THETA/7.0)**d
    E,b,A_ub,b_ub,bounds = build_rows(D,T)
    r0=lp(-np.ones(n), E,b,A_ub,b_ub,bounds)
    if r0.status!=0: return dict(d=d,T=T,status=int(r0.status),msg=str(r0.message)[:80])
    if T>Tmax: return dict(d=d,T=T,status='infeasible-or-unknown')
    val=float(-r0.fun); a0=r0.x
    p0=float(c@a0/7**d)
    # optimal face: add sum a = val (or = THETA**d)
    E2=np.vstack([E, np.ones((1,n))]); b2=np.concatenate([b,[float(THETA**d)]])
    rmin=lp(c, E2,b2,A_ub,b_ub,bounds)
    rmax=lp(-c, E2,b2,A_ub,b_ub,bounds)
    out=dict(d=d,T=T,val=val,ratio=val/THETA**d,Ppass_at_optvertex=p0,
             Ppass_ratio_vertex=p0/thr, threshold=thr)
    if rmin.status==0:
        out['minPpass_optface']=float(rmin.fun); out['minPpass_ratio']=float(rmin.fun/thr)
    if rmax.status==0:
        out['maxPpass_optface']=float(-rmax.fun); out['maxPpass_ratio']=float(-rmax.fun/thr)
    # global min P_pass over the whole (non-optimal) feasible set
    rg=lp(c, E,b,A_ub,b_ub,bounds)
    if rg.status==0:
        out['minPpass_feasible']=float(rg.fun); out['minPpass_feasible_ratio']=float(rg.fun/thr)
    return out

if __name__=='__main__':
    # validity: witness P_pass values (c.a/7^d) must match geometry_fourier's table
    wtable={2:0.293624,3:0.156259,4:0.113619,5:0.080021}
    for d,nm in [(2,'witness_k2_10.json'),(3,'witness_k3_33.json'),(4,'witness_k4_108.json'),(5,'witness_k5_367.json')]:
        words=json.load(open(os.path.join(CERT,nm)))['words']
        ty,a=pair_type_law_from_set(words); a=np.array(a)
        D=data(d); pp=float(D['c']@a/7**d)
        print('witness d',d,'Ppass %.6f'%pp,'geo_fourier %.6f'%wtable[d],'diff %.2e'%(pp-wtable[d]))
    grid=json.load(open(GRID)); tmax={int(k):int(v) for k,v in grid['tmax'].items()}
    out=[]; fails=[]
    for d in range(2,8):
        for T in range(0, tmax[d]+1):
            r=run(d,T,tmax[d]); out.append(r)
            print('d',d,'T',T,'ratio',round(r.get('ratio',float('nan')),6),
                  'Ppass(vertex)ratio',round(r.get('Ppass_ratio_vertex',float('nan')),3),
                  'optface min ratio',round(r.get('minPpass_ratio',float('nan')),3),
                  'max ratio',round(r.get('maxPpass_ratio',float('nan')),3),
                  'feas min ratio',round(r.get('minPpass_feasible_ratio',float('nan')),3), flush=True)
    json.dump(out, open(os.path.join(HERE,'results','w2_passband_typeLP.json'),'w'), indent=1)
    print('saved results/w2_passband_typeLP.json')
