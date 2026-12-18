#!/usr/bin/env python3
"""R-column Phase 1: R0 identity, out-of-Z_n mass epsilon, and the identity-alone LP bound.

Computes for every known near-optimal code (d=2..7) and for the C5^2 theta-tight code:
  M, delta = 1 - M/theta^d, eps (out-of-Z_n Fourier mass), Q = delta (identity),
  Lambda = Q/eps (weighted average of L), Dbar = Q/(eps*lam0^d),
  eps_LP = delta / (lam0^(d-1) lam1)   (exact optimum of the identity-only LP relaxation)
  ratio = eps/eps_LP
"""
import numpy as np, json, sys

TH = 7*np.cos(np.pi/7)/(1+np.cos(np.pi/7))
C = 1/(2*np.cos(np.pi/7))
LAM = np.array([1+2*C*np.cos(2*np.pi*k/7) for k in range(7)])
LAM0 = float(LAM[0])
assert abs(LAM0 - 7/TH) < 1e-12
D1 = float(LAM[1]/LAM0)

def check_indep(words, d):
    W = np.array(words, dtype=int) % 7
    for i in range(len(W)):
        dif = (W[i+1:] - W[i]) % 7
        ok = np.any(np.minimum(dif, 7-dif) >= 2, axis=1)
        if len(dif) and not ok.all():
            return False
    return True

def stats(words, d):
    arr = np.zeros((7,)*d)
    for w in words:
        arr[tuple(w)] += 1.0
    M = len(words)
    F = np.fft.fftn(arr)
    p = np.abs(F)**2
    assert abs(p.sum() - 7**d*M) < 1e-5*7**d*M
    idx = np.indices((7,)*d)
    Z = np.zeros((7,)*d, bool)
    for ax in range(d):
        Z |= (idx[ax]==3)|(idx[ax]==4)
    Z[(0,)*d] = True
    L = np.ones((7,)*d)
    for ax in range(d):
        sh=[1]*d; sh[ax]=7
        L = L*LAM.reshape(sh)
    # all quantities
    Q = float((L[~Z]*p[~Z]).sum()/(7**d*M))
    eps = float(p[~Z].sum()/(7**d*M))
    delta = 1.0 - M/TH**d
    eps_lp = delta/(LAM0**(d-1)*LAM[1])
    # second D moment on complement: E_p[D^2 | complement] etc.
    D = L/(LAM0**d)
    Dbar = float((D[~Z]*p[~Z]).sum()/(7**d*M)/eps) if eps>0 else 0.0
    D2 = float((D[~Z]**2*p[~Z]).sum()/(7**d*M)/eps) if eps>0 else 0.0
    # mass on k with some coordinate +-3 vs zero
    p0 = M/7**d
    return dict(d=d, M=M, delta=float(delta), Q=Q, eps=eps, eps_lp=float(eps_lp),
                ratio=float(eps/eps_lp), Lambda=float(Q/eps) if eps>0 else 0.0,
                Dbar=Dbar, D2bar=D2, p0=float(p0),
                ident_err=float(abs(Q-delta)))

def load_d2():
    lines=open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt').read().split('\n')
    sets=[tuple(map(int,l.split())) for l in lines if l.strip()]
    return [[(i//7, i%7) for i in s] for s in sets]

def load_json(path):
    return [tuple(w) for w in json.load(open(path))['words']]

def load_txt(path, d):
    out=[]
    for l in open(path):
        if l.strip():
            out.append(tuple(map(int,l.split())))
    assert all(len(w)==d for w in out), (path, len(out[0]))
    return out

def main():
    res={}
    # d=2: all 980 optima
    s2 = load_d2()
    assert len(s2)==980
    assert all(check_indep(w,2) for w in s2[:20])
    st2=[stats(w,2) for w in s2]
    eps2=np.array([s['eps'] for s in st2])
    res['d2']=dict(n=980, eps_min=float(eps2.min()), eps_avg=float(eps2.mean()), eps_max=float(eps2.max()),
                   eps_lp=st2[0]['eps_lp'], ratio_min=float(min(s['ratio'] for s in st2)),
                   ratio_avg=float(np.mean([s['ratio'] for s in st2])),
                   Lambdas=sorted(set(round(s['Lambda'],6) for s in st2)),
                   Dbars=sorted(set(round(s['Dbar'],6) for s in st2)),
                   ident_err_max=float(max(s['ident_err'] for s in st2)))
    print('d2:', json.dumps(res['d2']))
    # d=3..7 witnesses
    w3=load_json('/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k3_33.json')
    w4=load_json('/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k4_108.json')
    w5=load_json('/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k5_367.json')
    w6=load_txt('/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt',6)
    w7=load_txt('/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt',7)
    w6b=load_txt('/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt',6)
    w7b=load_txt('/home/callard/shannon/research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt',7)
    w7c=load_json('/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k7_3686.json')
    res['witnesses']={}
    for name,d,w in [('d3',3,w3),('d4',4,w4),('d5',5,w5),('d6_seed',6,w6),('d6_wa',6,w6b),('d7_seed',7,w7),('d7_wa',7,w7b),('d7_wit',7,w7c)]:
        assert check_indep(w,d), name
        s=stats(w,d); res['witnesses'][name]=s
        print(name, json.dumps(s))
    # C5^2 theta-tight code: linear code <(1,2)> in Z5^2
    c52=[((a)%5,(2*a)%5) for a in range(5)]
    # generic stats function uses 7; do C5 separately
    th5=np.sqrt(5.0)
    # verify independence in C5^2 strong product
    def ind5(words):
        for i in range(len(words)):
            for j in range(i+1,len(words)):
                dd=[(words[i][t]-words[j][t])%5 for t in range(2)]
                if all(min(x,5-x)<=1 for x in dd): return False
        return True
    assert ind5(c52)
    # C5 Fourier eps: lam_k=1+2c5 cos(2pi k/5), zeros at +-2; Z={0} u {some coord in {2,3}}
    c5=1/(2*np.cos(np.pi/5))
    lam5=np.array([1+2*c5*np.cos(2*np.pi*k/5) for k in range(5)])
    arr=np.zeros((5,5))
    for w in c52: arr[w]+=1
    p5=np.abs(np.fft.fftn(arr))**2
    idx=np.indices((5,5)); Z5=np.zeros((5,5),bool)
    for ax in range(2): Z5 |= (idx[ax]==2)|(idx[ax]==3)
    Z5[(0,0)]=True
    eps52=float(p5[~Z5].sum()/(25*5))
    res['c5sq']=dict(eps=eps52, M=5, theta=th5**2, M_over_theta=5/5.0)
    print('c5sq eps=',eps52)
    out='/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase1/rigidity-bound/r0_bounds.json'
    json.dump(res, open(out,'w'), indent=1)
    print('wrote',out)

if __name__=='__main__':
    main()
