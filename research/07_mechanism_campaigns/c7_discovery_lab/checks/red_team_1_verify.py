#!/usr/bin/env python3
# RED TEAM 1 independent re-derivation of TEST_LOG T-02 (CSB refutation).
# Written from definitions only; no import of csb_test.py or its output.
import numpy as np, json, math

N7 = 7
def adj7():
    A = np.zeros((7,7)); np.fill_diagonal(A,0)
    for i in range(7):
        A[i,(i+1)%7] = A[i,(i-1)%7] = 1.0
    return A

A7 = adj7()

def digits(idx, n):
    idx = np.asarray(idx, dtype=np.int64).copy()
    D = np.empty((len(idx), n), dtype=np.int8)
    for j in range(n):
        D[:,j] = idx % 7; idx //= 7
    return D

def stats(p, S, w, s, n):
    W = np.eye(7) + s*A7
    D = digits(S, n)
    # pairwise adjacency count and W-tensor product on the support
    k = len(S)
    aa = np.zeros((k,k), dtype=np.int16)   # a(x,y) = # adjacent coordinates
    wp = np.ones((k,k))
    for j in range(n):
        d = D[:,j]
        aa += A7[np.ix_(d,d)].astype(np.int16)
        wp *= W[np.ix_(d,d)]
    m = float(w @ wp @ w)
    q = np.outer(w,w)*wp/m
    E = float(np.sum(q*aa))
    h = np.sum(q*aa, axis=1)/w
    cond2 = np.sum(q*(aa.astype(float)**2), axis=1)/w
    condvar = cond2 - h*h
    Vh = float(np.sum(w*(h-E)**2))
    EVar = float(np.sum(w*condvar))
    Var = float(np.sum(q*(aa-E)**2))
    Theta = E + Vh - EVar
    Theta2 = E + 2*Vh - Var
    slack = h + (h-E)**2 - condvar
    return dict(n=n, s=s, k=k, sumw=float(w.sum()), m=m, E=E, Vh=Vh,
                EVar=EVar, Var=Var, Theta=Theta, Theta2=Theta2,
                gap_identity=float(Var-(EVar+Vh)),
                csb_min_slack=float(slack.min()),
                csb_viol=int(np.sum(slack<0)),
                csb_at_min=float(slack.min()),
                csb_argmin=int(S[int(np.argmin(slack))]),
                max_h=float(h.max()), min_h=float(h.min()),
                condvar_max=float(condvar.max()), h_at_argmin=float(h[np.argmin(slack)]), condvar_at_argmin=float(condvar[np.argmin(slack)]))

def main():
    out = []
    base = '/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase3/m1-sp5'
    for tag in ['dir1','sparse500']:
        S = np.load(f'{base}/sp5_locmin_{tag}_S.npy')
        w = np.load(f'{base}/sp5_locmin_{tag}.npy').astype(float)
        p = np.zeros(7**5); p[S] = w
        out.append(dict(tag=tag, **stats(p, S, w, 0.60, 5)))
    for tag, s in [('0.600',0.60), ('0.620',0.62)]:
        p = np.load(f'/tmp/p1proof_code33_{tag}.npy').astype(float)
        S = np.nonzero(p>0)[0]
        w = p[S]
        out.append(dict(tag='code33_'+tag, **stats(p, S, w, s, 3)))
    print(json.dumps(out, indent=2))
    with open('/home/callard/shannon/research/07_mechanism_campaigns/c7_discovery_lab/checks/red_team_1_verify_out.json','w') as f: json.dump(out,f,indent=2)

if __name__ == '__main__': main()