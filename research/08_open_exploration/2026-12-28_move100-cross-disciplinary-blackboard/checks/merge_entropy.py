"""Floating point checks of the merge identity. Not an optimization proof."""
from itertools import product
from pathlib import Path
import json
import numpy as np


def scaled(p, K):
    a = p.copy()
    support = p > 0
    while True:
        mass = a * (K @ a)
        if np.max(np.abs(mass[support]/p[support]-1)) < 1.e-13:
            break
        a[support] *= np.sqrt(p[support]/mass[support])
    return a, 2*p[support] @ np.log(a[support]/p[support])


def kl(p, q):
    ok = p > 0
    assert np.all(q[ok] > 0)
    return p[ok] @ np.log(p[ok]/q[ok])


def check(n, words, weights=None):
    alphabet = list(product(range(n), repeat=2))
    u = 1/(2*np.cos(np.pi/n))
    T = n/(1+2*u)
    K = np.eye(n)+u*(np.roll(np.eye(n),1,0)+np.roll(np.eye(n),-1,0))
    pair = np.kron(K,K)
    p = np.zeros(n*n)
    uniform = weights is None
    if weights is None:
        weights = np.ones(len(words))
    for w, t in zip(words,weights):
        p[alphabet.index(tuple(w))] += t
    p /= p.sum()
    a, F = scaled(p,pair)
    marg = [p.reshape(n,n).sum(axis=i) for i in (1,0)]
    left,right = [scaled(v,K) for v in marg]
    b = np.kron(left[0],right[0])
    r = np.kron(*marg)
    assert np.all(r>0)
    W = pair * b[:,None] * b[None,:] / r[:,None]
    f = a/b
    h = W@f
    Q = p@W
    R = r*h*h
    joint = p[:,None]*W
    tilted = (r*f)[:,None]*W
    tilted *= np.divide(Q,r*h,out=np.zeros_like(Q),where=h>0)
    terms = np.array([kl(Q,r),kl(Q,R),2*kl(joint.ravel(),tilted.ravel())])
    cost = left[1]+right[1]-F
    assert R.sum() <= 1+1.e-10 and min(terms) > -1.e-10
    assert abs(terms.sum()-cost) < 1.e-10
    assert np.allclose(Q.reshape(n,n).sum(axis=1),marg[0])
    assert abs((p@np.log(np.maximum(h,1.e-300)))*2-cost) < 1.e-10
    ok = p>0
    assert np.sum(p[ok]/h[ok]**2) <= 1+1.e-10
    if np.allclose(pair[np.ix_(ok,ok)],np.eye(ok.sum())):
        assert abs(F+kl(p,np.ones_like(p))) < 1.e-10
        if uniform:
            raw = p @ pair / (1+2*u)**2
            factor = (b*b/r)*(n/T)**2
            ref = len(words)/T**2*factor*raw**2*n**2
            assert np.allclose(R,ref,atol=1.e-12,rtol=1.e-11)
            clip = R/np.maximum(factor,1)
            assert clip.sum() <= len(words)/T**2*n**2*(raw@raw)+1.e-11
            assert kl(Q,clip) >= -np.log(clip.sum())-1.e-11
            for (a_child,_),marginal in zip((left,right),marg):
                Y = (a_child/marginal)**2/T
                assert marginal@Y <= 1+1.e-10
                assert marginal@(1/Y) <= T*T/len(words)+1.e-10
    else:
        assert F < -kl(p,np.ones_like(p))-1.e-5
    print(n,len(words),'terms',terms,'merge',cost,'leaf',2*np.log(T)-left[1]-right[1])
    return terms


if __name__ == '__main__':
    assert max(abs(check(5,[(i,2*i%5) for i in range(5)]))) < 1.e-10
    path = Path(__file__).resolve().parents[4]/'external/c7_proof_bundle/certificates/witness_k2_10.json'
    code = json.loads(path.read_text())['words']
    assert min(check(7,code)) > 0
    check(7,code,range(1,11))
    check(7,list(product(range(7),repeat=2)),range(1,50))
