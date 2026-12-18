"""w3_search.py: mixed-LM global-search helpers (record-style polish + KKT support refinement)."""
import numpy as np, math, itertools, json, os
import w3_mixed as wm

U1=wm.U1

def build_M(coords, d, k, beta=1.0, u1=None):
    if u1 is None: u1=U1
    C=np.asarray(coords,int); m=len(C)
    M=np.ones((m,m))
    for ax in range(d):
        diff=(C[:,ax][:,None]-C[:,ax][None,:])%7
        diff=np.minimum(diff,7-diff)
        off=u1 if ax<d-k else beta
        M*=np.where(diff==0,1.0,np.where(diff==1,off,0.0))
    return M

def polish(p0, d, k, beta=1.0, max_iter=2500):
    p=np.maximum(np.asarray(p0,float).copy(),0.0); p/=p.sum()
    for it in range(max_iter):
        g=wm.apply_mixed(p.reshape((7,)*d),d,k,beta).reshape(-1)
        E=float(p@g); gmin=float(g.min())
        if E-gmin<1e-15: break
        if it%25==0 and it>0:
            j=int(np.argmin(g)); num=E-g[j]; den=E-2.0*g[j]+1.0
            if num>0 and den>0:
                t=min(1.0,num/den); p=(1.0-t)*p; p[j]+=t; continue
        sh=max(0.0,-gmin+1e-9)
        p=p*(E+sh)/(g+sh); p/=p.sum()
    return p

def kkt_polish(p, d, k, beta=1.0):
    """Support KKT solve + inner multiplicative; returns (p, E, kkt) or None."""
    supp=np.where(p>1e-8)[0]
    if len(supp)==0: return None
    if len(supp)>600: return None
    coords=np.array(np.unravel_index(supp,(7,)*d)).T
    M=build_M(coords,d,k,beta)
    ps=p[supp].copy(); ps/=ps.sum()
    # inner multiplicative (on support)
    for _ in range(2000):
        gs=M@ps; Es=float(ps@gs)
        if Es-gs.min()<1e-15: break
        sh=max(0.0,-float(gs.min())+1e-10)
        ps=ps*(Es+sh)/(gs+sh); ps/=ps.sum()
    nz=ps>1e-9
    sub=supp[nz]; 
    Msub=build_M(np.array(np.unravel_index(sub,(7,)*d)).T,d,k,beta)
    try:
        w=np.linalg.solve(Msub,np.ones(len(sub)))
    except np.linalg.LinAlgError:
        return None
    if not np.all(w>0): return None
    w=w/w.sum()
    p2=np.zeros(7**d); p2[sub]=w
    g2=wm.apply_mixed(p2.reshape((7,)*d),d,k,beta).reshape(-1)
    E2=float(p2@g2)
    kkt=E2-float(g2.min())
    return p2,E2,kkt

def local_solve(p0,d,k,beta=1.0):
    p=polish(p0,d,k,beta)
    r=kkt_polish(p,d,k,beta)
    if r is None:
        E=wm.energy(p,d,k,beta)
        return p,E,E-float(wm.apply_mixed(p.reshape((7,)*d),d,k,beta).reshape(-1).min())
    return r

# ---------------- initialisations ----------------

def dirichlet_init(d, alpha=0.3, rng=None):
    rng = rng or np.random.default_rng(0)
    return rng.dirichlet(np.full(7**d, alpha))

def sparse_init(d, m, rng=None):
    rng = rng or np.random.default_rng(0)
    idx=rng.choice(7**d,size=m,replace=False)
    w=rng.random(m); w/=w.sum()
    p=np.zeros(7**d); p[idx]=w
    return p

def load_words():
    """returns dict d -> list of word tuples for C7^d independent-set witnesses."""
    base='/home/callard/shannon/external/c7_proof_bundle/certificates'
    out={}
    for d,nm in [(2,'witness_k2_10.json'),(3,'witness_k3_33.json'),(4,'witness_k4_108.json'),(5,'witness_k5_367.json'),(7,'witness_k7_3686.json')]:
        js=json.load(open(os.path.join(base,nm)))
        w=js.get('words') or js.get('code') or js
        out[d]=[tuple(x) for x in w]
    # stage12 seeds used by cycle21 mixed-LM search for d=4,5,6
    for dd,nm in [(4,'seed_d4_108.txt'),(5,'seed_d5_367.txt'),(6,'seed_d6_1109.txt')]:
        pth='/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/'+nm
        out[dd]=[tuple(map(int,ln.split())) for ln in open(pth) if ln.strip()]
    return out

def coords_to_p(coords,d):
    p=np.zeros(7**d); idx=np.zeros(len(coords),dtype=int)
    for ax in range(d): idx=idx*7+coords[:,ax]
    np.add.at(p,idx,1.0/len(coords))
    return p

def blurred_init(coords, d, k, comb_index, blur=0.04):
    """record-style: choose k Q-axes (comb index), permute, uniform on code + blur along L axes."""
    combos=list(itertools.combinations(range(d),k))
    q_axes=list(combos[comb_index])
    l_axes=[a for a in range(d) if a not in q_axes]
    perm=l_axes+q_axes
    cp=np.asarray(coords)[:,perm]
    p=coords_to_p(cp,d)
    if blur>0 and d-k>0:
        add=blur/ (len(cp)*(d-k))
        idxs=np.zeros(len(cp),dtype=int)
        # for each point & L axis & +-1: compute flat index via tensordot
        flat_base=None
        pm=np.array(cp)
        for ax in range(d-k):
            for dx in (-1,1):
                nb=pm.copy(); nb[:,ax]=(nb[:,ax]+dx)%7
                ind=np.zeros(len(cp),dtype=int)
                for a in range(d): ind=ind*7+nb[:,a]
                np.add.at(p,ind,add)
    p/=p.sum()
    return p
