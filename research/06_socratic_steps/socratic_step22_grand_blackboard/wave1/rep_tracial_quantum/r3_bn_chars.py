
import itertools, numpy as np, json
from collections import defaultdict

def bn_elements(n):
    els=[]
    for p in itertools.permutations(range(n)):
        for s in itertools.product([1,-1], repeat=n):
            els.append((p,s))
    return els

def mul(g,h,n):
    p,s=g; q,t=h
    return (tuple(q[p[i]] for i in range(n)), tuple(s[i]*t[p[i]] for i in range(n)))

def cycle_type(g,n):
    p,s=g; seen=[False]*n; pos=[]; neg=[]
    for i in range(n):
        if not seen[i]:
            l=0; prod=1; j=i
            while not seen[j]:
                seen[j]=True; l+=1; prod*=s[j]; j=p[j]
            (pos if prod==1 else neg).append(l)
    return (tuple(sorted(pos)), tuple(sorted(neg)))

def build(n):
    els=bn_elements(n); G=len(els)
    classes=defaultdict(list)
    for g in els: classes[cycle_type(g,n)].append(g)
    types=sorted(classes.keys())
    nc=len(types); ti={t:i for i,t in enumerate(types)}
    # structure constants N[i,j,k] = #{b in C_j : rep_i * b in C_k}
    N=np.zeros((nc,nc,nc))
    for i,t in enumerate(types):
        rep=classes[t][0]
        for j,u in enumerate(types):
            cnt=defaultdict(int)
            for b in classes[u]: cnt[ti[cycle_type(mul(rep,b,n),n)]]+=1
            for kk,c in cnt.items(): N[i,j,kk]=c
    # multiplication by class sum C_j: L_j has (L_j)_{k,i}=N[i,j,k]
    Ms=[np.array([[N[i,j,k] for i in range(nc)] for k in range(nc)],dtype=float) for j in range(nc)]
    rng=np.random.default_rng(12345)
    # use a random real linear combination; symmetrize? class algebra is commutative (check)
    for j in range(nc):
        for k in range(nc):
            assert np.allclose(Ms[j]@Ms[k], Ms[k]@Ms[j]), 'noncommute'
    R=sum(rng.normal()*M for M in Ms)
    w,V=np.linalg.eig(R)
    # verify diagonalization
    Vm=np.linalg.inv(V)
    diagM=[np.diag(Vm@M@V) for M in Ms]
    err=max(np.max(np.abs(M@V - V*np.diag(dig))) for M,dig in zip(Ms,diagM))
    ws=np.array(diagM).T  # [lambda,j]
    sizes=np.array([len(classes[t]) for t in types],float)
    d2=G/(np.abs(ws)**2/sizes).sum(axis=1)
    ds=np.sqrt(d2.real)
    # characters
    chis=ws*ds[:,None]/sizes[None,:]   # [lam,j]
    # order irreps by (dim, then something)
    order=np.lexsort((chis[:,ti[types[0]]], np.round(ds).astype(int)))
    ds=ds[order]; chis=chis[order]
    # verify: chi(e)=dim (identity class = ((),())? identity is (perm id, all +): cycle type (1,1,..),())
    eidx=ti[((1,)*n, ())]
    errs=dict(diag_err=float(err), max_imag=float(np.max(np.abs(chis.imag))), chi_e_err=float(np.max(np.abs(chis[:,eidx].real-ds))))
    # orthogonal row check: sum_j |C_j| chi_lam(j) chi_mu(j) /G = delta
    W=np.sqrt(sizes)[None,:]*chis
    orth=W@W.conj().T/G
    errs['orth_err']=float(np.max(np.abs(orth-np.eye(len(ds)))))
    return dict(n=n,G=G,nc=nc,types=types,classes_sizes=sizes.tolist(),ds=ds.real.tolist(),
                chis_real=chis.real.tolist(), errs=errs,
                class_rep_elements=[classes[t][0] for t in types])

if __name__=='__main__':
    for n in (2,3,4):
        out=build(n)
        print('n',n,'G',out['G'],'nc',out['nc'],'dims',sorted(int(round(x)) for x in out['ds']),'errs',out['errs'])
        json.dump(out, open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r3_bn_chars_n%d.json'%n,'w'))
