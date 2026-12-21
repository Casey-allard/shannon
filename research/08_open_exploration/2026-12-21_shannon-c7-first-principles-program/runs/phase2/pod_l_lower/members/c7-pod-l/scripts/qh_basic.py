"""Reconstruct the eight 49-vertex quotient graphs Q_H and basic data."""
import numpy as np, itertools, json
p=7
B3=[(x,y,z) for x in (-1,0,1) for y in (-1,0,1) for z in (-1,0,1) if (x,y,z)!=(0,0,0)]
lines=[(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)]

def inv_mod(a,p=7): return pow(a%p,p-2,p)
def quotient_rep(v,H):
    # H = <(1,b,c)>; choose representative with first coord 0: v - v0*H
    v0=v[0]%7; return tuple((v[k]-v0*H[k])%7 for k in range(1,3))
def build_adj(H):
    # S_H = image of B3 under quotient; vertices (u,v) in Z7^2
    S=set()
    for x in B3:
        S.add(quotient_rep(x,H))
    assert len(S)==26, len(S)
    S=sorted(S)
    idx={ (u,v): u*7+v for u in range(7) for v in range(7)}
    A=np.zeros((49,49),dtype=int)
    for u in range(7):
        for v in range(7):
            i=idx[(u,v)]
            for du,dv in S:
                j=idx[((u+du)%7,(v+dv)%7)]
                A[i,j]=1
    assert (A==A.T).all() and (np.diag(A)==0).all()
    return A,S

def spectrum(A):
    ev=np.linalg.eigvalsh(A.astype(float))
    # cluster numerically
    vals=[]
    for x in ev:
        if not vals or abs(x-vals[-1][0])>1e-6: vals.append([x,1])
        else: vals[-1][1]+=1
    return [(round(v,9),m) for v,m in vals]

out={}
for H in lines:
    A,S=build_adj(H)
    ev=spectrum(A)
    out[str(H)]={"S":S,"degree":int(A.sum(0)[0]),"spectrum":ev,
                 "num_edges":int(A.sum()//2),
                 "triangles":int(np.trace(A@A@A)//6)}
for k,v in out.items():
    print(k,"degree",v["degree"],"edges",v["num_edges"],"triangles",v["triangles"],"spectrum",v["spectrum"])
# check isomorphism-ish: compare sorted spectrum and triangle count
print("all spectra equal?",len({str(v['spectrum']) for v in out.values()})==1)
with open('outputs/qh_basic.json','w') as f: json.dump(out,f,indent=1)
