#!/usr/bin/env python3
r"""Linear (affine) automorphism group orders of the m=4 quotient graphs.

Any invertible linear M with M S_H = S_H gives a graph automorphism fixing 0;
translations give 343; affine group order = 343 * |L_H|.
L_H is computed by mapping a basis of S_H to independent triples in S_H.
(Full Aut order may be larger; L_H is exactly the affine stabilizer.)
"""
import itertools, json, os, sys, time
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CAMPAIGN = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program"
ORBITS = os.path.join(CAMPAIGN, "runs/phase12/pod_s_spectral/lead/outputs/line_orbits.json")
P=7

def det3(M):
    a,b,c=M[0]; d,e,f=M[1]; g,h,i=M[2]
    return (a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g))%P

def inv3(M):
    a,b,c=M[0]; d,e,f=M[1]; g,h,i=M[2]
    d0=det3(M); iv=pow(d0,-1,P)
    # adjugate transpose cofactors
    C=[[(e*i-f*h)%P,(c*h-b*i)%P,(b*f-c*e)%P],
       [(f*g-d*i)%P,(a*i-c*g)%P,(c*d-a*f)%P],
       [(d*h-e*g)%P,(b*g-a*h)%P,(a*e-b*d)%P]]
    return [[(C[r][c]*iv)%P for c in range(3)] for r in range(3)]

def matvec(M,v):
    return ((M[0][0]*v[0]+M[0][1]*v[1]+M[0][2]*v[2])%P,
            (M[1][0]*v[0]+M[1][1]*v[1]+M[1][2]*v[2])%P,
            (M[2][0]*v[0]+M[2][1]*v[1]+M[2][2]*v[2])%P)

def matmul(A,B):
    return [[sum(A[i][k]*B[k][j] for k in range(3))%P for j in range(3)] for i in range(3)]

def quotient_set(v):
    v=list(v); k=next(i for i,x in enumerate(v) if x!=0); inv=pow(v[k],-1,P)
    coords=[i for i in range(4) if i!=k]; S=set()
    for d in itertools.product(range(-1,2),repeat=4):
        if all(x==0 for x in d): continue
        S.add(tuple((d[i]-v[i]*inv*d[k])%P for i in coords))
    S.discard((0,0,0))
    return S

def linear_aut_order(S):
    S=list(S); Sset=set(S)
    # pick basis from S
    basis=None
    for a,b,c in itertools.combinations(S,3):
        M=[[a[0],b[0],c[0]],[a[1],b[1],c[1]],[a[2],b[2],c[2]]]
        if det3(M)!=0:
            basis=(a,b,c,M); break
    a,b,c,B=basis
    Binv=inv3(B)
    cnt=0
    for b1 in S:
        for b2 in S:
            # quick det of columns b1,b2 and any third? just loop b3
            for b3 in S:
                N=[[b1[0],b2[0],b3[0]],[b1[1],b2[1],b3[1]],[b1[2],b2[2],b3[2]]]
                # det N
                if (b1[0]*(b2[1]*b3[2]-b3[1]*b2[2])-b2[0]*(b1[1]*b3[2]-b3[1]*b1[2])+b3[0]*(b1[1]*b2[2]-b2[1]*b1[2]))%P==0:
                    continue
                M=matmul(N,Binv)
                ok=True
                for s in S:
                    if matvec(M,s) not in Sset:
                        ok=False; break
                if ok:
                    cnt+=1
    return cnt

def main():
    od=json.load(open(ORBITS))
    # theta-tight orbits from previous analysis
    prev=json.load(open(os.path.join(HERE,"outputs","qh4_orbits_theta.json")))
    tight=[r["orbit_index"] for r in prev["orbits"] if abs(r["theta"]-prev["theta_reference"])<1e-7]
    out={"tight_orbit_indices":tight,"affine_groups":{}}
    for oi in tight:
        v=od["orbits"][oi]["rep"]
        S=quotient_set(v)
        t0=time.time()
        L=linear_aut_order(S)
        out["affine_groups"][str(oi)]={"rep":v,"degree":prev["orbits"][oi]["degree"],
            "linear_aut_order":L,"affine_aut_order":343*L,
            "note":"affine subgroup translations(343) semidirect linear stabilizer; full Aut may be larger",
            "seconds":time.time()-t0}
        print(json.dumps(out["affine_groups"][str(oi)]),flush=True)
    with open(os.path.join(HERE,"outputs","qh4_aut_affine.json"),"w") as fh:
        json.dump(out,fh,indent=1)

if __name__=="__main__":
    main()
