#!/usr/bin/env python3
"""Independent audit of w3 phase-3 fiber bound alpha(Q^2)<=24.

Checks: alpha(Q)=4 via independent MILP; clique C of size8; Aut group (translations x linear)
order294, vertex-transitive, coverage per vertex48; derivation sum_{g}sum_{x in gC}|S_x|<=294*alpha
=> |S|<=24.5 => <=24. Also states finite-level-only scope (no all-n Theta bound).
"""
import sys,os,json,itertools,numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
import scipy.sparse as sp
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import qh_core as Q
OUT=os.path.join(HERE,'..','outputs')

def max_indep(A):
    n=A.shape[0]; edges=[(i,j) for i in range(n) for j in range(i+1,n) if A[i,j]]
    rows=[];cols=[];data=[]
    for r,(i,j) in enumerate(edges): rows+=[r,r]; cols+=[i,j]; data+=[1.,1.]
    M=sp.csr_matrix((data,(rows,cols)),shape=(len(edges),n))
    res=milp(c=-np.ones(n),integrality=np.ones(n),bounds=Bounds(0,1),constraints=LinearConstraint(M,-np.inf,np.ones(len(edges))),options={'time_limit':120})
    sol=[int(round(v)) for v in res.x] if res.x is not None else None
    return int(round(-res.fun)) if res.fun is not None else None,int(res.status),sol

def main():
    S,A=Q.build((1,2,3)); out={}
    alpha,status,sol=max_indep(A)
    out['alpha_Q']=alpha; out['alpha_MILP_status']=status; out['alpha_witness']= [Q.VERTS[i] for i,v in enumerate(sol) if v] if sol else None
    # max clique = alpha of complement
    Acomp=1-A-np.eye(49,dtype=int)
    om,status2,sol2=max_indep(Acomp.astype(np.int8))
    out['omega_Q']=om; out['omega_MILP_status']=status2; out['clique_witness_indep']=[list(Q.VERTS[i]) for i,v in enumerate(sol2) if v] if sol2 else None
    # w3 clique
    C=[(0,4),(0,5),(1,0),(1,1),(2,0),(2,1),(6,4),(6,5)]
    ci=[Q.IDX[x] for x in C]
    out['w3_clique_size']=len(C); out['w3_is_clique']=all(A[i,j]==1 for i in ci for j in ci if i!=j)
    # automorphism group = translations (all 49) * linear group preserving S
    lin=[]
    for a,b,c,d in itertools.product(range(7),repeat=4):
        if (a*d-b*c)%7==0: continue
        if all(((a*x+b*y)%7,(c*x+d*y)%7) in S for x,y in S): lin.append((a,b,c,d))
    out['linear_aut_order']=len(lin); out['aut_group_size_translation_semidirect']=49*len(lin)
    cov={v:0 for v in Q.VERTS}; nsets=0; allclq=True
    for a,b in Q.VERTS: # translations
        for M in lin:
            nsets+=1
            img=[]
            for x,y in C:
                tx=(x+a)%7; ty=(y+b)%7
                u=((M[0]*tx+M[1]*ty)%7,(M[2]*tx+M[3]*ty)%7)
                img.append(u)
            for u in img: cov[u]+=1
            if not all(A[Q.IDX[img[i]],Q.IDX[img[j]]]==1 for i in range(8) for j in range(i+1,8)): allclq=False
    out['num_group_images_counted']=nsets; out['all_images_cliques']=allclq
    out['coverage_values']=sorted(set(cov.values())); out['coverage_sums']=sum(cov.values())
    out['coverage_expected_G_times_C_over_V']=49*len(lin)*8/49
    out['bound_derivation']='for each g in Aut: sum_{x in gC}|S_x| <= alpha(Q) (union of row fibres independent in Q). Sum over g: 48*|S| <= 294*alpha(Q). Thus alpha(Q^2)<= floor(294*alpha/48) if alpha exact.'
    out['alpha_Q2_upper_from_fiber']=int((49*len(lin)*alpha)//48)
    out['finite_level_only_note']='This bounds alpha(Q^2) only. alpha is supermultiplicative under strong product (product of independent sets; e.g. alpha(C5^2)=5>4=alpha(C5)^2), so a bound on alpha(Q^2) does NOT bound Theta(Q). No all-n Theta bound follows.'
    with open(os.path.join(OUT,'audit_fiber_bound.json'),'w') as fh: json.dump(out,fh,indent=1)
    for k,v in out.items():
        print(k,':',str(v)[:500])
if __name__=='__main__': main()
