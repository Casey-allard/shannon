#!/usr/bin/env python3
r"""Phase 13 / w4: general lift equality and structured dim-2 quotients in F7^6."""
import itertools,json,math,pathlib
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/"outputs"/"01_structured_2d.json"
P=7
U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1)

def Dset(m): return {v for v in itertools.product(range(P),repeat=m) if all(x in (0,1,6) for x in v)}
def hvec(v):
    # canonical projective rep first nonzero ->1? not needed
    return tuple(v)

def line_elements(h):
    return {tuple((k*x)%P for x in h) for k in range(P)}

def basis_elements(basis):
    d=len(basis);m=len(basis[0]);out=set()
    for k in itertools.product(range(P),repeat=d):
        v=tuple(sum(k[i]*basis[i][j] for i in range(d))%P for j in range(m))
        out.add(v)
    return out

def canon(v,H):
    return min(tuple((v[i]+h[i])%P for i in range(len(v))) for h in H)

def stats(m,basis):
    H=basis_elements(basis)
    D=Dset(m)-{(0,)*m}
    inter=[v for v in H if v!=(0,)*m and all(x in(0,1,6) for x in v)]
    Dm=Dset(m)
    S={canon(v,H) for v in Dm}
    # check distinct coset reps count = |F7^m/H| expected
    # quotient group size via number cosets: random all vertices if small else equal formula
    N=P**(m-len(basis))
    # verify first N canonical reps? just compute all cosets for m<=6? 117k too big for m6 but 7^6=117649 okay actually; not needed
    return {"m":m,"d":len(basis),"basis":[list(b) for b in basis],"H_size":len(H),
            "H_inter_D_nonzero":len(inter),"avoids_D":len(inter)==0,
            "distinct_D_coset_images":len(S),"degree_if_cayley":len(S)-1,
            "N_expected":N,"theta_target_theta_m_over_H":TH**m/len(H)}

def build_cayley(m,basis):
    H=basis_elements(basis); keys=sorted({canon(v,H) for v in itertools.product(range(P),repeat=m)})
    # above all 7^m canonical; for m6 117649*49 huge ~5.7M tuple ops maybe okay but slow; instead generate cosets by rep from 0? Use set comprehension expensive. We'll only call for m<=4.
    idx={k:i for i,k in enumerate(keys)}
    S={canon(v,H) for v in Dset(m)}; S={idx[c] for c in S if c!=canon((0,)*m,H)}
    N=len(keys);edges=[]
    for u,ku in enumerate(keys):
        for sidx in S:
            ks=keys[sidx]
            diff=tuple((ku[j]-ks[j])%P for j in range(m)); v=idx[canon(diff,H)]
            if u<v: edges.append((u,v))
    return N,keys,edges,S

def alpha_milp(N,edges,lim=20):
    M=lil_matrix((len(edges),N),dtype=float)
    for r,(u,v) in enumerate(edges): M[r,u]=1;M[r,v]=1
    res=milp(c=-np.ones(N),integrality=np.ones(N),bounds=Bounds(0,1),constraints=LinearConstraint(M.tocsc(),-np.inf,np.ones(len(edges))),options={'time_limit':lim,'mip_rel_gap':0})
    return {'status':int(res.status),'obj':None if res.fun is None else -float(res.fun),'bound':None if res.mip_dual_bound is None else -float(res.mip_dual_bound),'nodes':int(res.mip_node_count) if res.mip_node_count else None}

def main():
    out={'u1':U1,'theta':TH,'theta_targets':{
        'm5_d1_theta5_over7':TH**5/7,'m6_d2_theta6_over49':TH**6/49,'sqrt_theta6_over49':math.sqrt(TH**6/49),
        'alpha_target_290_sqrt':math.sqrt(290)},
        'structured':{}}
    # m=3 line H3
    s3=stats(3,[(1,2,3)])
    out['structured']['m3_line_123']=s3
    # m=5 example line: search first lex line avoiding D5 (degree etc via stats only)
    found=None
    for h in itertools.product(range(P),repeat=5):
        if h==(0,)*5 or h[0]==0: continue
        # projective normalize first nonzero 1
        if h[0]!=1: continue
        if all(not all(x in (0,1,6) for x in v) for v in line_elements(h) if v!=(0,)*5):
            found=h;break
    out['structured']['m5_sample_line']=stats(5,[found]) if found else None
    # direct sum H3+H3 in F7^6
    basis33=[(1,2,3,0,0,0),(0,0,0,1,2,3)]
    s33=stats(6,basis33)
    s33.update({'kind':'direct sum H3(x)H3; Q_H=Q3 strong Q3','alpha_lower':21,
                'alpha_over_theta':21/(TH**6/49),'theta_known':TH**6/49,
                'alpha_source':'Phase9 alpha(Q3^2)=21 exact; Phase3 21-set'})
    out['structured']['m6_d2_H3_plus_H3']=s33
    # H2 + H4 direct sum
    s2=stats(2,[(1,2)]); out['structured']['m2_line_12']=s2
    s4=stats(4,[(0,1,2,3)]); out['structured']['m4_line_0123']=s4
    basis24=[(1,2,0,0,0,0),(0,0,0,1,2,3)]
    s24=stats(6,basis24)
    # Q2 likely K7 (alpha1 theta1); Q4 line tight theta=TH^4/7=17.307, alpha lower14
    s24.update({'kind':'H2(x)H4; Q=Q2 strong Q4','alpha_lower_product':14,
                'theta_product_if_Q2_K7':TH**4/7,
                'note':'Q2 likely complete K7 (theta1), so theta=17.307 < target27.214: not theta-tight target'})
    out['structured']['m6_d2_H2_plus_H4']=s24
    # find 2D H4 avoiding D4 for block4+2 strategy
    hs=[(1,a,b,c) for a in range(P) for b in range(P) for c in range(P)]
    found2=None
    for i,h1 in enumerate(hs):
        for h2 in hs[i+1:]:
            H=basis_elements([h1,h2])
            if len(H)!=49: continue
            if any(all(x in (0,1,6) for x in v) for v in H if v!=(0,0,0,0)): continue
            found2=(h1,h2);break
        if found2:break
    if found2:
        out['structured']['m4_dim2_found']=stats(4,list(found2))
        basis42=[tuple(list(h)+[0,0]) for h in found2]
        s42=stats(6,basis42)
        s42.update({'kind':'H4_dim2 embedded + zero last2; Q=Q42 strong C7^2','note':'theta product unknown; alpha lower=alpha(Q42)*alpha(C7^2)=alpha(Q42)*10'})
        # exact alpha Q42 via MILP on 49 vertices
        try:
            N,keys,edges,S=build_cayley(4,list(found2))
            s42['Q42_N']=N; s42['Q42_degree']=len(S); s42['Q42_edges']=len(edges)
            s42['Q42_alpha_milp']=alpha_milp(N,edges,lim=20)
            if s42['Q42_alpha_milp']['obj']:
                s42['alpha_lower']=10*int(round(s42['Q42_alpha_milp']['obj']))
        except Exception as e: s42['Q42_error']=str(e)
        out['structured']['m6_d2_H4dim2_plus_zero2']=s42
    # Q2 alpha exact (7 vertices)
    try:
        N2,keys2,edges2,S2=build_cayley(2,[(1,2)])
        out['structured']['m2_line_12'].update({'Q2_N':N2,'Q2_degree':len(S2),'Q2_edges':len(edges2),'Q2_alpha':alpha_milp(N2,edges2,lim=5)})
    except Exception as e: out['structured']['m2_line_12']['Q2_error']=str(e)
    OUT.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2)[:5000]);print('wrote',OUT)
if __name__=='__main__':main()
