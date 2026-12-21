#!/usr/bin/env python3
r"""Structural data, spectrum and symmetry reduction of G' = Q^2[Nbar(0)].

G' has 1672 vertices = nonneighbors of (0,0) in Q_H^2 = Q_H strong square.
G0 = stabilizer of 0 in Aut(Q^2) has order 72 = (C6 x C6) semidirect S2.
"""
import itertools, json, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "outputs")
P = 7
S_EDGE = {(0,1),(0,6),(1,0),(1,1),(1,6),(2,4),(2,5),(2,6),(3,1),(3,2),(3,3),(3,4),
          (3,5),(3,6),(4,1),(4,2),(4,3),(4,4),(4,5),(4,6),(5,1),(5,2),(5,3),
          (6,0),(6,1),(6,6)}
T_SET = S_EDGE | {(0, 0)}
MATS = [(0,3,1,5),(0,4,6,2),(1,0,0,1),(3,1,5,0),(4,6,2,0),(6,0,0,6)]


def main():
    non = [(x1,x2,y1,y2) for x1 in range(7) for x2 in range(7)
           for y1 in range(7) for y2 in range(7)
           if not ((x1,x2) in T_SET and (y1,y2) in T_SET)]
    N = len(non)
    idx = {v:i for i,v in enumerate(non)}
    A = np.zeros((N,N), dtype=np.int8)
    E = 0
    for i,u in enumerate(non):
        for j in range(i+1,N):
            v = non[j]
            d = ((u[0]-v[0])%7,(u[1]-v[1])%7,(u[2]-v[2])%7,(u[3]-v[3])%7)
            if (d[0],d[1]) in T_SET and (d[2],d[3]) in T_SET:
                A[i,j] = A[j,i] = 1; E += 1
    degs = A.sum(axis=1)
    w = np.linalg.eigvalsh(A.astype(np.float64))
    # group elements
    def mul(g,h):
        a,b,c,d=g; e,f,k,l=h
        return ((a*e+b*k)%7,(a*f+b*l)%7,(c*e+d*k)%7,(c*f+d*l)%7)
    def mat_act(g,v):
        a,b,c,d=g
        return ((a*v[0]+b*v[1])%7,(c*v[0]+d*v[1])%7)
    g0=(0,4,6,2); powg=[(1,0,0,1)]
    for _ in range(5): powg.append(mul(powg[-1],g0))
    elems=[]
    for j1 in range(6):
        for j2 in range(6):
            for sw in (0,1):
                def f(v,j1=j1,j2=j2,sw=sw):
                    a=mat_act(powg[j1],(v[0],v[1])); b=mat_act(powg[j2],(v[2],v[3]))
                    if sw: a,b=b,a
                    return (a[0],a[1],b[0],b[1])
                elems.append((j1,j2,sw,[idx[f(v)] for v in non]))
    # orbits on vertices
    seen=set(); orbs=[]
    for i,v in enumerate(non):
        if i in seen: continue
        orb={perm[i] for (_,_,_,perm) in elems}
        orbs.append(orb); seen|=orb
    # fixed counts and multiplicities
    fix=np.zeros((6,6,2),dtype=int)
    for j1,j2,sw,perm in elems:
        fix[j1,j2,sw]=sum(1 for i in range(N) if perm[i]==i)
    eta=np.exp(2j*np.pi*np.arange(6)/6)
    mult={}
    for k in range(6):
        for eps in (1,-1):
            tot=0
            for j1 in range(6):
                for j2 in range(6):
                    for sw in (0,1):
                        tot += (eta[(k*(j1+j2))%6]*(eps if sw else 1))*fix[j1,j2,sw]
            mult[f"1d_k{k}_eps{eps}"] = int(np.rint((tot/72).real))
    for a in range(6):
        for b in range(a+1,6):
            tot=0
            for j1 in range(6):
                for j2 in range(6):
                    tot += (eta[(a*j1+b*j2)%6]+eta[(b*j1+a*j2)%6])*fix[j1,j2,0]
            mult[f"2d_pair{a}_{b}"] = int(np.rint((tot/72).real))
    # ordered pairs orbits count (Burnside): sum fixed(g)^2 / 72
    pair_orbits = sum(int(v)**2 for v in fix.reshape(-1))//72
    # check Burnside vertex orbits
    vertex_orbits = sum(int(v) for v in fix.reshape(-1))//72
    out = {
        "N_Gprime": N,
        "edges_Gprime": E,
        "degrees_min_max": [int(degs.min()), int(degs.max())],
        "spectrum_min_max": [float(w[0]), float(w[-1])],
        "G0_order": 72,
        "vertex_orbits": vertex_orbits,
        "ordered_pair_orbits": pair_orbits,
        "orbit_sizes_on_vertices": sorted(len(o) for o in orbs),
        "irrep_multiplicities": mult,
        "sum_d_m_check": sum((1 if k.startswith("1d") else 2)*v for k,v in mult.items()),
        "sum_m2_check": sum(v*v for v in mult.values()),
        "expected_commutant_dim": pair_orbits,
        "symmetry_reduced_SDP": {
            "blocks": "12 blocks of size m (1d irreps) + 15 blocks of size 2m (2d irreps)",
            "total_PSD_side_sum": sum(v for k,v in mult.items() if k.startswith("1d")) + 2*sum(v for k,v in mult.items() if k.startswith("2d")),
            "real_primal_variables_sum_m2": sum(v*v for v in mult.values()),
            "edge_orbit_constraints": 6759,
        },
        "omega_Gprime": 64,
        "clique_cover_lower": 1672/64,
        "bounds_context": {
            "alpha_Gprime_bounds_concurrent": [20, 23],
            "alpha_Q2_bounds_concurrent": [21, 24],
            "theta_Gprime_lower": 20,
            "theta_Gprime_upper_by_induced_theta_Q2": 27.214530150240957,
        },
    }
    with open(os.path.join(OUT, "gprime_structure.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps({k:v for k,v in out.items() if k!="orbit_sizes_on_vertices"}, indent=1))
    print("orbit size distribution", {s: out["orbit_sizes_on_vertices"].count(s) for s in sorted(set(out["orbit_sizes_on_vertices"]))})


if __name__ == "__main__":
    main()
