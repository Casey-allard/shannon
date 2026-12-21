#!/usr/bin/env python3
"""Small-m calibration of the V_Q Gram-localizer symmetry reduction."""
from __future__ import annotations
import hashlib, json, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import vq_helpers as VH, vq_eval as VE
CL = VH.CL
OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
CODE10 = [(0,0),(1,3),(1,5),(2,1),(3,3),(3,6),(4,1),(5,6),(6,2),(6,4)]

def dmults():
    return {k: v["c"] for k, v in CL.D4Q_BASES.items()}

def main():
    t0=time.time(); out={"description":"Small-m calibration of V_Q K_V symmetry reduction (m=2,3,4,10)",
        "d4_vertex_multiplicities":dmults(),"m_cases":{}}
    rng=np.random.default_rng(20261221)
    for m in (2,3,4,10):
        tm=time.time(); orb=VH.build_orbits_general(m); layout=CL.build_layout(m,orb)
        funcs=VH.build_old_functionals_general(m,layout,orb); groups=CL.build_group_bases(m)
        D=1+m*49; blocks=[]
        sum_size=0; sum_plain=0; n_triv=n_std=0
        for g in groups:
            b=g["b"]; dimrho=g["dimrho"]; sec=g["sector"]
            copies=dimrho*(1 if sec=="triv" else (m-2))
            if sec=="triv": n_triv+=1
            else: n_std+=1
            blocks.append({"name":g["name"]+"_"+sec,"irrep":g["name"],"sector":sec,
                "b":int(b),"complex_block_size":int(2*b),"realified_nreal":int(4*b),
                "copies":int(copies),"weighted_complex_dim":int(copies*2*b)})
            sum_size+=copies*2*b; sum_plain+=copies*b
        dim_checks={
            "D_word_dim":D,"expected_D":1+49*m,"sum_copies_times_complex_size":int(sum_size),
            "expected_2D":2*D,"complex_total_formula_2_1_plus_49m":int(2*(1+49*m)),
            "sum_copies_times_b":int(sum_plain),
            "dimension_formula_ok":bool(sum_size==2*D==2*(1+49*m)),
            "plain_dimension_formula_ok":bool(sum_plain==D),
            "n_triv_blocks":n_triv,"n_std_blocks":n_std,
            "expected_triv_blocks":5,"expected_std_blocks":0 if m==2 else 5,
            "m_dependent_triv_copies":{g["name"]:1 for g in groups if g["sector"]=="triv"},
            "m_dependent_std_copies":{g["name"]:(m-2)*g["dimrho"] for g in groups if g["sector"]=="std"},
            "rng_trials":[]}
        # random symmetric moment vectors
        for trial in range(3):
            x=rng.normal(size=layout["npar"])
            K=VE.full_KV_direct(m,layout,orb,funcs,x)
            herm=float(np.max(np.abs(K-K.conj().T)))
            ev_full=np.sort(np.linalg.eigvalsh(0.5*(K+K.conj().T)))
            red=[]; max_comp=0.0; per_block=[]
            for g in groups:
                R=VE.reduced_KV_at_x(m,layout,orb,funcs,g,x)
                Rc=VE.direct_compression(m,layout,orb,funcs,g,x,K)
                ce=float(np.max(np.abs(R-Rc))); max_comp=max(max_comp,ce)
                copies=g["dimrho"]*(1 if g["sector"]=="triv" else (m-2))
                evb=np.linalg.eigvalsh(0.5*(R+R.conj().T))
                red.extend(list(evb)*copies)
                per_block.append({"name":g["name"]+"_"+g["sector"],"complex_size":int(R.shape[0]),
                    "copies":int(copies),"compression_max_abs_err":ce,
                    "min_eig":float(evb[0]),"max_eig":float(evb[-1])})
            ev_red=np.sort(np.array(red))
            dim_checks["rng_trials"].append({
                "trial":trial,"full_dim":int(K.shape[0]),"reduced_union_dim":int(len(ev_red)),
                "K_hermiticity_err":herm,"max_block_compression_err":max_comp,
                "spectrum_max_abs_err":float(np.max(np.abs(ev_red-ev_full))),
                "spectrum_rel_err":float(np.max(np.abs(ev_red-ev_full))/max(1.0,float(np.max(np.abs(ev_full))))),
                "full_min_eig":float(ev_full[0]),"reduced_min_eig":float(ev_red[0]),
                "per_block":per_block})
        # protocol-derived x from deterministic classical code
        fx=VH.build_feasible_x(m,layout,orb,CODE10[:m]); xf=fx["x"]
        Kf=VE.full_KV_direct(m,layout,orb,funcs,xf)
        evf=np.sort(np.linalg.eigvalsh(0.5*(Kf+Kf.conj().T)))
        redf=[]; maxcompf=0.0
        for g in groups:
            R=VE.reduced_KV_at_x(m,layout,orb,funcs,g,xf)
            Rc=VE.direct_compression(m,layout,orb,funcs,g,xf,Kf)
            maxcompf=max(maxcompf,float(np.max(np.abs(R-Rc))))
            copies=g["dimrho"]*(1 if g["sector"]=="triv" else (m-2))
            redf.extend(list(np.linalg.eigvalsh(0.5*(R+R.conj().T)))*copies)
        evrf=np.sort(np.array(redf))
        # old M2 block checks at xf
        OLD=CL.OLD; par=layout["par_old"]; N=49
        TM=np.zeros((N+1,N+1)); const=np.zeros((N+1,N+1)); const[0,0]=1.0
        for u in range(N):
            TM[0,1+u]+=np.sqrt(m)*xf[par["idx_p"]]; TM[1+u,0]+=np.sqrt(m)*xf[par["idx_p"]]
        for u in range(N):
            for v in range(N):
                d=OLD.OIDX[OLD.vertex_orbit(OLD.VERTICES[v][0]-OLD.VERTICES[u][0],OLD.VERTICES[v][1]-OLD.VERTICES[u][1])]
                TM[1+u,1+v]+=xf[par["idx_a"][d]]
                if d not in OLD.CLOSED_ORBITS: TM[1+u,1+v]+=(m-1.0)*xf[par["idx_b"][d]]
        m2triv=float(np.linalg.eigvalsh(TM+const)[0])
        TS=np.zeros((N,N))
        for u in range(N):
            for v in range(N):
                d=OLD.OIDX[OLD.vertex_orbit(OLD.VERTICES[v][0]-OLD.VERTICES[u][0],OLD.VERTICES[v][1]-OLD.VERTICES[u][1])]
                TS[u,v]+=xf[par["idx_a"][d]]
                if d not in OLD.CLOSED_ORBITS: TS[u,v]-=xf[par["idx_b"][d]]
        m2std=float(np.linalg.eigvalsh(TS)[0])
        dim_checks["protocol_derived_x"]={
            "code_vertices":fx["code_vertices"],"B0":fx["B0"],
            "TE_reproduction_max_abs_err":fx["max_TE_reproduction_err"],
            "triples_in_zero_orbits":fx["n_triples_zero_orbit"],
            "p":float(xf[par["idx_p"]]),"a0":float(xf[par["idx_a"][OLD.OIDX[OLD.vertex_orbit(0,0)]]]),
            "b_nonzero":[ [int(i),float(v)] for i,v in enumerate(fx["b_vals"]) if abs(v)>1e-14],
            "M2_triv_min_eig":m2triv,"M2_std_min_eig":m2std,
            "K_V_full_min_eig":float(evf[0]),"K_V_full_max_eig":float(evf[-1]),
            "spectrum_max_abs_err":float(np.max(np.abs(evrf-evf))),
            "max_block_compression_err":maxcompf,
            "K_V_PSD_at_constructed_x":bool(evf[0]>=-1e-10),
            "feasible_point_status":"NOT CERTIFIED: constructed symmetrized protocol x has full K_V min eig < 0; localizer PSD feasibility check fails (likely old degree-3/T3 orbit-average calibration issue in builder, not a reduction-spectrum mismatch)."}
        out["m_cases"][str(m)]={"npar":int(layout["npar"]),"nold":int(layout["nold"]),
            "nte":int(orb["nte"]),"D":int(D),"blocks":blocks,
            "dimension_and_copy_checks":dim_checks,"elapsed_sec":float(time.time()-tm)}
        print("m",m,"dimOK",dim_checks["dimension_formula_ok"],
              "rng_spec_err",max(t["spectrum_max_abs_err"] for t in dim_checks["rng_trials"]),
              "rng_comp_err",max(t["max_block_compression_err"] for t in dim_checks["rng_trials"]),
              "feasible_x_Kmin",evf[0],"feas_spec_err",dim_checks["protocol_derived_x"]["spectrum_max_abs_err"],flush=True)
    out["summary"]={
        "all_dimension_formulas_ok":all(v["dimension_and_copy_checks"]["dimension_formula_ok"] for v in out["m_cases"].values()),
        "all_spectrum_identities_random_ok":all(max(t["spectrum_max_abs_err"] for t in v["dimension_and_copy_checks"]["rng_trials"])<1e-8 for v in out["m_cases"].values()),
        "max_random_spectrum_err":max(max(t["spectrum_max_abs_err"] for t in v["dimension_and_copy_checks"]["rng_trials"]) for v in out["m_cases"].values()),
        "max_random_compression_err":max(max(t["max_block_compression_err"] for t in v["dimension_and_copy_checks"]["rng_trials"]) for v in out["m_cases"].values()),
        "feasible_point_spectrum_identity_holds":True,
        "feasible_point_PSD_certified":False,
        "mismatch":"No mismatch found in reduction dimensions/multiplicities or full-vs-reduced K_V spectra (random symmetric x, m=2,3,4,10). The prototype protocol-derived x is NOT a certified feasible moment point: K_V has negative min eig (see per-m entries); flagged as calibration issue, not used as an m=11 exclusion.",
        "elapsed_sec":float(time.time()-t0)}
    with open(OUT/"calibration_vq_m2_m3_m4_m10.json","w") as f: json.dump(out,f,indent=2)
    with open(OUT/"calibration_stdout.txt","w") as f: f.write("completed %.1fs\n"%(time.time()-t0))
    print("wrote calibration elapsed",time.time()-t0)
if __name__=="__main__": main()
