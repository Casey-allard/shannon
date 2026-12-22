#!/usr/bin/env python3
"""Phase 48: n9 coset simplex near-vertex directional behavior and theory summary."""
import importlib.util,json,math,os,time
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
S=os.path.abspath(os.path.join(HERE,'..','..','..','phase37','pod_s_spectral','w2_mixtures_opt','scripts','01_coset_mixture.py'))
spec=importlib.util.spec_from_file_location('mix',S);mix=importlib.util.module_from_spec(spec);spec.loader.exec_module(mix)
planes={'C0':mix.K0,'C1':mix.K1};out={'planes':{}}
for nm,K in planes.items():
    digs,code=mix.make_K(K);syn=digs
    base=mix.evaluate_q({0:1.0},syn)
    rec={'vertex':{k:base[k] for k in ['R2','R_phi','R_J','R_full','Ea','target','C_full','EC']},'directions':{}}
    for g in [1,2,3,13,57,89,112,153,307]:
        vals=[]
        for t in [0.0,1e-6,1e-4,1e-3,1e-2,0.05]:
            if t==0:r=base
            else:r=mix.evaluate_q({0:1-t,g:t},syn)
            vals.append({'t':t,'R2':r['R2'],'R_phi':r['R_phi']})
        # one-sided slopes from small t
        rec['directions'][str(g)]={'values':vals,'slope_R2_1e-6':(vals[1]['R2']-vals[0]['R2'])/1e-6,'slope_Rphi_1e-6':(vals[1]['R_phi']-vals[0]['R_phi'])/1e-6,'slope_R2_1e-4':(vals[2]['R2']-vals[0]['R2'])/1e-4,'slope_Rphi_1e-4':(vals[2]['R_phi']-vals[0]['R_phi'])/1e-4}
    out['planes'][nm]=rec
    print(nm,'vertex',{k:base[k] for k in ['R2','R_phi','R_J','R_full']})
    for g,d in rec['directions'].items():print(' dir',g,'slopeR2,slopePhi @1e-4',d['slope_R2_1e-4'],d['slope_Rphi_1e-4'],'t.01',d['values'][4]['R2'],d['values'][4]['R_phi'])
out['theory']={
 'q_simplex':'p_q(y)=q_{Ky}/|H|, q∈Δ343; all vertices q=δ_c are coordinate translations of δ0, W translation-invariant => identical metrics for fixed K.',
 'KKT_vertex':'At q=δ0 interior simplex tangent directions e_g-e_0, g≠0; first-order KKT requires directional derivatives Rphi(q_g−q_0)>=0 and R2 derivatives>=0 for all g. Phase37 w4 single-coset grid all342 directions fromδ0 had R2/Rphi >= vertex; computed near-vertex slopes for sample g positive; δ0 strict local min along tested sparse rays. w2 coordinate descent pushes weights to boundary; all342 pair midpoints minima at vertices. No proof all directions positive/global.',
 'nonconvex':'q→R2/Rphi not convex/concave globally: pair midpoint values far above tied vertices (e.g. C0+? midpoint R2.6056/Rphi1.0765; C1 midpoints .8625/1.1452), uniform q=9×uniform n1 R2=9*.? huge; interior humps. Nonconvex; interior dips in higher-dimensional interior not excluded by convexity; scans found none.',
 'Rphi_vs_R2':'Rphi>=R2 pointwise (phi(C)>=−lnC); equality iff all conditional distributions uniform on support. At C0 gap .510141; C1 gap .168231. This does not prevent Rphi minimization independent; negative-R2 n12 still Rphi positive.',
 'chord_bounds':'For support s≤3, C∈[1/s,1], φ∈[0,ln s]; piecewise chord lower bounds (Phase47): s2 φ>=2ln2(1−C); s3 on[1/3,1/2] φ>=ln2+6(ln3−ln2)(1/2−C), on[1/2,1] φ>=2ln2(1−C). Expectations depend on q-dependent EC; no uniform lower bound over q proven.',
 'tensor':'Rphi/R2 additive under tensor products; for fixed K coset simplex, q mixing destroys pure product form unless q product; no universal concavity.',
 'search':'Fix K and set δ0 wlog by translation. Optimize q∈Δ343 projected gradient/SLSQP with quotient evaluator; start vertices, sparse supports, pair directions; check KKT derivatives near vertices; explore other hitting K planes (C1 lower Rphi), order/tensor products. Negative/near-zero R2 directions do not necessarily lower Rphi (Rphi>=R2 but can stay high); monitor EC/φ gap. No all-n proof.'}
with open(os.path.join(OUT,'01_simplex_theory.json'),'w') as f:json.dump(out,f,indent=2)
