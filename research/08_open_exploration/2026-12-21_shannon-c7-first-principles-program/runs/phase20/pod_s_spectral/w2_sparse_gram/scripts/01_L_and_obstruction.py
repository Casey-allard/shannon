#!/usr/bin/env python3
r"""Phase20: evaluate L_{C0*}=1-lnC0-C_full/C0-target on Phase19 P3 candidates;
compute monomial/SOS size obstruction counts."""
import json, math
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
C0=0.40488175
p19=HERE.parents[3]/"phase19/pod_s_spectral/w2_sos_moment/outputs/01_tangent_q.json"
d=json.load(open(p19))
vals=[]
for k,r in d['points'].items():
    L=1-math.log(C0)-r['C_full']/C0-r['target']
    vals.append({'name':k,'C_full':r['C_full'],'target':r['target'],'L':L})
vals.sort(key=lambda z:z['L'])
out={'C0':C0,'definition':'L_{C0}=1-lnC0-C_full/C0-target; L>=0 on P3 => R_full>=0 (tangent bound)','candidates':vals,
     'min_L':vals[0],'all_sampled_positive':all(v['L']>0 for v in vals),
     'n_candidates':len(vals),'values_focus':{k:next(v for v in vals if v['name']==k) for k in ['H','uniform','p1^3']}}
# SOS / Handelman dimension counts
N=343; dimP3=N-125  # W row rank125; affine constraints Wp=m1 (sum implied)
M=1+N+N*(N+1)//2  # degree<=2 monomials in N variables
# Translation group order343; monomial orbits degree<=2: const1; linear N/343=1 orbit; squares1; cross unordered pairs C(N,2)/N=(N-1)/2=171
orbits_mon=1+1+1+(N-1)//2
# multiplicity decomposition: constant trivial + (linear+squares+cross orbits)=1+1+171=173 regular copies
m_triv=1+173; m_nontriv=173
inv_vars=m_triv*(m_triv+1)//2 + (N-1)*m_nontriv*(m_nontriv+1)//2
out['sos_obstruction']={
 'P3':{'N':N,'affine_dim':dimP3,'p_variables':N,'linear_equalities_rank':125,'inequalities_p_ge_0':N},
 'homogenized_degree':4,'sos_degree2_monomials_full':M,'dense_Gram_sym_entries_full':M*(M+1)//2,
 'translation_group_order':343,'monomial_orbits_degree_le2':orbits_mon,
 'translation_invariant_SOS_PSD_blocks':{'nontrivial_chars':N-1,'block_size_nontrivial':m_nontriv,'trivial_block_size':m_triv,'total_invariant_quadratic_variables':inv_vars},
 'note':'Even translation-invariant SOS has 342 blocks of size173 plus one174; ~5.16M Gram variables before coordinate group; no coord-symmetry block SDP built. Handelman degree3 monomials C(343+3,3)=6,824,? enormous; not attempted.',
 'handelman_degree3_monomials':math.comb(N+3,3),
 'sdp_run':False,'primal_dual_values':None,'gap':None,
 'reason':'size obstruction; no explicit SOS/moment SDP solved; no PSD/rational certificate'
}
with open(OUT/'01_L_and_obstruction.json','w') as f: json.dump(out,f,indent=2)
print('minL',vals[0]); print('n',len(vals),'allpos',out['all_sampled_positive']); print(json.dumps(out['sos_obstruction'],indent=1))
