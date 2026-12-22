#!/usr/bin/env python3
"""Phase 38: many-crystal P9 mixture theory, common stabilizer/quotient formulas, Phase37 evidence summary."""
import json,math,os
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
C={
'C0':{'R2':0.006290758767102833,'Rphi':0.5164315747890063,'RJ':-0.02082257009973043,'Rfull':0.003175784868794329,'D':39},
'C1':{'R2':0.26145148765147974,'Rphi':0.429682791149129,'RJ':0.20262957313767238,'Rfull':-0.04714444252055805,'D':41},
'C2':{'R2':0.2715046841148201,'Rphi':0.4813107135129353,'RJ':0.1868999779880669,'Rfull':0.015904210270506924,'D':39},
'C3':{'R2':0.1119983190636038,'Rphi':0.48068524142641844,'RJ':0.06085309112896109,'Rfull':0.12942232216720018,'D':33},
'C4':{'R2':0.12528616388052471,'Rphi':0.4837978495669021,'RJ':0.10820772167894943,'Rfull':0.12942232216720018,'D':33}}
out={'endpoints':C,
 'P9_convex_and_m':'P9={p>=0,sum1,Wp=theta^-9 1}; any convex combination of P9 points stays P9. In particular m=p^TWp=theta^-9 CONSTANT for every p in P9 (Wp=theta^-9 1); for P9 points p_a,p_b cross p_a^TWp_b=theta^-9 too. Corrects the Phase37 theory draft formula allowing variable m/c_ab: c_ab=theta^-9 always; m=theta^-9.',
 'target_formula':'target=(ln(1/u1)/m) sum_{a,b} w_a w_b p_a^T(W o A)p_b, m=theta^-9; diagonal=endpoint target_a, cross tau_ab can vary; target quadratic in w (not linear).',
 'row_mixture':'P(Y=y|X=x)=theta^9 p_y W_xy=sum_a w_a K_a(x,y), where K_a(x,y)=theta^9 p_a(y)W_xy is a stochastic row kernel for every x (W p_a=theta^-9 1). p_mix=sum w_a p_a; R2=sum_i E_{x~p_mix}[-ln C_i(x)]-target; Rphi=sum_i E phi(C_i)-target. p_mix and target are linear/quadratic in w; row collision functionals nonlinear in convex combination of kernels.',
 'common_stabilizer_quotient':'H_a^0=K_a^perp (size7^6=117649); common H=cap_a H_a^0. Since H subset K_a^perp, K_a subset H^perp; p_mix is H-periodic. Quotient Q=F7^9/H size7^{9-dimH}; each coset crystal is union of |H_a|/|H| H-cosets; p(y)=q_{coset(y)} with q_{\\bar y}=sum_{a:bar y in x_a+H_a/|H_a|. Row law at coset x is theta^9 sum_{bar y}q_bar y sum_{d in x-bar y}W_d; finite quotient DP on |Q| states/rows. Two-crystal H dim4(size2401) for generic pairs -> |Q|7^5=16807 (reps97 after translation symmetry); C0/C4 share first6 base and H dim5(size16807)->|Q|7^4=2401(reps13). More distinct crystals shrink H (dimH<=4), quotient grows; no fixed small quotient.',
 'support_types':'Row kernels still supported on next symbols x_i-1,x_i,x_i+1 (<=3); four centered support types s1,s2_d1,s2_d2,s3 remain for any m/weights. Mixtures change probability patterns/C_i only.',
 'many_vs_pairs':[
   'No convexity theorem. Pair curves are tests on edges of simplex; a nonconvex function can in principle have a multi-component interior minimum not visible on any pair edge (negative curvature in a direction supported on >=3 vertices).',
   'Row kernel is linear in weights; more components with small weights can spread cross mass over more cosets/overlap. Phase37 all pairs show large interior humps; spreading can increase conditional entropy/collisions (lower C -> larger R2/Rphi) or, through overlaps, concentrate p_y; no monotone guarantee.',
   'Overlap/common stabilizer: nearly identical crystals (large common H) give smaller humps (C0/C4 H_size16807 max R2 .6554) than generic pairs (H_size2401 max R2 .94-.97); equal mix of many same-K cosets tends to uniform q and huge values (Phase31 uniform q R2 6.332,Rphi6.660), so spreading many cosets raises values strongly there.',
   'Many small weights vs few: at a pure vertex near-boundary perturbations are tested; C0 all342 same-K coset directions and all four C0-pair directions increase R2/Rphi (Phase37 w1/w2/w4), so C0 appears a strict local min along all tested rays. C1 likewise vertex min for Rphi. No proof for untested multi-weight ray/Hessian.',
   'KKT: interior local min requires all partial derivatives equal and Hessian PSD on simplex tangent; tested pair/same-K rays show positive curvature at vertices. Multi-crystal KKT not solved; global nonconvex.'],
 'phase37_numeric_evidence':{
   'pairs':'all10 pairs of C0..C4, 11 weights each; every interior t above both endpoint values for R2 and Rphi; global min R2 .006290758767 at C0, Rphi .429682791149 at C1; example C0+C1 t=.5 R2 .939978156,Rphi1.256519526; near C0 t=.01 R2 .298903974,Rphi.485687693; t=.99 R2 .037803145,Rphi.556359856. C0+C4 t=.5 R2 .655403566,Rphi1.066711651 (smaller hump due shared base/common H).',
   'same_K':'C0/C1 coset-simplex w2 2,825 q evals + w4 5,730 points: no interior lower; best nonvertex C0 R2 .1187 sparse; C1 best nonvertex .264010/.437599 > vertex .261451/.429683; single-coset perturbations all increase.',
   'conclusion':'no dip below n9 vertex minima, no R2/Rphi<=0 in tested mixtures; not proof for all many-crystal weights/cosets.'},
 'candidate_families':[
   'all known C0..C4: triples/quads/5-way; uniform weights, random Dirichlet, SLSQP on weight simplex; compare minimum to vertex .006290759/.429682791.',
   'fixed-base shears s in F7^2 (49) including C0,C4 (shared first6 base) and their coset translates; mixtures of these 49 crystals and with C1/C2/C3.',
   'same-K coset simplex C0/C1 plus mixtures of cosets of multiple K; sparse supports 2-8 as Phase37; multi-K coset shifts.',
   'many-crystal support overlaps: crystals sharing common stabilizer (large H) to reduce hump; test 3-8 cluster mixtures around C0 and C1.',
   'monitor R2/Rphi/RJ/target/m fixed, common H dim/size, quotient |Q|, row supports, conditional C_i; search R2<.006290759 or Rphi<.429682791 or <=0.'],
 'limits':['No convexity theorem; all-pairs/interior humps do not exclude multi-component dips; Phase37 did not test all many weights.',
          'Finite-state/KKT barriers Phase35: support types fixed4 but probabilities/moments crystal-dependent; state count grows; no uniform mass/variance bound; barG/G3 crystal-specific.',
          'No all-n proof; no finite-only Theta claim.']}
with open(os.path.join(OUT,'01_many_theory.json'),'w') as f:json.dump(out,f,indent=2)
print('theory written; endpoints C0',C['C0'],'C4',C['C4'])
