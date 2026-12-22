#!/usr/bin/env python3
"""Phase 37: theory of P9 mixtures of distinct hitting crystals/cosets; formulas and candidate analysis."""
import json,math,os
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
endpoints={
 'C0_n9bestR2':{'R2':0.006290758767102833,'Rphi':0.5164315747890063,'RJ':-0.02082257009973043,'Rfull':0.003175784868794329,'D':39},
 'C1_n9bestRphi':{'R2':0.26145148765147974,'Rphi':0.429682791149129,'RJ':0.20262957313767238,'Rfull':-0.04714444252055805,'D':41},
 'C2_orbit6_split':{'R2':0.2715046841148201,'Rphi':0.4813107135129353,'RJ':0.1868999779880669,'Rfull':0.015904210270506924,'D':39},
 'C3_orbit5_split':{'R2':0.1119983190636038,'Rphi':0.48068524142641844,'RJ':0.06085309112896109,'Rfull':0.12942232216720018,'D':33},
 'C0_C1_weighted_average_half':{'R2':(0.006290758767102833+0.26145148765147974)/2,'Rphi':(0.5164315747890063+0.429682791149129)/2},
}
out={'endpoints':endpoints,'P9_convex':'P9={p>=0,sum1,Wp=theta^-9 1} is convex polytope; any mixture of P9 points (crystals/cosets/mixtures) is P9. Uniform Kperp and affine translates are exact P9 u1 minimizers via Fourier support K; mixtures stay P9 and energy m=pWp may include cross terms.',
 'mixture_formulas':{
   'p':'p=sum_a w_a p_a, w_a>=0,sum w=1; p_a=uniform on coset H_a=K_a^perp+x_a (|H|=7^6=117649).',
   'm':'m=p^T W p=theta^-9 sum_a w_a^2 + 2 sum_{a<b} w_a w_b c_ab, c_ab=p_a^T W p_b = (1/7^12) sum_{x in H_a,y in H_b} W_{x-y} >=0.',
   'target':'target=(ln(1/u1)/m) p^T(W o A) p; cross terms included.',
   'row':'K_x(y)=p_y W_xy/m; for x in H_a, y may lie in any H_b with W_xy>0: cross transitions across crystals exist unless cross W zero; C_i(x)=sum_sym p_i(sym)^2 still with support subset of {x_i-1,x_i,x_i+1}, size<=3.',
   'R2':'R2=sum_i E_x[-ln C_i(x)]-target; Rphi=sum_i E_x[phi(C_i(x))]-target; R_J=-sum_i ln E_x[C_i(x)]-target; R2=R_J+sum gaps.',
   'convexity':'No convexity/concavity theorem for w->R2 or Rphi: target and m are rational (cross terms), logs/phi of rational conditional collisions; cross transitions can raise or lower C_i; endpoint values and weighted averages do not determine interior.'},
 'support_types':'Phase35 four centered types s1,s2_d1,s2_d2,s3 remain because each row has <=3 next symbols; mixture/cross transitions change probability patterns/C_i, not the type set. Active crystal support sizes:117649 each; union can overlap (same K cosets) or be disjoint/partly overlapping (different K).',
 'same_K_evidence_Phase31_PodE':{'all343 vertices':{'R2':0.006290758767102833,'Rphi':0.5164315747890063},
   'example_pairwise_g(1,0,0)_t=.5':{'R2':0.9549758168,'Rphi':1.3614231077},
   'note':'same-K coset-simplex: interior above tied vertices; all342 pairwise minima at vertices (w2), dense samples above; not proof of global convexity.'},
 'candidate_mixtures':[
   'C0(low R2 .00629,Rphi .5164) with C1(low Rphi .42968,R2 .26145): seek Rphi drop while keeping R2 low; cross c01 unknown small/large; test w=0.05..0.5.',
   'C0 with C3(orbit5 split R2 .1120,Rphi .4807) or C2(orbit6 split R2 .2715,Rphi .4813); C1 with C3/C2.',
   'C0 with same-K cosets/other K; mixtures of 2-4 crystals; weights grid and SLSQP over simplex.',
   'product/sheared n9 crystals (R2 low e.g. w4 best n18 blocks) mixtures; other coset translates change cross c_ab but not endpoints.',
   'monitor R2/Rphi/RJ/target/m, cross inner product c_ab, conditional C_i supports and EC; search R2<.006290759 or Rphi<.429682791.'],
 'theory_obstructions':[
   'No inequality R2(mixture)>=sum w R2 endpoints or Rphi>=weighted average; same-K interior empirical above not theorem.',
   'Cross c_ab can make m,target vary nonlinearly; if cross W is small, row laws nearly separate and mixture approaches weighted averages; if cross large, new mixed rows can smooth or concentrate collisions; both signs conceivable.',
   'P9 extreme points not classified; uniform Kperp/coset crystals are vertices of fixed-K quotient simplex P9∩{supp Fourier⊂K}, but may be decomposable/other extreme points of full P9; global nonlinear R2/Rphi minimizer need not be an extreme point. KKT active zeros/internal stationarity on faces needed.',
   'Support-type/KKT finite-state barriers from Phase35: probabilities/moments crystal- and mixture-dependent, no uniform mass/variance bound; barG/G3 crystal-specific; no all-n proof.',
   'No numerical mixture evaluation of distinct K performed here; w1 evaluator/w2 optimizer needed. No all-n claim.'],
 'weighted_average_C0_C1_half':{'R2':endpoints['C0_C1_weighted_average_half']['R2'],'Rphi':endpoints['C0_C1_weighted_average_half']['Rphi'],'note':'reference linear interpolation only; actual mixture may differ and can be above/below.'}}
with open(os.path.join(OUT,'01_mixture_theory.json'),'w') as f:json.dump(out,f,indent=2)
print('endpoints',endpoints['C0_n9bestR2'],endpoints['C1_n9bestRphi']);print('half avg',endpoints['C0_C1_weighted_average_half'])
