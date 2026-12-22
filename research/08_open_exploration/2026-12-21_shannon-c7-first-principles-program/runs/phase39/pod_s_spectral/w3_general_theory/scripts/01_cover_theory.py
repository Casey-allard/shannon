#!/usr/bin/env python3
"""Phase 39: cover formulation for dim7 hitting K<=F7^21; exact sanity checks."""
import itertools,json,math,os
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
N0=7**7-1
exp_bad_random=N0*(5/7)**21
B_sys=5**7-1
# verify direct-sum systematic [I7 | columns 2e_i,3e_i] hits D7\{0}
allowed=(0,1,2,5,6)
bad=0; examples=[]
for a in itertools.product(allowed,repeat=7):
    if all(x==0 for x in a):continue
    ok=any(((2*x)%7 in (3,4)) or ((3*x)%7 in (3,4)) for x in a)
    if not ok:
        bad+=1
        if len(examples)<5:examples.append(a)
out={'N_nonzero_F7_7':N0,'expected_random_bad_21cols':exp_bad_random,'systematic_initial_bad':B_sys,
 'fraction_systematic':B_sys/N0,'expected_random_bad_after_k':{str(k):N0*(5/7)**k for k in [1,7,14,21,28]},
 'single_column_coverage_full_nonzero':2*7**6,'single_column_fraction':2/7,
 'direct_sum_systematic_check':{'columns':'[I7 | 2I7,3I7] (each block columns e_i,2e_i,3e_i; equivalent to seven direct-sum hitting lines (1,2,3) in three-coordinate blocks)','D7_vectors_checked':B_sys,'uncovered':bad,'examples':examples,'hitting':bad==0},
 'set_cover_interpretation':'Universe U=F7^7\\{0}, |U|=823542. Each nonzero column c gives S_c={a in U:a·c in{3,4}}, size2*7^6=235298 (exact for every nonzero c). Hitting means U subset union of21 S_{c_j}. Random cols leave expected704 bad; systematic first7 e_i reduce universe to D7\\{0}=78124, then14 cols must cover D7\\{0}; direct-sum [I|2I,3I] does cover it (uncovered0).',
 'greedy_notes':'Any first column removes exactly2/7 of U=235298 (independent of c≠0); random remaining fraction decays (5/7)^k => expected704 at k21. Structured columns overlap more/less; equality has strong correlation. Simple counting gives no obstruction since14 block columns cover systematic remainder. Greedy set-cover over candidate columns (or local search on14 columns) is a concrete systematic-(I7|C) construction route; random G at dim7 is extremely unlikely to hit (expected704 uncovered but dependencies).',
 'local_moves':{
   'GL7_rows':'G->AG leaves row span K unchanged; all hits/metrics invariant; just basis/generator change.',
   'column_permutation':'Reorders coordinates; hitting invariant; target/Rfull/weight enumerator invariant; R2/Rphi/RJ order-dependent (prefix).',
   'column_sign_flip':'c_j->-c_j: swaps3<->4 values and preserves condition a·c in{3,4}; automorphism; W/metrics invariant (C7 reflection).',
   'general_column_scaling_lambda':'not preserve target set{3,4} except lambda=+-1; can change hitting.',
   'column_replacement':'changes K; may preserve/break hitting; check via cover/uncovered bad set; local search move.',
   'column_addition_by_shear':'Triangular/shear extension (Phase34/36) changes columns of later block by linear combinations of earlier hitting blocks while preserving hitting; effective s∈F7^6 at18+3 n21.'},
 'known_constructions':{
   'direct_sum_seven_lines':'dim7, R2=.568758478,Rphi1.067434641,D=2187; systematic block cover above; shears can lower R2.',
   '18+3_shears':'K18 hitting dim6 + L=(1,2,3) last3; any phi; effective s=v.phi∈F7^6 (7^6=117649) for metrics; D3∩Lperp={0,+-v}, v=(1,1,6).',
   'direct_sums':'n9bestR2^2 xor L3 R2=.093832729,Rphi1.185353813,D=4563; n12bestR2 xor n9bestR2 R2=.050201623218; n15bestR2 xor n6bestR2 .050201623; n18bestR2 xor L .093832729.',
   'general_block_triangular':'any hitting diagonal blocks + arbitrary off-diagonal maps preserve hitting; equality direct sums/shears are special; general systematic (I7|C) covers may be non-block.'},
 'why_low_R2_structured':'Low-R2 n9 crystal arises from a sheared K6 base + line: coupling concentrates early prefix conditionals, collapsing Elog sum while raising Rphi; R2 near zero is a crystal-specific cancellation (RJ=-.02082+gap.02711=.00629). Direct sums have larger R2 (.05-.57); random general 21-col G is extremely unlikely to hit (expected704 bad) and even if hitting likely has larger D/state entropy, no shear-aligned prefix concentration. Thus structured shears/block-triangular/direct sums are the guided families; unstructured systematic covers may exist but need optimization.',
 'candidate_search':['Greedy set cover of D7\\{0} by14 columns for systematic [I7|C]; start direct-sum columns, exchange candidates maximizing cover; then local search; evaluate R2/Rphi/D on hits.',
                      'Local search on G columns: replace one column, GL7 normalizations, sign flips, column swaps/orders; maintain hitting via uncovered B or D7 cover.',
                      'Enumerate/perturb known 18+3 shears effective s∈F7^6 and block-triangular n12+n9/n15+n6/n9+n9+n3; coordinate order interleavings.',
                      'Alon-Furedi polynomial method gives dim<=7 at n21 tight but does not classify equality; direct sums/shears prove existence; non-block equality unknown. No all-n proof.']}
with open(os.path.join(OUT,'01_cover_theory.json'),'w') as f:json.dump(out,f,indent=2)
print('expected random bad',exp_bad_random,'sys bad',B_sys,'direct sum uncovered',bad,'examples',examples)
