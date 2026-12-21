#!/usr/bin/env python3
"""Phase 17 / w4: n=6 structure at HxH, tangent spaces and nonproduct feasible direction."""
import itertools,json,math,pathlib
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_n6_structure.json'
P=7;U1=1/(2*math.cos(math.pi/7));TH=7/(1+2*U1)
# D6 and hyperplane H6 = ker((1,2,3,1,2,3))
nvec=(1,2,3,1,2,3)
def ell(v): return sum(nvec[i]*v[i] for i in range(6))%P
D6=[v for v in itertools.product(range(P),repeat=6) if all(x in(0,1,6) for x in v)]
# H6 elements count 7^5; compute coset weight sums of D6 by ell class and adjacency count
def acount(d):
    return sum(1 for x in d if x in (1,6))
sums=[0.0]*7; cnts=[0]*7
for d in D6:
    c=ell(d); a=acount(d); sums[c]+=U1**a; cnts[c]+=1
H6size=7**5
m=TH**(-6)
# p_outer uniform on H6: Wp = (1/H6size)* sum_{d in coset?} ; check all cosets equal m
vals=[s/H6size for s in sums]
# D3/H3 constants for support
D3=[v for v in itertools.product(range(P),repeat=3) if all(x in(0,1,6) for x in v)]
def ell3(v): return (v[0]+2*v[1]+3*v[2])%P
H3=[v for v in itertools.product(range(P),repeat=3) if ell3(v)==0]
out={
 'u1':U1,'theta':TH,'face_P6':{'N':7**6,'rank_W6':5**6,'affine_dim':7**6-5**6,
  'support_HxH':49**2,'outside_count':7**6-49**2,'tangent_space_dim':7**6-5**6,
  'tangent_cone':'z in ker W6 and z_x>=0 for x outside HxH','HxH_is_vertex':True},
 'H3':{'size':len(H3),'D3_H3_count':sum(1 for d in D3 if ell3(d)==0)},
 'H6_hyperplane_nonproduct':{'K_vector':list(nvec),'H6_size':H6size,'D6_size':len(D6),
   'D6_H6_coset_weight_sums':sums,'D6_H6_coset_counts':cnts,'W_p_outer_vals':vals,'m_theta_minus6':m,
   'all_cosets_equal_m':all(abs(v-m)<1e-10 for v in vals),
   'note':'p_outer=uniform on H6, H6=ker(1,2,3,1,2,3). K=span(nvec) direct sum of two n=3 lines hitting zero modes; p_outer in P6. Nonproduct (support16807 vs HxH2401). z=p_outer-p0 is feasible: outside HxH p_outer>0 so z_out>=0.'},
 'product_tangent':{'definition':'z=v⊗pH+pH⊗w, v,w in ker W3 (dim218 each)','dimension':436,
   'injectivity':'if v⊗pH+pH⊗w=0, outside HxH forces v_out=w_out=0; on H constant v,w must satisfy v=w=0 since 1_H not in ker W3',
   'nonproduct_complement_dim':7**6-5**6-436,
   'feasible_product_directions':'v,w in tangent cone of P3 (outside H >=0) give feasible product path (pH+t v)⊗(pH+t w)+O(t^2)'},
 'product_direction_slopes_from_n3':{
   'uniform_product_direction':'(u3-pH)⊗pH+pH⊗(u3-pH); R_mix(t)=R_n3((1-t)pH+t u3)*2 by additivity; slopes at0 = 2*(n3 slopes) ~19.616 (Rphi),5.122 (R2), positive (Phase16 slopes 9.808,2.561).',
   'pure_factor_direction':'v in P3 tangent cone, w=0: derivative = n3 directional derivative at H; uniform ray positive; no negative n3 slope found.',
   'product_conclusion':'all tested product feasible directions are positive first variation; HxH local min along product submanifold consistent.'},
 'nonproduct_Rphi_first_variation':{
   'singularity':'At HxH, deterministic levels i=1,2,4,5 have C_i=1. Along any feasible direction making one of these C_i<1, with epsilon_i(t)=1-C_i(t)=a_i t+O(t^2), a_i>0, phi(1-epsilon)~(epsilon/2)ln(2/epsilon) so Rphi(t)-Rphi(0)~+(a_i t/2)ln(1/t)+... ; right derivative is +infinity (positive barrier), never negative.',
   'conclusion':'Rphi has +infinity directional derivative along generic nonproduct directions (including p_outer-p0, since outside mass makes deterministic levels nondeterministic). No descending nonproduct direction for Rphi at first order; all tested directions increase. Rphi is not differentiable at HxH; no finite Hessian.'},
 'nonproduct_R2_first_variation':{
   'formula':'For C_i(0)=1, d/dt[-ln C_i]= -C_i\'(0)>=0 (since C_i(t)<=1). For non-deterministic levels i=0,3, derivative may have either sign in principle.',
   'status':'Finite n6 R2 directional derivative along p_outer-p0 not computed (would require sparse 7^6-state evaluation). No negative derivative found; no counterexample.',
   'mixture_conclusion':'No α>0 with R_phi((1-α)p0+α p_outer)<R_phi(p0) observed/expected by +inf barrier; R2 open.'},
 'proof_needs':[
   'stratified tangent-cone analysis because Rphi not C2 at C=1; derive exact epsilon_i(t) rates from outside mass',
   'for R2: bound negative contributions at non-deterministic levels i=0,3 against positive deterministic-level terms; no proof',
   'no uniform lower bound Rphi/R2 or Lambda; no counterexample; no finite-only Theta(C7) claim'
 ]}
OUT.write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2)[:4000]);print('wrote',OUT)
