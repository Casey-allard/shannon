# Phase 26 / Pod S / c7-s-w2 — equality distributions/crystals for R_J slicing

**Write scope:** this directory only (`runs/phase26/pod_s_spectral/w2_equality_crystals/`).
No git/installs/pycache/other-pod writes.

## Definitions implemented

For arbitrary p on V_n=Z7^n: `m=p^T W p`, `W=W_u1^{tensor n}`;
`q(x,y)=p_x p_y W_xy/m`; conditional row `K_x(y)=p_yW_xy / sum_{y'} p_{y'}W_{xy'}`;
`target=(ln(1/u1)/m) sum p_x p_y W_xy a(x,y)=ln(1/u1) E_q[a]`;
`EC_i=E[C_i]` sequential conditional collisions;
`R_J(p)=sum_i -ln(EC_i)-target`.  Slices fixing first coordinate:
`w_a=sum_z p(a,z)`, `p_a(z)=p(a,z)/w_a`; surplus `D=R_J(p)-sum_a w_a R_J(p_a)`.
Script `scripts/01_equality_search.py` implements `ev`/`slices`/`surplus` for n<=3.

## 1. Crystal family (independent support) — equality 0=0

Take S1={0,2,4} independent in C7; S_n=S1^n (sizes 3,9,27) is independent in
C7^{boxtimes n}.  Uniform and 3 random Dirichlet weights on S_n:
- n=1: R_J=-0.0, R2=0, target=0, EC=1, E_adj=0.
- n=2: R_J=-4.4e-16 (uniform), others ~0; slices 3/3 all crystals (R_J~0);
  weighted slices~0, surplus D~0.
- n=3: R_J=2.0e-15 (uniform), others0; 3 slices all crystals; D~2.4e-15.
Theorem: `E_q[a]=0` iff support is independent (q diagonal); then every conditional
row is deterministic (only y=x), C_i=1, EC_i=1, target=0, hence **R_J=R2=R_phi=0**;
any slice of an independent set is independent, so every slice R_J=0 and D=0.
This holds for **any** weights on any independent set, including uniform "diagonal"
distributions and non-maximum codes.

Mixture/union of crystals not independent: union S1∪{1,3,5} (n1 uniform6):
R_J=.579054565, R2=.597435362, target=.282948864, E_adj=.480501, EC=.422315 => not
equality.  Uniform full n1: R_J=.703599411; uniform full n2: R_J=1.407198822,
weighted slices=.703599411, D=.703599411>0.

## 2. Positive-R_J equality family: crystal first coordinate tensor arbitrary rest

Let w be any distribution supported on an independent set of C7 (first coordinate) and
r an arbitrary distribution on Z7^{n-1}; p=w⊗r.  Then first-coordinate rows are
deterministic (support values pairwise nonadjacent; W_aa'=0), slices for a in supp(w)
are all r, and `R_J(p)=R_J(r)` (levels i>=1 equal r levels; first level -ln EC_0=0;
target canonical additive/decomposes).
Tested w=[.2,.3,.5] on {0,2,4}:
- n=2 w⊗uniform7: R_J=**0.703599410785**, slices all R_J=.703599410785, weighted
  slices=.703599410785, **D=4.44e-16**.
- n=3 w⊗uniform49: R_J=**1.407198821570**, weighted slices=1.407198821570,
  **D=2.0e-15**.
So equality D=0 can hold with R_J>0; these are tensor products of a crystal factor
with arbitrary rest.  If rest is also crystal, this reduces to family1.

## 3. First marginal independent with different slices is NOT automatic equality

n2: weights w=[.2,.3,.5] at first coords {0,2,4}; slices p_0=uniform7 (R_J=.703599),
p_2=crystal S1 (R_J=0), p_4=delta (R_J=0).  First marginal independent.
`R_J(p)=.123491513231`, `sum w R_J(p_a)=.140719882157`, **D=-.017228368926 <0**.
Thus (i) first-coordinate support independent alone does not give equality, (ii) the
weighted-slice inequality R_J(p)>=sum wR_J(p_a) is FALSE for arbitrary distributions
(only empirically checked on global P_n candidates).

Random search: 310 distributions (60 n1 Dirichlet, 120 n2 Dirichlet, 100 n2 random
supports k1..14, 30 n3 Dirichlet).  **18 have |D|<1e-9; all lie in predicted families
(n1 E=0 crystals, or n2 independent support/first marginal independent); 0 outside.**
Min positive D=.000637859; **min D all=-.058529386 (negative occurrences exist)**.
So D=0 is rare and D<0 is possible outside crystals; no new positive equality beyond
family2 found.

## 4. Can an equality distribution lie in P_n (Wp=theta^-n 1)?

No equality candidate found is in P_n:
- crystals n1,n2,n3: residual ||Wp-m1||_2=.198917,.227800,.225962,
  max abs=.116431,.056632,.023257; Wp for n1 crystal S1 takes values
  [.333333,.369972,.333333,.369972,.333333,.184986,.184986] (not constant);
- product crystal×uniform7: residual=.261409,max abs=.059856.
Structural obstruction for crystals: if p in P_n and support independent, then for
x in support (Wp)_x=p_x (no other support neighbours)=m=theta^-n, so all support masses
equal theta^-n and 1=sum p=|supp| theta^-n => |supp|=theta^n, non-integer/impossible;
indeed alpha(C7)=3<theta=3.3177, alpha(C7^2)=10<theta^2=11.0069,
alpha(C7^3)=33<theta^3=36.51.  Positive equality products w_crystal⊗r have Wp factorized
and not constant (residual .261 for tested one); equality p in P_n remains open/none found.

## Caveats
All floats; random search not exhaustive; D<0 for arbitrary p means the weighted-slice
inequality is not a theorem for all p (only candidates P_n tested elsewhere).
No finite-only Theta(C7) claim; no all-n proof.

## Files
- `scripts/01_equality_search.py`
- `outputs/01_equality_crystals.json`
