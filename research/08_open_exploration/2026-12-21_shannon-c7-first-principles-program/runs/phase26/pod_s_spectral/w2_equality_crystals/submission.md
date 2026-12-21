# Phase 26 submission — equality crystals for R_J slicing

**Worker:** c7-s-w2 (task-147, tree-6be26c8968d658d3).

## Equality families found

1. **Crystal/independent-support family:** any distribution supported on an independent
   set S of C7^{boxtimes n} has q diagonal, E_q[a]=0, target=0, deterministic rows
   C_i=EC_i=1, hence **R_J=R2=R_phi=0**; every slice is independent-supported with
   R_J=0; D=R_J(p)-sum wR_J(p_a)=0 (0=0). Verified for S_n=S1^n, S1={0,2,4}, sizes
   3,9,27, uniform and 3 random Dirichlet weights each: R_J values -0/4e-16/2e-15,
   EC=1, E_adj=target0, slices all crystals, D~1e-15.  (E_q[a]=0 iff support
   independent.)
2. **Positive-R_J equality family:** p=w⊗r with w supported on an independent set of the
   first coordinate (crystal first factor) and r arbitrary on Z7^{n-1}. First-coordinate
   rows deterministic, slices all r, so R_J(p)=R_J(r)=sum w R_J(slices), D=0 exactly.
   Tested w=[.2,.3,.5] on {0,2,4}: n2 w⊗uniform7 R_J=.703599410785, D=4.44e-16;
   n3 w⊗uniform49 R_J=1.407198821570, D=2.0e-15. Thus positive R_J equality occurs.

## Non-equality / negative surplus warnings

- Union of disjoint crystals not independent: n1 uniform on S1∪{1,3,5}: R_J=.579054565,
  R2=.597435362, target=.282948864, EC=.422315 (not equality). Uniform full n2:
  R_J=1.407198822, weighted slices=.703599411, D=.703599411>0.
- First marginal independent with **different slices** (n2 weights .2,.3,.5 on
  {0,2,4}; slices uniform7, crystal, delta): R_J=.123491513231,
  weighted slices=.140719882157, **D=-.017228368926<0**. So first marginal independence
  is not sufficient for equality, and the weighted-slice inequality FAILS for arbitrary
  distributions.
- Random search 310 distributions (n1/n2/n3 Dirichlet + random supports):
  18 have |D|<1e-9, all in predicted families; 0 outside; min positive D=.000637859;
  **min D all=-.058529386** (negative surplus exists). No new equality beyond family2.

## P_n membership: no equality candidate lies in P_n

- crystals n1/n2/n3: ||Wp-m1||2=.198917/.227800/.225962, maxabs residual
  .116431/.056632/.023257; Wp of n1 crystal varies (.3333,.3700,.1850), not constant.
- product crystal×uniform7: residual .261409, maxabs .059856.
- Structural: crystal in P_n would force p_x=theta^-n for all x in support and
  |supp|=theta^n, impossible (alpha(C7)=3<3.3177, alpha(C7^2)=10<11.0069,
  alpha(C7^3)=33<36.51). Positive equality products factorize Wp and are not constant.

## Caveats
Floating point; random search nonexhaustive; equality in P_n not exhaustively excluded
for non-product positive equality, but none found.  Weighted-slice inequality not
universal for arbitrary p (D negative found).  No finite-only Theta(C7) claim; no all-n proof.

## Files
- `scripts/01_equality_search.py`
- `outputs/01_equality_crystals.json`
