# Phase 19 submission — SOS/moment attempt for tangent Q_{C0} on P3

**Worker:** c7-s-w2 (task-127, tree-6be26c8968d658d3).

## Result: numeric tangent positivity only; no SOS certificate

Q_{C0} is the cubic tangent lower bound:

`Q_{C0}=m^2(1-ln C0) - (m^2/C0) sum p_x p_y^2 W_xy^2 - ln(1/s) sum p_x p_y W_xy a(x,y)`,
with `m=theta^-3` constant on P3, and `R_full>=Q_{C0}/m^2`.

Numerically (HiGHS LP vertices, exact arithmetic formulas):
- H: C_full=.587847182779, target=.450037047006, R_full=.081251211089.
- uniform: C_full=.047829751776, target=.929309178658, R_full=2.110798232355.
- p1^3: C_full=.357513840491, target=.413581492738, R_full=.614999710200.
- 30 random P3 vertices: C_full .298205-.356962, target .571807-.654302,
  R_full .451372-.575664.
- Mixtures H/uniform and H/p1^3 at t=.1,.5,.9 positive.
- C0 scan [.05,1]: best minimax at **C0=0.588**, min tangent LB **0.08125117731**
  (attained at H).  At C0=.588 all sampled points have tangent LB>=.0812511773>0.
No negative Q value found; Q_{C0} plausibly >=0 on P3 but unproved.

## SOS/moment attempt status

Not run / size obstruction: Q is cubic; direct SOS needs even degree (homogenizing by
sum p=1 gives quartic).  Degree-2 Gram in 343 p variables has 59,340 monomials before
affine elimination; dense SDP is impractical.  Translation F7^3 and coordinate
hyperoctahedral symmetry (order48) give only partial reduction; no character/orbit block
SDP was constructed.  Inequalities p_x>=0 (343) are essential; would need
Positivstellensatz/Handelman multipliers, not attempted here.  Hence no SDP primal/dual
objective, gap, or explicit PSD/rational certificate is claimed.  n=6 block SOS not
attempted (R_full additive on products; HxH=2*.081251211089=.162502422177, C_full
multiplicative, so a P3 certificate would be the prerequisite).

## Caveats

All values floating-point numerical; no exact rational verification; no counterexample;
no finite-only Theta(C7) claim and no all-n bound proved.

## Files

- `scripts/01_tangent_q.py`
- `outputs/01_tangent_q.json`
