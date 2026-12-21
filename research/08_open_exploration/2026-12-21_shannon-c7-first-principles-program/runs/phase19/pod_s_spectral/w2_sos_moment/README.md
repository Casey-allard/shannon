# Phase 19 / Pod S / c7-s-w2 — SOS/moment attempt for Q_{C0} on P3

**Write scope:** this directory only (`runs/phase19/pod_s_spectral/w2_sos_moment/`).
No git/installs/pycache/other-pod writes.

## Outcome

`Q_{C0}` tangent lower bound was evaluated on P3 candidates and shown numerically
positive everywhere sampled; **no SOS/moment SDP certificate was obtained**, and no
negative candidate/counterexample was found.  Status: partial — numeric tangent check
only; no explicit PSD matrices, no SDP objective/gap, no proof.

## Polynomial and derivation

For p in P3=ker R3∩Delta at u1, m=p^T W p=theta^-3 is constant (W p=m1).
With `C_full=m^-2 sum_{x,y} p_x p_y^2 W_xy^2`, `target=m^-1 sum_{x,y}p_xp_yW_xy a(x,y) ln(1/s)`,
and tangent `-ln C >= 1-ln C0 - C/C0` for C0>0:

```
Q_{C0}(p)=m^2(1-ln C0) - (m^2/C0) sum p_x p_y^2 W_xy^2
          - ln(1/s) sum p_x p_y W_xy a(x,y)        (cubic in p)
R_full >= Q_{C0}(p)/m^2 ;  Q_{C0}>=0 on P3 => R_full>=0.
```

## Numerical Q values / minimax C0

`scripts/01_tangent_q.py` evaluates `C_full`, `target`, `R_full` and tangent bound
`1-ln C0 - C_full/C0 - target` on P3 candidates (H, uniform, p1^3, 30 random LP vertices,
mixtures) and scans C0 in [.05,1].

- Best minimax C0 on grid: **C0=0.588**, min tangent lower bound **0.08125117731**
  attained at H; all sampled candidates have tangent LB >= this.
- H: `C_full=.587847182779`, `target=.450037047006`, `R_full=.081251211089`,
  tangent LB at C0=.588: `.08125117731`.
- uniform: `C_full=.047829751776`, `target=.929309178658`, `R_full=2.110798232355`.
- p1^3: `C_full=.357513840491`, `target=.413581492738`, `R_full=.614999710200`.
- 30 random P3 vertices: C_full range [.2982049,.3569618], target [.57180696,.65430158],
  R_full [.45137224,.57566362]; all positive tangent margins.
- Mixtures H with uniform/p1^3 at t=.1,.5,.9 also positive (in output).
So Q_{C0=.588} appears nonnegative on the sampled part of P3; no violation found.

## SOS/moment status (negative/size obstruction, not run)

- P3 affine dimension 218 (343 p variables, 124 real Fourier constraints + sum);
  Q_{C0} is degree 3 nonhomogeneous.  A plain SOS needs even degree: natural
  multiplication by sum p (which equals 1 on P3) gives degree 4; degree-2 Gram in 343
  variables has **59,340 monomials** (1+343+58,996) before affine elimination, so dense
  SOS SDP is far beyond practical size.  Translation symmetry F7^3 (order343) and
  coordinate hyperoctahedral group (8*6=48) reduce orbits only partially; no
  character/orbit block SDP was built in this block.
- Nonnegativity p_x>=0 is essential: on the affine hull P3_aff (Wp=m1) the cubic is not
  obviously nonnegative; a Positivstellensatz/Handelman certificate needs multipliers for
  343 inequalities p_x>=0 (or the simplex structure), adding degrees/variables.  We did
  **not** obtain an SOS/SDP optimum, dual gap, or rational PSD certificate; no claim of
  proof is made.
- Alternate C0: grid minimax picks .588; H saturated.  n=6 block/tensor-product SOS was
  not attempted; note R_full is additive on products (HxH 2*.081251211089=.162502422177)
  and C_full multiplicative, so a product SOS would need a P3 certificate first.

## Files

- `scripts/01_tangent_q.py` — C_full/target/R_full/tangent bound evaluation and C0 scan.
- `outputs/01_tangent_q.json`.

All numerical; no finite-only Theta(C7) claim, no all-n proof, no rational PSD matrix.
