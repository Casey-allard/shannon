# Phase 20 submission — sparse truncated Gram/SOS attempt for Q_{C0*}

**Worker:** c7-s-w2 (task-130, tree-6be26c8968d658d3).

## Status: no SDP/certificate; numeric L positive at C0*=0.40488175; size obstruction

### L values (normalized tangent bound)

`L=1-lnC0-C_full/C0-target` with `C_full=m^-2 sum p_xp_y^2 W_xy^2`,
`target=(ln(1/u1)/m) sum p_xp_y W_xy a(x,y)`, m=theta^-3; `L>=0 => R_full>=0`.

At C0*=0.40488175 on 39 Phase19 P3 candidates:
- **min L=+0.002224738934760606 at H** (C_full=.587847182779, target=.450037047006);
- uniform L=.856718406810; p1^3 L=.607570697100;
- all 39 positive; no negative candidate or separating direction found.
Thus Q_{C0*} looks nonnegative on samples but **remains unproved**.

### SOS/moment attempt counts and obstruction

- P3 affine dim218, 343 p variables, rank125 linear equalities, 343 inequalities p_i>=0.
- L cubic; homogenize by sum p=1 → degree4.  Degree-2 monomials in343 vars:
  **59,340**; dense symmetric Gram entries **1,760,647,470** — impractical.
- Translation F7^3 invariance: monomial orbits degree<=2 =**174**; monomial space is
  1 trivial +173 regular copies ⇒ invariant Gram has **342 PSD blocks size173 + one
  block size174**, total **5,162,667** invariant quadratic variables.  No coordinate
  hyperoctahedral further block reduction implemented; no sparse SDP run.
- Handelman degree-3 LP monomials C(343+3,3)=**6,843,880**; not attempted.
- Positivity constraints essential; multipliers not built.
- **SDP not run**: primal objective=None, dual objective=None, gap=None, no PSD matrices,
  no exact rational coefficients/certificate.  No claim of proof; no infeasibility proven
  either (only size obstruction at attempted degree).

### Files

- `scripts/01_L_and_obstruction.py`
- `outputs/01_L_and_obstruction.json`

All sampled values floating-point; sampling not exhaustive.  No finite-only Theta(C7)
claim; alternate C0/block n6 SOS not attempted.
