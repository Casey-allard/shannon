# c7-v-w5 (Phase 19) — Bellman V=1 REFUTED pointwise; A/B operators; canonical potentials circular; tangent Q no SOS; alpha record

**No complete proof of Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (4 candidates),
`scripts/{common.py,build_submission.py}`, `outputs/prior_art_phase19.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. Bottom line

- **Bellman wildcard had no specified V/ρ; conventions tested. Two different
  three-step operators must be distinguished:**
  - **A** using collisions `C_j`: `T_A V=E[C_{i+1}C_{i+2}C_{i+3}V(π_{i+3})|π]`;
    iterating gives `E_q[∏C_j]=E[Z]` → **R_rep**, not `C_full`.
  - **B** using path probabilities `q_j(Y_j)`: product over n is `K_x(Y)`;
    iterating at root gives `C_full` → **R_full**. Brief using `C_j` while
    targeting `R_full` conflates them; w3 formalizes. They differ at
    p2/p1⊗p2/S62/S65/p*/S20; coincide H/uniform/p1 powers/H×H.
- **`V=1` pointwise contraction REFUTED at positive-probability prefixes.**
  p1 per-x C: x=0,3 C=.68233279 (p=.24171735); x=1,2 C=.36466559
  (p=.10757434); **x=5 C=1 (p=.30141661)**; x=4,6 zero. `ρ³(p1)=
  exp(−3Λln1/s−3c)=.6096728947`. At **p1³ root prefix x=(5,5,5)**, probability
  `p1[5]^3=.02738429342=θ^−3`, every C_i=1 ⇒ `M_A=M_B=1>ρ³` **ratio1.640223**.
  PTC: p1³ count_gt1=7, weight .159147, max1.640223. w4: p1³ ratio1.640224
  count7 prob.1591; p1⁴ (i=1,2) 1.640224; p1⁶ 1.640224; p1⊗p2 1.358701;
  S62 1.403641; S65orig 1.418697; p* 1.322986; p2² 1.327009; S20² 1.302272.
  H u1 all x M=.58784718=ρ³ ratio1; H×H all three-windows .58784718 ratio1;
  uniform .131395, Hdef .918173. **w3 README's "V=1 root works at all n=3
  candidates" is only the averaged E[Z]/ρ³=.5864 at p1³; pointwise root
  prefix includes x, so it is false—flag.** V=1 uniform contraction dead.
- **Canonical potentials are harmonic/eigenvalue1:** `W_A(π)=E[∏_{j>i}C_j|π]`
  satisfies `T_AW_A=W_A`; `W_B(π)=Csuf(π)=E[∏_{j>i}q_j(Y_j)|π]` satisfies
  `T_BW_B=W_B`. Scaling `V=W/ρ^{n−i}` gives exact `TV=ρ³V` for every ρ; roots
  are `E[Z]/ρ^n` or `C_full/ρ^n`. A nonnegative super-solution with
  `TV≤ρ³V`, terminal≥1, root≤1 exists iff the desired bound holds: Bellman
  LP/SOS with arbitrary V is **equivalent to the target, not an independent
  shortcut**. No small explicit strict V/root≤1 found; no uniform contraction
  proof. No cycle in prefix DAG; p1 `x=5` repeated path refutes V=1 only
  (probability decays; E[Z] p1³=.35751384 positive). No R≤0 counterexample.
- **Polynomial tangent Q_C0 valid but fixed C0 fails known n=6; NO SOS.**
  `−ln C≥1−lnC0−C/C0`; `Q_C0=m²(1−lnC0−C_full/C0−target)=m²(1−lnC0)−
  (1/C0)Σp_xp_y²W²−m ln(1/s)Σp_xp_yW a`, m=.02738429342,m²=.000749899526.
  Assigned formula had extra m² on collision/missing m on energy; flagged by
  w4/w1; w2 code uses correct normalized tangent but README formula typo.
  H requires C0∈[.402908845676,.905589637962]; uniform n6 `C_full=.0022876848`
  needs C0 near .00229. At C0=C_H=.5878471828: H×H Q/m²=+.04336698;
  **uniform n6 −.33122173; p_outer −.35716487**. At Cstar=.6542492418
  (midpoint of H interval, NOT maximin): H×H −.00399170; uniform n6
  −.43784812; p_outer −.46115820. w4 five-known intersection
  [.402908845676,.405824366305], maximin C0*=.4048817487, min L
  +.00222473747 (H lower, p_outer upper). w2 P3-only best C0=.588, min tangent
  LB .08125117731; 30 random P3 vertices/mixtures positive; p1³ corrected
  Q/m² at C_H .5095319693 (earlier uniform mix error fixed); Cstar arbitrary
  midpoint, not optimum. **No SOS/moment SDP certificate:** no PSD matrices,
  SDP objective/dual gap/rational cert; degree4 Gram has59,340 monomials
  before affine elimination; `p_x≥0` essential; no global P3 proof; even P3
  doesn't cover nonproduct P6. No counterexample to R_full.
- **Carried:** R_full valid; `R_full` vs R2 not ordered in general (Phase18
  normalized example R_full1.01614>R2.93996 valid; raw unnormalized 4.439
  invalid); R_J valid; four bounds positive tested. α(C7⁴) authority ONLY
  `108≤α≤112` (Lean114); never108 upper; α(Q_H²)=21; m4 exact state; θ(Q),
  θ-tightness,Θ(C7) open; no Pod T phase19; corridor unchanged.
- **Hygiene:** root docs absent at final poll; Pod E/V/S worker outputs
  present; w5 audit PASS; w4 initial script syntax error fixed; A/B operator
  conflation corrected; w3 averaged-vs-pointwise overstatement flagged; no
  pycache from me. **No complete proof; no corridor movement.**

## CORRECTION — C0* covers all known benchmarks including uniform n6

My first wording "no fixed C0 works all known" was too broad. C0=C_H and the
midpoint Cstar=.654 fail uniform6/p_outer, BUT w4 maximin
**C0*=.4048817487** makes all six known benchmarks positive:
H +.00222474, p_outer +.00222481, **uniform n6 +.03989162** (C_full
.0022876848,target1.8586183573), H×H +.15059173, uniform3 +.85671841,
p1³ +.60757070. Known points do NOT refute the fixed-C0 tangent approach.
The obstruction is that no all-P_n proof of Q_{C0*}≥0 / SOS/moment SDP
certificate exists; no global cubic proof, no PSD/dual gap; nonproduct P6 not
covered by P3; simplex positivity essential. No counterexample to R_full
found. No change to final answer: no complete proof, corridor unchanged.
