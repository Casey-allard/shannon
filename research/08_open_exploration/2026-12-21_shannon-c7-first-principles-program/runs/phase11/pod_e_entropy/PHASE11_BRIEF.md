# Pod E — Phase 11 brief (goal round 10): positivity of the Gibbs-coupling entropy bound

**Program:** Shannon C7 first-principles program · **Phase:** 11 (goal round 10)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-100` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase11/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

Target: prove **`Σ_x p_x h(p_x/m_n) ≥ n Lambda_n ln(1/s) + c n`** for all
window global minimizers, for some `c>0`, where **`h(t)=−t ln t−(1−t)ln(1−t)`
binary entropy**, `r_x=p_x/m_n ∈[0,1]`, `Lambda_n=E_q[a]/n`, `m_n=m_n(s)`;
or prove any weak-TRMI/entropy gap (`H≥L_n+c n`, `H≥(17/16)L_n`, collision/PZ
condition); or certify exact global counterexample. Use KKT, support, entropy
inequalities. Deliver PHASE11_RESULTS/blocker/ledger. No unconditional Theta
claim; EOH out of scope.

## Why this target (Phase-10 synthesis, proved)

At a global minimizer, `K_xy=p_yW_xy/m` has row sums 1 on support, diagonal
`K_xx=r_x=p_x/m`. For each row, merging all `y!=x` into one atom gives a binary
distribution `(r_x,1−r_x)`; entropy increases under refinement, so
`H(Y|X)=Σp_x H(K_x)≥Σp_x h(r_x)`. Since
`H(p)−L_n = H(Y|X) − n Lambda_n ln(1/s)` (with `L_n=−ln m_n`,
`I_q=L_n−nLambda_n ln(1/s)`), the target inequality implies
**`H(p)−L_n ≥ c n`** for some `c>0`. Any positive linear gap gives
`TRMI(beta=c/ln theta)>0` and conditional `Theta<theta` via Phase-7
integration; `beta=1/16` needs `c>=ln theta/16=.07495386797`.
`n Lambda_n ln(1/s)=n*(E_q[a]/n)*ln(1/s)=E_q[a] ln(1/s)=L_n−I_q`.

**Ambiguity to check:** `h` must be binary entropy. At the u1 hyperplane
(r=.74525068 for all49 support states): `Σp h_bin(r)=.56749291`,
`Σp h_1(r)=−tln t=.21912951`, `nΛ ln(1/s)=.45003705`, `nΔ=.29403464`.
With binary h the target margin `.11745586` (so `c<=.03915195` at n=3);
with `h_1=−tln t` it fails at this point. Report both; main target is binary h.

## Established reductions/status (read PHASE10_SYNTHESIS and phase reports)

- `u1=1/(2cos(pi/7))=.5549581320873712`, `theta=7/(1+2u1)=3.3176672073940954`.
- Known tightest entropy gap c=(H−L)/n=.0980115451 at u1 hyperplane n3 (and
  H×H n6); all 28 window candidates c>0; outside n2 crystals min c=.069888612
  at s=.95, s=1 c=0.
- PZ second-moment: `a=#{adjacent coords}`, `mu=E_q[a]=nΛ`, `E2=E_q[a²]`;
  `q_x=Pr[a=0]<=1−mu²/E2`; PZ bound passes 16/16 tested, trivial `1−Λ` only
  11/16. Sufficient unproved `E2<=(nΛ)²/(1−m_n^{1/16})`. H/Hdef realize
  a∈{0,n}, D=nE−E2=0, so pure moment bounds can't prove PZ.
- Structure: `H` (u1 hyperplane) support49, H=H2=ln49, L=3lnθ=3.59778566,
  gap17 +.06917303, norm²=1/49<=m^{17/16}=.02186983, qx=.74525068<=
  m^{1/16}=.79862674. Hdef at s=.6: exact KKT strict SOSC non-global, m=179/6125,
  H=H2=ln49=a∈{0,n}, passes PZ/Hgap/TRMI(1/16) but fails TRMI(1/8) .116944948.
  S62, S65, p* distributions available in prior scripts/outputs (phase 9/10
  w1/w3/w4/w5; e.g. a-distributions: S62 {0: .701091,1:.163008,2:.066001,
  3:.069900}, p* {0:.705607,1:.210024,2:.074272,3:.010098}).
- Phase-10 corrections: envelope second-derivative E2 formula invalid;
  log m_n numerically concave in log s; LSI/SDPI unavailable spectral gap0;
  nonlinear p1,p2 not covered by linear polynomial method; s>u1 needs global
  minimality beyond KKT/SOSC. Capacities: naive degree-2 SOS defect −||v||²<0
  on ker A; support/cap counting insufficient; box kernel only lower norm.

## Phase-11 tasks / ideas

1. **Test target on all known candidates (first):** compute
   `M(p)=Σp_x h_bin(p_x/m_n)−nΛ_n ln(1/s)` and `c_p=M/n` for H/H×H, Hdef,
   S62,S65,p*,p1,p2,p1⊗p2,n2 S20,n1 branchA,uniform, refined s=.56-.60, n4
   products. Find minimum margin/c_p; if any known global candidate has M<=0
   that refutes target for all c>0 (report exact). Determine admissible c>0.
2. **Prove target via KKT/support/entropy:** exploit reparameterization
   `p_x=m r_x`, `r_x∈(0,1]`, `Σ p_x=1` ⇒ `Σ r_x=1/m`; relation to q_x,
   `E_q[a]`, row entropy. Try:
   - lower bounds `h(t)>=` polynomial/quadratic/`2t(1−t)`/`t*...` plus
     moment/collision bounds; or tangent/concavity at known r ranges;
   - row-K_x entropy/refinement, off-diagonal mass, KKT coverage `(Wp)_z>=m`,
     support/lower bounds on `|supp|`, max-atom/defect;
   - derive a uniform positive `M(p)` or `H(Y|X)−nΛln(1/s)` from a weaker
     quantity (e.g. `q_x`, `E2`, `a`-distribution, Rényi entropies, KL).
3. **u1 face:** compute target on face vertices p1,p2,H (and products); try
   prove `Σp h_bin(p_x/m)≥nΛ ln(1/s)+c n` using vertex/character structure or
   find a face point violating; note at u1 `L_n=n lnθ`, `m=θ^{-n}`.
4. **Counterexample search:** global minimizers n=2/3/4, s∈[u1,.6]; structured/
   nonuniform supports, near u1 and .6; exact rational if candidate violates
   target or any weak floor; verify global minimality.
5. Record all proof fragments/obstructions and exact margins. Deliver root
   `PHASE11_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
   `POD_REPORT.md/json`; each member README, submission.json, scripts/, outputs/.
