# Pod E — Phase 10 brief (goal round 9): grand proof sprint on entropy-gap / weak TRMI / PZ second moment

**Program:** Shannon C7 first-principles program · **Phase:** 10 (goal round 9)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-96` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase10/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

Grand proof sprint on the one live strict-upper route: prove **ANY uniform
positive beta TRMI**, or the weaker entropy-gap `H(p)>=L_n+c n` for some `c>0`,
or the Paley–Zygmund second-moment condition; or certify a global counterexample.
**Try genuinely new analytic mechanisms** — log-Sobolev/SDPI/entropy decay,
derivative/moment bounds from coefficient positivity of `m_n(s)`, Fourier
positivity/correlation inequalities, vertex/character/SOS beyond quadratic linear
relaxations. Deliver PHASE10_RESULTS/blocker/ledger. No unconditional Theta
claim; EOH out of scope.

## Established reductions and status (read PHASE9_SYNTHESIS + phase reports)

- `u1=1/(2cos(pi/7))=.5549581320873712`, `theta=7/(1+2u1)=3.3176672073940954`,
  `L_n=-ln m_n(s)`, `n Delta_n=H(p)-L_n`, `Lambda_n=E_q[a]/n`,
  `I_q=L_n-n Lambda_n ln(1/s)<=L_n`, `H>=H2=L_n+ln(1/q_x)`, `q_x=||p||²/m_n`.
- `H>=(17/16)L_n` ⇒ `nDelta>=L_n/16>=I_q/16` ⇒ TRMI(1/16) ⇒ conditional
  `Theta<=3.3141480544` (Phase-7 rigorous integration); any `H>=L_n+c n`
  (`c>0`) ⇒ `TRMI(beta=c/ln theta)>0` ⇒ conditional `Theta<theta`.
  `c(β)=β ln theta` thresholds: 1/16 `.074953867`; 1/32 `.037476934`; .05
  `.059963094`; .005 `.005996309`; .09 `.107933569`; β0 `delta0=.098011545`;
  1/8 `.149907735`; sufficient not necessary.
- **PZ second-moment condition (new phase 9):** `a=#{i:x_i~y_i}`, `mu=E_q[a]
  =n Lambda_n`, `E2=E_q[a²]`; `q_x=Pr[a=0]<=1−mu²/E2=Var/(Var+mu²)`; two-moment
  LP tighter `B_LP`. Trivial `E2<=nE` recovers mean-only `q_x<=1−Lambda`.
  PZ/two-moment bound passes 16/16 tested window points; trivial only 11/16.
  **Sufficient lemma (unproved):** `E_q[a²] <= (n Lambda_n)²/(1−m_n^{1/16})`
  (PZ; or LP `E2_max`) for all window global minimizers ⇒ `q_x<=m_n^{1/16}`
  ⇒ H2≥17/16L_n ⇒ H≥17/16L_n ⇒ TRMI(1/16). Equiv deficit `D=nE−E2=E[a(n−a)]`
  lower bounds; hyperplane/Hdef have `a∈{0,n}`, D=0 yet pass; no universal
  D>0. E2max (actual, trivial nE): S62 1.32976 (1.05611,1.51413); S65 1.43450
  (1.09819,1.57679); p* .76761 (.59799,1.16658); p2⊗p2 1.45836
  (.99184,2.39847). PZ alone does not prove strong `H>=(2/3)n ln7` floor.
- **Candidate data:** all 28 known window candidates `c_i=(H−L)/n>0`; min
  `c=.0980115451` at u1 hyperplane n3 and H×H n6. Tightest floor margins:
  u1 hyperplane `H=H2=ln49=3.89182030`, `L=3.59778566`, gap17 `+.06917303`,
  H−2/3nln7=0; `||p||²=1/49=.02040816<=m^{17/16}=.02186983` (margin
  `.00146167`); `q_x=.74525068<=m^{1/16}=.79862674` (margin `.05337606`);
  ratio `.0934110919`. S62 gap17 `.197186`; S65 `.228209`; p* `.265869`;
  Hdef (non-global KKT at s=.6) gap17 `.138275`, H=H2=ln49 equality but fails
  TRMI(1/8) ratio `.116944948`. Outside n2 crystal s=.7 FAILS (H=2.481728,
  gap17 `−.004812`, qx `.912832>m^{1/16}=.863927`); s=.8, s=1 fail.
- **u1 face:** `P_n=ker R_n cap Delta` ⇔ Fourier vanishes on `B^n\{0}`,
  `B={0,±1,±2}`, `|B|=5`; affine dim `7^n−5^n` (2,24,218), kernel dim
  `7^n−5^n+1` (3,25,219). All p∈P_n are global minimizers at u1 with
  `m=theta^{-n}`. Vertex criterion: `E_S` rows chars `B^n`, `V_S` rows
  `B^n\{0}`; p vertex iff `rank(E_S)=T` ⇔ `rank(V_S)=T−1` unique positive
  nullvector; `T<=5^n`. Known: p1 T5, p2 nonlinear T21 (H2.846534, norm²
  .063173), p1⊗p1 T25, p1³ T125, p1⊗p2 T105, hyperplane T49; uniform not
  vertices. Box kernel `K_B` PSD max eig5^n gives only lower norm bound
  `||p||²>=5^{-n}`. Exact n=1 collision bound proved (phase9/S):
  `||p||²<=(1+2u1²)/7=.2308510081<7^{-2/3}`.
- **Corrections/obstructions:** support `T>=7^{2n/3}` does NOT imply
  `H>=log T` (H<=lnT; p1/p2 strict nonuniform); even T=49 with cap
  `p_x<=m=theta^{-3}` allows `H_min≈3.607123<(2/3)*3ln7=3.891820`; support/cap
  counting insufficient. Naive degree-2 PSD/SOS impossible on ker A: defect form
  −||v||²<0. Linear polynomial method not applicable to nonlinear p1,p2. Naive
  spectral/LSI? K reducible, spectral gap0 (phase2/3) — need a new route.
  Copositivity Q(t)>=0 gives only KKT coverage + global min condition; no new
  upper bound. Cap+collision N2_cap only .3–1.3% above m^{17/16}; unproved.
  s>u1 needs global minimality beyond KKT/SOSC (p_H non-global saturates
  H/H2 floors). Global certification unchanged: K1 n=2 exact rational lower
  `.092765173` gap `.000491897` (.52746%); p*, n2 s<1, n4 global OPEN.

## Phase-10 tasks / new mechanisms to try

1. **Log-Sobolev / SDPI / entropy-decay:** use Gibbs kernel K or q channel,
   entropy production along Markov semigroup, modified LSI given spectral gap0,
   hypercontractivity; prove any positive linear entropy gap or PZ bound.
2. **Derivative/moment bounds via `m_n(s)` coefficient positivity:** write
   `m_n(s)=∑ c_a s^a`, `c_a>=0`; `E_q[a]=s m'/m`, `E_q[a²]=s m'/m+s²m''/m`.
   Use convexity/log-convexity/pointwise bounds `theta^{-n}<=m_n(s)<=m1(s)^n`,
   interpolation, derivative estimates, or polynomial/coefficient structure to
   bound E2/D/PZ; test whether log m_n is convex in log s (or related).
3. **Fourier positivity/correlation:** zero-moment constraints on box characters
   at u1 face, character sums/Vandermonde/designs, positive-definite functions,
   association inequalities other than MTP2; entropy/collision via Fourier
   energy; nonlinear vertex structure.
4. **Certified-global counterexample search:** n=2/3/4, s near u1 and .6,
   structured/nonuniform supports, exact rational if candidate persists; global
   minimality check against known energies.
5. Any proof fragment, conditional implication, or sharp obstruction; record
   everything. Deliver root `PHASE10_RESULTS.md/json`, `BLOCKER.md`,
   `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`; each member README,
   submission.json, scripts/, outputs/.
