# Pod E — Phase 17 brief (goal round 16): inductive/coordinate-chain proof of R_phi/R2 positivity

**Program:** Shannon C7 first-principles program · **Phase:** 17 (goal round 16)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-120` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase17/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

Attempt a **valid inductive/coordinate-chain proof** of uniform
`R_phi=Σ_i Eφ(C_i)−nΛln(1/s)>=c n` or `R2=Σ_i E[−ln C_i]−nΛln(1/s)>=c n`,
exploiting `q_i`, KKT/global minimality, tensor additivity and confirmed positive
margins. **Avoid invalid support-`E L(a)`** (Phase-15 retracted; support size
gives an upper bound `H(Y|X,a)<=E L(a)`). Also test/search a new valid
intermediate bound. Deliver PHASE17_RESULTS/blocker/ledger; no unconditional
Theta claim; EOH out of scope.

## Established valid inequalities (Phase 14–16)

- `q_i(·)=Pr_q(Y_i=·|X=x,Y_<i=y_<i}` (7-symbol rows support≤3);
  `H(Y|X)=Σ_i E H(q_i)`, `H−L=Σ_i E H(q_i)−target`, `target=nΛln(1/s)=E[a]ln1/s`.
- `C_i=Σ q_i²`; `φ(C)=min Shannon entropy 7-symbol fixed collision`
  (`φ>=−lnC>=1−C`). `R_phi=Σ_i Eφ(C_i)−target` **valid** lower bound on H−L;
  `R2=Σ_i E[−ln C_i]−target` **valid**; `R_rep=−ln E_q[∏C_i]−target<=R2`
  (**actual E Z**, not the false closed form `m^{-2}Σp_xp_y²W²`); hierarchy
  `R_rep<=R2<=R_phi<=H−L` (all verified).
- **New valid intermediate bound (lead):** by Jensen on each level,
  `E[−ln C_i]>=-ln E C_i`, so
  **`R_J:=R2bar=Σ_i −ln(E C_i)−target <= R2`** is a valid lower bound; it
  uses only the mean conditional collisions `E C_i`. It is not comparable to
  `R_rep` in general: p2 `R_J=.234697<R_rep=.253558`; p* `R_J=.252734>R_rep=
  .228225`; both ≤R2. R_J=p1 powers `.205n`, H `.081251`, uniform `.703599n`.
- Tensor: `q_{p⊗r}=q_p⊗q_r`, sequential C_i sequence concatenates, `Rphi,R2,
  R_rep` additive (EZ multiplicative); `φ` not additive. `H^{⊗m}` gives
  `Rphi=m*.15249066`, `R2=R_rep=m*.08125121`, R_J same. Positive margins at
  all known points; no counterexample to Rphi/R2/R_rep/R_J so far.

## Pilot R_J = Σ−ln(E C_i)−target (all positive; to verify/search)

p1 n1 `.205000` (E C=[.709737]); p2 n2 `.234697` (E C=[.739722,.850667]);
p1² `.410000`; p1³ `.615000`; p1⊗p2 `.439696`; H u1 **`.081251`**
(E C=[.587847,1,1]; min); H s=.6 `.166621`; uniform n1/2/3 `.703599/
1.407199/2.110798`; S62 s=.6 `.210745` (E C=[.770136,.874110,.929762]);
S65 `.232442`; p* `.252734`; n2 S20 s=.6 `.193389`
(E C=[.803039,.880569]). R_J not yet tested on all candidates; could be
negative somewhere even though R2 positive (then only R_J dies). Compute and
search.

## Known structure / proof hooks

- `q_i` support≤3 (`y_i∈{x_i,x_i±1}`), `C_i∈[1/3,1]`; at H u1 C=[.587847,1,1]
  (levels i=2,3 deterministic; all target paid at i=1); uniform C=.362994 all
  levels; p* C=[.831871,.859100,.890986] etc. No pointwise per-coordinate
  lower bound possible (H i=2,3 have H=0 but energy share positive; Phase-14).
- KKT/global minimality: `W^{⊗n}p>=m_n 1` (equality on support),
  `m_n=p^TWp`; `q(x,y)=p_xp_yW_xy/m`; q marginals p; q_x=||p||²/m.
- Need a **global/cross-coordinate** argument: e.g. induction on n via slicing
  p, comparison of conditional rows, KKT inequalities, or a potential
  `Φ_i` per coordinate whose sum lower bounds entropy minus energy and whose
  expected drift along the chain is positive. No such potential/induction is
  known yet.
- If uniform `R_J>=c n` (or R2/Rphi/R_rep) proved: `R2>=c n` ⇒ `H−L>=c n` ⇒
  `TRMI(c/lnθ)>0` ⇒ conditional `Θ<θ` via Phase-7. Any c>0 suffices
  conditionally; all conditional/unproved.

## Phase-17 tasks

1. **w1:** compute `R_J=Σ−ln E C_i−target` at all known candidates
   (p1,p2,p1²,p1³,p1⊗p2,p2²,H u1/s=.6,uniform n1-3,S62,S65,p*,S20,BranchA,
   products); verify pilot values, find min R_J, any negative; compare
   R_J/R_rep/R2/Rphi; check `R_J<=R2`. Also tabulate per-coordinate mean
   collision/entropy-margin.
2. **w2:** search for `R_J<=0` or `R_rep/R2/Rphi<=0` on LP/face/random
   candidates; report min R_J; if only R_J negative record falsification of
   this intermediate bound, not R2.
3. **w3:** analytic inductive/coordinate-chain proof attempt: try prove
   `R_J>=c n`, `R2>=c n`, or `Rphi>=c n` using q_i/KKT/tensor additivity/
   slicing induction/potentials; derive exact missing inequality/obstruction;
   no invalid support-EL. Also analyze how to allocate target across
   coordinates when some rows deterministic (H).
4. **w4:** numerical exploration of margins and proof structures: per-coordinate
   contributions to R_J/R2/Rphi vs energy share; test candidate potential/
   martingale inequalities along the chain; KKT residual/inequality tests;
   search for structural counterexample or negative coordinate drift.
5. **w5:** PTC audit: verify Jensen per-level `R_J<=R2`, actual `E C_i` values,
   pilot R_J, hierarchy and tensor additivity; audit w1-w4 proof/counterexample
   claims; deterministic PASS/FAIL harness.

## Deliverables

Root: `PHASE17_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief. Each member: README.md, submission.json,
scripts/, outputs/. No unconditional Theta claim; EOH out of scope; corridor
unchanged `3.2588407547461085 <= Theta <= vartheta=3.3176672073940954`.
