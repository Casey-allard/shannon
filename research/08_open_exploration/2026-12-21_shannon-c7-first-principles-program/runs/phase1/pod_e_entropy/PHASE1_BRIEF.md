# Pod E — Phase 1 brief: prove or globally falsify TRMI(1/8) and EOH(9/20,1/2)

**Program:** Shannon C7 first-principles program · **Phase:** 1
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-53` (claimed)
**Lead:** `c7-pod-e` · **Roster (unchanged, 6 total):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope (ONLY):** `runs/phase1/pod_e_entropy/` (lead owns root files; each worker
writes only `members/<name>/`). Do not edit phase0 files, protected paths, memory, or git.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
No installs, no network, no pycache.

## Context (read phase0 first, read-only)

- Campaign root: `research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/`.
  Read `PHASE0_SYNTHESIS.md` (whole), and for details
  `runs/phase0/pod_e_entropy/{POD_REPORT,OBJECT,CALIBRATION,BLOCKER,LEDGER}.md` and
  `runs/phase0/pod_e_entropy/members/c7-e-w1/README.md`,
  `members/c7-e-w4/README.md`.
- **Correction already recorded:** the weighted-C5 strict gap is NOT a proved route to
  `Theta(C7)<theta` (Step-19 lines put `Theta_w(P*)` on the lower-bound side). This
  phase is ONLY about the two global-minimizer entropy inequalities TRMI and EOH;
  do not revive weighted-C5 as a Θ route.
- Certified corridor unchanged: `3.2588407547461085 <= Theta(C7) <= vartheta(C7) =
  3.3176672073940954`. No finite-only Θ claim is allowed; conditional bounds must be
  labelled conditional.

## Definitions (fixed; natural logs)

C7 on `Z7`; `W_s = I + s A(C7)`, `W_s^{otimes n}` on `V_n=Z7^n`,
`W_s^{otimes n}(x,y)=s^{a(x,y)}` if every coordinate is equal or C7-adjacent, else 0,
where `a(x,y)=#{i: x_i ~_{C7} y_i}` (adjacent only; equal gives 0).
`u1=1/(2cos(pi/7))=0.5549581320873712`, `vartheta=7/(1+2u1)=3.3176672073940954`.

```
m_n(s)   = min_{p in Delta(V_n)} p^T W_s^{otimes n} p
Argmin_n(s) = set of GLOBAL minimizers
q(x,y)   = p_x p_y W_s^{otimes n}(x,y) / m_n(s)      (marginals = p, reversible)
Delta_n(s;p)  = (H(p) + log m_n(s)) / n
Lambda_n(s;p) = E_q[a] / n = s m_n'(s)/(n m_n(s))    (envelope identity)
I_q(X;Y)      = 2 H(p) - H(q) = H(p) - H(Y|X)
F_s(x)        = h_2(x) + x log(2s),   h_2(x)=-xlogx-(1-x)log(1-x)
```

Proved in phase 0: `Delta_n <= F_s(Lambda_n)` all n,s,p; atom cap
`p_x<=m_n(s)`, support `|supp p|>=1/m_n(s)>=alpha_n`; cap-defect entropy;
crystal equivalence (`Lambda_n=0` iff `p` uniform on a max independent set and
`m_n(s)=1/alpha_n`); `m_n(u1)=vartheta^{-n}`; exact n=1 phase diagram; `m_1(3/5)=31/101`;
`m_2(3/5)=143104/1534511` (exact strict-local KKT, global not certified); n=3 saved
`p*`: support 87, `m*=2218112/77998197`, `Delta=.162790209`, `Lambda=.129620369`,
`I_q=3.361389110`, `C1=.395917720`, `H=4.048399936`; global optimality of `p*` open.
TRMI(1/8) and EOH(9/20,1/2) hold at all computed window points. EOH fails exact
strict-local KKT S62/S65 (ratios 0.340542/0.358362) and delta mixtures; TRMI holds
at S62/S65 (ratios 0.127298/0.137190, tight) and in the phase-0 local KKT scan at
s=3/5 (0 violations among 60), so TRMI is NOT a global-only inequality at those
points; EOH is. (Correction per w2 independent verification.)

## Candidate statements to prove or globally refute

- **TRMI(1/8)** (w1): `Delta_n(s;p) >= (1/8) I_q(X;Y)/n` for all `n>=1`,
  `s in [u1,3/5]`, all `p in Argmin_n(s)`. (Equiv. `8n Delta >= I_q`.)
- **EOH(9/20,1/2)** (w4): `Delta_n(s;p) >= (9/20) Lambda_n(s;p)^{1/2}` for all
  `n>=1`, `s in [14/25,3/5]`, all `p in Argmin_n(s)`.
- Both are hypothetical all-n global-minimizer inequalities; sharp constants and
  intervals are open. Conditional on either, R30-1 / reverse envelope gives a strict
  Theta gap (TRMI: `Theta<=3.3140073572`; EOH: `<=3.3165802608`), conditional only.

## Phase-1 tasks (each worker owns a slice; report positive AND negative steps)

1. **Attempt a genuine all-n proof** using global minimality, symmetry/stationarity,
   entropy identities, induction, conditioning/marginal/chain rules, tensorization,
   or a new inequality. Any finite-n identity must be proved for all n or clearly
   marked as finite lab data. If a step only gives a weaker inequality, record it.
2. **Attempt an exact GLOBAL counterexample at n>=3 or n=4 (not local KKT):** a
   verified global minimizer (or a point certified global at a tested n,s) violating
   TRMI or EOH. Remember n=3 p* global optimality is open; n=2 global status only
   strict local plus S30 bracket. For n=4 use exact/numerical global-candidate search
   with certificates/evidence; label honestly. A local KKT point is NOT a global
   counterexample.
3. **Clarify sharp constants/intervals:** find the true worst ratios among verified
   global candidates, test whether `beta=1/8` or `c=9/20` can be improved/lowered and
   whether the s-interval can be enlarged/shrunk (remember failures at s=1 crystals,
   s>.6 on local candidates, unscaled forms). Give exact rational/interval
   certificates where possible.
4. **Record both positive and negative steps** in your member README/submission and
   outputs; isolate the single missing lemma or the exact global counterexample.

## Deliverables

- Root (lead): `PHASE1_RESULTS.md`, `PHASE1_RESULTS.json`, updated
  `BLOCKER.md`, `LEDGER.md`, `ROSTER.json` (if needed), plus this brief.
- Each member: `members/<name>/README.md`, `submission.json`, `scripts/`, `outputs/`.
- Every numeric claim: exact/certified or explicitly labelled lab/numeric; no
  finite-level statement is a Theta bound. Report status and evidence to lead.
