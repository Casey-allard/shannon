# Pod E — Phase 6 brief (goal round 5): boundary KKT TRMI and s=u1 face

**Program:** Shannon C7 first-principles program · **Phase:** 6 (goal round 5)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-78` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase6/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

Stationary class `W_s^{otimes n}p=m1` is solved (Phase 5: unique uniform for
`s∈(u1,1]`; at `s=u1` stationary = `ker R_n cap Delta = Argmin_n(u1)` global
face). Full-support KKT = stationary. **Focus boundary KKT points for `s>u1` and
the `s=u1` face:** try an analytic proof via support stationarity / spectral
identities / entropy / off-support coverage, or find an exact rational KKT
counterexample at n=2/3/4. Deliver PHASE6_RESULTS/blocker/ledger; no new global
cert needed unless feasible. EOH out of scope; no finite-only Theta claim.

## Definitions and established facts (read phase-5 reports)

C7 on Z7; `W_s=I+sA(C7)`, `W_s^{otimes n}(x,y)=s^{a(x,y)}` if every coordinate
equal or C7-adjacent else 0; `a(x,y)=#{i:x_i~y_i}` (adjacent only). Natural logs.
`u1=1/(2cos(pi/7))=0.5549581320873712`, `vartheta=7/(1+2u1)=3.3176672073940954`.
`m_n(s)=min_{p in Delta}p^TW_s^{otimes n}p`, `q(x,y)=p_xp_yW_xy/m_n`,
`K_xy=p_yW_xy/m_n`, `nDelta_n=H(p)+log m_n=E_p[-log K_xx]`,
`Lambda_n=E_q[a]/n`, `I_q=2H(p)-H(q)=H(p)-H(Y|X)=nLambda_n log s - log m_n`.

**TRMI(1/8):** `Delta_n(s;p)>=(1/8) I_q(X;Y)/n` ⇔ `8nDelta_n>=I_q` ⇔
`8H(p)+9log m_n-E_q[a]log s>=0` ⇔ `7H(p)+H(Y|X)+8log m_n>=0`.
**RENYI(3/2):** `8nDelta>=D_{3/2}`; **RENYI-LP:** `8nDelta>=B_LP=L_n+2log F_n`
(`F_n=q_x+eta[(1-theta)sqrt(s)+theta s^{n/2}]`, `theta=(nLambda/eta-1)/(n-1)`),
both imply TRMI, both unproved global (phases 2-4).

Phase-5 results: stationary class solved/proved all n (uniform `s>u1`;
`p∈ker R_n∩Delta=Argmin_n(u1)` at u1, affine face dim `7^n-5^n`=2,24,218,
kernel dim `7^n-5^n+1`=3,25,219). On u1 face `W=theta^{-1}J+R` (`R>=0,R1=0`),
`R_n=W^{otimes n}-theta^{-n}J^{otimes n}>=0`; TRMI follows from
`Delta_n>=(1/8)log theta=.1499077359` (equiv `H(p)>=(9/8)nlog theta=1.34917n`)
or `q_x<=theta^{-n/8}`; known/sampled face points pass with min Delta~.224.
Boundary KKT: `p>=0`, support `S`, `W_SS p_S=m1_S`, `(Wp)_z>=m` for z∉S.
No exact rational KKT falsifier found n=1 (all 127 supports ×11 rational s,
min TRMI .29152725 at s=3/5 saddle), n=2 (40/40/40/39/39 exact rational KKT,
min .16360081 at s=.6 S20), n=3 (7/11/12 exact rational KKT, min .15331925;
p* .14528833; S62 tightest anywhere .1272978422, margin +.00229784; S65
.13718986; S62/S65 KKT only at s=.6, off-slack negative for s<.6). Random
supports mostly infeasible KKT. Any KKT-universal TRMI constant `<=.1272978422`.
Global certification unchanged: K1 n=2 exact rational lower `.092765173` gap
`.000491897` (.52746%); K1 n=3/KKT-MILP incomplete; p*, n2 s<1, n4 global OPEN.
Outside-window certified-global n=2 crystals s=.70-.95 fail TRMI (.0607-.0616).

## Useful structural observations for Phase 6

- For a boundary KKT point with support `S`, `q` (and K) are supported on `S×S`
  and `p_S>0` solves `W_SS p_S=m1_S`; off-support inequalities are
  `(W_{S^c,S}p_S)_z>=m`. TRMI depends only on `(S,p_S,m)`.
- Positive stationary points of *arbitrary* submatrices `W_SS` need NOT satisfy
  KKT/TRMI: e.g. an independent pair `S={0,2}` at n=1 has `W_SS=I_2`,
  `p=(1/2,1/2)`, `m=1/2`, `Delta=0`, `I_q=log2>0` (TRMI fails) but off-support
  coverage fails (`(Wp)_3=s/2<1/2` at s=.6). Thus off-support inequalities are
  essential; quantify how they force entropy/coverage.
- At `s=u1`, the face `ker R_n=span(1^{otimes n}) + {tensors with at least one
  zero-mode factor}` (Fourier frequencies `{0,±3}` in zero modes); any
  `p in ker R_n cap Delta` is a GLOBAL minimizer at u1, so any TRMI violation
  there is an exact global counterexample inside the window. Search/optimize on
  face and/or prove entropy floor.

## Phase-6 tasks

1. **Analytic proof for boundary KKT:** support stationarity `W_SS p=m1`,
   spectral identities (`Tr K`, `Tr M^2`, Schur-Horn), Fourier/support structure,
   off-support coverage inequalities, entropy/`I_q` bounds. Try to prove
   TRMI(1/8) (or RENYI(3/2)/RENYI-LP) for all boundary KKT points in window, or
   isolate the exact missing lemma.
2. **Exact rational KKT counterexample at n=2/3/4:** systematic support search
   (structured supports, symmetry orbits, small supports/complement, support
   stationarity plus off-slack checks), local/global search for KKT points with
   low TRMI ratio, exact rational refinement/certificate if a violation is found.
   Also search/optimize the s=u1 face (all points are global minimizers) for
   TRMI<1/8.
3. **s=u1 face:** prove entropy/collision floor
   `Delta_n>=(1/8)log theta=.1499077359` or `q_x<=theta^{-n/8}` all n (all
   `p in ker R_n cap Delta`), or find a face point violating TRMI; compute face
   vertices/extrema for n=2,3, exact rational checks.
4. Sharp constants/boundaries and any new sufficient inequality; record
   positive and negative steps; every numeric exact/certified or labelled.
   No finite-only Theta claim; EOH out of scope.

## Deliverables

Root (lead): `PHASE6_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief.
Each member: `members/<name>/README.md`, `submission.json`, `scripts/`, `outputs/`.
