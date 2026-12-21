# Pod E — Phase 2 brief: all-`n` TRMI(1/8) proof or certified-GLOBAL counterexample

**Program:** Shannon C7 first-principles program · **Phase:** 2
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-60` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6 total):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope (ONLY):** `runs/phase2/pod_e_entropy/` (lead owns root; workers only
`members/<name>/`). Phase-0/1 files are read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission (Phase 2 — focus exclusively on TRMI(1/8))

Either prove the all-`n` global-minimizer inequality **TRMI(1/8)** (or isolate the
exact missing lemma after a genuine derivation attempt from spectral / log-Sobolev /
HGR / correlation inequalities), or find a **certified-GLOBAL minimizer
counterexample at n=3 or n=4** via branch-and-bound / copositivity.

**EOH(9/20,1/2) is locally refuted (fails exact strict-local KKT S62/S65); do not
revive it without a genuinely new global condition.**

## Definitions and established facts (from phase 0/1; read-only)

C7 on Z7; `W_s = I+sA(C7)`, `W_s^{otimes n}(x,y)=s^{a(x,y)}` if every coordinate
equal or C7-adjacent else 0; `a(x,y)=#{i:x_i~y_i}` (adjacent only). Natural logs.
`u1=1/(2cos(pi/7))=0.5549581320873712`, `vartheta=7/(1+2u1)=3.3176672073940954`.

```
m_n(s)=min_{p in Delta(V_n)} p^T W_s^{otimes n} p;  Argmin_n(s)=GLOBAL minimizers
q(x,y)=p_x p_y W_s^{otimes n}(x,y)/m_n(s)  (marginals p, reversible K_xy=p_y W_xy/m)
Delta_n(s;p)=(H(p)+log m_n(s))/n;  Lambda_n(s;p)=E_q[a]/n;  I_q=2H(p)-H(q)
```

Proved phase-1: cap-defect KL identity `n Delta=H(p)+log m_n=sum p_x log(m_n/p_x)`;
at KKT `K_xx=p_x/m_n` so `n Delta=E_p[-log K_xx]`. Universal `eta=1-q_x=Pr_q[a>=1]
>= Lambda_n`, `q_x<=1-Lambda`, `Delta >= log(1/q_x)/n >= -log(1-Lambda)/n >= Lambda/n`.
New envelope `L1(s)=-log m1(s)`; `I_q/n = Lambda log s + (1/n)log(1/m_n)`;
`I_q/n >= c_I(s)=L1(s)-log(1/s) >= log(vartheta u1)=0.6103992818`.
Reverse envelope `Delta <= F_s(Lambda)=h_2(Lambda)+Lambda log(2s)`.
Product stability: `Delta`,`Lambda` size-weighted averages under tensor products,
`I_q` additive. Symmetry averaging invalid (`W_s` indefinite for s>u1).
DNN lower bound exactly `vartheta^{-n}` for all n,s>=u1; at s=3/5 gaps n=2 2.58%,
n=3 3.71%; recorded Lasserre-2 gap n=3 3.24%; spectral PSD impossible at s=.6
(`lambda_min(W_s)=-0.0811626<0`). Global min <=> KKT + copositivity of
`W_s^{otimes n}-m_n J` on `R_+^{7^n}`; within-support global <=> `K_T>=0` (local SOSC).
Non-crystallinity via product-vs-code closed (needs upper bound on Theta<1/base).

**TRMI(1/8):** for all `n>=1`, all `s in [u1,3/5]`, all **global** minimizers p:
`Delta_n(s;p) >= (1/8) I_q(X;Y)/n` (equiv. `8n Delta >= I_q`, or
`7H(p)+H(Y|X)+8 log m_n >=0`), together with non-crystallinity (crystals at s=1 fail).
Phase-1 status: holds at all computed window candidates (n=1 exact global; n=2 KKT
.1636008 at 3/5; n=3 p* .1452883 at 3/5; n=4 products .1636008); **holds at exact
strict-local KKT S62/S65** (.1272978/.137190, narrowly; TRMI(1/7) fails there);
0 violations in random local-KKT scans (n=1 15, n=2 99, n=3 60/50). Certified-GLOBAL
n=2 crystal points s=.70-.95 fail TRMI (.0607-.0616 << 1/8), and s=1 crystals fail;
stated window is essential. No all-n proof; no global counterexample inside window
at n=3/4. n=3 p* global optimality OPEN (DNN/Lasserre-2 gaps); n=2 s<1 global
equality OPEN (DNN gap); n=4 global OPEN. Empirical sharp `beta_emp=.1452883295`
at p* if global; stated beta=1/8 has margin +.020288. EOH is not in scope.

## Phase-2 tasks

1. **TRMI proof via spectral / log-Sobolev / HGR / correlation inequalities**:
   attempt a genuine all-n derivation. Possible ingredients: the reversible Gibbs
   kernel K (or q), spectral gap/spectral profile of K, log-Sobolev or
   hypercontractivity of the s-weighted pair measure, HGR/FKG/positive-association
   or Griffiths-type correlation inequalities (W_s entrywise nonnegative, s>=0),
   entropy decay/strong data processing, conditional-entropy / chain-rule
   arguments, or new universal lower bounds on `H(p)+log m_n` beyond
   `Delta>=log(1/q_x)/n>=Lambda/n`. Any new lemma must be stated all-n and proved,
   or isolated precisely. Record negative steps (constants must be checked against
   S62/S65 and certified-global crystals outside the window).
2. **Certified-GLOBAL counterexample at n=3 or n=4** (not local KKT): branch-and-bound
   / copositivity / support-face certification / Parrilo-K1 or higher copositive
   SDP / exact KKT enumeration with rigorous lower bounds. Even certifying the
   global status of an existing candidate at n=2 or n=3 (and then testing TRMI) is
   valuable; a rigorous proof that a candidate is global or a certified global
   minimizer violating TRMI inside the stated window would decide TRMI. Also test
   whether TRMI can be proven at the KKT+SOSC level (all KKT/SOSC points) or whether
   a local KKT counterexample exists at n=2/3/4.
3. **Clarify sharp constants / boundaries**: improve bounds on `beta`, local-KKT
   and certified-global thresholds/interval endpoints; record exact rational
   brackets and whether stronger sufficient inequalities hold or fail at S62/S65.

## Deliverables

- Root (lead): `PHASE2_RESULTS.md/json`, updated `BLOCKER.md`, `LEDGER.md`,
  `ROSTER.json`, this brief.
- Each member: `members/<name>/README.md`, `submission.json`, `scripts/`, `outputs/`.
- Every numeric claim exact/certified or explicitly labelled lab/numeric; no
  finite-only Theta claim; EOH not revived without a new global condition.
