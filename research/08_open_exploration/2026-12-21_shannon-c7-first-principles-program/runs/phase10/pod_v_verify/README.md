# Pod V — Phase 10: independent audit and synthesis (goal round 9)

**Campaign:** 2026-12-21_shannon-c7-first-principles-program · **Phase:** 10 · **Tree:** tree-6be26c8968d658d3 · **Shared task:** task-99 (`solve-p10-v`)
**Roster:** same 6 = lead `c7-pod-v` + `c7-v-w1..w5` (no new agents). Write scope: `runs/phase10/pod_v_verify/` only.

## Answer

**No complete proof of the Shannon capacity of C7 / no Theta(C7) upper bound exists in the audited Phase-10 material; corridor unchanged** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`. Phase-10 ledger: **38 entries, 0 solution claims**.

Key audited outcomes (grand proof sprint on entropy-gap / weak-TRMI / PZ second moment):
- **No proof** of any uniform β>0 TRMI, `H≥L_n+c n` (c>0), PZ condition `E_q[a²]≤(nΛ)²/(1−m_n^{1/16})`, `H≥(17/16)L_n`, or `H≥(2/3)n ln7` for all window global minimizers; **no certified-global counterexample** in Pod E/S/A or our audits. All 28 known window candidates pass actual-E2 PZ/two-moment LP; trivial mean-only fails 11/28; tightest PZ margin +.042234 at S62; outside crystals s=.70–.95 fail PZ/LP.
- **Extremal obstruction:** H, Hdef, p1 realize a∈{0,n}, D=nE−E2=0, E2=nE; fixed mean E2≤nE attained at two-point {0,n}; no universal D>0 or E2<c nE from a-range+mean alone — pure moment bounds cannot prove PZ; interior-a S62/S65/p* need E2<nE.
- **Envelope derivative correction:** fixed-p E2 identity valid; total-envelope second-derivative formula is FALSE when p(s) varies (only E_q[a]=s m_n'/m_n survives). Exact n=1 BranchA counterexample: total formula −.02219896 vs actual E2=.229958. log m_n numerically concave in ln s on tested branches (numeric only); coefficient positivity gives only lower bounds; LSI spectral gap0. p1 E2 threshold `.054809` is an n1 LP artifact (correct E2=E=nE=.234113; PZ E2max .758983; PZ/LP pass); phase10 root correctly diagnoses.
- **Pod S:** n3 8 allowed Fourier lines/0 planes; 56 affine hyperplane cosets equality H=ln49,collision=1/49 span ≤55-dim of 218-dim face; p_H isolated under all 14406 single swaps; max-atom n3 max p0=θ^{-3}>1/49 so p_x≤1/49 false (only θ^{-n}); n2 max-atom fill H≥2.40164894>L2 by .003125 but <(17/16)L2 gap .14678, weak finite n2 only; literal max-c copositive S+N unbounded/trivial, meaningful min-c SDP≈θ^{-2}>>target (no cert); degree-2 SOS impossible on ker A.
- **Pod A:** new CE nonlinear inequality H−L_n≥Σp_x h(p_x/m_n)−nΛln(1/s) valid pointwise (u1 H n3 RHS +.117455862>0 vs actual gap .294034635), uniform positivity UNPROVED; n1 exact global minimizer; n2 non-product exact rational KKT m<m1² at .56–.60, global n2 not certified; Delsarte/level1 relaxations >target; no violation n1–5; minimum window c=.0980115451 at u1 hyperplane.
- **Carried:** exact finite α(Q_H²)=21 (four independent kInfeasible runs; α(G′)=20; no 22-set), theta-tightness OPEN, no all-n theta-rate family, no strict multiplicative upper below θ(Q); one-way implication only. No Θ(C7) bound/corridor movement. H3 route dead; G_p p≥.1238182 proved, rest open; Q~ remaining5 hard numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly (u1,.6] open.

Deliverables: `PHASE10_VERIFICATION.md`, `CLAIM_LEDGER.md/json`, `ROSTER.json`, `POD_REPORT.md/json`, six member dirs with README/submission/scripts/outputs.
