# c7-v-w1 — Phase-10 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 10. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-99. **Write scope:** only
`runs/phase10/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase9_baseline.md`, `submission_phase9_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**Carried exact α(Q_H²)=21 (α(G′)=20 per Pod L finite relation), no size-22
code; finite only.** Theta-tightness OPEN. Phase10 entropy-gap/weak-TRMI:
**no proof and no certified counterexample**.

## 1. Entropy-gap / weak-TRMI / PZ — no proof, no counterexample

* Pod E PHASE10_RESULTS: no proof of ANY uniform β>0 TRMI, H≥L_n+cn (c>0),
  or PZ condition E_q[a²]≤(nΛ)²/(1−m_n^{1/16}); no certified-global
  counterexample. PZ/LP pass 28/28 window candidates; trivial q_x≤1−Λ fails
  11/28; outside n2 crystals s=.70–.95 fail (s=.70 PZ margin−.058321). Min
  PZ margin+.0422337 at n3 S62; min E2 deficit+.160019 at p*. No universal
  E2 bound proved.
* **Derivative-shape corrections:** fixed-p identities E[a]=s m_p'/m_p,
  E[a²]=E[a]+s²m_p''/m_p hold; total envelope second derivative is NOT
  E2−E² (includes p'(s)); exact n1 BranchA negative−7200/316231 vs actual
  E2 720/3131. log m_n numerically concave in t=ln s on window (n1 exact
  −.07508 at .6; n2/n3 values in Pod E w1); **numerical observation only,
  not theorem; no upper bound/proof**. Pod A w1/w2/w3 fixed-p identities
  consistent.
* **Pod S:** no proof/no counterexample collision/Rényi-2. New: 8 allowed
  Fourier lines,0 planes,56 affine hyperplane cosets equality; p_H isolated
  among size49 single swaps (14406 tested,0 feasible); max-atom n3 θ^-3 at
  support125 vertex H4.509 collision.01282<target. **New n2 max-atom entropy
  bound:** LP M1=.09085197228 (tolerance only) ⇒ H≥2.40164893935>L2=
  2.39852377516 (margin+.00312516), but <(17/16)L2=2.54843151 (gap−.14678);
  finite n2,u1 only; no exact dual cert/uniform c proof. Own verification
  matches. S+N literal max formulation unbounded/trivial flagged; w5 audit
  minimal c no valid certificate; no proof.
* **Pod A:** no proof/no counterexample. Exact n1 global support; Delsarte
  LP n2 norm²≤.09085197 (floor.07467971 fail), n3≤.02738429 (floor.02040816
  fail); too weak. New CE nonlinear lower bound H−L_n≥Σp_xh(p_x/m_n)−
  nΛln(1/s): at u1 hyperplane n3 RHS+.11745586 (actual gap.29403464>0);
  pointwise positive only, no uniform positive lower bound proved; renyi
  monotonicity family obstruction; α∞ only max-atom bound. No counterexample.
* Carried conditional weakTRMI intervals consistent all upper<θ; boundary
  β≤.093411091947; linear-K ratio≥.0817265571; ratio→0 impossible linear;
  nonlinear open. No positive β proof.

## 2. Carried exact finite theorem

α(Q_H²)=21 exact (Phase9 own audit: own binary a0 MILP kInfeasible430.40s
nodes16511 has_x false; own max_a kOptimal60.88s max_a3; own m0≥3 Infeasible
⇒entries≤2; own W-orbit1/10/198 and fixedW a1-3 kInfeasible; lower21 carried).
α(G′)=20 per Pod L finite relation. No new 22-set or contradiction in
Phase10. Finite only: Θ(Q)≥√21 finite, θ(Q)=5.21675 unchanged; no Θ(C7)
bound/equality/strict asymptotic claim; corridor unchanged.

## 3. Receipts

`outputs/selftest_phase10.json`, `outputs/phase10_claim_audit.json`,
`outputs/entropy_floor_phase10_audit.json`,
`outputs/weak_trmi_conditional_audit.json`, `outputs/weak_trmi_linear_K_audit.json`,
`outputs/hashes.json`, `outputs/check_hashes.txt`. Hash manifest mirrored in
`submission.json`.
