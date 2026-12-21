# c7-v-w1 — Phase-7 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 7. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-87. **Write scope:** only
`runs/phase7/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase6_baseline.md`, `submission_phase6_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
Carried finite **21≤α(Q_H²)≤22**; Phase-7 Pod L enumeration incomplete
(completed:false, HiGHS time limit, known90 orbits) — exact α open, no
22-set. Weak-TRMI constant: conditional implication verified; no positive
uniform β proved; linear-K family cannot drive ratio→0.

## 1. Weak-TRMI conditional implication/constants verified

Own `scripts/audit_weak_trmi_conditional.py` and
`outputs/weak_trmi_conditional_audit.json`. Chain:
`Δ≤F_s(Λ)=h2(Λ)+Λln(2s)`; `I_q/n≥L1(s)−Λln(1/s)`;
TRMI(β):`Δ≥βI_q/n` ⇒ `G_s(Λ)=F_s(Λ)+βΛln(1/s)≥βL1(s)` ⇒ Λ≥x_β(s) smaller
root; envelope `dln m_n/ds=nΛ/s`; `m_n(u1)=θ^{-n}`; integrate u1→3/5,
`α(C7^n)≤m_n(3/5)^{-1}` ⇒ `Θ≤θ exp(−∫xβ/s ds)<θ` for any β>0.
Own quadrature values (conditional only; β unproved):
β=1/8→3.3093664483; 1/16→3.3141470181; .05→3.3149810207;
.005→3.3174837470; .001→3.3176369970; all <θ. Boundary hyperplane caps
β≤0.09341109194701235. No positive β proof in Pod E/S snapshot; w1
rigorous conditional integration was being prepared; conditionality retained.

## 2. Linear K family: exact identities and rate/ratio bound

Own `scripts/audit_weak_trmi_linear_K.py` →
`outputs/weak_trmi_linear_K_audit.json`.
* For K≤F7^n every nonzero word hitting {3,4}, H=K^⊥ uniform p:
  W_{u1}=B has λ_3=λ_4=0, λ_0=1+2u1=7/θ; p_hat=1 on K; \hat W(a)=0 for
  nonzero a∈K ⇒ **Wp=θ^{-n}1** ⇒ p exact global minimizer. Formulas:
  H(p)=(n−k)ln7, nΔ=(n−k)ln7−nlnθ, I_q/n=Λlnu1+lnθ. n=3,k=1 ratio
  0.09341109194701235 matches phase6. Direct sums same ratio.
* Polynomial Q=∏(l_i²−2), degree2n, nonzero at0, vanishes on K\{0} ⇒
  2n≥6k ⇒ **k≤n/3**; direct sums n=3 hyperplane attain rate1/3.
* R=nΔ/I_q≥[(2/3)ln7−lnθ]/lnθ = **0.0817265570919>0** for all such
  linear K. **ratio→0 impossible in linear-K family**; nonlinear H open.
* Greedy `80_Kcover_rate_search` k=3,n=7 candidate invalid: 4 nonzero u
  miss {3,4}; bound n≥9. Do not cite as higher-rate construction.
  Pod V w2 `82_Kfamily_audit` agrees.

## 3. α(Q_H²) and other

Pod L w3 final: completed:false, known90, cuts10691, HighsModelStatus.
kTimeLimit, all lifts UNSAT; w4 phase7_enum_final completed:false new0
timeout interval[21,22]. No exact α value/22-set. Carried **21≤α(Q_H²)≤22**.
Pod L w5 random checks no new exact. Pod E only conditional/recopied
boundary outputs; no positive β proof or interior global counterexample.
Pod S setcover small k found no covers (consistent n≥3k). Phase6 exact
results carry: closed-window TRMI(1/8) false at boundary; H3 C≤5/4 false
(and w4 cert kills H3→F2 route); E77_0,10,11,24 symmetric Krawczyk40 Q≥4
accepted, cumulative E77 11/15. No complete proof/equality/strict bound.

## 4. Receipts

`outputs/selftest_phase7.json`, `outputs/phase7_claim_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`,
`outputs/weak_trmi_conditional_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`. Hash manifest mirrored in `submission.json`.
