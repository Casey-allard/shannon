# c7-v-w1 — Phase-7 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 7 (goal round 6), shared task-87,
tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase7/pod_v_verify/c7-v-w1/`; phase0–6 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase6_baseline.md`, `submission_phase6_baseline.md`;
phase6 hash baseline `outputs/phase6_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-7 materials.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound
`Θ(Q_H)<θ(Q_H)`. Corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
Carried finite **21 ≤ α(Q_H²) ≤ 22** (Phase 4 audited); Phase-7 Pod L
enumeration still incomplete (`completed:false`, HiGHS time limit; known90
orbits, cuts10691, all known lifts UNSAT) — no exact α proof, no 22-set.

Phase-7 focus — **weak-TRMI constant claim**:
* Conditional implication verified: **any positive uniform β with TRMI(β) on
  [u1,3/5] for all n/global minimizers implies Θ(C7)<θ** (small-β conditional
  bounds numerically below θ; see §2).
* No proof of any positive β exists in audited Pod E/S materials; boundary
  hyperplane counterexample caps β≤0.093411091947 on the closed window.
* **For the linear-K family, ratio→0 is impossible:** exact Fourier identities
  verified, and polynomial method proves dim K≤n/3; direct sums of the n=3
  hyperplane attain rate1/3 with constant ratio0.093411091947; general ratio
  has positive lower bound ≈0.0817265571. Whether nonlinear H can drive ratio→0
  (or any positive β can be proved) remains OPEN.

---

## 2. Independent verification of weak-TRMI derivation/constants

`scripts/audit_weak_trmi_conditional.py` → `outputs/weak_trmi_conditional_audit.json`.
From brief/Phase-0 chain: `Δ≤F_s(Λ)=h2(Λ)+Λln(2s)`;
`I_q/n=L_n/n−Λln(1/s)≥L1(s)−Λln(1/s)` with `L1=−ln m1(s)`,
`m1=(1+s−s²)/(5−s²−s)`; TRMI(β): `Δ≥β I_q/n` ⇒
`G_s(Λ)=F_s(Λ)+βΛln(1/s)≥βL1(s)`; G_s increasing ⇒ `Λ≥x_β(s)` smaller root;
envelope `d ln m_n/ds=nΛ/s`; `m_n(u1)=θ^{-n}`; integrate u1→3/5 and use
`α(C7^n)≤m_n(3/5)^{-1}` ⇒
`Θ(C7)≤θ exp(−∫_{u1}^{3/5} x_β(s) ds/s)<θ` for every β>0.
Own numerical root/quadrature (conditional only, NOT proof of β):

| β | xβ(u1) | xβ(.6) | integral | conditional Θ bound |
| ---: | ---: | ---: | ---: | ---: |
| 1/8=.125 | .0327237868 | .0314915289 | .0025051219 | **3.3093664483** |
| 1/16=.0625 | .0138444380 | .0133673458 | .0010616068 | **3.3141470181** |
| .05 | .0105582203 | .0102037454 | .0008099892 | **3.3149810207** |
| .005 | .0007185372 | .0006988452 | .0000552995 | **3.3174837470** |
| .001 | .0001181754 | .0001152159 | .0000091060 | **3.3176369970** |

All strictly <θ; margin shrinks like β. Matches lead message and Pod V w4/w5
numeric tables. Boundary hyperplane (Phase6) ratio .09341109194701235 caps
β≤.093411091947 on closed window. No positive β proof in Pod E w1/w2 etc at
audit snapshot; w1 `rigorous_conditional_integration.py` was being prepared;
conditionality explicitly retained.

---

## 3. Linear K≤F7^n with every nonzero codeword hitting {3,4}

`scripts/audit_weak_trmi_linear_K.py` → `outputs/weak_trmi_linear_K_audit.json`.
Let H=K^⊥, p=uniform1_H. Own exact Fourier/algebra:
* W_{u1}^{⊗n}=B^{⊗n}, B=I+u1A(C7); eigenvalues λ_j=1+2u1cos(2πj/7);
  **λ_3=λ_4=0**, λ_0=1+2u1=7/θ, other modes positive.
* p_hat=1 on K, 0 outside. Every nonzero a∈K has some coordinate in
  {3,4} ⇒ \hat W(a)=∏λ_{a_i}=0; \hat W(0)=λ_0^n ⇒
  **Wp=(λ_0/7)^n 1=θ^{-n}1**. W PSD ⇒ p exact global minimizer, m=θ^{-n}.
* Exact formulas: `H(p)=(n−k)ln7`, `nΔ=(n−k)ln7−n lnθ`,
  `I_q/n=Λ ln u1+lnθ`. n=3,k=1 gives nΔ=.294034635370…, ratio
  `.09341109194701235` matching Phase-6 receipt exactly. Direct sums of
  3-block hyperplanes give same ratio (additivity H, ln m, E_q[a]).
* **Polynomial bound:** write coordinates of K as linear forms l_i on F7^k;
  Q(u)=∏_i(l_i(u)²−2) (equiv l_i²−9) has degree2n, Q(0)=(−2)^n≠0, and
  vanishes on every nonzero K-word (some l_i=±3). Any polynomial over F7
  nonzero at0 vanishing on F7^k\{0} has degree≥k(7−1)=6k ⇒ **2n≥6k ⇒
  k≤n/3**. Direct sums of n=3 hyperplane attain k=n/3.
* **Ratio cannot→0:** R=nΔ/I_q=[(1−r)ln7−lnθ]/[Λlnu1+lnθ], r≤1/3;
  numerator/n≥(2/3)ln7−lnθ=.0980115451>0; denominator≤lnθ ⇒
  **R≥((2/3)ln7−lnθ)/lnθ = .0817265570919 >0**.
  Direct-sum ratio .093411091947; both bounded away from0.
* Greedy log `c7-v-w2/outputs/80_Kcover_rate_search.txt` lists k=3,n=7
  columns [(6,6,6),(5,5,5),(4,4,4),(6,6,5),(6,6,4),(6,6,3),(6,5,6)] with
  rate .428571 — **invalid**: u=(1,6,0),(2,5,0),(5,2,0),(6,1,0) all miss
  {3,4}; polynomial bound rules out n=7,k=3 (min n=9). Do not cite as
  higher-rate construction. Pod V w2 `82_Kfamily_audit.txt` agrees k≤n/3 and
  direct-sum ratios. Nonlinear H ratio→0 remains OPEN; no construction to0
  and no proof any β>0.

---

## 4. α(Q_H²) / other Phase-7 checks

* Pod L w3 `outputs/final.json`: completed:false, known_orbits90, cuts10691,
  final_status HighsModelStatus.kTimeLimit, known/new lifts all UNSAT.
  w4 `phase7_enum_final.json`: completed:false, initial/final90, new0,
  last_milp_status HighsModelStatus.kTimeLimit, interval[21,22]. No 22-set;
  no valid α≤21 proof. Carried interval **21≤α(Q_H²)≤22**; exact open.
* Pod L w5 README/p7_csp random pattern checks: no new exact value claimed.
* Pod E: boundary hyperplane/KKT outputs recopied; Phase-7 conditional scripts
  only; no positive-β proof/global interior counterexample seen.
* Pod S w1 `01_setcover_k_small`: k=2/3 small search found no cover (status2
  at lower n; consistent with n≥3k bound). No new exact cert beyond phase6.
* Phase6 exact results carry: TRMI(1/8) closed-window false at boundary;
  H3 C≤5/4 false and w4 cert kills H3→F2 route; E77_0,10,11,24 symmetric
  Krawczyk40 Q≥4 accepted (cumulative E77 exact 11/15). No complete proof.

---

## 5. Files

```
c7-v-w1/
├── README.md, README_phase6_baseline.md, submission.md,
│   submission_phase6_baseline.md, submission.json
├── shannon_calib/                 copied phase6 harness
├── scripts/ selftest_phase7.py, audit_phase7_claims.py,
│           audit_weak_trmi_linear_K.py, audit_weak_trmi_conditional.py,
│           run_all.sh, build_certificates.py, selftest.py,
│           hash_manifest.py, check_hashes.py
├── certificates/, data/
└── outputs/
    ├── selftest_phase7.json/txt, phase7_claim_audit.json/txt
    ├── weak_trmi_linear_K_audit.json/txt
    ├── weak_trmi_conditional_audit.json/txt
    ├── phase6_hashes_baseline.json, build_certificates.txt,
    │   selftest.json/txt, hashes.json, check_hashes.txt
```

**Final:** no complete proof/equality/strict asymptotic bound. Weak-TRMI
conditional implication and constants verified; linear-K family ratio→0
impossible (k≤n/3, R≥.0817266), greedy higher-rate candidate invalid; any
positive uniform β remains UNPROVED and ratio→0 for nonlinear H OPEN.
Boundary caps β≤.093411091947; α(Q_H²) stays [21,22].
