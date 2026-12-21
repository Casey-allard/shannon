# c7-e-w5 — Phase 12: Fourier-width lemma audit — FALSE, exact u1-face counterexamples

**Member:** `c7-e-w5` (Pod E, lead `c7-pod-e`).
**Timeline:** `tree-6be26c8968d658d3`, shared task `task-104` (phase 12).
**Harness status:** `PASS`, **7/7 checks** (`outputs/ptc_phase12_report.json/.txt`).
**Status:** `partial` — the proposed Fourier-width lemma
`H₂(q)≤(n/3)ln7` for `p∈P_n=kerR_n∩Δ` at `s=u1` is **FALSE** at n=1,2,3
(p1, p2, p1³, p1⊗p2) and its quartic equivalent fails; Rényi-2 uncertainty
`H₂(p)+H₂(q)≥nln7` still holds, and the true collision bound
`‖p‖²≤7^{−2n/3}` still holds at every point. No refutation of true
collision/entropy floors; no unconditional Θ claim; EOH out of scope.

---

## 0. Deliverables and command

`README.md`, `submission.json`, `scripts/{ptc_core,exact_cert,renyi_cert,phase12_harness}.py`,
`outputs/ptc_phase12_report.json/.txt`.
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase12_harness.py
```
Python 3.15.0, numpy 2.5.4, scipy 1.18.1. All writes inside this member dir.

**Conventions (verified):** unnormalized DFT
`\hat p(ξ)=Σ_x p_x ζ^{ξ·x}` (numpy `fftn` uses the opposite sign; magnitudes
identical to <1e-12); `q_ξ=|\hat p(ξ)|²/Σ_ξ|\hat p|²` (sum q=1);
Parseval `Σ|\hat p|²=7^n‖p‖²`; `H₂(q)=−lnΣq²`, `H₂(p)=−ln‖p‖²` natural
logs; targets `(n/3)ln7`: n1 `.64863672`, n2 `1.29727343`, n3 `1.94591015=ln7`.

**Quartic equivalence:** with `Σ|\hat p|²=7^n‖p‖²`,
`Σq²=Σ|\hat p|⁴/(7^{2n}‖p‖⁴)`, hence
`H₂(q)≤(n/3)ln7 ⇔ Σq²≥7^{−n/3} ⇔ Σ|\hat p|⁴≥7^{5n/3}‖p‖⁴`.
The quartic ratio `LHS/RHS=Σq²·7^{n/3}`; failure is ratio<1.

---

## 1. Exact/algebraic inputs and counterexample table

- **p1 (n=1):** exact algebraic `a=1/den`, `b=(1−u1)/den`,
  `c=(1+u1−u1²)/den`, `den=5−u1−u1²=4.13705`, weights on support
  {0,1,2,3,5}: `(a,b,b,a,0,c,0)`; sum=1. Fourier support exactly {0,3,4} (3 frequencies).
- **p2 (n=2):** stored phase-5 w1 n2_minimizers at `s=u1`, raw sum `1.0000000000000002`;
  normalized by sum. Support 21, weights min/max `.0074421548/.0844298641`.
  w1 phase-12 `exact_p2_weights.json` gives exact weights in Q(u1) with
  `u³−2u²−u+1=0`, `m=θ^{−2}`, matching our stored vector to `5.69e−16`.
  Fourier support allowed (forbidden mass 0 within float precision).
- **p1^2,p1^3,p1^4,p1⊗p2,p2^2:** tensor products; supports 9/27/81/63/441.
- **hyperplane H (n=3):** uniform `1/49` on 49-state
  `H={x0+2x1+3x2=0}`; Fourier support exactly the 7-point line
  `{m(1,2,3):m=0..6}` (indices verified), q uniform 1/7.
- **uniform:** q=δ0, H₂(q)=0.

| point | n | ‖p‖² | H₂(p) | Σq² | H₂(q) | target | width margin | quartic ratio | Rényi sum slack | collision margin |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **p1** | 1 | .230851008 | 1.46598276 | .45559442 | **.78615230** | .64863672 | **−.13751558** | .87152077 | +.30622491 | +.04242488 |
| **p2** | 2 | .063173156 | 2.761876 | .16416428 | **1.80688767** | 1.29727343 | **−.50961424** | .600727 | +.676943 | +.01150655 |
| p1² | 2 | .053292188 | 2.931966 | .20756628 | 1.57230459 | 1.29727343 | −.275031 | .759548 | +.612450 | +.02138752 |
| **p1³** | 3 | .012302555 | 4.39794829 | .09456604 | **2.35845689** | 1.94591015 | **−.41254674** | .661962 | +.918675 | +.00810561 |
| **p1⊗p2** | 3 | .014583587 | 4.22785857 | .07479233 | **2.59303997** | 1.94591015 | **−.64712982** | .523546 | +.983168 | +.00582458 |
| p1⁴ | 4 | .002840057 | 5.863931 | .04308376 | 3.14460919 | 2.59454687 | −.550062 | .576914 | +1.224900 | +.00273700 |
| p2² | 4 | .003990848 | 5.52375162 | .02694991 | 3.61377534 | 2.59454687 | −1.019228 | .360873 | +1.353886 | +.00158621 |
| H p_H | 3 | .020408163 | 3.89182030 | .14285714 | **1.94591015** | 1.94591015 | **0 (=)** | 1.000000 | 0 (=) | 0 (=) |
| uniform n3 | 3 | .002915452 | 5.83773045 | 1 | 0 | 1.94591015 | +1.94591015 | 7.000000 | 0 (=) | +.01749271 |

Collision bound `7^{−2n/3}`: p1 `.273275883`; p2 `.074679708`; p1³/p1⊗p2
`.020408163`; n4 `.005577059`; all norm² ≤ bound (margins positive, last
column), equality at H. **True collision bound holds at all counterexamples.**
Rényi-2 uncertainty `H₂(p)+H₂(q)≥nln7` holds all (slack≥0), equality H/uniform.

**Verdict:** Fourier-width `H₂(q)≤(n/3)ln7` fails at p1 (n1), p2 (n2),
p1³ and p1⊗p2 (n3); also p1²,p1⁴,p2². Hyperplane H attains equality; uniform
has H₂(q)=0. Failure is robust (margins ~.14–1.02); independent values match
lead/w1/w2/w4 to ≤2e-8 (p1³/p1xp2) or stated tolerance.

---

## 2. Membership/globalness at u1 and tensor factorization

At `s=u1`, `P_n=kerR_n∩Δ` are global minimizers with `m=θ^{−n}`.
Verified for p1(support5), p2(support21), p1²(25), p1³(125), p1⊗p2(105),
H(49): sum p=1, energy `p^T W^{⊗n}p=θ^{−n}` (errors <1e−16), `W p=θ^{−n}`
on support and `≥θ^{−n}` off support, forbidden Fourier mass ≈0 (allowed
`A={0}∪{freq with some coord∈{3,4}}`; forbidden `B^n\{0}` with
`B={0,±1,±2}`). Hence **p1,p2,p1³,p1⊗p2 are exact global minimizers/face
points at u1** (p1,p2 are vertices; products of face points are face points
with energy product `θ^{−n}`); H is the hyperplane global minimizer.

**Tensor factorization:** `q_{p⊗r}=q_p⊗q_r`, so `Σq²` and quartic ratio are
multiplicative, `H₂(q)`, `H₂(p)` additive. Verified for p1² (p1⊗p1),
p1³ (p1²⊗p1), p1⊗p2 (p1⊗p2) to <1e−9. Since p1 already fails width at
n1, every p1^n fails with ratio `(.87152077)^n`; p2² fails at n4.
Cone-tensor generation from passing extreme rays cannot rescue the lemma
(p1 itself is a failing extreme ray).

---

## 3. Why collision still holds; equivalence direction

Rényi-2 uncertainty `H₂(p)+H₂(q)≥nln7` is exact and verified; width
`H₂(q)≤(n/3)ln7` is **sufficient but not necessary** for collision
`H₂(p)≥(2/3)nln7`. At p1: H₂(p)=1.46598≥1.29727 (collision holds) while
H₂(q)=.78615>.64864 (width fails); decomposition
`M_p:=H₂(p)−(2/3)nln7=S−E_q`, with
`S=H₂(p)+H₂(q)−nln7≥0`, `E_q=H₂(q)−(n/3)ln7`; here S=.30622>E_q=.13752.
So collision is a consequence of width only one-way; the converse is false.
The quartic inequality is exactly equivalent to width and also false;
it is not equivalent to collision.

---

## 4. Phase-12 member claim audit

- **w1 `fourier_width_check.json`:** rows agree with our H₂(q), norms,
  Parseval (≤2e−8); p1,p2,p1³,p1⊗p2 fail; Rényi2 holds; collision norm ratios<1.
  `exact_p2_weights.json`: support21, weights in Q(u), m=θ^{−2}, max diff
  vs stored `5.69e−16`; consistent.
- **w2 `01_fourier_width_vertices.json`:** vertex rank checks (p1 T5/rankV4;
  p2 T21 etc); tensor additivity all true; n3 LP sample **136** vertices:
  **56 pass / 80 fail** width, max H₂(q)=`2.92312809` (LP_6; excess .977218);
  collision still passes; sample nonexhaustive, no proof.
- **w3 `01_fourier_width_theory.json`:** rows10 consistent with ours; theory:
  Rényi-2 uncertainty, quartic equivalence, decomposition `M_p=S−E_q`,
  one-way FW⇒collision, tensor multiplicative/additive; no proof fragment
  beyond refutation; correctly notes p1 width failure.
- **w4 `fourier_width.json`:** 18 rows, **9 width failures**, **0 collision
  failures**, **0 Rényi2 failures**; max H₂(q)=p1⁵ n5 `3.93076148` (target
  3.243184); min quartic ratio p2² `.360873`; H/H² equality; true collision
  holds all. `n3_lp_scan.json`: 70 unique LP vertices sampled, 220 rows;
  all 70 LP vertices fail width, 74 rows fail total; max H₂(q)=`2.98210298`
  (LPvertex7); min quartic ratio `.3548029`; **0 collision failures, 0 Rényi2
  failures**; sampled not exhaustive.
- No new global counterexample to true collision bound or entropy/TRMI
  floors; only the proposed sufficient Fourier-width lemma is refuted.
  No unconditional Θ claim; corridor unchanged
  `3.2588407547461085≤Θ≤3.3176672073940954`; EOH out of scope.

---

## 5. Provenance

Read-only: phase-12 brief, WILDCARD_IDEAS; phase-5 w1 n2_minimizers; phase-0
pstar/W6; phase-12 w1 outputs (`fourier_width_check`, `exact_p2_weights`),
w2 `01_fourier_width_vertices`, w3 `01_fourier_width_theory`, w4
`fourier_width.json`, `n3_lp_scan.json`. All outside files read-only;
writes only in this member dir.
