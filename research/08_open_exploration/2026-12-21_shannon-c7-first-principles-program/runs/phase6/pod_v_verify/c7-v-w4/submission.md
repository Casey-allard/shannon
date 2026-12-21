# c7-v-w4 — Phase-6 independent audit: Pod A G_p/top-k, Pod S H3/Paley13, urgent Pod E s=u1 boundary counterexample

**Auditor:** `c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-83`
**Window:** 2026-12-21 15:26–15:35 EST. Write scope: `runs/phase6/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 14 candidates (`E6-01..02`, `S6-01..05`, `A6-01..06`, `ALL6-01`).

## 0. FINAL ANSWER — any complete proof? Any complete refutation?

**NO complete proof of `Theta(C7)`, H3, or `G_p` exists in the audited phase-6 material.**
Corridor unchanged: `3.2588407547461085 < Theta(C7) <= theta(C7)=3.3176672073940954`.

**BUT there is a complete REFUTATION of TRMI(1/8) (and RENYI(3/2)) as stated on the closed
window `[u1,3/5]`, at the endpoint `s=u1`, `n=3`.** This is the most important phase-6 result.

### URGENT — Pod E boundary counterexample at `s=u1`, `n=3` (independently verified)

Let `u=u1=1/(2cos(pi/7))=0.5549581320873711914...` (root `u^3−2u^2−u+1=0`),
`theta=7/(1+2u)`, `m=theta^{−3}=((1+2u)/7)^3`.
Let `H={x∈Z7^3: x0+2x1+3x2=0 mod7}`, `|H|=49`, and `p` uniform on `H` (`p_x=1/49` on H, 0 else).

- **Exact field identity:** in `K=Q(u)` I computed `Σ_{y∈H} u^{a(x,y)}` for **all 343 x**:
  it equals `49m` in K for every x (`bad=0`). Hence `(W_u^{⊗3} p)_x = m` for all x, i.e.
  `W^{⊗3}p=m·1`, exactly in `Q(u)` (a-pair counts over H²: a=0..3 sum 2401).
- **Global minimality:** `W_u` is PSD (eigenvalues `1+u·2cos(2πk/7)`, min 0 at k=3).
  `W_u^{⊗3}` PSD; `R_3=W_u^{⊗3}−m J_3` is PSD (constant mode eigenvalue 343m−343m=0;
  on orthogonal complement J=0 and W^{⊗3} PSD). Also `J_3 p=1` (sum p=1), so
  `R_3 p=0`. For any `q∈Δ`, `q^T W^{⊗3}q ≥ m(q^T1)^2=m`; `p` attains `m` ⇒ **p is a
  certified-GLOBAL minimizer of m_3(u1)=theta^{−3}**. (`p∈ker R_3`, KKT slack 0).
- **TRMI(1/8) fails:** exact/high-precision values (90-digit Decimal; my independent script):
  `H(p)=ln49`, `μ=E_q[a]=.764247963111200495`, `q_x=.745250678962933`,
  `Delta=.098011545123484064`, `I_q=3.147748615734456807`;
  `nΔ/I_q=.093411091947012350 < 1/8=.125`; `G=H+lnm−I_q/8=−.09943394159635491<0`.
- **RENYI(3/2) fails:** `D_{3/2}=3.274085858735496746`, `8nΔ/D_{3/2}=.7184530841448684<1`,
  `G_R=24Δ−D_{3/2}=−.9218087757718792<0`.
- **Agreements:** Pod V w2 receipt `71_face_counterexample_exact.txt` values identical;
  Pod E w5 phase6 harness classifies "CRITICAL COUNTEREXAMPLE FOUND AND EXACT-VERIFIED",
  rigorous intervals ratio `[.09341085963,.09341112149]`, D32 `[3.27408546258,3.27408778678]`.
  My independent exact K arithmetic confirms the identity and all entropy values.
- **Scope/distinction:** verified **only at s=u1** (the closed stated window includes u1).
  **No counterexample yet at any s>u1**; at s>u1 stationary points are uniform and pass;
  **KKT boundary for s>u1 remains OPEN**. General non-stationary distributions violate TRMI
  but are not minimizers. **No Theta(C7) bound follows.** The phase-4/5 conditional bound
  `Theta(C7)<=3.3093664483` used TRMI(1/8) as hypothesis; that hypothesis is now false at
  u1, so the conditional bound is vacuous/unavailable. EOH stays out of scope/locally refuted.

### Pod S — H3 constant C, exact rational certificates (phase 6)

**H3 universal finite C remains OPEN; no upper bound C proved or numerically claimed;
no unbounded-ratio family found.** Phase 6 replaces phase-5's numerical `rho2(Q)` upper
by **exact rational interval certificates**, yielding *rigorous* lower bounds on C:

| result | exact bound | value | status |
|---|---:|---:|---|
| w1 `rho2(Q)` cert | `U1=4.062881587604917` | `C≥21/U1²=1.272187033114287>5/4` | exact LDL PD + trig intervals; w5 independent verify PASS; `(5/4)U1²=20.63376<21` kills C≤5/4 |
| w4 independent `rho2(Q)` cert | `U2=4.012217591308461` | **`C≥21/U2²=1.3045187909715739`** | exact LDL 25 blocks PD, exact residual intervals; w5 audit LDL true; `U2<sqrt(21/(θQ/4))=4.012725324745` by `.000507733` ⇒ **any C≤θ(Q)/4=1.304188688 is rigorously impossible** (incl. C<1.3041886882, 5/4) |
| Paley13 exact dual cert w2 | `rho2(P13)≤U=3000053/1000000=3.000053` | **`C≥13/U²=13000000000000/9000318002809=1.4443934087598571` rigorous** | alpha(P13)=3, theta(P13)=√13, alpha(P13²)=13, rho2(P13²)=13 exact; exact rational LDL true |
| Paley37 SCS | `rho2(P37)=4.0188549714`, R=37/rho2² | **C≥~2.290852 numerical** (conservative 2.289547) | SCS only, no exact cert; P17 1.88889, P29 1.80905 numerical |
| C5 | exact | C≥5/4=1.25 | exact |

- **Paley13 certification:** w5 paley13_cert PASS: alpha(P13)=3 (Hoffman floor 3 + independent
  triple), theta(P13)=√13 exact (vertex-transitive self-complementary), explicit 13-point
  witness in P13² valid (78 pairs, 0 conflicts), theta(P13²)=13 => alpha=rho2=theta=13 exact.
  w2 exact rational dual (D=1e7, δ=1e-6, U=3.000001+52e-6=3.000053, exact LDL ok) gives
  rigorous rho2(P13)≤3.000053. I independently verified both alphas by MILP
  (`alpha(P13)=3`, `alpha(P13²)=13`, dual −3/−13).
- **Consequences:** with rigorous C≥1.304518791, H3 would give `F2(Q)≤C rho2(Q)` and
  `4C≥5.218075164>theta(Q)=5.2167547527` ⇒ **no F2(Q)<theta(Q) from H3 n=1 bound** (much less
  the old C=5/4). Constant H3 would imply `Θ(G)≤C rho2(G)` and `C≥sup_G Θ/ρ2(G)`; no
  unbounded family. `C(G,H)≤min(|G|,|H|)` size-dependent bound remains only proven upper.
  H3 with larger C (≥1.444393 rigorous; ≥2.29085 if P37 numeric accepted) remains OPEN.
- **Question "is C<1.3041886882 proven or numerical-only?"** There is **no proven upper
  bound C**; C<1.3041886882 was never proven (it was phase-4's conditional assumption).
  Phase 6 rigorously proves **C≥1.304518791>theta(Q)/4**, so any `C<1.3041886882` (and even
  C=theta(Q)/4) is **impossible**. This no longer relies on numerical SDP: w4 certificate is
  exact rational interval, verified by w5. (Earlier phase-5 statement "C<1.3041887 numerically
  excluded" is now superseded by rigorous exclusion.) H3 for larger C open; no upper C.

### Pod A — G_p and top-k singular-product conjecture (phase 6)

- **Top-k product conjecture (★): `∏_{i=1}^{⌈7d/2⌉} σ_i(M) ≥ 1` for every d-representation M
  of C7 — still UNPROVED, no counterexample.** Phase-6 tests: d=2 dense/sparse/unitary/
  translational/tI/block-similarity + 112-param L-BFGS min product `1.00000000000005` at
  identity; d=3,d=4 structured min≥1; w2/w4/w5 general d=1,2,3 L-BFGS min=1; no P<1.
  Product of all nonzero σ can be <1 (t=1.1 gadget 0.0441), so top-`⌈7d/2⌉` cutoff essential.
- **Partial theorem (valid):** rank-7 d=2 representations are block-diagonal similar to N7
  (phase-2 classification; spectrum 2×7,0×7); Weyl multiplicative majorization gives
  top-7 product ≥∏|λ_i|=2^7=128≥1. Covers rank-7 d=2 only; rank≥8 d=2 and d≥3 open.
- **Weaker target:** if `∏ top k σ ≥ e^{−d}`, AM–GM gives `G_p(C7)≥(7/2)e^{−2p/7}≥θ` for
  `p≤.18725`, closing entire `p<p*` window. Unproved; no counterexample.
- **G_p window unchanged:** phase-5 `G_p(C7)≥B(p)=2^{p−1}(5+2^p)≥θ` for `p≥p*=.12381820485186351`
  (given Rotfel'd–Thompson pinching; pinching naive violation false positive resolved earlier)
  and block-identity `G_p≥7^p` closes p≥.6162986961. Phase 6 no new p*; only `0<p<p*` open:
  `max(B(p),3.25884)≤G_p(C7)≤3.5·2^p`. No certified sub-theta d-representation / no G_p<θ;
  no new fractional Haemers/Q_H upper<θ; no strict Theta bound. (w3 README old
  `0.123818359375` stale; true `0.12381820485186351`; root correct.)

### Verdict table

| id | object | verdict |
|---|---|---|
| E6-01 | s=u1,n=3 uniform-on-H face counterexample | **VALID REFUTATION of TRMI(1/8) & RENYI(3/2) at endpoint; global minimizer exact+K PSD; only s=u1** |
| E6-02 | scope qualification; s>u1 KKT open; no Theta bound | **VALID SCOPE: TRMI refuted at u1 only; s>u1 KKT boundary open; no Theta bound; EOH not revived** |
| S6-01 | w1/w4 exact rational rho2(Q) interval certs | **VALID RIGOROUS CERTIFICATES; C≥1.304518791>θQ/4; all C≤θQ/4 dead; no H3 n1 F2 separation** |
| S6-02 | Paley13 exact alphas/theta/rho2 dual cert | **VALID RIGOROUS C≥1.444393409 (strongest rigorous); alphas independently MILP-verified** |
| S6-03 | Paley17/29/37 SCS lower bounds | **VALID exact alphas/theta + NUMERICAL C lower bounds; P37 best numeric C≥~2.290852; only P13 exact cert** |
| S6-04 | H3 universal C, no upper/unbounded family | **OPEN / honest negative; rigorous C lower bounds max1.444393; no C upper** |
| S6-05 | Pod S overall / w5 audit | **VALID RIGOROUS LOWER BOUNDS; H3 OPEN; honest; no Theta bound** |
| A6-01 | top-k product conjecture | **OPEN / honest negative: unproved, no counterexample, no subtheta matrix** |
| A6-02 | partial proof rank-7 d=2 top-7 product≥128 | **VALID PARTIAL THEOREM (rank7 d2 only)** |
| A6-03 | weaker exponential product target ≥e^{-d} | **CONDITIONAL/UNPROVED target** (would close p<p*) |
| A6-04 | G_p B(p)/p* window unchanged | **PRIOR/VALID phase5 threshold; minor stale w3 note; p<p* open** |
| A6-05 | no subtheta matrix / no fractional Haemers upper / no G_p<θ | **VALID NEGATIVE/OPEN** |
| A6-06 | Pod A overall | **OPEN / honest negative; no complete proof; no Theta bound** |
| ALL6-01 | FINAL | **NO complete proof; TRMI(1/8)&RENYI(3/2) REFUTED at s=u1 endpoint only; H3/G_p open; no Theta bound** |

## 1. Independent receipts (`outputs/`)

| check | result | artifact |
|---|---|---|
| s=u1,n=3 face counterexample exact K identity + entropy | PASS: Wp=m1 for all 343 x in Q(u), bad0; p support H=49; μ=.764247963111200495; Δ=.098011545123484064; I_q=3.147748615734456807; TRMI ratio .09341109194701235<1/8, G=−.09943394159635491; D32=3.274085858735496746, RENYI ratio .7184530841448684<1, G_R=−.9218087757718792; global via W_u PSD,R3 PSD,p∈ker R3 | `outputs/audit_face_counterexample.out` |
| w1/w4 exact rho2(Q) certs & H3 C bounds | PASS arithmetic: w1 U1=4.062881587604917 ALL_PASS true, C≥1.272187>5/4; w4 U2=4.012217591308461, dual 200001/50000+residual .0121975913, 25 blocks PSD, C≥1.3045187909715739>θQ/4 by .000330102786; target sqrt(21/(θQ/4))=4.012725324745; 4C≥5.218075164>θQ | `outputs/audit_rho2_certs.out` |
| Paley13 alphas + dual cert | PASS independent MILP α(P13)=3, α(P13²)=13; w2 rho2(P13)≤3.000053 exact LDL true ⇒ C≥1.444393408759857; P37 numeric R≈2.290852 | `outputs/audit_paley13.out` + Pod S reports |
| G_p thresholds/pinching | PASS log_7θ=.6162986960946103; p*=.12381820485186334; truncated pinching max≤.99999924 (naive tiny-singular-value artifact); no true violation | `outputs/audit_gp.out` |

## 2. Audit details

1. **Counterexample verification (E6-01).** I implemented exact field arithmetic in
   `Q[u]/(u^3−2u^2−u+1)` from scratch and verified the polynomial identity for **every**
   one of the 343 states, not just numerically. PSD/global argument is exact: `W_u PSD`
   because `u=1/(2cos(pi/7))` makes its minimum eigenvalue 0; `R_3=W_u^{⊗3}−θ^{−3}J_3 PSD`
   because the rank-one subtraction removes exactly the constant Fourier mode and leaves
   zero on it while `W^{⊗3}` is PSD elsewhere. `J_3 p=1`, `Wp=θ^{−3}1` ⇒ `R_3p=0`; for
   any `q∈Δ`, `q^T R_3q≥0` gives `q^T W^{⊗3}q≥θ^{−3}`. This is a complete proof of global
   minimality at `s=u1`; no numerical solver is involved. Entropies use the exact rational
   `p` and algebraic `m`; values far from thresholds (.0934 vs .125; .718 vs 1).
2. **Only at s=u1; no overclaim at s>u1.** The identity is special to the boundary where
   `W_u` is PSD with kernel; for s>u1 W_s is not PSD and this p is not a stationary point.
   Pod E w5 classifies KKT boundary s>u1 as open; w2 receipts 72/73 support "no s>u1
   counterexample". No Theta bound follows; TRMI conditional bound is now vacuous.
3. **Exact rational certificates S6-01/S6-02.** w1's `03_verify_certificate.json` initially
   mismatched after a regeneration, but the regenerated 15:30 version re-verifies all
   residuals (`ALL_PASS:true`, recomputed=stored, trig & exact LDL PD true); w5 independently
   verifies w1 PASS. w4's independent cert has exact rational Z numerators D=1e5, diagonal
   shift 2, exact PDP on all 25 blocks, exact residual intervals; w4's independent verifier
   reports verified true and w5 audit confirms LDL true; I recomputed exact U2/residual/target
   arithmetic. w4's theorem only states C≤5/4 contradiction, but its U2 also lies below
   `sqrt(21/(θQ/4))`, so the audit notes the stronger rigorous consequence C≥1.304518791>θQ/4
   (lead corollaries also records this). No upper bound C; H3 with larger C open.
4. **Paley13 rigorous vs Paley37 numerical.** Paley13 exact alphas/theta are certified by
   explicit witness + theta sandwich (w5) and my independent MILP; w2 exact rational dual
   gives rho2(P13)≤3.000053. Paley37's R≈2.290852 is SCS numeric only (rho2≈4.018855);
   Paley17/29 likewise SCS. No exact cert for P17/29/37; no unbounded family.
5. **Pod A top-k conjecture.** All phase-6 numerical tests give top-k product ≥1 and
   minimizations converge to identity (product1); no counterexample. Only rank-7 d=2
   partial theorem (Weyl) is proved; rank≥8 d=2, d≥3, weaker e^{−d} remain open. No
   subtheta d-representation or G_p<θ found; G_p lower-bound window p≥p* unchanged.
6. **No finite-only Theta claim anywhere; corridor unchanged.**

## 3. Coverage
Polled phase6 dirs 15:26–15:35 EST. Pod S: w1-w5 outputs/certs, w5 consolidated audit PASS,
lead phase6_corollaries; root `PHASE6_RESULTS` not yet present at 15:34 cutoff. Pod A:
PHASE6_RESULTS 15:30 read, workers w1,w3,w4,w5 outputs. Pod E/V-w2: phase6 face receipts
70–73 and w5 harness exact counterexample read. Anything later not audited.
