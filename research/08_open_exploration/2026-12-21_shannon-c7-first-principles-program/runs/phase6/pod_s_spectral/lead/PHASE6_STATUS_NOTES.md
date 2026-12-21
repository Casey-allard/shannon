# Phase 6 lead status notes — H3 C≤5/4 rigorously refuted

Pod `c7-pod-s`, task-80, tree-6be26c8968d658d3. Target: exact rational/interval
certificate `ρ₂(Q)<4.0987803` to refute H3 C≤5/4; general finite H3 constant;
Paley13 audit. Inputs read-only.

## 1. Two independent rigorous certificates

- **w1:** `ρ₂(Q) ≤ U₁ = 6750619937254401339278936914885698946979039 /
  1661534994731144841129758825350430720000000 = 4.0628815876049171...`.
  All 25 rational dual blocks strictly PD over Q by exact Fraction LDL^T;
  coefficients symbolic in `{1,cos(kθ),sin(kθ)}`; rational enclosures of
  `cos(2πk/7)` via 120 bisection steps on `8c³+4c²−4c−1=0` (width 7.5e-39);
  exact Fraction interval residuals; `U₁=D_hi+Σ|r_v|`; verify script ALL_PASS.
- **w4:** `ρ₂(Q) ≤ U₂ = 200610879565423044961/50000000000000000000 =
  4.0122175913084609...`. Independent rebuild, rational blocks
  `Z=N/100000+2/100000 I`, exact LDL all 589 pivots positive, dual objective
  exactly 4.00002, residual ≤0.0121975913, U₂ reproduced independently.
- **Audits:** Pod V `c7-v-w1` passed both; w5 audit pass=True,
  discrepancies=[] (w5 re-derived w1 cert fully; w4 exact LDL/U). Lead exact
  arithmetic in `scripts/phase6_corollaries.py` / outputs.

## 2. Exact consequences

- Q² 21-set: α(Q²)≥21 (21 points, 210 pairs, 0 conflicts; all members + Pod V).
- If H3 C≤5/4: `21 ≤ α(Q²) ≤ ρ₂(Q²) ≤ (5/4)ρ₂(Q)² ≤ (5/4)U₁² =
  20.6337584936 < 21` (or U₂: 20.1223625 < 21). Contradiction.
  **H3 with any C≤5/4 is rigorously FALSE.** Exact rational
  `C ≥ 21/U₁² = 1.272187033114287 > 5/4`.
- From sharper U₂: `C ≥ 21/U₂² = 1.3045187909715739 > θ(Q)/4 =
  1.3041886881851337` (margin 0.0003301). Since ρ₂(Q)≥4,
  `Cρ₂(Q) ≥ 4C ≥ 5.21807516 > θ(Q)=5.21675475`. Thus **no H3 constant can
  give F₂(Q)≤Cρ₂(Q)<θ(Q) from the n=1 bound**. The Phase-4 conditional route
  is rigorously dead for every H3 constant. H3 with larger C is OPEN; this
  does not rule out F₂(Q)<θ(Q) via n≥2 bounds.

## 3. Paley13 (w2, w5)

- P13=Cay(F13, QR {1,3,4,9,10,12}); α=3 exact; θ=√13 exact; α(P13²)=13
  exact (13-set 156 pairs 0 conflicts; theta² sandwich; HiGHS optimal; w5
  independent witness 78 pairs 0 conflicts).
- w2 rational LDL dual: `ρ₂(P13) ≤ 3000053/1000000 = 3.000053` exact
  (`exact_LDL_ok=true`, zero rational stationarity residual, δ=1e-6).
  Caveat: rational matrices not persisted, so w5 did not independently re-run
  the 53×53 LDL; w5 verified α/θ/witness.
- Rigorous `R(P13,P13) ≥ 13/(3.000053)² = 13000000000000/9000318002809 =
  1.4443934087598571`. Exact certified `C ≥ 1.4443934`.

## 4. Paley family/numeric best (w3)

- Theorem: `Θ(P_q)=θ(P_q)=√q` for prime q≡1 mod4 (line codes + theta
  sandwich ⇒ α(P_q²)=ρ₂(P_q²)=q exact).
- Numeric SCS: ρ₂(P17)=3.000000000008, P29=4.003817240, P37=4.018854971;
  R=17/9=1.888889, 1.809046, 2.290852; conservative caps: P37 with ρ₂≤4.02
  gives ≥2.289547. **P17/P29/P37 not rational-certified**; only P13.
- α=2/Mycielski: α(G²)≤R(3,3)−1=5, M_k attain5 with ρ₂=2 ⇒ R=5/4 at n=2;
  higher powers open (multicolor Ramsey); sup Θ(α≤2) finite known open.
- Universal finite H3 OPEN: no proof/no unbounded family; Paley conditional
  falsifier if ρ₂(P_q)=o(√q) (numeric ratios .832,.728,.743,.661 not proof).

## 5. No Θ claim

Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no
finite-only value is a Θ bound. F₂(Q)∈[√21, θ(Q)] remains open; n=1 H3 dead.
