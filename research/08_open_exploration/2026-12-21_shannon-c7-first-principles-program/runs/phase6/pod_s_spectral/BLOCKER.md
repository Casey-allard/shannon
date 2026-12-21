# Pod S — Phase 6 BLOCKER (task-80, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Target: rigorous `ρ₂(Q)<4.0987803` to refute H3 C≤5/4;
general finite H3 constant; Paley13 audit.

## SOLVED in Phase 6

1. **Rigorous `ρ₂(Q)` upper certificates (two independent, Pod V + w5 audited):**
   - w1: `ρ₂(Q) ≤ U₁ = 6750619937254401339278936914885698946979039 /
     1661534994731144841129758825350430720000000 = 4.0628815876049171...`;
     exact Fraction LDL PD for all 25 rational dual blocks; exact rational trig
     intervals; residual/|x|≤1 weak-duality bound; `ALL_PASS true`.
   - w4: `ρ₂(Q) ≤ U₂ = 200610879565423044961/50000000000000000000 =
     4.0122175913084609...`; independent 25-block rebuild, exact LDL all 589
     pivots positive, objective 4.00002 exact, residual 0.0121975913, U₂
     reproduced; w5 audit pass.
2. **H3 with C≤5/4 rigorously FALSE:** verified Q² 21-set `α(Q²)≥21`; if
   H3 C≤5/4 then `21≤ρ₂(Q²)≤(5/4)ρ₂(Q)²≤(5/4)U₁²=20.63376<21` (or U₂:
   20.12236<21). Contradiction. Exact rational `C≥21/U₁²=1.2721870331>5/4`;
   with U₂: `C≥21/U₂²=1.3045187909715739>θ(Q)/4=1.3041886882`, and
   `4C≥5.21807516>θ(Q)=5.21675475`, so **no H3 constant can give
   `F₂(Q)≤Cρ₂(Q)<θ(Q)` via n=1** — Phase-4 conditional route rigorously dead.
3. **Paley13 exact audit (w2; w5 partial independent):**
   α(P13)=3 exact; θ(P13)=√13; α(P13²)=13 exact (13-set witness 156 pairs 0
   conflicts + theta sandwich + MILP optimal); exact rational LDL dual gives
   `ρ₂(P13)≤3000053/1000000=3.000053`; rigorously
   `R(P13,P13)≥13/(3.000053)²=1.4443934087598571` exact rational.
   Hence exact certified `C≥1.4443934` (best rigorous H3 lower bound).
4. **Paley theorem / numeric best (w3):** `Θ(P_q)=θ(P_q)=√q` for Paley prime
   q≡1 mod4 (line code + theta sandwich ⇒ `α(P_q²)=ρ₂(P_q²)=q` exact).
   Numerical SCS `ρ₂`: P17 3.000000000008, P29 4.003817240, P37 4.018854971.
   Numeric `R`: P17 1.888889, P29 1.809046, P37 2.290852 (conservative
   P37≥2.289547 with ρ₂≤4.02). **P17/P29/P37 not yet rational-certified.**

## REMAINING BLOCKERS

- **B1. Universal finite H3 constant:** OPEN. No proof; no unbounded-ratio
  family. Size-dependent bound only `R≤min(|G|/ρ₂(G),|H|/ρ₂(H))`. Necessary
  `C≥sup_G Θ(G)/ρ₂(G)`. Paley conditional falsifier: if `ρ₂(P_q)=o(√q)` then
  `Θ/ρ₂→∞`; numerics ratios 0.832,0.728,0.743,0.661 not proof. α=2/Mycielski
  complements: `α(M_k²)=5`, ρ₂=2 ⇒ R=5/4 at n=2; higher powers open related to
  multicolor triangle Ramsey; `sup{Θ(G):α(G)≤2}<∞` known open.
- **B2. Certify Paley17/29/37 `ρ₂` upper bounds** (rational/interval dual LDL,
  analogous to P13) to promote numeric `C≥2.290852` (P37) to rigorous; then
  P37 is best witness (beats P13 1.4443934).
- **B3. F₂(Q)<θ(Q):** H3 n=1 route rigorously dead (Cρ₂(Q)≥5.218075>θ). Any
  F₂(Q)<θ(Q) proof needs n≥2 direct finite-level/asymptotic control of
  ρ₂(Q^n) (or stronger cancellation), not H3 at n=1. Note `α(Q²)∈[21,22]`
  and numerical ρ₂(Q)≈4 give √21=4.5826≤F₂(Q)≤θ(Q)=5.21675; open.
- **B4. Θ(C7)/Θ(Q) bounds:** untouched; corridor unchanged. Q equality branch
  still conditional on `Θ(Q)=θ(Q)`; no all-n new bound.

## Single most important blocker to carry forward

> **Universal finite H3 constant: prove a universal-loss rounding/conditioning
> from G⊠H level-2 pseudoexpectations to factors, or exhibit a family with
> `Θ(G)/ρ₂(G)→∞` (e.g. certify ρ₂(P_q)=o(√q) along Paley or grow
> α=2/Mycielski powers). H3 C≤5/4 and the n=1 F₂(Q) route are rigorously dead.**
