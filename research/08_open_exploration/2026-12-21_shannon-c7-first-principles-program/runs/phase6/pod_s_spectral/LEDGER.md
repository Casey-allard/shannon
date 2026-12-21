# Pod S — Phase 6 LEDGER (task-80, tree-6be26c8968d658d3)

Statuses: PROVED, VERIFIED, NUMERICAL, FALSIFIED, OPEN, CONDITIONAL, KILLED.
All writes under `runs/phase6/pod_s_spectral/`.

| # | Item | Status | Evidence / reason |
| --- | --- | --- | --- |
| T1 | **w1 rigorous ρ₂(Q) upper U₁** | **PROVED/VERIFIED** | U₁=6750619937254401339278936914885698946979039/1661534994731144841129758825350430720000000=4.0628815876049171...<4.0987803; 25 rational blocks Z=Zint/100000+10/100000 I strictly PD over Q via exact Fraction LDL (all pivots>0); cos(2πk/7) rational intervals 120 bisection on 8c³+4c²−4c−1=0 width 7.5e-39; exact Fraction interval residuals; U=D_hi+Σ|r|; verify ALL_PASS true; Pod V + w5 audit PASS. |
| T2 | **w4 independent rigorous ρ₂(Q) upper U₂** | **PROVED/VERIFIED** | U₂=200610879565423044961/50000000000000000000=4.0122175913084609...; independent 25-block rebuild; rational dual Z=N/100000+2/100000 I; exact LDL all 589 pivots positive; exact objective 200001/50000; residual upper 609879565423044961/50000000000000000000=0.0121975913; U₂=4.012217591308461; w5 audit + Pod V PASS. |
| T3 | **H3 with C≤5/4 FALSE** | **PROVED (rigorous)** | α(Q²)≥21 exact (21-set 210 pairs 0 conflicts). If H3 C≤5/4: 21≤α(Q²)≤ρ₂(Q²)≤(5/4)ρ₂(Q)²≤(5/4)U₁²=20.63375849<21 (or (5/4)U₂²=20.12236250<21), contradiction. Exact C≥21/U₁²=1.2721870331>5/4. Phase-5 caveat removed. |
| T4 | **H3 cannot yield F₂(Q)<θ(Q) via n=1** | **PROVED (rigorous, w4 U₂)** | C≥21/U₂²=1.3045187909715739>θ(Q)/4=1.3041886881851337; ρ₂(Q)≥4 ⇒ Cρ₂(Q)≥4C=5.21807516>θ(Q)=5.21675475. So F₂(Q)≤Cρ₂(Q) cannot be <θ(Q) for any H3 constant. Phase-4 conditional route rigorously dead (larger C still open). |
| T5 | **Paley13 α,θ,α(P13²),ρ₂ cert** | **PROVED/VERIFIED** | Paley(13)=Cay(F13,QR {1,3,4,9,10,12}); α=3 exact (triple [0,2,7], all 715 4-subsets have edge; w5 BnB 15 nodes); θ=√13 exact (VT+self-complementary+Lovasz); α(P13²)=13 exact (w2 13-set 156 pairs 0 conflicts + theta² sandwich + HiGHS status0 81s; w5 independent 13-set witness 78 pairs 0 conflicts); ρ₂(P13)≤3000053/1000000 exact rational LDL dual (w2: 53 pivots, zero rational stationarity residual, δ=1e-6, |μ|≤1). Rigorous R≥13/(3.000053)²=13000000000000/9000318002809=1.4443934087598571. |
| T6 | Paley theorem Θ(P_q)=θ(P_q)=√q | PROVED (w3) | for prime q≡1 mod4; self-complementary+VT ⇒ θ=√q; non-square-slope line codes size q independent in P_q² ⇒ q≤α(P_q²)≤θ²=q; hence α(P_q²)=ρ₂(P_q²)=q exact. Line codes conflict-free q=13,17,29,37. |
| T7 | Paley17/29/37 numeric R | NUMERICAL (unaudited cert) | invariant SCS: ρ₂(P17)=3.000000000008, P29=4.003817240, P37=4.018854971; R=17/9≈1.888889, 29/4.003817²≈1.809046, 37/4.018855²≈2.290852; conservative caps P37 ρ₂≤4.02 gives ≥2.289547; Θ/ρ₂ P37=1.51356. Not rational-certified (only P13 is). |
| T8 | Best rigorous C lower bound | VERIFIED | max exact: C≥1.4443934088 (Paley13); C≥5/4 (C5²); C≥21/U₂²=1.30451879 (Q², w4) and ≥21/U₁²=1.2721870. Numeric best: Paley37 2.290852 pending cert. |
| T9 | General universal finite H3 constant | **OPEN** | no proof/no unbounded family; only size-dependent bound R≤min(|G|/ρ₂(G),|H|/ρ₂(H)) (Phase5). Necessary C≥sup_G Θ(G)/ρ₂(G); Paley conditional ρ₂(P_q)=o(√q) ⇒ Θ/ρ₂→∞ (numeric ratios .832,.728,.743,.661 not proof); α=2/Mycielski: α(M_k²)=5, ρ₂=2 ⇒ R=5/4 at n=2; higher powers open (multicolor triangle Ramsey; sup Θ(α≤2) finite? known open). |
| T10 | α=2 vertex-transitive complements | OBSTRUCTION | Clebsch/Hoffman–Singleton/Gewirtz complements: α=2, ρ₂=2 exact (level2≥α; α=2⇒ρ₂=2), α(G²)≤R(3,3)−1=5 so R≤5/4 at n=2; cannot beat Paley37 there. |
| T11 | w5 audit | PASS | verify_phase6_audit.json pass=True discrepancies=[]: exact LDL/trig/residual/U/w4 cert; Paley13 witness/alpha; H3 correction; anchors; Pod V audit accepted both rho2 certs. |
| T12 | Θ(C7) / Θ(Q) new bounds | NONE | corridor unchanged 3.2588407547461085≤Θ(C7)≤3.3176672073940954; no finite-only claim; F₂(Q)∈[√21,θ(Q)] open. |

## One-line Phase-6 outcome
Both exact rational/interval certificates (w1 U₁=4.06288159, w4 U₂=4.01221759)
are audited; H3 with C≤5/4 is rigorously FALSE, and (from U₂) no H3 constant
can make F₂(Q)≤Cρ₂(Q)<θ(Q) at n=1. Paley13 audit gives rigorous C≥1.4443934;
Paley37 numeric C≥2.29085 (pending cert). Universal finite H3 open; corridor
unchanged.
