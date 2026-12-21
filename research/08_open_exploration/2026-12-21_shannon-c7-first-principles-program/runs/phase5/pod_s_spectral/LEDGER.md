# Pod S — Phase 5 LEDGER (task-74, tree-6be26c8968d658d3)

Statuses: PROVED, VERIFIED, NUMERICAL, REPORTED-UNAUDITED, FALSIFIED, OPEN,
CONDITIONAL, KILLED. All writes under `runs/phase5/pod_s_spectral/`.

| # | Item | Status | Evidence / reason |
| --- | --- | --- | --- |
| S1 | **Phase-4 conditional C≤5/4 dead** | exact given numerical upper; caveat recorded | Q² 21-set (w1,w2,w4,w5,lead: 21 distinct, 210 pairs, 0 conflicts) ⇒ ρ₂(Q²)≥α(Q²)≥21; H3 at G=H=Q ⇒ C≥21/ρ₂(Q)². With Phase-4 numerical bound ρ₂(Q)≤4.0065661 ⇒ C≥1.30820158>θ(Q)/4=1.3041886882; if ρ₂(Q)=4 ⇒ C≥21/16=1.3125. Rigor: ρ₂(Q) upper is rounded-dual residual (floating cosines), not exact rational PSD; exact disjunction [ρ₂(Q)≥√(21/(5/4))=4.0987803] OR [H3 C≤5/4 fails]. H3 OPEN. |
| S2 | **General size-dependent H3 bound** | **PROVED (w3)** | `ρ₂(G⊠H) ≤ min(|V(G)|/ρ₂(G), |V(H)|/ρ₂(H)) ρ₂(G)ρ₂(H)` via slice marginals ν_v(S)=μ(S×{v}) feasible on G (objective a_v≤ρ₂(G)), η_u(T)=μ({u}×T) feasible on H (b_u≤ρ₂(H)); O=Σa=Σb≤|H|ρ₂(G),|G|ρ₂(H). Corollary C≤min(|G|,|H|); linear in sizes, not universal; tight single-fiber method (K_n→n). |
| S3 | **Necessary condition for constant C** | **PROVED (w3)** | H3 iterated ⇒ ρ₂(G^n)≤C^{n-1}ρ₂(G)^n; α≤ρ₂ ⇒ Θ(G)≤Cρ₂(G) all G ⇒ C≥sup_G Θ(G)/ρ₂(G). Falsifier: family Θ/ρ₂→∞. |
| S4 | **Exact lower bound C≥5/4** | PROVED | ρ₂(C5)=2 exact rational; ρ₂(C5²)=5 exact sandwich (α=5≤ρ₂≤θ=5); C=1 false. |
| S5 | **C≥21/ρ₂(Q)² (Q² 21-set)** | VERIFIED exact premise + numerical upper | α(Q²)≥21 exact verified; ρ₂(Q)≥4 exact; numerical 4≤ρ₂(Q)≤4.0065661 gives C≥1.30820 (conditional21/16=1.3125 if ρ₂(Q)=4). |
| S6 | **Paley13 ratio R=13/9** | REPORTED by w2, NOT independently re-certified | w2: α(P13)=3, ρ₂(P13)=3.00000000006 (SCS), θ(P13)=√13, exact MILP α(P13²)=13, sandwich ρ₂(P13²)=13 ⇒ R=13/9=1.444444; conservative ρ₂(P13)≤3.01 gives C≥1.43486. w4 MILP timed out; w5 audit predates. |
| S7 | Small square census n≤6 | VERIFIED (w1) | all 207 unlabeled graphs 2≤n≤6: exact α(G²) MILP; max α(G²)/α(G)²=1.25; no ratio>1.3125. All 1,326 pairs |V|≤5 max R=1.25. |
| S8 | Structured pairs (w4) | VERIFIED | 45 pairs among C5,C7,C7bar,C9,C11,Petersen,Grötzsch,Grötzsch comp,Paley9: max R=1.25; C5×C7=1.1667, C7×C7=1.1111, others≤1.0418; no R>1.3125. |
| S9 | Named graphs ratios | VERIFIED/numeric | C7 10/9, C9 18/16=1.125, C11 27/25=1.08; Petersen comp 5/4; Grötzsch comp 5/4; Mycielski complements α=2,ρ₂=2,α(M_k²)=5 (exact k≤3, Ramsey R(3,3)-1=5 upper all k) ⇒ R=5/4 constant; Kneser/Paley9/perfect theta-tight R=1. |
| S10 | Exact equality theorem | PROVED (w1) | if θ(G)=ρ₂(G), θ(H)=ρ₂(H) then supermultiplicativity+ρ₂≤θ ⇒ ρ₂(G⊠H)=ρ₂(G)ρ₂(H), R=1 (theta-tight θ=α=ρ₂: perfect, Kneser, C5²). |
| S11 | Dimension/theta comparators | OBSTRUCTION | R≤d(G)d(H), d=θ/ρ₂; d observed 1.5 G27, 1.374 Paley17, 1.345 Paley29, 1.302 Q, Mycielski complements 1.118→1.319; no universal bound on d proved; θ comparison alone cannot give universal C if d unbounded. |
| S12 | Random α=2 complements | NUMERICAL (w1) | n=8,10,12 random complements of triangle-free: α(G²)∈{4,5}; no growth. |
| S13 | Q³ bound | PROVED (weaker) | α(Q³)≥84 ⇒ C≥√(84/ρ₂(Q)³)≥1.1428 (or 1.1456 if rho=4). |
| S14 | Unbounded-ratio family | **NONE FOUND** | no certified family R→∞; Mycielski constant 5/4; random α=2 bounded; Paley13 only 1.4444 reported. |
| S15 | Universal finite C for H3 | **OPEN** | no proof; no unbounded falsifier; best lower bounds exact 5/4, numerical 1.3082, w2-reported 1.4444. |
| S16 | Rigorous exact certificate ρ₂(Q)<4.09878 | OPEN | needed to remove caveat; current upper is numerical rounded dual (PSD 8.24e-6, residual .006556). |
| S17 | Paley13 independent audit | OPEN | α(P13²)=13 MILP witness/dual, ρ₂(P13)≤3.01 exact/interval not independently checked. |
| S18 | F₂(Q) after correction | OPEN/KILLED route | with C≥1.3082 n=1 gives F₂(Q)≤4C≥5.2328>θ(Q)=5.21675; Phase-4 F₂(Q)≤5 route dead; F₂(Q)<θ(Q) would need n≥2 control. |

## One-line Phase-5 outcome
H2 and supermultiplicativity known; H3 with universal constant remains OPEN.
Proved size-dependent H3 bound R≤min(|G|/ρ₂(G),|H|/ρ₂(H)); forced C≥5/4 exact
(C5²), C≥21/ρ₂(Q)² (≈1.3082 numerical / 1.3125 if ρ₂(Q)=4) from Q² 21-set —
numerically killing Phase-4 C≤5/4 route but requiring an exact ρ₂(Q) upper for
full rigor; w2 reports Paley13 R=13/9≈1.4444 (unaudited). No unbounded-ratio
falsifier found. Corridor unchanged.
