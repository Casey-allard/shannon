# Lead submission — `pod2-vrana`: exact invariants and the Species-2 gate-feasibility polytope

**Agent:** `pod2-vrana` (Pod 2 lead)
**Script:** `script.py` · **Output:** `output.json` · **Status:** numerical (LP/SDP) + exact closed-form invariants; **not a candidate spectral point**.

## What was computed

1. **Exact table of the nine Species-2 gate graphs** (`Kbar_2, Kbar_3, Kbar_4, C5, C7, Cbar7, C5_sq, C7_sq, C7_x_Cbar7`): vertices, edges, α, ω, fractional clique cover χ̄_f=n/ω (vertex-transitive), closed-form θ, and an independent CLARABEL θ SDP cross-check. Closed forms:
   - θ(C5)=√5, θ(C7)=7cos(π/7)/(1+cos(π/7))=3.3176672073940954, θ(Cbar7)=7/θ(C7)=1+sec(π/7)=2.109916264174742,
   - θ(C5_sq)=5, θ(C7_sq)=θ(C7)²=11.006915699…, θ(C7⊠Cbar7)=7.
   - SDP residuals against closed forms are all ≤4.2e-8 (49×49 CLARABEL runs ≈0.9 s each).
   - Certified independence numbers used: α(C5)=2, α(C7)=3, α(Cbar7)=2, α(C5²)=5, α(C7²)=10, α(C7⊠Cbar7)=7. (The diagonal {(i,i)} is an independent 7-set in C7⊠Cbar7, matching θ=7.)

2. **Gate-feasibility LP in log-values u_G=ln φ(G).** Constraints: Gate-1 validity on Kbar_m and on the certified α's; exact co-homomorphism monotonicity Cbar7 ≤ C5 ≤ C7 (from the minimal-poset relations); strong-product submultiplicativity on the three required products; Gate 2 (φ(C5)≥√5); Gate 3 with strictness margin 1e-9; complement duality φ(C7)φ(Cbar7)≥7; and the true universal upper bounds from χ̄_f (the maximum spectral point): φ(C5)≤2.5, φ(C7)≤3.5, φ(Cbar7)≤7/3. (Kbar_m equality vs inequality gives identical windows.)

   Feasible windows (with Kbar_m free or pinned):

   | quantity | min | max |
   |---|---:|---:|
   | φ(C5) | 2.2360679775 | 2.5 |
   | φ(C7) | √10 = 3.1622776602 | θ(C7)−3.3e-9 = 3.3176672041 |
   | φ(Cbar7) | θ(Cbar7)+tiny = 2.1099162663 | 7/3 = 2.3333333333 |
   | φ(C7²) | 10 | θ(C7)² = 11.0069156770 |
   | φ(C7⊠Cbar7) | 7 | 7.7412234762 |

   So the numeric gate plus all exact poset/monotonicity consequences available on these graphs leaves a large window in (φ(C7), φ(Cbar7)): for every x∈[√10, θ(C7)) one may take y∈[max(θ(Cbar7),7/x), 7/3].

3. **Explicit gate-passing LP tuple** (`explicit_gate_feasible_LP_point`): φ=(2,3,4; √5, 3.29, 2.128; 5, 10.5, 7) satisfies all eight numeric checks. It is **not** backed by any graph functional; it only demonstrates that the 60-second numeric gate is necessary, not sufficient. Pod 6 must audit definitions and the full P1–P4/tensor axioms.

## Interpretation (what is and is not proved)

- **Exact/numerical:** the invariant table and SDP residuals; the LP feasible intervals.
- **Not proved:** no new spectral point, no new upper bound on Θ(C7), no candidate entering the pool. The corridor is unchanged: 3.258840066218353 ≤ Θ(C7) ≤ 3.3176672073940954.
- **Why the gate is weak on isolated keys:** submultiplicativity is enforced only for the three listed products; an arbitrary choice of non-product values (e.g. φ(C7²)=10.5) is unconstrained. The real burden is a single graph-functional definition valid on all graphs; all 23 worker mechanisms target that.

## Closest buckets / duplicate note

This is a calibration/audit artifact, closest in language to Buckets 1 (anti-blocking packing), 3 (Lovász/PSD reference values) and 7 (entropy/chain-rule reference χ̄_f). It does not re-propose any closed engine; it quantifies what the numeric Species-2 gate alone enforces and supplies the exact baseline table for Pod 6's audit.

## Falsifier

Any candidate functional whose computed gate values fall outside the LP windows above, or any violation of the certified α/θ/χ̄_f table; or an explicit graph functional that passes all nine keys while differing from these windows (showing an LP constraint was not a true spectral consequence).
