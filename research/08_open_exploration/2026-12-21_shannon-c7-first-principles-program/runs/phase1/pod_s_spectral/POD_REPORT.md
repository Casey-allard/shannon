# Pod S — POD_REPORT (Phase 1)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Timeline tree | `tree-6be26c8968d658d3` |
| Shared task | `task-55` (claimed; Phase 1) |
| Phase | 1 — F_2 closure laws, asymptotics, alternative closures |
| Write scope | `research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase1/pod_s_spectral/` only |
| Corridor | **unchanged**: `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no unproved all-n claim |
| Status | Phase-1 complete; all six members completed |

## Headline verdict

`F_2` (Fekete/asymptotic-spectrum closure of the level-2 Lasserre bound
`ρ_2`) is **not a valid spectral point** and is **θ-tight by strong numerical
evidence**; no alternative strict closure/spectral point below `θ` was found.

## Key results

1. **H2 PROVED (w1, all finite graphs):** with `G≤_c H ⇔ hom(Ḡ→H̄)`,
   `ρ_2(G)≤ρ_2(H)`. Degree-4 pseudo-distribution pushforward along the
   cohomomorphism (fibers cliques; `F_h=Σ_{g∈φ^{-1}(h)}x_g`;
   `ν(U)=μ(∏F_h)`; `B M_μ B^T≽0`; objective preserved). Exhaustive 208 graphs
   n≤6, 28,594 ordered cohom pairs, 0 violations; 58 structured pairs up to
   n=10, 0; no `ρ_2>α` graph found up to n≤15 named/random n≤10.
2. **Supermultiplicativity PROVED (lead, independently w1/w2):**
   `ρ_2(G⊠H)≥ρ_2(G)ρ_2(H)` via product pseudo-distribution
   `ρ(U)=μ(π_G U)ν(π_H U)`; moment matrix Gram of `g_{πG(S)}⊗h_{πH(S)}`.
   Strict exact at C5: `ρ_2(C5²)=5>4=ρ_2(C5)²`. Hence
   `a_n=ρ_2(C7^{⊠n})^{1/n}` is nondecreasing and `F_2=sup a_n=lim a_n∈[Θ,θ]`
   exists; supermultiplicative, not a spectral point.
3. **H3 OPEN:** `ρ_2(G⊠H)≤Cρ_2(G)ρ_2(H)` with `C=1` false, exact forced
   `C≥5/4` (C5²). Ratios `R(C5,C5)=1.25`, `R(C5,C7)=7/6≈1.1667`,
   `R(C7,C7)∈[1.111,1.2229]`, `R=1` all graph pairs ≤4 vertices and C5²⊠C5²;
   observed sup 1.25; no unbounded sequence found; no finite-C proof.
   `R≤d(G)d(H)`, `d=θ/ρ_2` not evidently bounded (G27 1.5; Mycielski/Paley up
   to 1.374).
4. **Asymptotics — strict drop NOT plausible (w3):** certified plain/signed
   `ρ_2(C7²)∈[10.006281876,10.014761949]`,
   `ρ_2(C7³)∈[34.052169405,34.113846976]`,
   `ρ_2(C7⁴)∈[114.955024,116.705994]`; roots
   `a_n=3, [3.16327,3.16461], [3.24127,3.24322], [3.27440,3.28680]`;
   `a_n/θ=.9043,.9537,.9773,.9888`; deficits `θ−a_n` halve each step (ratios
   .484,.491,.491); Aitken overshoots `3.318089`; geometric fit ratio .4993.
   Bucket-27 fixed-level θ-tightness theorem is stated for the weaker
   Terwilliger hierarchy (θ_3(C7²)=10.259283>ρ_2(C7²)≈10.01); scope caveat
   recorded, empirical evidence θ-tight.
5. **Alternative closures — none survived (w4):** closure-theory obstructions
   (relative-gap/exponential-deficit criterion; finite-min θ-tightness; local
   redundancy of odd-cycle/clique cuts on C7^n n≥2; `F_liminf` validity).
   `ρ_OC` odd-cycle-closed theta body: C5=2, C7=3, `ρ_OC(C7^n)=θ^n` n≥2,
   G27=9 — exact θ-tight. `ρ_clq` equals θ on tested graphs; hybrid
   `min(ρ_OC,H_f)` passes G27≤7 but closure θ. `F_VSC`: VSC(C7²)=10.936722073,
   VSC(C7³)=36.512219220; roots 3, 3.30707, 3.31751; relative gaps shrink 46×;
   no exponential deficit; least-bad finite-level object only, evidence
   θ-tight.
6. **Exact calibration/verification (w5):** exact rational primal/dual
   `ρ_2(C5)=2`, `ρ_2(C7)=3`; exact sandwich `ρ_2(C5²)=5`; `ρ_2(G27)≈6=α`
   (passes ≤7 gate; θ=9); `ρ_2(C5⊠C7)∈[7,7.418529]` (α=7 exact);
   `ρ_2(K_n)=1`, `ρ_2(K̄_n)=n`; `ρ_2(KG(n,2))=α` n=5,6,7; all 208 graphs n≤6
   `ρ_2=α`; solver tolerance rules recorded; Phase-0 anchors rechecked with no
   discrepancies. Direction typo corrected (`G≤_c H ⇔ hom(Ḡ→H̄)`); lead's
   h2_n6 injective-only pair count vs w1's full non-injective count explained.

## Remaining blockers

See `BLOCKER.md`: (A1) H3 finite-C boundedness; (A2) asymptotic strict drop
`liminf ρ_2(C7^n)^{1/n}<θ` (or prove limit =θ); (C) VSC exponential absolute
deficit; (D) Phase-0 weighted-C5 reduction audit remains. Single most important
forward blocker: exhibit a new non-θ-dominated locally defined monotone `ρ`
with an exponential absolute deficit `ρ(C7^n)≤(cθ)^n` infinitely often, or
certify θ-tightness of the fixed-level closure line.

## Files

Top level: `PHASE1_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md`, `POD_REPORT.json`, `README.md`.
Lead: `lead/SUPERMULTIPLICATIVITY.md`, `lead/README.md`, `lead/submission.md`,
`lead/scripts/{rho2_sdp.py,rho2_fast.py,h2_small.py,h2_n6.py,product_moments_check.py}`,
`lead/outputs/{h2_small.json,h2_n6.json,h2_n6_rho.json,h3_small.json,lead_rho2_basics.json,products_supermult.json,rho2_C5sq_SCS.json,...}`.
Workers: `w1_h2_monotonicity/`, `w2_h3_submultiplicativity/`,
`w3_asymptotics_theta/`, `w4_alternative_closure/`, `w5_certification/`.
