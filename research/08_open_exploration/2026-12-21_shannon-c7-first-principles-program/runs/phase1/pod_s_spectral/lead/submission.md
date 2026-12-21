# Pod S lead submission — Phase 1 (task-55)

1. Read campaign `PHASE0_SYNTHESIS.md`; claimed task-55; continued exactly the
   same five workers `c7-s-w1..w5` (plus lead = 6) with scopes under
   `runs/phase1/pod_s_spectral/`.
2. Lead results:
   - independent rho_2 implementation; exhaustive n<=6: all 208 unlabeled
     graphs have rho_2=alpha (<=1.33e-7), no genuine H2 violation; corrected
     cohom order direction (`G<=_cH <=> hom(Gbar->Hbar)`).
   - **Proved supermultiplicativity** `rho_2(G boxtimes H) >= rho_2(G)rho_2(H)`
     (product pseudo-distribution; extended moment matrices PSD; moment matrix
     Gram of g_{piG(S)} tensor h_{piH(S)}); consequences: a_n nondecreasing,
     F_2=sup a_n exists by supermultiplicative Fekete, F_2 supermultiplicative
     (not a spectral point), C5 exact strictness 5>4.
   - H3 ratio tests on small products; all <=4-vertex graphs are perfect so
     R=1; observed max R=1.25 (C5,C5).
   - Synthesized H2 proof (w1), H3 ratio/reduction results (w2), asymptotic
     brackets and theta-tight verdict (w3), closure obstructions (w4), exact
     certificates/tolerance rules (w5) into top-level deliverables.
3. Verdict: F_2 is not a valid spectral point; H2 proved; H3 open (C>=5/4);
   strict asymptotic drop `liminf rho_2(C7^n)^{1/n}<theta` not plausible
   (certified a_n: 3, 3.163-3.165, 3.241-3.243, 3.274-3.287; deficits
   halving); no alternative strict closure/spectral point below theta found
   (rho_OC/rho_clq/min theta-tight; VSC least-bad but evidence theta-tight).
   Corridor unchanged; no unproved all-n claim.
