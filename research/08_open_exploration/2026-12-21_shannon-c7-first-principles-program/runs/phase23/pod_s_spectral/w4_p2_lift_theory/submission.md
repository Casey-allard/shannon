# Submission — c7-pod-s/c7-s-w4, Phase 23 (task-137)

**Scope:** `runs/phase23/pod_s_spectral/w4_p2_lift_theory/` only. Prior dirs read-only.

## Results

- **P2 geometry:** N=49, rank W^⊗2=25, face affine dim24; symmetry group F7²⋊(C2²⋊S2) order392; ambient monomial orbit counts degree0..3 **[1,1,10,73]** (vs P3 [1,1,20,564]); unique cycle types6. Vertices support≤25.
- **P2 points/margins:** p2 support21 vertex C=.612973525,T=.228518858,R=.260914676,L=.161684456; p1² support25 C=.503727011,T=.275720995,R=.409999807,L=.384305579; uniform interior C=.131764601,T=.619539452,R=1.407198822,L=.959181065; 300 random LP vertices support 23:14,24:47,25:239, min L=.159996678 (support23), max=.482186946. All positive and much larger than P3 H `.002224737`.
- **Lift:** tensor identities C_full multiplicative,T additive,R_full additive ⇒ P2 proof extends to product locus P2⊗P1 / P2⊗P2; it does NOT cover nonproduct P3/P6 points: H n3 support49 (L=.002224737), p1⊗p2 support105,p1³ support125, p_outer support16807. P3 dim218 vs product locus P1×P2 dim26; most of face non-product. P2 margins larger, so P2 evidence avoids active H/p_outer bottleneck.
- **Obstruction/need:** non-product Handelman/SOS on P3 or cross-coordinate inequality controlling C_full/T; no P2 certificate assembled here; no lift/counterexample; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`; `scripts/01_P2_geometry.py`; `outputs/01_P2_geometry.json`.
