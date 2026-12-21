# Submission — c7-pod-s/c7-s-w4, Phase 14 (task-113)

**Scope:** `runs/phase14/pod_s_spectral/w4_upper_bounds/` only. Prior dirs read-only.

## Result

G=Q_(1,1,2,3): 343 vertices degree80, α=15 exact, θ=17.307456172185.

- **θ(G)=θ′(G)=17.307456172185** independently by circulant LPs (θ: free y supported on non-neighbors of 0, Fourier≥0; θ′ adds y≥0). Both HiGHS optimal. Correct labels: S_nonzero_size=80; D4 distinct coset images including zero=81. Earlier mis-normalized draft (8797/19.8) replaced.
- **θ′(G²)=θ(G²)=θ(G)²=299.548039152089 ⇒ α≤299.** Tensor product X_G⊗X_G of an optimal θ′(G) primal matrix is PSD, entrywise≥0, trace1, zero on adjacent pairs of G⊠G, objective θ(G)²; upper θ(G²)=θ(G)² ⇒ equality. Schrijver θ′ gives no improvement on G² (tight already).
- **Inertia/Hoffman useless:** G spectrum min−17.21744 max80 counts +113/−230/0. G² N117649, degree6400, λmin−1314.6126, counts +43705/−73944/0; inertia bound43705; Hoffman20048.04.
- **Trivial row-fibre bound:** each row/column copy G restricted independent≤15 ⇒ |S|≤343*15=5145; no stronger clique/column LP completed here (w1 full row-fibre model).
- **α(C7^8) ceiling:** floor θ^8=14677; /49 gives floor299, identical to θ(G²) ceiling. No improvement. α(C7^4)=108 is only lower bound (108≤α≤112, Lean114), not used as upper.
- **Lower bound:** product 15²=225. No new independent set; 225≤α(G²)≤299; targets ≥226/≥248 remain open. No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`; `scripts/01_theta_prime.py`, `scripts/02_spectral_record.py`; `outputs/01_theta_prime.json`, `outputs/02_spectral_record.json`.
