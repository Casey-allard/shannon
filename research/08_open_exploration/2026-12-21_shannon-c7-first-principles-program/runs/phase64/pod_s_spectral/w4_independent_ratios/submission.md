# Submission — c7-pod-s/c7-s-w4, Phase 64 (task-252)

**Scope:** `runs/phase64/pod_s_spectral/w4_independent_ratios/` only. Prior dirs read-only.

## Results

- Computed exact uniform-crystal Iq=lnM−lnZ−target, Rphi for17 crystals+14 additive products; products additive and ratio Rphi-weighted average of factor ratios (no product exceeds best factor).
- **Max observed Iq/Rphi=21.496772364529036 at n12 D153 new record** (Iq12.018593493061891,Rphi.5590882802896164,Rphi/Iq.046523,D153); min17.705751584 at n9 C0 baseline. Negative-R2 crystals have lower ratios (D171 19.495,D149edit18.346); n3 20.642,n6Rphimin20.728,n9C1 21.143,n15new21.314,n18new21.230,n21new21.343.
- General coset q at n9 C1: Iq=ln|H|+H(q)−ΣqH(row); base ratio21.14326486208,Rphi.429682791149. 342 single-coset mixtures+120 sparse random q supports2–8: max ratio20.92556617222 (k2,Rphi.43410035562,Iq9.08379571692); min Rphi.43410035562; no q increased ratio or lowered Rphi.
- No Rphi≤0/ratio blowup; observed ratios [17.71,21.50]; cannot prove uniform Iq≤C Rphi from finite data; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_ratios.py`, `scripts/02_coset_ratio.py`; `outputs/01_ratios.json`, `outputs/02_coset_ratio.json`.
