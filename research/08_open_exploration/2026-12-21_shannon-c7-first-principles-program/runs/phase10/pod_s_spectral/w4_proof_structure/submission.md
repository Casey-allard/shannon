# Submission — c7-pod-s/c7-s-w4, Phase 10 (task-97)

**Scope:** `runs/phase10/pod_s_spectral/w4_proof_structure/` only. Prior dirs read-only.

## Null result (honest proof-structure sprint)

No proof and no counterexample for u1-face collision `||p||²≤7^{-2n/3}` or weaker entropy gap `H≥(17/16)n lnθ`. No finite-only Θ(C7) claim.

## Established/recorded

- Targets: weak `H/n≥(17/16)lnθ=1.27421576` (sufficient weak collision `||p||²≤θ^{-17n/16}`); strong `H/n≥(2/3)ln7=1.29727343` (sufficient `||p||²≤7^{-2n/3}`).
- Known points all pass: n1 p1 H1.527638, L1.199262, coll .230851<.273276; n2 p2 H2.846534,L2.398524,coll .063173<.074680; n3 p_H H=2ln7=3.891820, coll=1/49 target equality; minimum H−(17/16)L margin at p_H is +.069173.
- **Max-atom alone cannot yield gap:** `p_x≤θ^{-n}` gives only nlnθ; distribution with θ^n atoms at θ^{-n} plus infinitesimal tail has H→nlnθ. Need tail/second-moment/collision or `W^⊗n p=θ^{-n}1` structure.
- Entropy min at vertex; vertices support≤5^n; nonlinear vertices exist (n2 p2 support21 nonuniform), so Alon–Füredi linear-code dimK≤n/3 not exhaustive. Known minimal supports n1=5,n2=21,n3=49; no proved structural lower bound sufficient with max-atom.
- `W^⊗n p=θ^{-n}1` ⇒ `||p||²=θ^{-n}−offdiag_energy`; no Cauchy/spectral bound found (W kills zero modes).
- Phase-9 prior relaxations n2: level1 moment SDP .0908520328, PD-autocorrelation LP .0908519723, pair-mass majorization .0907952843, all > target .0746797084 and near max-atom θ^{-n}=.0908519723; not enough. Naive degree-2 PSD-multiplier SOS impossible (ker A negative quadratic). No higher-degree copositive/SOS certificate found; Phase9 lead reports degree-2 S+N n2 infeasible at target (.07468), relaxed optimum ~θ^{-n}.
- n=1 collision bound proved analytically: `||p||²≤(1+2u1²)/7=.2308510081<7^{-2/3}`.

## Missing lemma

Prove weak collision `||p||₂²≤θ^{-17n/16}` or strong `||p||₂²≤7^{-2n/3}` (or entropy gap directly) for n≥2 via copositive/higher-degree SOS, nonlinear support/entropy inequality, or extreme-point structure. Counterexample search n≤3 none.

## Files

`README.md`, `submission.md`; `scripts/01_proof_structure.py`; `outputs/01_proof_structure.json`.
