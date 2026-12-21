# Phase 13 / W4 — general lift equality and structured 2D quotient screen

**Worker:** `c7-pod-s/c7-s-w4` (task-110, tree-6be26c8968d658d3)
**Write scope:** `runs/phase13/pod_s_spectral/w4_lift_2d/` only.

## 0. Bottom line

Generalized the H-invariant lift equality to any dimension-d subspace `H≤F7^m`
with `H∩D_m={0}`. Screened structured `m=6,d=2` quotients: only the direct sum
of two m=3 lines has `θ(Q_H)=θ^6/49=27.21453015`; its known α is 21, ratio
`21/27.21453=.7716`, low. Other structured quotients have α/θ closer to1
(e.g. `K49⊠C7²`: α/θ=10/11.0069=.9085) but their θ is far below the required
`θ^6/49`, so theta-tightness there would not force `Θ(C7)=θ`. No promising
2D quotient found; no proof/counterexample for Theta-tightness.

## 1. General lift equality (proved)

Let `H≤F7^m`, `|H|=7^d`, `H∩D_m={0}`, `D_m={0,±1}^m`, and
`Q_H=Cay(F7^m/H,S)` with `S` the distinct nonzero cosets met by `D_m`.

- Every adjacent pair of cosets has representatives `x,y` with `x−y∈D_m\{0}`.
- Preimage of an independent set in `Q_H^n` under
  `π^n:C7^{mn}→Q_H^n` is independent in `C7^{mn}` (adjacent vertices ⇒ coset
  difference in `S^n` ⇒ adjacent quotient vertices).
- Conversely an `H^n`-invariant independent set in `C7^{mn}` descends: if two
  cosets are adjacent, choose reps `x,y` with `x−y∈D_m^n`; invariance under
  `H^n` gives the edge between the selected representatives.

This does **not** require `π` to be injective. Hence

`α^H(C7^{mn})=|H|^n α(Q_H^n)` and `Θ(C7)^m ≥ |H| Θ(Q_H)`.

Also `θ(Q_H)≤θ(C7)^m/|H|`; if `θ(Q_H)=θ(C7)^m/|H|` and
`Θ(Q_H)=θ(Q_H)`, then

`θ(C7)^m/|H| = Θ(Q_H) ≤ Θ(C7)^m/|H| ≤ θ(C7)^m/|H|`,

so `Θ(C7)=θ(C7)`. Contrapositive: `Θ(C7)<θ(C7)` ⇒ for every such H,
`Θ(Q_H)<Θ(C7)^m/|H| ≤ θ(C7)^m/|H|`; in particular all theta-tight target
quotients have strict inequality. **Necessary target condition:**
`θ(Q_H)` must equal `θ(C7)^m/|H|`; a quotient with smaller theta cannot yield
`Θ(C7)=θ` even if it is theta-tight for its own theta.

## 2. Targets and structured screens

- `m=5,d=1`: target `θ^5/7 = 57.4203797859` (note lead's approximate 57.416;
  exact from θ=3.3176672074 is 57.42038). Example line `H=<1,0,0,0,2>`
  avoids D5; quotient vertices2401, `|S|=189`, degree188 (not theta/alpha
  computed here; no claim).
- `m=6,d=2`: target `θ^6/49 = 27.2145301502 = θ(Q3)^2`,
  `sqrt=5.2167547527`.
  - **Direct sum `H3⊕H3`** with basis
    `(1,2,3,0,0,0),(0,0,0,1,2,3)` (H3=<1,2,3>): H size49,
    H∩D6=0, quotient vertices2401, `|S|=729`, degree728
    `=(26+1)^2−1`; `Q_H=Q3⊠Q3`, theta = target. Known exact
    `α(Q3²)=21` (Phase9), so `α(Q_H)=21`, ratio `21/27.21453=.7716`
    (22 would be .8084). No theta-tightness proof; large gap remains.
  - **`H2⊕H4`**: H2=<1,2> in F7² (Q2=K7, degree6, θ=α=1),
    H4=<0,1,2,3> in F7⁴ (Q4 tight θ=17.30745617, α≥14). H avoids D6,
    vertices2401, `|S|=567`, degree566; `Q=K7⊠Q4`, theta
    `=1*17.30745617=17.307<27.2145`, not target-tight; α lower product14;
    cannot force Θ(C7)=θ.
  - **Block `H4_dim2⊕0²`**: found basis `(1,0,0,2),(1,1,2,0)` in F7⁴;
    H∩D4=0, quotient on F7⁴/H has49 vertices, `|S|=49`, degree48 ⇒ it is
    `K49` (θ=α=1). Embedded in F7⁶ (zero last2): H avoids D6, vertices2401,
    `|S|=441`, degree440; `Q=K49⊠C7²`, θ=1*θ(C7²)=11.0069<27.2145,
    α=α(C7²)=10, **α/θ=10/11.0069=.9085** close to1 but theta far below
    target; not promising for the equality implication.
- No other structured candidate reaches theta target; direct-sum H3⊕H3 is the
  only family found with the correct theta; its finite α/θ is low (.77-.81).
  Exact α(Q_H) for m=6 quotients not computed; theta-tightness open. No
  finite-only Θ(C7) claim.

## 3. Files

- [scripts/01_structured_2d.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase13/pod_s_spectral/w4_lift_2d/scripts/01_structured_2d.py>)
- [outputs/01_structured_2d.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase13/pod_s_spectral/w4_lift_2d/outputs/01_structured_2d.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase13/pod_s_spectral/w4_lift_2d/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
