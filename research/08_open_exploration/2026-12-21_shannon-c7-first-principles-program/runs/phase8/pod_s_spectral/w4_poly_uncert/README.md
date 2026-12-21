# Phase 8 / W4 — entropy floor at u1: polynomial/uncertainty/Rényi-2 attempts

**Worker:** `c7-pod-s/c7-s-w4` (task-89, tree-6be26c8968d658d3)
**Date:** 2026-12-21
**Write scope:** `runs/phase8/pod_s_spectral/w4_poly_uncert/` only. Prior dirs read-only.

## 0. Bottom line

Target: prove (or refute) `H(p) ≥ (2/3)n log7` for all
`p ∈ P_n := ker R_n ∩ Δ` at `s=u1`, equivalently `p≥0, sum p=1`,
`\hat p(ξ)=0` for `ξ ∈ B^n\{0}`, `B={0,±1,±2}`. **No proof and no
counterexample obtained.** The clean sufficient target is the **Rényi-2 /
collision bound**
`||p||_2² ≤ 7^{-2n/3}` (⇔ `H_2 ≥ (2/3)n log7`); since `H ≥ H_2`, this implies
the entropy floor and then `Δ≥0.0980115451`,
`R=nΔ/I_q ≥0.0817265571 >1/16` on the u1 face. Equality at `n=3` hyperplane
`p_H`: `||p_H||²=1/49=7^{-2}`, `H=H_2=2log7`.

Findings:
1. **Computational evidence against a counterexample n≤3.** LP vertex samples
   of `P_n` and concave Frank-Wolfe entropy minimization:
   - n=2: sampled min `H=2.846534` (>floor `2.594547`), max `||p||²=0.063173`
     (<bound `.074680`), min support 21; exact p₂ point attains sampled min.
   - n=3: random vertices have `H≥~4.43`; structured LP/Frank-Wolfe minimization
     reaches `p_H` with `H=3.891820=2log7` and `||p||²=1/49` exactly; no point
     below.
   - n=1: exact vertices min `H=1.527638` (>1.297273), max `||p||²=.230851`
     (<.273276).
   - Known phase-6/7 points `p1,p2,p1⊗p2,p_H` all satisfy; products of face points
     stay in `P_n` and have additive entropy, with min n=1 margin large.
2. **Linear relaxations are strictly too weak.** On `P_n`:
   - max atom LP `max p_0 = θ^{-n}` (n=1,2,3: `.3014166,.0908520,.0273843`),
     above `7^{-2n/3}` (`.2732759,.0746797,.0204082`);
   - the even positive-definite autocorrelation relaxation
     (`r≥0, sum r=1`, Fourier supported in `Z={0}∪{ξ: some ξ_i∈{±3}}`,
     `\hat r≥0`) also has max `r_0 = θ^{-n}`. So both linear relaxations miss
     the collision bound; the proof must use that `r=p*p̃` is an autocorrelation
     of a probability `p∈P_n` (quadratic/factorization structure) or entropy.
3. **Polynomial method covers only linear codes (prior Phase 7).** If `K≤F7^n`
   is linear and every nonzero codeword hits `{3,4}`, Alon–Füredi gives
   `dim K≤n/3`; uniform `p` on `K^⊥` gives `H=H_2≥(2/3)n log7` with equality for
   direct sums of the n=3 hyperplane block. Nonlinear extreme points exist
   (e.g. n=2 p₂ support21 nonuniform), so the linear-code method does not
   exhaust `P_n`. Extreme points of `P_n` have support `≤5^n` (constraint rank
   `5^n`) and the entropy minimum is attained at an extreme point.
4. **Uncertainty / marginal obstructions.** Every subset marginal of `p∈P_n`
   lies in `P_|S|`, and products of `P_1` points lie in `P_n`; but entropy is
   subadditive (not superadditive), so marginals do not yield the sum floor.
   Max-atom uncertainty only gives `H≥n logθ=1.199n` (deficit `.0982n` from
   target). The naive entropy-vs-support Fourier uncertainty gives only
   `H≥nlog7−log|Z|` (almost 0 since `|Z|=7^n−5^n+1`). Rényi-2 uncertainty
   `H_2(p)+H_2(π)≥nlog7` (π normalized spectral distribution) matches equality
   at `p_H`, but `H_2(π)` can exceed `(1/3)nlog7` on non-hyperplane points
   (e.g. n=1 vertices have Fourier support `{0,±3}`, size 3), so it is not
   enough alone.
5. **Consequence if collision bound proved:** on the u1 face
   `m=θ^{-n}`, `nΔ=H−nlogθ`,
   `I_q/n=logθ+Λlog u1 ≤ logθ`; `H≥(2/3)nlog7` gives
   `Δ≥(2/3)log7−logθ=0.0980115451` and
   `R≥0.0817265571>1/16`. This would prove TRMI(1/16) at u1 and improve the
   Phase-7 face constant; `s>u1` global minimizers would still need separate
   work.

**No finite-only `Theta(C7)` claim is made.**

## 1. Exact reformulation and sufficient collision lemma

At `s=u1`, `W_{u1}=θ^{-1}J+R`, `R⪰0`, `R1=0`; `p∈ker R_n∩Δ` iff
`W_{u1}^{⊗n}p=θ^{-n}1`. In Fourier, `\hat p(0)=1` and `\hat p(ξ)=0` for
`ξ∈B^n\{0}`, `B=F7\{±3}`.

- `H(p)≥H_2(p)=−log||p||²`.
- Therefore **`||p||²≤7^{-2n/3}` ⇒ `H(p)≥(2/3)nlog7`**.
- Equality at `n=3` for `p_H` uniform on `H={x0+2x1+3x2=0}`:
  `||p_H||²=1/49=7^{-2}` and `H=log49=2log7`.
- This is stronger than needed for `H≥(17/16)L_n` (at `u1` `L_n=nlogθ`);
  `H≥(2/3)nlog7` implies `R≥0.0817265571` vs `1/16=.0625`.

## 2. Computational probes (scripts/outputs)

Script [01_face_vertex_search.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase8/pod_s_spectral/w4_poly_uncert/scripts/01_face_vertex_search.py>)
samples LP vertices of `P_n` (random linear objectives) and runs concave
Frank-Wolfe entropy minimization from uniform, `p_H`, and random starts:

| n | sampled min H | floor `(2/3)nlog7` | sampled max ‖p‖² | bound `7^{-2n/3}` |
|---|---:|---:|---:|---:|
| 1 (known exact) | 1.5276378 | 1.2972734 | 0.2308510 | 0.2732759 |
| 2 | 2.8465343 | 2.5945469 | 0.0631732 | 0.0746797 |
| 3 | 3.8918203 (`p_H`) | 3.8918203 | 0.0204082 (`1/49`) | 0.0204082 |

Random n=3 vertices have `H≈4.43–4.56`; the structured `p_H` is the minimum
found. Frank-Wolfe from uniform/random starts converges to vertices with
`H>4.5`, while the start at `p_H` stays at `H=2log7`; no violation.
Output: [01_face_vertex_search.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase8/pod_s_spectral/w4_poly_uncert/outputs/01_face_vertex_search.json>).

Script [02_collision_relaxations.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase8/pod_s_spectral/w4_poly_uncert/scripts/02_collision_relaxations.py>)
computes the LP relaxations:

| n | max atom LP | autocorr LP max r0 | target `7^{-2n/3}` |
|---|---:|---:|---:|
| 1 | 0.3014166092 | 0.3014166092 | 0.2732758833 |
| 2 | 0.0908519723 | 0.0908519723 | 0.0746797084 |
| 3 | 0.0273842934 | 0.0273842934 | 0.0204081633 |

Both equal `θ^{-n}`, strictly above the collision target: the linear
relaxations do **not** prove the bound. The missing ingredient is the
autocorrelation factorization `r=p*p̃` (or entropy itself).
Output: [02_collision_relaxations.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase8/pod_s_spectral/w4_poly_uncert/outputs/02_collision_relaxations.json>).

## 3. Polynomial/uncertainty attempts and obstructions

- **Linear-code Alon–Füredi (Phase 7):** verified/proved `dim K≤n/3`, direct
  sums attain equality; yields H/ H2 floors for linear K^⊥ uniform points and
  ratio lower bound `.0817265571` (attains `.0934111` for the n=3 block).
- **Nonlinear extreme points:** exist (n=2 p₂ support21 nonuniform; n=3 random
  vertices support up to125 with H≈4.5); support bound at most `5^n` only.
- **Max-atom / Linf entropy:** `p_x≤θ^{-n}` gives only `H≥nlogθ=1.199n`,
  deficit `.0982n`; max-atom LP is sharp at `θ^{-n}` hence cannot yield target.
- **Autocorrelation/Delsarte LP:** even positive-definite relaxation with
  Fourier support in `Z` has max `r0=θ^{-n}`, not `7^{-2n/3}`; linear positive
  definiteness alone insufficient.
- **Uncertainty:** `H(p)+H(π)≥nlog7` is compatible with equality at p_H but
  cannot alone give `H≥(2/3)nlog7` because `H(π)` can be larger than
  `(1/3)nlog7` (n=1 p1 has Fourier support size 3, `Hπ=log3≈1.099 > .649`).
- **Marginals/products:** every marginal in `P_|S|`; products in `P_n` with
  additive entropy, but entropy subadditivity gives upper not lower bounds.
- **Why global optimality/s>u1 is separate:** all statements here are at
  `u1`; for `s>u1` global minimizers are not in `ker R_n∩Δ`.

## 4. Files

`README.md`, `submission.md`;
scripts: [01_face_vertex_search.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase8/pod_s_spectral/w4_poly_uncert/scripts/01_face_vertex_search.py>),
[02_collision_relaxations.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase8/pod_s_spectral/w4_poly_uncert/scripts/02_collision_relaxations.py>);
outputs: [01_face_vertex_search.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase8/pod_s_spectral/w4_poly_uncert/outputs/01_face_vertex_search.json>),
[02_collision_relaxations.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase8/pod_s_spectral/w4_poly_uncert/outputs/02_collision_relaxations.json>).

Run from this directory:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_face_vertex_search.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_collision_relaxations.py
```

All prior dirs read-only; no git/installs/pycache/protected paths.
