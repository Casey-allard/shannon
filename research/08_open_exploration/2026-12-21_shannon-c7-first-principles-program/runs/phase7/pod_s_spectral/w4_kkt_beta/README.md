# Phase 7 / W4 — KKT vs global constants for weak TRMI(beta)

**Worker:** `c7-pod-s/c7-s-w4` (task-85, tree-6be26c8968d658d3)
**Date:** 2026-12-21
**Write scope:** `runs/phase7/pod_s_spectral/w4_kkt_beta/` only. Prior phase dirs read-only.

## 0. Bottom line

1. **KKT stationary class.** For `s in (u1,1]`, `W_s=I+sA(C7)` is invertible
   (eigenvalues `1+2s cos(2πk/7)`, zero only at `s=u1,k=±3`), so the only
   full-support stationary point is uniform (`m=(1+2s)^n/7^n`), with TRMI ratio
   `>=0.8394` on the window. Boundary KKT points include the exact hyperplane family
   `p_H` (uniform on `H={x0+2x1+3x2=0}`, |H|=49,n=3) for every `s in [u1,3/5]`.
2. **Hyperplane family exact.** `m_H(s)=(1+2s³)/49`,
   `E_q[a]=6s³/(1+2s³)`, `Λ=2s³/(1+2s³)`, `nΔ=log(1+2s³)`,
   `I_q=E_q[a] log s + log(49/(1+2s³))`.
   Verified exact KKT at `s=14/25,57/100,29/50,59/100,3/5` with off-support
   slacks `0.0002364,0.0007063,0.0011773,0.0016494,0.0021224` and ratios
   `0.0959062,0.1009607,0.1061538,0.1114829,0.1169449`. At `u1` it is an exact
   global minimizer (stationary, `W^{⊗3}p=θ^{-3}1`, residual `1.4e-17`) with
   ratio **`0.0934110919470124`**. A 401-point grid on `[u1,.6]` confirms KKT
   throughout and ratio increasing from `u1` to `.6`.
3. **KKT constant cap.** The minimum recorded KKT/window ratio is
   **`0.0934110919`** (`p_H` at `u1`, approached as `s→u1+`), strictly below
   `1/8=0.125`. Any KKT-universal TRMI constant on the closed window or on
   `(u1,3/5]` is therefore `<=0.0934110919`. This refutes KKT-only TRMI(1/8) (and
   any `β>0.0934111`), but **does not contradict `β=1/16=0.0625`** (margin
   `0.0309111`). Other recorded window minima: n=1 `0.2915273`, n=2
   `0.1636008`, n=3 scanned `0.1533193`, `p*=.1452883`, S65 `.1371899`, S62
   `.1272978`. Outside-window n=2 global crystals at `s=.70-.95` have ratios
   `.0607058-.0616311 <1/16`; they are outside `[u1,3/5]` and are not a window
   counterexample.
4. **KKT-only proof assessment.** Not logically ruled out for `β=1/16` (or any
   `β<0.0934111`): all known window KKT points satisfy it. But a KKT-only proof
   is blocked by **code-supported KKT points**: if `S` is an independent support
   with covering condition `Σ_{y∈S}s^{a(z,y)}≥1` for all `z`, then `p` uniform on
   `S` is exact KKT with `W_SS=I`, `m=1/|S|`, `Δ=0`, `I_q>0`, so TRMI(β) fails for
   every `β>0`. Averaging gives the necessary size bound
   `|S|≥(7/(1+2s))^n`. At `s=u1` this equals `θ^n`, and `α(C7^n)≤floor(θ^n)<θ^n`
   rules out code KKT at `u1`; for `s>.u1` up to `.6` the threshold drops to
   `3.18^n` and is compatible with known code rates (`Θ_lower=3.2588>threshold`
   for `s≳0.574`), so counting/entropy alone does not exclude them. Outside-window
   crystals show such code KKT do exist above the window. Thus global optimality
   is not formally necessary for a `1/16` theorem, but any KKT-only proof needs a
   nontrivial covering-code/non-crystallinity theorem beyond stationarity algebra;
   no KKT-only proof was found. Global optimality may be the practical route.
5. **Entropy/stationarity bounds.** For every `p`, `H≥L` (since
   `m=p^TWp≥Σp_x²≥e^{-H}`, `L=-log m`), `I_q≤L`, `I_q≤H`,
   `I_q≤n logθ`. Hence `R=(H-L)/I_q ≥ H/L−1`. A clean sufficient KKT lemma is
   **`H ≥ (17/16)L` ⇒ `R ≥ 1/16`**. All known window KKT/global candidates meet
   it; minimum `H/L=1.0817266` at `p_H(u1)`, margin over `17/16` is `0.0192266`.
   No all-KKT proof of this entropy-ratio inequality was obtained.
6. **`s=u1` face.** Verified algebraically/numerically:
   `W_{u1}=θ^{-1}J+R` with `R⪰0`, `rank R=4`, `rank W=5`, `R1=0`; at `u1`,
   stationary = `ker R_n ∩ Δ` = global minimizers, kernel dim `7^n-5^n+1`
   (3,25,219 for n=1,2,3). On the face `m=θ^{-n}`, `nΔ=H(p)-n logθ`, and
   `R=(H/n-logθ)/(logθ+Λ log u1) ≥ (H/n-logθ)/logθ`. The entropy floor
   **`H(p)≥(2/3)n log7`** would give `Δ≥0.0980115451` and
   **`R≥0.0817265571 >1/16`** — a sufficient face lemma, still unproved for
   nonlinear face points. Known face ratios: n=1 vertex .30938, n=2 .20646,
   n=3 p1⊗p2 .24026, uniform .83941, `p_H` **.0934111** (min known). Entropy
   concavity implies convex combinations cannot have `H` below the minimum of
   their components, so mixing code minimizers cannot lower `Δ` below a component
   minimum; no mixture below `1/16` is known. Ratio→0 would require
   `H/n→logθ=1.19926`, far below the linear-subspace `(2/3)log7=1.29727` value;
   open for nonlinear face points.

**No finite-only `Theta(C7)` claim is made.**

## 1. Hyperplane family and exact KKT verification

Script [01_kkt_analysis.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase7/pod_s_spectral/w4_kkt_beta/scripts/01_kkt_analysis.py>)
builds all 343 states of `C7³`, `H={x0+2x1+3x2=0}` (49 states), recomputes the
`W` weight counts and verifies for uniform `p_H`:
- on support `(W_s^{⊗3}p)_x=m_H(s)` identically (weight counts all equal);
- off support `min_z (W_s^{⊗3}p)_z - m_H(s) >0` at the rational s values;
- at `u1`, all 343 states satisfy `W^{⊗3}p=θ^{-3}1`.

The exact formulas `m_H(s)=(1+2s³)/49`, `E_q[a]=6s³/(1+2s³)`,
`nΔ=log(1+2s³)` are derived from `H∩D3={0, ±(1,1,-1)}` (three weight≤1
vectors). Ratios at `s=.56,.57,.58,.59,.6` range `.0959→.1169`, and ratio at
`u1` is `.093411091947`.

Output: [01_kkt_analysis.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase7/pod_s_spectral/w4_kkt_beta/outputs/01_kkt_analysis.json>).

## 2. Entropy/stationarity bounds

Script [02_entropy_stationarity.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase7/pod_s_spectral/w4_kkt_beta/scripts/02_entropy_stationarity.py>)
records the universal inequalities and evaluates `H/L` on known candidates:

| point | H | L | I_q | R | H/L | R lower H/L−1 |
|---|---:|---:|---:|---:|---:|---:|
| p_H s=u1 | 3.891820 | 3.597786 | 3.147749 | 0.093411 | 1.081727 | 0.081727 |
| p_H s=3/5 | 3.891820 | 3.532748 | 3.070437 | 0.116945 | 1.101638 | 0.101638 |
| p* n3 s=.6 | 4.048400 | 3.560029 | — | 0.145288 | 1.137182 | 0.137182 |
| S62 n3 s=.6 | 3.968633 | 3.549597 | 3.291779 | 0.127298 | 1.118052 | 0.118052 |
| S65 n3 s=.6 | 3.998575 | 3.548579 | 3.280092 | 0.137190 | 1.126810 | 0.126810 |
| crystal n2 s=.7 | 2.481728 | 2.340262 | 2.301123 | 0.061472 | 1.060443 | 0.060443 |

All window KKT points satisfy `H≥(17/16)L` with minimum margin `0.01923`; the
outside-window crystal fails `H≥(17/16)L` (H/L=1.06044), showing the window
enters only through the crystal/global obstruction. Sufficient lemma for KKT
TRMI(1/16): `H≥(17/16)L`. Equivalent target `R≥1/16` fails only if
`H/L<1.0625`; known window minimum is 1.08173.

Output: [02_entropy_stationarity.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase7/pod_s_spectral/w4_kkt_beta/outputs/02_entropy_stationarity.json>).

## 3. `s=u1` face analysis

Script [03_face_analysis.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase7/pod_s_spectral/w4_kkt_beta/scripts/03_face_analysis.py>)
verifies:
- `W_{u1}` eigenvalues `[0,0,0.75302×2,1.69202×2,2.109916]`, rank 5;
- `R=W−θ^{-1}J` PSD, rank 4; kernel dims `7^n−5^n+1` = 3,25,219;
- stationary=global equivalence via `W^⊗n p=θ^{-n}1+R_n p`;
- face ratio formula and entropy-floor implication:
  `H≥(2/3)n log7` ⇒ `Δ≥0.0980115451`, `R≥0.0817265571>1/16`;
- known face minimum `.0934111` at p_H; convex mixing cannot lower H below the
  smallest component entropy; ratio→0 requires `H/n→logθ=1.19926`.

Output: [03_face_analysis.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase7/pod_s_spectral/w4_kkt_beta/outputs/03_face_analysis.json>).

## 4. Files and reproduction

Scripts:
[01_kkt_analysis.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase7/pod_s_spectral/w4_kkt_beta/scripts/01_kkt_analysis.py>),
[02_entropy_stationarity.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase7/pod_s_spectral/w4_kkt_beta/scripts/02_entropy_stationarity.py>),
[03_face_analysis.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase7/pod_s_spectral/w4_kkt_beta/scripts/03_face_analysis.py>).

Outputs:
[01_kkt_analysis.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase7/pod_s_spectral/w4_kkt_beta/outputs/01_kkt_analysis.json>),
[02_entropy_stationarity.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase7/pod_s_spectral/w4_kkt_beta/outputs/02_entropy_stationarity.json>),
[03_face_analysis.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase7/pod_s_spectral/w4_kkt_beta/outputs/03_face_analysis.json>).

Commands from this directory:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_kkt_analysis.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_entropy_stationarity.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_face_analysis.py
```

All prior directories were read-only; no git, no package installs, no compiled
artifacts, no `__pycache__`.
