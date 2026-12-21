# Round 2 T-1 lead contribution — `pod1-alggeom`

**Thrust:** higher-order slice-rank degree-window obstruction for k-variable auxiliary polynomials on `(F_7^d)^k`.

**Status:** killed (no candidate); written-proof obstruction for k≤5 and precise narrow window for k≥6; exact d=1 computations reproduced.

## Setup

A *k-variable fitting polynomial* is `P` over `F_7` on `(F_7^d)^k` with
- **(diag)** `P(x,...,x) ≠ 0` for every `x ∈ F_7^d`,
- **(zero)** `P(x_1,...,x_k) = 0` whenever some pair `x_i − x_j` is a **non-edge** of `C7^d`, i.e. lies in `N_d = F_7^d \ {0,±1}^d`.

Restricting `P` to `I^k` for an independent set `I` in `C7^⊠d` gives the diagonal k-tensor of size `|I|`, so Tao's symmetric slice-rank splitting gives

`|I| ≤ srank(P) ≤ k · N(⌊D/k⌋)`, hence rate `≤ Γ_7(D/(k d)) + o(1)`, where `Γ_7(m) = min_{0<u≤1} u^{−m}(1+u+...+u^6)`.

## What is proved (written proof, exact/numeric constants from `script.py`)

- **T1 (Alon–Füredi floor).** Every `k≥2` fitting polynomial has total degree `D ≥ 4d` (fix `k−1` blocks to 0; residual vanishes on `{0,2,3,4,5}^d \ {0}` and is nonzero at 0).
- **T2 (k≤5 killed).** For `k≤5`, rate `≥ Γ_7(4/k) ≥ Γ_7(4/5) = 3.431078... > ϑ(C7) = 3.317667...`. **No total-degree k-variable slice-rank operation with `k≤5` can prove a rate below ϑ(C7)**, regardless of `D`. (Optimistic AF-floor rates: k=2: 6.156205; k=3: 4.800575; k=4: 3.965093; k=5: 3.431078.)
- **T3 (k≥6 narrow window).** If a k-variable certificate gives rate `< ϑ(C7)`, then `k≥6` and necessarily
  `D/d ∈ [k·m(L), k·m(ϑ))`, where `L = 3.258840066218353` is the certified Lean lower bound for Θ(C7), `Γ_7(m(L)) = L`, `Γ_7(m(ϑ)) = ϑ`.
  Numerically `m(L) = 0.736963866441...`, `m(ϑ) = 0.758423352857...`. Examples:
  - k=6: `D/d ∈ [4.42178, 4.55054)` (width 0.12876);
  - k=7: `[5.15875, 5.30896)`;
  - k=8: `[5.89571, 6.06739)`.
  So the only surviving k≥6 slice-rank route would need an asymptotically ~3%-exact determination of the minimal fitting degree in a narrow band just above the Alon–Füredi floor 4d.
- **T4 (balanced split optimal).** With per-block degree allocations `D_j`, `Σ D_j = D`, the rate `max_j Γ_7(D_j/d)` is minimised by equal `D_j = D/k` (Γ_7 strictly increasing); asymmetric splitting cannot beat ϑ for k≤5 nor widen the k≥6 windows.

## Exact d=1 checks (computer-assisted, `script.py`, ~9 s pure Python/F_7)

Linear system over F_7: `P` of total degree ≤D in k variables, `P(bad tuple)=0`, `P(x,...,x)=1` for all diagonal x.

| k | D | monomials | rank coeff | rank augmented | verdict |
|---|---|---|---|---|---|
| 2 | 3 | 10 | 10 | 11 | inconsistent (D_min>3) |
| 2 | 4 | 15 | 15 | 15 | feasible → **D_min(2,1)=4** |
| 3 | 9 | 220 | 189 | 190 | inconsistent (D_min>9) |
| 3 | 10 | 286 | 222 | 222 | feasible → **D_min(3,1)=10** |

These reproduce w3's Round-1 d=1 minima; k=4 (D_min=14) is quoted from Round-1 exact computation, not recomputed here.

## Verdict / falsifier

- No candidate; `is_candidate=false`, `gate_passed=false`. No Species-1/2 candidate produced.
- **Kill** for the natural total-degree k-variable CLP/Tao slice-rank operation with k≤5 (provable floor above ϑ), and **precise open window** for k≥6 — not a claimed bound. The k≥6 window is not a candidate and cannot be quoted as a Θ(C7) bound.
- **Falsifier:** any k≤5 fitting polynomial with slice-rank rate < ϑ(C7), or any k≥6 certificate claiming rate < ϑ with `D/d` outside `[k·m(L), k·m(ϑ))`; at d=1, a feasible system at k=2,D=3 or k=3,D=9.

## Files

- `script.py` — runnable (`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py`, ~9 s, one JSON object).
- `output.json` — exact captured stdout.
- `submission.json` — machine-readable submission.
- `README.md` — this file.
