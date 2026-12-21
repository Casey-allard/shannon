# c7-a-w1 — Phase 6: Top-k singular-product conjecture and small-p G_p(C7)

**Agent:** `c7-pod-a/c7-a-w1` (Pod A direct worker). **Tree/task:** tree-6be26c8968d658d3, Phase-6 task-81.
**Scope:** `G_p(C7)` for `0<p<p*=0.1238182048518635`, and the top-k singular-product
conjecture (product of top `k=ceil(7d/2)` singular values `>=1` for every
d-representation of C7).
**Write scope:** this directory only.

## 0. State / summary

Inherited:

- Phase 5 proved `G_p(C7) >= B(p)=2^{p-1}(5+2^p) >= theta` for
  `p >= p* = 0.1238182048518635`; only `p<p*` is open.
- Phase-2 rank-7 d=2 classification: every rank-7 d=2 representation is
  block-diagonal similar to `N7`, value `(7/2)2^p`.
- w3 conjecture: for every d-representation `M` of C7,
  `prod_{i=1}^{ceil(7d/2)} sigma_i(M) >= 1`.  By AM-GM this would imply
  `G_p(C7) >= 7/2` for every `p>0` (and hence `G_p(C7)>=theta` everywhere).

**This report:** no counterexample with top-k product `<1` was found in
d=2 (full 112-real-parameter search), d=3 or d=4 (structured/seeded) searches.
The identity d-representation `M=I_{7d}` attains `P_k=1` exactly (all singular
values `1`), so the conjectured bound is sharp.  No certified sub-θ G_p
representation was found; no rational/integer sub-θ candidate exists in the
searched families.

## 1. (a) Optimizing top-k singular product

For a d-representation `M`, define
```
P_k(M) = prod_{i=1}^{k} sigma_i(M),   k=ceil(7d/2).
```
The objective `log P_k = sum_{i<=k} log sigma_i` has analytic SVD gradient
`G_M = U diag(1/sigma_1,...,1/sigma_k,0,...) V^H`; parameters are the free
complex edge blocks (d=2: 14 directed edges × 4 complex entries = 112 real
parameters).

### d=2 (full 112-parameter search; `01_product_d2.py`)

Starts: identity; N7; identity perturbations at scales `0.02,0.1,0.3,1.0`
(4 seeds each); `12` random complex matrices at scales `10^{-1.2..1.2}`;
L-BFGS-B (`maxiter=600`).  Results:

- **global minimum found: `P_7=1.0` at the identity `M=I_{14}`**
  (all 14 singular values `1`), logP=0.  No `P_7<1` occurred.
- next best starts: `P_7=2.546` (random), `2.949–3.25` (identity
  perturbations at scale .1), N7 `P_7=2^7=128`.
- identity-perturbation starts all returned to `P>=1` (most converged back to
  identity with `P=1`); random starts generally had larger P.

### d=3 (21x21; `01_product_d3.py`, 300 L-BFGS iterations)

`k=ceil(21/2)=11`.  Starts: identity, scalar `tI` family
(`t=±0.1,±0.5,±1`), 6 random complex.  Best found:
`P_11=1.0` identity; next best non-identity `4.2196` (random),
`tI_0.1 -> 9.9966`, `tI_0.5 -> 88.55`.  No `P<1`.

### d=4 (28x28; `01_product_d4.py`, structured/seeded)

`k=ceil(28/2)=14`.  Starts: identity, scalar `tI` family, N7 padded
(`N7 otimes I2`, product `2^{14}=16384`), 6 random complex.  Best found:
`P_14=1.0` identity; next `tI_0.1 -> 4.84696`, random best `51.95`.
No `P<1`.

### Identity landscape (`02_identity_landscape.py`)

200 random complex edge perturbations of the identity at each scale
`eps=1e-5,...,1.0`, d=2, computing `P_7`:

| eps | min P_7 | max P_7 |
|---:|---:|---:|
| 1e-5 | 1.0000457 | 1.0000736 |
| 1e-4 | 1.0004558 | 1.0007940 |
| 1e-3 | 1.0044384 | 1.0077033 |
| 1e-2 | 1.0440816 | 1.0768548 |
| 0.03 | 1.1380214 | 1.2517380 |
| 0.1 | 1.5980983 | 2.0875856 |
| 0.3 | 4.1636209 | 9.4780043 |
| 1.0 | 98.7735 | 551.8087 |

All perturbations have `P_7>1`; identity is a local minimum to this resolution.
For the scalar-edge family `M(t)=I + t A(C7) otimes I_2` on
`t in [-2,2]` (2001 grid points), minimum `P_7=1.0` at `t=0` (d=2), and
`P_11=1.0` at `t=0` for d=3 (`801` grid points).

### Rank strata from Phase-2 samples (`03_rank_strata_products.py`)

Using the saved Phase-2 d=2 rank-stratum samples:

| sampled rank | `P_7` | `G_{0.02}` | `G_{0.12}` |
|---:|---:|---:|---:|
| 8 | 71.593 | 4.0431 | — |
| 10 | 31.614 | 5.0298 | — |
| 12 | 24.755 | 6.0182 | — |
| 14 | 219.701 | 6.9916 | — |
| 7 (N7) | `2^7=128` | >3.5 | >3.5 |
| 14 (identity) | exactly 1 | 7 | 7 |

All sampled rank≥8 strata have `P_7>1` (and their G_p values are far above
theta); the lowest product is the identity `P_7=1`.

**Conclusion (a):** extensive d=2 full optimization, d=3/d=4 structured and
random starts, identity perturbations and the `tI` family all give `P_k>=1`;
the minimum is the sharp identity value 1.  No counterexample to the top-k
product conjecture was found.

## 2. (b) Sub-theta G_p search if P_k<1

No `P_k<1` matrix was found, so the second step (evaluate/certify G_p below
theta) was not triggered.  For the matrices encountered:
- N7: `G_p=(7/2)2^p > theta` for all p>0;
- identity: `G_p=7` (all p), well above theta;
- rank-stratum samples: `G_p>=4.04` at p=.02 (rank8) and larger for higher
  ranks; all above theta.
- scalar `tI` family minima at `t=0` are identity (G_p=7); other t values
  have larger G_p.

No rational/integer matrix with `Σσ_i^p/d<θ` was found; no exact interval
certificate for a sub-θ value exists.

## 3. (c) Rank≥8 d=2 low-top-product spectra

The identity representation (`rank 14`, singular values all1) gives the
lowest possible top-7 product `P_7=1`; rank-8..14 sampled strata products are
`>=24.75` (`outputs/03_rank_strata_products.json`).  No rank≥8 d=2 matrix with
`P_7<1` or with `G_p<θ` at `p in [0.005,0.12]` was found.  Rank-7 stratum is
completely classified (N7-similar, value `(7/2)2^p`).

## 4. Missing lemma / blockers

**Top-k singular-product conjecture (w3):** prove for every `d>=1` and every
d-representation `M` of C7 that
```
prod_{i=1}^{ceil(7d/2)} sigma_i(M) >= 1.
```
Equivalent consequences: `G_p(C7) >= 7/2` for all `p>0`, hence
`G_p(C7)>=theta` for all p and the entire open p-range is closed.  The bound
is sharp at the identity representation.  Our searches support it
numerically for d=2 (full parameters, many starts), d=3, and d=4
structured/seeded; no proof is obtained.

Alternative missing lemma: any explicit rational/integer d-representation of
C7 with `Σσ_i(M)^p/d<θ` for some `p<p*` (which would necessarily have
`P_k<=...`; none found).

## 5. Artifacts / reproduce

Scripts:
- `01_product_d2.py` — general d=2 (also accepts d=3,4) top-k product L-BFGS.
- `02_identity_landscape.py` — identity perturbations + scalar tI families.
- `03_rank_strata_products.py` — top-7 products of Phase-2 rank samples.

Outputs:
- `01_product_d2.json/.log` (d=2), `01_product_d3.json/.log` (d=3),
  `01_product_d4.json/.log` (d=4)
- `02_identity_landscape.json/.log`
- `03_rank_strata_products.json/.log`

Run with
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`.

All results are numerical upper/lower observations; none is a certified proof
of the top-k product conjecture or a Θ(C7) bound.  Finite-level values are not
promoted.
