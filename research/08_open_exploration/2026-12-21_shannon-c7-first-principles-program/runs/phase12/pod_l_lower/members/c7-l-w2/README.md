# c7-l-w2 — Phase 12: m=4 343-vertex quotient graphs Q_H = C7^⊠4/H

Worker `c7-l-w2`, Pod L (`task-106`). Read `WILDCARD_IDEAS_2026-12-21.md`
and used the 8 signed-permutation line orbits from
`runs/phase12/pod_s_spectral/lead/outputs/line_orbits.json`; compared with
w1's `quotient_types.json` / `qH_orbit*.json`. Wrote only here.

## 1. Definition and computation

For an independent line `H=<v> <= F7^4` (`H cap {-1,0,1}^4={0}`), let
`pi:F7^4 -> F7^3` have kernel `H`; the quotient graph is the normal Cayley
graph on `F7^3` (343 vertices) with connection set
`S_H = pi({-1,0,1}^4\{0})`. It is vertex-transitive (translations).

Lovasz theta of a normal abelian Cayley graph equals the exact
translation-invariant/Fourier LP (`scripts/qh4_analyze.py`):

```
theta(S_H) = max 343 F(0)  s.t. F(chi)>=0, sum F=1,
             sum_chi F(chi) cos(2pi chi.s/7)=0  for s in S_H (mod +-).
```

I also solved Schrijver's theta' (same LP plus entrywise `X>=0`, i.e.
`f(x)=(1/343)sum F(chi)cos(2pi chi.x/7)>=0`) and computed spectra by
character sums. Reference `theta(C7)^4/7 = 17.307456172184565`.

## 2. KEY RECONCILIATION: Lovasz theta gives SIX tight orbits; w1's "Delsarte LP" is theta' and gives FIVE

| orbit | rep | deg | #distinct eigs | Lovasz theta | Schrijver theta' | w1 theta_delsarte |
|:--:|:--|:--:|:--:|:--:|:--:|:--:|
| 0 | [0,0,1,2] | 62 | 11 | 11.0069156990 | 11.0069156990 | = theta' |
| **1** | [0,1,2,3] | 80 | 32 | **17.3074561722** | **17.3074561722** | = theta' |
| **2** | [1,1,1,2] | 72 | 35 | **17.3074561722** | **17.3074561722** | = theta' |
| **3** | [1,1,1,3] | 78 | 41 | **17.3074561722** | **17.3074561722** | = theta' |
| **4** | [0,1,1,2] | 68 | 47 | **17.3074561722** | **17.1801961276** | = theta' |
| 5 | [0,1,1,3] | 74 | 47 | 16.5768640430 | 15.3670249893 | = theta' |
| **6** | [1,1,2,2] | 76 | 50 | **17.3074561722** | **17.3074561722** | = theta' |
| **7** | [1,1,2,3] | 80 | 32 | **17.3074561722** | **17.3074561722** | = theta' |

- **Lovasz theta = theta(C7)^4/7 for SIX of the eight signed-permutation
  line orbits** (bold rows 1,2,3,4,6,7; all match to `1e-12`).
- **Schrijver theta' = theta(C7)^4/7 for FIVE** (rows 1,2,3,6,7). The sixth,
  the degree-68 representative `[0,1,1,2]`, is Lovasz-theta-tight
  (`17.3074561722`) but has `theta'=17.1801961276 < theta`.
- My theta' values equal w1's `theta_delsarte` for **all eight** orbits
  (e.g. degree68 ->17.1801961276, degree74 ->15.3670249893, degree62 ->
  11.0069156990). Hence w1's "Delsarte LP" is the Schrijver theta' bound,
  not the Lovasz theta SDP; the count of five theta-tight graphs in the
  wildcard is the theta'/Delsarte count. **If "theta-tight" means the
  Lovasz theta in the conditional equality theorem, there are six line
  orbits (six pairwise nonisomorphic by degree/spectrum).**

So the target identity `theta(Q_H)=theta(C7)^4/7` is confirmed for the six
Lovasz-tight graphs; for the five theta'-tight ones both theta and theta'
equal the target. The degree-68 sixth graph is an additional Lovasz-tight
candidate with a strict Schrijver separation at level 1.

## 3. Graph structure

- Vertices 343, regular (Cayley), vertex-transitive; degrees as table.
- Spectra by character sums; number of distinct eigenvalues (also the
  dimension/rank of the adjacency algebra, i.e. the "translation-scheme
  rank" in the m=3 convention) = 11,32,35,41,47,47,50,32 for orbits
  0..7. The full translation association scheme is the thin scheme with
  343 classes. Spectrum ranges: e.g. degree80 [0,1,2,3]:
  `[-22.6523188667, 80]`; degree68: `[-19.4445679235,68]`.
- **Aut:** the affine subgroup `translations(343) ⋊ linear stabilizer`
  has orders `343*|L_H|`: for the six Lovasz-tight reps
  `|L_H|=12,12,12,8,8,4` (in rows 1,2,3,4,6,7) giving affine orders
  `4116,4116,4116,2744,2744,1372`. These are exact lower bounds on
  `|Aut(Q_H)|`; I did not certify that every automorphism is affine
  (full Aut order not independently established).
- **Alpha-related:** theta=17.307456 gives `alpha(Q_H)<=17` for the six
  (and theta'=17.180196 also gives `<=17` for degree68). w1 verified lower
  bounds 14-15 on its five tight types; a quick randomized greedy on the
  degree-68 sixth graph gives `alpha>=13`. Exact alpha remains open.
  No alpha result here is a Theta proof.

## 4. Files

- `scripts/qh4_analyze.py` — builds all 8 quotient graphs, spectra, Lovasz
  theta and Schrijver theta' LPs.
- `scripts/qh4_aut.py` — affine (linear-stabilizer) automorphism orders for
  the six Lovasz-tight orbits.
- `outputs/qh4_orbits_theta.json` — full eigenvalues, theta, theta' for all8.
- `outputs/qh4_aut_affine.json`, `outputs/phase12_summary.json`,
  `outputs/qh4_analyze_stdout.txt`, `outputs/qh4_aut_stdout.txt`.

Runs used `CUDA_VISIBLE_DEVICES=""` and
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; no binaries/scratch,
no writes outside this member dir. LP values are numerical (HiGHS, residuals
~1e-12); graph/spectral calculations are exact algebra up to floating point.
