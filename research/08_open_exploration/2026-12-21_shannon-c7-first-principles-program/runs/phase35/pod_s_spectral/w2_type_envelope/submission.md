# Phase 35 submission — support-type envelope at n9 baseline

**Worker:** c7-s-w2 (task-174, tree-6be26c8968d658d3).

## Setup
Baseline n9 R2-min K9, D9=39. Extracted all trie nodes per level (prefix mass,
conditional next-digit support S⊆{0,±1}, probs, C=Σp²,Y=−lnC). Size-conditioned
envelope barG(size) and support-type envelope barG(T) with T=support subset modulo
negation, T∈{{0},{±1},{0,1}~{0,6},{1,6},{0,1,6}}; sharp G2(μ_T,v_T;ln|T|) and
barG_T_i=μ_i+lnΣ_T a_T exp(G_T−μ_T).

## Results
- Size envelope: **ΣbarG_size=.027110716433221993** (matches lead), RJ+Σsize=
  .006288146333489786>0, residual to actual gaps (.027113328866836428) =
  **2.612433614e−6** from level index3 (4th coordinate) size2 group mixing type
  (0,1) C=.780326806426 and type (1,6) C=.795573430068; size2 conditional mass
  .463994, μ=.241175972, var=8.57202187e−5, G2=3.70729993e−5.
- Type envelope: **ΣbarG_type=.027113328866836095**, residual **3.33e−16** (closed).
  **RJ+ΣbarG_type=.006290758767103888** = baseline R2=.006290758767103055 to
  8.3e−16; **c_type=.000698973196344876 = c0=.000698973196344784** numerically.
  Support-type conditioning reaches actual gap/R2/c0.

## Internal structure
All type groups at all levels have conditional variance=0, max−min C=0, and same
sorted probability pattern across nodes; list of patterns in README. Hence G2=G3=0
within type; exact conditional law is point mass at C_T and type envelope equals
actual E[e^{−Y}|T]. No types with internal C spread; no second/third moment needed.
Unmerged exact support subsets also C-spread0, so modulo-negation merge is safe and
probability-pattern subdivision changes nothing.

## Conclusion/caveat
The 2.6124e−6 size-envelope residual is purely type mixing within size2 at level3;
conditioning on support type closes it exactly to machine precision. No finite-only
Theta(C7) claim; all numeric (double), not a rational certificate; no all-n proof.

## Files
- `scripts/01_extract_types.py`
- `outputs/01_type_envelope.json`, `02_summary.json`
