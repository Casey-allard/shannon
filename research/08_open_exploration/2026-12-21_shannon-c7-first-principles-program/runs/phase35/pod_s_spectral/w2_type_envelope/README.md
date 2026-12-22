# Phase 35 / Pod S / c7-s-w2 — sharp support-type envelopes at n9 baseline

**Write scope:** this directory only (`runs/phase35/pod_s_spectral/w2_type_envelope/`).
No git/installs/pycache/other-pod writes.

Baseline K9 rows `[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]`,
D9=39. Extracted all trie prefix nodes at every level (masses, conditional next-digit
support S⊆{0,±1}, probs, C=Σp², Y=-lnC); computed size-conditioned envelope
`barG(size)` and support-type envelope `barG(T)` with T = support subset modulo
negation (types: {0},{±1},{0,1}~{0,6},{1,6},{0,1,6}), using sharp bounded-variable
G2(μ_T,v_T;L_T=ln|T|) and law of total expectation:
`barG_T_i=μ_i+lnΣ_T a_T exp(G_T−μ_T)`.

## Results (double precision; matches Phase32 barG)

| level i | actual gap g_i | barG(size) | barG(type) | nodes |
|---:|---:|---:|---:|---:|
|0|0|0|0|1|
|1|.002319436706|.002319436706|.002319436706|3|
|2|.017281463891|.017281463891|.017281463891|7|
|3|.000726528389|**.000723915955**|.000726528389|11|
|4|0|0|0|23|
|5|.006785899881|.006785899881|.006785899881|23|
|6,7,8|0|0|−1.1e−16|39 each|

- **Size envelope:** `ΣbarG_size=.027110716433221993` (matches lead
  .027110716433); `R_J+ΣbarG_size=.006288146333489786>0`; residual to actual
  `.027113328866836428` is **2.612433614e−6**, entirely from **level index3**
  (4th coordinate). There support-size2 group mixes two **different types**:
  mass .463994, μ=.241175972, var=8.57202187e−5, G2=3.70729993e−5; conditional
  C values .780326806426 (type(0,1)) and .795573430068 (type(1,6)), each internally
  constant. Other levels' size groups have conditional variance0 and G=0.
- **Support-type envelope:** `ΣbarG_type=.027113328866836095`; **residual to actual
  gaps = 3.33e−16 (machine rounding) — closed exactly**. Therefore
  `R_J+ΣbarG_type=.006290758767103888` equals baseline **R2=.006290758767103055**
  to 8.3e−16, and `c_type=.000698973196344876` equals `c0=R2/9=.000698973196344784`
  (to double rounding). So support-type conditioning reaches actual gap/R2/c0
  numerically at this baseline.

## Why type envelope is exact here; internal spreads

Within every support-type group at every level, conditional **variance=0**, max−min
C=0, and the sorted probability pattern is identical across all nodes of that type:
- Level0 (0,1,6): probs (.792959,.103521,.103521).
- Level1: (0,1,6) (.918731,.040634,.040634); (1,6) (.827266,.172734).
- Level2: (0,1) (.623752,.376248); (0,1,6) (.735750,.132125,.132125); (1,) (1).
- Level3: (0,1) (.874384,.125616); (0,1,6) (.918704,.040648,.040648);
  (1,6) (.884430,.115570).
- Level4: singletons (0,), (1,) deterministic C=1.
- Level5: (0,1) (.764539,.235461); (0,1,6) (.840547,.079727,.079727); (1,)(1).
- Levels6–8: singletons deterministic C=1.
Thus every type's G2=G3=0; its exact conditional law is a point mass at C_T
(Y_T constant), so the per-type sharp bound equals E[e^{−Y}|T]=e^{−μ_T}. No types with
internal C spread/variance exist; no second/third-moment refinement needed. Even
unmerged exact support subsets (7 subsets incl. {0,1} vs {0,6}) each have C spread0,
so merging modulo negation is safe and no probability-pattern subdivision changes
anything. Positive vs negative symbol types are exact antipodal/sign copies.

## Conclusion

Support-size envelope residual 2.6124e−6 is a pure **type-mixing** artifact at level3:
two size-2 support types have different constant C. Conditional on support type,
the envelope closes all slack; it numerically certifies the full baseline
R2=.006290758767 and c0 at this n9 crystal. (Phase33 rational interval certificate
was for G3; this Phase35 result is double precision, not a new rational certificate.)

## Files
- `scripts/01_extract_types.py`
- `outputs/01_type_envelope.json` (all nodes/type groups), `02_summary.json`

No finite-only Theta(C7) claim; no all-n proof.
