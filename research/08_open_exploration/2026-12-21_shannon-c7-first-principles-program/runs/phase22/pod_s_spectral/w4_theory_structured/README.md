# Phase 22 / W4 — structured P6 hyperplane minimizers and Q_C0* margins

**Worker:** `c7-pod-s/c7-s-w4` (task-135, tree-6be26c8968d658d3)
**Write scope:** `runs/phase22/pod_s_spectral/w4_theory_structured/` only.

## 0. Bottom line

- Classified all line quotients `K=<k>≤F7^6` with uniform `p_K` on `K^⊥` in
  P6: condition is that every nonzero multiple of k hits zero modes
  `{±3}`; for a line this is equivalent to the coordinates of k covering all
  three magnitude classes `{±1},{±2},{±3}` (at least one of each). Up to signed
  coordinate permutations and global scalar there are **8 patterns**
  `(z,n1,n2,n3)` (zeros, counts of magnitudes1,2,3): summarized below.
- Computed exact weight sums over `D6∩K^⊥` for each pattern: all `C_full>0`,
  `T>0`, indices `R_full`, and tangent `Q_C0*` margins `L_C0*` **positive**.
  p_outer `k=(1,2,3,1,2,3)` (pattern(0,2,2,2)) attains the minimum
  `L=.002224811`, tying H n3; product line `k=(1,2,3,0,0,0)`
  (pattern(3,1,1,1)) has `L=.455370` much larger.
- Lowest other hyperplane margin besides H/p_outer: pattern `(0,1,2,3)`
  with `L=.017458537`; then `(0,1,3,2)` `.037324736`,
  `(1,1,2,2)` `.043340982`, `(0,1,1,4)` `.087658387`.
- P3 face points: margins `H .002224737` (lowest), `p1⊗p2 .463269207`,
  `p1³ .607570697`, uniform `.856718410`. H×H `.150591726` (product of H,H);
  p_outer is the other active minimum. No negative L found; mixture
  H×H↔p_outer interior uncomputed, endpoints positive; no counterexample; no
  finite-only Θ(C7) claim.

## 1. Hyperplane-line condition and classification

For `K=<k>` (dim1) and `p_K` uniform on `K^⊥` (dim5, |K^⊥|=7^5=16807):
Fourier support of p_K is K. `p_K∈P6` iff K⊆{0}∪{words with a coordinate
±3}, i.e. every `t∈F7*` makes some coordinate of `t k` equal ±3. Scalar
multiplication cycles the three magnitude classes `±1→±2→±3→±1`; hence the
condition is exactly: **all three magnitude classes occur among coordinates
of k**. Zero coordinates arbitrary. Modulo signed coordinate permutations and
global scalar, orbits are cyclic triples `(n1,n2,n3)≥1` with zeros
`z=6−n1−n2−n3`, modulo cyclic rotation. There are **8** patterns:

`(0,1,1,4),(0,1,2,3),(0,1,3,2),(0,2,2,2),(1,1,1,3),(1,1,2,2),(2,1,1,2),(3,1,1,1)`.

For a representative k, enumerate `D6={0,±1}^6` (729 vectors); keep
`d⊥k` mod7. Let `Z=Σ_{d∈D6∩K⊥}u1^{a(d)}`, `C=Σ(u1^a/Z)²`,
`Ea=Σ(u1^a/Z)a(d)`, `T=Ea ln(1/u1)`, `R_full=−lnC−T`,
`L_C0*=1−lnC0*−C/C0*−T` (`C0*=.404881748687873`). Then `p_K` has
`C_full=C`, `m=θ^-6`, and the listed values.

| pattern `(z,n1,n2,n3)` | D6∩K⊥ count | Z | C_full | T | R_full | L_C0* |
|---|---:|---:|---:|---:|---:|---:|
| (0,1,1,4) | 101 | 12.603561 | .019247093 | 1.768964281 | 2.181430984 | .087658387 |
| (0,1,2,3) | 105 | 12.603561 | .017977561 | 1.842299693 | 2.176331242 | **.017458537** |
| (0,1,3,2) | 103 | 12.603561 | .018173055 | 1.821950651 | 2.185864634 | .037324736 |
| (0,2,2,2) `p_outer` | 105 | 12.603561337 | .017538289 | 1.858618357 | 2.184750498 | **.002224811** |
| (1,1,1,3) | 99 | 12.603561 | .020429621 | 1.735528686 | 2.155240712 | .118173304 |
| (1,1,2,2) | 105 | 12.603561 | .019403867 | 1.812894476 | 2.129388435 | .043340982 |
| (2,1,1,2) | 99 | 12.603561 | .022734471 | 1.673486140 | 2.110386811 | .174523201 |
| (3,1,1,1) `product` | 81 | 12.603561337 | .028116585 | 1.379346226 | 2.192049443 | .455370065 |

All eight patterns have the same weight sum `Z=12.6035613368`; all `K^⊥`
have 16807 elements.) For p_outer `k=(1,2,3,1,2,3)`: `Z=12.6035613368`, flags match previous
Phase17/18. Product `k=(1,2,3,0,0,0)` has `D6∩K⊥` count81 and different
`Ea=2.342390589`, same `Z`.

Output: [01_hyperplane_lines.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase22/pod_s_spectral/w4_theory_structured/outputs/01_hyperplane_lines.json>).

## 2. P3 face extremes and products

Computed with exact C_full/T formula at C0*:

| P3 point | C_full | T | R_full | L_C0* |
|---|---:|---:|---:|---:|
| H n3 (support49) | .587847183 | .450037047 | .081251211 | **.002224737** |
| p1⊗p2 (support105) | .435050164 | .366379356 | .465914579 | .463269207 |
| p1³ | .357513840 | .413581493 | .614999710 | .607570697 |
| uniform n3 | .047829752 | .929309179 | 2.110798232 | .856718410 |
| H×H n6 | .345564310 | .900074094 | .162502422 | .150591726 |

H n3 is the lowest P3 margin; p1⊗p2 second? actually p1⊗p2 .463, p1³ .607.
H×H is product of H,H and has positive margin .150592.

## 3. Mixtures / directions

- `C_full(p)` is cubic in p, `T(p)` quadratic, so along a line
  `(1−α)p0+α p1`, `L_C0*` is cubic in α. For `H×H↔p_outer`: endpoints
  `L=.150592` and `.002224811` both positive; interior not computed (requires
  sparse 7^6-state sums over support union ~19207×729 pairs). No analytic
  bound on cubic interior; this is the natural candidate direction to test for
  L<0, but no negative found.
- For product `p⊗q`: `C_full(p⊗q)=C_full(p)C_full(q)`,
  `T(p⊗q)=T(p)+T(q)`, `R_full` additive; tangent L is not additive:
  `L_C0*(p⊗q)=1−lnC0*−(C_pC_q)/C0*−T_p−T_q`. Tested H×H positive; no product
  below H.
- Potential dangerous directions: mixtures among low-margin points
  H, p_outer, pattern(0,1,2,3) hyperplanes, and H×H (margin .1506); all known
  L>0. H and p_outer remain active minima; no counterexample.

## 4. Files

- [scripts/01_hyperplane_K.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase22/pod_s_spectral/w4_theory_structured/scripts/01_hyperplane_K.py>)
- [scripts/02_P3_extremes.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase22/pod_s_spectral/w4_theory_structured/scripts/02_P3_extremes.py>)
- [outputs/01_hyperplane_lines.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase22/pod_s_spectral/w4_theory_structured/outputs/01_hyperplane_lines.json>)
- [outputs/02_P3_extremes.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase22/pod_s_spectral/w4_theory_structured/outputs/02_P3_extremes.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase22/pod_s_spectral/w4_theory_structured/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
