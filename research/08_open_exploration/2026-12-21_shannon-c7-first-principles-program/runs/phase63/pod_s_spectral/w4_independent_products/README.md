# Phase 63 / W4 — independent n15/n18/n21 products from new D153 record

**Worker:** `c7-pod-s/c7-s-w4` (task-249, tree-6be26c8968d658d3)
**Write scope:** `runs/phase63/pod_s_spectral/w4_independent_products/` only.

## 0. Bottom line — all three new additive Rphi records

Block-diagonal products of new D153 n12 record `.5590882802896164` with best
factors verified independently; all rank/hitting checks pass:
- **n15 = K12new ⊕ L3(1,2,3)**: D=459, rank5, all16,806 nonzero hit bad0,
  **Rphi `.7115789432432673`** (old n15 `.7217439711627707`),
  R2 `.41531757806761815`, RJ `.33304577854127304`,
  Rfull `−.0631534692015503`, E=4.793284846562089,
  target=2.8225862049045243,Cfull=.06332768170534316.
- **n18 = K12new ⊕ K6 Rphi-min**: D=1683, rank6, all117,648 nonzero hit
  bad0, **Rphi `.8559356846309822`** (old n18 `.8593655822778619`),
  R2 `.5060211569285333`, RJ `.39768558690263056`,
  Rfull `−.09623356921165627`, E=5.799428441056767,
  target=3.415066543729083,Cfull=.03619504765869751.
- **n21 = K12new ⊕ n9bestRphi**: D=6273, rank7, all823,542 nonzero hit
  bad0, **Rphi `.9887710714387765`** (old n21 best `.9989360993582488`),
  R2 `.5955178546304545`, RJ `.4544241405896292`,
  Rfull `−.19154912281076086`, E=6.930324741704595,
  target=4.081009086174807,Cfull=.0204563902557056.
- Additivity checked to machine precision (e.g. n15 Rphi product−sum
  4.4e−16; all product Rphi = factor sums).
- No further additive factor/variant lowers: all8 hitting L3 lines give
  identical Rphi `.1524906629536505`; n6 factors min K6min `.296847404341`;
  n9 factors min n9bestRphi `.429682791149`. No Rphi≤0; new products still
  above n12 `.559088` and n9 `.429683`. No finite-only Θ(C7) claim.

## 1. Construction / verification

K12new rows assigned; L3=(1,2,3) D3; K6min [[0,2,0,6,4,0],[2,2,6,0,2,4]]
D11; K9phi rows D41. Full K15=diag(K12new,L3), K18=diag(K12new,K6min),
K21=diag(K12new,K9phi). Hitting tested over all nonzero coefficient vectors
via row-vector×K (correct orientation); ranks via matrix_rank; D via Cartesian
product of factor D sets and weights u1^wt; sequential prefix recursion for
EC/Elog/Ephi; metrics/Rphi/R2/RJ/Rfull/E/target/Cfull. All full K matrices in
`outputs/01_products.json` (`products.*.K`).

Factor metrics:
- K12new D153: Rphi `.5590882802896164`, R2 `.3340663669789663`.
- L3 D3: Rphi `.1524906629536505`, R2 `.08125121108865302`.
- K6min D11: Rphi `.29684740434135803`, R2 `.17195478994956304`.
- K9phi D41: Rphi `.42968279114913077`, R2 `.2614514876514815`.

Variant scans: other L3 lines8 all same Rphi .152490662954; other n6
(Kstar .328195,K6bestR2/orbit5 .327422,lead .328820) all above K6min;
other n9 (base .516432, shear1_2 .477095) above n9bestRphi. Product sums
confirm chosen factors minimize additive Rphi.

## 2. Comparison / files

| n | new Rphi | previous best Rphi | D | rank | hitting bad |
|---:|---:|---:|---:|---:|---:|
| 15 | **.711578943243** | .721743971163 | 459 | 5 | 0/16806 |
| 18 | **.855935684631** | .859365582278 | 1683 | 6 | 0/117648 |
| 21 | **.988771071439** | .998936099358 | 6273 | 7 | 0/823542 |

All new additive records; no Rphi below n12/n9; no counterexample.
Wall3.2s. Files:
- [scripts/01_products.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase63/pod_s_spectral/w4_independent_products/scripts/01_products.py>)
- [outputs/01_products.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase63/pod_s_spectral/w4_independent_products/outputs/01_products.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase63/pod_s_spectral/w4_independent_products/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase63/pod_s_spectral/w4_independent_products/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
