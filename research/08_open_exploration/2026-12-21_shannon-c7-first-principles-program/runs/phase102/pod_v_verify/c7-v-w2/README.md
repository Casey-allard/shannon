# c7-v-w2 - Phase 102 CURRENT/OPEN: exact verification of known rank1 maxima; rigorous n24/n30 bound not completed; n30 factor decomposition invalid
**Status:** honest partial/open. No counterexample. Known rank-1 candidates independently verified in Decimal180: n24new best `P+=.498456634824082790495…` with p2=.0632865452 and negative G; n30new best direct coordinate j22 `P+=.510190441133442721184…` with p2=p3=0, G21/G12 just below δ_A p* thresholds. Neither raises p* or rate. Rigorous `P+≤p*` / full-gain bound over all functionals remains OPEN for n24/n30 in our independent work. Search/sampling is not proof.

## Exact verified candidates (`outputs/phase102_known_candidates_verified.json`)
Verified D/Z: n24new D22755, Z=10.509473441956600183053…; n30new D355543, Z=18.9223990204113230301485…. Pair weights 2u^wt/Z.
- **n24new** ambient pair `a=e0+e13` (w1 weight2 best; ours matches P+=.498456634824082790495031630539…; p0≈.43825682, p2=.0632865452009544069194…, p3=0):
  - p*−P+ = `.0275909069767607…`
  - G21=.−004699871858088283643918… vs target δ21 p*=.000313175176067322687775… (margin −.0050130470341556)
  - G12=−.004275135361907023240867… vs target δ12 p*=.0018684657678567655665… (margin −.0061436011297638)
- **n30new** direct coordinate `j22`: P+=.510190441133442721184509806083…; p0≈.489809558866557; p2=p3=0:
  - p*−P+ = `.0158571006674008…`
  - G21=.000303734869063073626648811256… vs target .0003131751760673226877757… **margin −9.440307004249e−6**
  - G12=.0018121430072312362154935… vs target .0018684657678567655665… **margin −5.6322760625529e−5**
- Neither candidate beats p* nor δ_A p*; no fixed-point raise, no outer-F2 candidate, no new record/rate. Values match Phase101/w4 independent outputs within float precision; our exact Decimal demonstrates the tiny n30 margins.

## Rigorous proof gap — honest
- Necessary full-gain condition for outer line c t*: `G=δ p1 − L2 p2 − L3 p3 > δ p*`. With p1≤1−1/Z−p_bad and Lmin, necessary bad mass `p_bad=p2+p3 < δ(1−1/Z−p*)/(δ+Lmin) ≈ .002835 (n24) / .003152 (n30)` (looser Pbad_max .003573 covers). No exhaustive enumeration/BnB certificate covering all ℓ on W for n24/n30 was completed by us.
- Our independent n24 BnB launched on Phase101 low-weight flag basis (d14) was still incomplete at persist; no counterexample/leaves found; no proof claimed.
- Peer PodS w1 reports a forced-enumeration full-gain no-go for n24 (forced wt≤5 rows/basis, best qualified cost .9466020152669 > Effstar .9465846349921 by 1.738e−5); not independently re-derived/audited by us here—peer claim pending.
- **Peer PodS w2 n30 factor decomposition evaluator is INVALID**: nested vs direct verification diffs .030166/.005794/.028095; direct D30 x-syndromes/y counts do not match assumed simple D9+cosets K21 mapping; evaluator discarded, no n30 factor proof. Our direct D30 candidate evaluation is independent and correct.
- Known finite search n24 max .4984566, n30 .51019044 < p*; Phase101 w1 rigorous proof exists only for n21. No rigorous P1≤p* or G≤δp* for n24/n30; no heuristic/sampling accepted as proof.

## Caveats
Recurrence-only, NOT −ln α/capacity/Θ; finite only; no Θ/global proof; Rφ sole live positive unproved; R2 dead finite; α(C7⁴)=108 never upper authority108–112 Lean114; n2 OPEN; corridor unchanged.
