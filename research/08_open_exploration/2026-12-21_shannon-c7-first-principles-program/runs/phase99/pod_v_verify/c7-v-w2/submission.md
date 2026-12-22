# c7-v-w2 - Phase 99 FINAL: independent n63 structured outer-A spectrum/min/rate + general-map negative
**Outcome:** actual n63 outer-A structured coset minimum resolved exact Decimal180; it beats baseline ideally but **not effectively at the recurrence fixed point p***. No verified recurrence rate <γ21. PodE w2 preliminary n63 R63(0) mismatch rejected; general support≤2 maps no effective-p raise.

## Actual n63 kernel and convention
- Current n63 kernel is `K63=[[U7×42,K21],[K42,0]]`, B=n42new first, outer A=n21 last, with **U column 34 = −t*** (source coordinate j=34, the x-block coordinate13 of n42); comp tag `['f2','n21',42,13]` has fourth entry outer x-block coordinate, NOT source j. Phase96 `06_nested_candidates` best_j=34,x_block_k=13. Brief's "j13" is a label typo; using j13 gives a different kernel and does not match Phase97 literal.
- Rank 21; D=443,581,757,513; hitting via A21/B42 factors; Phase97 exact record R63(0)=`2.84008643017900191315092990259456201088263443240508244501443908539893073986153220120184895406094399012855166976605785479331744838658421026710420829715554871227591612009616218180882`. Our independent formula reproduces it with diff `0E-179`.

## Structured n63 coset audit (`outputs/phase99_n63_independent.json`, script `scripts/phase99_n63_independent.py`)
- Coset formula (validated q weights/Z constancy): `R63(u,t)=R42(t)+Σ_v P_t(y34=v) R21(u+v t*)`.
- R21_0=`0.94689781016811920848407990385664738689…`; R21_min=R21_0−δ21; δ21=`0.000595336259903839194249886735766955966…`.
- P10 nonzero zero/+ cosets=.49685349459083358648…; Q34 nonzero=.52273890425575628512878….
- R42(0,0)=`1.893499825435048557702879896159101859…`; R42min at t=±=`1.892904489175144718508630009423334903…`.
- **Actual n63 structured global min** at u=0,tB=±: **`2.83949109391909807395668001585879505491639380509433859456909989568892663657503286733344523874448781652616468405840865959762681268022667639320221382048616355456027920839284013042875`**
- δ63=R0−Rmin=δ21 exactly. Ideal Rmin/63=`0.0450712872050650487929631748549…` <γ21 by ~4.17e−6, **but effective rate at p***:
  - R0−δ p*=`2.83977325500293459046315419801053591890164405003267611996867378419776763165088251968950701948926162132578808776022527243406994845950912766617465466643950804164747518082674428641274`
  - rate=`0.04507576595242753318195482853984977649…` **>γ21 by 3.071434e−7**
  - required p=`0.558550226555940674359113189505245770655972773607802850850357097434253784603966781248927769036757992721524422739116364155773680416360884397591586941255319571547578356287076264067677` **>p*=0.5260475418008435153**
- Blockdiag alternative `K42⊕K21`: R0=`2.840397635603167766186959800015749245…`; Rmin=R42min+R21min=`2.839206963083360087798460026544215334…`; δ=`0.00119067251980767838849977347153391193…`; effective at p*=`2.839771285251033120811408390847697062…`, rate=`0.04507573468652433525097473636266185812…` >γ21; required p=`0.540644565405848479743947227755489405597813861253…` >p*.
- H63 and Hbd maps: q vectors constructed structurally; `H(p*)=p*` for both; top fixed roots: p* at coordinate13, then .5256725652747726 (coord55), .5227389042557563 (coord34), remaining <.501; unique reachable max p*=0.5260475418. Thus required p .55855/.54064 unreachable for p≤p*; no effective rate improvement.
- Witness rows for R63min verified against actual w5 K42 (K92 basis) and K21: K42 syndrome top0,bottom minus; K63 syndrome top0,bottom same; saved in receipt. (PodS w2 script used stale validate_n42 K42 basis for witness syndrome labels but its coset numbers are invariant; our witness uses actual w5 candidate rows.)

## General / multi-coset effective-p negative
- Gain/penalty: `E[R21(Uy)] ≥ R0−δ Q+μ O`, μ=.05588606702368, μ/δ=93.87311136. To beat γ requires `Q−(μ/δ)O>p*`; rank≥1 hitting ±t* implies rank1 a=λU with P_good(U)≤max rank1 P_good; outside cosets extremely costly.
- Own exhaustive support1/2 over D_n21 (7721 rows) and D_n24new (22755 rows), all singles and pairs coefficients c=1..6 (1260/1656 maps): max `G=Q−ratio·O=0.4968534945908336` at single coordinate j10/j13, **below p*=0.5260475418**. O=0 maps only single coordinates; no map raises effective p>.49685 in this finite class. Receipt `outputs/phase99_support2_gain_search.json`.
- Phase98 w1/w2 and Phase99 w4 corroborate dense rank1/pair/random rank2 negative; finite only, no global proof.

## PodE w2 preliminary n63 mismatch
PodE w2 preliminary `02_n63_min.json` reported R63_0=`2.840119953386941` vs exact Phase97 `2.840086430179001913` (+3.3523e−5), Rmin2.839457146,δ.000662807,requiredp.55227. **Reject its numeric n63 outputs** as normalization/coset-weighting bug pending correction; our actual matches Phase97 literal diff0 and PodS w2 floats within~1e−12. Its conclusion no improvement remains true, but numbers differ.

## Caveats
Recurrence-only; Rφ NOT−ln α/no Θ; no Rφ≤0/no negative R2 valid/no Θ; R2 dead finite; α(C7^4)=108 never upper authority108–112 Lean114; n2 OPEN; corridor unchanged. Z21 constancy validated float across all823543 cosets relative spread5.67e−16 and exact for the structured line targets used; not a formal exact all-coset certificate. Finite/validated negative only.
