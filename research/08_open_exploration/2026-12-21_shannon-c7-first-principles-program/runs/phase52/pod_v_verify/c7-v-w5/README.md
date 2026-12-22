# c7-v-w5 (Phase 52) — n18 record `.859365582298` unchanged; s0 K15⊕line `.874234634116` (R₂.504091657858) above by `.014869`; valid shear scans best Rφ `.866100712550` (D1551, n12opt×n6min) no improvement; CRITICAL Pod E w2 “full scan” s0 Rφ `.2717069`/R₂`−.0271966` and below/≤0 flags are invalid—stats_D n=15 omits trailing-level entropy while target includes full weights; reject; no Rφ≤0/no below n9/no new min/counterexample/proof/Θ; R₂ positivity refuted; α record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables: `README.md`, `submission.json`, `submission.md` (6 candidates),
`scripts/build_submission.py`, `outputs/prior_art_phase52.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no npy from me.

## 0. Valid n18 s0 product and record — no improvement

- **n18 record unchanged:** n9C1² `.8593655822982713`, R₂.5229029753029795,
  D1681, rank6,bad0/117648,R_J.4052591462752897,Rfull−.09428888504111566.
- **n18 s=0 K15⊕line product:** Pod E w5 independent rank6,
  pivots[0,1,2,5,12,15], bad0/117648, **D1269**, Z5.83694656835274,
  E[a]5.340777357818708, target3.1449840717181026, Cfull=.0383813104631986;
  **R₂=.5040916578584813, Rφ=.8742346341164273, R_J=.4308456526904276,
  Rfull=.11520057283803364**. Pod S w4 baseline matches `.8742346341164233`/
  `.5040916578584702`; additive Rφ `.7217439711627711+.152490662954
  =.874234634116`, R₂ `.422840446770+.081251211089=.504091657859`, R_J
  `.349594441602+.081251211089=.430845652690`, Rfull
  `.03394936174938+.081251211089=.115200572838`. **Above record by
  `.014869052`; above n9/n12.** w4 sampled grid s0 `.874239615027` is
  high by4.98e−6 phi-grid artifact (R₂ matches). w5 conclusion text prints
  wrong R_J `.496085104555?` and Rfull `.033949361749` (n15 value); its
  own stats/additivity are correct—typo flagged.
- **Valid scans:** Pod S w4 1454/1454 tested (120.92s): baseline s0 above;
  best Rφ `.8661007125504838` at s[0,0,0,0,2],D1551,R₂.51354402563073,
  R_J.414234249963123,Rfull.000869261739274 = n12opt×n6min product,
  **above record by .00673513**; best R₂ `.4598486049205146` positive at
  s[2,2,0,0,0],D1287,Rφ.924333534345. below flags False, Rφ≤0 False.
  Pod E w1 **partial7000/16807** correct s0: best Rφ
  `.866100712550482` at s[0,0,0,0,5],D1551,R₂.513544025630727,
  R_J.414234249963187,Rfull.000869261739274; best R₂ `.459848604920512`
  positive; Dmin1269,Dmax2463. Pod S w2 all2401 n15 shears exhaustive
  min Rφ `.721743971149` s0, best R₂ `.378597393832` s[2,2,0,0]D429,
  Rφ.771842871385 positive; n18 other baselines/twists no improvement;
  no Rφ<.569253/no≤0. Pod E w4 only24 sampled, all above s0. **No valid
  n18 improvement/no below record/no below n9/no Rφ≤0.**

## 1. CRITICAL INVALID — Pod E w2 full scan (reject)

- w2 `01_full_shear_scan.json` summary: s0 D1269, **R₂=−.0271966002359,
  Rφ=.271706924157, R_J=−.100442605404**, Rfull=.115200572838;
  minRφ `.271706924157` at s0; any_R₂≤0 True; below_n18/n9 True;
  minRfull −.428556525081 at s[2,2,3,6,3]; D_range[1209,2463].
- **Contradicts independently verified s0** R₂.504091657858,
  Rφ.874234634116, R_J.430845652690, Rfull.115200572838. Only Rfull correct.
- **Root cause:** script calls `stats_D(ds,wt,15)` though tuples length18:
  evaluates prefix entropy at levels1–15 only and assumes trailing coords
  16–18 deterministic C=1 φ=0. **False:** at s=0 appending d3∈{0,V,−V}
  with weights u^wt15,u^(wt15+3),u^(wt15+3) yields nondegenerate conditional
  distributions at coords16–18 with nonzero Elog/Ephi. Target/wt includes
  +3 for nonzero groups, so omitted trailing entropy undercounts R₂/Rφ/R_J.
  D_range min1209 also conflicts theory/Pod S Dmin1269.
- **Verdict:** all below/≤0 flags, minRφ .2717069, minR₂ −.0271966,
  minRfull −.4285565 are artifacts; **reject entire w2 scan**. No valid
  counterexample/no new minimum. Need n=18 full prefix stats. w1 partial
  correct s0 `.874234634116` confirms.

## 2. Theory/D coverage, carried/hygiene

- **Pod E w3 enumerated all16807 D/trie classes (NOT Rφ):** D18 range
  1269–2463, min1269 at s0, max2463 at s[1,6,4,6,1], all nonzero shears
  D≥1377, Z18=5.836946568353 constant to float, histogram size524. K18
  rows `(K15_i|φ_i)` i1..5 + `(0^15|L)`, L=(1,2,3),V=(1,1,6),
  w=3⁻¹V=(5,5,2), s∈F7⁵=16807, symmetry s~−s. No Rφ/order eval in
  theory; no monotonic D–Rφ bound; no convexity/lower bound.
- **Full valid 16807 Rφ scan NOT delivered:** w1 partial7000/16807, Pod S w4
  1454 sampled, w4 24, w2 invalid. Pod E root PHASE52_RESULTS says full not
  completed/delivered and w1/w2 no output at final; later partial w1 and
  invalid w2 exist—root sync gap; w5 member verdicts stale w1/w2 empty.
  Root/w5 should not use w2 values. No proof/all-n/Θ.
- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open; corridor unchanged. R₂ positivity refuted Phase46/47 (most-negative
  −.098152577055 D149); R_J/Rfull earlier refuted. Rφ records: n18
  `.859365582298` unchanged, n15 `.721743971163`, n12 `.569253308209`, n9
  `.429682791149`, n6 `.296847404346`, n3H `.152490662954`, n21
  `1.011856245252`; all positive. Rφ sole live positive relaxation unproved
  all-n. H u1 Rφ .15249066; B2 min H+.04705074; K2/TK only R2; B1 P2 new
  min .1703205175864; c_H=.027083737 stands; corrected mixture
  Rfull=.403201620267,Rrep=.502365052926; c_cap retracted; Q baseline w4
  vertex `.159996678354`; p2 min sampled P2 R_J/B₂.
- **Hygiene:** roots E present21:05:48; Pod S root absent our poll; no
  pycache phase52 poll; no npy from me; no Pod T. w2 invalid partial-level
  bug flagged; w4 coarse high4.98e−6 flagged; w5 conclusion R_J/Rfull typos
  flagged; root/w5 stale coverage flagged. **No complete proof; no corridor
  movement.**
