# c7-v-w4 — Phase-97 FINAL: independent recursive closure **extended to N=3000** (exact N=600 first100 new >300 records), Phase96 exact84 ≤300 unchanged; new frontier records **every multiple3 303..3000** (all strict lower than additive-only baseline 900/900; w5 N10000 strict beyond300 3233); H_A fixed point/rates verified; alternate A-coset/general-rank1/multi-column finite search no verified lower. **No proof/Θ**; corridor unchanged; R2 dead finite; α(C7⁴)=108 never upper; n2 OPEN.

**6 entries** S97-01..05,ALL97-01. `submission.json` sha256 `5820834b3a150a769980b773016b17d6ef73226f4de84222cadb1a9ccd28e40e`.

## S97-01 — Independent closure extension N=1200/N=3000
Same recurrence atoms n3,6,9,12,15,18,21; additive R sum/pmax max; recursive F2 A∈{n21,n12}: R′=R_B+R_A0−δ_A·pmax_B, H_A(p)=max(p,max_k[(1−p)q_A0[k]+p q_At[k]]); Pareto prune. N1200 states891 max12; N3000 states1491 max12. **Phase96 84 exact compare maxdiff 1.2768e−12 at all≤300 → unchanged.** N3000 gives all multiples3 24..3000; new beyond300 count **900** all frontier; pmax tail 0.5260475418008355..0.5260475418008436; R/n 300 `.0451491128252`,1200 `.0450899966441`,3000 `.0450783954914`.

**Strict vs additive-only baseline** (Phase95 eight bases+n27+n30+atoms): total984, beyond300 **900/900 all multiples3 303..3000**; first n303 Rφ `13.6712441214184` vs additive `13.6732262474768`, gain `.0019821261`. Peer w5 N3000 all993 common maxdiff1.34e−12; w5 N10000 strict beyond300 **3233**. No pre-existing Phase96 >300 records: extension values are new frontier records, not improvements against Phase96 current; they are strict lower than additive extrapolation.

## S97-02 — Exact recursive closure N=600 (first100 new >300 exact Decimal/rank)
Independent exact model exact atom/coset profiles Decimal90; N600 states691, rows all multiples3 24..600 exact Rφ/rank. Phase96 exact≤300 maxdiff0; w2 exact3000 193 common rows n24..600 exact Rφ/rank match **maxdiff3.89676e−16**. New >300 exact rows n303..600 =100 all strict lower additive baseline/frontier. First:

| n | rank | exact Rφ |
|---:|---:|---|
| 303 | 101 | `13.6712441214182167181638551287089352674656591693010966029174952288249581570288843408467569` |
| 306 | 102 | `13.8097374813843167651206932940232915005192280871858700957858335873140154915794801537040353` |
| 309 | 103 | `13.9396994800578518504352431402524542087432121181893639793067433058165626777817056114185412` |
| 312 | 104 | `14.0723531953465187787732292162955108295493779381919957238341318390353363667210134279609363` |
| 315 | 105 | `14.1991023018546098213995412305787773382953698901907287037093034532576184315944878964203148` |
| 318 | 106 | `14.3514413033002608956446887361605818296170229422977442234003614413028314609294598448657191` |
| 321 | 107 | `14.4913184825632297571782031680820628396073338927791148184559788759801496177662548216904546` |
| 324 | 108 | `14.6178287564102686087641223680411528594380486997674894365109371944614598821668388634424219` |
| 585 | 195 | `26.3779534502431932952686131147595509389200888294487633159093529055993394225826382069684360` |
| 588 | 196 | `26.5047025567512843378949251290428174476660807814474962957845245198216214874561126754278145` |

Full exact rows/ranks `outputs/audit_phase97_exact_closure_N600.json`; constructions by recurrence tree; D cardinality not materialized for all recursive high nodes (additive product / F2 coset-count formula).

## S97-03 — H_A fixed point, rates, empirical asymptotics
`H_A(p)=max(p,G_A(p))`; common least fixed point from below for both maps:
- **p* = 0.5260475418008435153238273859896598**; n21 active k13 q0=.466429201295237302…, qt=.579761810552400483…; n12 active k10 q0=.453888485358583232…, qt=.591060605192533527…; H_A(p*)=p*. All p≥p* fixed; p* attracting from below; pmax sequence reaches p* by ~n450; tail >300 .5260475418008355→.5260475418008436.
- **Rates at fixed point (recurrence estimate only):** n21 increment `0.946584634992051885796…`, per-symbol **0.045075458809145327895…**; n12 increment `0.557219814521758440096…`, per-symbol **0.046434984543479870008…**; n21 tower asymptotically preferred among tested operations. Atom rates: n3 .05083022098455,n6 .04947456739023,n9 .04655169857963,n12 .04659069002413,n15 .04583233040340,n18 .04556381687000,n21 .04509037191277.
- Observed Rφ/n: n300 `.0451491128252` → n600 `.0451032039521` → n900 `.0450852477501` → n3000 `.0450783954914`; minima down to `.0450755704` at n2982; w5 N10000 last `.04507720352`, empirical slope last6000 `.04507613636`. Sequence decreasing toward fixed-point rate from above.
- **Caution:** recurrence estimate only; Rφ(n)/n infimum is not automatically limsup alpha or Θ capacity rate; no global/all-n proof, no Θ claim.

## S97-04 — Alternate A cosets / general rank1 / multi-column on nested sources: finite negative
- Our independent general rank1 ℓ on nested Bnew24 (D22755) and Bnew33 (D1,158,705) for A=n21, CD+SA over F7^nB: n24 best ell=e13 gain .00029579490118986 equals single-column current n45 2.0458388268806997 (no improvement); n33 best ell=e31 gain .00031079108691908 equals single-column alt n54 A21+B33 2.45080833796885, still **higher** than current n54 best A12+B42 2.45073139189; no improvement. Upper-gain room recorded but no reachable lower.
- PodS w2 initial apparent n45=1.9252657 **invalid**: below RB+R_Amin=1.0992368+.9463025=2.0455393 by .120, formula artifact; corrected outputs all rounding ties genuineFalse; withdrawn.
- PodS w4 single-column nested alternatives A∈{n21,n12} tie closure≤6.7e−15; apparent n66 lower is known recurrence vs stale first-wave, not alternate; multi-column large nested incomplete (ideal lower gaps remain).
- Phase96 w1 pairwise/general-U six cases no improvement. **Honest finite negative; no global impossibility proof; recurrence unchanged.**

## S97-05 — Ledger
- Phase96 exact closure **84 improved lengths multiples3 45..300 excl48,51 remain current unchanged**; no new≤300 record.
- Extension new frontier records all multiples3 **303..3000** (900) + w5 to N10000 3233 beyond300; all strict lower than additive baseline. No pre-existing Phase96>300 records; values are new extension records.
- Phase95 bases n24,n33,n36,n39,n42,n48,n51 unchanged; n27,n30 unchanged. Stale Phase96 first-wave values n66=2.9925770931,n75=3.3976292021,n300=13.5464771410 rejected; current closure n66=2.99242543162465,n75=3.39730757658,n300=13.54473384757.
- No new thresholds beyond records; no proof/Θ; corridor unchanged; R2 dead finite; α(C7⁴)=108 never upper (authority108–112 Lean114); n2 OPEN.

## Verdicts
| id | verdict |
|---|---|
| S97-01 | VALID N3000 closure extension; ≤300 exact match; new frontier303..3000; strict additive900/900; w5N10000 |
| S97-02 | VALID exact N600 first100 new>300 exact Rφ/rank; w2 exact3000 match3.9e−16 |
| S97-03 | VALID H_A fixed p*/rates/asymptotic diagnostics; recurrence only not Θ |
| S97-04 | VALID finite negative alternate cosets/rank1/multicolumn; PodS invalid artifact corrected |
| S97-05 | VALID ledger Phase96 exact84≤300 unchanged; new frontier303..3000; stale first-wave rejected |
| ALL97-01 | FINAL closure extension/fixed point/rates; no proof/Θ; corridor unchanged; R2 dead finite; α(C7⁴)=108 never upper; n2 OPEN |

## Receipts
- `outputs/audit_phase97_closure_extend_N1200.json`, `…N3000.json` + `.out`
- `outputs/audit_phase97_additive_baseline_compare_N3000.json`
- `outputs/audit_phase97_exact_closure_N600.json` + `.out`
- `outputs/audit_phase97_nested_rank1_search.json` + `.out`
- `outputs/audit_phase97_final_summary.json`
- `scripts/extend_closure97.py`, `scripts/exact_closure97.py`, `scripts/search_nested_rank1_97.py`, `scripts/build_submission97.py`
- `submission.json` — **6 entries** S97-01..05,ALL97-01; sha256 `5820834b3a150a769980b773016b17d6ef73226f4de84222cadb1a9ccd28e40e`
