# c7-v-w5 (Phase 86) — **SNAPSHOT05:13:43 EVIDENCE ONLY: NO strict lower n12 Rphi below converged Decimal `.5590882802896152056630725901889409042927173821518227454162834114461013681824339…`; no Rφ≤0/no proof/Θ; no new n12 lower → no n33 propagation; PodE incomplete → no negative proof. Count: 7 entries.**

## Independent full-kernel baseline and candidate audits

`scripts/audit_p86_n12.py` → `outputs/independent_phase86_n12_audit.json`:
- Brief K12: **rank4,RREF piv `[0,1,2,3]`, brute ALL2400 nonzero hittingbad0, full-kernel MITM D153, hist sum153** `{0:1,3:2,4:4,5:8,6:8,7:20,8:30,9:32,10:32,11:14,12:2}`.
- My direct float: **Z3.241831803464918,Ea4.029036883450888,target2.3725491578988067,Cfull.10772813676838934,Rphi.5590882802896155,R2.3340663669789654,RJ.2517945674526234,Rfull−.14440468029020348,H−L1.1761385414818089.**
- Converged Decimal `.5590882802896152056630725901889409042927173821518227454162834114461013681824339…` (PodE e-w3 explore log prec80/120/160); my float diff+2.95e−16 rounding. Brief R₂.3340663669789712 positive,R_J.25179456745263584,Rfull−.14440468029020392,D153,rank4,bad0/2400; my R₂/R_J/Rfull differ≤1.2e−14 rounding. w2 base safe `.5590882802865407`, w4 safe `.5590882802896218`, w5 `.5590882802896164`; exact Decimal authoritative.

## w2 exhaustive — best_Rphi candidate is exact tie, not record

- w2 categories: single_entry288 tried/288rank4/123hitting; col_shear792/792/357; col_replace_2combo_pm1 2640/2640/34; col_replace_unit48/48/4; col_scale60/60/12; order_swap66; order_4block24 72; order_random100; order_SA150; **evaluated_total918, lower_count0**.
- w2 best_Rphi `single_entry`, D153, K = baseline row1 col11 changed 4→3 (`[0,1,0,0,0,0,2,5,4,0,0,3]`), reported Rφ`.5590882802865402`,R₂.3340663669789752,R_J.25179456745264917.
- **My independent full audit candidate:** rank4,piv `[0,1,2,3]`, brute ALL2400 bad0,MITM D153,hist sum153 **identical baseline**; Rφ`.5590882802896155`,R₂`.3340663669789654`,R_J`.2517945674526234`,Rfull−`.14440468029020348`,Z/Ea/target/Cfull identical baseline. Candidate is exact code/order-equivalent tie, **NOT strict lower**; w2 `propagation genuine_lower False`.

## w2 best_R2 order — secondary R₂/R_J tradeoff, not record

- w2 best_R₂ `order_swap66` perm `[0,1,9,3,4,5,6,7,8,2,10,11]`, reported Rφ`.6248792615059315`,R₂.13442345045715998,R_J.08342930334296605.
- **My independent full audit:** rank4,piv `[0,1,3,6]`, brute ALL2400 bad0,MITM D153,hist sum153 identical; **Rφ`.6248792615130534` WORSE baseline by +.0657909812239; R₂`.13442345045714932` LOWER/better by −.1996429165218; R_J`.08342930334294518` lower/better by −.1683652641097; Rfull−`.14440468029020348` same** (permutation invariant); Z/Ea/target/Cfull same. Secondary R₂/R_J ordering tradeoff at much worse Rφ, **NOT record**. w2 best_R_J order `[0,9,2,3,4,5,6,7,8,1,10,11]` reported Rφ.6500220815977924/R₂.1470825224157375/R_J.0748744101376424 — also worse Rφ.
- Phase81 exact subset DP over **ALL12!** orders: identity global Rφ optimum; exact alt-order tie `[0,1,8,3,4,11,10,9,7,6,5,2]` same Rφ/R₂,R_J+.0008256786524 worse, not record. w1 order.log/swaps; w3 swaps66 best baseline/minR₂.13442345045714976; random50 best`.5990699749111297`.

## Completed/partial structural and gauge searches

- **w1 random-gauge structural SA both states complete:** main proposals14040,rank_reject8293,rank4=5747,hit_reject0,hit_pass5747,D_rebuilds5747,stats5747; b proposals14040,rank_reject8255,rank4=5785,hitpass5785,Dbuilds5785,stats5785; best both **Rφ`.5590882802896218`,R₂`.3340663669789743`,R_J`.2517945674526487`,D153,rank4**; archive baseline; complete True. No lower.
- **w4 independent deep search complete:** wall11.047s; evalcounts order41,gauge10,single_edits123,sa1452; sa_attempts4000,sa_accepted1452; best baseline `.5590882802896218`,D153,rank4; `genuine_below_baseline False`,delta6.66e−15,Rφ≤0 False; archive baseline; full MITM6+6 D rebuild/stats, hitting2400 on baseline+best, no D-slicing.
- **w3 gauge/probes:** rowGL8/sign4 valid all D153 best Rφ`.5590882802896151` ties; perm_swaps66 best baseline/minR₂.13442345045714976; perm_random50 best`.5990699749111297`; nonzero scaling10 invalid0 valid; replace1 100 trials valid13 best Rφ`.6038948188625723`,R₂.3863121127556082,D127–193; replace2 50 valid0; replace3 20 valid0; shears100 trials valid50 best Rφ`.5590882802896155`,R₂.33406636697896497,D123–161; lower_Rphi0.
- **w5 early audit:** `passFalse,audit_completeFalse,core_checks_passTrue` baseline MITM6/6 D153,hit2400bad0,Rφ`.5590882802896164`,R₂.3340663669789663,R_J.2517945674526225; no candidates present at its early time → superseded by later outputs and my audit.
- **PodE:** e-w3 explore log baseline D153 hist and float/Decimal80/120/160 baseline/order identity/alt tie only, no lower; w5 scripts scanning/auditing starting, no report yet; **roots S/E absent poll05:13:43.** Finite/partial overall → evidence only, **not negative proof; final state needed.**

## Audit and propagation

- Current target n12 D153 canonical K12 rank4,piv `[0,1,2,3]`,hit2400bad0; not stale. My full MITM/brute baseline+orders all D153/hist sum153/hitbad0; no D-slicing/shrunken transport/Phase78 fake shears; Python ints safe, no int64 overflow. Gauge rowGL/sign D153 exact ties not new; w2 best_Rphi same D/hist/metrics exact tie not record; w2 best_R₂ order secondary R₂/R_J lower at worse Rφ.624879 not record; w3 valid structural replacements D127–193 best Rφ.603895 worse, shears ties/worse; invalid scalings/replacements rejected. Exact Decimal vs float rounding≤3e−12 flagged; no false lower.
- **Propagation: none.** No new n12 lower. **n33=n21 D7721⊕n12** remains current own-w5 Rφ`1.5059860904577462`,D1181313 (=7721×153),rank11,Z25.39064982368501,R₂.9376453741756441 positive,R_J.6679634347429166,Rfull−.6125799994288696,Ea11.524287390302002,target6.786221902199703,Cfull.002083633774017888; brief/root rounded1.5059860904577344/.414; old n24 factor historical superseded. No new n33 record.
- Other records unchanged/positive: n12 D153,n15 D563,n18 D2069,n21 D7721,n24 D23163,n27 identity,n30,n36,n39,n42,n45,n48.
- Finite searches → no global/all-n proof; no Rφ≤0/no negative R₂/no proof/Θ; Rφ sole live relaxation all-n unproved; R₂ positivity refuted Phase46/47 remains; corridor unchanged; α(C7⁴) authority only `108≤α≤112` (Lean114), never upper; α(Q_H²)=21; θ open; **n2 global OPEN**; no Pod T; no pycache/npy from me (worker own pycache/dylib in scopes noted).

## Records

**n12 CURRENT D153 converged Decimal `.559088280289615205663…`, float~`.5590882802896151/.6152`,R₂.3340663669789712 positive,R_J.25179456745263584,Rfull−.14440468029020392,rank4,piv[0,1,2,3],hit2400bad0 — unchanged.** n33 current `1.5059860904577462` D1181313 unchanged/no propagation. Other records unchanged: n15 D563; n18 D2069; n21 D7721; n24 D23163; n27 identity; n30 `1.3749699121019736`; n36 `1.6343827662191206` D4346923; n39 `1.7670465138281628` D15974749; n42 `1.8937956203362614` D59613841; n45 `2.0462862832899127` D178841523; n48best `2.1906430246776196` D655752251; n9 `.429682791149` lower absolute; all positive. **Count 7. No complete proof; no corridor movement.**

Deliverables: `README.md`, `submission.json`, `submission.md`,
`scripts/build_submission.py`, `scripts/audit_p86_n12.py`,
`scripts/verify_lib_ref.py`, `outputs/independent_phase86_n12_audit.json`,
`outputs/verify_p86_n12_output.txt`, `outputs/prior_art_phase86.txt`,
`outputs/final_sha256.txt`. Pinned env; only in-scope writes; no
git/installs/pycache/npy from me.
