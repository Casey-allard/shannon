# c7-v-w5 (Phase 64) — Iq exact formula/catalog independently verified; ratios **17.7058–21.4968** on pure/products; **NEW max-ratio outlier D133 21.6182587211** (valid rank4/hit bad0/D133, K rows in docs; Rφ.564095342254, not a new Rφ record) > D153v2 21.496772 but **<22**; no unboundedness/Rφ→0 blowup in tested q. G≥0 identity `Iq+Rφ+G=H(p)−target`; positivity alone gives no dimension-free C; C=22 empirical only/unproved. **Weak-TRMI bridge fails for β=1/8**: Rφ≤H−L, Iq≤C Rφ ⇒ H−L≥Iq/C, but 1/8 requires C≤8 while all known ratios>17.7 (even C=22 gives only β≈.045). w3 D149/D171 table errors and n9 Z copying flagged. No Θ proof/counterexample; Rφ sole live relaxation unproved; R₂ positivity refuted; α record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables (entry count **6 candidates**): `README.md`, `submission.json`,
`submission.md`, `scripts/build_submission.py`, `scripts/audit_iq_ratios.py`,
`scripts/verify_D133_outlier.py`, `outputs/prior_art_phase64.txt`,
`outputs/independent_iq_ratios.json`, `outputs/independent_phase64_D133_outlier.json`.
Pinned env; only in-scope writes; no git/installs/pycache; no npy from me.

## 0. Iq formula and catalog ratios — independently recomputed

- Kernel `K_x(y)=p_y W_xy/m`; **`Iq=I(X;Y)=H(p)−H(Y|X)=logM+H(q)−ΣqE H(row)`**,
  M=7^{n−rank}, H(p)=logM+H(q), H(Y|X)=ΣqE H(row).
- Pure uniform vertices q=δ: H(q)=0, H(p)=logM=(n−rank)ln7;
  H(Y|X)=lnZ+target=HminusL+target; **Iq=logM−lnZ−target**. HminusL=lnZ
  verified: n3 .2940346,n6 .5880693,n9 .8821039,n12 1.1761385,n15
  1.4701732,n18 1.7642078,n21 2.0582424,n24 2.3522771.
- My `scripts/audit_iq_ratios.py` → `outputs/independent_iq_ratios.json`:

| crystal | Iq | Rφ | Iq/Rφ | G |
|---|---:|---:|---:|---:|
| n3 line |3.147748615734|.152490662954|20.6422383821|.1415439724|
| n6 K6min |6.153053939650|.296847404341|20.7280031749|.2912218664|
| n9 C0 |9.143809173184|.516431574789|**17.7057515837 min**|.3656723313|
| n9 C1 |9.084897059945|.429682791149|21.1432648621|.4524211150|
| n12 D153v2 |12.018593493062|.559088280290|**21.4967723645**|.6170502612|
| n12 D141opt |12.146232673254|.569253308209|21.3371314634|.6068852333|
| n12 D149 old |12.128089007315|.661998980405|18.3204043606|.5141395611|
| n12 D171 negR2 |11.960252160379|.631184166760|18.9489103026|.5449543747|
| n15 new |15.166342108796|.711578943243|21.3136465782|.7585942336|
| n18 new |18.171647432712|.855935684631|21.2301552079|.9082721276|
| n21 new |21.103490553006|.988771071439|21.3431512739|1.0694713762|
| n24 D153² |24.037186986124|1.118176560579|21.4967723645|1.2341005224|

n24 n15×n9 ratio21.2494981983; n24 n12×K6² ratio21.1008485508.
Matches Pod S w1/w2/w4 and Pod V within rounding.
- **Errata flagged:** Pod S w3 README table D149/D171 ratios are wrong
  (12.0760/18.346 and 11.960?/18.7389) vs authoritative w2/w1/w4 and
  formula: D149 Iq12.128089/ratio18.320404; D171 Iq11.960252/ratio18.948910.
  n9 Z correct2.4159773526158603, not n12 Z3.241831803464918.

## 1. NEW max-ratio outlier D133 — independently validated

K rows `[[1,0,0,0,2,0,0,2,0,4,5,4],[0,1,0,0,2,0,0,0,0,3,5,0],
[0,0,1,0,2,4,0,0,0,0,0,0],[0,0,0,1,3,0,5,3,4,6,4,4]]`, order identity.

- My `scripts/verify_D133_outlier.py` →
  `outputs/independent_phase64_D133_outlier.json`: **rank4; all2400 brute
  hitting_bad0; D133**; weight_hist `{0:1,3:4,4:4,5:2,6:10,7:22,8:20,
  9:32,10:26,11:4,12:8}`; Z3.241831803464918, E[a]3.7298744685886014,
  target2.196383598737044, Cfull.11183461103109141; **Rφ=.5640953422540904,
  R₂=.34586434164697977, R_J=.28368175649036687,
  Rfull−.005649412450479563, Iq=12.194759052223652,
  ratio=21.618258721112895.**
- Matches Pod S w1 archive max `.21.618258721112877`, Pod S w5 D133
  verification, Pod V w4 audit `.21.618258721112895`.
- **Exceeds prior max D153v2 ratio21.4967723645 by .1214863566 and exceeds
  C=21.5/21.6; still BELOW22.** D133 Rφ.564095 > current n12 record .559088,
  so **not a new Rφ record**; positive R₂/Rφ; no Rφ≤0/no counterexample to
  C=22. Archive197 candidates top three D133 variants same ratio. Empirical
  lower bound C≥21.6182587; C=22 plausible/conservative only, unproved.

## 2. Boundedness and weak-TRMI bridge — conditional/refuted as stated

- **Identity:** G(q)=ΣqE[H(row)−φ(C)]≥0 since H(row)≥φ(C).
  **Iq+Rφ+G=H(p)−target**; hence Iq≤H(p)−target−Rφ and
  `Iq/Rφ≤(H(p)−target)/Rφ−1`. Pure n12 D153 G=.6170502612; pure bound
  `(logM−target)/Rφ−1=22.60`, actual21.4968. Mixtures add H(q)≤3ln7, crude
  bounds~37–40. Verified G values table positive.
- **Empirical:** all known pure/product ratios17.7058–21.4968, D133 outlier
  21.6182587; all<22. No tested q/mixture has ratio>vertex; no Rφ→0 blowup
  observed. **C=22 holds all tested; no proof universal Iq≤22Rφ or any
  dimension-free C.** Positivity alone insufficient: bound contains
  (H(p)−target)/Rφ with H(p) growing ~((1−rank/n)ln7)n; if Rφ can be tiny
  positive relative to n ratio unbounded. Need uniform Rφ≥c n or joint
  H(q)/G/Rφ estimate; unproved. Crude per-symbol Rφ≥c n would give
  C≤ln7/c−1 (~40.77 at c=.04659), rank-aware pure n12 gives22.60.
- **Bridge:** Rφ≤H−L=lnZ (since H−L=H(Y|X)−target and
  Rφ=ΣEφ−target≤H(Y|X)−target). If Iq≤C Rφ then H−L≥Iq/C, i.e.
  weak TRMI β=1/C (nΔ=H−L≥β Iq). **To reach β=1/8 need C≤8. All known
  ratios18–21.62≫8, so Iq≤8Rφ is false on known crystals; no bound with
  C≤8 can hold.** Even a proven uniform C=22 gives only β≈1/22=.04545,
  much weaker than1/8. **Positivity of Rφ alone yields no C and no weak
  TRMI via this bridge.** This does not refute TRMI/Θ; no proof/counterexample.
- **Adversarial searches:** Pod S w2 n9 C1: 342 rays×6t=2052 evals +
  sparse/Dirichlet/SLSQP total2156 evals12.2s; max stays C1 vertex
  21.1432648626; rays t1e−5 21.1388,t.00120.85,t.05 14.93,t.2 9.66,t.5 7.83,
  t.9 12.01 all≤vertex. C0 rays2052 evals6.1s best ratio11.85298<C1 vertex
  (extra C0 search cut not saved). C2/C3/C4 vertex ratios19.028/19.349/
  19.225 lower. w4 coset:342 single coset max20.74556<vertex;120 random q
  max20.925566 near-vertex support[33,297] weights[.99947331,.00052669],
  Rφ.4341003556>vertex,Iq9.0837957169,Hq.00450248,R₂.2629275897; random k2
  ratio6.1117. No q ratio>vertex/no Rφ→0. Archive197 max D13321.6183.
  **Finite searches not global/all-n proof.**

## 3. Carried/hygiene

- Records: n3 `.152490662954`, n6 `.296847404346`, n9 `.429682791149`, n12
  D153v2 `.5590882802896169`, n15 `.7115789432432664`, n18 `.855935684630974`,
  n21 `.988771071438747`, n24 best1.118176560579232; all positive (larger n
  records above n9 as absolute). R₂ positivity refuted Phase46/47
  (most-negative −.098152577055 D149); Rφ sole live relaxation all-n
  unproved. α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; θ(Q),θ-tightness,Θ(C7) open; corridor
  unchanged. c_H=.027083737 stands; corrected mixture Rfull=.403201620267,
  Rrep=.502365052926; c_cap retracted; Q baseline w4 vertex `.159996678354`;
  p2 min sampled P2 R_J/B₂.
- **Hygiene:** roots absent at our poll; no pycache phase64 at poll; no npy
  from me; no Pod T. w3 table errors/n9 Z copying flagged; w2 thresholds
  omitted D133 (w1 summary includes it) flagged. C≈21.5 from w3 invalidated
  by D133; C=22 still holds tested. **No complete proof; no corridor
  movement.**
