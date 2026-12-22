# w5_phase61_audit — Phase 61 D153 order/local-search audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-243** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase61/pod_s_spectral/w5_phase61_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** D153 baseline independently recomputed; no Phase61 worker outputs at audit time (only lead dirs+empty w3 dirs).

## D153 baseline (Phase60 w2 anneal_mut record) independently recomputed
K rows [[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]]: **rank4, nonzero2400, hitting bad0, D153, Z3.241831803464918**.
- **w5 independent:** Rφ=.5650165430524439, R2=.34329714899081676, RJ=.2573691867855956, Rfull=−.14757344989641386; Ea4.034708077850381,target2.3758887122106733,Cfull.10770974002124672.
- Lead canonical: Rφ=.5650165430592486,R2=.3432971489908265,RJ=.25736918678560894,Rfull same; differences ~6.8e−12/1e−14/1e−14 = rounding.
- **EC first6:** [.556706433843,.591846534834,.541617478245,.924832076191,.547904651756,.794501520745]. Full baseline recompute in `outputs/phase61_baseline_recompute.json`.

Targets: genuine Rφ<.5650165430592486 or ≤0; distinguish rounding noise; verify order/candidate integrity.

## Pending
No Phase61 w1/w2/w4 candidates/order optimizations/local searches (rank4/hitting2400/D/R2/Rφ/RJ/Rfull/orders) or w3 structure outputs present. Pass false pending outputs; no finite-only Θ claim.

## URGENT ADDENDUM — TWO WITNESSES INDEPENDENTLY VERIFIED
- **NEW w2 n12 Rφ record via order perm [0,1,2,4,5,9,3,8,11,6,7,10] on D153 K (K[:,perm]):** Kordered rows [[1,0,0,4,0,0,0,3,1,3,2,0],[0,1,0,2,0,2,0,6,4,3,1,0],[0,0,1,0,2,0,0,0,0,0,2,3],[0,0,0,0,0,0,1,3,0,5,0,0]]. Independent: rank4; all2400 nonzero hitting bad0; D153,Z3.241831803464918; **Rφ=.5642481330892419,R2=.33927419078881726,RJ=.25570378195422494,Rfull=−.1475734498964143**. Matches w2 .5642481330958686 to~6.6e−12 rounding. Beats old identity .5650165430592486 by .00076840997; **still >n9 .429682791149129; Rφ positive, no≤0**.
- **NEW w4 deep-negative R2 witness:** K rows [[1,0,4,1,5,6,0,0,1,6,0,6],[0,1,2,2,4,2,0,0,1,6,0,2],[0,0,0,0,0,0,1,0,0,3,3,5],[0,0,0,0,0,0,0,1,5,3,0,1]]. Independent: rank4,hitting2400 bad0,**D173**,Z3.241831803464918; **R2=−.09185907847529506,Rφ=.6263511276327378,RJ=−.15613534055480205,Rfull=−.2079607924803506**. Matches w4 R2−.09185907847529462 within4.4e−16 rounding; beats Phase46 R2 min −.09165432488815961 by ~.00020475; Rφ remains positive, no Rφ≤0.
- w1 still running/pending; search/order provenance report-level only; semi-audit; no finite-only Θ claim.

## w1 anneal_D153 outputs audited — NEW n12 Rφ record .5590882802896164
- K rows identity [[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]].
- **Independent w5 checks: rank4 over F7; all2400 nonzero hitting bad0; direct3¹² D enumeration D153; Z3.2418318034649185; clean p36.stats recompute exact match to w1:**
  **Rφ=.5590882802896164,R2=.3340663669789663,RJ=.25179456745262874,Rfull=−.1444046802902026**, Ea4.029036883450887,target2.372549157898806,Cfull.10772813676838937; EC=[.541818704187,.556821182853,.592125826196,.550606317717,.780160964863,.974934586534,1,.968896464983,1,1,1,1].
- Beats old D153 identity .5650165430592486 by .00592826277, D141 .5692533082091198 by .01016502792, and w2 ordered .5642481330958686; **still >n9 .429682791149129; Rφ positive no≤0**.
- Provenance: 02_anneal_diverse.py chain12 step711 (D153-seeded diverse SA+repair); full search74446 proposals,22165 valid,21701 unique RREFs,163.18s,36 chains+20 random penalty trials/9 random hits; archive top50 all D153 family; exact12! order DP confirms identity min .5590882802896164. Stochastic search not global proof; no Rφ≤0; semi-audit; no finite-only Θ claim.
