# Phase 79 / Pod S / worker `c7-s-w1` — additive lifts n27 = n21(D7721)⊕n6, n33 = n21(D7721)⊕n12

**Write scope:** only `runs/phase79/pod_s_spectral/w1_n27_n33/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line — both additive lifts validated; improve prior minima

- **n27 = current n21(D7721) ⊕ audited n6**: **R_phi=1.2437452145094783**, **D=84931=7721×11**, **rank9**, **hitting theorem**: all7^9−1=40353606 nonzero coefficient tuples hit, bad0. **Improves current n27 record/additive min `1.2465732363406032` by `.002828021831125`.** Direct p36 product stats match additive theorem within ≤4.17e−12.
- **n33 = current n21(D7721) ⊕ current n12(D153)**: **additive R_phi=1.5059860904577516**, **D=1181313=7721×153**, **rank11**, **hitting theorem**: all7^11−1=1977326742 nonzero tuples hit, bad0. **Improves previous additive min `1.5076336597110167` by `.001647569253265`.** D/Z direct Cartesian exact; metrics via additivity theorem from direct factor p36 stats (direct n33 stats not performed).

## 1. Factor verifications (direct, independent)

- **n21 current D7721** rows given (pivots[0,1,2,3,4,7,11]): full hitting823542 nonzero **bad0** (`n21_lib.hit_bad` full); D=7721 via full-kernel MITM split10+11 and independent split11+10; rank7; p36 stats: Rphi=.9468978101681351 (given .1681191; rounding), R2=.6035790071966884, R_J=.4161688672899029, R_full=−.4681753191386666, E_a=7.495250506851114, target=4.4136727443008965, C_full=.01934159298139173, Z=7.832192218161073.
- **audited n6 K6min** rows [[0,0,0,1,2,3],[3,1,2,0,0,1]]: direct D6 over727 grid=11; rank2; direct hitting all7^2=49 tuples nonzero48 bad0; Rphi=.2968474043413578,R2=.17195478994956304,R_J=.14589101945006377,R_full=.04817111107854677,E_a=1.7703915576058786,target=1.0425173858302763,C_full=.33598508935985066,Z=1.8005087623960394. Matches audited values.
- **current n12 K witness** located in Phase68/78 workspace scripts rows [[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]: direct D12 over531441 grid=153; rank4; direct hitting all7^4=2401 tuples nonzero2400 bad0; Rphi=.5590882802896164 (given .559088280290), R2=.3340663669789663,R_J=.25179456745262874,R_full=−.1444046802902026,E_a=4.029036883450887,target=2.372549157898806,C_full=.10772813676838937,Z=3.2418318034649185. Confirms current n12 D153 witness.

## 2. n27 witness/validation

Full K27 = blockdiag(K21, K6): first7 rows [K21 rows | 0_6] (7×27); rows8–9 [0_21 | K6 two rows]; full 9×27 rows in `01_n27_n33_build.json`.
- rank9; direct Cartesian D27=D21×D6 =7721×11=**84931**; Z=14.101930717569086 (product7.832192218161073×1.8005087623960394).
- **Direct p36.stats on D=84931,n=27** (7.55–8.62s): **Rphi=1.2437452145094783**; **R2=.7755337971460774**; **R_J=.5620598867441311**; **R_full=−.42000420806011984**; **E_a=9.265642064456992**; **target=5.456190130131173**; **C_full=.006498486846214761**; EC length27 in JSON.
- Additivity expected factor sums: Rphi1.2437452145094929; diffs Rphi−1.47e−14,R2−1.74e−13,RJ4.16e−12,Rfull0,Ea0,target0,Cfull0. Direct D84931 and Z match expected.
- **Full product hitting theorem** (explicitly stated): n21 full hitting823542 bad0 and n6 full hitting48 bad0 verified; K27 blockdiag rank9; coefficient pair(c21,c6) hitting flag=H21(c21) OR H6(c6); only (0,0) pair bad -> total7^9=40353607, good/nonzero40353606 all hit, bad_nonzero0. Method is OR factor hitting theorem, not a heuristic; no D-slicing of n21; n27 D is direct Cartesian product D21×D6 (exact block-diag solution set).

## 3. n33 witness/validation

Full K33 = blockdiag(K21, K12): first7 rows [K21 rows | 0_12] (7×33); rows8–11 [0_21 | K12 four rows]; full 11×33 rows in JSON.
- rank11; direct Cartesian D33=D21×D12=7721×153=**1,181,313** (built exactly, 0.16s); Z=25.390649823685003 (product7.832192218161073×3.2418318034649185).
- **Additive theorem metrics** from direct factor stats: **Rphi=1.5059860904577516**; **R2=.9376453741756547**; **R_J=.6679634347425316**; **R_full=−.6125799994288692**; **E_a=11.524287390302002**; **target=6.786221902199703**; **C_full=.002083633774017888**; EC=EC(n21)+EC(n12) length33 in JSON.
- Direct n33 p36 stats not performed (D=1,181,313×n33≈39M Python dict entries; not feasible in window); additivity theorem is exact for blockdiag product (EC concatenates; E_a,target additive; C_full multiplicative; R2,R_J,RPhi,Rfull additive). n27 direct stats empirically validates same theorem against factor sums.
- **Full product hitting theorem**: n21 full hitting bad0 and n12 full hitting2400 bad0 verified; rank11; only all-zero pair bad -> total7^11=1977326743, nonzero1977326742 all hit, bad_nonzero0. No D-slicing.

## 4. Comparisons / caveats

| lift | D | rank | R_phi | prior | improvement |
| :--- | ---: | ---: | ---: | ---: | ---: |
| **n27=n21(D7721)⊕n6** |84931|9|**1.2437452145094783**|n27 record1.2465732363406032|**.002828021831125**|
| **n33=n21(D7721)⊕n12** |1181313|11|**1.5059860904577516**|previous additive min1.5076336597110167|**.001647569253265**|

- Both Rphi positive, no Rphi≤0 found; no finite-only `Theta(C7)` claim; corridor unchanged. Product order identity; blockdiag interleavings preserve additive metrics (factor order fixed).
- D and rank exact blockdiag; hitting proof method stated (factor full hitting OR theorem); n27 direct stats; n33 additive theorem; no claim direct n33 stats.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `n21_lib.py`, `01_n27_n33_build.py` (9.5s total).
- `outputs/01_n27_n33_build.json` (full K27/K33 rows, EC, factor/direct/expected metrics, diffs, hitting counts), `summary.json`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
