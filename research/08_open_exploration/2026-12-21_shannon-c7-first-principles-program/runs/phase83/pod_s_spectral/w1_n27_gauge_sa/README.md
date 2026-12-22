# Phase 83 / Pod S / worker `c7-s-w1` — frozen partial structural/gauge SA on n27 D84931 (no lower)

**Write scope:** only `runs/phase83/pod_s_spectral/w1_n27_gauge_sa/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line (frozen at wrap; no lower)

Target CURRENT n27 = n21(D7721)⊕n6best, K27 9×27, rank9, baseline D84931, baseline Rphi lead1.2437452145094772; independent p36 baseline Phase81 1.2437452145094783.
- **Seed full-kernel MITM split13+14 on full9×27 K27**: D=84931, Z=14.101930717569086, full safe stats **Rphi=1.2437452145072143**, R2=.7755337971430407, R_J=.5620598867412063, R_full=−.42000420806011984, E_a=9.265642064456992, target=5.456190130131173, C_full=.006498486846214761 (7.41s MITM +0.26s bitmask + stats).
- **Exact full bitmask hitting over all F7^9=40,353,607 coefficient tuples**: good_all40,353,606, bad_all_incl_zero1, **bad_nonzero0**; validated prototype against direct counts for rank4 random tests (5/5) and known n21/n24/n6.
- **Structural/gauge SA partial:** 4 total proposals; 2 hitting-valid structural candidates with **D changed**, both Rphi higher than baseline:
  - main ch0 step2: **D=86735, Rphi=1.3085107221326338**, R2=.7844403088804555, R_J=.5675050207540009 (higher by .0647655).
  - b ch0 step0: **D=107291, Rphi=1.290169643569202**, R2=.8403574895950507, R_J=.5714344207019186 (higher by .0464244).
- **NO lower candidate and no Rphi≤0 found.** Best remains baseline D84931,Rphi1.2437452145072143 safe (p36 1.2437452145094783). No structural D decrease; D allowed to change and did increase for the two valid candidates.

## 1. Final frozen counts

| worker | chain/step | proposals | rank9 | sample screen reject | screen pass | full bitmask checks | hit reject | hit pass | full MITM D rebuilds | stats | sec |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| main `02_state.json` |0/2 |3 |3 |0 |3 |3 |2 |1 |1 |1 |11.79 |
| b `02_state_b.json` |0/0 |1 |1 |0 |1 |1 |0 |1 |1 |1 |10.00 |
| **total** | — |**4** |**4** |**0** |**4** |**4** |**2** |**2** |**2** |**2** | — |

- All states `complete=false`; frozen after first structural evaluations; archive top20 saved (baseline + one structural candidate each). No IMPROVED lines; best=baseline both workers.
- Structural proposals included single/two-entry edits, column shear/twist, column replacement, crossover/row replacement, coupled row+column edits, line-block twists, random row GL gauge; rank9 required; sample screen of3000 random coefficient rows then exact full bitmask hitting for passing proposals; hitting-valid proposals get full-kernel MITM13+14 D rebuild from full K27 and safe stats. Baseline seed full verified as above. No D slicing.

## 2. Method / timings

- Full hitting `hit_bitmask.py`: exact meet-in-middle bitsets over all F7^9 coefficient vectors split4+5; allowed values S={0,1,2,5,6} (avoid hit{3,4}); intersection over all27 coordinates; counts survivors, badnonzero=count−1; **0.26s** per full check (vs direct40M matmul infeasible). Validated against direct enumeration rank4 and known n6/n21/n24.
- Full D `n27_full_lib.py`: full-kernel MITM split13+14 over allF7^9 syndromes; **~7s** per K27; output D size can change with K (86735/107291 observed); no factor decomposition/slicing assumed.
- Stats: order-safe fast prefix stats (0~0.13s/D) used for ranking; baseline p36 Phase811.2437452145094783; structural candidate values safe; no lower candidate requiring p36 revalidation.
- Proposal counts low because job frozen early after2 valid structural evaluations; remaining chains not run.

## 3. Limits

- Frozen partial: only chain0 main/b; no lower found; no global n27 minimum proof; no R_phi≤0 counterexample; no finite-only `Theta(C7)` claim; corridor unchanged. Dynamic D allowed and observed; hitting full bitmask on all screen-pass candidates; baseline full MITM; structural candidates full MITM.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `n21_lib.py`, `n27_lib.py`, `n27_full_lib.py`, `hit_bitmask.py`, `01_seed_validation.py`, `02_gauge_sa.py`.
- `outputs/01_seed_validation.json`, `02_state.json`, `02_state_b.json`, `summary.json`, logs `gauge_sa_main.log`, `gauge_sa_b.log`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
