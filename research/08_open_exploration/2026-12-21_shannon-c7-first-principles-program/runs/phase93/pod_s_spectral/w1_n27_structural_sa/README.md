# Phase 93 / Pod S / worker `c7-s-w1` — frozen partial structural SA around current n27 D97,243: no lower

**Write scope:** only `runs/phase93/pod_s_spectral/w1_n27_structural_sa/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes. Full-kernel MITM/direct D rebuild; full exact bitmask hitting; no D-slicing.

## Bottom line (frozen partial at wrap; no lower)

Target CURRENT n27 = n18 D2069 ⊕ n9 Kopt D47 (blockdiag K18,K9A), block-identity rows given.
- Seed validated full-kernel: **rank9, piv[0,1,2,3,5,9,18,20,22], D=97,243, Z=14.101930717569086**; **exact full bitmask hitting over all7^9=40,353,607 coefficient tuples: good40,353,606, bad_all_incl_zero1, bad_nonzero0**. Safe stats Rphi=1.239113990873956,R2=.6637649222933453,RJ=.45875967978371346,Rfull=−.49065779007062194,Ea9.402983011123716,target5.537065077863116,Cfull.006432401750847484 (p36 direct Phase91 Rphi1.2391139908766657; expected1.23911399087673914; rounding differences ~e−12/e−14).
- **No lower candidate and no Rphi≤0 found.** Best remains baseline D97243,Rphi safe1.239113990873956 / p36 1.2391139908766657 / expected1.23911399087673914.

## 1. Frozen counts

| worker | complete | chain/step | proposals | rank_reject | rank9 | screen_reject | screen_pass | full bitmask checks | hit_reject | hit_pass | full MITM D rebuilds | stats | sec |
| :--- | :---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| main |false |1/2 |9 |1 |8 |0 |8 |8 |1 |7 |7 |7 |83.69 |
| b |false |2/2 |15 |0 |15 |0 |15 |15 |8 |7 |7 |7 |86.01 |
| **total** | — | — |**24** |**1** |**23** |**0** |**23** |**23** |**9** |**14** |**14** |**14** | — |

- Proposal mix: random row GL9 gauge, single/two/multi-entry edits, column shears/replacements, block/coupled row-column edits, row replacement/crossover, coordinate order swaps, twists; rank9 required; sample screen3000 then **full exact bitmask hitting all7^9** for every screen-pass proposal; every hit-valid candidate gets **full-kernel MITM13+14 D rebuild from full9×27 K** and safe stats; D/rank allowed change.
- **D did change** for many hit-valid structural candidates: observed D95457,96939,97243,98277,99011,99391,103023,103323,107763,121981,130471 etc; **all had Rphi higher than baseline** (e.g. main ch0 best candidate D99391 Rphi1.269505854; b D98277 Rphi1.3178048; other candidates1.25–1.84). No candidate with lower Rphi; archive top20 per worker all baseline best; no IMPROVED history.
- States complete=false, frozen at main chain1 step2 / b chain2 step2. Top archive per worker includes baseline plus higher structural candidates; no lower witness.

## 2. Seed/input validation (`01_seed_validation.json`)

K27 rows: first6 rows K18 in cols0..17 + six zeros; last3 rows K9A in cols18..26 +18 zeros. Rank9,piv[0,1,2,3,5,9,18,20,22]; full MITM13+14 D97243 (5.58s), Z14.101930717569086; full bitmask hitting good40,353,606 bad_all1 badnonzero0; safe Rphi/R2/RJ/Rfull/Ea/target/Cfull above.
- No lower found ⇒ no propagation triggered (n48,n69,n90,n111... unchanged; old n27 record current baseline remains). No finite-only `Theta(C7)` claim; partial SA only; no Rphi≤0.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `n21_lib.py`, `n27_lib.py`, `n27_full_lib.py`, `hit_bitmask.py`, `seed_data.py`, `01_seed_validate.py`, `02_structural_sa.py`.
- `outputs/01_seed_validation.json`, `02_state.json`, `02_state_b.json`, `summary.json`; logs `structural_sa_main.log`, `structural_sa_b.log`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
