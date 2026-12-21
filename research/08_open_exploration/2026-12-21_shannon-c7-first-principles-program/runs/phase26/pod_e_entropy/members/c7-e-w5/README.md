# c7-e-w5 — Phase 26: universal X-slice superadditivity REFUTED; arbitrary n2 R_J negative; n1 nonnegative

**Member:** `c7-e-w5` (Pod E, lead `c7-pod-e`). **Timeline:** `tree-6be26c8968d658d3`, task `task-146`.
**Harness:** `PASS`, **5/5 checks** (`outputs/ptc_phase26_report.json/.txt`).

**Verdict.** Universal superadditivity `R_J(p) ≥ Σ_a w_a R_J(p_a)` is **FALSE** for arbitrary p. Independent recomputation reproduces:
- **w3 sparse6 n2 p** support `[15,30,35,36,40,41]`, weights `[.0030055245,.3862063932,.2562960553,.1029472189,.1041627264,.1473820817]`: parent `R_J=.2305515243`, weighted slice `R_J=.3107921780`, **Δ=−.0802406537**.
- **w1 sparse5 n2 p**: parent `R_J=.0584926579`, weighted `.1770378937`, **Δ=−.1185452358**; w1 n2 search `4686` samples: `945` negative Δ, `12` negative `R_J` min `−.0015726748`.
- **w2** reports n2 min Δ `−.1209107858` (`R_J=−.0074102722` stored best); n2 targeted `4000`: `361` neg Δ, `83` neg `R_J`. **Audit flag:** our independent evaluator on w2's stored `best_RJ` p gives `R_J=+.0060566445, Δ=+.0060566445`, and on stored `best_Delta` p gives `R_J=.4085289341, Δ=+.0687926196` — w2 stored values are NOT reproduced under normalized conditional q; w2 numeric minima need recalculation/likely normalization mismatch. The qualitative refutation stands via w3/w1, which match exactly.
- **w3** reports arbitrary n2 `R_J` negative min `−.00258948496` (random), stored worst-negative p independently reproduced `R_J=−.00153229795, R2=−.00134099458`; w3 random Δ n400 neg54 min `−.0512159015`; sparse n300 neg45.
- **w4** n4 random arbitrary p negative level surplus `−.0101338993` (support16; `negative_surpluses` list); face/known rows positive.
- **n1** arbitrary `R_J` nonnegative in 1600 samples, min `−2.2e−16` rounding; point masses/hard-core equality `R_J=0`.
- **Face u1 points positive surplus:** H `.081251211` (slice 0); p2 `R_J=.234696531`, weighted slice **`.1204818726`** (exact; w2 phase25 `.110084` WRONG), surplus `.114214659`; p1² `.409999807/.204999903`; p1³ `.614999710/.409999807`; p1⊗p2 `.439696435/.234696531`; uniform n2 `.703599411/.703599411`; uniform n3 `1.407198822/.703599411`; S62/S65/p* evaluated at u1 have `R_J=.168147906/.187419695/.213209432`, weighted `.116162356/.126359103/.145039359`, surplus `.051985550/.061060592/.068170073` (match w1/w4). S62 s=.6 value `.210744610` is a different kernel.

**Iteration.** Identity `R_J(p)=Σ_leaf mass R_J(n1 leaf)+accumulated surplus` holds numerically (residual 0), but surplus is not universally nonnegative: sparse6 leaf weighted `.310792>parent .230551` (surplus `−.080241`); w4 n4 random level surplus `−.010133899`. Equality families: point masses, hard-core supports where W restricted diagonal, and p=δ_a⊗q with one slice weight1 (`R_J(p)=R_J(q)`, Δ=0). Iteration to n1 cannot prove `R_J≥0` for arbitrary p (n2 `R_J` itself negative) nor a linear gap.

**No all-n proof; no proof of arbitrary-p positivity; face/P_n positivity not refuted; no invalid support-E L; no unconditional Θ claim; corridor unchanged; EOH out of scope.**

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase26_harness.py` (py3.15.0,numpy2.5.4,scipy1.19.0; writes only here).
