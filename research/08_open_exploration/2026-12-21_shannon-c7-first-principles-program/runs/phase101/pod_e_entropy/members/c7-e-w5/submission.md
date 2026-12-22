# p101-w5 — Phase101 PTC audit submission

**Verdict: FAIL / INCOMPLETE on the Phase101 core p_+ target at finalize snapshot.** No D_B-specific proof that `p_+(ℓ)≤p*` and no counterexample `p_+(ℓ)>p*` was delivered by w1/w2/w3. Only heuristic searches (w1/w2) and a full-subspace theorem (w3) that does **not** apply to the D_B measure exist. Base D_B data, exact Z, coordinate distributions, and exact gain/threshold constants are independently verified. Recurrence-only, not Θ(C7); corridor unchanged.

## Key evidence
- **Base verified independently** from Phase100 w1 D arrays: dim W 13/14/19, |D_B| 7721/22755/355543, pairs 3860/11377/177771, Z = 7.8321922181610704917… / 10.5094734419566001830… / 18.9223990204113230301…. Matches w1 `01_prep` and w2 `01_prepare`.
- **w1 FFT defect:** `02_search.py enumerate_support` omits the r=0 Fourier term `(2/7)(1−1/Z)` = 0.249234807459 / 0.258527929777 / 0.270615022381. Logged support values are `p_+ − offset`, argmax t unaffected. Corrected support candidates: n21 0.49685349459083358648…; n24new 0.49845663482408279049… (p2=.0632865452, G21=−.004699871858, G12=−.004275135362); n30new 0.49928342148945988092… (G21=−.007276284436, G12=−.007390093372). All ≪ p*=.5260475418008435.
- **w2 candidates exact-checked** (greedy→pivot transform from w2 Phase100 D): every `search_*.json` p_+ matches to ≤1.9e-13 and G21/G12 to ≤1.3e-15; max p_+ .4984566348240896 (n21 .49685349459, n30new .48032665/.45468709) < p*. `search_bin` is heuristic ILS (`search.cpp`), not a proof.
- **w3 FAIL_SCOPE:** `01_fourier_certificate.json` proves `P1(L)<p*` for the **full-subspace** measure `Z=Σ_{y∈W}u^{wt(y)}` over all 7^dim vectors using `F(3a)>0`. D_B is a sparse signed-ternary negation-closed subset of size 7721/22755/355543 with `Z_B=1+2Σpairs u^w`; the theorem gives no bound on `P_B(ℓ=±1)` on D_B. No D_B-specific certificate.
- **w5 independent hillclimb** (seeds 1010501–1010503): n21 .48538875, n24new .4984566348240829, n30new .45385109; no counterexample.
- **Deliverables incomplete at snapshot:** w1/w2/w3 had no README/submission and no rigorous D_B BnB/ILP result or counterexample output; w3 only the wrong-measure certificate.

Artifacts: `README.md`, `submission.json`, `scripts/{audit_lib.py,01_independent_search.py,02_audit.py,03_verify_w2_candidates.py}`, `outputs/{01_search.log,01_independent_search.json,02_audit.json,02_audit.log,03_w2_candidates.json,03_w2_candidates.log,final_summary.json}`.
