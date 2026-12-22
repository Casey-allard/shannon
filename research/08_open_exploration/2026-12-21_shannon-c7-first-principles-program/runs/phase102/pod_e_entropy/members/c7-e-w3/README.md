# Phase102 / Pod E / worker c7-e-w3 (p102-w3) — F2 factor reduction, independent exact verification, BnB audit

**Scope:** writes only under `runs/phase102/pod_e_entropy/members/c7-e-w3/`. Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Recurrence-only; **no Θ(C₇) claim; corridor unchanged**.

## Bottom line

- **No counterexample** to all-ℓ `P1≤p*` for B=n24new/n30new found. Best known p₁ remain `.4984566348240831` (n24new) and `.5101904411334427` (n30new), both < p*=`.5260475418008435153…`.
- **No completed rigorous all-ℓ bound for n24new/n30new by me.** My F2-reduced BnB for n24new is a partial run (1M nodes, not a proof); decoupled coset-only bounding fails (coset alone reaches `.8324587 Cw > p* Cw`). n30new full BnB not attempted.
- **Exact F2 reductions derived and verified** (n24new: W₂₄=W₂₁⊕⟨(r,x₀)⟩, objective = D21 part + 2u³·coset part over (t∈F7¹³,σ∈F7); n30new: y∈D9 rows grouped by y5=±1/0, sizes 11·7721+18·7517·2=355543). New exact algebraic identity: **C_+ weight sum equals Z21 in the field** (polynomial congruence mod minimal polynomial m(u)=u³−2u²−u+1), likewise Z24=(4u²+2u−1)Z21 and Z30=(Sy0+2Sy1)Z21.
- **Independent exact verification 65/65 + validator 33/33**: D sizes 7721/22755/355543, dim W 13/14/19, rank K 7/8/10, Z, p*, θ_B, F2 block structure, exact 120-digit Decimal residue distributions and gains for the best candidates.
- **AUDIT FINDING (important):** Phase101 w1 `bnb_bad.cpp` calls `dfs(1,0,t)`, which fixes `t[0]=0` and only branches `t[1..d−1]`; I recompiled it and reproduced w1's n21 JSON **exactly** (nodes 11,951,440, pruned 10,244,089, minPrunedAcc .34627434183638106). Therefore the Phase101 "complete exhaustive over all t∈F7¹³" n21 proof is **unsound as written** (it covers only the hyperplane t₀=0). Corrected solver `scripts/bnb_w3.cpp` enumerates with `dfs(0)`; corrected n21 run did NOT complete in 300 s (69.2M nodes, complete=false; see `outputs/04_bnb_n21_corrected.json`).

## 1. Independent verification (`scripts/01_verify.py` → `outputs/01_verify.json`, 65/65 PASS)

- p* recomputed from Decimal cos(π/7) via Taylor with 120-digit precision: matches the given 80 digits; u=1/(2cos π/7); minimal polynomial m(u)=u³−2u²−u+1 holds to 1e-114.
- Raw `D_*.npy`/`wt_*.npy`/`K_*.npy` from Phase100 w1: entries ⊆{−1,0,1}, exactly one zero row, ± symmetric, weights = Hamming weights, `K D^T≡0 mod 7`.
- dim W = F7-rank(D) = **13 / 14 / 19**; rank K = **7 / 8 / 10**; ker dims 14/16/20 (W strict in ker).
- Z = Σ_{rows} u^{wt} = **7.8321922181610704917… / 10.5094734419566001830… / 18.9223990204113230301…**; pair counts 3860/11377/177771; Z=1+2Σ_pairs u^w.
- Thresholds θ_B=1−1/Z_B−p*: n21 `.34627428430536111999…`, n24new `.37880021241605804064…`, n30new `.42110503653125305420…`.
- Exact residue distributions (rows weighted u^{wt}/Z, best found candidates):

| B | a | p0 | p1 | p±1 | p±2 | p±3 | G21 | G12 |
|---|---|---|---|---|---|---|---|---|
| n21 | e10 | .50314650540916641352 | .21187192704038198 | **.49685349459083358648** | 0 | 0 | +.00029579490118985927 | +.00176477157008452460 |
| n24new | e0+e13 | .43825681997496280259 | .28607392811518772 | **.49845663482408279050** | .06328654520095440692 | 0 | −.00469987185808828439 | −.00427513536190695178 |
| n30new | e22 | .48980955886655727882 | .26239184398889338 | **.51019044113344272118** | 0 | 0 | +.00030373486906307363 | +.00181214300723123622 |

  (p1 column = probability of residue +1; p±1 = p1+p6. G_A=δ_A p±1−loss2_A p±2−loss3_A p±3 using full-precision δ from Phase100 w1 and l2/l3 from Phase101 w3.)
  All p±1<p*; G_A<δ_A p* (δ21p*=.00031317517606732269, δ12p*=.00186846576785676557). Note G_A≤δ_A p±1 always, so a universal p±1≤p* bound would immediately give the full gain bound G_A≤δ_A p*; verifying losses separately is unnecessary for that inequality.
- F2 block structure verified against raw arrays:
  - n24new: y-block rows {−r,0,r}, r=(1,1,−1); counts 7517/7721/7517; y=0 x-set is exactly D21; y=±r x-sets are ±C_+, |C_+|=7517; wt(y,x)=3+wt(x) on the coset.
  - n30new: 47 distinct y rows; y5 raw values counts (−1):18,(0):11,(+1):18 distinct y; row counts 18·7517+11·7721+18·7517=355543; y5=0 x-set exactly D21; y5=+1/−1 x-sets are C_+/C_− with ± symmetry. Z30 identity verified.
  - W21 flag basis (greedy low-weight from Phase101 w1) reproduced exactly: `λ=z@B^{-1}`, `Lf=B@L`, `Y=λ@Lf`.

## 2. Exact F2 reductions (rigorous identities)

### n24new
W24 = W21 ⊕ ⟨(r,x0)⟩ (dim 14 = 13+1). Any ℓ∈W24* is determined by
`t=(ℓ(b_j))_{j=0..12}∈F7¹³` on the flag basis of W21 and `σ=ℓ(r,x0)∈F7`.
For D21 pairs `(0,x)`: residue `λ(x)·t`; for coset pairs `(r,x)` with `x=x0+w, w∈W21`: residue `σ+λ(w)·t`.
Therefore with pair weights `q=2u^{wt}/Z24`:
`Z24·p_+(ℓ) = good_D21(t) + 2u³·good_C(λ_C·t+σ)`, where `good_D21(t)=Σ_{D21 pairs}2u^{wt x}1[λ·t∈±{1}]` and `good_C(...)=Σ_{x∈C_+}u^{wt x}1[σ+λ_x·t∈{±1}]`.
`02_build_bnb24.py` builds these rows; its row evaluation at the best candidate reproduces `.498456634824096` vs direct `.498456634824083` (1.3e-14 summation difference). Random-functional identity checked in validator: direct vs reduced agree to <1e-8 for 5 random a∈F7²⁴.

### n30new
For `a=(s,m)` with `s∈F7⁹, m∈F7²¹`, group rows by distinct `y∈D9`:
`Z30·p_+(a) = Σ_{y∈D9, distinct} u^{wt(y)} · good_{X(y5)}(m·x+s·y)`, where `X(0)=D21`, `X(+1)=C_+`, `X(−1)=C_−`; and `a` restricted to W30 has effective dimension 19 = 13 (m on W21) + 6 (y-projection).
Random-functional identity checked in validator (direct 355543-row sum vs D9-class decomposition) to <1e-7 for 4 random a∈F7³⁰.

### Exact algebraic identities modulo m(u)=u³−2u²−u+1 (u=1/(2cos π/7))
- `Σ_{x∈C_+}u^{wt x} ≡ Σ_{x∈D21}u^{wt x}` as integer polynomials mod m(u) (verified exactly on integer weight histograms). Histograms differ (C_+ sizes 7517 vs D21 7721; C_+ has weight-1 rows while D21 min nonzero weight 3), so this is a field identity of weight enumerators, not a weight-preserving bijection; push-forward distributions for general m do not coincide (checked). Consequences: `Z24=(4u²+2u−1)Z21`, and in n30new `Z30=(Sy0+2Sy1)Z21` where `Sy0=Σ_{y∈D9,y5=0}u^{wt y}`, `Sy1=Σ_{y∈D9,y5=1}u^{wt y}`.
- Consequence: a separate coset bound `good_C≤p*·Cw` would combine with the n21 bound to give n24new `p_+≤p*`; but it is FALSE (coset-only max found `.8324587 Cw`), so coupling between D21 bad mass and coset good mass is essential.

## 3. BnB audit and corrected/partial runs

- Phase101 w1 `outputs/06_bnb_n21.json` claims complete BnB over all t∈F7¹³. Source `scripts/bnb_bad.cpp` main calls `dfs(1,0.0L,t)`; in `dfs(k)`, rows at depth k are evaluated with `t[0..k-1]` then branches on `t[k]`, so called at k=1 it has `t[0]=0` fixed and branches only `t[1..12]` (12 free coordinates). Compiling the exact Phase101 source and running it on `bib_n21.txt` reproduces w1's JSON **bit-for-bit in counters**: nodes=11,951,440, pruned=10,244,089, leaves=0, minPrunedAcc=.34627434183638106, complete=true. Conclusion: the 38 s run covers only the 6/7 of functionals with t₀=0; the Phase101 n21 all-ℓ proof is unsound as documented.
- Corrected solver `scripts/bnb_w3.cpp`: `dfs(0,0)`; at entry k evaluates rowsAt[k] determined by t[0..k−1], canonical first-nonzero {0,±1} (values 0,1,2,3), all 7 later; node/time caps, no silent truncation (`complete` flag). Used long double.
- Corrected n21 run (`outputs/04_bnb_n21_corrected.json`, 300 s cap): 69,206,016 nodes, pruned 59,319,435, leaves 0, badleaf 0, **stopped=true, complete=false**, elapsed 301.3 s, minPrunedAcc .34627429237846302224 (minSlack vs theta 8.07e-9). No leaf violation in the explored part, but the corrected all-t n21 BnB did NOT finish within 300 s; therefore the Phase101 n21 all-ℓ bound is **NOT established** by this run. (Presumably most pruning-hard work is the t0≠0 branches; for t0=0 the buggy run took 11.95M nodes.)
- F2-reduced n24new run (`outputs/06_bnb_n24f2_partial.json`): 1,000,001 nodes / 29.7 s, pruned 857,133, leaves 0, stopped by nodecap, `complete=false` — **not a proof**; no bad leaf.
- Coset-only run (`outputs/07_bnb_n24coset_partial.json`): nodes 2,000,001 / 51.4 s; 260,063 leaves with bad<θ, min bad `.167541286470` → max `good_C/Cw≥.8324587>p*`. This rules out decoupled coset-only bounding; it is **not** a counterexample to total p_+≤p*.
- n30new BnB not attempted (space 7^19; decomposition 7^6×7^13; w2 tasked with n30 search/proof).

## 4. Rigorous vs search-only

- **Rigorous here:** all verification facts (D/Z/W/ranks/structure), exact Decimal distributions/gains, F2 decomposition identities (verified on random functionals and exact integer histograms), BnB audit source analysis + exact reproduction. **Not rigorous:** n24new/n30new all-ℓ P1≤p* (open); best-candidate gains (computed exact for those ℓ, but no universal gain proof for a fixed functional found in Phase101/102).
- **Full gain:** if P1(ℓ)≤p* for all ℓ, then G_A=δ_A P1−loss2_A P2−loss3_A P3≤δ_A P1≤δ_A p*; thus only P1 bound is needed for the stated gain cap. No counterexample p₁>p*.

## Files
`scripts/01_verify.py`→`outputs/01_verify.json`; `scripts/02_build_bnb24.py`→`outputs/bib_n24f2.txt`,`bib_n24f2_meta.json`; `scripts/03_coset_bnb.py`→`outputs/bib_n24coset.txt`,`bib_n24coset_meta.json`; `scripts/bnb_w3.cpp` (corrected solver); `scripts/04_run_bnb.sh`; `scripts/05_validator.py`→`outputs/05_validator.json` (33/33); `outputs/04_bnb_n21_corrected.json`, `outputs/06_bnb_n24f2_partial.json`, `outputs/07_bnb_n24coset_partial.json`; `submission.json`, `submission.md`, this README.
