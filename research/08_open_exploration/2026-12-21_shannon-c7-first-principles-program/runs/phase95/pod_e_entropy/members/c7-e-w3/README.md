# c7-e-w3 — Phase 95 (baseline / F2 theory / validator / propagation thresholds)

**Role:** independent verification of the current n27 and n30 baseline
records; exact small-case proof/tests of the F2 coset-mixing formula,
additivity, weights and probability normalization; generic candidate
validator; baseline propagation and complete all-copy trigger thresholds
for lowered n27 / n30 / n18, including current n48/n51/n57/n60/periodic
records. **No global Theta(C7) claim; corridor unchanged.**

All work is under this directory.  Pinned interpreter used throughout:
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Deliverables / quick index

| path | what |
|---|---|
| `scripts/01_verify_baselines.py` | independent n27/n30 baseline verification (41/41 PASS) |
| `scripts/02_f2_small_exact.py` | exact tiny F2 formula/normalization/additivity tests (75/75 PASS) |
| `scripts/03_propagate_thresholds.py` | all-copy propagation thresholds + periodic/current records (11/11 PASS) |
| `scripts/04_candidate_validator.py` | generic candidate validator, self-tested on baseline n18/n27/n30 and a new n24 F2 candidate |
| `scripts/05_build_n24_candidate.py` | rebuilds `outputs/candidate_n24_F2B.json` for the bonus n24 validation |
| `scripts/own_lib.py`, `hit_lib.py`, `mitm30_lib.py`, `baseline_data_95.py` | own independent GF(7)/D/trie/hitting/MITM libraries and pinned matrices/factor tokens; no peer code imported |
| `outputs/01_verify_baselines.{json,log}` | baseline evidence, exact metrics, checks |
| `outputs/02_f2_small_exact.{json,log}` | tiny exact cases, including a non-hitting-Km counterexample |
| `outputs/03_propagate_thresholds.{json,log}` | full threshold tables for L=27/30/18, DP records, periodic families |
| `outputs/04_validate_baseline_n{18,27,30}.json` + logs | validator self-tests (all TIE with current pins) |
| `outputs/04_validate_n24_F2B_w1scan.json`, `outputs/candidate_n24_F2B.json`, log | bonus: independent validation of teammate-w1-reported n24 F2 candidate |
| `submission.json`, `submission.md` | machine/human handoff summaries |

## 1. Current baselines independently verified (`01`, 41/41 PASS, ~33 s)

### n27 = K18 D2069 ⊕ K9 KORDER D47

- shape 9×27, rank **9**, RREF pivots `[0,1,2,3,5,9,18,20,22]`;
- factor hitting scans: K18 bad0 over 7^6−1=117,648, K9 bad0 over
  7^3−1=342; direct full brute scan over all **40,353,606** nonzero
  codewords of K27: **bad0**, hit_min=1 (scan 13.7 s);
- D: factor MITMs give |D18|=2069, |D9|=47; exact Cartesian product and
  **direct chunked MITM split (14,13)** both give **|D|=97,243** with equal
  sets and equal weight histograms (direct MITM 2.6 s); rows kernel-checked,
  unique; lex digest `cd1f409ff0f30279c0645c4ee0b7ae910603e57104fd7c05e97601bad36dd946`;
- fresh Decimal tries on D18, D9 at prec 200 add exactly:
  - `R_phi = 1.239113990876739144262741841359932888204363689366666142068295646474993591692664…`
    (matches PHASE95 brief prefix and Phase90 authoritative tokens to
    <1e-130 for R_phi,R2,R_J,R_full,HminusL,Ea,target);
  - `R2=0.66376492229732290138057619914217757984469497476335338874899238088768… > 0`
  - `R_J=0.45875967978467033685499240384113620385503403325971702664807311591528… > 0`
  - `R_full=-0.4906577900706233196068932267791090431625184003265443324178821869410… < 0`
  - `Z=14.1019307175690799678611825283172568966755090783888997721502758402324…`,
    `C_full=0.00643240175084749058285565157435599307939983167254323636584243830747…`;
  - direct float trie on the full D27 agrees with the exact additive value
    to <1e-12 for R_phi/R2/R_J/R_full.

### n30 = F2 B-first `[[U,K21],[K9,0]]`, `U[:,5]=−t*`, `t*=(0,0,3,0,0,6,0)`

- matrix **constructed from the brief formula**, not copied from w1; matches
  w1's Phase94 Knew exactly (verified offline as a consistency check);
- shape 10×30, rank **10**, RREF pivots
  `[0,2,4,5,9,10,11,12,13,20]`, not RREF; U supported only in column 5;
- hitting: K21 direct scan bad0/823,542; K9 bad0/342; **F2 factor theorem**
  applies to every U: `cK=(c1U+c2K9, c1K21)`; c1≠0 hits in last 21 via
  K21, c1=0,c2≠0 hits in first 9 via K9; rank from full row rank blocks.
  (No need to re-enumerate 282,475,248 words; the factor proof is
  unconditional for this family. Phase94 also holds a direct full scan.)
- D: T21(0), T21(±t*) via independent (10,11) MITM have sizes
  **7721, 7517, 7517**; these sizes are independently confirmed by exact
  unweighted DP over all 7^7 syndrome targets (and agree with K9's y5
  counts 11/18/18).  D formula gives
  **D = 11·7721 + 36·7517 = 355,543**; rows kernel/unique/weight-hist
  checked; lex digest
  `e4940adf60cb58d2ecd210037235c29a6b0fb619b699c8cb4612a0d7efa02aa8`.
- weighted Z21(t) checked by float DP over **all 823,543 targets**:
  constant to relative spread ~2e-16 (theoretical consequence of hitting,
  see §2);
- exact conditional Decimal decomposition at prec 200 (cosets 7721/7517/7517)
  gives
  - `R_phi = 1.365633219567450054111526131447831309342704772765494516826427521211847346856622…`
    (matches AUTH30NEW to <1e-150; brief token rounds at ~56 digits, diff <
    1e-55);
  - `R2=0.75686409883016351135024094934259871472448602160523653705107236272743… > 0`
  - `R_J=0.50649238214025995803303501210070057570429087302626795387546273591363… > 0`
  - `R_full=-0.6907984143873654052467587126186288887890393943330677473721780295833… < 0`
  - `Z=18.9223990204113230301485334994009595689050552624246687022012299416726…`
  - direct float trie over all 355,543 D rows agrees with exact R_phi to
    <1e-10 (and `HminusL = ln Z` in Decimal);
- old additive n30 `R21+R9` minus new record:
  `Δ = 0.00022987781738013277752772419536808760765086859990460511703973948542830970951640133…`;
- coset R_phi values (fresh Decimal): `R21(0)=0.946897810168119208…`,
  `R21(+t*)=R21(−t*)=0.946302473908215369…`.

## 2. F2 coset-mixing theorem and exact small tests (`02`, 75/75 PASS)

For `K_new=[[U,K_m],[K_9,0]]` in B-first order (y first, x last),
`D_new={(y,x): y∈D_9, x∈T_m(−Uy)}`, `T_m(t)={x∈{0,±1}^m: K_m x=t}`,
`Z_m(t)=Σ_{x∈T_m(t)} u^{wt(x)}`. With `u=1/(2cos(π/7))`:

```
Z_new = Σ_{y∈D9} u^{wt(y)} Z_m(−Uy)
q_y   = u^{wt(y)} Z_m(−Uy) / Z_new                 (exact marginal on y)
R_phi(K_new) = R_phi_pref(y marginal q) + Σ_y q_y R_phi(T_m(−Uy))
```

This **general q formula** is exact for arbitrary `K_m`, `K_9`, `U`
(the x-block is a mixture of normalized weighted coset tries).
If `K_m` is **hitting** (every nonzero `c K_m` has some coordinate in
{3,4}), Fourier vanishing gives `Z_m(t)=const` for ALL t∈F_7^{rank};
equivalently hitting is exactly the condition that every nontrivial
Fourier factor `1+u(ω^a+ω^{-a})` vanishes at some coordinate `a=±3`.
Then `q_y=p_9(y)=u^{wt(y)}/Z_9`, `Z_new=Z_9 Z_m`, the joint law is the
product `p_9(y)·q_m(x)` and the brief's additive-looking formula

```
R_phi(K_new,B-first) = R_phi(D9) + Σ_{y∈D9} p_9(y) R_phi(T_m(−Uy))
```

is **exact**.  If `K_m` is not hitting, `Z_m(t)` varies and the p9 formula
is not exact; the general q formula remains exact.  (R_phi and R2 are
additive conditionally as above; R_J and R_full are not linear averages
under mixing, only under direct products U=0.)

Tiny exact checks (all sets by brute force over {0,±1}^n; Decimal 100):
- `K_hit=[[1,2,3]]` is hitting; `K_nonhit=[[1,1,1]]` is not.
- case A both factors hitting, 9 U's incl. 0, unit columns, [1,2,3],
  [3,5,6], etc.: D-formula = brute, p9 formula = direct to <1e-70,
  Z_9 Z_m = Z_new, marginal p(y)=p9, all R_phi/R2 exact;
- case B `K9` non-hitting/`K_m` hitting: p9 formula still exact for R_phi
  (as predicted; K_new itself may not be hitting);
- case C `K_m` non-hitting: Z_m varies; p9 formula fails by up to
  `0.026796903...`; corrected q formula matches direct to <1e-90;
- U=0 additivity: R_phi,R2,R_J,R_full,HminusL,Ea,target and Z/Cfull
  products exact to <1e-80.

## 3. Baseline propagation and complete all-copy thresholds (`03`, 11/11 PASS)

Current factor set `S={3,6,9,12,15,18,21,24,30new}` with NMAX=300.
DP over direct sums reproduces current key records (exact Decimals):

| n | current composition | R_phi prefix |
|---|---|---|
| 27 | 18+9 | 1.23911399087673914426274184… |
| 30 | 30new | 1.36563321956745005411152613… |
| 48 | **30new+18** | **2.18578192322747821996929402…** |
| 51 | 30new+21 | 2.31253102973556926259560603… |
| 57 | 21+21+15 | 2.58128057638722473635953378… |
| 60 | 21+21+18 | 2.71394432399626658282592769… |

**Brief correction:** PHASE95_BRIEF line 19 states n48=21+27 at the old
value `2.186011801044…`; Phase94 synthesis already lowered n48 by
`Δ_old=0.000229877817380…` to **2.185781923227… = 30new+18**.  Our DP
confirms the lower value.  This changes the n27→n48 trigger from
"any drop" to `x27 < 2.185781923227… − R21 = 1.238884113059359011…`
(Δ27 > 0.0002298778173801…), unless a still newer peer candidate is adopted.

**Current periodic families** (verified to NMAX=300):
- n30new: `30+21k` and `48+21k`, `R=R30new+kR21` / `R30new+R18+kR21`;
  auto-lowered lengths ≤300 = exactly `{30+21k}∪{48+21k}`.
- n18: current auto-lowered lengths ≤300 = exactly `{18+21k}∪{27+21k}`
  (e.g. 18,27,39,48,60,69,81,90,102,111,…).
- n27: auto-lowered length is only n=27 itself in the pre-Phase95
  baseline (n48 uses 30new+18, so it is NOT auto).

### Thresholds (all k≥1 copies; full tables in `03` JSON)

Definition: candidate at length L with value x lowers n iff
`x < T_n = max_{k≥1, m=n−kL} (dp_current[n]−dp_rest[m])/k`.
Single-copy tables miss several channels; our max-over-k includes them.

**Lower n27** (current 1.23911399087673914426…):
- n27: auto (any drop).
- n48: x27 < **1.23888411305935901149…** (Δ27 > 0.0002298778173801…), via 21+27.
- n51: x27 < **1.21314255661379973008…** (Δ27 > 0.02597143426294…).
- n54: x27 < **1.22644195031292681132…** (Δ27 > 0.01267204056381…), via 2·27 (k=2).
- n57: x27 < **1.21564735681977468225…** (Δ27 > 0.02346663405696…), via 30new+27.
- n60: x27 < **1.20854845982745427938…** (Δ27 > 0.03056553104928…), via
  **2·27+6 (k=2)**; the single-copy n33+27 route needs
  x27<1.207958233538… (Δ>0.031155757338…).  w2's summary quotes the
  single-copy value; the k=2 route triggers earlier.
- far more lengths in `thresholds.L27` through n300.

**Lower n30** (current 1.36563321956745005411…):
- auto (Δ30 directly): `{30+21k}∪{48+21k}` (≤300 list in JSON).
- n57: x30 < **1.34216658551048559210…** (Δ30 > 0.02346663405696…).
- n60: x30 < **1.35697216199813329141…** (Δ30 > 0.00866105756932…), via 2·30.
- n63: x30 < **1.34410138377535365071…** (Δ30 > 0.02153183579210…), via
  **2·30+3 (k=2)**; single-copy x30+33 needs 1.3347073400…, so k=2 is easier.
- n66: x30 < **1.35880132723890242161…** (Δ30 > 0.00683189232855…), via 30+36.
- n45 remains the largest non-auto threshold overall: 1.3588013272… (not crossed
  by the current record); other non-auto values in `summary.L30`.

**Lower n18** (current 0.82014870366002816586…):
- auto: `{18+21k}∪{27+21k}` (≤300 list in JSON; includes 18,27,39,48,60,69,81,90,102,111,123,132,…).
- n36: x18 < **0.81719138310955276394…** (Δ18 > 0.00295732055048…), via 2·18.
- n42: x18 < **0.79847410799744019645…** (Δ18 > 0.02167459566259…), via 2·18+6.
- n45: x18 < **0.81366049803658888130…** (Δ18 > 0.00648820562344…), via 2·18+9.
- n51: x18 < **0.81252303684229147160…** (Δ18 > 0.00762566681774…), via 2·18+15.
- n54: x18 < **0.81850113440674809476…** (Δ18 > 0.00164756925328…), via 18+36.
- n57: x18 < **0.81719138310955276394…** (Δ18 > 0.00295732055048…), via 2·18+21.
- n60: auto (current 21+21+18).
- Full list in `thresholds.L18`, `summary.L18`, `key_needed_improvements.L18`.

### F2 single-column preparatory numbers (`03` JSON)

D9 coordinate p9 masses (for U[:,j]=−t*): coord j zero/nonzero counts and
masses; best `mass_nonzero = 0.38613105376323533658…` at j=4 and j=5
(ties); other coords: 0:0.3076114651, 1:0.3672647730, 2:0.2807710845,
3:0.3559761598, 6/8:0.3392414562, 7:0.2807710845.  n30 single-column
predicted values match w2 and the current record exactly at j=5:
`R9+(1−m)R21(0)+mR21(t*)=1.365633219567450054…`.  For n27, any smaller
n18 nonminimal coset would reduce by `m_j·(R18(0)−R18(t))`; however w1's
exact n18 spectrum (peer output) has unique minimum at t=0, and w2's
report says F7^6 span forces U=0, so no n27 F2 gain from current K18.

## 4. Candidate validator (`04`)

`04_candidate_validator.py` accepts JSON (`K`/`rows`) or `.npy` matrix and:
- checks entries, rank, RREF pivots, is_rref;
- certifies hitting by F2 factor theorem (both factors exhaustively scanned),
  block-diagonal product theorem, or full 7^r−1 brute scan (default rank≤9;
  rank10 requires `--full-hits`), with optional `--projective` line certificate;
- builds D by F2 coset enumeration (arbitrary targets), block-diagonal Cartesian,
  or chunked MITM (n≤27 default, n30 `--direct-mitm`);
- computes exact Decimal metrics (F2 conditional decomposition with general q
  and Z_m diagnostic; block-diagonal additive; generic direct trie);
- classifies LOWER/TIE/WORSE vs current n18/n27/n30 pins and, if lower at a
  tracked length, lists lengths lowered by the 03 thresholds.

Self-tests (all PASS):
- baseline n18: generic; full hitting bad0/117,648; D=2,069; TIE; 5/5.
- baseline n27: detected as a valid F2/block form `[[0,K9],[K18,0]]` (row
  permutation; both factors hitting); D=97,243; TIE; 7/7.
- baseline n30: F2; D=355,543; TIE; 7/7.

**Bonus independent validation of a peer-reported candidate:** w1's
`04_single_column_scan` reports mixing the n21 nonminimal coset `±t*`
into the n3 factor (`K3=[[1,2,3]]`) at n24 via `[[U,K21],[K3,0]]`
(B-first, y=3 first, `U[:,0]=−t*`).  Constructed independently, w3 validates:
rank **8**, pivots `[0,1,3,4,5,6,7,14]`, F2 factor theorem hitting,
D=**22,755** (= 1·7721 + 2·7517), digest
`3cf2fe205693a47a16f0f9160380cef286119373cb67619af5f21bf67fcf2d9e`,
**R_phi = 1.09923681161377028272922740943845187821405273888529554701267821179767…**,
vs current n24 pin 1.0993884731217695325… → lower by
**0.0001516615080…**; 7/7 checks PASS.  This is a Phase95 candidate
(not in the Phase94 baseline DP of `03`).  w1's scan also reports further
improvements (n33,n36,n39,n42,n45,n48,n51 etc.) and a different n33 value
via n12×n21; w3 did not validate those.  If such candidates are adopted,
the baseline DP and thresholds in `03` should be recomputed with the new
factor records; the propagation formulas/threshold code are unchanged.

## 5. Limitations / honest scope

- No global/all-n proof; everything is finite-level R_phi for stated codes;
  corridor unchanged; EOH out of scope.
- n30 hitting in `01` is by the unconditional F2 factor theorem plus
  exhaustive factor scans, not by a fresh 282M-word brute scan in this
  member.  Phase94 has a full scan; n30 D completeness is exact from
  exhaustive D9 MITM + exhaustive coset MITM, with coset sizes checked by
  an independent F7^7 syndrome DP.
- n27 exact pin match uses fresh Decimal factor tries at prec 200; direct
  n27 trie was float only (exact additive identity validated in 02 and
  matches Phase90 tokens to <1e-130).
- The thresholds in `03` are conditional on a candidate at length 27/30/18
  and on the Phase94 baseline factor table; they are not existence claims.
- The n24 validation is a bonus peer-candidate check; no new n27/n30 record
  was found or claimed by w3.
