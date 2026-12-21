# c7-e-w4 — Phase 2: TRMI(1/8) — global certification attempts, sharp boundary, no counterexample

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 2; same roster) |
| Target | **TRMI(1/8):** `Δ_n(s;p) ≥ (1/8) I_q(X;Y)/n` for all `n≥1`, `s∈[u1,3/5]`, all **global** minimizers `p` of `m_n(s)` |
| Status | **No proof; no certified-global counterexample inside the window.** New Phase-2 results: sharp TRMI ratios across all n=1,2,3,4 exact/lab points; n=2 strict-local branches cross `1/8` at `s=0.659498566`, certified-global crystals `s≥0.70` fail (`β≈0.061`); K1 copositive SDP reproduces Stage 30 and closes 73–86% of the DNN gap at n=2 but does not certify `m_2(3/5)`; KKT-MILP for `n=2,s=3/5` started (case A infeasible, B cases running/incomplete — logs included); random KKT support-swap search found no TRMI local counterexample (S62 β=0.127298 remains closest to 1/8). |
| Corridor | unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`. No finite-only Θ claim; EOH not revived. |

## 0. Outcome in one screen

1. **TRMI(1/8) sharp ratios (β := Δ / (I_q/n)).** Inside `[u1,3/5]` every exact/lab
   point passes. Minimum over all *global-candidate* points is **β=0.1452883 at p***
   (`n=3,s=3/5`; if p* is global then `β≤0.1452883` on the window); n=2 `s=3/5` gives
   `0.1636008`; n=1 exact gives `0.3097–0.3108` in the window; n=3 refined
   `s=.56,.57,.58,.59` give `0.234327,0.192130,0.164061,0.154905`; n=4 best candidate
   `p2⊗p2` gives `0.163601`. The **smallest β anywhere in the window** is the exact
   strict-local KKT point **S62 at `0.12729784`** (margin +0.00230 over 1/8; S65
   `0.13718986`; a random support-swap search improved S65 to `0.135323` but did not
   beat S62). So a KKT+SOSC-level proof of 1/8 would be nearly sharp; no local
   counterexample was found.
2. **TRMI boundary outside the window.** On the exact n=2 strict-local branch
   (phase 3, support S16): β=`0.130362` at s=.65, crosses `1/8` at
   **`s=0.659498566`**, `0.124678` at s=.66 (FAIL), `0.094336` at s=.67 (phase 4,
   FAIL). At the **certified-global** n=2 crystal points s=.70–.95 (Stage 30):
   β=`0.061472,0.061631,0.061605,0.061426,0.061119,0.060706` — all fail (`Δ≈0.070`,
   `I_q/n≈1.15`). At s=1 crystals β=0 (fail). The stated window `[u1,3/5]` is
   essential; on the n=2 continuation branch the maximal interval would end at
   `s≈0.6595` (these interior points are not globally certified here; only the
   s≥.70 crystal points are certified global).
3. **No certified-global TRMI violation inside the window at n=3/4.** n=3 p*
   (`β=.145288`, exact KKT) global optimality remains open (DNN/Lasserre-2 gaps);
   n=3 refined numeric candidates at .56–.59 all pass; n=4 best numeric candidate
   `p2⊗p2` (`β=.163601`) passes, no non-product lower energy or violating angle found.
   n=2 s=3/5 global equality not yet certified (see §3).
4. **Copositivity/SDP work (task b).** Implemented the symmetry-reduced Parrilo
   level-1 copositive SDP (181 S-orbit variables, 73 monomial-orbit constraints,
   CLARABEL, PSD projection, `m_cert` checked over all 20,825 degree-3 monomials).
   It **reproduces Stage-30 K1 values to 6 digits** and improves the DNN bound
   `θ^{-2}=0.090851972` at n=2 to e.g. `m_2(3/5)≥0.092765180` (1/m≤10.779907),
   closing 79.5% of the DNN→candidate gap. Remaining gap to the strict-local KKT
   candidate `0.093257070` is `0.00049189` (0.53%) — **K1 alone cannot certify
   `m_2(3/5)` globally**. K1 values at s=.56,.58,.60,.61,.62,.65,.67,.70,.75,.80 are
   tabulated in §3.1; all gaps are .09–.92%. Exact global certification at
   `s=.70–.95` needed Stage-30's KKT-MILP.
5. **KKT-MILP attempt for n=2, s=3/5 (task b).** Implemented the exact KKT-MILP
   (`min m` s.t. `Mp≥m1`, `Mp≤m1+U(1−z)`, `p≤z`, `z∈{0,1}`; every feasible point is
   a KKT point with energy m). With the Stage-30 four-case B2 reduction and max at
   (0,0): **case A was proved infeasible (HiGHS status 2, 0.1 s)**. Cases
   B2/B1a/B1b did not complete in the available time (logs
   `outputs/milp_0.6_*.log`; the candidate S20 lies in case B1a). Therefore
   `m_2(3/5)=143104/1534511` is **not certified here**; this is a recorded
   incomplete/negative certification step, not an unproved global claim.
6. **Proof attempts (task 1, §4).** TRMI is product-stable (proved: Δ and I_q/n are
   size-weighted averages under tensor products, so β is preserved). It is equivalent
   to `8H(p)+9 ln m_n(s)−E_q[a] ln s ≥0`. The Rényi-2 route
   (`nΔ≥−ln q_x`) is **insufficient** at p*: lower `0.348665` vs TRMI RHS `I/8=0.420172`
   (deficit `0.07147`, per n `0.023825`); it is sufficient at n=2 s=.6 (deficit
   −0.00294) and fails at S62/S65 (`0.05635/0.03119` n-units) and crystals
   (`0.196–0.208` per n). The linear bound `Δ≥Λ/n` is far weaker (p*: .04321 vs
   .14006). No spectral/log-Sobolev/HGR/FKG proof was closed; S62/S65 and the
   crystal points show the constant 1/8 cannot be proved from KKT/local second order
   alone without excluding them (they actually satisfy 1/8, but EOH failed there; any
   proof using only KKT cannot use crystal failure to set constants—it must hold at
   all KKT/SOSC points, and S62 is the near-tight local constraint).

## 1. Definitions and exact identities

Same normalizations as Phases 0–1: `W_s=I+sA(C7)`, `a(x,y)=#{i:x_i~y_i}`,
`m_n(s)=min_p p^T W_s^{⊗n}p`, `q=p_xp_yW_s^{⊗n}/m`, `Λ_n=E_q[a]/n`,
`Δ_n=(H(p)+ln m_n)/n`, `q_x=||p||²/m_n`, `I_q=2H(p)−H(q)=H(p)−H(Y|X)`,
`I_q/n = Λ_n ln s + (1/n)\ln(1/m_n)` (natural logs). `F_s(x)=h_2(x)+x\ln(2s)`.
TRMI(1/8): `Δ_n ≥ (1/8) I_q/n`, equivalently
`8nΔ_n ≥ I_q` ⇔ `8H(p)+9\ln m_n(s)−E_q[a]\ln s ≥0`
⇔ `7H(p)+H(Y|X)+8\ln m_n(s) ≥0`.

## 2. TRMI sharp-ratio calibration (`scripts/02_trmi_branches.py`, `outputs/trmi_branches.json`)

`β := Δ_n / (I_q/n)`; TRMI(1/8) ⇔ β≥0.125.

| point / branch | n | s | Δ | I_q/n | β | TRMI 1/8 | status |
|---|---:|---:|---:|---:|---:|---|---|
| n=1 exact window | 1 | .56–.60 | .3288–.3305 | 1.06–1.07 | .3097–.3108 | PASS | exact global |
| n=1 phase B | 1 | .62–.90 | .184–.221 | 1.10–1.13 | .167–.201 | PASS | exact global |
| n=1 code | 1 | 1 | 0 | ln3 | 0 | FAIL | exact global (outside window) |
| n=2 liquid | 2 | .56 | .215676 | 1.0911 | .197646 | PASS | exact KKT (phase 0) |
| n=2 liquid | 2 | .58 | .197340 | 1.1018 | .179102 | PASS | exact KKT |
| n=2 liquid | 2 | .60 | .181535 | 1.109623 | **.163601** | PASS | exact KKT, global bracket |
| n=2 phase 2 | 2 | .61 | .170420 | 1.11417 | .152958 | PASS | exact strict-local KKT |
| n=2 phase 3 | 2 | .62 | .157282 | 1.11848 | .140621 | PASS | exact strict-local KKT |
| n=2 phase 3 | 2 | .65 | .146692 | 1.12527 | .130362 | PASS | exact strict-local KKT |
| n=2 crossing | 2 | **.659498566** | — | — | **.125000** | boundary | numeric on exact branch |
| n=2 phase 3 | 2 | .66 | .140680 | 1.12835 | .124678 | **FAIL** | exact strict-local KKT |
| n=2 phase 4 | 2 | .67 | .107418 | 1.13877 | .094336 | **FAIL** | exact strict-local KKT |
| n=2 crystal | 2 | .70 | .070727 | 1.150561 | .061472 | **FAIL** | **CERTIFIED GLOBAL** (Stage 30) |
| n=2 crystal | 2 | .75 | .070922 | 1.150744 | .061631 | **FAIL** | **CERTIFIED GLOBAL** |
| n=2 crystal | 2 | .80 | .070903 | 1.150922 | .061605 | **FAIL** | **CERTIFIED GLOBAL** |
| n=2 crystal | 2 | .85 | .070706 | 1.151077 | .061426 | **FAIL** | **CERTIFIED GLOBAL** |
| n=2 crystal | 2 | .90 | .070359 | 1.151194 | .061119 | **FAIL** | **CERTIFIED GLOBAL** |
| n=2 crystal | 2 | .95 | .069889 | 1.151268 | .060706 | **FAIL** | **CERTIFIED GLOBAL** |
| n=2 code | 2 | 1 | 0 | — | 0 | **FAIL** | exact global |
| n=3 refined | 3 | .56 | .253388 | 1.08132 | .234327 | PASS | numeric strict-local KKT |
| n=3 refined | 3 | .57 | .210961 | 1.09801 | .192130 | PASS | numeric strict-local KKT |
| n=3 refined | 3 | .58 | .182363 | 1.11151 | .164061 | PASS | numeric strict-local KKT |
| n=3 refined | 3 | .59 | .172873 | 1.11600 | .154905 | PASS | numeric strict-local KKT |
| n=3 p* | 3 | .60 | .162790 | 1.120463 | **.1452883** | PASS | exact KKT; global open |
| n=3 S62 | 3 | .60 | .139679 | 1.097260 | **.1272978** | PASS | exact strict-local KKT |
| n=3 S65 | 3 | .60 | .149998 | 1.093364 | .1371899 | PASS | exact strict-local KKT |
| n=3 local-search best (from S65) | 3 | .60 | .14907 | — | .135323 | PASS | float KKT |
| n=4 p2⊗p2 | 4 | .56/.60 | .215676/.181535 | 1.0911/1.1096 | .197646/.163601 | PASS | numeric; no global cert |
| n=4 p*⊗p1 | 4 | .60 | .204725 | 1.10624 | .185060 | PASS | numeric |
| n=4 random best | 4 | .60 | .211741 | 1.07778 | .196461 | PASS | numeric |

**Sharp-constant summary.** On `[u1,3/5]`: every exact/lab point passes; worst
global-candidate β is `.1452883` at p* (if p* global, β cannot exceed this on the
window); worst including exact strict-local KKT is `.1272978` at S62 (margin only
`.0022978` above 1/8). Outside the window, TRMI(1/8) fails on the n=2 strict-local
branch for s≥`.659498566` and at all certified-global n=2 crystals s=.70–.95 (β≈.061)
and at s=1 crystals. Thus the interval `[u1,3/5]` is essential; the certified-global
failure is at s≥.70 and the exact-branch boundary is s≈.6595.

## 3. Global-certification attempts (tasks a/b)

### 3.1 Parrilo level-1 copositive SDP (K1) for n=2
`scripts/01_k1_sdp_n2.py` → `outputs/k1_n2_sdp.json`. Symmetry reduction under
translations × B2 gives **181 S-orbit variables**; degree-3 monomial orbits under
the same group: **73 constraints**. Solver CLARABEL; S PSD-projected by shift;
`m_cert` recomputed as the minimum over all 20,825 degree-3 monomials. DNN bound is
exactly `θ^{-2}=0.090851971757` at all s≥u1.

| s | K1 m_LB | K1 1/m UB | candidate/global m | gap to candidate | DNN→candidate gap closed |
|---:|---:|---:|---:|---:|---:|
| .56 | .091080362 | 10.979315 | .091162998 (KKT) | .091% | 73.4% |
| .58 | .091954620 | 10.874929 | .092265388 (KKT) | .337% | 78.0% |
| .60 | .092765180 | 10.779907 | .093257070 (KKT) | .527% | 79.5% |
| .61 | .093141819 | 10.736316 | .093706728 (KKT) | .603% | — |
| .62 | .093497134 | 10.695515 | .094122070 (KKT) | .664% | — |
| .65 | .094438941 | 10.588852 | .095243037 (KKT) | .844% | — |
| .67 | .094945392 | 10.532370 | .095825827 (KKT) | .919% | — |
| .70 | .095554052 | 10.465281 | .096301233 (CERTIFIED GLOBAL) | .776% | 86.3% |
| .75 | .096379516 | 10.375649 | .097029703 (CERTIFIED GLOBAL) | .670% | — |
| .80 | .096967584 | 10.312724 | .097708082 (CERTIFIED GLOBAL) | .758% | — |

Reproduces Stage-30 K1 numbers (.60 10.779907 vs 10.7799079; .70 10.465281 vs
10.4652795; .75 10.375649 vs 10.3756486), validating the implementation.
**Conclusion:** K1 strictly improves on DNN (which is exactly `θ^{-2}`) but its
remaining gap (.53% at s=3/5) means it does **not** certify `m_2(3/5)` globally;
it is also not tight at the certified-global crystal points (hence Stage 30 needed
KKT-MILP). No n=3 K1 was attempted (S would require orbits of 343² pairs; monomial
degree-3 orbits are enormous); DNN/Lasserre-2 n=3 gaps are as recorded (3.71%/3.24%).

### 3.2 KKT-MILP for n=2, s=3/5 (`scripts/03_kkt_milp_n2.py`, `scripts/04_kkt_milp_cases.py`)
Exact formulation: variables `p_i≥0, m, z_i∈{0,1}`; constraints `∑p=1`,
`(Mp)_i≥m`, `(Mp)_i≤m+U(1−z_i)` (U=1), `p_i≤z_i`; objective `min m`.
Every feasible point is a KKT point with energy `m=∑p_i(Mp)_i`; every global
minimizer is feasible (z=1 on support). Hence the MILP optimum equals the global
minimum. Stage-30 four-case B2 symmetry reduction (max vertex translated to (0,0):
case A isolated, B2 diagonal neighbour, B1a horizontal only, B1b both horizontal and
vertical) plus `p_i≤p_0`, plus Stage-30's KKT-sound linear cuts (p_i≤m; 2×2 clique mass ≤4m/(1+s)^2; Hamming-1 edge mass ≤2m/(1+s); row/column fiber mass ≤m/m1(s), all verified at the S20 candidate). `scipy.optimize.milp` (HiGHS) with `mip_rel_gap=1e-9` and valid objective upper bound m≤.09325708 at s=.6.
* **Case A (0 isolated): proved infeasible in 0.1 s** (`s0.60_A.log`).
* **Cases B2/B1a/B1b: incomplete at write time.** scipy/HiGHS logs are
  `outputs/milp_0.6_B2.log`, `_B1a.log`, `_B1b.log` (empty after the process was
  stopped); a second attempt via highspy with `threads=2`, the same cuts and a 2-min
  wall budget (logs `outputs/milp_highs_0.6_{B2,B1a,B1b}.log`, empty) also did not
  finish. The candidate S20's max vertex has a vertical neighbour and no horizontal
  neighbour, so it lies in **case B1a** (after coordinate swap). No global optimum
  was produced; therefore we do **not** claim `m_2(3/5)=143104/1534511` as certified
  globally. (Stage-30's symmetry-case runs at s=.70-.95 took 3.6-407 s on wick; our
  local s=.6 cases were not completed in the available session time.) The no-symmetry run at
  s=.70 was also incomplete (no symmetry breaking made it slower); Stage 30's
  symmetry-case runs took 3.6–407 s on wick.
* Consequence for TRMI: even if n=2 s=3/5 were certified global, its exact β=.163601
  passes TRMI(1/8) with margin; certification of n=2 s=3/5 would not refute TRMI,
  only remove an open global-status item.

### 3.3 n=3/n=4 global status
No global certificate obtained at n=3 or n=4. n=3 p* is a strict-local exact KKT
candidate; DNN gives `θ^{-3}=0.02738429`, Lasserre-2 .0275168605 vs `m*=0.028437991`
(open). Refined n=3 candidates at .56–.59 are float KKT (residual ≤2e-15, positive
slack/tangent); global open. n=4 best candidate `p2⊗p2` is a KKT product, no global
certificate. Therefore no certified-global TRMI counterexample inside the window exists
in our data; the only certified-global TRMI failures are at n=2 crystals s≥.70 and
s=1, outside the stated window.

## 4. All-n proof attempts for TRMI(1/8)

### 4.1 Proved algebra
* **Equivalence** `Δ≥I/(8n)` ⇔ `8H+9\ln m−E_q[a]\ln s≥0` ⇔
  `7H+H(Y|X)+8\ln m≥0`; exact identities verified in `outputs/trmi_lemmas.json`.
* **Product stability.** For `p⊗r` on `C7^n×C7^k`: `H` and `ln m` add, `q_{p⊗r}=q_p⊗q_r`,
  `E_q[a]` adds, so `Δ` and `I_q/n` are size-weighted averages of the factors'
  values; hence `β_product` is the weighted average of `β_factors` and
  `TRMI(1/8)` is stable under tensor products. Products at s=.6: `p2² β=.163601`,
  `p2⊗p* β=.152613` (weighted), `p*² β=.145288`. This is a conditional all-n
  amplifier only (needs block factorization); `p*` is non-product at n=3
  (`m(p*)=.028437991 < m1 m2=.02862299`), so an n=1,2-only product theorem is false.
* **Exact trivial bounds:** `Δ≥−ln q_x/n≥Λ/n` (Rényi-2/linear). Neither reaches
  TRMI RHS at p* (.11623/.04321 vs .14006) nor at crystals.
* **Shannon–Rényi-2 gap formulation.** Let `G(p):=H(p)−H_2(p)=H(p)+ln||p||²≥0`
  (`H_2=−ln||p||²`). Since `nΔ=−ln q_x+G`, TRMI(1/8) is exactly
  `G(p) ≥ I_q/8 + ln q_x`. At p*: `G=0.139673`, required `0.071476` (pass);
  at n=2 s=6/10: `G=0.079783`, required `-0.005882` (Rényi already suffices);
  at S62: `G=0.063919`, required `0.056355` (narrow pass); at n=2 crystal s=.70:
  `G=0.050250`, required `0.196437` (FAIL by 0.146). Any all-n proof must lower-bound this gap
  (`H−H_2`) by a linear function of `I_q` and `ln q_x`; Rényi-2 alone sets `G=0`.
  This isolates the missing ingredient more sharply than "more entropy".

### 4.2 Rényi-2/diagonal-deficit route (negative quantitatively)
TRMI-equivalent `nΔ≥I/8`, and `nΔ≥−ln q_x`. At p*: `−ln q_x=0.348665` vs
`I/8=0.420172`: deficit `0.071508` (per n `0.023825`). At S62: `.355118` vs
`.411472` (deficit `.056355`, per n `.018785`); S65 deficit per n `.010397`. At n=2
s=.6 it is sufficient (deficit per n `−0.002941`, i.e. Rényi lower `.141644> .138703`),
but at n=2 crystals the deficit per n is `.098–.104`. Thus the diagonal chain cannot
prove TRMI(1/8); to make it work one needs an all-n KKT inequality
`−ln q_x ≥ I_q/8` (or a better lower bound on `H`), which is open and fails at
crystals only outside the window.

### 4.3 Spectral / log-Sobolev / HGR / correlation attempts (negative/unclosed)
* KKT gives `Q_SS=W_SS−m11^T≥0` on the sum-zero tangent ⇔ `K` has nonnegative
  nonconstant spectrum. This is true at S62/S65 as well; TRMI holds there with
  β .1273/.1372, so KKT+SOSC is not refuted. However a proof from KKT+SOSC would
  need a quantitative eigenvalue/entropy inequality that is extremely tight at S62;
  no such bound was closed. (By contrast EOH failed at S62/S65; TRMI survives them,
  so KKT+SOSC remains a live level.)
* `W_s` is entrywise nonnegative but indefinite for `s>u1` (`λ_min(W_s)=−0.0811626`
  at s=.6), so no PSD spectral bound applies; fixed-p log-mgf is convex in the wrong
  direction; FKG/Griffiths positive association is not available (q is repulsive,
  and the phase-0 probability seat recorded both signs of conditional covariances).
* Conditional-entropy/chain-rule/Shearer attempts reduce to `Δ≤F_s(Λ)` (upper
  bound) or to the Rényi bound above; no new lower bound on `H(p)+ln m` was obtained.
  The product-stability identity is the only clean all-n structural propagation found.
* **New Phase-2 probe — KKT local counterexample search** (`scripts/05_local_kkt_trmi_search.py`,
  `outputs/local_kkt_trmi_search.json`): random single support swaps around S62/S65
  (3000 trials each, float active-set KKT solve, accept only valid KKT points).
  S62: no improvement (β stays .12729784); S65: improved to .13532328 (support 65,
  m=.02877045, off-slack 9.39e-5); **no TRMI violation** (min β .127298 > .125).
  This is lab evidence that TRMI may hold at all KKT+SOSC points; it is not a proof.

### 4.4 Isolated missing lemma
**M-TRMI.** For every `n≥1`, every `s∈[u1,3/5]` and every global minimizer `p`,
\[
  8H(p)+9\ln m_n(s)-E_{q}[a]\ln s\ \ge\ 0
  \qquad\bigl(\Longleftrightarrow\ \Delta_n(s;p)\ge \tfrac18 I_q/n\bigr).
\]
(Equivalently `nΔ≥(1/8)I_q`.) The minimal missing ingredient is a lower bound on
`H(p)+ln m_n` stronger than Rényi-2 (`−ln q_x`) by the deficit in §4.2, or a
KKT+SOSC spectral/log-Sobolev inequality tight at S62. No all-n proof is claimed.

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| TRMI(1/8) holds at all exact/lab points inside [u1,3/5] tested (n=1 exact, n=2 KKT, n=3 refined/p*, n=4 products) | exact/lab; no proof | `outputs/trmi_branches.json`, `outputs/trmi_lemmas.json` |
| Sharp β on window: worst global candidate .1452883 (p*); worst including local KKT .1272978 (S62) | exact/lab | same; S62/S65 from phase-0 exact certs |
| n=2 strict-local branch crosses 1/8 at s=0.659498566; fails .66/.67 | exact KKT + numeric root; global status not certified at .66-.67 | `outputs/trmi_branches.json`, `scripts/02_trmi_branches.py` |
| Certified-global n=2 crystal s=.70-.95 β=.0607-.0616 <1/8; s=1 codes β=0 | exact KKT + Stage-30 global cert | `outputs/trmi_branches.json`, `outputs/n2_crystal_exact.json` (phase1) |
| K1 SDP n=2 improves DNN θ^{-2}=.09085197 to .09276518 at s=.60; gaps .09-.92% | certified numeric (projected PSD, all monomials checked) | `outputs/k1_n2_sdp.json`, `scripts/01_k1_sdp_n2.py` |
| KKT-MILP n=2 s=.6: case A infeasible; B2/B1a/B1b incomplete; no global cert | negative/incomplete | `outputs/milp_0.6_*.log` |
| No n=3/n=4 global certificate; p* and refined candidates pass TRMI; n=4 p2⊗p2 best/pass | numeric/lab | `outputs/trmi_branches.json`, phase-1 outputs |
| TRMI product stability and equivalent forms | exact algebra | `outputs/trmi_lemmas.json`, §4.1 |
| Rényi-2 route insufficient for 1/8 at p*/S62/S65; sufficient at n=2 s=.6 | exact arithmetic | `outputs/trmi_lemmas.json`, §4.2 |
| Random KKT support-swap finds no TRMI local counterexample (S62 min β .127298) | lab/numeric | `outputs/local_kkt_trmi_search.json`, `scripts/05_local_kkt_trmi_search.py` |
| M-TRMI all-n lemma | **OPEN** | §4.4 |
| Θ(C7) corridor | unchanged; no finite/conditional Θ claim | — |

## 6. Artifacts and reproduction

Run from this member directory with
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`.
Writes only this member dir; reads phase-0/1 outputs (read-only) and Stage-30 report/receipts.

* `scripts/01_k1_sdp_n2.py` → `outputs/k1_n2_sdp.json` (K1 SDP at s=.56,.58,.60,.61,.62,.65,.67,.70,.75,.80; ~1 min total)
* `scripts/02_trmi_branches.py` → `outputs/trmi_branches.json` (TRMI β table and boundaries)
* `scripts/03_kkt_milp_n2.py` → no-symmetry KKT-MILP (timed out at s=.70; kept as record)
* `scripts/04_kkt_milp_cases.py` → four-case KKT-MILP; `outputs/kkt_milp_cases_s0.60_A.json` and logs `outputs/milp_0.6_{A,B2,B1a,B1b}.log` (A infeasible; B* incomplete at write time)
* `scripts/05_local_kkt_trmi_search.py` → `outputs/local_kkt_trmi_search.json`
* `scripts/06_trmi_lemmas.py` → `outputs/trmi_lemmas.json`

Inputs (read-only): `runs/phase2/pod_e_entropy/PHASE2_BRIEF.md`,
`PHASE1_SYNTHESIS.md`, phase-0/1 `members/c7-e-w4/outputs/*`, Stage-30
`S30_1_COUPLING_LAMBDA.md` + `s30_1_receipts.json`, W6_C1 S62/S65 supports.

*No corridor move, no admission, no commit; EOH not revived.*
