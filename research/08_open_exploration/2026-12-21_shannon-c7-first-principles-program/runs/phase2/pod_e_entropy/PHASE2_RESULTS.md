# PHASE 2 RESULTS — Pod E: all-`n` TRMI(1/8) proof or certified-GLOBAL counterexample

**Program:** Shannon C7 first-principles program · **Phase:** 2
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-60`
**Lead:** `c7-pod-e` · **Roster (unchanged, 6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor:** unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`.
**No `Theta(C7)` bound claimed.** EOH(9/20,1/2) is out of scope (locally refuted); not
revived. All finite numbers exact/certified where marked, otherwise lab/numeric.

---

## 0. Bottom line

1. **No all-`n` proof of TRMI(1/8) was obtained.** **No certified-GLOBAL
   counterexample inside the stated window `[u1,3/5]` at n=3 or n=4 was found.**
   The only certified-global TRMI failures remain outside the window: n=2 crystal
   points `s=.70,...,.95` (`beta=0.0607..0.0616 << 1/8`) and s=1 crystals.
2. **New spectral / Rényi structural results** (all-n identities and obstructions):
   - exact kernel/spectral identities `Tr K = 1/m = sum lambda_j`,
     `Tr M^2 = 1+chi^2 = sum lambda_j^2`, `q_x = m sum d_x^2`,
     `Tr M^2 >= q_x/m`, and Schur–Horn inequalities
     `n Delta = m sum phi(d_x) >= H(pi)-L_n >= 0` with `pi_j=m lambda_j`;
   - **spectral sufficient S8:** `n Delta >= (1/8) ln(1+chi^2)` would imply TRMI
     (since `I_q <= D_2 = ln(1+chi^2)`). S8 is product/tensor stable, holds all
     computed window global candidates, but **fails exact local KKT S62**
     (`ratio nDelta/ln(1+chi^2)=0.124248 < 1/8`) and crystals; it is strictly
     stronger than TRMI at S62, so S8 cannot be a KKT/SOSC consequence;
   - **new sufficient Rényi candidate RENYI(3/2)** (w1):
     `8 n Delta >= D_{3/2}`, where
     `D_alpha = 1/(alpha-1) ln(p^T W_{s^alpha} p / m^alpha) = D_alpha(q || p⊗p)`
     is the Rényi divergence of the pair law from p⊗p. It **survives exact local
     KKT S62/S65** (ratios `1.004390`/`1.081989` vs threshold 1; p* `1.153203`),
     holds all computed window rows, and fails outside-window crystals
     (`s=.70,.75` ratios `.490878,.492454`). It is a stronger sufficient condition
     than TRMI (`D_{3/2} >= D_1 = I_q`); unproved. At S62 the threshold in alpha is
     `alpha*=1.693415`, so `alpha=7/4` already fails S62.
   - **No spectral-gap / log-Sobolev / HGR/FKG route:** the reversible kernel K is
     reducible on every computed non-crystal candidate (eigenvalue 1 multiplicity
     2,3,2,3,6,10 for n=1,n=2,p*,S62,S65,crystal), so the standard spectral gap is
     0; within-class gaps shrink with n (`0.0758 -> 0.01144 -> 0.001669 -> 0.000149`),
     so no n-uniform Poincaré/LSI/SDPI constant. No total order on the 7 vertices
     makes `W_s` MTP2 (5040 orderings tested, 0), so product-lattice FKG/Griffiths/
     HGR machinery is unavailable. KKT+SOSC yields only quadratic association
     `E_q[g(X)g(Y)] >= (E_p g)^2`.
3. **Proof-route obstructions confirmed:** Rényi-2/collision `nDelta >= -ln q_x`
   is insufficient at p* (lower `.348665` vs TRMI RHS `I_q/8=.420172`, deficit
   `.071508`; per n `.023825`) and at S62/S65/crystals; linear `Delta>=Lambda/n`
   far too weak; `H(p) >= (9/8)(-ln m)` sufficient but fails S62; conditional-entropy
   water-filling short at S62 by `.00419`; Rényi-conditional short; cap+collision
   distributional bound fails p*/S62. Clean reformulation of TRMI via the
   Shannon–Rényi2 gap `G = H(p)-H_2(p) >= 0`: `nDelta = -ln q_x + G`, so
   TRMI is `G >= I_q/8 + ln q_x` (at p*: G=.139673 vs required .071476; S62:
   .063919 vs .056355; n=2 crystal s=.70: .050250 vs .196437, FAIL).
4. **KKT/SOSC empirical evidence:** no local KKT/SOSC counterexample found:
   n=1 15 KKT min ratio .291527; n=2 248 local KKT min .152143; n=3 70 local KKT
   min .148446; w2 fresh scans: n=2 23 strict KKT at each s=.56,.58,.60 min
   `.197646,.179102,.163601`, n=3 6/11/11 at s=.56,.58,.60 min
   `.241198,.192190,.154920`, 0 violations; extended scans 97/99/99 pass;
   S62 ratio `.12729784` is the smallest
   observed anywhere in the window (margin only `+.00229784` over 1/8; S65
   `.13718986`), random support-swap search from S65 improved to `.135323` but
   did not beat S62. Thus an all-KKT/SOSC strengthening is plausible and not
   refuted; any KKT-only constant is capped by S62 at `.12729784` (TRMI(1/7) fails).
5. **Global certification attempts (no new completed global certificate):**
   - DNN lower bound is exactly `vartheta^{-n}` (w2 phase 1); n=2 s=3/5 candidate
     `m=143104/1534511=.0932570702`, DNN `.0908519723` (gap 2.579%).
   - Symmetry-reduced Parrilo K1 copositive SDP at n=2 (181 orbit variables; w2 and
     w4 independent implementations agree): at s=.56,.58,.60 gives
     `m_LB >= .0910803631,.0919545961,.0927651729`, closing ~79.5% of the DNN gap
     at s=.60 but leaving `.000491897` (0.527%) to the candidate. w2 also has an
     exact rational LDL^T PSD certificate of `m_K1 >= 92765173/1000000000`
     (`.092765173`) at n=2,s=3/5; JSON now stores `h_orbit_rationals` + exact
     reconstruction recipe via `k1_lib.orbit_maps(2)` / `build_k1_constraints`
     (addresses the phase-2 w5 replay caveat). **K1 alone does not certify
     `m_2(3/5)` globally.**
   - K1 at n=3 constructed deterministically (`N=343`, point-group order 48,
     `Kh=1536` H-orbit variables, `Kd_nonzero=19`, `Ktr=2867` raw triple
     inequalities -> 564 deduplicated unique constraints) but SCS solves did not
     finish and were stopped; **no K1 n=3 bound claimed** (`02_k1_n3_status.json`).
   - KKT-MILP at n=2,s=3/5: Stage-30 four-case reduction; **case A proved
     infeasible**; cases B2/B1a/B1b incomplete (w4 logs); w2 records prior
     uncut/cut MILP incumbent-dual gaps 31%/17.4% (not closed). No global cert.
   - n=4 certification: no completed B&B/SDP; no n=3/n=4 global certificate or
     counterexample. Global optimality of p* (n=3,s=3/5), n=2 s<1 candidates, and
     n=4 remains OPEN.
6. **Sharp constants / exact thresholds refined** (w1,w4,w5):
   - window global-candidate minima: TRMI `beta=Delta/(I_q/n)` = `0.1452883` at
     p* (if p* global, `beta<=.1452883` on window; stated 1/8 margin `+.020288`);
     n=2 s=.60 `.1636008`; n=1 exact `.3097-.3108`; n=3 refined
     `.56,.57,.58,.59,.60`: `.234327,.192130,.164061,.154905,.145288`; n=4
     p2⊗p2 `.163601`.
   - n=1 exact global: Branch-A interval certificate over `[277479/500000,3/5]`
     (`150` Fraction cells) gives `G=H+ln m-(1/8)I_q >= 0.1936053344 > 0`, TRMI
     ratio lower bound `.3064137451`; exact rational G>0 at `s=5/8,13/20,7/10,4/5,9/10`;
     `G<0` at s=1 uniform max-code; no ratio crossing on `[u1,1)`.
   - n=2 exact rational KKT: all 11 recorded `m_2(s)` re-solved exactly; G>0 for
     `s<=13/20`, G<0 for `s>=7/10` and s=1; certified-global crystal s=.70-.95
     ratios `.0607058-.0616311`.
   - exact crossing thresholds (strict-local n=2/n=3 branches; global status of
     interior points OPEN): n=2 S16 `beta=1/8` root `s=0.6594985657972391`, rigorous
     rational bracket `[2060933/3125000, 65949857/100000000]` (width 1e-8) with
     opposite G signs; n=3 continuation root `s=0.6154724588237206`, bracket
     `[1538681/2500000, 246189/400000]` (width 1e-7); nine n=3 continuation
     points (s=.60-.62) re-solved as exact rational KKT, support 87 -> 57 at s=.62;
     G>0 for `s<=.615`, G<0 for `s>=.6175`.
   - S62/S65 exact strict-local KKT: TRMI(1/8) rigorously holds (`G intervals
     [0.0075639810,0.0075639946]`, `[0.0399838659,0.0399838795]`); stronger
     `H>=(9/8)(-ln m)` rigorously fails at S62; both non-global (`p*` lower m).

---

## 1. New all-`n` lemmas proved in Phase 2 (w3)

Let `K_xy = p_y W_xy/m`, `M = D^{1/2} K D^{-1/2}`, `d_x=K_xx=p_x/m`,
eigenvalues `lambda_j in [0,1]` at SOSC (K_T>=0), `L_n=-log m_n(s)`.

- **S1 (trace identities):** `Tr K = sum_j lambda_j = 1/m_n(s)`;
  `Tr M^2 = sum_{x,y} p_x p_y W_xy^2/m^2 = 1+chi^2(q||p⊗p) = sum_j lambda_j^2`;
  `q_x = m sum_x d_x^2`; `Tr M^2 >= q_x/m` (equality iff off-diagonal zero).
  Also `pi_j = m lambda_j` is a probability with `pi_j <= m`. Verified to
  `<=1.1e-14` on n=1 (12 s), n=2 (6), n=3 p*, S62/S65, crystals.
- **S2 (Schur–Horn majorization, proved):** diagonal `d` is majorized by `lambda`;
  with `phi=-t ln t` concave, `H(p) = L + m sum phi(d_x) >= L + m sum phi(lambda_j)
  = H(pi)`. Hence `n Delta = m sum phi(d_x) >= H(pi)-L_n >= 0`. Also
  `H(pi) >= 2L_n - ln(1+chi^2)` (Rényi) gives `n Delta >= L_n - ln(1+chi^2)`
  (numerically weak: at s=.6 n=1,2,3: `H(pi)-L = .14988,.20215,.26371` vs
  `nDelta=.33053,.36307,.48837`).
- **S8 (spectral sufficient):** `I_q = D(q||p⊗p) <= D_2 = ln(1+chi^2)`. Therefore
  `n Delta >= (1/8) ln(1+chi^2)` implies TRMI(1/8). S8 tensorizes (`nDelta`
  additive, `1+chi^2` multiplicative). Ratios `nDelta/ln(1+chi^2)`: n=1 s=.6
  `.304738`; n=2 s=.6 `.161060`; n=3 p* `.143224`; n=1 window min `.302052`;
  S65 `.133804`; **S62 `.124248 < 1/8` (FAIL)**; n=2 crystals 0. So S8 holds on
  computed window global candidates but is strictly stronger than TRMI at S62 and
  cannot be a KKT/SOSC consequence.
- **RENYI(alpha) family** (w1): `D_alpha = 1/(alpha-1) ln(p^T W_{s^alpha} p / m^alpha)`
  is the Rényi divergence `D_alpha(q||p⊗p)`; `I_q = D_1 <= D_alpha <= -ln m`.
  Candidate `8 n Delta >= D_{3/2}` survives S62 (`1.004390`), S65 (`1.081989`),
  all window rows (min `1.153203` at p*); fails crystals s=.70/.75; `alpha=7/4`
  fails S62 (`.998808`); S62 threshold `alpha*=1.693414985`. Unproved sufficient
  sublemma. By Hölder `D_{3/2} <= D_2`, so S8 (if true) implies RENYI(3/2).
- **Universal** (phase1, reconfirmed): `eta=1-q_x>=Lambda_n`;
  `Delta >= log(1/q_x)/n >= -log(1-Lambda_n)/n >= Lambda_n/n`;
  `I_q/n = Lambda_n log s + L_n/n >= c_I(s)>=log(vartheta u1)=.6103992818`.

## 2. Negative proof/screening results (Phase 2)

- **Spectral gap / LSI / SDPI:** K reducible on all computed non-crystal candidates
  (eigenvalue 1 mult 2 (n1,p*), 3 (n2,S62), 6 (S65), 10 (crystal)); gap 0;
  within-class largest eigenvalues/gaps: n=1 `.924225/.075775`, n=2
  `.988560/.011440`, p* `.998331/.001669`, S62 `.999851/.000149` (gaps shrink
  with n) => no n-uniform Poincaré/LSI/SDPI constant.
- **HGR/FKG/Griffiths:** no total order on 7 vertices makes W_s (s>0) log-supermodular/
  MTP2 (0/5040); standard product-lattice correlation inequalities unavailable
  (C7 odd-cycle frustration). KKT+SOSC gives only quadratic association; no new
  non-quadratic HGR inequality found.
- **Rényi-2 route** insufficient (deficits above).
- **Conditional-entropy water-filling** short at S62 by `.004189`; Rényi-conditional
  `.551878 < .616343`; **cap+collision distributional bound** sufficient n=1,n=2
  but fails p* (-.0701), S62 (-.0538), S65 (-.0294), crystal; **stronger
  H>=(9/8)(-ln m)** fails S62; **S8** fails S62; **linear bound** far weak.
- **Positive association from K_T>=0** only same-function covariance nonneg;
  cross-covariances can be negative (S62 C1<0); no entropy consequence.
- **Product/tensorization:** products are stable but non-product minimizers win at
  n=2 (`m_1^2=.09420645>m_2=.09325707`) and n=3 (`m_3=.02843799<m_1m_2=.02862346`);
  product induction cannot start. Symmetry averaging invalid (raises energy 1.0592x;
  W_s indefinite for s>u1). Non-crystallinity product-vs-code route closed (needs
  upper bound Theta<1/base).
- **w3 data-label correction (w5 audit):** w3's rows labelled `n2_crystal_s0.70/.80/.90`
  use uniform max-code distribution m=.1, not the true Stage-30 crystal global
  minimizers; the verdict "crystals fail TRMI/S8" remains true via the true
  crystals (exact ratios .0607-.0616 / S8 ratios ~0).

## 3. Global certification status (no new completed global cert)

- DNN floor exact `vartheta^{-n}` (phase1 proof). At s=3/5: n=2 candidate
  `m=143104/1534511=.093257070168`; DNN `.090851972282`; K1 (Parrilo level-1)
  numeric `.092765172912` (w2/w4 agreement; w2 rational cert `.092765173` via
  exact PSD LDL^T; gap to candidate `.000491897`, 0.527%, closes 79.5% DNN gap).
  At s=.56,.58: K1 `.0910803631,.0919545961` (w2); w4 table agrees to <3e-8 and
  matches prior Stage-30 `.092765171` at s=.60. K1 at s=.70,.75,.80 gives
  `.095554052,.096379516,.096967584` (w4), not tight at certified crystals
  (Stage-30 needed KKT-MILP).
- KKT-MILP at n=2,s=3/5: case A infeasible (0.1s); cases B2/B1a/B1b incomplete
  (logs in w4 outputs). No global certification of `m_2(3/5)`.
- n=3 K1 / higher-level SDP / n=4 B&B: no completed global certificate or
  counterexample; p*, n=2 s<1, n=4 global optimality OPEN. DNN gaps 3.71% (n=3),
  recorded Lasserre-2 gap 3.24%; spectral PSD impossible at s=.6
  (`lambda_min(W_s)=-0.0811626<0`).
- No certified-GLOBAL TRMI counterexample inside `[u1,3/5]` at n=3/4; only
  outside-window n=2 crystals s>=.70 and s=1 crystals.

## 4. Missing lemma / next steps

**M-TRMI*** unchanged: for all `n>=1`, all `s in [u1,3/5]`, all global minimizers p:
`Delta_n(s;p) >= (1/8) I_q(X;Y)/n` (equiv. `8H(p)+9 ln m_n(s)-E_q[a] ln s>=0`,
or `7H(p)+H(Y|X)+8 ln m_n>=0`), plus non-crystallinity on `(u1,3/5]` (crystals fail).
Cleanest sufficient unproved sublemmas:
- **RENYI(3/2):** `8 n Delta >= D_{3/2}` — survives exact S62/S65 and all window
  data, fails outside crystals; threshold `alpha*=1.693415` at S62;
- **S8:** `n Delta >= (1/8) ln(1+chi^2)` — global-only (fails S62); tensor-stable.
Any all-`n` proof of M-TRMI* (or RENYI(3/2)) gives the conditional
`Theta(C7) <= 3.3093664483` (phase-1 refined, NOT proved). A proof needs a new
non-quadratic matrix/entropy inequality for `K_xy=s^{a(x,y)}K_yy` with Perron
vector `sqrt(p)` beyond majorization/second moments, or a genuine outside-support
global-minimality argument, or a certified-global counterexample inside the
window. Least falsifier: certified-global minimizer with `8 n Delta < I_q` in the
window, or exact crystal global minimizer at `s in (u1,3/5]`.
