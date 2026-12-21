# LEDGER (Phase 4) — Pod E, task-70

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
Labels: `proved`, `exact`, `candidate`, `obstruction`, `refuted-subclass`,
`closed-direction`, `lab`, `open`. No finite/lab is a Theta bound. **EOH out of
scope** (locally refuted; not revived).

| ID | Item | Phase-4 positive results | Phase-4 negative results / obstructions | Status |
| :--- | :--- | :--- | :--- | :--- |
| E1 | **TRMI(1/8)** on global minimizers (+ non-crystallinity) | no new proof; all exact/small-n checks pass; conditional Θ<=3.3093664483 unchanged | no certified-global counterexample inside window n=3/4; global p*/n2 s<1/n4 OPEN | **candidate** |
| E2 | **RENYI(3/2)**: `8nΔ>=D_{3/2}`, `D_α=1/(α-1)ln(p^TW_{s^α}p/m^α)=D_α(q||p⊗p)>=I_q` | sharpest sufficient sublemma; exact rational interval certificates: S62 ratio [1.00438960,1.00438964] PASS, S65 [1.08198867,1.08198871], p* [1.15320284,1.15320287] window min; n2 .6 1.297702; n1 window 2.445–2.460; n3 refined .56–.59 1.849799/1.517992/1.299531/1.228310; n4 product 1.297702; S62 α*=1.693414965 (w5 rational bracket [169341/100000,84671/50000]); local scans 0 violations | unproved all-n; fails n2 strict-local s=.66 .993267, crystals s=.70–.95 .485627–.492481, s=1; α=7/4 fails S62 .998808, S8/α=2 fails S62 .993988; S65 no threshold in [1,2] | **candidate** |
| E3 | **Endpoint-MGF / RENYI-LP** `F_n=q_x+η[(1−θ)√s+θ s^{n/2}]`, `θ=(nΛ/η−1)/(n−1)`, `D_{3/2}<=B_LP=L_n+2lnF_n`; sufficient `8nΔ>=B_LP` | proved all n≥1, all p, s∈(0,1]; independent w1/w3/w4; exact at n≤2 (LP match 5.6e-17), within .13–.16% at n=3; margins: n1 s=.6 +1.569563, n2 s=.6 +.666327, p* +.515857, S65 +.270233, S62 +.011765 (tightest); `F_n>=s^{nΛ/2}` proved; unproved sufficient inequality | requires new entropy lower bound; existing universal bounds at S62 short (log(1/q_x)=.3553, −log(1−Λ)=.1841, Schur–Horn .2684 vs B_LP/8=.417566; actual .419036); crystals negative | **proved reduction; open lemma** |
| E4 | **PSD `W_{s^{3/2}}`** | `t=s^{3/2}`; `W_t` PSD iff `t<=u1`; on window t≤.464758<u1; PD up to s≤u1^{2/3}=.6753156482; min eig at s=.6 .162535(n1), .026418(n2), .004294(n3) | PSD gives only lower bounds E≥((1+2t)/7)^n; operator-norm upper useless; entrywise W_t≤W_s ⇒ E≤m, D_{3/2}≤L_n, only H≥(9/8)L_n fails S62 by .024663; Hölder ⇒ D_{3/2}≤D_2=S8 fails S62 by .002535; no PSD bound below LP | **proved fact; route insufficient** |
| E5 | **Variance-LP** | n=3 S62 actual V=.801378 ⇒ LP max .900066≤T=.906057; threshold V*=1.078910 | universal Vmax=n²Λ(1−Λ)=1.259397 ⇒ .909953>T fail | **lab/reduction; open** |
| E6 | **S8** `nΔ≥(1/8)ln(1+χ²)` | tensorizes; holds window candidates; exact interval ratio p* ~1.145793 | fails S62 (.993988), crystals; strictly stronger than TRMI at S62 ⇒ global-only | **candidate (global-only)** |
| E7 | **Local KKT/SOSC scans** | w3 n2 248 local min RENYI 1.199269 / TRMI .152143; n3 70 local min RENYI 1.172293 / TRMI .148446; w1 random n1 15 (min RENYI 2.310645 at .6), n2 100/97/99 min 1.560264/1.417803/1.297702, n3 50/50/50 min 1.758128/1.379788/1.193128; 0 violations; S62 closest RENYI 1.004390 | evidence only (weights not saved); all-KKT strengthening still plausible for RENYI(3/2)/TRMI(1/8); stronger candidates fail S62 | **lab evidence** |
| E8 | **Sharp boundaries** | exact rational local KKT brackets: n2 TRMI root .659498565797 [2060933/3125000,65949857/10^8]; n2 RENYI root .658651284049 [8233141/12500000,65865129/10^8]; n3 TRMI root .615472458824 rigorous w5 [1538681/2500000,246189/400000] (w4 finer numeric endpoints [12309449/20000000,30773623/50000000]); n3 RENYI root .615003498155 [61500349/10^8,1230007/2e6]; phase-2 TRMI brackets re-verified | interior branch global status OPEN; only crystals s>=.70 certified global | **exact local brackets / lab** |
| E9 | **Certified-global crystal failures** | n=2 Stage-30 crystals S13=9K1+K4 at s=.70,.75,.80,.85,.90,.95 exact m=1/(9+4/(1+s)^2)=289/3001,49/505,81/829,1369/13921,361/3649,1521/15289; exact weights; receipts match <1e-10; TRMI ratios .0607058–.0616311; RENYI ratios .485627–.492481 both fail rigorously; s=1 crystals fail | outside window only; refute any enlargement containing s>=.70 | **exact + cited certified global** |
| E10 | **K1 n=2 exact rational certificate** | replay PASS exact: H0 49×49 from 181 h_orbit_rationals, symmetric/point-group invariant, exact rational LDLT 49 positive pivots min 4.644668e-9; K1 polynomial expanded over ALL 20,825 unordered degree-3 monomials exact; exact min `m_K1>=92765173/1000000000=.092765173`, argmin [0,0,10]; w5 independently verified; gap to candidate 754821614597/1534511000000000=.000491897 (0.52746%); CLARABEL dedup K1 .0910803567/.0919546224/.0927651605 at s=.56/.58/.60 | K1 alone not exact/global; DNN .0908519723 gap 2.579% | **exact finite K1 lower bound (replayed)** |
| E11 | **K1 n=3 / KKT-MILP / K2** | K1 n=3 constructed N=343, |G|=48, Kh=1536, Kd=19, Ktr=2867 raw→564 dedup; translation-invariant H0 ansatz exactly DNN ϑ^{-n} (n2 .090851972, n3 .027384293) | CLARABEL/SCS incomplete no bound; KKT-MILP n=2 30s all cases time-limited (A fun .094109064 dual .061758446 gap 34.4%; B1b .098775510/.060769040 gap 38.5%; B2/B1a none; run04b none); case A correction: H40 DNN LB .101101859, FISTA UB .103866731, threshold .102848412 ⇒ not ruled out (gap .00175); K2 prior numeric record ≤.093122280 unverified; no n=3/n=4 cert | **partial/negative** |
| E12 | **Global status** | n=1 exact global; DNN floor ϑ^{-n} | n2 s<1 OPEN (K1 gap .5275%); n3 p* OPEN (DNN gap 3.705%, recorded Lasserre-2 gap 3.239%); n4 OPEN; spectral PSD impossible at s=.6 (λ_min=−.0811626<0); no certified-global window counterexample | **open** |
| E13 | **Audit (w5 phase-4 harness)** | 14/14 PASS: rational K1 reconstruction exact, rigorous interval RENYI signs at S62/S65/p*/n1/n2/crystals, S62 α threshold bracket width 1e-5, TRMI/RENYI brackets, crystals, w1/w3/w4 consistency | w3 n2_crystal rows use max-code m=.1 not true crystals (verdict via true crystals unchanged); w2 scalar-only K1 not certified except rational H0 bound; w2 K2 record unverified | **audit PASS** |
| E14 | **Other closure/obstruction** | — | Rényi-2 nΔ≥−ln q_x short at p* (.348665 vs I/8=.420172), S62/S65/crystals; stronger H≥(9/8)(−ln m) fails S62; waterfill short S62 .004189; conditional Rényi .551878<.616343; cap+collision fails p*/S62/S65/crystal; spectral gap 0/reducible; no MTP2 (0/5040) kills FKG/HGR/Griffiths lattice; non-crystallinity product-vs-code closed; product induction fails at n=2/n=3; symmetry averaging raises energy 1.0592x | **negative results** |

## Verdict

- **No all-`n` proof** of TRMI(1/8) or RENYI(3/2); **no certified-global counterexample
  inside `[u1,3/5]` at n=3/4**; only outside-window certified-global failures
  (n=2 crystals s≥.70; s=1 crystals).
- **New Phase-4 positive bits:** endpoint-MGF/Rényi-LP all-n reduction and proof;
  PSD characterization `W_{s^{3/2}}`; exact rational RENYI/TRMI brackets; rigorous
  K1 n=2 rational certificate replay/independent verification (w2+w5);
  case-A over-restriction correction; local KKT/SOSC scan evidence; alpha cutoff.
- **Obstructions:** PSD/entrywise/Hölder/Schur–Horn/universal entropy/variance
  bounds all fall short at S62 or p*; spectral gap/LSI/HGR/FKG unavailable; K1 n=3
  and KKT-MILP incomplete; global optimality open.
- **Missing lemma (BLOCKER.md):** M-TRMI*, sharpest sufficient unproved form
  RENYI(3/2) or weaker RENYI-LP `8nDelta>=B_LP`; conditional Θ<=3.3093664483 is
  conditional only; corridor unchanged. EOH out of scope.
