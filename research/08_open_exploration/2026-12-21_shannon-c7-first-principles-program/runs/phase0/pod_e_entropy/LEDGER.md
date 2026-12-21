# LEDGER — Pod E (entropy / global optimization / proportional rank)

Status vocabulary: `proved` (all-`n` proof written/reviewed), `exact` (exact rational/
algebraic finite computation), `candidate` (definition + small calibration, all-`n`
lemma open), `obstruction` (route closed/conditional no-go), `refuted-subclass`,
`lab` (numerical finite-level data only), `open`.
Every `candidate`/`lab` entry is **not** a `Theta(C7)` bound.

Certified corridor (unchanged): `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.

---

## 1. Primary track — entropy / global minimizers of `m_n(s)`

| ID | Object / statement | Definition (short) | Laws / calibration | Falsifier / blocker | Status |
| :--- | :--- | :--- | :--- | :--- | :--- |
| E0 | All-`n` interval entropy floor (C1/SP/G2 architecture) | `D_n(s)=min_{p in Argmin_n(s)} (H(p)+log m_n(s))/n`; exist `[s1,s2] subset (u1,1)`, `c>0`: `D_n(s)>=c` all `n,s` | R30-1 `(1/n)log alpha_n = log vartheta - int_{u1}^1 Lambda_n(s) ds/s` proved; `Theta<theta` follows (stress-test §1); C5 even powers degenerate `D_{2k}(u1)=0` | sequence of global minimizers/near-codes with `D_n(s_j)->0`; cf. W6_SP | **open** (recorded architecture; conditional only) |
| E1 | **TRMI(1/8)** — two-replica mutual-information floor | `Delta_n(s) >= (1/8) I_q(X;Y)/n` for global minimizers, `s in [u1,3/5]`; `q(x,y)=p_xp_y W^{otimes n}_{xy}/m_n` | Holds n=1,2,3 window data; min ratio `0.145288` (n=3 p*); exact n=1 Branch-A interval certificate `[277479/500000,3/5]` (100 cells, β=1/8,1/7); fails at s=1 crystals; unscaled form impossible (`I_q/n>=log(vartheta u1)=.610399`, `Delta<=log3`); product-additive | all-`n` TRMI; falsifier: global minimizer with `Delta < (1/8) I_q/n` (window) or near-crystal `Delta->0` | **candidate** (w1) |
| E2 | **EOH(9/20,1/2)** — excess-entropy / overlap Hölder floor | `Delta_n(s) >= (9/20) Lambda_n(s)^{1/2}` for global minimizers, `s in [14/25,3/5]`; `Lambda=E_q[a]/n` | Holds n=1 (12 rational s), n=2 exact KKT (s=1,3/5,14/25,57/100,23/40,29/50), n=3 p* at 3/5 (min ratio `0.452159`); dense grids min `0.481214`/`0.468871`; C5 n=1 min `0.581492`; fails local KKT S62/S65 (`0.340542`,`0.358362`) and delta mixtures | all-`n` EOH; falsifier: global minimizer with `Lambda>0`, `Delta<0.45 sqrt(Lambda)`; smallest open n=3 at s<.6, n=4 at .6 | **candidate** (w4) |
| E3 | Proved reverse entropy–slope envelope | `Delta_n(s;p) <= F_s(Lambda_n(s;p))=h_2(Lambda)+Lambda log(2s)` | proved identity (S30-3A.Bridge; rechecked w4); `F_s(x)~x log(1/x) << c x^{1/2}` | none (proved); implies EOH forces `Lambda>=x0(s)>0` | **proved** |
| E4 | Atom cap, support, cap-defect entropy | `p_x<=m_n(s)`; `|supp p|>=1/m_n(s)>=alpha_n`; `Delta_n >= -delta m_n log(delta)/n` where `1/m_n=k+delta` | proved all `n,s,p in Argmin` (w4 Lemma A) | sharp at exact codes (`delta=0`, bound 0); gives no positive floor alone | **proved** |
| E5 | Crystal equivalence | `Lambda_n(s;p)=0` iff `p` uniform on maximum independent set and `m_n(s)=1/alpha_n` | proved all `n,s` (w4 Lemma B); C5 even powers are on this branch for all s | this is the allowed `0>=0` branch; an exact-crystal minimizer at s in (u1,1) falsifies non-crystallinity | **proved** |
| E6 | Exact n=1 phase diagram | `m_1(s)=(1+s-s^2)/(5-s-s^2)` on `[u1,s1*]` (support {0,1,2,3,5}); `(1+s)/(2(2+s))` on `[s1*,1]` (support {0,1,3,5}); `s1*=(sqrt5-1)/2`; `m_1(3/5)=31/101` | exhaustive rational KKT over 127 supports; algebraic identity `s^4-3s^2+1=(s^2+s-1)(s^2-s-1)`; w1/w4 | continuum-global Branch A vs other branches checked at 9 rational s (not symbolic Sturm over continuum) | **exact/proved algebra** (w1,w4) |
| E7 | Exact n=2 rational KKT points & n=3 saved `p*` | `m_2(3/5)=143104/1534511` (S20); `p*` support 87, `m*=2218112/77998197`, exact residual 0, off-slack `1833619/1949954925` | exact weights positive, tangent PD (w1,w4); n=3 stats `H=4.0484`, `Delta=.162790`, `Lambda=.129620`, `C1=.395918`, `Theta=.276388`, `I_q=3.361389` | global optimality of `p*` open (Lasserre-2 .02751686 < .02843799); n=2 global status only strict local + S30 bracket | **exact KKT / lab** |
| E8 | C1 / Theta_n / Gamma / Phi identities | `C1=2Vh+E-Var_q(r)=Theta+2Gamma`, `Theta>=0=>C1>=0=>Phi>=0`, `C1<=Phi` | proved algebra; all-KKT C1<0 refuted by exact S62 (`C1=-.00204904`), S65 (`C1>0,Theta<0`) (W6_C1); all data at n<=5 C1>0 at global candidates (prior campaigns) | `C1_alln` over global minimizers open; an exact global minimizer with C1<0 falsifies | **open** (context; not new) |
| E9 | Secondary ratio conjectures at s=3/5 | `Delta >= Var_q(a)/n` etc. | holds computed global minimizers n=1,2,3 (`1.867,1.148,1.093`); fails local KKT (`min .821637` n=2, `.697168` n=3) and n=2 s=.7,.8,.9 (`~.989`) | clean window/global conjecture only; no proof | **lab/candidate** (w1) |
| E10 | Conditional bounds from TRMI / EOH | R30-1 + interval floor | TRMI ⇒ `Theta<=3.3140073572`; EOH ⇒ `Theta<=3.3165802608` | **conditional only**, not corridor movement | **conditional** |

---

## 2. Weighted-C5 / type-adaptive / convex-corner track

| ID | Object / statement | Definition (short) | Laws / calibration | Falsifier / blocker | Status |
| :--- | :--- | :--- | :--- | :--- | :--- |
| B1 | Weighted-pentagon fixed-type strict gap | `C(C5,P) < lambda(C5,P)` for one full-support P. **CORRECTION (2026-12-21, Pod S w1 audit): does NOT by itself imply `Theta(C7)<vartheta` as written; Step-19 letter inequality `Theta(C7)^5>=Theta_w(H6)` and `Thm D2 Theta_w(P*)<=Theta_w(H6)<=322+Theta_w(Q)` put `Theta_w(P*)` on the lower-bound side. Open separate weighted-C5 question / possibly lower-bound-side, not a proven strict-branch route.** | `C<=lambda`; `C(C5,U)=lambda(C5,U)=log sqrt5`; weighted P* constants verified (`alpha_w=367`, `alpha_w^2=134753`, `theta_w=367.5885577`, `lambda(p*)=.1417522471`) | W-01 killed type-refined fractional Haemers only by uniform calibration `H_f(C5)=5/2!=sqrt5`; a rigorous `F_{H_f}(C5,P0)<lambda(C5,P0)` at non-uniform P0 remains an open weighted-C5 question and does NOT by itself imply `Theta<theta` without a new reduction; no such value known | **open**; field not refuted; not a proven strict-branch route |
| B2 | **Collective-handle theta entropy** `Lambda_coll` | `m_{P,n}=P_sym^n v_x`, `|C|<=||m||^{-2}`, `Lambda_coll=-lim (1/n)log||m_{P,n}||^2`; coupling form `min_pi [I(pi)-sum pi log G_ij]` | uniform C5 exact `log sqrt5` (`Q(sqrt5)`); weighted P* direct/coupling `~.14175225`; exact collapse theorem `Lambda_coll(U,P)=lambda_U(P)` (Bombieri–Fock + Laplace); `f_coll=vartheta`, C7=3.317667, G27=9 | collapse theorem proves no strict gap; G27 fails `<=7` | **obstruction** (w2) |
| B3 | Asymmetric collective handle / lemma SL | `M_n(U,P)=max_{||w||=1} min_{x in T_P^n} |<w,v_x>|`; valid `|C|<=M_n^{-2}`; **SL**: `M_n=||m_{P,n}||` | tested n<=4 (11 types, up to 6 words, all sign patterns, SOCP) equality `<1.2e-9` | if SL holds all n collapses to lambda; if `M_n/||m||` exponential, `Lambda_dir<lambda` possible. Missing: prove/refute SL for all n | **open lemma/candidate** (w2) |
| B4 | Convex-corner functor / spectral point | `H_C(P)=min_{x in C}-sum P_i log x_i`; `f_C(G)=max_P exp H_C(P)=1/m(C)`; corner axioms C1-C4 | `C_theta=TH(bar G)` gives `f(C7)=vartheta` (G27=9); `TH` gives `7/vartheta=2.1099<alpha`; `VP` gives `7/3`; `QSTAB/FRAC` give 2; natural families F1-F4 refuted (C7 window vs G27 conflicts; C3/C4 failures) | need admissible corner with `m(C5)=1/sqrt5`, `m(C7) in (1/vartheta,1/sqrt10]` (<=.3068576 using Theta_lo), `m(G27) in [1/7,1/6]`, or prove none exists | **obstruction for natural families; open** (w5) |
| B5 | Nesting / VP-sandwich no-go | any corner `VP(C7) subset C subset TH(C7)` has `f(C7) in [7/vartheta,7/3]` | exact `m` interval `[3/7, vartheta/7]`; `VP(C7)` not subset `C_theta(C7)`; restricting `C_theta` only increases `f(C7)>=vartheta` | no-go is proved for the literal sandwich; a beating corner must be larger than `C_theta` on C7 while `f(C5)=sqrt5` | **proved no-go** (w5) |
| B6 | Axiom conventions / trap | literal C4 plain homomorphism fails even for `C_theta` at fold `C7->C5`; `VP` fails C2 (`5/4>1`), `VP/TH/QSTAB` fail C3 at `K1⊔K1`, `FRAC` fails C1 at `K1` | exact witnesses w5 | Vrana text loses complement overlines; convention must be fixed before using C4 | **exact diagnostic** |

---

## 3. Mixed Lovász–Motzkin / proportional-rank track

| ID | Object / statement | Definition (short) | Laws / calibration | Falsifier / blocker | Status |
| :--- | :--- | :--- | :--- | :--- | :--- |
| C1 | Mixed kernel & `Theta_mix` | `L_{u1}=I+u1 A`, `Q=I+A`, `M_{d,k}=L^{otimes(d-k)} otimes Q^{otimes k}`, `Psi_{d,k}=1/min p^T M p`, `Theta_mix(theta)=lim_{k/d->theta} Psi^{1/d}`, `g=log Theta_mix` | soundness `alpha_d<=Psi<=vartheta^d`; supermultiplicativity; `g` concave continuous nonincreasing, `g(0)=log vartheta`, `g(1)=log Theta`; chord <=g<=min(log vartheta,(1-theta)log(7/2)+theta log Theta); Fekete `Theta_mix(theta)=sup_d Psi_{d,theta d}^{1/d}` | `Theta<theta <=> exists theta in (0,1): Theta_mix(theta)<vartheta`; missing coupled non-DNN all-d inequality M2 | **proved laws; open target** (w3/lead) |
| C2 | C5 exact all-d identity | `Psi_{d,k}(C5)=5^{d/2}` for `0<=k<d`; `k=d`: `alpha(C5^{⊠d})` | new all-d proof for all d; checks (5,2),(5,3),(6,2),(6,3),(6,5) energy errors `<=1.1e-16`; exact factor energies in `Q(sqrt5)` | none (proved) | **proved** (w3) |
| C3 | Discrete convexity (L) & conditional affineness | (L): `k->log Psi_{d,k}` convex on `{0..d}` for every d | (L) ⇒ `g<=chord` ⇒ with tensor floor `g=chord` ⇒ `Theta_mix(theta)=vartheta^{1-theta}Theta^theta`; d=2 rigorous from U21-2b `10.434196<sqrt10*vartheta=10.491385`; beta=1 proxies convex at d=2..5, d=6 endpoint kink only | **falsifier of (L):** any d,k with strict violation; d=6 (L) forces `alpha(C7^6)>=1112` (trivial UB) or `>=1121` (K2 UB), above record 1109. Least falsifier: proof `alpha_6<=1120` or exact `alpha_6=1109` | **conditional obstruction; open lemma** |
| C4 | DNN tightness | `<X_Lov^{otimes d}, M_{d,k}>=1` | proved; CLARABEL numeric `1±1e-13`; no PSD+nonneg dual beats `vartheta^d` | kills DNN subclass | **proved/refuted-subclass** (w3) |
| C5 | Decoupled block covers / K2-parity | `Psi(L^{ox r} ox Q_G)<=beta_r alpha(G)` etc. | U21-2a/b, U22-1: `beta_r>=vartheta^r`; `K2^{otimes 2}` ceiling at (4,2) `121.22367>121.15219`; r=1 parity surplus `O(1/alpha_k)` vanishes along proportional rank | kills decoupled / parity-lift subclasses; not a proof for genuinely coupled M2 | **refuted-subclass** (record/w3) |
| C6 | Beta=1 lab proxies d<=6 | values in CALIBRATION §7 | `(2,1) in [10.317667,10.434196]`; `(3,1)=34.724871`, `(3,2)=33.317667`, `(4,2)=111.708451`, `(4,3)=109.483018`, `(5,1)=385.388215`, `(5,2)=372.949180`, `(5,3)=370.101339`, `(5,4)=368.207751`, `(6,5)=1217.583865` (tensor floor), etc. | all are **lower bounds on Psi** (upper bounds on min energy), not exact global values; true Psi larger | **lab** |
| C7 | Missing all-d lemma M2 | exists `theta_0 in (0,1)`, `c>0`: `min_p p^T M_{d,k} p >= (vartheta+c)^{-d}` for all large d, `k=floor(theta_0 d)` | equivalently `g(theta_0)<=log vartheta-c'` | falsifiers: explicit (d,k) feasible p; proof of (L) all d; proof Theta=vartheta | **open blocker** |
| C8 | G27 calibration | `alpha(G27)=6`, `vartheta=9`; `Psi_{1,0}=9`, `Psi_{1,1}=6`, `Psi_{2,0}=81` exact; `Psi_{2,1}>=54`, `Psi_{2,2}>=36` | exact (w3/w5) | G27 control `f<=7` for spectral points; for `Psi` consistency `Psi<=vartheta^d` holds | **exact/calibration** |

---

## 4. Pod-level verdict and next tests

- **Primary:** two concrete new all-`n` entropy–overlap candidates, **TRMI(1/8)** and
  **EOH(9/20,1/2)**, pass all exact/small-n calibration, are distinct from C1/LC/SP/ED,
  fail at local KKT minima / crystals as they must, and would each imply
  `Theta(C7)<vartheta` by a proved algebra chain if established for all `n`. The
  single missing lemma is the all-`n` entropy–overlap floor (`BLOCKER.md`). Smallest
  open checks: n=3 at `s in [14/25,3/5)`, n=4 at `s=3/5`, and global optimality of
  `p*` at n=3,s=3/5.
- **Weighted-C5:** the new collective-handle entropy is a genuine new type-adaptive
  bound but collapses exactly to Marton's theta; the asymmetric extension is the only
  live new entropy object (lemma SL). The weighted-pentagon gap remains open as a
  separate weighted-C5 question and is NOT a proven strict-branch route: per the
  2026-12-21 Pod S w1 correction, the primary Step-19 lines put `Theta_w(P*)` on
  the lower-bound side of `Theta(C7)^5`, so a weighted-C5 upper bound below
  `vartheta` does not upper-bound `Theta(C7)` without a new reduction. The
  convex-corner landscape has exact no-go zones and natural families are refuted.
- **Mixed LM:** the kernel family is structurally well understood (superadditivity,
  concavity, chord sandwich, DNN tightness, refuted decoupled mechanisms); the open
  content is M2, with the conditional affineness obstruction (L) and its falsifiable
  d=6 record prediction `alpha_6>=1121`.
- **Corridor unchanged.** No finite number produced here is a `Theta(C7)` bound; only
  the conditional implications (explicitly labelled) would move it if their all-`n`
  lemmas were proved.
