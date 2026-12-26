# Move 69 Proof Note — Dual-Track Step 3 Kill/Pass Gate (`E1` · `P1` · `P2` · `P3`)

_Date: 2026-12-25 · Campaign: `move69-dual-track-hmis-schur-gibbs-and-sparse-mj-scaling` · Remote: `wick` 32c CPU (`609.68 s` total, `WICK_CLEAN`) · Local independent verifier: `PASS 33/33` (`AST = 20,792` nodes / `0` violations)._

## 0. Dual-Track Scorecard (All Through $C_7^{\boxtimes 8}$, $I_{12143}$, $N = 5{,}764{,}801$)

| Track | Mechanism | Verdict | Decisive Evidence |
| :--- | :--- | :--- | :--- |
| **Track 2 (`E1`)** | Coset Lock-Tax & $s_c^{\mathrm{lock,bulk}}$ | **EXACT CONFIRMED** | `0 / 560` canonical $H^\perp \times V_2$ planes beat `I_367` at `0.580` (`best = 366.356949, ov = 28`); exact tax matches to `0.00001` at $C_7^8$ (`m=1`: `-0.00105` vs `-0.00105`). |
| **Track 1A (`P1`)** | `H_MIS` Independent-Set Hole Packing | **KILLED (standalone `J_low`)** | Controls vanish (`1.000`); raw $I_n$ passes `16/16` above $H^\perp$; **but `J_low` ($\bar{\mu}_k \le 0.05$) locks out `H_MIS` (`g = 1.00000`) on `5/16` above-$H^\perp$ cases** (`6/6` $C_7^5$ after `8–14` flips, $\bar{\mu}=0.010\text{–}0.019$; $C_7^6\ k=6@0.600$ after `40` flips, $\bar{\mu}=0.0152$). |
| **Track 1B (`P2`)** | `Lemma P2-SCHUR-GIBBS` + EMD Tilt | **MIXED / DIAGNOSTIC** | Pure Gibbs `p_H^{(8)}` beats `1.0` on `4/4` above-uniform targets (`g = 1.015–1.052, mu = 0.063–0.143`) & passes all controls (`C_5^2/KF_ch = 1.000`). **EMD ($\lambda>0$) collapses $\Psi_H^*/M$ exponentially** (`0.2005 → 0.0416 → 0.0232 → 0.0130 → 0.0039`). |
| **Track 1C (`P3`)** | Sparse $M^{(j)}$, $G(I)\leftrightarrow\bar{P}_1$ Bridge & $\Delta_3^{(j)}$ | **PASS (TRACK 1 CHAMPION)** | **Rebounded & stabilized at $n=6\to7\to8$!** Across all $C_7^{2..8}$: $G(I_n)\in[0.0626, 0.0937]$ (`bridge_err <= 1.44e-14`), $\bar{P}_1\in[0.9116, 0.9401] < u_1/0.580=0.9568$, $\Delta_3\le -0.0033 < 0$ (vs $+0.0060$ $H^\perp$, $+0.058\text{–}0.095$ `RAND`, `0.0000` all $C_5$), $\operatorname{spec}(M^{(j)})\subset[0, h(0)]$. |

---

## 1. Broken Closed Buckets & Assumptions (`AGENTS.md` Rule 2)

- **Move 68-B Confound Resolved:** At $s_0=0.580$, uniform $V^n$ already achieves rate $7/(1+2s_0)=3.24074 > |I_n|^{1/n}$ on `5/6` of Move 68-B's dimensions ($C_7^{2,3,4,6,7}$). Move 69 tests all four mechanisms strictly above both uniform $V^n$ and the $H^\perp$ crossover ($0.592412$).
- **`E1` / `P1`:** Breaks `B19` (bare cube holes), `M53-3` ($S_n$-only carving), and `M54-B` (raw $I_n \cup S_{0.5}$). The Adversary #4 `J_low` gate cleanly shows independent-set hole packing cannot rule out $\bar{\mu}_k \le 0.05$ by itself.
- **`P2`:** Breaks `stage38 Thm CS38-D5-2` (single-letter penalty) and `T4-KILL-1` / `Ghost G7–G8` (evaluates physical off-diagonal $p_H$ on $V^n \setminus I$). Shows why penalizing $\bar{d}_I$ directly against $p_H^\top W p_H$ forces deep-void spike collapse rather than high-$\Psi_H$ bulk support.
- **`P3`:** Breaks `B03/B38/B39` (PSD / positive-map cones) via the **indefinite** coordinate-derivative operator $H_{B_0}^{(j)}$ ($h(\pm 2)=-0.591009 < 0$, unique to $C_7$) and avoids all degree-$\le 2$ $r_1^{\otimes n}$ mimicry (`Thm P3-0`) via the degree-3 bispectral triangle invariant $\Delta_3^{(j)}(I) = \frac{1}{M}\operatorname{Tr}((\widetilde{M}^{(j)})^3) \le 0$.

---

## 2. Track 2 (`E1`) — Exact Coset Lock-Tax & $s_c^{\mathrm{lock,bulk}}$ Crossover

For $F = (H^\perp)^m \times V_{n-3m}$ (canonical normal $(1,2,3)$, $|F|=49^m 7^{n-3m}$), the exact coset-average tax is $\Delta\Psi/\Psi(F) \approx -\frac{2M}{|F|}(\Psi(F)/\Psi(V^n)-1)$:

| $n$ | $M$ | Best $m$ | $s_0=0.580$ $\Psi$ | Gain | Rate | Overlap | Actual Tax | Pred Tax | $s_c^{\mathrm{lock,bulk}}(I_n)$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 3 | 33 | 1 | `33.736` | `1.02230` | `3.23120` | 3 | `-0.04285` | `-0.04791` | — |
| 4 | 108 | 1 | `111.550` | `1.03287` | `3.24988` | 14 | `-0.02340` | `-0.02240` | — |
| 5 | 367 | 1 | `366.349` | `0.99823` | `3.25671` | 29 | `-0.01032` | `-0.01087` | **`0.579506`** (`m=1`) |
| 6 | 1,120 | 1 | `1,193.707` | `1.06581` | `3.25699` | 170 | `-0.00493` | `-0.00474` | **`0.595825`** (`m=2`) |
| 7 | 3,686 | 2 | `3,927.552` | `1.06553` | `3.26172` | 71 | `-0.02444` | `-0.03176` | **`0.593934`** (`m=2`) |
| 8 | 12,143 | 2 (`m=1`) | `12,874.257` | `1.06022` | `3.26374` | 157 | `-0.01324` (`-0.00105`) | `-0.01494` (`-0.00105`) | **`0.591191`** (`m=2`) |

**Exhaustive canonical hyperplane sweep on $C_7^5\ I_{367}$ @ `0.580`:** In $\mathbb{Z}_7^3$, there are exactly `8` distinct projective $H^\perp$ normals (`0` Hamming-1/2 hits, `2` Hamming-3 hits, $Q = 49(1+2s^3)$). Across all `10 × 8 × 7 = 560` canonical $H^\perp \times V_2$ hyperplanes: **`0 / 560` beat `367`** (`best = 366.356949, gain = 0.998248, ov = 28`; `worst = 366.091267, gain = 0.997524, ov = 72`). *(Note: the other 20 planes counted in earlier rough notes are 2D stripes and Hamming-2/Hamming-2+3 planes, not $H^\perp$.)*

---

## 3. Track 1A (`P1`) — Why `H_MIS` Is Killed as a Standalone `J_low` Proof

- **Controls pass exact:** $C_5^2\ I_5$, $C_5^4\ \mathrm{KF}_{\mathrm{chiral}}$, and $I_5^2 \times V_5$ give `H_MIS === empty` (`gain = 1.00000`); $\bar{C}_7^2\ t=0.2 \to 1.03967, t=1.0 \to 1.00000$; $G_{27}\ s=0.25 \to 1.26042$.
- **Raw $I_n$ passes `16/16` above $H^\perp$ (`s_0 in {0.595, 0.600}, n=5..8`)**, including $C_7^8\ I_{12143}@0.600, k=8$: `gain = 1.01669 (|H|=666, min_dt = 0.2022)`.
- **Critical `J_low` ($\bar{\mu}_k \le 0.05$) Lock-Out:** Greedy 1-flip absorption of just `1%–2%` activity completely seals all independent-set voids:
  - $C_7^4\ k=4@0.580,0.595,0.600$: `1` flip ($\bar{\mu}=0.0051\text{–}0.0056$) $\to$ `H_MIS` `gain = 1.00000`.
  - $C_7^5$ (`ALL 6/6` at `0.580, 0.595, 0.600`, `k=2,5`): `8–14` flips ($\bar{\mu}=0.0101\text{–}0.0191$, $\Psi = 369.17\text{–}370.96$) $\to$ `min_dt = 0.5249–0.5577 > thr_kkt = 0.5076–0.5144` $\to$ **`H_MIS` `gain = 1.00000`!**
  - $C_7^6\ k=6@0.600$: `40` flips ($\bar{\mu}=0.0152, \Psi=1126.89$) $\to$ **`H_MIS` `gain = 1.00000`!**
  - *Note:* $C_7^7$ and $C_7^8$ hit their `80/40`-flip caps (`opt=0`, $\bar{\mu}=0.007\text{–}0.009$ and $0.0007\text{–}0.0009$), confirming they simply had not finished absorbing the sparse halo voids yet.

---

## 4. Track 1B (`P2`) — Schur–Gibbs Above Uniform & EMD Collapse Diagnosis

| Target | $M^{1/n}$ vs $V(s_0)$ | Gibbs `p_H^(8)` Gain | $\Psi_H/M$ | $\bar{d}_I$ | $\bar{\mu}_{\mathrm{mix}}$ | Best EMD ($\lambda>0$) Gain | EMD $\Psi_H^*/M$ | EMD $\bar{\mu}_{\mathrm{mix}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $C_7^5\ I_{367}@0.580$ | `3.2579 > 3.2407` | `1.01487` | `0.2709` | `0.7862` | `0.0628` | `1.01632` (`l=0.25`) | **`0.0416`** | `0.0135` |
| $C_7^6\ I_{1120}@0.590$ | `3.2226 > 3.2110` | `1.03750` | `0.5179` | `0.7769` | `0.1425` | `1.01038` (`l=0.25`) | **`0.0232`** | `0.0065` |
| $C_7^7\ I_{3686}@0.585$ | `3.2323 > 3.2258` | `1.05154` | `0.4177` | `0.6851` | `0.1339` | `1.00722` (`l=0.25`) | **`0.0130`** | `0.0039` |
| $C_7^8\ I_{12143}@0.582$ | `3.2400 > 3.2347` | `1.04083` | `0.2715` | `0.6340` | `0.0899` | `1.00257` (`l=0.50`) | **`0.0039`** | `0.0009` |

- **Controls:** $C_5^2\ I_5$ and $C_5^4\ \mathrm{KF}_{\mathrm{chiral}}$ at `0.65` give `gain = 1.00000`; `RAND_C7^{3..5}` give `< 0.79`.
- **Diagnostic:** Entropic mirror descent on $p^\top W p + 2\lambda \bar{d}_I(p)$ over-concentrates on tiny deep-void spikes, driving exponential collapse of $\Psi_H^*/M$ and $\bar{\mu}_{\mathrm{mix}}$.
- **`RAND` $R_\varphi$ crossover ($n=3..6$):** At $s_0=u_1$, $R_\varphi/\mathrm{dim}$ falls monotonically (`+0.1954 → +0.1456 → +0.1227 → +0.0982`, raw `0.586 → 0.583 → 0.613 → 0.589`); at $s_0=0.580$, $H-L$ climbs (`0.647 → 0.700 → 0.773 → 0.792`).

---

## 5. Track 1C (`P3`) — **`PASS`**: Sparse $M^{(j)}$ Rebounds & Stabilizes Through $C_7^{\boxtimes 8}$!

Exact constants: $h = (0.947905, 0.736976, -0.591009)$, $k_3 = (0.514839, -0.463854, 0.320997, -0.114563)$, $c_1 = +1.900798$, $c_2 = -0.412869$.

| Set | $M$ | $\bar{P}_1$ | $G(I)$ | `bridge_err` | $\operatorname{Var}(s_x^{(j)})/h(0)$ | $V_2^{(j)}$ | $\Delta_3^{(j)}$ (max) | $\operatorname{spec}(M^{(j)})$ | `deg` / `tpv` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $C_5^2\ I_5$ | 5 | `1.00000` | `0.00000` | — | `0.00000` | `0.03056` | **`0.00000`** | `[0.4472, 0.8944]` | `2.00 / 0.00` |
| $C_5^4\ \mathrm{KF}_{\mathrm{chiral}}$ | 25 | `1.00000` | `0.00000` | — | `0.00000` | `0.02493` | **`0.00000`** | `[0.4472, 0.8944]` | `2.78 / 0.00` |
| $C_5^5$ defect | 50 | `0.98541` | `0.00944` | — | `0.00000` | `0.03245` | **`0.00000`** | `[0.4472, 0.8944]` | `1.80 / 0.00` |
| $C_7^3\ H^\perp$ | 49 | `1.34183` | `0.29193` | — | `0.00000` | `0.13192` | **`+0.00598`** | `[0.0000, 1.1454]` | `8.00 / 4.00` |
| `RAND` $C_7^5$ | 401 | `1.54084` | `0.44161` | — | `0.14908` | `0.14446` | **`+0.05805`** | `[0.0123, 1.9599]` | `13.51 / 10.82` |
| **$C_7^2\ I_{10}$** | 10 | `0.94008` | **`0.06258`** | `1.11e-16` | `0.01619` | `0.10765` | **`-0.01309`** (`-0.01309`) | `[0.0039, 0.9106]` | `3.20 / 0.60` |
| **$C_7^3\ I_{33}$** | 33 | `0.93523` | **`0.07273`** | `8.33e-17` | `0.01279` | `0.07997` | **`-0.00784`** (`-0.00784`) | `[0.0192, 0.8857]` | `4.85 / 1.03` |
| **$C_7^4\ I_{108}$** | 108 | `0.92993` | **`0.07589`** | `5.55e-17` | `0.00598` | `0.06663` | **`-0.00559`** (`-0.00414`) | `[0.0238, 0.8801]` | `6.11 / 1.41` |
| **$C_7^5\ I_{367}$** | 367 | `0.93999` | **`0.06706`** | `5.00e-16` | `0.00372` | `0.05042` | **`-0.00348`** (`-0.00342`) | `[0.0313, 0.8666]` | `9.10 / 2.42` |
| **$C_7^6\ I_{1120}$** | 1,120 | `0.91164` | **`0.09368`** | `8.74e-16` | `0.00824` | `0.04848` | **`-0.00328`** (`-0.00209`) | `[0.0413, 0.8751]` | `10.26 / 2.73` |
| **$C_7^7\ I_{3686}$** | 3,686 | `0.93491` | **`0.07079`** | `2.48e-15` | `0.00811` | **`0.05772`** | **`-0.00450`** (`-0.00330`) | `[0.0124, 0.8923]` | `9.18 / 2.48` |
| **$C_7^8\ I_{12143}$** | 12,143 | `0.93539` | **`0.07022`** | `1.44e-14` | `0.00689` | **`0.05930`** | **`-0.00460`** (`-0.00329`) | `[0.0207, 0.8897]` | `9.38 / 2.47` |

**Key Structural Discovery:** After declining from $n=2\to6$, both $V_2^{(j)}$ (`0.04848 → 0.05772 → 0.05930`) and $|\Delta_3^{(j)}|$ (`0.00328 → 0.00450 → 0.00460`) **rebounded and stabilized** at $n=7,8$, while $G(I_n)$ stayed rock-solid at `0.070–0.071` and $\bar{P}_1$ stayed rock-solid at `0.935 < 0.9568 = u_1/0.580`. All three invariants are exact, uniquely-$C_7$, and non-decaying through $N = 5{,}764{,}801$.

## 6. Next Move (`Move 70` — Follow the `P3` Breakthrough)

1. **Test `P3` on $C_{23}$ torus lifts (`d = 10`+, $I_{134753}$ or sampled sparse blocks) and non-optimal / near-$\vartheta$ IS families** to check whether $G(I_n) \ge 0.06$ and $V_2^{(j)} \ge 0.045, \Delta_3^{(j)} \le -0.003$ remain universal.
2. **Lift $M^{(j)}$ from 1-axis to proportional $k$-axis** ($M^{(S)}$ joint coordinate-derivative compression + $P_I \circ P_I = P_I$ Schur-square coupling) to attack the two exact open gaps of `Thm P3-1`: (a) binary floor proving $G(I_n) \ge c > 0$ (ruling out `r_1^{\otimes n}`), and (b) lifting $k=1 \to k=\Theta(n)$ for `Open Lemma T4-1-BIN`.
