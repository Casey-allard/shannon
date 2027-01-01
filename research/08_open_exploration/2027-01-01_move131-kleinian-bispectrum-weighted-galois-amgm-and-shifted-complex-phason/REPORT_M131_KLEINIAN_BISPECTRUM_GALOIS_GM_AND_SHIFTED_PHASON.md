# Move 131 Report — Kleinian Integer Bispectrum, Exact Galois Geometric-Mean Cone inside $\mathrm{CLQ}_n(C_7)$, & Shifted Multi-Multiplier 2D Complex Phason Tori

_Verified 2027-01-01 UTC. All scripts run single-threaded under `PYTHONDONTWRITEBYTECODE=1 python3 -B -W error` with zero warnings._

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Prior-art citations (diagnostic, explicit credit):**
  - [`gen14_proposal.md`](../../../04_specialized_attacks/upper_attack_v6/gen14/wild/gen14_proposal.md) (`Thm W22.2'/W22.3'`): Fano–Galois cube identity $(1+\zeta_7^k)(1+\zeta_7^{2k})(1+\zeta_7^{4k}) = 8^{\delta_{k=0}}$.
  - [`DIVISIBLE_PACKETS.md`](../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/DIVISIBLE_PACKETS.md): noted that plain unweighted Galois AM–GM floor `3/M` lies below Parseval scale asymptotically.
- **Verification artifacts:**
  - Track 1 (`26.10s PASS`, zero warnings): [`check_track1_kleinian_bispectrum_and_galois_gm.py`](checks/check_track1_kleinian_bispectrum_and_galois_gm.py) · [`track1_results.json`](data/track1_results.json)
  - Track 2 (`38.90s PASS`, zero warnings): [`check_track2_shifted_complex_phason_and_mis.py`](checks/check_track2_shifted_complex_phason_and_mis.py) · [`track2_results.json`](data/track2_results.json)

---

## 1. Theorem 131.1 — Kleinian Integer Bispectrum & Chiral Asymmetry Law

### Statement & Proof
Let $I \subseteq \mathbb{Z}_7^d$ be any $\{0,1\}$-set with DFT $F(k) = \sum_{x \in I} \zeta_7^{-k \cdot x} \in \mathbb{Z}[\zeta_7]$, and let $\omega := \frac{1 + i\sqrt{7}}{2} = -(\zeta_7^3 + \zeta_7^5 + \zeta_7^6)$ (so $\zeta_7 + \zeta_7^2 + \zeta_7^4 = \omega - 1$, $\omega^2 - \omega + 2 = 0$). For every frequency $k \in \mathbb{Z}_7^d$, define the **quadratic-residue (QR) bispectrum**:
$$\mathcal{B}_{\mathrm{QR}}(k) := F(k)\,F(2k)\,F(4k).$$

1. **Exact Kleinian integrality:** The Galois automorphism $\sigma_2 : \zeta_7 \mapsto \zeta_7^2$ generates the quadratic-residue subgroup $H = \{1, 2, 4\} \subset (\mathbb{Z}/7\mathbb{Z})^\times$ and cyclically permutes the three factors of $\mathcal{B}_{\mathrm{QR}}(k)$. Therefore $\mathcal{B}_{\mathrm{QR}}(k) \in \mathbb{Z}[\zeta_7]^H = \mathbb{Z}[\omega] = \{a + b\omega : a, b \in \mathbb{Z}\}$.
   Equivalently, $b_k := \frac{2\,\mathrm{Im}\,\mathcal{B}_{\mathrm{QR}}(k)}{\sqrt{7}} \in \mathbb{Z}$, $2\,\mathrm{Re}\,\mathcal{B}_{\mathrm{QR}}(k) = 2a_k + b_k \in \mathbb{Z}$ with $2\,\mathrm{Re}\,\mathcal{B}_{\mathrm{QR}}(k) \equiv b_k \pmod 2$, and $a_k = \mathrm{Re}\,\mathcal{B}_{\mathrm{QR}}(k) - b_k/2 \in \mathbb{Z}$.
2. **Exact norm identity:** Since $F(4k) = \overline{F(3k)}$, the Kleinian norm equals the cyclotomic norm:
   $$N_{\mathbb{Q}(\sqrt{-7})/\mathbb{Q}}(\mathcal{B}_{\mathrm{QR}}(k)) = a_k^2 + a_k b_k + 2 b_k^2 = |\mathcal{B}_{\mathrm{QR}}(k)|^2 = |F(k)|^2 |F(2k)|^2 |F(3k)|^2 = N(k) \in \mathbb{Z}_{\ge 0}.$$
3. **Exact translation invariance:** Shifting $I \mapsto I + t$ multiplies $F(k)F(2k)F(4k)$ by $\zeta_7^{-(1+2+4)k\cdot t} = \zeta_7^{-7 k \cdot t} = 1$.
4. **Inversion-symmetry collapse:** If $-I = I + t$ for some $t \in \mathbb{Z}_7^d$, then replacing $I$ by its shifted copy makes $F(k) \in \mathbb{R}$ for all $k$, forcing $\mathcal{B}_{\mathrm{QR}}(k) \in \mathbb{R} \cap \mathbb{Z}[\omega] = \mathbb{Z}$ and hence **$b_k = 0$ identically** (zero Kleinian chirality). The same holds whenever $F(k)$ is replaced by real positive magnitudes $\sqrt{|F(k)|^2}$.

### Verified Census Across `C_7` Benchmarks & Inversion-Symmetric Controls

| Code | $d$ | $M$ | $7 \mid M$ | Inv. Sym | `max_a_err` | `max_b_err` | Parity viol. | Trans. inv. err | Chiral frac ($b_k \ne 0$) | `min N` | `zero N` | $\mathrm{GM}(N)^{1/(3d)}$ | $n_2=0$ $\mathrm{GM}(N)^{1/(3d)}$ |
| :--- | ---: | ---: | :---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `C7_I3` | 1 | 3 | no | yes | `2.2e-16` | `2.2e-17` | 0 | `1.7e-17` | `0.0%` | 1 | 0 | `1.0000` | `1.0000` |
| `C7_I10` | 2 | 10 | no | no | `3.6e-15` | `3.6e-15` | 0 | `8.4e-18` | `62.5%` | 1 | 0 | `1.5777` | `1.1506` |
| `C7_I33` | 3 | 33 | no | no | `4.5e-13` | `3.4e-13` | 0 | `1.1e-17` | `96.5%` | 1 | 0 | `2.0365` | `1.5769` |
| `C7_I108` | 4 | 108 | no | no | `3.6e-12` | `1.4e-12` | 0 | `4.3e-18` | `94.8%` | 1 | 0 | `2.0211` | `1.5471` |
| `C7_I367` | 5 | 367 | no | no | `1.2e-10` | `9.1e-11` | 0 | `6.1e-18` | `98.6%` | 1 | 0 | `2.1805` | `1.8299` |
| `C7_d6_M1120` | 6 | 1120 | yes | no | `9.3e-10` | `8.1e-10` | 0 | `9.9e-19` | **`99.9%`** | 7 | 0 | `2.5868` | `2.2818` |
| `C7_sym_I3^1..3` | 1..3 | 3, 9, 27 | no | yes | `<=1.1e-13` | `0.0e+00` | 0 | `<=1.9e-17` | **`0.0%`** | 1 | 0 | `1.000..1.361` | `1.000..1.966` |

- **Direct structural consequence:** On `C7_d6_M1120`, `117,588 / 117,648` (`99.949%`) of all nonzero frequencies—and `728 / 728` (`100.0%`) of the critical $n_2 = 0$ sub-family—are strictly chiral in the Kleinian imaginary axis ($b_k \ne 0$). Enforcing global inversion symmetry ($x \mapsto -x \pmod 7$) in a symmetry-quotient MILP or SDP erases virtually all of the complex phase signature of optimal $C_7$ codes.
- Note also the contrast with `C7_d6_M1120` having `re_zero_count = 210` (`2a_k + b_k = 0`) while still having `zero_norm_count = 0` (`min N = 7`).

---

## 2. Theorem 131.2 — Zero-Loss $7 \nmid M$ Reduction, Exact Convex Galois Geometric-Mean Cone inside $\mathrm{CLQ}_n(C_7)$, & Analytic Hölder Decay Law

### Zero-Loss $7 \nmid M$ Reduction & Exact Convex Constraint
If $I \subseteq \mathbb{Z}_7^n$ is an independent set with $7 \mid |I|$ ($|I| \ge 2$), deleting any single vertex produces $I'$ with $M = |I'| = |I| - 1$, $7 \nmid M$, and $|I'|^{1/n} \to |I|^{1/n}$ as $n \to \infty$. Whenever $7 \nmid M$, $F(k) \equiv M \not\equiv 0 \pmod{1 - \zeta_7}$ in $\mathbb{Z}[\zeta_7]$, so $N(k) = |F(k)F(2k)F(3k)|^2 \in \mathbb{Z}_{\ge 1}$ for every $k \in \mathbb{Z}_7^n \setminus \{0\}$. Averaging over $S_n \times \{\pm 1\}^n$ orbit types yields the exact convex geometric-mean constraint for every Galois orbit $(i_1, i_2, i_3)$:
$$\big(\widehat{A}(i_1)\,\widehat{A}(i_2)\,\widehat{A}(i_3)\big)^{1/3} \ge \frac{1}{M}$$
(and $\widehat{A}(i_1) \ge 1/M$ for Galois-fixed orbits $n_1 = n_2 = n_3$).

Because `CLARABEL` emitted power-cone / rotated-SOC accuracy warnings at $n = 4$ (`M_floor ~ 121.15`, condition ratio `~ 15,000`), `solve_gm_cone` solves the **exact outer-approximation AM–GM cutting-plane LP** via `HiGHS` (zero warnings under `-W error`). Every cut
$$w_1 \widehat{A}(i_1) + w_2 \widehat{A}(i_2) + w_3 \widehat{A}(i_3) \ge \frac{3(w_1 w_2 w_3)^{1/3}}{M_{\mathrm{floor}}}$$
is mathematically sound for all $\widehat{A} \ge 0$ regardless of iteration count, guaranteeing a strictly valid upper bound.

### Exact Bounds Table ($n = 2, 3, 4$)

| $n$ | $\vartheta_7^n$ | `Del+GM_FP` | `rel_gap` (`Del`) | `CLQ_n` (M128) | `CLQ_n + unw AM-GM` | **`CLQ_n + GM_FP`** | Root | `dCLQ` | `vs vt_7^n` | `min_gm` check |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | `11.00691570` | `10.90634493` | `9.137e-3` | `10.50000000` | `10.47300848` | **`10.35514447`** | `3.21794103` | `-0.144856` | `-0.651771` | `0.999964` |
| 3 | `36.51728327` | `36.49296782` | `6.659e-4` | `36.33154047` | `36.31842168` | **`36.23349921`** | `3.30905073` | `-0.098041` | `-0.283784` | `0.999999` |
| 4 | `121.15219321` | `121.14686516` | `4.398e-5` | `121.15219321` | `121.15219321` | **`121.14453886`** | `3.31761480` | `-0.007654` | **`-0.007654`** | `0.999883` |

- **Landmark finite-$n$ separation:** `CLQ_4 + Galois-GM` (`121.14453886`, root `3.31761480`) is the **first convex relaxation at $n = 4$ in our campaign chain** to stay strictly below $\vartheta_7^4 = 121.15219321$, breaking the exact `n = 4` collapse of both 1-coordinate `LL_4^{all}` (Move 128) and entangled 2-block separation (Move 129), as well as unweighted AM–GM (`121.15219321`). At $n = 3$, it tightens Move 128's `36.33154047` by `-0.098041` to `36.23349921`.
- **Soundness & `C_5` calibration:** Real $C_7$ codes satisfy Galois-GM with zero violations (`C7_I3`: `1.0000000000`, `C7_I10`: `1.0000000000`, `C7_I33`: `3.1438807574`, `C7_I108`: `1.4546619669`; `I_3` and `I_10` are **exactly tight**). On $C_5$, `C5_2_M5` ($5 \mid 5$) has `20` zero-norm modes (`min_norm = 0`), while deleting 1 vertex (`C5_2_M4_del1`, $5 \nmid 4$) restores `0` zero norms (`min_norm = 1`, `min(M * gm) = 1.0`).

### Honest Asymptotic Scope: Exact Hölder Decay Law
Using the dual Lovász kernel $\widehat{w}(0) = 7/\vartheta_7 \approx 2.109916$, $\widehat{w}(1) \approx 1.692021$, $\widehat{w}(2) \approx 0.753020$, $\widehat{w}(3) = 0$, restricting to the $n_2 = 0$ sub-family ($k \in \{0, \pm 1\}^n \setminus \{0\}$) and optimizing the weighted AM–GM dual multiplier $\varepsilon > 0$ yields:
$$S_1 := \widehat{w}(0)^{2/3} + 2\big(\widehat{w}(1)\widehat{w}(2)\big)^{1/3} = 3.813249, \qquad \rho_{\mathrm{GM}} := \left(\frac{S_1}{7\vartheta_7}\right)^{3/2} = 0.06653443.$$
- Observed `Del+GM_FP` relative gaps match $2 \rho_{\mathrm{GM}}^n$ tightly:
  - $n = 2$: `9.137e-3` vs `2 rho^2 = 8.854e-3`
  - $n = 3$: `6.659e-4` vs `2 rho^3 = 5.891e-4` (ratio `0.072875`)
  - $n = 4$: `4.398e-5` vs `2 rho^4 = 3.919e-5` (ratio **`0.066047`** vs $\rho_{\mathrm{GM}} = 0.066534$!)
- **Exact barrier to an asymptotic strict beat from plain `N(k) >= 1`:** To keep $1 - M/\vartheta_7^n = \Omega(1)$ via this Hölder mechanism requires $N_{\min}^{1/(3n)} \ge \frac{7\vartheta_7}{S_1} = \mathbf{6.090258}$ per coordinate (above both the Parseval mean $\approx 3.26$ and empirical `C7_d6_M1120` values `2.5868` overall / `2.2818` on $n_2 = 0$). This confirms quantitatively the remark in `DIVISIBLE_PACKETS.md`: plain Galois-GM strictly beats $\vartheta_7^n$ at every finite $n$, **not** at the exponential rate scale, unless paired with a super-Parseval lower bound on $N(k)$ or stronger coupling beyond `CLQ_n`.

---

## 3. Theorem 131.3 — Shifted Multi-Multiplier 2D Complex Phason Tori on `d = 4, 6`

Using primitive moduli ($\gcd(a,b) = 1$) so $\mathbb{Z}[i]/(\alpha) \cong \mathbb{Z}_M$ and $\mathbb{Z}[\omega]/(\alpha) \cong \mathbb{Z}_M$ are cyclic, Track 2 adds:
1. Exact $O(7^d)$ separable `{-1, 0, 1}` box-convolution conflict counting (cross-checked against `build_conflict_adj_bits` on every candidate),
2. Coordinate-wise phase-shift optimization $\sigma \in [0, 1)^d$ (period `1/7`),
3. Independent complex multipliers $(1, \gamma_1, \gamma_2)$ alongside power triples $(1, \gamma, \gamma^2)$,
4. **Exact** connected-component branch-and-bound MIS on `d = 4` (verified exact: `exact_mis = True` on all top candidates), min-degree greedy + 1-to-2 swap polish on `d = 6`, and exact full-torus free-vertex augmentation in $\mathbb{Z}_7^d$.

### Polak–Schrijver `d = 5, M = 382` Calibration
- `gs = [1, 7, 49, 343, 109]`, exact `k_min = 108` (`M / k = 3.537037`).
- Floor projection `zero-shift`: `37` edges, `355` IS; `half-M shift`: `28` edges, `355` IS; uniform shift scan: `33` edges, **`361`** IS; coordinate-descent opt: `37` edges, `355` IS.

### Verified `d = 4` & `d = 6` Results (Every Code Pairwise-Verified in $C_7^{\boxtimes d}$)

| $d$ | Ring | Moduli | Screened | Best $(\alpha, M, \gamma)$ | Edges (0 → opt) | MIS (0 → opt) | Exact? | `+aug` IS | Benchmark |
| ---: | :--- | ---: | ---: | :--- | :---: | :---: | :---: | ---: | :--- |
| 4 | `Z[i]` | 12 | 788 | `11+2i`, `M=125`, `g=3` | `38 -> 38` | `96 -> 96` | yes | **`102`** | `alpha = 108` |
| 4 | `Z[omega]` | 42 | 2,802 | `-7+8w`, `M=121`, `g=11` | `40 -> 35` | `93 -> 97` | yes | `99` | `alpha = 108` |
| 4 | `Z[omega]_eucl` | 42 | 2,802 | `-11+1w`, `M=112`, `g=41` | `48 -> 37` | `87 -> 88` | yes | `96` | `alpha = 108` |
| 6 | `Z[i]` | 28 | 6,819 | `31+10i`, `M=1061`, `g=(1030,961)` (`pow`) | `155 -> 100` | `926 -> 973` | polish | **`993`** | `d6_M1120 = 1120` |
| 6 | `Z[omega]` | 28 | 5,513 | `17+16w`, `M=1073`, `g=(751,966)` (`indep`) | `288 -> 288` | `905 -> 905` | polish | `911` | `d6_M1120 = 1120` |
| 6 | `Z[omega]_eucl` | 28 | 5,546 | `-36+7w`, `M=1142`, `g=(3,9)` (`pow`) | `706 -> 706` | `762 -> 762` | polish | `787` | `d6_M1120 = 1120` |

- **Big gain over Move 130 (still below known seeds):** On `d = 6`, shifted `Z[i]/(31+10i)` (`M = 1061`, `sigma = [0, 0, 1/14, 1/14, 1/14, 1/14]`) drops conflict edges `155 -> 100`, lifting the IS from `926 -> 973 -> +aug 993` — a **`+190` jump** over Move 130's `803` and **`+560`** over 1D real projection `433` (and `+1` at `d = 4`: `102` vs `101`).
- **Clear verdict on 2D complex phason tori:** Gaussian `Z[i]` consistently outperforms Kleinian `Z[omega]` (both parallelogram and orthogonalized Euclidean coordinates) on both `d = 4` and `d = 6`, and shift optimization helps sharply on both (`93 -> 97` on `d=4 Z[omega]`, `926 -> 973` on `d=6 Z[i]`), yet all sampled moduli in `[108, 160]` (`d = 4`) and `[1050, 1380]` (`d = 6`) fall short of `108` and `1,120` respectively. Note that `M = 1061` sits near the bottom edge of the `[1050, 1380]` window, so testing slightly smaller/larger moduli is cheap if revisited, though pure 2D torus rounding still suffers `O(100)` boundary conflicts at `d = 6`.

---

## 4. What Changes Next

- **Upper bound (`S1`):** Plain Galois-GM (`N >= 1`) breaks the `n = 4` collapse of `CLQ_n` / `LL_n^{all}` / entangled 2-block cuts strictly (`121.14453886 < 121.15219321`), but its exact Hölder rate decays as `0.066534^n`. Any asymptotic breakthrough using Theorem 131.1's Kleinian integer bispectrum $\mathcal{B}_{\mathrm{QR}}(k) \in \mathbb{Z}[\omega]$ must exploit the **imaginary chiral part $b_k \ne 0$** (`94.8%–99.9%` of frequencies!) or push the effective norm floor above `6.090258` per coordinate via **multi-orbit / global coupling**.
- **Lower bound (`S4`):** Shifted 2D Gaussian phason tori reach `102` (`d = 4`) and `993` (`d = 6`), closing the gap significantly relative to 1D projections (`433`) while remaining below `108` and `1,120`.
- **Symmetry-quotient MILPs:** Our external symmetry-quotient check on `I_33, I_108, I_367, d6_M1120` shows `rot_sym = 0`, `negrot_sym = 0`, `nonzero_trans_stab = 0` on all four benchmark codes; combined with **Theorem 131.1**, imposing global inversion ($x \mapsto -x \pmod 7$) forces `b_k = 0` identically and destroys `94.8%–99.9%` of the Kleinian chiral structure.
