# Move 117 Track 1 (`S3` Upper) — Attacking `[6, 85, 0, 0, 0, 0, 0]` on $C_5^{\boxtimes 4} \boxtimes G_{27}$ via Product Schrijver+eq SDP, `3*IS_25` Excess Exclusion, & $\alpha_2(C_5 \boxtimes G_{27}) = 6$

> **Status Summary:** Track 1 attacked the sole surviving $n_1 = 6$ fiber profile **`[6, 85, 0, 0, 0, 0, 0]`** (and `[7, 83, 1, 0, 0, 0, 0]` / `n_1 = 6..10` survivors) left by Move 116 (`M116.T1.1`). We **did not yet unconditionally close `[6, 85]`**, but achieved three concrete advances that tightly corner it:
> 1. **`M117.T1.1` (`numerical`, dual-solver verified):** A new `174`-variable **$(D_5 \wr S_4) \times W(E_6)$ Schrijver+eq product SDP** on $\mathcal{I}_1 \sqcup \mathcal{I}_2$ (validated on 4 real integer witnesses, `CLARABEL` + `SCS` agreeing to `< 1.3e-5`) **slashes `max n_2(n_1=6)` by `3.0063x`**, from `85.1666` (`85 + 1/6`) down to **`85.0554` (`~85 + 1/18`)**, discovers a sharp **phase transition at $n_1 = 25 = \alpha(C_5^{\boxtimes 4})$** ($c_1^{\mathrm{eff}} = 7/9$ for $n_1 \ge 25$, rising strictly to `0.814859` at $n_1 = 6$ and `0.832724` $\approx 5/6$ at $n_1 = 1$), and splits $U_1$ into **`IS_6` (`max n_2 = 85.0010`)** vs **`K_6/I_6` (`max n_2 = 85.0554`)**.
> 2. **`M117.T1.2` (`computer-assisted (exact arithmetic)`):** Exact **`3*IS_25` remainder excess exclusion theorem** — **zero** `[6, 85]` sets (and **zero** sampled `M116` $n_1 = 6..10$ surviving `{1..4}`-profiles with $n_2 \ge 75$) containing **any 3 disjoint `25v` IS's** (linear or nonlinear) inside $U_2$ can satisfy the $C_5^{\boxtimes 4}$ Fourier–Lovász excess bound (`[6,85]` lower bound `13022/33075 = 0.393711` vs cap `524/11025 = 0.047528`, **`8.2837x` violation**).
> 3. **`M117.T1.3` (`computer-assisted (exact arithmetic)`):** Exact proof that pure `2`-set **$\alpha_2(C_5 \boxtimes G_{27}) = 6$** (`12v` vs $\vartheta = 3.5\sqrt{5} \approx 7.826$) via **unique $I_6$ completion** across all `6,480` compatible ordered `2`-set pairs eliminating the sole sum-`7` cyclic profile `(1, 1, 2, 1, 2)`, plus exact `216v` $\mathcal{I}_2^{\mathrm{comp}}$ spectrum and $I_6$ double-six profile.
> 4. **`M117.T1.4` (`computer-assisted (exact arithmetic)`):** Zero-matmul `216`-bit pure `2`-set and `[6, 85]`-template bitmask SA verifies all witnesses independent, stalling at **`75` (`150v`)** pure `2`-set, **`36` (`78v`)** on `K_6/I_6`, and **`37` (`80v`)** on `IS_6/mono`.

---

## 0. Prior-Art Lookup, Broken Assumptions, & Implication to $\Theta(C_7)$ (`AGENTS.md` Rule 2)

1. **Prior-art queries executed:**
   - `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --search "Fourier excess C5^4 G27 6,85"` (`0` bucket/seam hits).
   - `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py "6,85 524/11025 Opus Thm A C5^4 G27"` (`8` diagnostic hits, including `M115`, `M116`, Stage 41 `CS41-G27-Inertia`).
2. **Closed buckets & broken hidden assumption (1 sentence):**
   Move 116's `M116.T1.1` applied single-shot $W(E_6)$ Lovász/Schrijver weights (`c_1 = 7/9`, `max n_2(n_1=6) = 85 + 1/6`), which treats $C_5^{\boxtimes 4}$ solely as a scalar $\vartheta = 25$; lifting to the joint $(D_5 \wr S_4) \times W(E_6)$ Schrijver+eq SDP enforces `X >= 0` jointly with exact global pair sums $\sum X_{11} = n_1^2, \sum X_{12} = 2 n_1 n_2$, breaking the $c_1 = 7/9$ ceiling whenever $n_1 < 25$ and shrinking the `[6,85]` gap by `3.01x`.
3. **Implication to $\Theta(C_7)$ (with quantifiers):**
   By `Opus Theorem A`, closing $\alpha(C_5^{\boxtimes 4} \boxtimes G_{27}) \le 175$ certifies $(k=2, \ell=1)$ as consistent with $(\Phi(C_5)=\sqrt{5}, \Phi(G_{27})\le 7)$ on `S3`, whereas any $|I| \ge 176$ witness unconditionally refutes that pair. Here we narrow the surviving structure of `[6, 85]` from three independent directions (no `3*IS_25` core in $U_2$; `IS_6` nearly closed at `85.0010`; `K_6/I_6` squeezed to `85.0554` and forced into a single `K_{16}`-box / double-six $I_6$) without yet proving `[6, 85]` empty.

---

## 1. `M117.T1.1` — Joint $(D_5 \wr S_4) \times W(E_6)$ Schrijver+eq Product SDP (`numerical`)

On $\mathbb{Z}_5^4 \times (\mathcal{I}_1 \sqcup \mathcal{I}_2)$ (`|I_1| = 27`, `|I_2| = 216`), $W(E_6)$ (`51,840`) yields `d = 21` orbitals (`ns = 16` symmetric; irrep block sizes `[2, 1, 1, 1, 1, 3, 2]`), and $D_5 \wr S_4$ yields `K = 15` orbitals on $\mathbb{Z}_5^4$. After enforcing zero on non-diagonal `j = 0` entries and on incompatible pairs across `C_5^{\boxtimes 4}` edges, **`174` free variables** remain.

- **Exact normalization check on 4 real integer witnesses** (`X >= 0`, exact sums, all `15 × 7` PSD blocks):
  - `w150_2set` (`0, 75`): `min_eig = -6.91e-16`
  - `w150_1set_deg70` (`150, 0`): `min_eig = -2.53e-14`
  - `K6_pure_1set` (`6, 0`): `min_eig = +0.0`
  - `2kf_plus_6_1set` (`6, 50`): `min_eig = -3.87e-16`
- **Dual-solver cross-check at $n_1 = 6$:**
  - Lovász (`X` unsigned): `85.16661711` (`= 85 + 1/6`, recovering `M116` `c_1 = 7/9`).
  - Schrijver+eq (`X >= 0`, $\sum X_{11}=36$, $\frac{1}{2}\sum X_{12}=6 n_2$, Schur block on $(1, 6, n_2)$): **`CLARABEL = 85.05542247`**, **`SCS = 85.05543498`** (agreement `1.25e-5`; **`3.0063x` gap shrinkage** toward `85.0`).
  - Extra `RLT` and `K_{16}`-box moment cuts (exploratory check) left `85.0554` essentially unchanged (`85.055436` / `85.055417`); adding $\mathcal{I}_0$ (`s = 0`, `213` free vars) gave `85.054644`.
- **Structural case split at $n_1 = 6$:**
  - Free optimum forces `X_{11}` onto **`g = 2` (`(1,1)` compat) on `C_5^{\boxtimes 4}` edges** (`29.9931` vs `0.0, 0.0` on `g = 0, 1`, and `0.0069` total on non-edges) — i.e., $U_1$ is a **`K_6` clique** in a single `K_{16}`-box with colors forming a single **`I_6`**.
  - **`IS_6` (`X_{11}[edge] = 0`):** `max n_2 = 85.00095419` (within `1e-3` of `85.0000`, corresponding to $c_1^{\mathrm{eff}} \approx 5/6$).
  - **`K_6/I_6` (`X_{11}[non] = 0`):** `max n_2 = 85.05543136` ($\approx 85 + 1/18$, corresponding to $c_1^{\mathrm{eff}} \approx 22/27$).
- **Sharp phase transition at $n_1 = 25 = \alpha(C_5^{\boxtimes 4})$:**

| $n_1$ | `0` | `1` | `5` | `6` | `7` | `15` | `20` | `25` | `50` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `max n_2` | `87.5000` | `87.0836` | `85.4561` | **`85.0554`** | `84.6569` | `81.5418` | `79.6470` | `77.7778` | `68.0556` |
| `c_1^eff` | — | **`0.832724`** | `0.817564` | **`0.814859`** | `0.812310` | `0.794428` | `0.785304` | **`0.777778`** | **`0.777778`** |

*(Next upgrade path: extract and exact-integer-certify the `<= 3x3` dual blocks to promote `M117.T1.1` from `numerical` to `computer-assisted (exact arithmetic)`, and add `Lasserre-2` / `K_6`-conditional `I_6` double-six cuts to close the remaining `0.0554`.)*

---

## 2. `M117.T1.2` — Exact `3*IS_25` Remainder Excess Exclusion Theorem (`computer-assisted (exact arithmetic)`)

**Theorem.** Let $I$ be any independent set of $C_5^{\boxtimes 4} \boxtimes G_{27}$ with fiber weights $w_s = c_s / (2 t)$ from a valid $W(E_6)$ dual certificate, so $f(u) = w_{|S_u|}$ satisfies $\operatorname{excess}(f) := f^T A f - \frac{F^2}{25} \le F(1 - F/25)$ where $A = (I_5 + \phi^{-1} A_{C_5})^{\otimes 4}$ and $F = \sum_u f(u)$. If $U_2$ contains **any 3 disjoint `25`-vertex independent sets** $I_1, I_2, I_3$ of $C_5^{\boxtimes 4}$ (linear or nonlinear), write $f = w_2 (\mathbf{1}_{I_1} + \mathbf{1}_{I_2} + \mathbf{1}_{I_3}) + r$ with $r \ge 0$. Because $A \mathbf{1}_{I_k} = \mathbf{1}$ identically (verified on `kf4` to residual `4.44e-16`), the cross terms cancel:
$$\operatorname{excess}(f) = \operatorname{excess}(r) = r^T A r - \frac{(\mathbf{1}^T r)^2}{25} \;\ge\; \|r\|_2^2 - \frac{(\mathbf{1}^T r)^2}{25}.$$

- **Exact `[6, 85]` exclusion (Pareto corner `w_1 = 1/9, w_2 = 2/7`, $F = 524/21$):**
  $$\operatorname{excess}(f) \;\ge\; 6\left(\frac{1}{9}\right)^2 + 10\left(\frac{2}{7}\right)^2 - \frac{(6/9 + 20/7)^2}{25} = \frac{13022}{33075} \approx 0.393711 \;>\; \frac{524}{11025} \approx 0.047528 \quad (\mathbf{8.2837\times}).$$
- **All `14` sampled `M116.T1.1` surviving `{1..4}`-profiles for $n_1 \in \{6..10\}$** (checked consistently with `M116`'s exact `c_1, c_2, c_3, c_4, t_q`) are **unconditionally killed** if $U_2$ contains 3 disjoint `25v` IS's (e.g. `[6,85]` ratio `7.949x`, `[7,83,1]` ratio `8.444x`, `[8,84]` ratio `3.137x`, `[8,82,0,1]` ratio `13.899x`, `[10,83]` ratio `1.788x`).
- **Diagnostic note on general (non-`3*IS_25`) `(6, 85)` excess:** The `15`-orbital $D_5 \wr S_4$ SDP lower bound on `excess(f)` alone is `0.0` (a convex combination of `3*kf` and `4*kf` lies in $\ker(A) + \operatorname{span}(\mathbf{1})$), while `6`-start separable steepest descent on `C_5^{\boxtimes 4}` stalls at **`0.12198`** (`2.57x` above `0.047528`; exploratory `25`-start reached `0.0991` without box cuts and `0.2424` with `K_{16}`-box load `<= 6`). Thus closing general `(6, 85)` via excess still requires breaking the `3*IS_25`–`4*IS_25` interpolation.

---

## 3. `M117.T1.3` — Exact $\alpha_2(C_5 \boxtimes G_{27}) = 6$ & `I_2` / `I_6` Structure (`computer-assisted (exact arithmetic)`)

Consider pure `2`-set codes on $C_5 \boxtimes G_{27}$ (each vertex $x \in C_5$ holds a collection $S_x \subseteq \mathcal{I}_2(G_{27})$ of pairwise-compatible `2`-sets, compatible across edges of $C_5$):
1. Exhaustive verification over all `216` `2`-sets (`30`-compat-regular) confirms **every compatible ordered pair (`6,480` total) has a unique completing `2`-set $P$** forming an $I_6$ of $G_{27}$.
2. Because $\alpha(G_{27}) = 6$, every edge obeys $|S_x| + |S_{x+1}| \le 3$, so $2 \sum |S_x| \le 15 \implies \sum |S_x| \le 7$.
3. Exhaustive check over all $4^5 = 1024$ profiles shows the **unique** sum-`7` cyclic profile (up to $D_5$) is **`(1, 1, 2, 1, 2)`**. Writing $|S_2| = 2$, both singletons $S_1$ and $S_3$ must equal the unique completing `2`-set $\{P\}$ of $S_2$; then $S_0 \cup S_4 \cup \{P\}$ consists of $1 + 2 + 1 = 4$ pairwise-compatible `2`-sets — an $I_8$ in $G_{27}$, contradicting $\alpha(G_{27}) = 6$.
4. Attained by `(3, 0, 3, 0, 0)`, so **$\alpha_2(C_5 \boxtimes G_{27}) = 6$** (`12v` vs $\vartheta = 3.5\sqrt{5} \approx 7.826$).
5. **Exact `216v` $\mathcal{I}_2^{\mathrm{comp}}$ spectrum:** `[(-12, 20), (-3, 64), (0, 30), (3, 80), (6, 15), (12, 6), (30, 1)]` (Hoffman clique ratio `1 + 30/12 = 3.5`, explaining `M116`'s $\vartheta = 3.5$).
6. **Exact $I_6$ double-six compatibility profile:** `1`-sets outside $I_6$ are compatible with `{1: 6, 4: 15}` vertices of $I_6$; all `216` `2`-sets are compatible with `{0: 21, 1: 60, 3: 120, 4: 15}` vertices of $I_6$.

---

## 4. `M117.T1.4` — Zero-Matmul `216`-Bit Pure `2`-Set & `[6, 85]`-Template SA (`computer-assisted (exact arithmetic)`)

Using pure bitshift/XOR/popcount over `216`-bit Python `int` masks (zero matmul), every returned set was independently verified in raw `G_{27}` coordinates:
- Pure `2`-set (random start): **`39`** (`78v`).
- Pure `2`-set (seeded from `w150_2set` = `75`): **`75`** (`150v`, no escape toward `85`).
- `[6, 85]` template (`K_6` of $I_6$ fixed in `{0, 1}^4`): **`36`** (`78v`).
- `[6, 85]` template (`IS_6` of `kf4`, monochromatic): **`37`** (`80v`).

---

## 5. Verified Claim Table (`data/track1_opusa_685.json`)

| Claim ID | Rigor Label | Verified Statement |
|---|---|---|
| `M117.T1.1` | `numerical` | Joint $(D_5 \wr S_4) \times W(E_6)$ Schrijver+eq SDP (`174` free vars, 4-witness verified, `CLARABEL`+`SCS`) cuts `max n_2(n_1=6)` **`3.0063x`** (`85.1666 -> 85.0554`), exposes $n_1 = 25$ phase transition (`c_1^eff -> 0.8327` at $n_1=1$), splits `IS_6` (`85.0010`) vs `K_6/I_6` (`85.0554`). |
| `M117.T1.2` | `computer-assisted (exact arithmetic)` | Exact `3*IS_25` remainder excess theorem kills `[6,85]` (`13022/33075 > 524/11025`, `8.2837x`) and all `14` sampled `M116` $n_1 = 6..10$ `{1..4}`-profiles with $n_2 \ge 75$ whenever $U_2$ contains 3 disjoint `25v` IS's. |
| `M117.T1.3` | `computer-assisted (exact arithmetic)` | Exact proof that pure `2`-set $\alpha_2(C_5 \boxtimes G_{27}) = 6$ (`12v` vs `7.826`) via unique $I_6$ completion on all `6,480` compatible pairs, plus `216v` $\mathcal{I}_2^{\mathrm{comp}}$ spectrum & $I_6$ double-six profile. |
| `M117.T1.4` | `computer-assisted (exact arithmetic)` | Zero-matmul `216`-bit SA verifies independence and stays `<= 75` (`150v`) pure `2`-set, `<= 36` (`78v`) `K_6/I_6`, `<= 37` (`80v`) `IS_6/mono`. |

Verified single-threaded via [`checks/check_track1_opusa_685.py`](../checks/check_track1_opusa_685.py) (`<= 350` lines) $\to$ [`data/track1_opusa_685.json`](../data/track1_opusa_685.json) (`PASS`).
