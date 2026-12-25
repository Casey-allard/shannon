# Chair T3 Memo — Brutally Honest Equality-Side, Constructive & Prior-Art Audit (Post-Move 46)

_Convocation 11 · Chair T3 (Constructive Equality Theorist) · 2026-12-25 · Anchor: `origin/main` `43c46a775` (post-Move 46)_

> **Executive Verdict Summary:**
> 1. **Is Branch A chasing a FALSE theorem ($\Theta(C_7) = \vartheta(C_7)$)?** **Unresolved — and honest evidence cuts BOTH ways, leaning *cautiously* against naive equality.** Zero constructive evidence in Moves 41–46 closes even a fraction of the gap from $d = 5$ (`367^{1/5} = 3.25787`, log-gap `0.01819`) to $d = 700$ (`C23 = 3.25884`, log-gap `0.01789` — a **140×** dimension jump shrinking the log-gap by only `0.00030`!). Simultaneously, `M46-A`'s `entangled_gain` collapses to `~1e-13` at $\beta \ge 8$ on $C_7^6$ (locking onto $H_3 \times H_3$), `M44-B`'s `I_12143` is strictly *worse* than `I_367` despite wilder fiber multiplicity (`max_S2 = 6`), and `M42-B` killed both `Track M` multi-fiber coupling and `Karp M_1` ($w \le 2$). Yet **no** non-circular all-$n$ proof refutes $\Theta(C_7) = \vartheta(C_7)$ either, and `M46-A`'s dominance of $u_{I_n}$ at $\beta \le 1$ is tautological rather than a proof of equality.
> 2. **Forensic Catch (CRITICAL — Live Verified):** Across Moves 41B, 42C, 43A, 44A, 44B, 45A — **and in `LEAN4_SPECS.md` §4** — the scripts silently substituted **linear subgroups** isomorphic to $I_5^2$ (`|periods| = 25`) and $I_5^3$ (`|periods| = 125`) under the labels `C5_4_KF_chiral` and `C5_6_I3f`! Moreover, `M46-A` dropped both `KF_chiral` and `I_3(f)` completely. Analytic `max_S = 1` and `T2-Ribet-1 = 0` survive on the true codes, but Moves 41–45 did **not** actually stress-test Branch A against non-periodic nonlinear `T3-STRESS` models.
> 3. **New Exact Observation on `Q_H^+`:** For $H_0 = \langle(1,5,3)\rangle \le \mathbb{Z}_7^3$, **`H_0^\perp == H_3 = \{(a,b,2a+3b)\}`** exact! Thus $\overline{Q_{H_0}^+} = (\overline{C}_7^{\boxtimes 3})[H_3]$ (`32`-reg, `16` non-edges), with exactly `27` active Fourier modes and **`|B_0(Q_H^+)| = 22`**.
> 4. **Two Genuinely New Mechanisms for Moves 47–49:** **(M-T3-1)** `Q_H^+` $u_1$-face Legendre dual $\psi_k^{Q_H^+}(\beta)$ (`k=1,2,3`: `49v -> 2,401v -> 117,649v`, reaching **effective $C_7^9$ at the same `117,649v` cost as $C_7^6$**, $0$ prior hits); **(M-T3-2)** `(Q_H^+)^2` $\vartheta_3^{S_3}$ / `core_NPA2` deficit retention vs $Q_H^2$ (`0.601–0.664`) & $C_7^3$ (`0.414`) plus exact $\alpha((Q_H^+)^2) \in [17, 21]$ closure ($0$ prior hits on `(Q_H^+)^2` NPA-2). Plus a mandatory forensic fix restoring true non-periodic `KF_chiral` & `I_3(f)` with automated `assert |periods| == 1`.

---

## 0. Mandatory Prior-Art Query Receipts & Closed-Bucket Escape Audit

Queries executed via `scripts/atlas_query.py` and `scripts/archive_search.py` before proposing any mechanism:

| Query | Hits | Key Finding / Closed Bucket Touched |
| :--- | :---: | :--- |
| `atlas_query.py --open-seams` | `S1–S6` | `S1` active, `S2` deprioritized post-M32, `S3` open (no global candidate), `S4` $Q_H$ one-way + `d=700`, `S5` coupled $\vartheta_3^{S_3}$, `S6` Track M/W. |
| `atlas_query.py --search "Q_H"` / `"quotient"` | **B48**, `S4` | B48 killed `H3 -> F_2(Q_H)` (`>= 5.234 > 5.216755`). Equality $\Theta(Q_H)=\vartheta(Q_H)$ remains open. |
| `atlas_query.py --search "Legendre"` / `"keyed"` | `0` | Zero closed buckets on Legendre free-energy dual or keyed-flat controls. |
| `atlas_query.py --search "entangled"` | **B28** | B28 covers catalytic Haemers / UPB / tropical rank; unrelated to `psi_n` Fekete entanglement. |
| `atlas_query.py --search "equality"` | **B15, B23, B25, B26, B48** | Finite degree-2 / 2-point LP / rank / `H3` closed; all-$n$ `u_1`-face and `Q_H` equality open. |
| `archive_search.py "P_1 P_2 Q_H Fourier B_0"` | `0` on `Q_H` `P_k` | **Zero** prior hits on `u_1`-face polytopes $\mathcal{P}_k(Q_H^+)$ or $\psi_k^{Q_H^+}(\beta)$. |
| `archive_search.py "Q_H_plus theta_3 NPA-2"` | `0` on `(Q_H^+)^2` | **Zero** prior hits on `core_NPA2` / $\vartheta_3^{S_3}((Q_H^+)^2)$ (Move 9 tested only $Q_H^2$; M41-A tested only single-copy $Q_H^+$). |
| `archive_search.py "5,2 quotient 343 C_7^5"` | `0` on `(5,2)` | `(5,2)` linear codes exist (`3,172` in tested slice, e.g. `((2,2,0),(0,0,2))` reducible); `0` 3-color-pure MDS `[5,2,4]_7` found in 50k random draws (`G27` $R^*=0.435425$ context). |
| `archive_search.py "T3-STRESS I_3"` | `8` (Conv10, M43) | Exposed the **linear-subgroup substitution bug** across Moves 41–45 and `LEAN4_SPECS.md` §4! |

---

## 1. Is Branch A Chasing a False Theorem ($\Theta(C_7) = \vartheta(C_7)$)?

### 1.1 Honest Accounting of All Constructive Evidence (`d = 1` through `d = 700`)

| Dimension / Object | Best Certified Rate | Ratio to $\vartheta_7 = 3.317667$ | Per-$C_7$-Coord Log-Gap $\ln(\vartheta_7 / r)$ | Structural Read |
| :--- | :---: | :---: | :---: | :--- |
| `C_7^1` (`alpha=3`) | `3.000000` | `0.90425` | `0.10065` | Baseline |
| `C_7^2` (`alpha=10`) | `3.162278` | `0.95316` | `0.04797` | Sharp jump (`-0.0527`) |
| `C_7^3` (`alpha=33`) | `3.207534` | `0.96680` | `0.03376` | `-0.0142` |
| `C_7^4` (`alpha>=108`) | `3.223710` | `0.97168` | `0.02873` | `-0.0050` |
| **`C_7^5` (`I_367`)** | **`3.257866`** | **`0.98197`** | **`0.01819`** | **`-0.0105` (high-water mark of small $d$)** |
| `C_7^6` (`I_1120`) | `3.222575` | `0.97134` | `0.02908` | Worse than `I_367` |
| `C_7^8` (`I_12143`, `12,144` rows*) | `3.239968` | `0.97658` | `0.02370` | Worse than `I_367` |
| **`C_7^{700}` (`C23`)** | **`3.258841`** | **`0.98227`** | **`0.01789`** | **140× dimension jump gained only `0.00030`!** |
| `C_7^{700}` (ext, un-re-audited) | `3.258841` | `0.98227` | `0.01789` | `+9.95e-8` over `C23` |
| `Q_H^1` (eff. `d=3`, `alpha=4`) | `4.000000` (`(28)^{1/3}=3.0366`) | `0.76676` (`Q_H`) | `0.08853` | Worse than `C_7^2` |
| `Q_H^2` (eff. `d=6`, `alpha=21` exact) | `4.582576` (`1029^{1/6}=3.1774`) | `0.87843` (`Q_H`) | `0.04321` | `2.38×` worse than `I_367` |
| `C_7^2 ⊠ Q_H` (eff. `d=5`, `>=48`) | `336^{1/5}=3.200869` | `0.96479` | `0.03584` | Far below `I_367 = 367` |
| `C_7^3 ⊠ Q_H` (eff. `d=6`, `>=145`) | `1015^{1/6}=3.170134` | `0.95553` | `0.04549` | Far below `I_1120 = 1,120` |
| `Q_H^3` (eff. `d=9`, `>=84`) | `4.379519` (`(84·343)^{1/9}=3.1297`) | `0.83951` (`Q_H`) | `0.05832` | Just `4 × 21` (trivial product) |

*\*Recorded faithfully from `M42-C` / `M44-B`: `d8_M12143.txt` contains `12,144` rows (`3.240001`).*

**Constructive Diagnosis (No Wishful Thinking):**
1. **Why is `d = 700` `C23` still `0.05883` (`1.79%` log-gap) below $\vartheta_7$?**
   - If $\Theta(C_7) = \vartheta(C_7)$ holds, the known lower-bound sequence would have to suffer an **unprecedentedly slow convergence** — stalling at `0.01819 -> 0.01789` across 695 dimensions (`d = 5 -> 700`). That happens mathematically if *either* (a) $\Theta(C_7) < \vartheta(C_7)$ genuinely sits near `3.26–3.30`, *or* (b) the true optimal packings are **non-`I_367`-seeded high-$d$ structures** invisible to `C23`-style row-dependent expansion of `I_367`. (Note: `C_7^5 = 367` jumped sharply by `-0.0105` over `C_7^4 = 108` because `I_367` was the first truly tight non-product blowup of `C_7^5` — **zero** analogous jump has ever been found at `d = 6..700`!)
   - **Equally blunt:** `I_12143` (`d = 8`) is **NOT** a constructive breakthrough toward $\vartheta_7$; its rate (`3.2400`) is **below** `I_367` (`3.2579`). Its `M44-B` fiber anatomy (`75.3% S=1, 24.7% S=2, max_S2 = 6, 0 edges, 0 k=2 viol`) shows wilder non-product packing geometry, **not** improved density — whereas the *better* code `I_367` is `97.6% S=1` (`2.4% S=2`) and `I_3686` is `97.8% S=1` (`2.2% S=2`)! Meanwhile `I_1109` (`max_S = 3, r_3 = 1.0`) is strictly suboptimal to `I_1120` (`max_S = 2`).
2. **Dissecting `M46-A`'s `entangled_gain` (`0.12895, 0.15181, 0.01653, 0.04164, 0.00285`):**
   - **Do NOT misread `M46-A` as positive constructive evidence for $\Theta(C_7) = \vartheta(C_7)$!**
   - At `beta >= 8.0`, **`C_7^4 -> p_1 × H_3`**, **`C_7^5 -> p_2 × H_3`**, and **`C_7^6 -> H_3 × H_3`** (`psi = 0.09801155`, **`entangled_gain = 9.5e-14..3.2e-13`** — literally zero entanglement!).
   - At `n = 6`, the reported `max_entangled_gain = 0.00285` occurs at **`beta = 1.0`**, where the minimizer is simply `u_{I_1120}` (`code_eta = 0.02908`) beating `u_{I_3} × u_{I_367}` — that is a finite comparison of `I_1120` against a product, **not** an entangled non-IS law!
   - And `u_{I_n}` winning at `beta <= 1.0` (`n = 1, 3, 4, 5, 6`) is **mathematically tautological**: since $\psi_n(\beta) = \min_p[\delta(p) + \beta\eta(p)]$, as $\beta \to 0$ exact $\delta(p) = 0$ (`B_0 = 0`) dominates, and any largest known IS $I_n$ achieves $\delta = 0, \eta = \ln\vartheta_7 - \frac{1}{n}\ln|I_n|$.
   - **Important dual caveat (`H_3` ceiling):** At fixed $\beta \ge 5$, `H_3^{\otimes k}` already caps $\psi_{3k}(\beta) \le 0.09801155$ (so $\gamma_{3k}(\beta) = \psi_{3k}(\beta)/\beta \le 0.09801155/\beta$, constant in $k$). This does **not** refute Branch A (`0.09801155 > 0` for every finite $\beta$!), because any sequence achieving $\Theta(C_7) = \vartheta(C_7)$ must drive $\psi_n(\beta) \to 0$ for **every** finite $\beta > 0$ — **yet** `M46-A` provides zero proof that $\liminf_n \psi_n(\beta) > 0$ at $\beta = 2, 3, 5$.
3. **Dissecting `M42-B` (`Track M` kill & `Karp M_1 = 2.0`):**
   - `Track M` multi-fiber coupling collapsed completely onto the `M40A-1` product floor $I_{367} \cdot \vartheta_7^{d-5}$ (`ratio = 1.000000` at $\beta = 1$, flat `1.000053` penalty residual at $\beta = 100$). That kills the non-product multi-fiber coupling conjecture (`Conj T2-M3`) as an upper-bound separator — it is **neutral** on equality (it simply says `I_367` stays the best seed in `Track M` at $d \le 8$).
   - `Karp M_1 = 2.0` (`Q_H` `588` states, `Q_H^+` `441` states, `bf_viol = 0.0`) seals the weight-$\le 2$ fiber-switching cycle mean at `2.0`, showing no cheap weight-2 `Q_H`/`Q_H^+` cycle pushes $\Theta(Q_H) \to \vartheta(Q_H)$.

**Verdict on Branch A (`Theta(C_7) = vt(C_7)`):** Branch A is **NOT** proved false, **NOR** is there a shred of evidence that it is *easier* to prove true than $\Theta(C_7) < \vartheta(C_7)$. The honest prior favors $\Theta(C_7) < \vartheta(C_7)$ slightly (given the 695-dimension plateau at `0.01789` and the complete absence of non-product `M46-A` entanglement above $\beta = 5$), **but** the repo has **zero** non-circular all-$n$ proof of $\Theta < \vartheta$, so keeping equality-side falsifiers alive is mathematically essential.

---

### 1.2 Forensic Audit Catch: `C_5^6 I_3(f)` (`T3-STRESS`) & `C_5^4 KF_chiral` Were Replaced by Linear Subgroups in Moves 41–45 (and Dropped in Move 46)!

Live exact verification executed during this audit exposes a **systemic benchmark bug** across Moves 41–45 (and copied into `LEAN4_SPECS.md` §4):

| Label Used in Scripts | Formula Actually Executed | True Translation `|periods|` | Actual Mathematical Object |
| :--- | :--- | :---: | :--- |
| `C5_4_KF_chiral` (`m41b`, `m42c`, `m43a`, `m44a`, `m44b`, `m45a`) | `(a, 2a, b+(a^2+a^3), 2*(b+(a^2+a^3))) mod 5` | **`25` (full group!)** | **Literally linear `I_5^2`!** (Not chiral, not nonlinear!) |
| `C5_6_I3f` (`m41b`, `m42c`, `m43a`, `m44b`, **`LEAN4_SPECS.md` §4**) | `(a, 2a, b+a^2, 2*(b+a^2), c+ab+b^2, 2*(c+ab+b^2)) mod 5` | **`125` (full group!)** | **Literally linear `I_5^3`!** (Shifting `b, c` equally in `u_j` and `v_j` is just a relabeling of `I_5^3`!) |
| `M46-A` (`m46a_legendre_fekete_d6_wick.py`) | `I_5`, `I_5^2` only | `5`, `25` | **Dropped `KF_chiral` and `I_3(f)` completely!** |
| **True Conv 10 `KF_chiral`** (live-verified `0` edges) | `(u, 2u, v+u^2, (2 if u in (0,1) else 3)*v) mod 5` | **`1` (`{0}` only!)** | True aperiodic chiral keyed-flat (`25v`) |
| **True Conv 10 `I_3(f)`** (live-verified `0` edges) | `(u1, 2u1, u2, 2u2+u1^2, u3, 2u3+u1*u2+u2^2) mod 5` | **`5`** (or **`1`** chiral*) | True nonlinear non-product triangular keyed-flat (`125v`) |

*\*Chiral `I_3^{ch}(f)` (live-verified `0` edges, `125v`, `|periods| = 1`): `(u1, 2u1, u2, (2 if u1 in (0,1) else 3)*u2 + u1^2, u3, (2 if (u1+u2)%2==0 else 3)*u3 + u1*u2) mod 5`.*

**Impact Assessment (Zero Exaggeration):**
- **What STILL holds analytically:** `M44-B`'s `max_S = 1` (since fixing any 5 coordinates uniquely determines `(u1, u2, u3)` on true `I_3(f)` too), `M43-A`'s `T2-Ribet-1 = 0`, and `M45-A`/`M46-A`'s `psi = 0` (since true `I_3(f)` satisfies `B_0 = 0` and `E(p) = 5^{-n}`).
- **What was NOT actually tested in Moves 41–46:** Any claim that `M41-B`, `M42-C`, `M44-A`, or `M45-A` stressed Branch A against **aperiodic nonlinear non-product** equality witnesses (`KF_chiral`, `I_3(f)`, `I_3^{ch}(f)`). Fix this in Move 47 with a mandatory `assert len(periods) == 1` guard in the shared calibration loader and update `LEAN4_SPECS.md` §4 (note: `ShannonC7/` untouched).

---

## 2. Audit of `Q_H` and `Q_H^+` (`S4`, `M41-A`, `M42-B`, `Move 9`)

### 2.1 Exact Relationship & One-Way Trap

Recall the **exact lexicographic blowup co-homomorphism** (Conv 10 A1 fix — literal `Kbar_7 ⊠ Q_H <= C_7^3` is FALSE):
$$Q_H^+[\overline{K}_7] \;\le\; Q_H[\overline{K}_7] \;\le\; C_7^{\boxtimes 3} \implies \Theta(Q_H^+) \;\le\; \Theta(Q_H) \;\le\; \frac{\Theta(C_7)^3}{7} \;\le\; \frac{\vartheta(C_7)^3}{7} = \vartheta(Q_H) = \vartheta(Q_H^+) = 5.2167547527.$$

- **One-way implication:** Proving $\Theta(Q_H^+) = \vartheta$ proves $\Theta(Q_H) = \vartheta$, which proves $\Theta(C_7) = \vartheta$. **The converse is false** — even proving $\Theta(Q_H^+) < \vartheta$ (or $\Theta(Q_H) < \vartheta$) does **NOT** prove $\Theta(C_7) < \vartheta(C_7)$!
- **Wait: Does $\alpha((Q_H^+)^2) = 21$ vs $\le 20$ kill `Q_H^+` as an equality vehicle?** **No.** Since $\sqrt{21} = 4.5826 = 0.8784\,\vartheta(Q_H)$ and $\sqrt{17} = 4.1231 = 0.7904\,\vartheta(Q_H)$ are *both* far below `C23^3/7 = 4.9441` and `vt(Q_H) = 5.2168`, deciding $\alpha((Q_H^+)^2) \in [17, 21]$ alone cannot kill `Q_H^+` asymptotically (compare `C_7`: $\sqrt{10}/\vartheta_7 = 0.9532$ at $d = 2$).
- **Exact side-by-side comparison:**

| Invariant | `Q_H` (`C_7^3 / <(1,2,3)>`) | `Q_H^+` (`Cbar_7^3[H^perp]` comp.) |
| :--- | :---: | :---: |
| Degree / Non-edges (`49v`) | `26` / `22` | **`32` / `16`** (`6` added edges, tighter!) |
| $\alpha$ (exact) / $\vartheta = \vartheta'$ | `4` / `5.216755` | `4` / `5.216755` |
| $\alpha(\cdot^2)$ (`2,401v`) | **`21` exact** (Phase 9) | **`[17, 21]` open** (`662M` BnB nodes, M41-A) |
| Per-$C_7$-coord log-gap ($d=1$ / $d=2$) | `0.08853` / `0.04321` | `0.08853` / `[0.04321, 0.06081]` |
| `Z_7^4` scalar $\vartheta = \vartheta'$ | `27.214530` | `27.214530` |
| `B49` single-copy $\alpha_{qc}$ (`chordal=False`) | **`4.000`** (M41-A) | **`4.000`** (M41-A) |
| `core_NPA2` / $\vartheta_3^{S_3}$ on square | **`[22.8, 24.0]` / `< 24.0`** (`r_{1\to 2} \in [0.51, 0.82]`, Move 9) | **UNTESTED!** |
| `Karp M_1` ($w \le 2$) | `2.000000` (`588` states, M42-B) | `2.000000` (`441` states, M42-B) |
| `u_1`-face $\mathcal{P}_k$ / $\psi_k(\beta)$ | **UNTESTED!** (`|B_0| = 22`) | **UNTESTED!** (`|B_0| = 22`) |

### 2.2 New Exact Duality Observed Live (`H_0^\perp == H_3`!)

Checking all 8 $\mathrm{GL}(2,7)$ independent lines $H = \langle(1,b,c)\rangle$ ($bc \equiv \pm 1 \pmod 7$) against the unique $C_7^3$ `u_1`-face hyperplane $H_3 = \{(a,b,2a+3b)\}$ revealed:
- **Exactly one** of the 8 lines lies inside $H_3$: **$H_0 = \langle(1,5,3)\rangle \subseteq H_3$**.
- Moreover, since $(3,1,2) \cdot (1,5,3) = 14 \equiv 0 \pmod 7$ and $3a + b + 2(2a+3b) \equiv 0 \pmod 7$, we get the **exact equality**:
  $$\mathbf{H_0^\perp \;=\; H_3}, \qquad \overline{Q_{H_0}^+} \;=\; (\overline{C}_7^{\boxtimes 3})[H_3] \quad (32\text{-reg, } 16\text{ non-edges, } 27\text{ active Fourier modes, } |B_0(Q_{H_0}^+)| = 22).$$
- *(Compare the `C_5` analogue $Q_{H_5}$: `25v`, `deg=20`, `4` non-edges, `19` active Fourier modes, `|B_0(Q_{H_5})| = 6`, `alpha = 2`, $\vartheta = \sqrt{5}$.)*

**Bottom line on `Q_H` vs `Q_H^+`:** Neither graph is a *direct* substitute for $C_7$ as an equality witness (their per-$C_7$-coord gaps are `2.4×–4.9×` worse than `I_367`). Their **real, irreplaceable value** is as **50×-compressed exact laboratories** (`49v` = eff. $C_7^3$, `2,401v` = eff. $C_7^6$, `117,649v` = eff. $C_7^9$) for testing (a) whether `u_1`-face free energy $\psi_k(\beta)$ breaks below $H_3^{\otimes k}$ and (b) whether $\vartheta_3^{S_3}$ deficit retention $r_{1\to 2}$ climbs toward `1.0` when adding the 6 edges of $Q_H^+$!

---

## 3. Two Genuinely New, Non-Duplicate, Falsifiable Mechanisms (Moves 47–49)

Both proposals were screened via `atlas_query.py` and `archive_search.py` (§0), obey the **strict zero-matmul compute law** (AST `0` violations; `[EXT-CONIC]` calls labeled with `chordal_decomposition_enable=False`), and include **no** shallow finite-power lower-bound trophy hunting.

### Mechanism `M-T3-1`: `Q_H^+` `u_1`-Face Legendre Dual $\psi_k^{Q_H^+}(\beta)$ (Effective $C_7^3, C_7^6, C_7^9$ Compression!)
- **Closed bucket & broken assumption:** Breaks **Bucket 48** (`H3` PSD/rank bound on $Q_H$), **Move 41A** (tested $Q_H^+$ only via $\alpha, \vartheta, B49$), and **Moves 44–46** (stopped at `C_7^6`, `117,649v`, where `H_3 × H_3` locked $\beta \ge 8$). Uses the exact `H_0^\perp = H_3` duality and `22`-mode $B_0(Q_H^+)$ zero-constraint (`|B_0(Q_{H_5})|=6`) to compress $P_{3k}(C_7) \to P_k(Q_H^+)$ by **`7^k` (`343×` at `k=3`!)**.
- **Exact bridge to all $n$:** $\psi_k^{Q_H^+}(\beta) = \min_{p \in \Delta(\mathbb{Z}_7^{2k})}[\delta_{Q_H^+}(p) + \beta\eta_{Q_H^+}(p)]$ is **Fekete-subadditive in $k$** and pushes directly to **effective $C_7^9$ (`117,649v`)** at the same cost as `M46-A`'s $C_7^6$. A proved $\liminf_k \psi_k^{Q_H^+}(\beta) > 0$ kills $\Theta(Q_H^+) = \vartheta$ (and tests whether $H^k$-invariant `u_1`-face laws escape `M46-A`'s `H_3 × H_3` lock — note `H_3/H_0 = {(u,3u)}` has `4/6` non-edges in $Q_{H_0}$!).
- **5-Graph Calibration:**
  1. `C_5` & `Q_{H_5}` (`25v`, `|B_0|=6`): $\psi_k \equiv 0$ exact (no contradiction).
  2. True `C_5^4 KF_chiral` (`|periods|=1`): $\psi \equiv 0$ exact.
  3. True `C_5^6 I_3(f)` & `I_3^{ch}(f)` (`|periods|=1`): $\psi \equiv 0$ exact.
  4. `W32.3` ($\Delta_{C_5}$): preserved (exact $X_0(C_7)$ factorization `X'(Q_H)(a,b) = 7 X_0(a)X_0(2b)X_0(2a+b)`).
  5. `G_27` (`SRG(27,10,1,5)`, $\vartheta=9$, $\alpha=6$, `minrk=7`, $\Theta \le 7$): $X_0(G_{27}) \ge 0$, $\psi \ge 0$ consistent.
- **Zero-matmul test & pass/kill criterion (Move 47–48):** 2D `Rader-7` butterflies (`uint8 Z/256Z`, `0` matmul) on `k = 1` (`49v`), `k = 2` (`2,401v`), `k = 3` (`117,649v` on `wick`).
  - **KILL** if `psi_k^{Q_H^+}(\beta)` locks identically onto `H_3/H_0` products (same `0.09801155` per-$C_7$-coord floor as `M46-A`) with `entangled_gain = 0` at `k = 2, 3`.
  - **PROMOTE** if `k = 2` or `k = 3` discovers a genuinely lower $H^k$-invariant `u_1`-face basin (immediately lifting back to a new Branch A extremal law in $C_7^6 / C_7^9$!) **or** yields a clean dual-multiplier ansatz distinguishing $Q_H^+$ from $Q_{H_5}$.

### Mechanism `M-T3-2`: `(Q_H^+)^2` `core_NPA2` / $\vartheta_3^{S_3}$ Deficit-Retention Test (`S2 × S4 × S5`) + Exact $\alpha((Q_H^+)^2)$ Triage
- **Closed bucket & broken assumption:** Breaks **Bucket 44** (`F_del` failure on 2/11 circulants), **Bucket 49** (`C_7` `r_{2->3} = 0.4142` collapse), and **Move 41A** (unfinished `17 <= alpha((Q_H^+)^2) <= 21`, single-copy `B49` only). Because $Q_H^+$ has **only `16` non-edges** (`52.9%` of $Q_H$'s `22` non-edges' pairs), `(Q_H^+)^2` tests whether tightening $Q_H \to Q_H^+$ pushes `r_{1->2}` **strictly above** Move 9's `Q_H^2` (`0.601–0.664`) toward `1.0` — revealing a graph-theoretic parameter driving $\vartheta_3^{S_3}$ non-collapse (`S5`)!
- **5-Graph Calibration:** `C_5^2` & `Q_{H_5}^2`: $\vartheta_3^{S_3} = 5.0$ exact; true `KF_chiral` & `I_3(f)`: $\alpha \le \vartheta_3^{S_3}$; `W32.3`: $\alpha_{qc}(\overline{C}_7^2) = 2.0591415^2 = 4.2400638$ (`M43-B`); `G_27`: $6 \le \vartheta_3^{S_3} \le 7 < 9$.
- **Zero-matmul test & pass/kill criterion (Move 48–49):** `[EXT-CONIC]` `SCS`/`CLARABEL` with **`chordal_decomposition_enable=False`** on `(Q_H^+)^2` (`16` non-edges, symmetry-reduced) + exact zero-matmul `uint64`-bitset BnB/MILP closing $\alpha((Q_H^+)^2) \in [17, 21]$ (using exact row-fiber pattern reduction from Phase 9, NOT naive `662M`-node unstructured BnB!).
  - **KILL `Q_H^+` as equality target / monotonicity lead** if `alpha((Q_H^+)^2) <= 20` AND `r_{1->2}(Q_H^+) <= r_{1->2}(Q_H) = 0.664`.
  - **PROMOTE** if `r_{1->2}(Q_H^+) > 0.80` (strong super-`Q_H` retention, opening a clean `S5` conjecture relating non-edge density/clique-structure to $\vartheta_3^{S_3}$ asymptotics — paired against $C_5$ / `Q_{H_5}^2`!) or if `alpha((Q_H^+)^2) = 21` exact (proving all 6 added edges are free on the optimal square!).

### Concrete Moves 47–49 Execution Plan
- **Move 47 (`wick` + local, `< 10 min`):** (a) Patch shared calibration suite + `LEAN4_SPECS.md` §4 with true `KF_chiral`, `I_3(f)`, and `I_3^{ch}(f)` + `assert |periods| == 1` guard; (b) run `M-T3-1` for `Q_H, Q_H^+, Q_{H_5}` at `k = 1, 2` (`49v, 2,401v`) with `Rader-7/5` exact zero-matmul code.
- **Move 48 (`wick`, `~20–30 min`):** (a) Run `M-T3-1` at `k = 3` (`117,649v`, eff. $C_7^9$) **iff** `k = 2` shows non-trivial gain or distinct `Q_H^+` vs `Q_H` behavior; (b) run `M-T3-2` symmetry-reduced `core_NPA2` / $\vartheta_3^{S_3}((Q_H^+)^2)$ (`[EXT-CONIC]`, `chordal_decomposition_enable=False`) vs Move 9's `Q_H^2` (`23.5 / < 24.0`).
- **Move 49 (`wick`):** Phase-9-style row-fiber MILP closing $\alpha((Q_H^+)^2) \in [17, 21]$ exact + cross-graph synthesis of `r_{1->2}` across `C_7` (`0.414`), `Q_H` (`0.601–0.664`), `Q_H^+`, and `Q_{H_5}^2` (`0.0` gap) into either an `S5` asymptotic theorem attempt or a clean retirement of `Q_H^+`.

---

## 4. Direct Answers to All 3 Brutal Trajectory Audit Questions (`00_BLACKBOARD_BRIEF.md`)

1. **The Finite-`k` / Wrong-Direction Trap Audit (`H_9^4`, `H_9^5`, `H_12^3`):**
   - **Yes — pushing `H_9^4`, `H_9^5`, or `H_12^3` is a seductive finite-`k` polish trap for $\Theta(C_7)$!**
   - The co-homomorphism direction $H_9 \le H_{12} \le C_7$ yields only $\Theta(H_9) \le \Theta(H_{12}) \le \Theta(C_7)$. Even a **complete proof** that $\Theta_{\mathrm{Sch}}(H_9) < \vartheta(H_9)$ gives **zero** upper bound on $\Theta(C_7)$. Worse, both `H_9` (`min H_0[diag \cup E] = +0.065580 > 0`, M43-B) and `H_12` (`+0.011479 > 0`, M46-B) now obey the exact analytic ceiling $M_k(1/k) \ge J$, confirming that `k * gap -> +c > 0` gives only $\mathrm{rt}_k = \vartheta \cdot e^{-c/k} \to \vartheta$! Moves 44C, 45C (`119.984915`), and 46C (`raw = 119.959563`) polished a `0.00002` corner of `H_9^4` (`4*gap: 0.01546 -> 0.01557` certified) with **zero bridge** to a global non-PSD / non-PM / non-rank Vrana point (`S3`) escaping `B16+B38+B39`. **Halt further `H_9^k` / `H_12^k` finite-`k` polishing unless and until someone defines a *global* functional $\Phi$ on all graphs and tests it on `C_7, Cbar_7, Q_H^+, G_27`.**

2. **Branch A Circularity & Non-Circular All-`n` Path Audit:**
   - **Honest status of Branch A:** `Phi_R2(eta)` and `Phi_flat(eta > 0)` are **dead** (M44-A); standalone `S_1/S_2` clique-sum MILPs are **dead** past `d = 3` (M45-B); `u_{I_n}` winning $\psi_n(\beta)$ at $\beta \le 1$ is **tautological** (M45-A/M46-A); `M46-A`'s `C_7^6` collapses onto `H_3 × H_3` (`entangled_gain ~ 1e-13`) at $\beta \ge 8$; and Moves 41–45 **accidentally substituted linear `I_5^2` / `I_5^3`** for true `KF_chiral` / `I_3(f)`!
   - **What genuinely survives:** Full-$n$ `p_hat|_{B_0 \setminus \{0\}} = 0`, full-$n$ `||p_n||_2^2 <= 7^{-2n/3}` (survives `P_5 / P_5^stat` in M41-B and is asymptotically immune to true `I_m(f)`), `H_3` exact supporting hyperplane (`t* = 1.0`, M43-A), `T2-Ribet-1 A3` (`res/bnd <= 0.146`), and true Shannon $\Phi_{\mathrm{Sh}}(\eta)$ / Legendre $\psi_n(\beta)$ at fixed $\beta \in [2, 5]$.
   - **Is there a non-circular all-$n$ mechanism yet?** **No.** Every positive result above (`n <= 6`) is finite-$n$ without an inductive step or hypercontractive/entropy-production inequality pushing $\psi_n(\beta) \ge c(\beta) > 0$ as $n \to \infty$. **Does $\Theta(C_7) = \vartheta(C_7)$ (`S4`, `Q_H / Q_H^+`) deserve equal priority?** **Not for blind lower-bound chasing** (which stalled for 695 dimensions at `0.01789`), **but YES as a 50×-compressed laboratory (`M-T3-1`, `M-T3-2`)** — the highest-leverage constructive checks available right now!

3. **Highest-Leverage Genuinely New Mechanisms & Moves 47–49:**
   - Replace `H_9^4 / H_12^3` finite-$k$ polish with **(a)** restoring true non-periodic `KF_chiral` & `I_3(f)` (`assert |periods| == 1`), **(b) `M-T3-1`** ($\psi_k^{Q_H^+}(\beta)$ compressing eff. $C_7^3, C_7^6, C_7^9$ via `H_0^\perp = H_3` and `|B_0|=22`), and **(c) `M-T3-2`** (`(Q_H^+)^2` `core_NPA2` / $\vartheta_3^{S_3}$ deficit retention vs `Q_H^2`'s `0.601–0.664` + Phase-9-style fiber MILP closing $\alpha((Q_H^+)^2) \in [17, 21]$).
   - **Note on the broader repo:** The single real prize remains a **global, non-circular all-$n$ bridge** — either a global non-PSD/non-PM/non-rank Vrana point (`S3`, escaping `B16+B38+B39`) or a full-$n$ non-stationary inequality on $\mathcal{P}_n$ (or $\mathcal{P}_k(Q_H^+)$) proving $\liminf_n \psi_n(\beta) > 0$ for one fixed $\beta > 0$ (`S1`). Moves 47–49 cleanly eliminate or promote `Q_H^+` on both fronts in `< 1 hour` of `wick` CPU.
