# c7-e-w4 — Global optimization / entropy: an excess-entropy vs overlap Hölder floor (EOH)

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, Entropy / global optimization) |
| Status | **candidate** (new inequality shape, exact small-n calibration, no all-n proof) |
| Candidate | **EOH** — Excess-entropy/Overlap Hölder inequality on global minimizers |
| Corridor | unchanged; **no Θ(C7) bound is claimed.** All finite numbers are laboratory data; the only Θ statement is the conditional implication of §2.3. |

## 0. Outcome in one screen

1. **Candidate shape (NEW, not in the archive queried).** For every global minimizer `p` of
   `m_n(s) = min_{p∈Δ} pᵀ W_s^{⊗n} p`, `W_s = I + sA(C7)`, let
   `q(x,y)=p_x p_y W_s^{⊗n}(x,y)/m_n(s)`, `a(x,y)=#{i: x_i~y_i}`,
   `Λ_n(s;p)=E_q[a]/n`, `Δ_n(s;p)=(H(p)+ln m_n(s))/n` (natural logs).
   **EOH(c,α):** `Δ_n(s;p) ≥ c · Λ_n(s;p)^α`, with **`c=9/20=0.45`, `α=1/2`**, on the
   testing window `s∈[14/25, 3/5]` (and as `0≥0` at the degenerate `Λ=0` points).
2. **Why it could force Θ<θ.** The proved universal reverse bound (S30-3A.Bridge) is
   `Δ_n(s;p) ≤ F_s(Λ_n(s;p)) := h_2(Λ)+Λ ln(2s)`. Since `F_s(x) ~ x ln(1/x) → 0`
   faster than `c x^{1/2}` as `x↓0`, EOH **rules out Λ_n(s)→0⁺** and gives an explicit
   positive overlap floor `Λ_n(s) ≥ x_0(s)>0`. If EOH holds on an interval
   `[s_1,s_2]⊂(u1,1)`, then R30-1 gives an unconditional (conditional on EOH) gap
   `Θ(C7) ≤ θ exp(−∫_{s_1}^{s_2} x_0(s) ds/s) < θ`. This route uses **neither C1,
   nor LC, nor an entropy floor**: it is a nonlinear reverse entropy–overlap budget.
3. **Degenerate escape branch, exactly the C5 even-power caveat.** At `Λ=0`, EOH is
   `0≥0`; and `Λ_n(s;p)=0` is *equivalent* (Lemma B) to `p` uniform on a maximum
   independent set with `m_n(s)=1/α_n`. C5 at every even power is exactly on this
   branch (`Δ=Λ=0`, equality). Thus EOH alone cannot kill the exact-crystal branch;
   the single missing lemma is stated with the non-crystallinity clause
   (`Λ_n(s;p)>0`) included (§5).
4. **Exact calibration passes at all C7 and C5 points tested.** C7: exact n=1 global
   minimizers at 12 rational `s∈(u1,1]`; exact rational KKT minima at n=2 for
   `s=1,3/5,14/25` (near u1) and `57/100,23/40,29/50`; the saved n=3 `p*` at `s=3/5`
   (`m*=2218112/77998197`, support 87). The minimum ratio `Δ/√Λ` among all nonzero
   points is **0.452159** (n=3 `p*`, s=3/5); the selected constant is `0.45`. C5:
   exact n=1 at 8 rational `s∈(u1,1]` gives min ratio **0.581492**; every even power
   has `Δ=Λ=0` (equality). Dense n=1/n=2 grids also pass (`min 0.481214`, `0.468871`).
5. **EOH is genuinely a global-optimality inequality.** It fails for arbitrary
   distributions (a `(1−ε,ε)` delta-neighbour mixture has `Δ/√Λ→0`), and it fails at
   the two recorded exact strict local KKT minima of W6_C1 at n=3, s=3/5:
   `S62` ratio **0.340542**, `S65` ratio **0.358362**, both `<0.45`. A proof must
   therefore exclude local KKT minima.
6. **Proved all-n structural lemmas** (Lemma A/B below): atom cap `p_x≤m_n(s)`;
   support bound `|supp p|≥1/m_n(s)≥α_n`; a cap-defect entropy lower bound
   `Δ_n(s) ≥ −δ m ln δ / n`, `δ={1/m}`; and the crystal equivalence. We also classify
   the exact n=1 phase diagram (two rational branches meeting at `s_1*=(√5−1)/2`).
7. **ONE missing all-n lemma (M-EOH*)** is isolated in §5. The smallest open/testable
   n is **n=3 at s∈[14/25,3/5)** (n=3 is checked only at the saved s=3/5 point) and
   **n=4 at s=3/5**; the smallest concrete falsifier is any global minimizer with
   `Λ>0` and `Δ<0.45√Λ` (or an exact uniform-code minimizer at some
   `s∈[14/25,3/5]`, falsifying the non-crystallinity clause).
8. **Conditional corollary only:** if M-EOH* were proved on `[14/25,3/5]`, then
   `Λ_n(s)≥x_0(s)≥0.004749439` there, `Θ(C7)≤3.3165802608 < θ` (not a proved bound;
   see §4.4 for exact root values and the mandatory finite-n handling).

---

## 1. Definition first

Fix `n≥1`, `s∈(u1,1]`, `u1=1/(2cos(π/7))=0.5549581321`, `θ=7cos(π/7)/(1+cos(π/7))=3.3176672074`.
Let `V_n=V(C7^n)` (`|V_n|=7^n`),
`W_s(x,y)=s^{a(x,y)}` if `x_i−y_i∈{0,±1} (mod 7)` for all `i`, else `0`, with
`a(x,y)=#{i:x_i∼_{C7}y_i}`.

* `m_n(s) = min_{p∈Δ(V_n)} pᵀ W_s^{⊗n} p`.
* `Argmin_n(s)` = set of global minimizers.
* For `p∈Argmin_n(s)` define the **planted/Gibbs pair law**
  `q_p(x,y)=p_x p_y W_s^{⊗n}(x,y)/m_n(s)`.  Its two marginals are `p` (S30-3A.Bridge).
* **Overlap slope** `Λ_n(s;p) = E_{q_p}[a]/n = (s/(n m_n(s))) d/ds[pᵀW_s^{⊗n}p]^{(along p)}`.
* **Excess entropy** `Δ_n(s;p) = (H(p)+ln m_n(s))/n`, `H(p)=−∑p_x ln p_x`.
  (S30-3A.Bridge calls this `Δ_H`; sign convention is `Δ>0` at non-code minimizers.)
* `h_2(x)=−x ln x−(1−x)ln(1−x)`, `F_s(x)=h_2(x)+x ln(2s)`.
* `q_x := ∑_x p_x²/m_n(s)=Pr_q[X=Y]`, `η:=1−q_x`, `a_x:=1−p_x/m_n(s)`.
* `D_n(s):=min_{p∈Argmin} Δ_n(s;p)`, `Λ_n(s):=min_{p∈Argmin} Λ_n(s;p)` (if needed).

**Exact identities (proved; S30-3A.Bridge / W6_C1).**
`nΔ_n(s;p)=H(Y|X)+E_q[a]\ln s = E_p[−\ln a_x]` (so `a_x≥0`, i.e. `p_x≤m_n(s)`);
`Δ_n(s;p) ≤ F_s(Λ_n(s;p))`.
`(nΛ_n(s;p)) = s m_n'(s)/m_n(s)` a.e. on smooth branches; R30-1:
`(1/n)\ln α_n = \ln θ − ∫_{u1}^{1} Λ_n(s) ds/s`.

**Candidate inequality EOH(c,α).** For every `n≥1`, every `s∈[14/25,3/5]` and every
`p∈Argmin_n(s)`:
\[
  \boxed{\ \Delta_n(s;p)\ \ge\ c\,\Lambda_n(s;p)^\alpha\ } ,\qquad
  c=\frac{9}{20},\quad \alpha=\frac12,
\]
with the convention `0 ≥ c·0` on the exact-crystal branch `Λ=0` (which is allowed by
the inequality but does not give a floor; see §5).

## 2. Laws, implication and why EOH is not an already-closed object

### 2.1 Universal upper bound (proved; S30-3A.Bridge)
`Δ_n(s;p) ≤ F_s(Λ_n(s;p))`. Proof: `H(Y|X)=nΔ−nΛ ln s` and conditionally
`Y−X∈{0,±1}^n` has `E[wt]=nΛ`, so `H(Y−X)≤n(h_2(Λ)+Λ ln 2)`; rearrange. This is the
entropy–slope upper envelope; it goes in the **opposite** direction to EOH.

### 2.2 The EOH mechanism
EOH is a **lower** bound on `Δ` in terms of a **sublinear** power of `Λ`. Combined with
2.1 it gives `c x^α ≤ F_s(x)` for `x=Λ_n(s;p)`. For `0<α<1`, `F_s(x)/x^α = O(x^{1−α}\ln(1/x))→0`
as `x↓0`, so there is `x_0(s)>0` (the smaller positive root of `F_s(x)=c x^α`) such that
every non-crystal minimizer obeys **`Λ_n(s;p) ≥ x_0(s)`**. This is a new route to an
overlap floor, independent of C1/LC/SP.

### 2.3 Conditional implication theorem (PROVED algebra; one missing hypothesis)
**Theorem (EOH ⇒ Θ<θ, conditional).** Suppose there are
`u1<s_1<s_2<1`, `c>0`, `0<α<1` and `N_0≥1`, such that for every `n≥N_0`,
every `s∈[s_1,s_2]` and every `p∈Argmin_n(s)`:
(i) `Λ_n(s;p)>0` (no exact-crystal minimizer on the interval), and
(ii) `Δ_n(s;p)≥c Λ_n(s;p)^α`.
Then `I_n := lnθ−(1/n)lnα_n ≥ ∫_{s_1}^{s_2} x_0(s) ds/s` for all `n≥N_0`, hence
\[
  \Theta(C7) = \theta\,e^{-\lim_n I_n}
  \le \theta\exp\Big(-\int_{s_1}^{s_2}x_0(s)\,\frac{ds}{s}\Big)<\theta .
\]
For the numerical radius of §4.4 (`c=0.45, α=1/2, [14/25,3/5]`):
`x_0∈[0.004749439,0.004898177]`, `∫ ≥ 0.000327677`, `θ e^{−∫} ≤ 3.3165802608`.
These numbers are **conditional** on the unproved M-EOH*; they are not a Θ bound.

*Small print on finite n.* The displayed integral bound is needed only for all large
`n` (the limit defining `Θ(C7)` ignores finitely many `n`). The crystal clause (i) is
essential; see §5 and the C5 calibration.

### 2.4 Why EOH is not already closed / not a restatement
* Not LC/C1: those are curvature/sign statements about `s↦log m_n` and `Φ_n≥0`; EOH is a
  pointwise nonlinear inequality between two Gibbs observables `Δ` and `Λ`, with no
  `s`-differentiation. EOH neither implies nor is implied by LC.
* Not SP/ED: SP is `Δ_n(s0)≥c` (a pure entropy floor); EOH is a lower bound on `Δ` *in
  terms of* `Λ`, which via 2.1 produces an **overlap** floor. EOH is also not the
  diagonal-deficit bound `Δ≥−ln(1−η)/n` of EM-1 (that involves `q_x=1−η`, not the
  conflict count `a`; and it only gives a floor if ED/`q_x≤e^{−cn}` is proved).
* Not the entropy–slope upper envelope `Δ≤F_s(Λ)` (S30-3A.Bridge), and not the
  W1-STAT/FP-2 curvature `g_n''=nΛ−Φ≤0` (that is LC-strengthening in `β=log(1/s)`).
* Not the annealed Prékopa–Leindler lift FS-2 (refuted at n=1), not bias-conditioned
  IT-GAP, not Shearer/fractional-cover, not the mixed-kernel or DNN/SOS families.
* Archive queries (`memory/ARCHIVE_INDEX.sqlite`, read-only) for
  `"excess entropy" overlap`, `"entropy-overlap"`, `"sqrt" "Lambda_n" entropy`,
  `"Delta_n" "Lambda_n"`, `"H(p)+ln m" overlap lower bound` returned no EOH-type
  inequality. Nearest prior is S30-3A.Bridge (upper envelope/definition), cited.
* **It is not universal in `p`**: for `p=(1−ε)δ_x+εδ_y` (`y~x`, n=1, s=3/5),
  `Δ≈ε ln(1/ε)`, `Λ≈1.2ε`, so `Δ/√Λ→0`. **It is not a local-KKT consequence**:
  the exact strict local KKT minimizers `S62`,`S65` of W6_C1 violate it (§4.3).
  Hence a proof must use global minimality in an essential way (or at least a
  condition excluding those basins).

## 3. Exact structural lemmas (PROVED)

**Lemma A (atom cap, support and cap-defect entropy; all n, all s∈(u1,1], every global minimizer p).**
(a) On `supp p`, `(W_s^{⊗n}p)_x=m_n(s)` and `W_s^{⊗n}(x,x)=1`, so
`a_x=1−p_x/m_n(s)=((W_s^{⊗n}−I)p)_x/m_n(s) ∈[0,1]`; hence
\[
  p_x\le m_n(s)\quad\forall x,\qquad |\mathrm{supp}\,p|\ge \frac1{m_n(s)}\ge \alpha_n .
\]
(b) Let `1/m_n(s)=k+δ`, `k∈Z_{≥1}`, `δ∈[0,1)`, `r=δ m_n(s)=1−k m_n(s)`. Among all
probabilities with atom cap `m=m_n(s)`, entropy is minimized by `k` atoms of mass `m`
and one of mass `r`, giving
\[
  H(p)\ \ge\ -\ln m-r\ln\delta \quad(\delta>0),\qquad
  \boxed{\Delta_n(s;p)\ \ge\ -\frac{\delta\,m_n(s)\ln\delta}{n}\ \ge0.}
\]
At `δ=0` the bound is `0` and is attained by the uniform exact code.
*Proof of (b):* `−ln t` convex; fill the largest atoms up to the cap `m`. ∎

**Lemma B (crystal equivalence).** `Λ_n(s;p)=0` iff `a=0` q-a.s. iff `X=Y` q-a.s. iff
`p` is uniform on a maximum independent set of `C7^n` and `m_n(s)=1/α_n`. In particular
C5 at every even power is on this branch for all `s∈[u1,1]`.
*Proof:* `a≥0` and `a=0` forces every coordinate equal (compatibility needs equal or
adjacent). Then `q` is diagonal, `p_x=q(x,x)=p_x²/m`, so `p_x=m` on support; `q`
supported on an independent set of size `1/m≤α_n`, while `m_n(s)≤m_n(1)=1/α_n`. ∎

**Lemma C (exact n=1 phase diagram).** For `C7`, n=1, all `s∈[u1,1]`:
\[
 m_1(s)=\begin{cases}
 \dfrac{s^2-s-1}{s^2+s-5}, & u_1\le s\le s_1^* \quad(\mathrm{supp}=K_1\sqcup P_4,\ 5\ \mathrm{states}),\\[2mm]
 \dfrac{1+s}{4+2s}, & s_1^*\le s\le1 \quad(\mathrm{supp}=K_2\sqcup2K_1,\ 4\ \mathrm{states},\ \text{singular at }s=1),
 \end{cases}
 \qquad s_1^*=\frac{\sqrt5-1}{2}.
\]
At `s_1^*`, both branches equal `s_1^*/2=1/(1+√5)=0.3090169944`, `1/m=2φ=1+√5`.
The phase boundary is a rational identity: `s^4−3s^2+1=(s^2+s−1)(s^2−s−1)` and the
first branch reduces to `(s^2−s−1)/(s^2+s−5)`. At `s=1` the second branch reaches
`m=1/3=1/α_1` and merges with the code value; the support `K_2⊔2K_1` is then a
singular Motzkin–Straus equality case.
*Status:* exact; verified by exhaustive rational KKT enumeration over all `2^7`
supports at 10 rational `s` in `(u1,1]` plus the reduced rational functions
(`outputs/structural_lemmas.json`, `scripts/01_n1_exact.py`, `scripts/06_structural_lemmas.py`).

**Remark (atom cap sharpness).** At n=1 s=3/5 one atom saturates `p_x=m_1(s)`;
at n=3 `p*` one atom also saturates `p_x=m_3(3/5)` (while max `p_x/m<1` at n=2
s=3/5 and 14/25). Table in `outputs/structural_lemmas.json`.

## 4. Exact / numerical calibration

All exact arithmetic is over `Q` (`fractions.Fraction`); entropies are natural-log
floats evaluated from exact rational weights (16 digits). No finite number here is a
Θ(C7) bound.

### 4.1 C7, n=1 exact global minimizers (all `2^7` supports enumerated)
`m`, support size, `Δ`, `Λ`, `Δ/√Λ` (from `scripts/01_n1_exact.py`, `outputs/n1_exact.json`;
all `Δ/√Λ ≥ 0.48177` on the whole grid and `0.481214` on a 3999-point dense grid):

| s | m_1(s) exact | 1/m | supp | Δ | Λ | Δ/√Λ |
|---:|---:|---:|---:|---:|---:|---:|
| 14/25 | 779/2579 | 3.310654685 | 5 | 0.328812 | 0.233793 | 0.68004 |
| 57/100 | 12451/41051 | 3.297004257 | 5 | 0.329534 | 0.233051 | 0.68261 |
| 29/50 | 3109/10209 | 3.283692506 | 5 | 0.330064 | 0.232166 | 0.68501 |
| 59/100 | 12419/40619 | 3.270714228 | 5 | 0.330398 | 0.231136 | 0.68723 |
| 3/5 | 31/101 | 3.258064516 | 5 | 0.330531 | 0.229958 | 0.68927 |
| 31/50 | 81/262 | 3.234567901 | 4 | 0.184132 | 0.146075 | 0.48177 |
| 13/20 | 33/106 | 3.212121212 | 4 | 0.188972 | 0.148656 | 0.49012 |
| 7/10 | 17/54 | 3.176470588 | 4 | 0.196529 | 0.152505 | 0.50325 |
| 3/4 | 7/22 | 3.142857143 | 4 | 0.203497 | 0.155844 | 0.51548 |
| 4/5 | 9/28 | 3.111111111 | 4 | 0.209924 | 0.158730 | 0.52690 |
| 9/10 | 19/58 | 3.052631579 | 4 | 0.221329 | 0.163339 | 0.54764 |
| 1 | 1/3 | 3.000000000 | 3 | 0 | 0 | 0/0 (equality) |

At `s=1` the listed minimizer is the uniform 3-code; there are also singular
Motzkin–Straus blow-up minimizers (e.g. support `K_2⊔2K_1` at the boundary of the
second branch). All have `Δ≥0`, and the min-Δ ones give `0=0`.

### 4.2 C7, n=2 — exact KKT certificates and statistics
Supports: `S21 = [0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45,48]`
(near u1), `S20=S21\{48}` (s=3/5 and 0.57–0.6), and a maximum independent set of
`C7^2` at s=1 (uniform, `m=1/10`). `scripts/00_alpha_n2.py` exhaustively enumerates
`C7^2` independent sets: `α(C7^2)=10`, exactly **980** maximum codes (matching the
record). For every listed support the exact KKT system `W_SS p=m1, ∑p=1` has all
`p>0`, zero on-support residual, and positive off-support slacks (except the four
zero slacks at s=1, where the code boundary is degenerate); exact tangent form on
the sum-zero support space is positive definite (19 or 20 positive pivots; at s=1,
9/10). `scripts/02_n2_exact.py`, `outputs/n2_exact.json`.

| point | |supp| | m exact | m float | Δ | Λ | Δ/√Λ |
|---|---:|---:|---:|---:|---:|---:|
| n=2 s=1 (max code) | 10 | 1/10 | 0.100000000 | 0 | 0 | 0/0 (equality) |
| n=2 s=3/5 (S20) | 20 | 143104/1534511 | 0.093257070 | 0.181535 | 0.149904 | 0.46887 |
| n=2 s=57/100 (S20) | 20 | 15880849165539901/173128706060368004 | 0.091728573 | 0.203101 | 0.170665 | 0.49163 |
| n=2 s=23/40 (S20) | 20 | 10283018594121/111771763352324 | 0.092000146 | 0.200368 | 0.167784 | 0.48916 |
| n=2 s=29/50 (S20) | 20 | 60526034141811/655999347571844 | 0.092265388 | 0.197340 | 0.164687 | 0.48628 |
| n=2 s=14/25 near u1 (S21) | 21 | 13190812676266797/144694809804295625 | 0.091162998 | 0.215676 | 0.183389 | 0.50363 |

**Global status of the n=2 points.** s=1: exact global by `α(C7^2)=10` + Motzkin–Straus
(`m_2(1)=1/α_2=1/10`). s=14/25, 3/5: our exact KKT + strict local certificate is
paired with the prior **certified Parrilo-K1 lower bound** on `m_2(s)`
(Stage 30 Track 30-1, `research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track1_coupling/S30_1_COUPLING_LAMBDA.md`,
table §2.1; not re-run here): `1/m_2(0.56) ≤ 10.9793158`, `1/m_2(0.60) ≤ 10.7799079`,
i.e. `m_2(0.56)∈[0.091081,0.091163]`, `m_2(0.60)∈[0.092765,0.093257]`. Thus the
listed KKT values are the **lowest recorded branch** to within 0.09%/0.53% certified
relative gap; equality/global optimality at s=3/5 and near u1 is **not** proved by
this member's artifacts (W6_B3/Stage30 DNN is θ-tight, not exact here). We call
these "verified KKT minimizer candidates with certified two-sided brackets", not
certified global minima.

### 4.3 C7, n=3 at s=3/5: saved `p*` (support 87)
Parsed exactly from the prior checker (`scripts/03_n3_pstar.py`,
`outputs/n3_pstar_exact.json`); exact KKT re-verified (`Wp=m*1` on support,
`m*=2218112/77998197=0.0284379906884`, min off-support slack
`9.40339172e-4>0`), all weights positive:
`H=4.048399936`, `Δ=0.162790203`, `Λ=0.129620369`, `Δ/√Λ=**0.452159**`,
`q_x=0.705606523`, `η=0.294393477`, `E[a]=0.388861107`, `E[a²]=0.597992432`,
`Var_q(a)=0.446779471`, `V_h=0.167153425`, `C1=0.395917720`, `Θ=0.276388485`,
`H_q(a)=0.813305395`, `H_q(a|X)=0.579242205`, `H(Y|X)=0.687010826`.
**Global status:** `p*` is a strict local KKT minimizer; its global optimality is
open (level-0 DNN `0.02738429`, level-2 Lasserre `0.0275168605` vs `m*=0.0284379907`;
see `2026-12-18_m3-global-certificate/README.md`). Calibration is at the saved
candidate, not a certified global minimum.

**Local-KKT counterexamples (important).** At the exact strict local KKT minima
`S62` (`C1<0`) and `S65` (`C1>0, Θ<0`) of W6_C1, both n=3, s=3/5, our exact solve gives
`Δ=0.139679, Λ=0.168236, Δ/√Λ=0.340542` and
`Δ=0.149998, Λ=0.175198, Δ/√Λ=0.358362` — both **violate EOH(0.45,1/2)**.
(`scripts/08_kkt_counterexample_check.py`, `outputs/kkt_counterexample_eoh.json`.)
So EOH is a global-minimality inequality, not a KKT/local identity.

### 4.4 Conditional radius from the calibration (NOT a Θ bound)
Solving `F_s(x)=0.45√x` for the smaller root gives
`x_0(0.56)=0.0048981766`, `x_0(0.57)=0.0048592598`, `x_0(0.58)=0.0048215369`,
`x_0(0.59)=0.0047849484`, `x_0(0.60)=0.0047494390`. Thus if EOH(0.45,1/2) **and**
non-crystallinity held for all n on `[14/25,3/5]`, the integral floor would be
`0.0047494390·ln((3/5)/(14/25)) = 0.0003276774` and
`Θ(C7) ≤ θ exp(−0.0003276774) = 3.3165802608` (versus `θ=3.3176672074`).
This is only the numerical content of the conditional theorem 2.3; it is not a proof.

### 4.5 C5 calibration
C5: `α(C5^{2k})=5^k`, `θ_5=√5`, `u1(C5)=(√5−1)/2=0.618034`.
(a) **n=1 exact global** (all 32 supports enumerated, `scripts/04_c5_calibration.py`,
`outputs/c5_calibration.json`): at `s=5/8,7/10,13/20,17/25,3/4,4/5,9/10,1` the
minimizer transitions from the uniform/`K_2+K_1` branch to the code at s=1;
`Δ/√Λ` is `0.581492` (min at s=5/8), `0.59060,0.60115,0.62428,0.63964,0.66784`,
and `0/0` at s=1. All nonzero ratios exceed 0.45.
(b) **Even powers n=2k**: the uniform exact 5-code `{(i,2i)}` on `C5^2` has
`m_{2k}(s)=5^{-k}=θ_5^{-2k}` for every `s∈[u1,1]` (monotonicity from
`m_{2k}(u1)=5^{-k}` and code upper bound `5^{-k}`), hence
`Δ_{2k}(s)=Λ_{2k}(s)=0` for all s. EOH is `0≥0`: **equality** on the degenerate
C5 branch. This is precisely why a positive uniform floor `Δ≥c` is false as a
graph-general statement, and why M-EOH* carries the `Λ>0` (non-crystallinity) clause.
At `s=u1(C5)` the uniform law has `Δ≈0.804719`, `Λ≈0.552786`, ratio `1.082` (not
over-killed). C5 n=3 was not recomputed here; only the branch structure matters for
the calibration warning.

### 4.6 Dense grids (float, not certificates)
`scripts/07_eoh_grid.py`, `outputs/eoh_grid.json`: n=1 on 3999 points in `[u1,1]`
min `Δ/√Λ=0.481214` (near `s_1*`); n=2 on 2000 points in `[0.56,0.60]` (exact
supports S21/S20) min `0.468871` at s=0.60. All pass 0.45. A 980-code census of
`C7^2` (`outputs/alpha_n2.json`) confirms `α_2=10` and `#max codes=980`.

## 5. EXACTLY ONE missing all-n lemma / falsifier

**Missing Lemma M-EOH\* (all n, one statement).**
For every `n≥1`, every `s∈[14/25,3/5]` and every global minimizer
`p∈Argmin_n(s)`,
\[
  \Lambda_n(s;p)>0
  \quad\text{and}\quad
  \Delta_n(s;p)\ \ge\ \frac{9}{20}\,\Lambda_n(s;p)^{1/2}.
\]
(The first clause excludes exact uniform-maximum-code minimizers, i.e. the C5
even-power branch; the second is the EOH candidate. A weaker sufficient form with
constants `c>0, 0<α<1` and any fixed interval works in Theorem 2.3.)

**If M-EOH\* is proved**, Theorem 2.3 gives `Λ_n(s)≥x_0(s)≥0.004749439` on the
interval for all large n, and hence `Θ(C7)<θ` (conditional numerical radius
`3.3165802608`). No other all-n statement is missing for the implication.

**Smallest open/testable n.** n=1 is exact on both rational phases (grid + exact
rational support formula); n=2 is checked on both S21/S20 phases on `[0.56,0.60]`
(with certified K1 brackets for global value); n=3 is checked only at the saved
`s=3/5` point `p*` (whose global optimality is itself open). Therefore the smallest
n where EOH is **open/testable** is **n=3 at `s∈[14/25,3/5)`** (need a certified
minimizer and its `Δ,Λ`), and the smallest completely new dimension at `s=3/5` is
**n=4** (the product candidate `p2⊗p2` gives `Δ=0.181535, Λ=0.149904`,
`Δ/√Λ=0.46887`, passing but not necessarily the minimizer). A concrete falsifier:
any exact/verified global minimizer with `Λ>0` and `Δ<0.45√Λ`; or any exact
uniform-maximum-code minimizer at `s∈[14/25,3/5]` (which would show the
non-crystallinity clause fails and reduce the path to the C5 degeneracy). The local
KKT points `S62,S65` already show that a proof cannot stop at KKT.

## 6. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| EOH(0.45,1/2) at all tested C7 points n=1 (12 rational s), n=2 (6 points), n=3 p* (1) | exact-arithmetic calibration / conjecture in general | `outputs/eoh_calibration.json`, `outputs/n1_exact.json`, `outputs/n2_exact.json`, `outputs/n3_pstar_exact.json` |
| EOH at n=1 all s∈[u1,1], n=2 on [0.56,0.60] | dense float grids pass; no proof | `outputs/eoh_grid.json` |
| EOH on C5 n=1 and even powers | exact calibration; even powers equality `0≥0` | `outputs/c5_calibration.json` |
| EOH is not universal in p; fails at exact local KKT S62/S65 | refuted as local/universal statement | `outputs/kkt_counterexample_eoh.json` |
| EOH + non-crystallinity on an interval ⇒ Θ<θ | proved implication (conditional on M-EOH*) | §2.3 |
| Atom cap `p_x≤m_n(s)`, support bound, cap-defect entropy, crystal equivalence | proved all n | §3, `outputs/structural_lemmas.json` |
| n=1 phase diagram `m_1=(s²−s−1)/(s²+s−5)` / `(1+s)/(4+2s)`, boundary `s_1*` | exact (rational enumeration + algebra) | `outputs/structural_lemmas.json`, `scripts/06_structural_lemmas.py` |
| α(C7^2)=10 with 980 max codes | exact computer-assisted enumeration | `outputs/alpha_n2.json`, `scripts/00_alpha_n2.py` |
| p* n=3, s=3/5 is a strict local KKT minimizer; C1=0.395917720 | exact | `outputs/n3_pstar_exact.json` |
| p* is a global minimizer of m_3(3/5) | **OPEN** (not claimed) | prior DNN/Lasserre-2 gaps; see §4.3 |
| n=2 s=3/5, 14/25 global optimality | exact KKT/local + prior certified K1 bracket, not equality | §4.2 |
| M-EOH* (the one missing all-n lemma) | **OPEN** | §5 |
| Θ(C7) corridor | unchanged | no Θ bound claimed |

## 7. Artifacts / reproduction

All scripts run as
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`
from this member directory. No network, no pycache, no writes outside this directory.

* `scripts/00_alpha_n2.py` → `outputs/alpha_n2.json` (exhaustive C7² independent sets)
* `scripts/01_n1_exact.py` → `outputs/n1_exact.json` (exact n=1 global KKT enumeration)
* `scripts/02_n2_exact.py` → `outputs/n2_exact.json` (exact n=2 KKT certificates/stats)
* `scripts/03_n3_pstar.py` → `outputs/n3_pstar_exact.json` (exact p* stats)
* `scripts/04_c5_calibration.py` → `outputs/c5_calibration.json` (C5 n=1 + even branch)
* `scripts/05_eoh_calibration.py` → `outputs/eoh_calibration.json` (EOH ratios, x0, conditional radius)
* `scripts/06_structural_lemmas.py` → `outputs/structural_lemmas.json` (Lemmas A–C verification)
* `scripts/07_eoh_grid.py` → `outputs/eoh_grid.json` (dense float grid)
* `scripts/08_kkt_counterexample_check.py` → `outputs/kkt_counterexample_eoh.json` (S62/S65 violation)

**Inputs used (read-only):** POD_BRIEF; PLAN Track C1; `2026-12-18_c1-sp-stress-test/README.md`;
W6_C1.md, W6_SP.md; `2026-12-18_m3-global-certificate/README.md` and `checks/lock_target.py`;
`2026-12-18_m3-low-branch-search/checks/c1_exact_check.py` (S87/N87 data);
S30-3A.Bridge (`S30_3_LINEAR_CONJD_IA.md`) and Stage-30 Track 30-1 K1 table
(`S30_1_COUPLING_LAMBDA.md`); W1_STAT-01/FP-2 and field-probability FP-1/FP-3 for
what is closed. `memory/ARCHIVE_INDEX.sqlite` queried read-only via `sqlite3`.

*No corridor move, no admission, no commit.*
