# PHASE 12 RESULTS — Pod E: Fourier-width lemma REFUTED at n=1,2,3 (and all n via p1^{⊗n})

**Program:** Shannon C7 first-principles program · **Phase:** 12 (goal round 11)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-104`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs; DFT `\hat p(ξ)=Σ_x p_x ζ^{ξ·x}` unnormalized, `q_ξ=|\hat p(ξ)|²/Σ|p̂|²`; `H₂(q)=−lnΣq²`.

---

## 0. HEADLINE — wildcard Fourier-width lemma is FALSE for every n≥1

The wildcard proposed: for every nonnegative `p∈P_n=ker R_n∩Δ` at `s=u1`,
`H₂(q)≤(n/3)ln7` (equiv quartic lower `Σ|p̂|⁴≥7^{5n/3}||p||⁴`), which with
Rényi-2 uncertainty `H₂(p)+H₂(q)≥n ln7` would give collision
`||p||²≤7^{-2n/3}`. **This is refuted at the exact n=1 global minimizer `p1`
(and by tensor powers at all n), and at n=2 (`p2`) and n=3 (`p1^3`, `p1⊗p2`,
plus many LP vertices).**

| point | n | H₂(q) | target `(n/3)ln7` | excess | Σq² | H₂(p) | true collision? |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| p1 | 1 | **.78615230** | .64863672 | +.13751558 | .45559442 | 1.465983 | pass (.230851≤.273276) |
| p2 | 2 | **1.80688767** | 1.29727343 | +.50961424 | .16416428 | 2.761876 | pass (.063173≤.074680) |
| p1² | 2 | 1.57230459 | 1.29727343 | +.27503116 | .20756628 | 2.931966 | pass |
| p1³ | 3 | **2.35845689** | **ln7=1.94591015** | +.412547 | .09456604 | 4.397948 | pass (.0123026≤.020408) |
| p1⊗p2 | 3 | **2.59303997** | ln7=1.94591015 | +.647130 | .07479233 | 4.227859 | pass (.0145836≤.020408) |
| p1⁴ | 4 | 3.14460919 | 2.59454687 | +.550062 | .04308376 | 5.863931 | pass |
| p2² | 4 | 3.61377534 | 2.59454687 | +1.019228 | .02694991 | 5.523752 | pass |
| hyperplane H | 3 | ln7 | ln7 | 0 (equality) | 1/7 | 3.891820 | pass (equality 1/49) |
| H×H (n6), K^perp n4/n5 | — | ln7-equality | — | 0 | — | — | pass |
| uniform | 1.. | 0 (q=δ0) | — | negative | 1 | — | pass |

`p1` (`support {0,1,2,3,5}`, exact `a=1/den,b=(1−u1)/den,c=(1+u1−u1²)/den`,
`den=5−u1−u1²`; q weights [.61882833,.19058584,.19058584] on 3 frequencies) is the exact phase-0 n=1 global minimizer at u1; `p2` is the
phase-0 n=2 nonlinear vertex (support21, stored in
`runs/phase0/.../c7-e-w1/outputs/n2_minimizers.json`; exact algebraic weights in `Q(u1)`
reconstructed in w1 outputs/exact_p2_weights.json, max diff vs stored p2 5.69e−16); `p1^3` (T=125) and
`p1⊗p2` (T=105) are exact u1 global minimizers and face vertices (box-character
rank criterion: p1 T5 rank4, p2 T21 rank20, p1^3 T125 rank124, p1⊗p2 T105
rank104; all positive nullvectors). Products of face points are face points
with energy `theta^{-3}`.

**Tensor powers refute every n:** `q_{p1^{⊗n}}=q_{p1}^{⊗n}`,
`H₂(q)=n*.78615230 > n*.64863672` for every n≥1; `Σq²=(.45559442)^n` vs
`7^{-n/3}` ratio `.87152077^n→0`. Thus no n≥1 survives Fourier-width, not only
n=3. `p2^{⊗m}` would force even `.903444` per-coordinate.

**n=3 extreme-ray/LP test (non-exhaustive):** w2 136 points = all 56 hyperplane
cosets (pass, equality ln7) + 80 random HiGHS LP vertices (all fail; max
H₂(q)=2.92312809 at LP_6). w4 70 unique random-objective LP vertices (all fail;
max H₂(q)=2.98210298 at LPvertex7, excess +1.036193, Σq²=.05068613, quartic
ratio `.3548029`, norm²=.01361386≤1/49); with 150 random convex mixtures
74/220 fail. So larger n3 counterexamples exist and generic LP vertices fail
width; hyperplane cosets are the passing exception. Random scan not exhaustive.

## 1. What is actually true — two different quartics; FW only sufficient

With `N=7^n`, `q_ξ=|p̂(ξ)|²/(N||p||²)` (so `Σ|\hat p|⁴=N²||p||⁴Σq²`):

- **Rényi-2 uncertainty** `H₂(p)+H₂(q)≥ln N` ⇔ **upper** quartic
  `Σ|\hat p|⁴ ≤ N ||p||²⁴`? Precisely `Σq² ≥ 1/N` / `Σ|\hat p|⁴≤?`;
  in w3's normalization: upper quartic `Σ|\hat p|⁴ ≤ N ||p||₂⁴` is true
  (verified all rows; equality at uniform q=δ0 and at H q uniform on7).
- **Wildcard Fourier-width** `H₂(q)≤(n/3)ln7` is the **lower** quartic
  `Σ|\hat p|⁴ ≥ 7^{5n/3}||p||₂⁴` — **FALSE** (fails at all 9 known failing
  points and LPvertex7; quartic ratios `.87152` p1, `.60073` p2, `.66196`
  p1^3, `.52355` p1⊗p2, `.35480` LPvertex7). Both together would force
  `7^{5n/3}||p||⁴≤7^n||p||²` ⇔ collision, but the lower inequality is exactly
  what fails.

**Why collision still holds at these points:** `H₂(p)+H₂(q)−nln7 =:S≥0`
(uncertainty slack); `E_q:=H₂(q)−(n/3)ln7`; `M_p:=H₂(p)−(2/3)nln7=S−E_q`.
FW (E_q≤0) ⇒ M_p≥0 is one-way only; p1/p2/products have E_q>0 but S even
larger, so M_p>0. Values (S, E_q, M_p): p1 `.306225, .137516, .168709`; p2
`.676943,.509614,.167329`; p1³ `.918675,.412547,.506128`; p1⊗p2
`.983168,.647130,.336038`; p1⁴ `1.224900,.550062,.674837`; p2²
`1.353886,1.019228,.334658`; H all 0; uniform n1 `S0, E_q−.648637, M_p
.648637`. **The Rényi-2 uncertainty slack absorbs the Fourier excess; FW is
sufficient but not necessary.**

**No corrected q-only linear width can imply collision (w3):** if
`H₂(q)≤C n` for all face p, uncertainty gives `H₂(p)≥(ln7−C)n`; forcing
`≥(2/3)nln7` needs `C≤ln7/3=.648637`, but `p1^{⊗n}` forces `C≥.7861523`
(`p2^{⊗m}` would force ≥`.903444`). Any valid q-only linear bound gives at
best `H₂(p)≥1.159758n<1.297273n`.

**Cone tensor generation:** `p2` is a vertex/extreme ray of `C_2` (support21)
not a tensor product of n=1 extreme rays (n1 vertices support5/7; products
support25/35/49), so `C_2` is NOT generated by `C_1` tensor products. Even if
generated, `H₂(q)` is additive only on tensor products, not convex sums, so cone
generation would not preserve FW. `p1` already refutes FW at n1; powers
propagate to all n.

## 2. Status / missing lemma

**Fourier-width route killed as stated** (`H₂(q)≤(n/3)ln7` false for every
n≥1; quartic lower inequality false; no corrected q-only linear width can
imply collision). **The true collision bound `||p||²≤7^{-2n/3}` /
`H₂(p)≥(2/3)nln7`, u1-face entropy floors and weak TRMI/entropy gap remain
open and unrefuted.** All tested points satisfy the true collision bound and
Rényi-2 uncertainty; hyperplane H attains collision equality (`||p||²=1/49`)
and FW equality (`H₂(q)=ln7`); p1,p2,p1^3,p1⊗p2 fail only FW while passing
collision.

Least falsifiers for the true bounds remain a face point with
`||p||²>7^{-2n/3}` / `H₂(p)<(2/3)nln7` or certified-global window minimizer
with collision/entropy-gap failure; none found. Global certification unchanged:
K1 n=2 exact rational `.092765173` gap `.000491897` (.52746%); p*, n2 s<1, n4
global OPEN. Corridor unchanged; no unconditional Theta claim; EOH out of scope.
